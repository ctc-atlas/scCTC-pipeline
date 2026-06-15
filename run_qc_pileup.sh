#!/bin/bash
# Phase B: Delayed QC + pileup/phasing
#
# B1 (串行，per-sample): CellBender h5 → QC+rescue+doublet → bridge export
#   产物: bridge/barcodes.tsv.gz, bridge/matrix.mtx.gz, bridge/metadata.csv
#         bridge/.bridge_hash  (barcode 数 + QC 参数指纹，用于检测 pileup 失效)
#
# B2 (并行，跨样本): BAM + bridge/barcodes.tsv.gz → cellsnp-lite → Eagle2 phasing
#   产物: pileup/cellSNP.base.vcf.gz, pileup/phased/df_allele.tsv.gz
#         pileup/.barcode_hash  (等于 bridge/.bridge_hash，标记 pileup 对应的 barcode 版本)
#
# 同一样本内 B2 严格等待 B1 完成后才启动（delayed QC 约束）。
# pileup 使用 post-QC barcodes，不使用平台 filtered barcodes。
#
# 用法:
#   bash run_qc_pileup.sh                        # 处理 config 中全部样本
#   bash run_qc_pileup.sh --batch 2026wk18       # 按 batch 过滤 (读 sample_data_map.tsv)
#   bash run_qc_pileup.sh --samples SID1,SID2    # 指定样本
#   bash run_qc_pileup.sh --force                # 强制重跑 B1 + B2
#   bash run_qc_pileup.sh --force-pileup         # 仅强制重跑 B2 (保留 bridge)
#   bash run_qc_pileup.sh --jobs 4               # B2 最大并行数 (默认 2)
#   bash run_qc_pileup.sh --skip-pileup          # 只跑 B1，不跑 B2

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

MANIFEST_TSV="${SAMPLE_DATA_MAP:-/path/to/scRNA-samples/sample_data_map.tsv}"
CONFIG="${SCRNA_CONFIG_PATH:-${V10_CONFIG_PATH:-configs/run_config.yaml}}"
PYTHON="$HOME/miniconda3/envs/sc_env/bin/python"

BATCH=""
SAMPLES_FILTER=""
FORCE=false
FORCE_PILEUP=false
SKIP_PILEUP=false
B2_JOBS=2

while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --batch)         BATCH="$2"; shift ;;
        --samples)       SAMPLES_FILTER="$2"; shift ;;
        --force)         FORCE=true ;;
        --force-pileup)  FORCE_PILEUP=true ;;
        --skip-pileup)   SKIP_PILEUP=true ;;
        --jobs)          B2_JOBS="$2"; shift ;;
        *) echo "[FATAL] Unknown flag: $1"; exit 1 ;;
    esac
    shift
done

if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate sc_env 2>/dev/null || true
fi
export PATH="$HOME/miniconda3/envs/sc_env/bin:$PATH"
export SCRNA_CONFIG_PATH="$CONFIG"
export V10_CONFIG_PATH="$CONFIG"

OUT_DIR=$("$PYTHON" -c "
import sys; sys.path.insert(0, 'python')
from config_utils import load_config
print(load_config()['out_dir'])
" 2>/dev/null) || { echo "[FATAL] 无法从 $CONFIG 解析 out_dir"; exit 2; }

TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOG_DIR="${OUT_DIR}/.qc_pileup_logs"
mkdir -p "$LOG_DIR"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${LOG_DIR}/qc_pileup_${TIMESTAMP}.log"; }

log "================================================================"
log " Phase B: Delayed QC + Pileup"
log " Config    : $CONFIG"
log " Out dir   : $OUT_DIR"
log " Batch     : ${BATCH:-<all>}"
log " Samples   : ${SAMPLES_FILTER:-<all>}"
log " Force     : $FORCE  ForcePileup: $FORCE_PILEUP  SkipPileup: $SKIP_PILEUP"
log " B2 jobs   : $B2_JOBS"
log "================================================================"

# ── 样本列表解析 ─────────────────────────────────────────────────────────────
# 优先从 config 读样本列表；若指定 --batch 则从 sample_data_map.tsv 过滤

readarray -t CONFIG_SIDS < <(
    "$PYTHON" -c "
import sys; sys.path.insert(0, 'python')
from config_utils import load_config
cfg = load_config()
for s in cfg.get('samples', []):
    print(s['id'])
" 2>/dev/null
)

declare -A IN_CONFIG
for sid in "${CONFIG_SIDS[@]}"; do IN_CONFIG["$sid"]=1; done

ALL_SIDS=("${CONFIG_SIDS[@]}")

if [[ -n "$BATCH" ]] && [[ -f "$MANIFEST_TSV" ]]; then
    BATCH_SIDS=()
    while IFS=$'\001' read -r sid platform _mf _mr _bs _bt _fd _pd _rm _dis _sc _vi batch _id _st _sd _n; do
        [[ "$sid" == "SID" || -z "$sid" ]] && continue
        [[ "$batch" == "$BATCH" ]] && BATCH_SIDS+=("$sid")
    done < <(awk 'NR>1{gsub(/\t/,"\001"); print}' "$MANIFEST_TSV")
    ALL_SIDS=("${BATCH_SIDS[@]}")
fi

if [[ -n "$SAMPLES_FILTER" ]]; then
    FILTERED=()
    IFS=',' read -ra SLIST <<< "$SAMPLES_FILTER"
    for sid in "${ALL_SIDS[@]}"; do
        for s in "${SLIST[@]}"; do
            [[ "$s" == "$sid" ]] && FILTERED+=("$sid") && break
        done
    done
    ALL_SIDS=("${FILTERED[@]}")
fi

if [[ ${#ALL_SIDS[@]} -eq 0 ]]; then
    log "[FATAL] 没有选中任何样本。"
    exit 2
fi

log "处理样本: ${#ALL_SIDS[@]} 个"

# ── bridge hash 工具 ─────────────────────────────────────────────────────────

compute_bridge_hash() {
    local sid="$1"
    local bridge_dir="${OUT_DIR}/${sid}/bridge"
    if [[ -s "${bridge_dir}/.bridge_hash" ]]; then
        cat "${bridge_dir}/.bridge_hash"
        return 0
    fi
    {
        echo "bridge-v1"
        zcat "${bridge_dir}/barcodes.tsv.gz" 2>/dev/null || true
        echo "---config---"
        "$PYTHON" - "$CONFIG" <<'PY'
import json
import sys
sys.path.insert(0, 'python')
from config_utils import load_config
cfg = load_config(sys.argv[1])
payload = {k: cfg.get(k, {}) for k in ("qc_thresholds", "thresholds", "normalization", "doublet_rescue", "pipeline_flags")}
print(json.dumps(payload, ensure_ascii=False, sort_keys=True, default=str))
PY
    } | sha256sum | cut -d' ' -f1
}

write_bridge_hash() {
    local sid="$1"
    local bridge_dir="${OUT_DIR}/${sid}/bridge"
    compute_bridge_hash "$sid" > "${bridge_dir}/.bridge_hash"
}

check_pileup_stale() {
    local sid="$1"
    local pileup_dir="${OUT_DIR}/${sid}/pileup"
    local pileup_hash_file="${pileup_dir}/.bridge_hash"
    local bridge_hash_file="${OUT_DIR}/${sid}/bridge/.bridge_hash"

    [[ ! -f "$pileup_hash_file" ]] && return 1
    [[ ! -f "$bridge_hash_file" ]] && return 1
    local old_hash new_hash
    old_hash=$(cat "$pileup_hash_file")
    new_hash=$(cat "$bridge_hash_file")
    [[ "$old_hash" == "$new_hash" ]] && return 0
    return 1
}

# ── B1: QC + bridge export ───────────────────────────────────────────────────

run_b1() {
    local sid="$1"
    local b1_log="${LOG_DIR}/b1_${sid}.log"
    local bridge_dir="${OUT_DIR}/${sid}/bridge"

    if [[ "$FORCE" = false ]] && [[ -f "${bridge_dir}/barcodes.tsv.gz" ]]; then
        if [[ -s "${bridge_dir}/matrix.mtx.gz" && -s "${bridge_dir}/features.tsv.gz" && -s "${bridge_dir}/metadata.csv" && -s "${bridge_dir}/.bridge_hash" ]]; then
            log "[B1] SKIP (完整 bridge 已存在): $sid"
            return 0
        fi
        log "[B1] WARN: $sid bridge 不完整或缺少 hash，将重跑 B1"
        rm -rf "$bridge_dir"
    fi

    if [[ "$FORCE" = true ]]; then
        rm -rf "$bridge_dir"
        log "[B1] FORCE: 已删除旧 bridge $sid"
    fi

    log "[B1] START: $sid"

    if [[ -n "${IN_CONFIG[$sid]+x}" ]]; then
        if SCRNA_CONFIG_PATH="$CONFIG" V10_CONFIG_PATH="$CONFIG" \
            "$PYTHON" python/00_main.py --qc-only --sample-id "$sid" >> "$b1_log" 2>&1; then
            log "[B1] DONE: $sid"
        else
            log "[B1] FAIL: $sid (见 $b1_log)"
            return 1
        fi
    else
        log "[B1] SKIP (样本不在 config 中，无法运行 --qc-only): $sid"
        log "[B1] 提示: 将 $sid 加入 $CONFIG 的 samples 列表后重试。"
        return 1
    fi

    write_bridge_hash "$sid"
    log "[B1] bridge hash 写入: $(cat "${bridge_dir}/.bridge_hash")"
    return 0
}

# ── B2: pileup + phasing ─────────────────────────────────────────────────────

run_b2() {
    local sid="$1"
    local b2_log="${LOG_DIR}/b2_${sid}.log"
    local pileup_dir="${OUT_DIR}/${sid}/pileup"
    local bridge_dir="${OUT_DIR}/${sid}/bridge"
    local df_allele="${pileup_dir}/phased/df_allele.tsv.gz"

    if [[ ! -f "${bridge_dir}/barcodes.tsv.gz" ]]; then
        log "[B2] SKIP (bridge barcodes 不存在，B1 未完成): $sid"
        return 1
    fi

    if [[ "$FORCE" = false ]] && [[ "$FORCE_PILEUP" = false ]]; then
        if [[ -f "$df_allele" ]] && check_pileup_stale "$sid"; then
            log "[B2] SKIP (phased alleles 已存在且 barcode hash 一致): $sid"
            return 0
        fi
    fi

    if ! check_pileup_stale "$sid" && [[ -d "$pileup_dir" ]]; then
        log "[B2] WARN: $sid bridge hash 变化，旧 pileup 无效，删除重跑"
        rm -rf "$pileup_dir"
    elif [[ "$FORCE" = true ]] || [[ "$FORCE_PILEUP" = true ]]; then
        rm -rf "$pileup_dir"
        log "[B2] FORCE: 已删除旧 pileup $sid"
    fi

    log "[B2] START: $sid"

    if "$PYTHON" scripts/run_delayed_qc_pileup.py \
            --config "$CONFIG" \
            --samples "$sid" \
            --jobs 1 \
            >> "$b2_log" 2>&1; then
        log "[B2] DONE: $sid"
        cp "${bridge_dir}/.bridge_hash" "${pileup_dir}/.bridge_hash" 2>/dev/null || true
        cp "${bridge_dir}/.bridge_hash" "${pileup_dir}/.barcode_hash" 2>/dev/null || true
    else
        log "[B2] FAIL: $sid (见 $b2_log)"
        return 1
    fi
    return 0
}

export -f run_b2 check_pileup_stale log compute_bridge_hash write_bridge_hash
export OUT_DIR CONFIG PYTHON LOG_DIR FORCE FORCE_PILEUP

# ── 调度 ─────────────────────────────────────────────────────────────────────

B1_OK=0; B1_FAIL=0
B2_OK=0; B2_FAIL=0

B2_PIDS=(); B2_SID_FOR_PID=(); B2_ACTIVE=0

for sid in "${ALL_SIDS[@]}"; do
    if run_b1 "$sid"; then
        B1_OK=$((B1_OK + 1))
    else
        B1_FAIL=$((B1_FAIL + 1))
        log "[SKIP B2] $sid: B1 失败，跳过 pileup"
        continue
    fi

    if [[ "$SKIP_PILEUP" = true ]]; then
        continue
    fi

    while [[ "$B2_ACTIVE" -ge "$B2_JOBS" ]]; do
        for i in "${!B2_PIDS[@]}"; do
            if ! kill -0 "${B2_PIDS[$i]}" 2>/dev/null; then
                wait "${B2_PIDS[$i]}" 2>/dev/null; local_rc=$?
                if [[ $local_rc -eq 0 ]]; then
                    log "[B2] DONE: ${B2_SID_FOR_PID[$i]}"
                    B2_OK=$((B2_OK + 1))
                else
                    log "[B2] FAIL: ${B2_SID_FOR_PID[$i]}"
                    B2_FAIL=$((B2_FAIL + 1))
                fi
                unset "B2_PIDS[$i]" "B2_SID_FOR_PID[$i]"
                B2_ACTIVE=$((B2_ACTIVE - 1))
            fi
        done
        B2_PIDS=("${B2_PIDS[@]}")
        B2_SID_FOR_PID=("${B2_SID_FOR_PID[@]}")
        sleep 3
    done

    log "[B2] LAUNCH: $sid"
    run_b2 "$sid" &
    B2_PIDS+=($!); B2_SID_FOR_PID+=("$sid"); B2_ACTIVE=$((B2_ACTIVE + 1))
done

for i in "${!B2_PIDS[@]}"; do
    wait "${B2_PIDS[$i]}" 2>/dev/null; local_rc=$?
    if [[ $local_rc -eq 0 ]]; then
        log "[B2] DONE: ${B2_SID_FOR_PID[$i]}"
        B2_OK=$((B2_OK + 1))
    else
        log "[B2] FAIL: ${B2_SID_FOR_PID[$i]}"
        B2_FAIL=$((B2_FAIL + 1))
    fi
done

log "================================================================"
log " Phase B 完成"
log " B1 (QC):     ${B1_OK} ok, ${B1_FAIL} failed"
log " B2 (pileup): ${B2_OK} ok, ${B2_FAIL} failed"
if [[ "$SKIP_PILEUP" = true ]]; then
    log " (B2 已跳过: --skip-pileup)"
fi
log " 日志目录: $LOG_DIR"
log "================================================================"
