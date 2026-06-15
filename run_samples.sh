#!/bin/bash
###############################################################################
# run_samples.sh — 多样本并行流水线
#
# 设计:
#   - Python 阶段串行（GPU 限制）；R 阶段并行（默认最多 6 路）
#   - 每样本、每步骤独立 checkpoint → 并行时无竞争，单样本失败不影响其他
#   - 启动时自动从现有产物初始化 checkpoint（无缝衔接旧结果）
#   - --from <step>    清除该步骤及后续所有 checkpoint，从该步骤重跑
#   - --only <s1,s2>  仅强制重跑指定步骤（不必连续），其余全部跳过
#   - 默认（无参数）  断点续跑：已完成的步骤自动跳过
#
# 步骤名（顺序）:
#   python_phase0  pileup  bridge  lineage  references  pre_cnv
#   infercnv  infercnv_score  aucell  report  pan_leuko
#
# 用法:
#   bash run_samples.sh                                  # 全量，断点续跑
#   bash run_samples.sh --samples SID1,SID2              # 仅跑指定样本
#   bash run_samples.sh --from lineage                   # 从 lineage 重跑（及后续）
#   bash run_samples.sh --only aucell,report             # 仅重跑 aucell 和 report
#   bash run_samples.sh --from lineage --samples SID1    # 组合
#   bash run_samples.sh --skip-python --from lineage     # 跳过 Python 阶段
#   bash run_samples.sh --max-parallel 4                 # 限制 R 并行数
#   bash run_samples.sh --detach                         # 后台运行，agent 超时不影响
#   SCRNA_CONFIG_PATH=configs/batch.yaml bash run_samples.sh --from report
#
# Agent 使用建议:
#   加 --detach 后脚本立即返回 PID + log 路径，流水线在独立 session 里继续运行，
#   agent 超时或被 kill 均不影响。后续可 tail -f <log> 或 kill -0 <pid> 检查状态。
###############################################################################

set -euo pipefail

# 在 shift 消耗 $@ 之前保存，供 --detach 重启时重建参数
ORIG_ARGS=("$@")

# ---------------------------------------------------------------------------
# Step catalog
# ---------------------------------------------------------------------------
STEPS_ORDER=(python_phase0 pileup bridge lineage references pre_cnv infercnv infercnv_score aucell report pan_leuko)
PYTHON_STEPS=(python_phase0 pileup)
R_STEPS=(bridge lineage references pre_cnv infercnv infercnv_score aucell report pan_leuko)

r_script_for() {
    case "$1" in
        bridge)         echo "R/01_bridge.R" ;;
        lineage)        echo "R/02_lineage_scoring.R" ;;
        references)     echo "R/03_fetch_references.R" ;;
        pre_cnv)        echo "R/04_pre_cnv_profiling.R" ;;
        infercnv)       echo "R/05_run_infercnv.R" ;;
        infercnv_score) echo "R/06_infercnv_scoring.R" ;;
        aucell)         echo "R/07_run_aucell.R" ;;
        report)         echo "R/08_clinical_report.R" ;;
        pan_leuko)      echo "R/09_pan_leuko.R" ;;
        *) echo "[BUG] 未知 R 步骤: $1" >&2; return 1 ;;
    esac
}

step_index() {
    local target="$1" i=0
    for s in "${STEPS_ORDER[@]}"; do
        [[ "$s" == "$target" ]] && { echo "$i"; return 0; }
        i=$((i + 1))
    done
    echo -1
}

# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
SAMPLES_FILTER=""
FROM_STEP=""
ONLY_STEPS=""
MAX_PARALLEL=6
MAX_PILEUP_PARALLEL=1   # cellsnp-lite 默认串行; 大批量用 --max-pileup-parallel N 提速
SKIP_PYTHON=false
DETACH=false

while [[ $# -gt 0 ]]; do
    case $1 in
        --samples)             SAMPLES_FILTER="${2:?--samples requires a comma-separated SID list}"; shift ;;
        --from)                FROM_STEP="${2:?--from requires a step name}"; shift ;;
        --only)                ONLY_STEPS="${2:?--only requires a comma-separated step list}"; shift ;;
        --max-parallel)        MAX_PARALLEL="${2:?--max-parallel requires a value}"; shift ;;
        --max-pileup-parallel) MAX_PILEUP_PARALLEL="${2:?--max-pileup-parallel requires a value}"; shift ;;
        --skip-python)         SKIP_PYTHON=true ;;
        --detach)              DETACH=true ;;
        *) echo "[ERR] Unknown flag: $1" >&2
           echo "  用法: bash run_samples.sh [--samples S1,S2] [--from <step>] [--only <s1,s2>] [--max-parallel N] [--max-pileup-parallel N] [--skip-python] [--detach]" >&2
           exit 1 ;;
    esac
    shift
done

if [[ -n "$FROM_STEP" && -n "$ONLY_STEPS" ]]; then
    echo "[ERR] --from 和 --only 不能同时使用" >&2; exit 1
fi

_validate_step() {
    local s="$1"
    if [[ $(step_index "$s") -lt 0 ]]; then
        echo "[ERR] 未知步骤名: '$s'" >&2
        echo "      合法步骤: ${STEPS_ORDER[*]}" >&2
        exit 1
    fi
}
[[ -n "$FROM_STEP" ]] && _validate_step "$FROM_STEP"
if [[ -n "$ONLY_STEPS" ]]; then
    IFS=',' read -ra _OA <<< "$ONLY_STEPS"
    for _s in "${_OA[@]}"; do _validate_step "$_s"; done
fi

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------
if [[ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate sc_env 2>/dev/null || true
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
export SCRNA_REPO_ROOT="$SCRIPT_DIR"

RSCRIPT="$HOME/miniconda3/envs/sc_env/bin/Rscript"
PYTHON="$HOME/miniconda3/envs/sc_env/bin/python"
CONFIG="${SCRNA_CONFIG_PATH:-${V10_CONFIG_PATH:-configs/run_config.yaml}}"
export SCRNA_CONFIG_PATH="$CONFIG"
export V10_CONFIG_PATH="$CONFIG"

# ---------------------------------------------------------------------------
# Read config & resolve sample list
# ---------------------------------------------------------------------------
readarray -t _INFO < <(
    _CFG="$CONFIG" _FILT="$SAMPLES_FILTER" "$PYTHON" - <<'PY'
import os, sys
sys.path.insert(0, os.path.join(os.environ['SCRNA_REPO_ROOT'], 'python'))
from config_utils import load_config

cfg = load_config(os.environ['_CFG'])
keep = {s for s in os.environ.get('_FILT', '').split(',') if s}
samples = cfg['samples']
if keep:
    samples = [s for s in samples if s['id'] in keep]
    missing = keep - {s['id'] for s in samples}
    if missing:
        print(f"[ERR] 样本不在 config 中: {', '.join(sorted(missing))}", file=sys.stderr)
        sys.exit(1)
if not samples:
    print("[ERR] 无可运行样本", file=sys.stderr)
    sys.exit(1)

print(cfg['out_dir'])
print(cfg['output']['reports_dirname'])
print(str(cfg.get('pipeline_flags', {}).get('run_pileup_before_r', False)).lower())
for s in samples:
    print(s['id'])
PY
)

OUT_DIR="${_INFO[0]}"
REPORTS_DIRNAME="${_INFO[1]}"
RUN_PILEUP="${_INFO[2]}"
SAMPLE_IDS=("${_INFO[@]:3}")
N_SAMPLES="${#SAMPLE_IDS[@]}"

LOG_DIR="${OUT_DIR}/.run_logs"
mkdir -p "$LOG_DIR"
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
# 若父进程（--detach 模式）已传入 MASTER_LOG，直接复用同一文件；否则新建
MASTER_LOG="${MASTER_LOG:-${LOG_DIR}/run_${TIMESTAMP}.log}"

# 有终端时同时打印；无终端（setsid 子进程）时仅写文件，避免双重写入
# 注意: 不能写 [[ -t 1 ]] && echo "$msg" — set -e 会在 [[ -t 1 ]] 返回 false 时退出
log() {
    local msg="[$(date '+%H:%M:%S')] $*"
    echo "$msg" >> "$MASTER_LOG"
    if [[ -t 1 ]]; then echo "$msg"; fi
}

# ---------------------------------------------------------------------------
# --detach: 在新 session 里重新启动自己，立即返回 PID
#
# 原理: setsid 将子进程置于独立 session，不在 agent 的 process group 内。
# 之后 agent 超时、被 kill、或 terminal 关闭均不影响子 session 里的流水线。
# ---------------------------------------------------------------------------
if [[ "$DETACH" == true ]]; then
    PID_FILE="${LOG_DIR}/run_${TIMESTAMP}.pid"
    # 重建参数：去掉 --detach，其他全部保留
    _relaunch=()
    for _a in "${ORIG_ARGS[@]}"; do
        [[ "$_a" == "--detach" ]] || _relaunch+=("$_a")
    done
    # setsid: 新 session → 与 agent process group 完全隔离
    # stdout/stderr 均接入 MASTER_LOG；子进程的 log() 见 [[ -t 1 ]]=false，不会双写
    export MASTER_LOG
    setsid bash "$0" "${_relaunch[@]}" </dev/null >>"$MASTER_LOG" 2>&1 &
    _dpid=$!
    echo "$_dpid" > "$PID_FILE"
    echo "[DETACH] PID     : $_dpid"
    echo "[DETACH] Log     : $MASTER_LOG"
    echo "[DETACH] PID file: $PID_FILE"
    echo "[DETACH] Monitor : tail -f $MASTER_LOG"
    echo "[DETACH] Status  : kill -0 $_dpid 2>/dev/null && echo running || echo done"
    exit 0
fi

_mode="resume (断点续跑)"
[[ -n "$FROM_STEP" ]]  && _mode="--from $FROM_STEP  (cascade-clear 后续 checkpoint)"
[[ -n "$ONLY_STEPS" ]] && _mode="--only $ONLY_STEPS  (仅重跑指定步骤)"

log "============================================================"
log "  run_samples.sh  |  $(date '+%Y-%m-%d %H:%M:%S')"
log "  Config    : $CONFIG"
log "  Output    : $OUT_DIR"
log "  Samples   : $N_SAMPLES → ${SAMPLE_IDS[*]}"
log "  Pileup    : $RUN_PILEUP  |  Max-parallel R: $MAX_PARALLEL  |  Max-pileup-parallel: $MAX_PILEUP_PARALLEL"
log "  Mode      : $_mode"
log "============================================================"

# ---------------------------------------------------------------------------
# Checkpoint helpers  (per-sample: ${OUT_DIR}/${SID}/.checkpoints/${step}.done)
# ---------------------------------------------------------------------------
ckpt_dir_for()  { echo "${OUT_DIR}/$1/.checkpoints"; }
ckpt_file_for() { echo "${OUT_DIR}/$1/.checkpoints/$2.done"; }

mark_done() {
    local d; d="$(ckpt_dir_for "$1")"
    mkdir -p "$d"
    touch "$d/$2.done"
}

is_done() { [[ -f "$(ckpt_file_for "$1" "$2")" ]]; }

bridge_ready() {
    local sid_dir="${OUT_DIR}/$1"
    [[ -s "${sid_dir}/bridge/matrix.mtx.gz" ]] || return 1
    [[ -s "${sid_dir}/bridge/features.tsv.gz" ]] || return 1
    [[ -s "${sid_dir}/bridge/barcodes.tsv.gz" ]] || return 1
    [[ -s "${sid_dir}/bridge/metadata.csv" ]] || return 1
    [[ -s "${sid_dir}/bridge/.bridge_hash" ]] || return 1
    return 0
}

pileup_ready() {
    local sid_dir="${OUT_DIR}/$1"
    [[ -s "${sid_dir}/pileup/phased/df_allele.tsv.gz" ]] || return 1
    [[ -s "${sid_dir}/bridge/.bridge_hash" ]] || return 1
    [[ -s "${sid_dir}/pileup/.bridge_hash" ]] || return 1
    cmp -s "${sid_dir}/bridge/.bridge_hash" "${sid_dir}/pileup/.bridge_hash" || return 1
    return 0
}

stale_pileup_present() {
    local sid_dir="${OUT_DIR}/$1"
    [[ -s "${sid_dir}/pileup/phased/df_allele.tsv.gz" ]] || return 1
    pileup_ready "$1" && return 1
    return 0
}

validate_existing_checkpoints() {
    local sid="$1"
    if is_done "$sid" python_phase0 && ! bridge_ready "$sid"; then
        rm -f "$(ckpt_file_for "$sid" python_phase0)"
        log "[CKPT] $sid: removed stale python_phase0 checkpoint (bridge incomplete or missing hash)"
    fi
    if is_done "$sid" pileup && ! pileup_ready "$sid"; then
        rm -f "$(ckpt_file_for "$sid" pileup)"
        log "[CKPT] $sid: removed stale pileup checkpoint (missing output or bridge hash mismatch)"
    fi
}

cascade_clear() {
    local sid="$1" from_step="$2"
    local from_idx; from_idx=$(step_index "$from_step")
    local i=0
    for s in "${STEPS_ORDER[@]}"; do
        [[ $i -ge $from_idx ]] && rm -f "$(ckpt_file_for "$sid" "$s")"
        i=$((i + 1))
    done
    log "[CKPT] $sid: 已清除 '$from_step' 及后续 checkpoint"
}

# ---------------------------------------------------------------------------
# Bootstrap: 从现有产物初始化缺失的 checkpoint（平滑迁移旧结果）
# 仅在 is_done 返回 false 时写入，不覆盖已有 checkpoint
# ---------------------------------------------------------------------------
bootstrap_checkpoints() {
    local sid="$1"
    local sid_dir="${OUT_DIR}/${sid}"
    mkdir -p "$(ckpt_dir_for "$sid")"

    if bridge_ready "$sid" && ! is_done "$sid" python_phase0; then
        mark_done "$sid" python_phase0
        log "[BOOT] $sid: python_phase0 (complete bridge exists)"
    fi
    if pileup_ready "$sid" && ! is_done "$sid" pileup; then
        mark_done "$sid" pileup
        log "[BOOT] $sid: pileup (df_allele exists and bridge hash matches)"
    fi
    # 有最终 report PDF → 视所有 R 步骤均已完成
    if ls "${sid_dir}/${REPORTS_DIRNAME}/report_"*.pdf 1>/dev/null 2>&1; then
        local any_new=false
        for step in "${R_STEPS[@]}"; do
            if ! is_done "$sid" "$step"; then
                mark_done "$sid" "$step"
                any_new=true
            fi
        done
        if [[ "$any_new" == true ]]; then log "[BOOT] $sid: 所有 R 步骤 (report PDF exists)"; fi
    fi
}

# ---------------------------------------------------------------------------
# Single-sample temp config
# ---------------------------------------------------------------------------
write_temp_config() {
    local sid="$1" dest="$2"
    _CFG="$CONFIG" _SID="$sid" _DEST="$dest" "$PYTHON" - <<'PY'
import os, sys, yaml
sys.path.insert(0, os.path.join(os.environ['SCRNA_REPO_ROOT'], 'python'))
from config_utils import load_config
cfg = load_config(os.environ['_CFG'])
sid = os.environ['_SID']
cfg['samples'] = [s for s in cfg['samples'] if s['id'] == sid]
if not cfg['samples']:
    raise SystemExit(f"样本不在 config 中: {sid}")
with open(os.environ['_DEST'], 'w', encoding='utf-8') as fh:
    yaml.safe_dump(cfg, fh, default_flow_style=False, allow_unicode=True, sort_keys=False)
PY
}

# ---------------------------------------------------------------------------
# Pre-flight: bootstrap → cascade-clear
# ---------------------------------------------------------------------------
log "--- 初始化 checkpoint ---"
for SID in "${SAMPLE_IDS[@]}"; do
    bootstrap_checkpoints "$SID"
    validate_existing_checkpoints "$SID"
done
if [[ -n "$FROM_STEP" ]]; then
    log "--- cascade-clear from '$FROM_STEP' ---"
    for SID in "${SAMPLE_IDS[@]}"; do
        cascade_clear "$SID" "$FROM_STEP"
    done
fi

# ---------------------------------------------------------------------------
# Python phase (serial across all selected samples)
# ---------------------------------------------------------------------------
PY_FAILED=()

_run_python_step() {
    local step="$1" sid="$2"
    local slog="${LOG_DIR}/py_${step}_${sid}.log"
    local tcfg="${LOG_DIR}/_tmp_py_${sid}.yaml"

    # Decide: run or skip?
    if [[ -n "$ONLY_STEPS" ]]; then
        if [[ ",$ONLY_STEPS," != *",$step,"* ]]; then
            log "[SKIP] $step | $sid"
            return 0
        fi
        # in ONLY list → force run (ignore checkpoint)
    elif is_done "$sid" "$step"; then
        log "[SKIP:done] $step | $sid"
        return 0
    fi

    log "[START] $step | $sid"
    write_temp_config "$sid" "$tcfg"

    local rc=0
    case "$step" in
        python_phase0)
            SCRNA_CONFIG_PATH="$tcfg" V10_CONFIG_PATH="$tcfg" \
                "$PYTHON" python/00_main.py >> "$slog" 2>&1 || rc=$?
            ;;
        pileup)
            SCRNA_CONFIG_PATH="$tcfg" V10_CONFIG_PATH="$tcfg" \
                "$PYTHON" python/05_pileup_main.py --sample-id "$sid" >> "$slog" 2>&1 || rc=$?
            ;;
    esac
    rm -f "$tcfg"

    if [[ $rc -eq 0 ]]; then
        if [[ "$step" == "python_phase0" ]] && ! bridge_ready "$sid"; then
            log "[FAIL] $step | $sid  → bridge incomplete after Phase0"
            return 1
        fi
        if [[ "$step" == "pileup" ]] && ! pileup_ready "$sid"; then
            log "[FAIL] $step | $sid  → pileup missing or bridge hash mismatch"
            return 1
        fi
        mark_done "$sid" "$step"
        log "[DONE] $step | $sid"
        return 0
    else
        log "[FAIL] $step | $sid  → $slog"
        return 1
    fi
}

if [[ "$SKIP_PYTHON" == false ]]; then
    log "========== Python 阶段 =========="
    log "  phase0 串行 (h5 缓存读取, 单 GPU) | pileup 最多 ${MAX_PILEUP_PARALLEL} 路并行 (cellsnp-lite 各占 ~8 核)"

    # ── 串行 phase0 ─────────────────────────────────────────────────────
    PHASE0_OK_SIDS=()
    for SID in "${SAMPLE_IDS[@]}"; do
        if _run_python_step python_phase0 "$SID"; then
            PHASE0_OK_SIDS+=("$SID")
        else
            PY_FAILED+=("$SID")
        fi
    done

    # ── 并行 pileup (仅 phase0 通过的样本) ─────────────────────────────
    if [[ "$RUN_PILEUP" == "true" && ${#PHASE0_OK_SIDS[@]} -gt 0 ]]; then
        PILEUP_PIDS=()
        PILEUP_SID_FOR_PID=()
        PILEUP_ACTIVE=0

        # 收割任一已退出的后台 pileup, 更新 PY_FAILED / 活跃计数
        _reap_pileup_slot() {
            local i sid rc
            for i in "${!PILEUP_PIDS[@]}"; do
                if ! kill -0 "${PILEUP_PIDS[$i]}" 2>/dev/null; then
                    rc=0
                    wait "${PILEUP_PIDS[$i]}" 2>/dev/null || rc=$?
                    sid="${PILEUP_SID_FOR_PID[$i]}"
                    if [[ $rc -eq 0 ]]; then
                        log "[PILEUP:DONE] $sid"
                    else
                        log "[WARN] $sid: pileup 失败 → R 阶段将跳过（防 expression-only Numbat 退化）"
                        PY_FAILED+=("$sid")
                    fi
                    unset 'PILEUP_PIDS[i]' 'PILEUP_SID_FOR_PID[i]'
                    PILEUP_ACTIVE=$((PILEUP_ACTIVE - 1))
                fi
            done
            # 重整数组下标避免空洞
            PILEUP_PIDS=("${PILEUP_PIDS[@]}")
            PILEUP_SID_FOR_PID=("${PILEUP_SID_FOR_PID[@]}")
        }

        # 等到至少一个 slot 空出来
        # 注: 用 if/then 而非 `[[ ]] && sleep` —— 后者在 while 体里若 [[ ]] 假,
        # while 整体返回 1, set -e 会直接退出脚本 (bash 5.2 行为已验证).
        _wait_pileup_slot() {
            while [[ $PILEUP_ACTIVE -ge $MAX_PILEUP_PARALLEL ]]; do
                _reap_pileup_slot
                if [[ $PILEUP_ACTIVE -ge $MAX_PILEUP_PARALLEL ]]; then
                    sleep 2
                fi
            done
        }

        for SID in "${PHASE0_OK_SIDS[@]}"; do
            _wait_pileup_slot
            log "[PILEUP:LAUNCH] $SID  (slot $((PILEUP_ACTIVE + 1))/$MAX_PILEUP_PARALLEL)"
            (_run_python_step pileup "$SID") &
            PILEUP_PIDS+=($!)
            PILEUP_SID_FOR_PID+=("$SID")
            PILEUP_ACTIVE=$((PILEUP_ACTIVE + 1))
        done

        # 排空剩余 (同上, 用 if/then 避开 set -e 陷阱)
        while [[ $PILEUP_ACTIVE -gt 0 ]]; do
            _reap_pileup_slot
            if [[ $PILEUP_ACTIVE -gt 0 ]]; then
                sleep 2
            fi
        done
    fi

    if [[ ${#PY_FAILED[@]} -gt 0 ]]; then
        log "[WARN] Python 失败样本（已从 R 阶段排除）: ${PY_FAILED[*]}"
    fi
else
    log "Python 阶段已跳过 (--skip-python)"
fi

# ---------------------------------------------------------------------------
# scVI OOD shadow 打分（Python 之后、R 之前）—— 写 sidecar <sid>/scvi_ood/scores.csv，
# 供 R/06 detector_scvi_ood + page5 审计页「scVI 距离」排除列读取。独立 scvi-spikein env。
# shadow：失败只 warn、不计入 PY_FAILED、不影响 R 阶段（审计页降级显示「—」）。
#
# 新鲜度（review 001-codex BLOCKING 3）：只在 sidecar 存在 *且* 其旁的 .bridge_hash 与
# 当前 bridge/.bridge_hash 一致时才跳过——镜像 pileup 的 bridge-hash 校验。bridge 刷新
# （--from python_phase0 / CellBender 重跑 / barcode 过滤变更）后 hash 失配 → 重算，避免
# page5 按 barcode join 到旧 bridge 宇宙的陈旧距离。03c --mode score 自身删旧 scores.csv
# 后重算，跑成功再把 bridge hash 盖到 scvi_ood/.bridge_hash。--only 定向重跑时整段跳过。
# ---------------------------------------------------------------------------
SCVI_PYTHON="${SCVI_PYTHON:-$HOME/miniconda3/envs/scvi-spikein/bin/python}"
if [[ -n "$ONLY_STEPS" ]]; then
    log "[scvi_ood] --only 模式：跳过 scVI sidecar 阶段"
elif [[ -x "$SCVI_PYTHON" ]]; then
    log "========== scVI OOD shadow 打分 (sidecar, bridge-hash 校验) =========="
    for SID in "${SAMPLE_IDS[@]}"; do
        _scvi_skip=false
        for _f in "${PY_FAILED[@]}"; do [[ "$SID" == "$_f" ]] && _scvi_skip=true; done
        [[ "$_scvi_skip" == true ]] && continue
        if ! bridge_ready "$SID"; then
            log "[scvi_ood:SKIP] $SID (bridge 未就绪)"; continue
        fi
        _scvi_scores="${OUT_DIR}/${SID}/scvi_ood/scores.csv"
        _bridge_hash="${OUT_DIR}/${SID}/bridge/.bridge_hash"
        _scvi_hash="${OUT_DIR}/${SID}/scvi_ood/.bridge_hash"
        if [[ -s "$_scvi_scores" && -s "$_scvi_hash" && -s "$_bridge_hash" ]] \
              && cmp -s "$_scvi_hash" "$_bridge_hash"; then
            log "[scvi_ood:SKIP] $SID (sidecar 与当前 bridge hash 一致)"; continue
        fi
        _scvi_cfg="${LOG_DIR}/_tmp_scvi_${SID}.yaml"
        write_temp_config "$SID" "$_scvi_cfg"
        if SCRNA_CONFIG_PATH="$_scvi_cfg" V10_CONFIG_PATH="$_scvi_cfg" \
              "$SCVI_PYTHON" python/03c_scvi_ood.py --mode score --config "$_scvi_cfg" \
              >> "${LOG_DIR}/scvi_ood_${SID}.log" 2>&1; then
            # 盖 bridge hash，标记 sidecar 对应当前 bridge 宇宙（下次一致即跳过）
            [[ -s "$_scvi_scores" && -s "$_bridge_hash" ]] && cp -f "$_bridge_hash" "$_scvi_hash"
            log "[scvi_ood:DONE] $SID"
        else
            log "[scvi_ood:WARN] $SID 非致命失败 → ${LOG_DIR}/scvi_ood_${SID}.log（审计页 scVI 列显示「—」）"
        fi
        rm -f "$_scvi_cfg"
    done
else
    log "[scvi_ood] SCVI_PYTHON 不存在($SCVI_PYTHON) — 跳过 shadow scVI（审计页 scVI 列显示「—」）"
fi

# ---------------------------------------------------------------------------
# R phase runner (runs in background subshell, one per sample)
# ---------------------------------------------------------------------------
run_r_for_sample() {
    local SID="$1"
    local slog="${LOG_DIR}/r_${SID}.log"
    local tcfg="${LOG_DIR}/_tmp_r_${SID}.yaml"

    {
        echo "=== R pipeline | $SID | $(date '+%Y-%m-%d %H:%M:%S') ==="
        echo "    Config: $CONFIG"
        echo "    Mode  : $_mode"
    } >> "$slog"

    # Bridge must exist before any R step
    if ! bridge_ready "$SID"; then
        echo "[SKIP] $SID: bridge 不完整或缺少 hash，跳过 R 阶段" >> "$slog"
        echo "[SKIP] $SID: bridge 不完整" >&2
        return 1
    fi
    if stale_pileup_present "$SID"; then
        echo "[SKIP] $SID: pileup 与当前 bridge hash 不匹配，跳过 R 阶段" >> "$slog"
        echo "[SKIP] $SID: stale pileup" >&2
        return 1
    fi

    write_temp_config "$SID" "$tcfg"
    export SCRNA_CONFIG_PATH="$tcfg" V10_CONFIG_PATH="$tcfg"

    local any_fail=false

    for step in "${R_STEPS[@]}"; do
        local rscript; rscript=$(r_script_for "$step")

        # Decide: run or skip?
        local do_run=true
        if [[ -n "$ONLY_STEPS" ]]; then
            [[ ",$ONLY_STEPS," != *",$step,"* ]] && do_run=false
        elif is_done "$SID" "$step"; then
            do_run=false
        fi

        if [[ "$do_run" == false ]]; then
            echo "[SKIP] $step" >> "$slog"
            continue
        fi

        echo "[START] $step  $(date '+%H:%M:%S')" >> "$slog"
        if "$RSCRIPT" "$rscript" >> "$slog" 2>&1; then
            mark_done "$SID" "$step"
            echo "[DONE]  $step  $(date '+%H:%M:%S')" >> "$slog"
        else
            echo "[FAIL]  $step  $(date '+%H:%M:%S')" >> "$slog"
            any_fail=true
            break
        fi
    done

    rm -f "$tcfg"

    if [[ "$any_fail" == true ]]; then
        echo "=== FAILED: $SID ===" >> "$slog"
        return 1
    fi
    echo "=== DONE: $SID | $(date '+%H:%M:%S') ===" >> "$slog"
    return 0
}

# ---------------------------------------------------------------------------
# R phase (parallel, throttled)
# ---------------------------------------------------------------------------
log "========== R 阶段 (并行，最多 ${MAX_PARALLEL} 路) =========="

# Exclude Python-failed samples
R_SIDS=()
for SID in "${SAMPLE_IDS[@]}"; do
    _skip=false
    for _f in "${PY_FAILED[@]}"; do
        [[ "$SID" == "$_f" ]] && { _skip=true; break; }
    done
    [[ "$_skip" == false ]] && R_SIDS+=("$SID")
done

R_OK=0
R_FAIL=0
PIDS=()
SID_OF=()
ACTIVE=0

for SID in "${R_SIDS[@]}"; do
    # Throttle: wait for a slot
    while [[ $ACTIVE -ge $MAX_PARALLEL ]]; do
        for i in "${!PIDS[@]}"; do
            if ! kill -0 "${PIDS[$i]}" 2>/dev/null; then
                RC=0; wait "${PIDS[$i]}" 2>/dev/null || RC=$?
                if [[ $RC -eq 0 ]]; then
                    log "[R:DONE] ${SID_OF[$i]}"
                    R_OK=$((R_OK + 1))
                else
                    log "[R:FAIL] ${SID_OF[$i]}  →  ${LOG_DIR}/r_${SID_OF[$i]}.log"
                    R_FAIL=$((R_FAIL + 1))
                fi
                unset 'PIDS[$i]' 'SID_OF[$i]'
                ACTIVE=$((ACTIVE - 1))
            fi
        done
        PIDS=("${PIDS[@]}")
        SID_OF=("${SID_OF[@]}")
        sleep 2
    done

    log "[R:LAUNCH] $SID  (slot $((ACTIVE + 1))/$MAX_PARALLEL)"
    run_r_for_sample "$SID" &
    PIDS+=($!)
    SID_OF+=("$SID")
    ACTIVE=$((ACTIVE + 1))
done

# Drain remaining
for i in "${!PIDS[@]}"; do
    RC=0; wait "${PIDS[$i]}" 2>/dev/null || RC=$?
    if [[ $RC -eq 0 ]]; then
        log "[R:DONE] ${SID_OF[$i]}"
        R_OK=$((R_OK + 1))
    else
        log "[R:FAIL] ${SID_OF[$i]}  →  ${LOG_DIR}/r_${SID_OF[$i]}.log"
        R_FAIL=$((R_FAIL + 1))
    fi
done

# ---------------------------------------------------------------------------
# 临床基因组学（队列级）——所有 per-sample R 步骤完成后跑一次：突变 panel + fusion，
# 自动出 clinical_genomics.pdf（内部按 config 遍历样本 + 患者 pool）。只读预处理已产出的
# BAM / Chimeric.out.junction（不跑 STAR）。非致命。--only 模式（定向重跑特定步骤）跳过。
# ---------------------------------------------------------------------------
if [[ -z "$ONLY_STEPS" ]]; then
    log "========== 临床基因组学 (队列级 mutation + fusion) =========="
    _cg_args=(--config "$CONFIG" --out-root "$OUT_DIR")
    [[ -n "$SAMPLES_FILTER" ]] && _cg_args+=(--samples "$SAMPLES_FILTER")
    if bash scripts/ops/run_clinical_genomics.sh "${_cg_args[@]}" \
          >> "${LOG_DIR}/clinical_genomics.log" 2>&1; then
        log "[clinical_genomics:DONE] → ${LOG_DIR}/clinical_genomics.log"
    else
        log "[clinical_genomics:WARN] 非致命失败 → ${LOG_DIR}/clinical_genomics.log"
    fi
fi

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
log ""
log "============================================================"
log "  完成  |  $(date '+%Y-%m-%d %H:%M:%S')"
if [[ ${#PY_FAILED[@]} -gt 0 ]]; then
    log "  Python 失败: ${#PY_FAILED[@]}  (${PY_FAILED[*]})"
else
    log "  Python 阶段: OK"
fi
log "  R 完成: $R_OK / ${#R_SIDS[@]}  |  R 失败: $R_FAIL"
log "  Reports: ${OUT_DIR}/*/${REPORTS_DIRNAME}/"
log "  日志:    ${LOG_DIR}/"
log "  Master:  ${MASTER_LOG}"
log "============================================================"

_total_fail=$((${#PY_FAILED[@]} + R_FAIL))
[[ $_total_fail -gt 0 ]] && exit 1
exit 0
