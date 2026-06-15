#!/bin/bash
# Phase A: 重型预处理 — BAM (STARsolo) + CellBender 两路并行
#
# 用法:
#   bash run_preprocess.sh                            # 处理 sample_data_map.tsv 中所有有数据的样本
#   bash run_preprocess.sh --batch 2026wk18           # 只处理指定批次
#   bash run_preprocess.sh --samples SID1,SID2        # 只处理指定样本
#   bash run_preprocess.sh --check                    # 只验证产物完整性
#   bash run_preprocess.sh --force                    # 忽略已有产物，强制重跑
#   bash run_preprocess.sh --skip-chimeric            # 不跑 fusion chimeric 产线 3
#
#   产线 3 (CPU): fastq R2 → plain-STAR chimeric → Chimeric.out.junction（fusion 全自动；
#                 报告阶段 clinical_genomics 只读此产物，绝不在报告时跑 STAR）
#
# 两路独立产线（互不依赖，真正并行）:
#   产线 1 (CPU): fastq_dir → STAR BAM + .bai
#   产线 2 (GPU): matrix_raw → CellBender filtered h5
#
# 依赖:
#   - STAR (sc_env)
#   - samtools (sc_env)
#   - cellbender (sc_env, via python/00_main.py --cellbender-only)
#   - sample_data_map.tsv (位置: $SAMPLE_DATA_MAP 或 /path/to/scRNA-samples/sample_data_map.tsv)

set -euo pipefail

# STARsolo --outBAMsortingBinsN 300 × --runThreadN 16 + dapu CB_UMI_Complex 在 systemd
# 默认 1024 软上限下会触发 BAMsort fopen 失败（ops_launch 的 setsid 子壳从 user@.service
# 继承 1024，不是登录 shell 的 1048576）。提前抬到 65536（硬上限远高于此）。
ulimit -n 65536 || true

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

MANIFEST_TSV="${SAMPLE_DATA_MAP:-/path/to/scRNA-samples/sample_data_map.tsv}"
# 4b-1 分层布局：STARsolo 真目录写到 /data（大 HDD，含 BAM + Solo.out 全套），
# /data2 侧每样本是一条 symlink 指向 /data 侧的样本目录（下游路径无需改）。
# 旧的 BAM/Solo.out 在 /data2 的零散 hybrid 状态由 run_bam() 内置的 swap 步骤
# 在样本重跑成功后一次性收尾（mv 旧目录到 .4b1_old.<ts> + ln -s 新 /data 侧）。
STARSOLO_OUT="${STARSOLO_OUT_DIR:-/path/to/starsolo_output/output}"
STARSOLO_LINK_DIR="${STARSOLO_LINK_DIR:-/path/to/starsolo_output/output}"
# 4b-1 三道闸（避免 /data2 被 _STARtmp 写满）：
#  闸 1：BAM_MAX_PARALLEL 默认 2（下面），双 dapu 同跑最坏 _STARtmp ≈ 400 GB
#  闸 2：--outTmpDir 显式指向 STAR_TMP_ROOT 下专用目录，跑完 STAR 自动清
#  闸 3：每次进 run_bam 前 pre-flight 检 /data2 可用空间 < STAR_TMP_FREE_GB 拒绝启动
STAR_TMP_ROOT="${STAR_TMP_ROOT:-/path/to/starsolo_output/_startmp}"
STAR_TMP_FREE_GB="${STAR_TMP_FREE_GB:-700}"
CONFIG="${SCRNA_CONFIG_PATH:-${V10_CONFIG_PATH:-configs/run_config.yaml}}"

STAR="$HOME/miniconda3/envs/sc_env/bin/STAR"
SAMTOOLS="$HOME/miniconda3/envs/bam_tools/bin/samtools"
PYTHON="$HOME/miniconda3/envs/sc_env/bin/python"

GENOME_DIR="/path/to/raw-matrices/GRCh38-2020-A/STAR_reference"
DAPU_WL1="/path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC1.tsv"
DAPU_WL2="/path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC2.tsv"
DAPU_WL3="/path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC3.tsv"
XY_WL1="/path/to/references/starsolo_whitelists/xingeyuan/bclist1"
XY_WL2="/path/to/references/starsolo_whitelists/xingeyuan/bclist2"
XY_WL3="/path/to/references/starsolo_whitelists/xingeyuan/bclist3"

BATCH=""
SAMPLES_FILTER=""
CHECK_ONLY=false
FORCE=false
MAX_CB_PARALLEL=2
BAM_MAX_PARALLEL=2     # 4b-1：从 4 砍到 2 —— STARsolo 4 路同跑会把 HDD seek 钉死
BAM_THREADS=16
SKIP_CHIMERIC=false       # fusion 全自动：默认在 STARsolo 后跑 plain-STAR chimeric（产线 3）
CHIMERIC_MAX_PARALLEL=2   # chimeric 同样吃 HDD seek，默认 2 路

while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --batch)              BATCH="$2"; shift ;;
        --samples)            SAMPLES_FILTER="$2"; shift ;;
        --check)              CHECK_ONLY=true ;;
        --force)              FORCE=true ;;
        --max-cb-parallel)    MAX_CB_PARALLEL="$2"; shift ;;
        --bam-parallel)       BAM_MAX_PARALLEL="$2"; shift ;;
        --bam-threads)        BAM_THREADS="$2"; shift ;;
        --skip-chimeric)      SKIP_CHIMERIC=true ;;
        --chimeric-parallel)  CHIMERIC_MAX_PARALLEL="$2"; shift ;;
        *) echo "[FATAL] Unknown flag: $1"; exit 1 ;;
    esac
    shift
done

# ── conda 环境 ──────────────────────────────────────────────────────────────
if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate sc_env 2>/dev/null || true
fi
export PATH="$HOME/miniconda3/envs/sc_env/bin:$PATH"

export SCRNA_CONFIG_PATH="$CONFIG"
export V10_CONFIG_PATH="$CONFIG"

TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOG_DIR="${STARSOLO_OUT}/../preprocess_logs"
mkdir -p "$LOG_DIR" "$STARSOLO_OUT"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${LOG_DIR}/preprocess_${TIMESTAMP}.log"; }

log "================================================================"
log " Phase A: 重型预处理 — BAM + CellBender"
log " Manifest : $MANIFEST_TSV"
log " Config   : $CONFIG"
log " Batch    : ${BATCH:-<all>}"
log " Samples  : ${SAMPLES_FILTER:-<all>}"
log " Check    : $CHECK_ONLY"
log " Force    : $FORCE"
log "================================================================"

# ── TSV 读取与样本过滤 ──────────────────────────────────────────────────────

if [[ ! -f "$MANIFEST_TSV" ]]; then
    log "[FATAL] sample_data_map.tsv 不存在: $MANIFEST_TSV"
    exit 2
fi

declare -A SAMPLE_MATRIX_RAW
declare -A SAMPLE_FASTQ_DIR
declare -A SAMPLE_PLATFORM
declare -A SAMPLE_BAM_SOURCE

while IFS=$'\001' read -r sid platform matrix_filtered matrix_raw bam_source bam_type \
                        fastq_dir pileup_dir rm_id disease sample_class viability \
                        batch ingest_date status source_disk notes; do
    [[ "$sid" == "SID" || -z "$sid" ]] && continue

    if [[ -n "$BATCH" && "$batch" != "$BATCH" ]]; then continue; fi

    if [[ -n "$SAMPLES_FILTER" ]]; then
        match=false
        IFS=',' read -ra SLIST <<< "$SAMPLES_FILTER"
        for _s in "${SLIST[@]}"; do [[ "$_s" == "$sid" ]] && match=true && break; done
        [[ "$match" = false ]] && continue
    fi

    [[ -n "$matrix_raw" ]] && SAMPLE_MATRIX_RAW["$sid"]="$matrix_raw"
    [[ -n "$fastq_dir" ]]  && SAMPLE_FASTQ_DIR["$sid"]="$fastq_dir"
    [[ -n "$platform" ]]   && SAMPLE_PLATFORM["$sid"]="$platform"
    [[ -n "$bam_source" ]] && SAMPLE_BAM_SOURCE["$sid"]="$bam_source"
done < <(awk 'NR>1{gsub(/\t/,"\001"); print}' "$MANIFEST_TSV")

CB_SIDS=()
BAM_SIDS=()
FASTQ_ONLY_SIDS=()
# 只有 matrix_raw 路径在磁盘上真实存在的样本才是 CB 候选；否则 CellBender 启动后立刻
# 找不到输入目录、silent-fail（python/00_main.py:run_cellbender_pipeline 不抛异常），
# 主脚本会误记 [CB] DONE。新样本首次跑时 STARsolo 还没产出，应落入 FASTQ_ONLY，
# 等 BAM 完成后由 CB-Solo（Phase B）兜底产出真正的 h5。
for sid in "${!SAMPLE_MATRIX_RAW[@]}"; do
    if [[ -d "${SAMPLE_MATRIX_RAW[$sid]}" ]]; then
        CB_SIDS+=("$sid")
    fi
done
for sid in "${!SAMPLE_FASTQ_DIR[@]}"; do
    BAM_SIDS+=("$sid")
    matrix_raw_path="${SAMPLE_MATRIX_RAW[$sid]:-}"
    if [[ -z "$matrix_raw_path" ]] || [[ ! -d "$matrix_raw_path" ]]; then
        FASTQ_ONLY_SIDS+=("$sid")
    fi
done

log "CellBender 候选 (已有 matrix_raw): ${#CB_SIDS[@]} 个样本"
log "BAM 候选:                          ${#BAM_SIDS[@]} 个样本"
log "FASTQ-only (需 Solo.out→CB):       ${#FASTQ_ONLY_SIDS[@]} 个样本"

# ── 完整性验证 ──────────────────────────────────────────────────────────────

OUT_DIR=$("$PYTHON" -c "
import sys; sys.path.insert(0, 'python')
from config_utils import load_config
print(load_config()['out_dir'])
" 2>/dev/null) || { log "[FATAL] 无法从 $CONFIG 解析 out_dir"; exit 2; }

check_cb_artifact() {
    local sid="$1"
    local h5="${OUT_DIR}/${sid}/cellbender/${sid}_out_filtered.h5"
    [[ -f "$h5" ]] || return 1
    [[ $(stat -c%s "$h5" 2>/dev/null || echo 0) -gt 1048576 ]] || return 1
    H5_PATH="$h5" "$PYTHON" -c "import os, h5py; h5py.File(os.environ['H5_PATH'], 'r').close()" 2>/dev/null || return 1
    return 0
}

check_bam_artifact() {
    local sid="$1"
    local bam="${STARSOLO_OUT}/${sid}/${sid}.Aligned.sortedByCoord.out.bam"
    local bai="${bam}.bai"
    if [[ ! -f "$bam" ]] || [[ ! -f "$bai" ]] || [[ $(stat -c%s "$bam" 2>/dev/null || echo 0) -le 1073741824 ]]; then
        return 1
    fi
    # 4b-1 起：Solo.out 必须含 Velocyto 三矩阵（splice 检测器依赖）。无 Velocyto
    # 的旧 BAM 视为「不完整」→ 自然触发重跑，不需要 --force。
    local solo="${STARSOLO_OUT}/${sid}/${sid}.Solo.out/Velocyto/raw"
    for m in spliced.mtx unspliced.mtx ambiguous.mtx barcodes.tsv features.tsv; do
        [[ -s "$solo/$m" ]] || return 1
    done
    return 0
}

if [[ "$CHECK_ONLY" = true ]]; then
    missing=0
    for sid in "${CB_SIDS[@]}"; do
        if check_cb_artifact "$sid"; then echo "[OK] CellBender: $sid"
        else echo "[MISSING] CellBender: $sid"; missing=$((missing + 1)); fi
    done
    for sid in "${FASTQ_ONLY_SIDS[@]}"; do
        if check_cb_artifact "$sid"; then echo "[OK] CellBender-Solo: $sid"
        else echo "[MISSING] CellBender-Solo: $sid"; missing=$((missing + 1)); fi
    done
    for sid in "${BAM_SIDS[@]}"; do
        if check_bam_artifact "$sid"; then echo "[OK] BAM: $sid"
        else echo "[MISSING] BAM: $sid"; missing=$((missing + 1)); fi
    done
    log "检查完成: $missing 个产物缺失"
    exit $(( missing > 0 ? 1 : 0 ))
fi

# ── .params_hash 工具函数 ──────────────────────────────────────────────────

write_params_hash() {
    local hash_file="$1"; shift
    local content=""
    while [[ "$#" -gt 0 ]]; do
        content+="$1"$'\n'
        shift
    done
    echo "$content" | md5sum | awk '{print $1}' > "$hash_file"
}

check_params_hash() {
    local hash_file="$1"; shift
    [[ ! -f "$hash_file" ]] && return 1
    local content=""
    while [[ "$#" -gt 0 ]]; do
        content+="$1"$'\n'
        shift
    done
    local new_hash
    new_hash=$(echo "$content" | md5sum | awk '{print $1}')
    local old_hash
    old_hash=$(cat "$hash_file")
    [[ "$new_hash" == "$old_hash" ]]
}

# ── 临时 YAML 生成（供 CellBender 调用）──────────────────────────────────────

make_temp_cfg() {
    local sid="$1"
    local matrix_raw="$2"
    local fastq_dir="${3:-}"
    local tmp="${LOG_DIR}/_tmp_cb_${sid}.yaml"
    BATCH_CONFIG="$CONFIG" BATCH_SID="$sid" BATCH_MATRIX_RAW="$matrix_raw" \
        BATCH_FASTQ_DIR="$fastq_dir" \
        "$PYTHON" - <<'PY'
import os, sys, yaml
sys.path.insert(0, 'python')
from config_utils import load_config
cfg = load_config(os.environ['BATCH_CONFIG'])
sid = os.environ['BATCH_SID']
mraw = os.environ['BATCH_MATRIX_RAW']
fastq_dir = os.environ.get('BATCH_FASTQ_DIR', '')
sample = next((s for s in cfg.get('samples', []) if s['id'] == sid), None)
if sample is None:
    sample = {'id': sid}
sample['matrix_raw'] = mraw
if fastq_dir:
    sample['matrix_dir'] = fastq_dir
else:
    sample.setdefault('matrix_dir', mraw)
cfg['samples'] = [sample]
out_path = os.path.join(os.environ.get('LOG_DIR', '/tmp'), f'_tmp_cb_{sid}.yaml')
with open(out_path, 'w') as f:
    yaml.safe_dump(cfg, f, default_flow_style=False, allow_unicode=True, sort_keys=False)
PY
    echo "$tmp"
}

# ── Solo.out raw matrix 路径查找 ───────────────────────────────────────────

get_solo_raw() {
    local sid="$1"
    local base="${STARSOLO_OUT}/${sid}/${sid}.Solo.out"
    local d
    for d in GeneFull/raw GeneFull_Ex50pAS/raw Gene/raw; do
        if [[ -f "${base}/${d}/matrix.mtx" && \
              -f "${base}/${d}/barcodes.tsv" && \
              -f "${base}/${d}/features.tsv" ]]; then
            echo "${base}/${d}"
            return
        fi
    done
}

# ── 产线 2: CellBender ─────────────────────────────────────────────────────

run_cellbender() {
    local sid="$1"
    local matrix_raw="${2:-${SAMPLE_MATRIX_RAW[$sid]:-}}"
    local cb_log="${LOG_DIR}/cb_${sid}.log"

    if [[ "$FORCE" = false ]] && check_cb_artifact "$sid"; then
        log "[CB] SKIP (已存在): $sid"
        return 0
    fi

    cb_dir="${OUT_DIR}/${sid}/cellbender"
    if [[ "$FORCE" = true ]] && [[ -d "$cb_dir" ]]; then
        rm -rf "${cb_dir}"
        log "[CB] FORCE: 已删除旧产物 $sid"
    fi

    local fastq_dir="${SAMPLE_FASTQ_DIR[$sid]:-}"
    log "[CB] START: $sid  raw=$matrix_raw"
    local tmp_cfg
    tmp_cfg=$(make_temp_cfg "$sid" "$matrix_raw" "$fastq_dir")

    if SCRNA_CONFIG_PATH="$tmp_cfg" V10_CONFIG_PATH="$tmp_cfg" \
        "$PYTHON" python/00_main.py --cellbender-only >> "$cb_log" 2>&1; then
        log "[CB] DONE: $sid"
        local h5="${OUT_DIR}/${sid}/cellbender/${sid}_out_filtered.h5"
        local cb_ver
        cb_ver=$("$PYTHON" -c "import cellbender; print(cellbender.__version__)" 2>/dev/null || echo "unknown")
        write_params_hash "${cb_dir}/.params_hash" \
            "fpr=$(grep -Po '(?<=fpr: )\S+' "$tmp_cfg" 2>/dev/null || echo unknown)" \
            "cb_version=${cb_ver}" \
            "matrix_raw_path=${matrix_raw}"
    else
        log "[CB] FAIL: $sid (see $cb_log)"
        rm -f "$tmp_cfg"
        return 1
    fi
    rm -f "$tmp_cfg"
    return 0
}

export -f run_cellbender check_cb_artifact write_params_hash check_params_hash make_temp_cfg get_solo_raw log
export LOG_DIR OUT_DIR STARSOLO_OUT CONFIG PYTHON FORCE

# ── 产线 1: BAM (STARsolo) ─────────────────────────────────────────────────

# 4b-1 安全回滚：STAR 任何阶段失败 → 把新 partial 目录清掉，把 prerun 备份 mv 回原位。
# 旧 BAM 是 numbat 等下游的关键产物，BAM 不能删，只能移动；失败时必须能恢复。
_rollback_prerun_bak() {
    local sid="$1" out_dir="$2" bak="$3"
    [[ -z "$bak" ]] && return 0
    if [[ ! -d "$bak" ]]; then
        log "[BAM] ROLLBACK SKIP: $sid 无 prerun_bak（$bak 不存在）"
        return 0
    fi
    if [[ -e "$out_dir" ]]; then
        rm -rf "$out_dir"
    fi
    mv "$bak" "$out_dir"
    log "[BAM] ROLLBACK: $sid 旧 BAM 已从 $bak 恢复到 $out_dir"
}

run_bam() {
    local sid="$1"
    local fastq_dir="${SAMPLE_FASTQ_DIR[$sid]}"
    local platform="${SAMPLE_PLATFORM[$sid]:-dapu}"
    local bam_log="${LOG_DIR}/bam_${sid}.log"
    local out_dir="${STARSOLO_OUT}/${sid}"
    local final_bam="${out_dir}/${sid}.Aligned.sortedByCoord.out.bam"

    if [[ "$FORCE" = false ]] && check_bam_artifact "$sid"; then
        log "[BAM] SKIP (已存在): $sid"
        return 0
    fi

    # 4b-1 闸 3：pre-flight 检 /data2 可用空间，不够就拒绝启动（保护 _STARtmp 不写满）
    local avail_gb
    avail_gb=$(df --output=avail /data2 2>/dev/null | tail -1 | awk '{print int($1/1024/1024)}')
    if (( avail_gb < STAR_TMP_FREE_GB )); then
        log "[BAM] DEFER: $sid /data2 仅剩 ${avail_gb}GB (< ${STAR_TMP_FREE_GB}GB 阈值)；本轮跳过"
        return 1
    fi

    # 4b-1：每次重跑都从干净目录开始（STAR 不能写入已存在的 outFileNamePrefix dir）。
    # **关键安全规则：BAM 不能删除，只能移动**（numbat 等下游依赖；STAR 重跑期间
    # 旧 BAM 必须保活，跑成功才删备份，跑失败要能回滚）。
    #   - 若是真目录（含旧 BAM）→ mv 到 .4b1_prerun.<ts> 备份，跑完根据成败决定清掉或回滚
    #   - 若是 symlink 残骸（无内容） → 直接 rm
    local prerun_bak=""
    if [[ -L "$out_dir" ]]; then
        rm -f "$out_dir"
    elif [[ -d "$out_dir" ]]; then
        prerun_bak="${out_dir}.4b1_prerun.$(date +%Y%m%d_%H%M%S)"
        mv "$out_dir" "$prerun_bak"
        log "[BAM] BAK: $sid 旧产物 → $prerun_bak（成功后自动删，失败回滚）"
    fi

    # 4b-1 闸 2：STAR --outTmpDir 必须是不存在的路径（STAR 自己创建）。先清
    # 上一次失败可能留下的残留。STAR 正常退出自动 rm 此目录；异常退出留残骸，
    # 下次重跑此处兜底清。
    local tmp_dir="${STAR_TMP_ROOT}/${sid}"
    rm -rf "$tmp_dir"
    mkdir -p "${STAR_TMP_ROOT}"

    local r1="${fastq_dir}/${sid}_R1.fq.gz"
    local r2="${fastq_dir}/${sid}_R2.fq.gz"
    if [[ ! -f "$r1" || ! -f "$r2" ]]; then
        # 命名变体覆盖：.fq.gz / .fastq.gz × {_R1, _R_1, _1} × 任意后缀（_001 等）
        # 实测样本里 10/86 用 .fastq.gz；CTC-20250109-1 还有 *_R_1.fastq.gz 这种格式。
        r1=$(find "$fastq_dir" \( \
                -name "*_R1*.fq.gz"    -o -name "*_R1*.fastq.gz" \
             -o -name "*_R_1*.fq.gz"   -o -name "*_R_1*.fastq.gz" \
             -o -name "*_1.fq.gz"      -o -name "*_1.fastq.gz" \
             \) -print 2>/dev/null | head -1 || true)
        r2=$(find "$fastq_dir" \( \
                -name "*_R2*.fq.gz"    -o -name "*_R2*.fastq.gz" \
             -o -name "*_R_2*.fq.gz"   -o -name "*_R_2*.fastq.gz" \
             -o -name "*_2.fq.gz"      -o -name "*_2.fastq.gz" \
             \) -print 2>/dev/null | head -1 || true)
    fi
    if [[ -z "$r1" || -z "$r2" ]]; then
        log "[BAM] SKIP (FASTQ 未找到): $sid  fastq_dir=$fastq_dir"
        # 关键：早退前必须回滚（否则旧 BAM 卡在 .4b1_prerun.<ts>）
        _rollback_prerun_bak "$sid" "$out_dir" "$prerun_bak"
        return 1
    fi

    log "[BAM] START: $sid  platform=$platform"
    mkdir -p "$out_dir"

    local star_ok=false
    if [[ "$platform" == "dapu" || "$platform" == "droplet" ]]; then
        "$STAR" \
            --runThreadN "$BAM_THREADS" \
            --genomeDir "$GENOME_DIR" \
            --readFilesIn "$r2" "$r1" \
            --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI nM AS CR UR CB UB GX GN gx gn sS sQ sM \
            --outSAMunmapped Within KeepPairs \
            --outFileNamePrefix "${out_dir}/${sid}." \
            --outTmpDir "$tmp_dir" \
            --outBAMsortingBinsN 300 \
            --limitBAMsortRAM 50000000000 \
            --outFilterScoreMin 30 \
            --clipAdapterType CellRanger4 \
            --soloType CB_UMI_Complex \
            --soloBarcodeReadLength 0 \
            --soloBarcodeMate 0 \
            --soloStrand Forward \
            --soloCBwhitelist "$DAPU_WL1" "$DAPU_WL2" "$DAPU_WL3" \
            --soloCBmatchWLtype 1MM \
            --soloCBposition 2_0_2_8 2_13_2_21 2_26_2_34 \
            --soloUMIposition 2_35_2_42 \
            --soloAdapterSequence NNNNNNNNNGTGANNNNNNNNNGACANNNNNNNNNNNNNNNNN \
            --soloAdapterMismatchesNmax 1 \
            --soloFeatures Gene GeneFull Velocyto \
            --soloUMIdedup 1MM_CR \
            --soloUMIfiltering MultiGeneUMI_CR \
            --soloCellFilter EmptyDrops_CR \
            --soloMultiMappers Unique \
            --soloCellReadStats Standard \
            >> "$bam_log" 2>&1 && star_ok=true
    elif [[ "$platform" == "microwell" || "$platform" == "xingeyuan" ]]; then
        # GEXSCOPE-V2 (旧款新格元): barcode 固定坐标 0/25/50，UMI 60-71
        "$STAR" \
            --runThreadN "$BAM_THREADS" \
            --genomeDir "$GENOME_DIR" \
            --readFilesIn "$r2" "$r1" \
            --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
            --outFileNamePrefix "${out_dir}/${sid}." \
            --outTmpDir "$tmp_dir" \
            --limitBAMsortRAM 50000000000 \
            --outFilterMatchNmin 50 \
            --clip3pAdapterSeq AAAAAAAAAAAA \
            --soloType CB_UMI_Complex \
            --soloUMIlen 12 \
            --soloBarcodeReadLength 0 \
            --soloCBwhitelist "$XY_WL1" "$XY_WL2" "$XY_WL3" \
            --soloCBmatchWLtype EditDist_2 \
            --soloCBposition 0_0_0_8 0_25_0_33 0_50_0_58 \
            --soloUMIposition 0_60_0_71 \
            --soloFeatures Gene GeneFull_Ex50pAS Velocyto \
            --soloCellFilter EmptyDrops_CR 3000 0.99 10 45000 90000 500 0.01 20000 0.001 10000 \
            --soloCellReadStats Standard \
            >> "$bam_log" 2>&1 && star_ok=true
    elif [[ "$platform" == "xingeyuan_v3" ]]; then
        # GEXSCOPE-V3 (新款新格元): C9L6C9L6C9L1U12，R1 起始允许 0-3bp offset
        # linker1=ACGATG, linker2=CATAGT；adapter 锚定定位 barcode/UMI
        # 参考: https://github.com/singleron-RD/CeleScope/blob/master/celescope/tools/starsolo.py
        "$STAR" \
            --runThreadN "$BAM_THREADS" \
            --genomeDir "$GENOME_DIR" \
            --readFilesIn "$r2" "$r1" \
            --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
            --outFileNamePrefix "${out_dir}/${sid}." \
            --outTmpDir "$tmp_dir" \
            --limitBAMsortRAM 50000000000 \
            --outFilterMatchNmin 50 \
            --clip3pAdapterSeq AAAAAAAAAAAA \
            --soloType CB_UMI_Complex \
            --soloUMIlen 12 \
            --soloBarcodeReadLength 0 \
            --soloCBwhitelist "$XY_WL1" "$XY_WL2" "$XY_WL3" \
            --soloCBmatchWLtype EditDist_2 \
            --soloCBposition 2_0_2_8 2_15_2_23 3_1_3_9 \
            --soloUMIposition 3_10_3_21 \
            --soloAdapterSequence NNNNNNNNNACGATGNNNNNNNNNCATAGT \
            --soloAdapterMismatchesNmax 1 \
            --soloFeatures Gene GeneFull_Ex50pAS Velocyto \
            --soloCellFilter EmptyDrops_CR 3000 0.99 10 45000 90000 500 0.01 20000 0.001 10000 \
            --soloCellReadStats Standard \
            >> "$bam_log" 2>&1 && star_ok=true
    else
        log "[BAM] SKIP (未知平台 $platform): $sid"
        # 未知平台：没跑 STAR，旧产物原样还在 $prerun_bak；回滚
        _rollback_prerun_bak "$sid" "$out_dir" "$prerun_bak"
        return 1
    fi

    if [[ "$star_ok" = false ]]; then
        log "[BAM] FAIL: $sid (STAR 失败，见 $bam_log)"
        _rollback_prerun_bak "$sid" "$out_dir" "$prerun_bak"
        return 1
    fi

    if [[ ! -f "$final_bam" ]]; then
        log "[BAM] FAIL: $sid (STAR 完成但 BAM 未找到)"
        _rollback_prerun_bak "$sid" "$out_dir" "$prerun_bak"
        return 1
    fi

    "$SAMTOOLS" index -@ 4 "$final_bam" >> "$bam_log" 2>&1
    log "[BAM] DONE: $sid"

    local star_ver
    star_ver=$("$STAR" --version 2>/dev/null | head -1 || echo "unknown")
    write_params_hash "${out_dir}/.params_hash" \
        "star_version=${star_ver}" \
        "genome_dir=${GENOME_DIR}" \
        "r1_path=${r1}" \
        "r2_path=${r2}"

    # 4b-1：STAR + samtools + params_hash 全部成功，新 BAM 已稳。删除 prerun 备份。
    # 注意此时 LINK swap 还没做，新 BAM 在 /data 是真文件，/data2 旧 hybrid 目录里
    # 的 BAM symlink 此刻是悬空的（指向 prerun_bak 里的 BAM 路径），但下一行 LINK
    # swap 会把整个 /data2 旧目录 mv 到 .4b1_old.<ts>，悬空符号链接随它走。
    if [[ -n "$prerun_bak" && -d "$prerun_bak" ]]; then
        rm -rf "$prerun_bak"
        log "[BAM] BAK clean: $sid 删除 $prerun_bak（新 BAM 已稳）"
    fi

    # 4b-1：把 /data2 侧每样本目录原子地替换为指向 /data 真目录的 symlink。
    # 现存的 /data2/.../{sid}/ 可能是：①历史的 hybrid 真目录（含 .params_hash /
    # Logs / 旧 Solo.out + 旧 BAM/BAI symlink），②上次 4b-1 留下的 symlink，
    # ③不存在（7 个待迁样本之前）。三态统一处理：先 mv 真目录到 .4b1_old.<ts>
    # 备份（保命，给 splice 检测器 dry-run / 回滚留窗口），symlink 直接 rm，
    # 再 ln -s /data 侧目录。备份目录由 run_preprocess.sh --cleanup-4b1 一次性清。
    if [[ -n "${STARSOLO_LINK_DIR:-}" ]]; then
        local link="${STARSOLO_LINK_DIR}/${sid}"
        mkdir -p "${STARSOLO_LINK_DIR}"
        if [[ -L "$link" ]]; then
            rm -f "$link"
        elif [[ -d "$link" ]]; then
            local ts; ts=$(date +%Y%m%d_%H%M%S)
            mv "$link" "${link}.4b1_old.${ts}"
            log "[BAM] LINK: 备份旧目录 $sid → ${link}.4b1_old.${ts}"
        elif [[ -e "$link" ]]; then
            log "[BAM] LINK FAIL: $link 存在但既非 symlink 也非目录 — 跳过 symlink，需人工处理"
            return 1
        fi
        ln -s "$out_dir" "$link"
        if [[ -L "$link" ]] && [[ "$(readlink -f "$link")" == "$(readlink -f "$out_dir")" ]]; then
            log "[BAM] LINK OK: $link → $out_dir"
        else
            log "[BAM] LINK FAIL: $link 校验失败"
            return 1
        fi
    fi
    return 0
}

export -f run_bam check_bam_artifact _rollback_prerun_bak
export BAM_THREADS STAR SAMTOOLS GENOME_DIR DAPU_WL1 DAPU_WL2 DAPU_WL3 XY_WL1 XY_WL2 XY_WL3 STARSOLO_LINK_DIR STAR_TMP_ROOT STAR_TMP_FREE_GB

# ── 调度：两路产线同时启动 ──────────────────────────────────────────────────

BAM_OK=0; BAM_FAIL=0
CB_OK=0;  CB_FAIL=0
CB2_OK=0; CB2_FAIL=0

BAM_PIDS=(); BAM_SID_FOR_PID=(); BAM_ACTIVE=0
CB_PIDS=();  CB_SID_FOR_PID=();  CB_ACTIVE=0

wait_for_slot() {
    local -n _pids=$1
    local -n _sids=$2
    local -n _active=$3
    local -n _ok=$4
    local -n _fail=$5
    local max=$6
    local label=$7

    while [[ "$_active" -ge "$max" ]]; do
        for i in "${!_pids[@]}"; do
            if ! kill -0 "${_pids[$i]}" 2>/dev/null; then
                local rc=0; wait "${_pids[$i]}" 2>/dev/null || rc=$?
                if [[ $rc -eq 0 ]]; then log "[$label] DONE: ${_sids[$i]}"; _ok=$((_ok + 1))
                else log "[$label] FAIL: ${_sids[$i]}"; _fail=$((_fail + 1)); fi
                unset '_pids[$i]' '_sids[$i]'
                _active=$((_active - 1))
            fi
        done
        _pids=("${_pids[@]}"); _sids=("${_sids[@]}")
        sleep 3
    done
}

for sid in "${BAM_SIDS[@]}"; do
    wait_for_slot BAM_PIDS BAM_SID_FOR_PID BAM_ACTIVE BAM_OK BAM_FAIL "$BAM_MAX_PARALLEL" "BAM"
    log "[BAM] LAUNCH: $sid"
    run_bam "$sid" &
    BAM_PIDS+=($!); BAM_SID_FOR_PID+=("$sid"); BAM_ACTIVE=$((BAM_ACTIVE + 1))
done

for sid in "${CB_SIDS[@]}"; do
    wait_for_slot CB_PIDS CB_SID_FOR_PID CB_ACTIVE CB_OK CB_FAIL "$MAX_CB_PARALLEL" "CB"
    log "[CB] LAUNCH: $sid"
    run_cellbender "$sid" &
    CB_PIDS+=($!); CB_SID_FOR_PID+=("$sid"); CB_ACTIVE=$((CB_ACTIVE + 1))
done

for i in "${!BAM_PIDS[@]}"; do
    rc=0; wait "${BAM_PIDS[$i]}" 2>/dev/null || rc=$?
    if [[ $rc -eq 0 ]]; then log "[BAM] DONE: ${BAM_SID_FOR_PID[$i]}"; BAM_OK=$((BAM_OK + 1))
    else log "[BAM] FAIL: ${BAM_SID_FOR_PID[$i]}"; BAM_FAIL=$((BAM_FAIL + 1)); fi
done

for i in "${!CB_PIDS[@]}"; do
    rc=0; wait "${CB_PIDS[$i]}" 2>/dev/null || rc=$?
    if [[ $rc -eq 0 ]]; then log "[CB] DONE: ${CB_SID_FOR_PID[$i]}"; CB_OK=$((CB_OK + 1))
    else log "[CB] FAIL: ${CB_SID_FOR_PID[$i]}"; CB_FAIL=$((CB_FAIL + 1)); fi
done

# ── 产线 3: chimeric junction（fusion 全自动）─────────────────────────────────
# plain-STAR R2-only chimeric，拿到样本时与 BAM 同阶段产出 Chimeric.out.junction。
# 报告阶段的 clinical_genomics 只读此产物做 fusion 检测，绝不在报告时跑 STAR。
# 幂等（已有 junction 跳过）+ 非致命（失败不挡预处理）。--skip-chimeric 关闭。
CHIM_OK=0; CHIM_FAIL=0
if [[ "$SKIP_CHIMERIC" = false && ${#BAM_SIDS[@]} -gt 0 ]]; then
    log "================================================================"
    log " 产线 3: chimeric junction (fusion, 最多 ${CHIMERIC_MAX_PARALLEL} 路)"
    log "================================================================"
    CHIM_PIDS=(); CHIM_SID_FOR_PID=(); CHIM_ACTIVE=0
    for sid in "${BAM_SIDS[@]}"; do
        wait_for_slot CHIM_PIDS CHIM_SID_FOR_PID CHIM_ACTIVE CHIM_OK CHIM_FAIL "$CHIMERIC_MAX_PARALLEL" "CHIMERIC"
        log "[CHIMERIC] LAUNCH: $sid"
        bash scripts/ops/run_chimeric_per_sample.sh "$sid" --fastq-dir "${SAMPLE_FASTQ_DIR[$sid]}" \
            >> "${LOG_DIR}/chimeric_${sid}.log" 2>&1 &
        CHIM_PIDS+=($!); CHIM_SID_FOR_PID+=("$sid"); CHIM_ACTIVE=$((CHIM_ACTIVE + 1))
    done
    for i in "${!CHIM_PIDS[@]}"; do
        rc=0; wait "${CHIM_PIDS[$i]}" 2>/dev/null || rc=$?
        if [[ $rc -eq 0 ]]; then log "[CHIMERIC] DONE: ${CHIM_SID_FOR_PID[$i]}"; CHIM_OK=$((CHIM_OK + 1))
        else log "[CHIMERIC] FAIL (非致命): ${CHIM_SID_FOR_PID[$i]} → ${LOG_DIR}/chimeric_${CHIM_SID_FOR_PID[$i]}.log"; CHIM_FAIL=$((CHIM_FAIL + 1)); fi
    done
    log "[CHIMERIC] ${CHIM_OK} ok, ${CHIM_FAIL} failed (${#BAM_SIDS[@]} total)"
elif [[ "$SKIP_CHIMERIC" = true ]]; then
    log "[CHIMERIC] 跳过 (--skip-chimeric)；fusion 检测将在 clinical_genomics 阶段降级 NOT_AVAILABLE"
fi

CB2_PIDS=(); CB2_SID_FOR_PID=(); CB2_ACTIVE=0

if [[ ${#FASTQ_ONLY_SIDS[@]} -gt 0 ]]; then
    log "================================================================"
    log " Phase B: FASTQ-only 样本 Solo.out → CellBender"
    log "================================================================"
    for sid in "${FASTQ_ONLY_SIDS[@]}"; do
        solo_raw=$(get_solo_raw "$sid")
        if [[ -z "$solo_raw" ]]; then
            log "[CB-SOLO] SKIP (Solo.out raw 不存在，BAM 可能失败): $sid"
            CB2_FAIL=$((CB2_FAIL + 1))
            continue
        fi
        log "[CB-SOLO] Solo.out raw: $solo_raw"
        wait_for_slot CB2_PIDS CB2_SID_FOR_PID CB2_ACTIVE CB2_OK CB2_FAIL "$MAX_CB_PARALLEL" "CB-SOLO"
        log "[CB-SOLO] LAUNCH: $sid"
        run_cellbender "$sid" "$solo_raw" &
        CB2_PIDS+=($!); CB2_SID_FOR_PID+=("$sid"); CB2_ACTIVE=$((CB2_ACTIVE + 1))
    done
    for i in "${!CB2_PIDS[@]}"; do
        rc=0; wait "${CB2_PIDS[$i]}" 2>/dev/null || rc=$?
        if [[ $rc -eq 0 ]]; then log "[CB-SOLO] DONE: ${CB2_SID_FOR_PID[$i]}"; CB2_OK=$((CB2_OK + 1))
        else log "[CB-SOLO] FAIL: ${CB2_SID_FOR_PID[$i]}"; CB2_FAIL=$((CB2_FAIL + 1)); fi
    done
fi

log "================================================================"
log " Phase A+B 完成"
log " BAM:             ${BAM_OK} ok, ${BAM_FAIL} failed (${#BAM_SIDS[@]} total)"
if [[ "$SKIP_CHIMERIC" = false ]]; then
    log " Chimeric:        ${CHIM_OK} ok, ${CHIM_FAIL} failed (${#BAM_SIDS[@]} total)"
fi
log " CellBender:      ${CB_OK} ok, ${CB_FAIL} failed (${#CB_SIDS[@]} total)"
if [[ ${#FASTQ_ONLY_SIDS[@]} -gt 0 ]]; then
    log " CellBender-Solo: ${CB2_OK} ok, ${CB2_FAIL} failed (${#FASTQ_ONLY_SIDS[@]} total)"
fi
log " 日志目录: $LOG_DIR"
log "================================================================"
