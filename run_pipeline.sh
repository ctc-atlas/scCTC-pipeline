#!/bin/bash
set -euo pipefail

echo "========================================================"
echo "  scRNA-seq Liquid Biopsy Pipeline (V12)                "
echo "  [Python Phase 0 → R Phase 1-4]                       "
echo "========================================================"

# --------------- CLI args ---------------
RESUME=false
FROM_STEP=""
SAMPLES_FILTER=""
BATCH_FILTER=""
while [[ "$#" -gt 0 ]]; do
  case $1 in
    --resume)   RESUME=true ;;
    --from)     FROM_STEP="${2:?--from requires a step name}"; RESUME=true; shift ;;
    --samples)  SAMPLES_FILTER="${2:?--samples requires a comma-separated SID list}"; shift ;;
    --batch)    BATCH_FILTER="${2:?--batch requires a batch name}"; shift ;;
    *)          echo "Unknown flag: $1"; exit 1 ;;
  esac
  shift
done

# --------------- Environment ---------------
if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate sc_env
elif [ -f "$HOME/miniconda3/bin/activate" ]; then
    source "$HOME/miniconda3/bin/activate" sc_env
fi
PYTHON="${PYTHON:-$HOME/miniconda3/envs/sc_env/bin/python}"
RSCRIPT="${RSCRIPT:-$HOME/miniconda3/envs/sc_env/bin/Rscript}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
export SCRNA_REPO_ROOT="$SCRIPT_DIR"

# SCRNA_CONFIG_PATH is the preferred env var; V10_CONFIG_PATH is kept as a
# backward-compatible alias (both are honored by python/config_utils and R/init).
CONFIG="${SCRNA_CONFIG_PATH:-${V10_CONFIG_PATH:-configs/run_config.yaml}}"
# IMPORTANT: use python/config_utils.load_config so checkpoints land in the
# SAME normalized out_dir the Python/R modules will actually write to
# (applies SCRNA_ANA_OUT_DIR env overrides and git-worktree rerouting).
export SCRNA_CONFIG_PATH="$CONFIG"
export V10_CONFIG_PATH="$CONFIG"
if ! OUT_DIR=$("$PYTHON" -c "import os, sys; sys.path.insert(0, os.path.join(os.environ['SCRNA_REPO_ROOT'], 'python')); from config_utils import load_config; print(load_config()['out_dir'])"); then
  echo "[FATAL] Failed to resolve normalized out_dir from $CONFIG" >&2
  exit 2
fi
if [ -z "$OUT_DIR" ]; then
  echo "[FATAL] Failed to resolve normalized out_dir from $CONFIG" >&2
  exit 2
fi
if ! RUN_PILEUP_BEFORE_R=$("$PYTHON" -c "import os, sys; sys.path.insert(0, os.path.join(os.environ['SCRNA_REPO_ROOT'], 'python')); from config_utils import load_config; print(str(load_config().get('pipeline_flags', {}).get('run_pileup_before_r', False)).lower())"); then
  echo "[FATAL] Failed to read pipeline_flags.run_pileup_before_r from $CONFIG" >&2
  exit 2
fi
CKPT_DIR="${OUT_DIR}/.pipeline_checkpoints"
mkdir -p "$CKPT_DIR"
echo "[INIT] Config: $CONFIG"
echo "[INIT] Output root: $OUT_DIR"
echo "[INIT] Run pileup before R: $RUN_PILEUP_BEFORE_R"

PIPELINE_RUN_ID=$(date +%Y%m%d_%H%M%S)
export PIPELINE_RUN_ID
echo "[INIT] Session: ${PIPELINE_RUN_ID}  resume=${RESUME}  from=${FROM_STEP:-<start>}"

# --------------- Sample filtering ---------------
# --samples: 逗号分隔的 SID 白名单，过滤 config 中的样本
# --batch:   从 sample_data_map.tsv 按 batch 字段筛选
MANIFEST_TSV="${SAMPLE_DATA_MAP:-/path/to/scRNA-samples/sample_data_map.tsv}"

if [[ -n "$SAMPLES_FILTER" || -n "$BATCH_FILTER" ]]; then
    SAMPLES_ARG=""
    if [[ -n "$SAMPLES_FILTER" ]]; then
        SAMPLES_ARG="$SAMPLES_FILTER"
    elif [[ -n "$BATCH_FILTER" ]] && [[ -f "$MANIFEST_TSV" ]]; then
        SAMPLES_ARG=$(
            tail -n +2 "$MANIFEST_TSV" | awk -F'\t' -v b="$BATCH_FILTER" '$13==b{printf "%s,",$1}' | sed 's/,$//'
        )
        if [[ -z "$SAMPLES_ARG" ]]; then
            echo "[FATAL] batch '$BATCH_FILTER' 在 $MANIFEST_TSV 中未找到任何样本" >&2
            exit 2
        fi
    fi
    if [[ -n "$SAMPLES_ARG" ]]; then
        FILTER_TMP_DIR=$(mktemp -d)
        trap 'rm -rf "$FILTER_TMP_DIR"' EXIT
        FILTERED_CFG="$FILTER_TMP_DIR/filtered.yaml"
        if ! FILTER_EXPR="$SAMPLES_ARG" FILTERED_CFG_PATH="$FILTERED_CFG" "$PYTHON" -c "
import os, sys, yaml
sys.path.insert(0, os.path.join(os.environ['SCRNA_REPO_ROOT'], 'python'))
from config_utils import load_config
cfg = load_config()
keep = set(os.environ['FILTER_EXPR'].split(','))
cfg['samples'] = [s for s in cfg.get('samples', []) if s['id'] in keep]
if not cfg['samples']:
    print('[FATAL] 过滤后无样本可运行', file=sys.stderr)
    sys.exit(1)
tmp = os.environ['FILTERED_CFG_PATH']
with open(tmp, 'w') as f:
    yaml.safe_dump(cfg, f, default_flow_style=False, allow_unicode=True, sort_keys=False)
"; then
            echo "[FATAL] 样本过滤失败" >&2
            exit 2
        fi
        if [[ -s "$FILTERED_CFG" ]]; then
            export SCRNA_CONFIG_PATH="$FILTERED_CFG"
            export V10_CONFIG_PATH="$FILTERED_CFG"
            echo "[INIT] 样本过滤后 config: $FILTERED_CFG"
        else
            echo "[FATAL] 样本过滤失败: $FILTERED_CFG" >&2
            exit 2
        fi
    fi
fi

# --------------- prerequisite check ---------------
PILEUP_ABSENT_SIDS=()

check_ready() {
    local sid="$1"
    local sid_out="${OUT_DIR}/${sid}"
    local missing=""

    # bridge 是 Phase 0 的输出，全新跑或从 python_phase0/bridge 步开始时不做存在性检查
    local needs_bridge=true
    case "${FROM_STEP}" in
        ""|python_phase0|bridge) needs_bridge=false ;;
    esac
    if $needs_bridge && [[ ! -f "${sid_out}/bridge/barcodes.tsv.gz" ]]; then
        missing+=" bridge/barcodes.tsv.gz"
    fi
    if [[ -n "$missing" ]]; then
        echo "[FATAL] $sid 缺少必要产物:${missing}" >&2
        echo "        请先运行 Phase 0 生成 bridge，或从 python_phase0 开始重跑。" >&2
        return 1
    fi

    local pileup_present="false"
    if [[ -f "${sid_out}/pileup/phased/df_allele.tsv.gz" ]]; then
        pileup_present="true"
    elif [[ "$RUN_PILEUP_BEFORE_R" = "true" ]]; then
        echo "[INFO] $sid: pileup 不存在，将在 R 阶段前自动生成"
    else
        echo "[WARN] $sid: pileup 不存在，Numbat 将使用 expression-only 模式"
        PILEUP_ABSENT_SIDS+=("$sid")
    fi

    printf '{"sid":"%s","pileup_at_launch":%s,"launched_at":"%s"}\n' \
        "$sid" "$pileup_present" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
        > "${sid_out}/.phase_readiness.json"
}

SAMPLE_IDS_FOR_CHECK=$("$PYTHON" -c "
import os, sys; sys.path.insert(0, os.path.join(os.environ['SCRNA_REPO_ROOT'], 'python'))
from config_utils import load_config
for s in load_config().get('samples', []):
    print(s['id'])
")

for _sid in $SAMPLE_IDS_FOR_CHECK; do
    check_ready "$_sid" || { echo "[FATAL] prerequisite check 失败，终止。" >&2; exit 2; }
done

if [ "$RESUME" = false ]; then
    rm -f "${CKPT_DIR}"/*.done
fi

REACHED_FROM=false
[ -z "$FROM_STEP" ] && REACHED_FROM=true

run_step() {
    local step="$1"; shift

    if [ "$REACHED_FROM" = false ]; then
        if [ "$step" = "$FROM_STEP" ]; then
            REACHED_FROM=true
            rm -f "${CKPT_DIR}/${step}.done"
        else
            echo "[SKIP:before-from] $step"
            return 0
        fi
    fi

    local marker="${CKPT_DIR}/${step}.done"
    if [ "$RESUME" = true ] && [ -f "$marker" ]; then
        echo "[SKIP:done] $step"
        return 0
    fi

    echo ""
    echo "==== [$step] $(date '+%H:%M:%S') ===="
    "$@"
    touch "$marker"
    echo "==== [$step] COMPLETED $(date '+%H:%M:%S') ===="
}

# ==========================================
# Phase 0: Python — QC / Doublet / Normalize / Bridge Export
# ==========================================
run_step python_phase0   "$PYTHON" python/00_main.py
if [[ "$RUN_PILEUP_BEFORE_R" = "true" ]]; then
    run_step pileup      "$PYTHON" python/05_pileup_main.py
fi

# ==========================================
# Phase 0+: scVI OOD shadow 打分（独立 scvi-spikein env；sc_env 保持无 scvi-tools）
# 读 bridge counts → 写 sidecar <sid>/scvi_ood/scores.csv，供 R/06 的 detector_scvi_ood 读取。
# shadow 安全：03c score 始终 exit 0；env 不存在则跳过（detector 自然降级为空）。
# ==========================================
SCVI_PYTHON="${SCVI_PYTHON:-$HOME/miniconda3/envs/scvi-spikein/bin/python}"
if [[ -x "$SCVI_PYTHON" ]]; then
    run_step scvi_ood    "$SCVI_PYTHON" python/03c_scvi_ood.py --mode score --config "$SCRNA_CONFIG_PATH" \
        || echo "[scvi_ood] 非致命失败，shadow no-op，继续 pipeline"
else
    echo "[scvi_ood] SCVI_PYTHON 不存在($SCVI_PYTHON) — 跳过 shadow scVI OOD 打分（detector 自然降级为空）"
fi

# ==========================================
# Phase 1: R — Bridge + Scoring + Reference Selection
# ==========================================
run_step bridge          "$RSCRIPT" R/01_bridge.R
run_step lineage         "$RSCRIPT" R/02_lineage_scoring.R
run_step references      "$RSCRIPT" R/03_fetch_references.R

# ==========================================
# Phase 2: R — InferCNV + Genomic Verification
# ==========================================
run_step pre_cnv         "$RSCRIPT" R/04_pre_cnv_profiling.R
run_step infercnv        "$RSCRIPT" R/05_run_infercnv.R
run_step infercnv_score  "$RSCRIPT" R/06_infercnv_scoring.R

# ==========================================
# Phase 3-4: R — Classification + Hallmarks + Report
# ==========================================
run_step aucell          "$RSCRIPT" R/07_run_aucell.R
run_step report          "$RSCRIPT" R/08_clinical_report.R
run_step pan_leuko       "$RSCRIPT" R/09_pan_leuko.R

# ==========================================
# Phase 5: 临床基因组学（队列级）——突变 panel + fusion 报告，自动出 clinical_genomics.pdf。
# 只读预处理阶段已产出的 BAM / Chimeric.out.junction（绝不在此跑 STAR）。
# 非致命：失败不影响主报告；fusion 无 chimeric 数据时降级 NOT_AVAILABLE。
# ==========================================
run_step clinical_genomics  bash scripts/ops/run_clinical_genomics.sh --config "$SCRNA_CONFIG_PATH" --out-root "$OUT_DIR" \
    || echo "[clinical_genomics] 非致命失败，跳过临床基因组学报告，继续 pipeline"

echo ""
echo "========================================================"
echo "  Pipeline Finished — all steps complete                 "
echo "========================================================"
echo "  Checkpoints: ${CKPT_DIR}/"
echo "  To re-run from a step:  bash run_pipeline.sh --from <step>"
echo "  Step names: python_phase0 pileup scvi_ood bridge lineage references"
echo "              pre_cnv infercnv infercnv_score"
echo "              aucell report pan_leuko clinical_genomics"
echo "========================================================"

if [[ ${#PILEUP_ABSENT_SIDS[@]} -gt 0 ]]; then
    echo ""
    echo "[POST-RUN] 以下样本在 Phase C 启动时无 pileup，Numbat 使用 expression-only 模式："
    for _sid in "${PILEUP_ABSENT_SIDS[@]}"; do echo "  - $_sid"; done
    echo "  如需完整 CNV 验证，在 run_qc_pileup.sh 完成后重跑:"
    ABSENT_LIST=$(IFS=','; echo "${PILEUP_ABSENT_SIDS[*]}")
    echo "  bash run_pipeline.sh --from infercnv_score --samples ${ABSENT_LIST}"
fi
