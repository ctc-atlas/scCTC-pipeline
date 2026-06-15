#!/bin/bash
set -euo pipefail

###############################################################################
# run_batch.sh — V12 全量样本批处理调度器
#
# 策略:
#   Phase 0 (Python/CellBender): 串行 — 单 GPU 限制
#   Phase 1-4 (R): 并行 — 利用大内存+多核
#
# 用法:
#   bash run_batch.sh                          # 全量跑
#   bash run_batch.sh --skip-python            # 跳过 Python Phase (已有 bridge)
#   bash run_batch.sh --max-parallel 8         # 最多 8 个 R 样本并行 (默认 6)
#   bash run_batch.sh --from infercnv_score    # 从指定步骤开始（强制重跑，忽略已有 report）
#
#   R 步骤名: bridge lineage references pre_cnv infercnv infercnv_score aucell report pan_leuko
###############################################################################

echo "========================================================"
echo "  V12 Batch Pipeline                                    "
echo "  CellBender: SERIAL | R Phases: PARALLEL               "
echo "========================================================"

# --------------- CLI args ---------------
SKIP_PYTHON=false
MAX_PARALLEL=6
FROM_STEP=""
while [[ "$#" -gt 0 ]]; do
  case $1 in
    --skip-python)   SKIP_PYTHON=true ;;
    --max-parallel)  MAX_PARALLEL="${2:?--max-parallel requires a value}"; shift ;;
    --from)          FROM_STEP="${2:?--from requires a step name}"; shift ;;
    *)               echo "Unknown flag: $1"; exit 1 ;;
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

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
PYTHON="${PYTHON:-$HOME/miniconda3/envs/sc_env/bin/python}"
RSCRIPT="${RSCRIPT:-$HOME/miniconda3/envs/sc_env/bin/Rscript}"

CONFIG="${SCRNA_CONFIG_PATH:-${V10_CONFIG_PATH:-configs/run_config_full.yaml}}"
export SCRNA_CONFIG_PATH="$CONFIG"
export V10_CONFIG_PATH="$CONFIG"

readarray -t RUNTIME_INFO < <(
    BATCH_CONFIG="$CONFIG" "$PYTHON" - <<'PY'
import os
import sys

sys.path.insert(0, 'python')
from config_utils import load_config

cfg = load_config(os.environ['BATCH_CONFIG'])
print(cfg['out_dir'])
print(cfg['output']['reports_dirname'])
print(str(cfg.get('pipeline_flags', {}).get('run_pileup_before_r', False)).lower())
for sample in cfg['samples']:
    print(sample['id'])
PY
)

OUT_DIR="${RUNTIME_INFO[0]}"
REPORTS_DIRNAME="${RUNTIME_INFO[1]}"
RUN_PILEUP_BEFORE_R="${RUNTIME_INFO[2]}"
SAMPLE_IDS=("${RUNTIME_INFO[@]:3}")
LOG_DIR="${OUT_DIR}/.batch_logs"
mkdir -p "$LOG_DIR"

TIMESTAMP=$(date +%Y%m%d_%H%M%S)
MASTER_LOG="${LOG_DIR}/batch_${TIMESTAMP}.log"

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$MASTER_LOG"
}

write_single_sample_config() {
    local sid="$1"
    local temp_cfg="$2"
    BATCH_CONFIG="$CONFIG" BATCH_SAMPLE_ID="$sid" BATCH_TEMP_CFG="$temp_cfg" "$PYTHON" - <<'PY'
import os
import sys
import yaml

sys.path.insert(0, 'python')
from config_utils import load_config

cfg = load_config(os.environ['BATCH_CONFIG'])
sid = os.environ['BATCH_SAMPLE_ID']
cfg['samples'] = [sample for sample in cfg['samples'] if sample['id'] == sid]
if not cfg['samples']:
    raise SystemExit(f"Sample not found in config: {sid}")

with open(os.environ['BATCH_TEMP_CFG'], 'w', encoding='utf-8') as handle:
    yaml.safe_dump(cfg, handle, default_flow_style=False, allow_unicode=True, sort_keys=False)
PY
}

N_SAMPLES="${#SAMPLE_IDS[@]}"

log "Config: $CONFIG"
log "Output: $OUT_DIR"
log "Samples: $N_SAMPLES"
log "Max parallel R jobs: $MAX_PARALLEL"
log "Run pileup before R: $RUN_PILEUP_BEFORE_R"

###############################################################################
# PHASE 0: Python (CellBender serial) — one sample at a time
###############################################################################
if [ "$SKIP_PYTHON" = false ]; then
    log "========== PHASE 0: Python (CellBender SERIAL) =========="
    PYTHON_OK=0
    PYTHON_FAIL=0

    for SID in "${SAMPLE_IDS[@]}"; do
        SAMPLE_LOG="${LOG_DIR}/phase0_${SID}.log"
        SAMPLE_DIR="${OUT_DIR}/${SID}"

        # Only skip fully completed samples. If an old bridge exists without a final
        # report, rerun Phase 0 under the current code and let python/01_qc_ambient.py
        # reuse any completed CellBender output.
        if ls "${SAMPLE_DIR}/${REPORTS_DIRNAME}/report_"*.pdf 1>/dev/null 2>&1; then
            log "[Phase0] SKIP (report exists): $SID"
            PYTHON_OK=$((PYTHON_OK + 1))
            continue
        fi

        if [ -f "${SAMPLE_DIR}/bridge/matrix.mtx.gz" ]; then
            log "[Phase0] REBUILD (stale bridge without final report): $SID"
        fi

        log "[Phase0] START: $SID"

        # Run single-sample Python with a temp config containing only this sample
        TEMP_CFG="${LOG_DIR}/_tmp_${SID}.yaml"
        write_single_sample_config "$SID" "$TEMP_CFG"
        if SCRNA_CONFIG_PATH="$TEMP_CFG" V10_CONFIG_PATH="$TEMP_CFG" "$PYTHON" python/00_main.py >> "$SAMPLE_LOG" 2>&1; then
            log "[Phase0] DONE: $SID"
            PYTHON_OK=$((PYTHON_OK + 1))
        else
            log "[Phase0] FAIL: $SID (see $SAMPLE_LOG)"
            PYTHON_FAIL=$((PYTHON_FAIL + 1))
        fi
        rm -f "$TEMP_CFG"
    done

    log "Phase 0 summary: ${PYTHON_OK} ok, ${PYTHON_FAIL} failed out of ${N_SAMPLES}"
else
    log "Phase 0 SKIPPED (--skip-python)"
fi

###############################################################################
# PHASE 0.5: Pileup + phasing (optional, config-driven)
###############################################################################
if [ "$RUN_PILEUP_BEFORE_R" = "true" ]; then
    log "========== PHASE 0.5: cellsnp-lite pileup + Eagle2 phasing =========="
    PILEUP_OK=0
    PILEUP_FAIL=0

    for SID in "${SAMPLE_IDS[@]}"; do
        SAMPLE_LOG="${LOG_DIR}/pileup_${SID}.log"
        SAMPLE_DIR="${OUT_DIR}/${SID}"

        if [ ! -f "${SAMPLE_DIR}/bridge/barcodes.tsv.gz" ] && [ ! -f "${SAMPLE_DIR}/bridge/barcodes.tsv" ]; then
            log "[Pileup] SKIP (no bridge barcodes): $SID"
            PILEUP_FAIL=$((PILEUP_FAIL + 1))
            continue
        fi

        if [ -f "${SAMPLE_DIR}/pileup/phased/df_allele.tsv.gz" ]; then
            log "[Pileup] SKIP (cached): $SID"
            PILEUP_OK=$((PILEUP_OK + 1))
            continue
        fi

        log "[Pileup] START: $SID"
        TEMP_CFG="${LOG_DIR}/_tmp_pileup_${SID}.yaml"
        write_single_sample_config "$SID" "$TEMP_CFG"
        if SCRNA_CONFIG_PATH="$TEMP_CFG" V10_CONFIG_PATH="$TEMP_CFG" \
            "$PYTHON" python/05_pileup_main.py --sample-id "$SID" >> "$SAMPLE_LOG" 2>&1; then
            log "[Pileup] DONE: $SID"
            PILEUP_OK=$((PILEUP_OK + 1))
        else
            log "[Pileup] FAIL: $SID (see $SAMPLE_LOG)"
            PILEUP_FAIL=$((PILEUP_FAIL + 1))
        fi
        rm -f "$TEMP_CFG"
    done

    log "Pileup summary: ${PILEUP_OK} ok, ${PILEUP_FAIL} failed out of ${N_SAMPLES}"
    if [ "$PILEUP_FAIL" -gt 0 ]; then
        log "[FATAL] Pileup failed for ${PILEUP_FAIL} sample(s); aborting before R to avoid expression-only Numbat degradation."
        exit 1
    fi
else
    log "Phase 0.5 pileup SKIPPED (pipeline_flags.run_pileup_before_r=false)"
fi

###############################################################################
# PHASE 1-4: R steps (parallel across samples, serial within each sample)
###############################################################################
log "========== PHASE 1-4: R Pipeline (PARALLEL, max ${MAX_PARALLEL}) =========="

run_r_pipeline_for_sample() {
    local SID="$1"
    local SAMPLE_LOG="${LOG_DIR}/r_pipeline_${SID}.log"
    local SAMPLE_DIR="${OUT_DIR}/${SID}"

    # Check if bridge exists
    if [ ! -f "${SAMPLE_DIR}/bridge/matrix.mtx.gz" ]; then
        echo "[R] SKIP (no bridge): $SID" >> "$SAMPLE_LOG"
        return 1
    fi

    if [ -z "$FROM_STEP" ]; then
        if ls "${SAMPLE_DIR}/${REPORTS_DIRNAME}/report_"*.pdf 1>/dev/null 2>&1; then
            echo "[R] SKIP (report exists): $SID" >> "$SAMPLE_LOG"
            return 0
        fi
    fi

    echo "[R] START: $SID at $(date '+%H:%M:%S')" >> "$SAMPLE_LOG"

    declare -A STEP_NAME_MAP=(
        [bridge]=R/01_bridge.R
        [lineage]=R/02_lineage_scoring.R
        [references]=R/03_fetch_references.R
        [pre_cnv]=R/04_pre_cnv_profiling.R
        [infercnv]=R/05_run_infercnv.R
        [infercnv_score]=R/06_infercnv_scoring.R
        [aucell]=R/07_run_aucell.R
        [report]=R/08_clinical_report.R
        [pan_leuko]=R/09_pan_leuko.R
    )
    local FROM_SCRIPT=""
    [[ -n "$FROM_STEP" ]] && FROM_SCRIPT="${STEP_NAME_MAP[$FROM_STEP]:-}"

    # Create single-sample config for this R run
    local TEMP_CFG="${LOG_DIR}/_tmp_r_${SID}.yaml"
    write_single_sample_config "$SID" "$TEMP_CFG"
    export SCRNA_CONFIG_PATH="$TEMP_CFG"
    export V10_CONFIG_PATH="$TEMP_CFG"

    local OK=true
    local REACHED=false
    [ -z "$FROM_SCRIPT" ] && REACHED=true
    for STEP in R/01_bridge.R R/02_lineage_scoring.R R/03_fetch_references.R \
                R/04_pre_cnv_profiling.R R/05_run_infercnv.R R/06_infercnv_scoring.R \
                R/07_run_aucell.R R/08_clinical_report.R R/09_pan_leuko.R; do
        [ "$STEP" = "$FROM_SCRIPT" ] && REACHED=true
        [ "$REACHED" = false ] && continue
        STEP_NAME=$(basename "$STEP" .R)
        echo "  [$STEP_NAME] $(date '+%H:%M:%S')" >> "$SAMPLE_LOG"
        if ! "$RSCRIPT" "$STEP" >> "$SAMPLE_LOG" 2>&1; then
            echo "  [$STEP_NAME] FAILED" >> "$SAMPLE_LOG"
            OK=false
            break
        fi
    done

    rm -f "$TEMP_CFG"

    if [ "$OK" = true ]; then
        echo "[R] DONE: $SID at $(date '+%H:%M:%S')" >> "$SAMPLE_LOG"
        return 0
    else
        echo "[R] FAILED: $SID at $(date '+%H:%M:%S')" >> "$SAMPLE_LOG"
        return 1
    fi
}

export CONFIG OUT_DIR LOG_DIR REPORTS_DIRNAME FROM_STEP PYTHON RSCRIPT

R_OK=0
R_FAIL=0
PIDS=()
SID_FOR_PID=()
ACTIVE=0

for SID in "${SAMPLE_IDS[@]}"; do
    # Throttle: wait for a slot
    while [ "$ACTIVE" -ge "$MAX_PARALLEL" ]; do
        # Wait for any child to finish
        for i in "${!PIDS[@]}"; do
            if ! kill -0 "${PIDS[$i]}" 2>/dev/null; then
                RC=0; wait "${PIDS[$i]}" 2>/dev/null || RC=$?
                if [ "$RC" -eq 0 ]; then
                    log "[R] DONE: ${SID_FOR_PID[$i]}"
                    R_OK=$((R_OK + 1))
                else
                    log "[R] FAIL: ${SID_FOR_PID[$i]} (see ${LOG_DIR}/r_pipeline_${SID_FOR_PID[$i]}.log)"
                    R_FAIL=$((R_FAIL + 1))
                fi
                unset 'PIDS[$i]'
                unset 'SID_FOR_PID[$i]'
                ACTIVE=$((ACTIVE - 1))
            fi
        done
        # Reindex arrays
        PIDS=("${PIDS[@]}")
        SID_FOR_PID=("${SID_FOR_PID[@]}")
        sleep 2
    done

    log "[R] LAUNCH: $SID (active: $ACTIVE/$MAX_PARALLEL)"
    run_r_pipeline_for_sample "$SID" &
    PIDS+=($!)
    SID_FOR_PID+=("$SID")
    ACTIVE=$((ACTIVE + 1))
done

# Wait for remaining jobs
for i in "${!PIDS[@]}"; do
    RC=0; wait "${PIDS[$i]}" 2>/dev/null || RC=$?
    if [ "$RC" -eq 0 ]; then
        log "[R] DONE: ${SID_FOR_PID[$i]}"
        R_OK=$((R_OK + 1))
    else
        log "[R] FAIL: ${SID_FOR_PID[$i]} (see ${LOG_DIR}/r_pipeline_${SID_FOR_PID[$i]}.log)"
        R_FAIL=$((R_FAIL + 1))
    fi
done

log "========== BATCH COMPLETE =========="
log "Phase 0: see individual logs in ${LOG_DIR}/phase0_*.log"
log "R Pipeline: ${R_OK} ok, ${R_FAIL} failed out of ${N_SAMPLES}"
log "Reports: ${OUT_DIR}/*/${REPORTS_DIRNAME}/"
log "Master log: ${MASTER_LOG}"
