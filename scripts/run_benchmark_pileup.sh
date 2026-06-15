#!/bin/bash
# Benchmark panel 样本批量 cellsnp-lite pileup。
# 用法:
#   bash scripts/run_benchmark_pileup.sh                 # 跑 benchmark 6 样本中缺 pileup 的
#   bash scripts/run_benchmark_pileup.sh --all            # 强制全部重跑
#   bash scripts/run_benchmark_pileup.sh SID1 SID2 ...   # 指定样本
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

# 默认参数（可被环境变量覆盖）
SNP_VCF="${PILEUP_SNP_VCF:-/path/to/references/numbat/snp_vcf/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.chr_prefix.vcf.gz}"
SAMPLES_ROOT="${SCRNA_SAMPLES_ROOT:-/path/to/scRNA-samples}"
RESULTS_ROOT="${SCRNA_RESULTS_ROOT:-/path/to/scRNA-results}"
NCORES="${PILEUP_NCORES:-8}"
LOG="$RESULTS_ROOT/benchmark_pileup.log"

# Benchmark panel 样本列表（与 configs/benchmark_panel.yaml 一致）
BENCHMARK_SIDS=(
    CTC-20260101-1
    CTC_20260103_1_xingeyuan
    WBC-20250725-1
    WBC-20251014-1
    WBC-20250616-2
    WBC-20251124-1
)

# Activate conda
eval "$(~/miniconda3/bin/conda shell.bash hook)"
conda activate sc_env

FORCE_ALL=false
CUSTOM_SIDS=()

for arg in "$@"; do
    if [ "$arg" = "--all" ]; then
        FORCE_ALL=true
    else
        CUSTOM_SIDS+=("$arg")
    fi
done

if [ ${#CUSTOM_SIDS[@]} -gt 0 ]; then
    SIDS=("${CUSTOM_SIDS[@]}")
else
    SIDS=("${BENCHMARK_SIDS[@]}")
fi

echo "[$(date +%H:%M:%S)] Benchmark pileup batch start (${#SIDS[@]} samples)" | tee "$LOG"

DONE_COUNT=0
SKIP_COUNT=0
FAIL_COUNT=0

for sid in "${SIDS[@]}"; do
    PILEUP_DIR="$RESULTS_ROOT/$sid/pileup"

    if [ "$FORCE_ALL" = false ] && [ -f "$PILEUP_DIR/cellSNP.base.vcf.gz" -o -f "$PILEUP_DIR/cellSNP.base.vcf" ]; then
        echo "[$(date +%H:%M:%S)] SKIP $sid — pileup already exists" | tee -a "$LOG"
        SKIP_COUNT=$((SKIP_COUNT + 1))
        continue
    fi

    BAM=$(readlink -f "$SAMPLES_ROOT/$sid/bam/"*.bam 2>/dev/null | head -1)
    BRIDGE="$RESULTS_ROOT/$sid/bridge"
    RAW=$(readlink -f "$SAMPLES_ROOT/$sid/matrix/raw" 2>/dev/null)
    BRIDGE="$RESULTS_ROOT/$sid/bridge"

    BC=""
    [ -f "$BRIDGE/barcodes.tsv.gz" ] && BC="$BRIDGE/barcodes.tsv.gz"
    [ -z "$BC" ] && [ -f "$BRIDGE/barcodes.tsv" ] && BC="$BRIDGE/barcodes.tsv"

    if [ -z "$BAM" ] || [ ! -f "$BAM" ]; then
        echo "[$(date +%H:%M:%S)] SKIP $sid — no BAM found" | tee -a "$LOG"
        SKIP_COUNT=$((SKIP_COUNT + 1))
        continue
    fi
    if [ -z "$RAW" ] || [ ! -d "$RAW" ]; then
        echo "[$(date +%H:%M:%S)] SKIP $sid — no raw matrix found" | tee -a "$LOG"
        SKIP_COUNT=$((SKIP_COUNT + 1))
        continue
    fi
    if [ -z "$BC" ]; then
        echo "[$(date +%H:%M:%S)] SKIP $sid — no delayed-QC bridge barcodes found" | tee -a "$LOG"
        SKIP_COUNT=$((SKIP_COUNT + 1))
        continue
    fi

    mkdir -p "$PILEUP_DIR"
    echo "[$(date +%H:%M:%S)] START $sid (BAM=$(basename "$BAM"), $(du -sh "$BAM" | cut -f1))" | tee -a "$LOG"

    if cellsnp-lite \
        -s "$BAM" \
        -b "$BC" \
        -O "$PILEUP_DIR" \
        -R "$SNP_VCF" \
        -p "$NCORES" \
        --minMAF 0 \
        --minCOUNT 0 \
        --gzip \
        2>&1 | tail -5 | tee -a "$LOG"; then
        echo "[$(date +%H:%M:%S)] DONE $sid" | tee -a "$LOG"
        DONE_COUNT=$((DONE_COUNT + 1))
    else
        echo "[$(date +%H:%M:%S)] FAIL $sid" | tee -a "$LOG"
        FAIL_COUNT=$((FAIL_COUNT + 1))
    fi
done

echo "[$(date +%H:%M:%S)] All pileup complete: $DONE_COUNT done, $SKIP_COUNT skipped, $FAIL_COUNT failed" | tee -a "$LOG"
