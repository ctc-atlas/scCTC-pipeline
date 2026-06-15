#!/bin/bash
# run_pan_leuko_benchmark.sh — Q6 芯片 pan-leuko 专项回归面板
#
# 用途：验证 R/09_pan_leuko.R CD4/CD8 门控修复效果。
# 耗时：7 样本 × ~3 min (--from pan_leuko) ≈ 20-25 分钟
#
# 用法：
#   bash scripts/run_pan_leuko_benchmark.sh
#   bash scripts/run_pan_leuko_benchmark.sh --label my-tag
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

BENCHMARK_CONFIG="${BENCHMARK_CONFIG:-configs/pan_leuko_benchmark.yaml}"
PIPELINE_FLAGS="--from pan_leuko"
LABEL=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --label) LABEL="$2"; shift 2 ;;
    *)       PIPELINE_FLAGS="$PIPELINE_FLAGS $1"; shift ;;
  esac
done

OUT_DIR="$(~/miniconda3/envs/sc_env/bin/python -c "
import sys; sys.path.insert(0, 'python')
from config_utils import load_config
cfg = load_config('$BENCHMARK_CONFIG')
print(cfg['out_dir'])
")"

RUN_TS="$(date -u +%Y%m%dT%H%M%SZ)"
PAN_BENCH_DIR="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/pan_leuko_benchmark_runs"
RUN_DIR="$PAN_BENCH_DIR/$RUN_TS"
mkdir -p "$RUN_DIR"

echo "============================================================"
echo "  Pan-leuko Benchmark  label=${LABEL:-unlabeled}  ts=$RUN_TS"
echo "  config: $BENCHMARK_CONFIG"
echo "  out:    $RUN_DIR"
echo "============================================================"

SIDS=$(~/miniconda3/envs/sc_env/bin/python -c "
import sys; sys.path.insert(0, 'python')
from config_utils import load_config
cfg = load_config('$BENCHMARK_CONFIG')
print(' '.join(s['id'] for s in cfg.get('samples', [])))
")

CKPT_DIR="$OUT_DIR/.pipeline_checkpoints"
for sid in $SIDS; do
  echo "  ---- [$sid] $(date '+%H:%M:%S') ----"
  rm -f "$CKPT_DIR/pan_leuko.done"
  SCRNA_CONFIG_PATH="$BENCHMARK_CONFIG" bash run_pipeline.sh $PIPELINE_FLAGS --samples "$sid"
  echo "  ---- [$sid] DONE ----"
done

echo ""
echo "============================================================"
echo "  Benchmark pipeline complete — running summarizer"
echo "============================================================"

~/miniconda3/envs/sc_env/bin/python scripts/pan_leuko_benchmark_summarize.py \
  --config "$BENCHMARK_CONFIG" \
  --run-dir "$RUN_DIR" \
  --label "${LABEL:-unlabeled}" \
  --audit-root "$OUT_DIR/_strategy_audit"

echo ""
SUMMARY="$RUN_DIR/summary.md"
OVERALL=$(grep -m1 "^# Pan-leuko Benchmark" "$SUMMARY" 2>/dev/null | grep -oE "PASS|WARN|FAIL" || echo "?")
echo "[BENCHMARK] overall=$OVERALL  run_dir=$RUN_DIR"
echo "[BENCHMARK]   md  = $SUMMARY"
