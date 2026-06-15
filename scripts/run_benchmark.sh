#!/bin/bash
# ============================================================================
# Benchmark runner — executes the current classification panel end-to-end.
# Sample-level outputs are written to the canonical sample root configured by
# out_dir; benchmark summaries/audit snapshots are written to
# benchmark.output_dir/benchmark_runs/<ts>/.
#
# Usage:
#   bash scripts/run_benchmark.sh                 # full panel from scratch
#   bash scripts/run_benchmark.sh --from report   # skip to R/08 only
#   bash scripts/run_benchmark.sh --from aucell   # rerun AUCell + report
#   bash scripts/run_benchmark.sh --resume        # continue from checkpoints
#   bash scripts/run_benchmark.sh --label my-tag  # tag this run in history
#
# All flags before ``--label <tag>`` are forwarded to run_pipeline.sh. The
# ``--label`` flag is consumed here and passed into benchmark_summarize.py
# so it shows up in benchmark_runs/history.jsonl for regression tracking.
#
# CellBender is automatically cached under
# {out_dir}/{sid}/cellbender/{sid}_out_filtered.h5 across iterations (see
# python/01_qc_ambient.py:62). Change classification logic => rerun with
# --from report to iterate in minutes, not hours.
# ============================================================================
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

BENCHMARK_CONFIG="${BENCHMARK_CONFIG:-configs/benchmark_panel.yaml}"

# Split flags: everything except --label is forwarded to run_pipeline.sh.
PIPELINE_ARGS=()
LABEL=""
while [[ "$#" -gt 0 ]]; do
  case "$1" in
    --label)
      LABEL="$2"; shift 2 ;;
    --label=*)
      LABEL="${1#--label=}"; shift ;;
    *)
      PIPELINE_ARGS+=("$1"); shift ;;
  esac
done

echo "========================================================"
echo "  Classification Benchmark Panel                        "
echo "========================================================"
echo "  Config: $BENCHMARK_CONFIG"
if [[ -n "$LABEL" ]]; then
  echo "  Label:  $LABEL"
fi
echo "  Pipeline args: ${PIPELINE_ARGS[*]:-<default>}"
echo "========================================================"

export SCRNA_CONFIG_PATH="$BENCHMARK_CONFIG"
# V10_CONFIG_PATH kept as backward-compatible alias (see config_utils).
export V10_CONFIG_PATH="$BENCHMARK_CONFIG"

# 1) Run the pipeline (CellBender auto-cached by out_dir).
bash "$REPO_ROOT/run_pipeline.sh" "${PIPELINE_ARGS[@]}"

# 2) Resolve python for summarizer (prefer sc_env if available).
PY="python3"
if [[ -x "$HOME/miniconda3/envs/sc_env/bin/python" ]]; then
  PY="$HOME/miniconda3/envs/sc_env/bin/python"
fi

# 3) Cross-sample summary + regression deltas.
echo ""
echo "========================================================"
echo "  Benchmark summary                                     "
echo "========================================================"
SUMMARIZE_ARGS=("--config" "$BENCHMARK_CONFIG")
if [[ -n "$LABEL" ]]; then
  SUMMARIZE_ARGS+=("--label" "$LABEL")
fi
"$PY" "$REPO_ROOT/scripts/benchmark_summarize.py" "${SUMMARIZE_ARGS[@]}"
