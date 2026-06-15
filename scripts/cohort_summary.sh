#!/bin/bash
# 全队列汇总报告入口
#
# 用法:
#   bash scripts/cohort_summary.sh
#   bash scripts/cohort_summary.sh --config configs/run_config_full.yaml
#   bash scripts/cohort_summary.sh --out-dir /path/to/scRNA-results

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}/.."

PYTHON="$HOME/miniconda3/envs/sc_env/bin/python"

if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate sc_env 2>/dev/null || true
fi
export PATH="$HOME/miniconda3/envs/sc_env/bin:$PATH"

"$PYTHON" scripts/cohort_summary.py "$@"
