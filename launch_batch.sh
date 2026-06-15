#!/bin/bash
# Self-contained launcher: creates dirs, then runs batch pipeline in background
set -e
cd "$(dirname "$0")"
CONFIG="${SCRNA_CONFIG_PATH:-${V10_CONFIG_PATH:-configs/run_config_full.yaml}}"
OUT_DIR=$(
  BATCH_CONFIG="$CONFIG" python3 - <<'PY'
import os
import sys

sys.path.insert(0, 'python')
from config_utils import load_config

cfg = load_config(os.environ['BATCH_CONFIG'])
print(cfg['out_dir'])
PY
)
LOG_DIR="${OUT_DIR}/.batch_logs"
mkdir -p "$LOG_DIR"
export SCRNA_CONFIG_PATH="$CONFIG"
export V10_CONFIG_PATH="$CONFIG"
echo "Starting batch pipeline at $(date)..."
setsid bash run_batch.sh "$@" > "${LOG_DIR}/nohup_batch.log" 2>&1 &
BGPID=$!
echo "Batch pipeline launched with PID=$BGPID"
echo "Config: ${CONFIG}"
echo "Monitor with: tail -f ${LOG_DIR}/nohup_batch.log"
echo "Detailed logs: ${LOG_DIR}/"
