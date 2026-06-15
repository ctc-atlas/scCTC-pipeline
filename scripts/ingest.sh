#!/bin/bash
# 新硬盘数据入库
#
# 用法:
#   bash scripts/ingest.sh <snapshot_csv> [--disk /mnt/disk_path] [--batch 2026wk18] [--dry-run]
#
# 功能（委托 scripts/sync_manifest.py 实现）:
#   1. 解析实验室 CSV 快照，识别新样本
#   2. 创建 FASTQ/matrix symlinks 到 /path/to/scRNA-samples/<SID>/
#   3. 追加新行到 /path/to/scRNA-samples/sample_data_map.tsv
#   4. 不做任何计算；原始数据留在硬盘原位
#
# 示例:
#   bash scripts/ingest.sh docs/snapshots/scRNA-seq-list-20260425.csv --batch 2026wk18
#   bash scripts/ingest.sh docs/snapshots/scRNA-seq-list-20260425.csv --dry-run

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}/.."

PYTHON="$HOME/miniconda3/envs/sc_env/bin/python"

if [[ "$#" -lt 1 ]]; then
    echo "用法: bash scripts/ingest.sh <snapshot_csv> [--disk /path] [--batch TAG] [--dry-run]"
    exit 1
fi

SNAPSHOT_CSV="$1"; shift

EXTRA_ARGS=()
APPLY=true
while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --disk)     EXTRA_ARGS+=("--disk" "$2"); shift ;;
        --batch)    EXTRA_ARGS+=("--batch" "$2"); shift ;;
        --dry-run)  APPLY=false ;;
        *) echo "[FATAL] Unknown flag: $1"; exit 1 ;;
    esac
    shift
done

if [[ ! -f "$SNAPSHOT_CSV" ]]; then
    echo "[FATAL] CSV 快照不存在: $SNAPSHOT_CSV"
    exit 2
fi

HAS_BATCH=false
for arg in "${EXTRA_ARGS[@]}"; do
    [[ "$arg" == "--batch" ]] && HAS_BATCH=true && break
done
if [[ "$HAS_BATCH" = false && "$APPLY" = true ]]; then
    echo "[WARN] --batch 未指定，新样本的 batch 字段将为空，后续 --batch 过滤将无法匹配。"
    echo "       建议: bash scripts/ingest.sh $SNAPSHOT_CSV --batch 2026wk18 ..."
fi

if [[ "$APPLY" = true ]]; then
    echo "[INGEST] 写入模式: $SNAPSHOT_CSV"
    "$PYTHON" scripts/sync_manifest.py "$SNAPSHOT_CSV" --apply "${EXTRA_ARGS[@]}"
else
    echo "[INGEST] 预览模式 (dry-run): $SNAPSHOT_CSV"
    "$PYTHON" scripts/sync_manifest.py "$SNAPSHOT_CSV" "${EXTRA_ARGS[@]}"
fi
