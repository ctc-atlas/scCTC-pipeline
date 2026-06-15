#!/usr/bin/env bash
# scripts/audit/build_platform_refs_run.sh
# 用 build_platform_refs_20260605.yaml + curation 产出的两个 --samples 列表，跑 R/10 两遍，
# 各自建 droplet / microwell **健康** 平台匹配 ref（外部 out_dir，不写 worktree）。
# 顺序跑（每遍读数十个大 normalized.rds + infercnv_obj，避免双倍内存压力）。
set -euo pipefail
cd "$(dirname "$0")/../.."
R=~/miniconda3/envs/sc_env/bin/Rscript
CFG=configs/build_platform_refs_20260605.yaml
DP=$(cat /tmp/dp_samples.txt)
MW=$(cat /tmp/mw_samples.txt)
DROOT=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/.pooled_wbc_ref_droplet_20260605
MROOT=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/.pooled_wbc_ref_microwell_20260605

echo "==== [1/2] droplet 健康 ref → $DROOT ===="
$R R/10_build_pooled_wbc_ref.R --config "$CFG" --samples "$DP" --out_dir "$DROOT"

echo "==== [2/2] microwell 健康 ref → $MROOT ===="
$R R/10_build_pooled_wbc_ref.R --config "$CFG" --samples "$MW" --out_dir "$MROOT"

echo "==== DONE。ref_group_counts 速览（确认 microwell 真有 T/B/NK，对比 v3 零淋巴）===="
echo "--- droplet ---";   cat "$DROOT/ref_group_counts.csv"
echo "--- microwell ---"; cat "$MROOT/ref_group_counts.csv"
