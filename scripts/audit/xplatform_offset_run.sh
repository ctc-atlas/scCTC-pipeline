#!/bin/bash
# 跨平台偏移实验 runner：同一 test 样本，3 个参照臂分别跑 R/05+R/06，比 CNV+ 假阳。
#   A_microwell (same-platform) / B_droplet (cross-platform) / C_droplet_depthmatched
# 隔离：每臂独立 out_dir + 符号链接输入(只读) + 清 infercnv/numbat 缓存 + force_rerun。
# 用法: bash scripts/audit/xplatform_offset_run.sh <TEST_SID> <REFS_ROOT> <RESULTS_ROOT> <BASE_CFG>
set -uo pipefail
cd "$(dirname "$0")/../.."
export SCRNA_REPO_ROOT="$(pwd)"
RSCRIPT="$HOME/miniconda3/envs/sc_env/bin/Rscript"

TEST_SID="$1"; REFS_ROOT="$2"; RESULTS_ROOT="$3"; BASE_CFG="$4"
PROD="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}"
mkdir -p "$RESULTS_ROOT"

for ARM in A_microwell B_droplet C_droplet_depthmatched; do
  echo "==================== ARM $ARM ===================="
  OUT="$RESULTS_ROOT/run_$ARM"
  SD="$OUT/$TEST_SID"
  rm -rf "$SD"; mkdir -p "$SD/processed"
  # 只读输入符号链接（R/05/R/06 读 normalized.rds + infercnv_metadata.csv；Numbat 读 pileup）
  ln -sf "$PROD/$TEST_SID/processed/${TEST_SID}_normalized.rds"        "$SD/processed/"
  ln -sf "$PROD/$TEST_SID/processed/${TEST_SID}_infercnv_metadata.csv" "$SD/processed/"
  ln -sf "$PROD/$TEST_SID/pileup"                                       "$SD/pileup"
  ln -sf "$PROD/$TEST_SID/bridge"                                       "$SD/bridge"   # prereq check 要 bridge/barcodes.tsv.gz
  # probe config
  CFG="$RESULTS_ROOT/cfg_$ARM.yaml"
  # 隔离关键：必须覆盖 output.root_dir（优先级 1），顶层 out_dir 会被 base 的 output.root_dir 压掉
  cat > "$CFG" <<EOF
extends: $SCRNA_REPO_ROOT/$BASE_CFG
output:
  root_dir: $OUT
  audit_dir: $OUT/_strategy_audit
thresholds:
  infercnv:
    pooled_wbc_ref_path: $REFS_ROOT/$ARM/pooled_wbc_counts.rds
  numbat:
    force_rerun: true
    lambdas_ref_path: null
EOF
  FMB="$SD/processed/${TEST_SID}_final_malignant_barcodes.csv"
  if [ -f "$FMB" ]; then echo "[skip] $ARM 已有输出"; continue; fi
  echo "[run] $ARM → $OUT  (ref: $REFS_ROOT/$ARM)"
  # setsid 新进程组起管线；轮询到 final_malignant 出现即 kill 整组(跳过 aucell/report 等下游)
  setsid bash -c "SCRNA_CONFIG_PATH='$CFG' bash run_pipeline.sh --from infercnv --samples '$TEST_SID' > '$RESULTS_ROOT/log_$ARM.txt' 2>&1" &
  PGID=$!
  for i in $(seq 1 60); do
    [ -f "$FMB" ] && break
    kill -0 "$PGID" 2>/dev/null || break   # 管线已退(失败)
    sleep 30
  done
  sleep 8
  kill -- -"$PGID" 2>/dev/null; wait "$PGID" 2>/dev/null
  RC=0
  if [ -f "$FMB" ]; then
    echo "[done] $ARM rc=$RC → $FMB"
  else
    echo "[FAIL] $ARM rc=$RC，无 final_malignant_barcodes（见 log_$ARM.txt tail）"; tail -8 "$RESULTS_ROOT/log_$ARM.txt"
  fi
done

echo "==================== CNV+ 假阳对比 ===================="
$RSCRIPT -e '
a <- commandArgs(trailingOnly=TRUE); root<-a[1]; sid<-a[2]
arms <- c("A_microwell","B_droplet","C_droplet_depthmatched")
POS <- c("Confident_CNV","Supported_CNV","Expression_Only_CNV","BAF_Only_CNV")
cat(sprintf("%-26s %8s %10s %8s %8s %12s\n","arm","n_cell","FP(CNV+)","ExprOnly","BAF_Only","Verified_Tumor"))
for(arm in arms){
  f <- file.path(root, paste0("run_",arm), sid, "processed", paste0(sid,"_final_malignant_barcodes.csv"))
  if(!file.exists(f)){ cat(sprintf("%-26s  (无输出)\n",arm)); next }
  d <- read.csv(f, stringsAsFactors=FALSE)
  cat(sprintf("%-26s %8d %10d %8d %8d %12d\n", arm, nrow(d),
    sum(d$CNV_Evidence_Class %in% POS),
    sum(d$CNV_Evidence_Class=="Expression_Only_CNV"),
    sum(d$CNV_Evidence_Class=="BAF_Only_CNV"),
    sum(d$CNV_Verify_Status=="Verified_Tumor")))
}
' "$RESULTS_ROOT" "$TEST_SID"
