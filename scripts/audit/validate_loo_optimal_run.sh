#!/bin/bash
# 最后一锤：建"最优 ref"(芯片匹配 Q115 微孔 + 多 donor + 大 cap) + 打分时 depth_match 开，
# 用**固定 CNV_Z 阈**看健康 WBC 假阳能否逼近 0 —— 直接判定"足够好的 ref 能否替代 refute"。
# 测样 = 留出的 Q115 微孔健康 RM260317/323/324-2（非贡献者）。不预判，看数据。
set -uo pipefail
cd "$(dirname "$0")/../.."
export SCRNA_REPO_ROOT="$(pwd)"
R="$HOME/miniconda3/envs/sc_env/bin/Rscript"
PROD="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}"; CFG=configs/build_platform_refs_20260605.yaml
ROOT="$PROD/_platform_ref_loo_pr"
OPTREF="$PROD/.pooled_wbc_ref_optimal_loo_20260605"
# 8 个 Q115 微孔健康 donor（芯片匹配测样 Q115;排除留出 RM260317/323/324;丢 Q6 的 RM260506-1/-4）
OPT_SAMPLES="RM260316-2,RM260318-2,RM260318-4,RM260325-2,RM260402-2,RM260402-4,RM260506-2,RM260506-3"
TEST_SAMPLES="RM260317-2 RM260323-2 RM260324-2"

echo "==== 建最优 ref(Q115 微孔, cap 400) ===="
[ -f "$OPTREF/pooled_wbc_counts.rds" ] || \
  $R R/10_build_pooled_wbc_ref.R --config "$CFG" --samples "$OPT_SAMPLES" --max_per_group_per_sample 400 --out_dir "$OPTREF"
echo "--- 最优 ref 组成 ---"; cat "$OPTREF/ref_group_counts.csv"

for SID in $TEST_SAMPLES; do
  OUT="$ROOT/${SID}__optimal_ref"; SD="$OUT/$SID"
  FMB="$SD/processed/${SID}_final_malignant_barcodes.csv"
  [ -f "$FMB" ] && { echo "[skip] $SID optimal"; continue; }
  rm -rf "$SD"; mkdir -p "$SD/processed"
  ln -sf "$PROD/$SID/processed/${SID}_normalized.rds"        "$SD/processed/"
  ln -sf "$PROD/$SID/processed/${SID}_infercnv_metadata.csv" "$SD/processed/"
  ln -sf "$PROD/$SID/pileup" "$SD/pileup"; ln -sf "$PROD/$SID/bridge" "$SD/bridge"
  C="$ROOT/cfg_${SID}_optimal_ref.yaml"
  cat > "$C" <<EOF
extends: $SCRNA_REPO_ROOT/configs/run_config_all_samples_20260602.yaml
output:
  root_dir: $OUT
  audit_dir: $OUT/_strategy_audit
thresholds:
  infercnv:
    pooled_wbc_ref_path: $OPTREF/pooled_wbc_counts.rds
    depth_match: true
  numbat:
    force_rerun: true
    lambdas_ref_path: $OPTREF/lambdas_ref_pooled_wbc.rds
EOF
  echo "[run] $SID optimal_ref (depth_match ON)"
  setsid bash -c "SCRNA_CONFIG_PATH='$C' bash run_pipeline.sh --from infercnv --samples '$SID' > '$ROOT/log_${SID}_optimal_ref.txt' 2>&1" &
  PGID=$!
  for i in $(seq 1 90); do [ -f "$FMB" ] && break; kill -0 "$PGID" 2>/dev/null || break; sleep 30; done
  sleep 10; kill -- -"$PGID" 2>/dev/null; wait "$PGID" 2>/dev/null
  [ -f "$FMB" ] && echo "[done] $SID optimal" || { echo "[FAIL] $SID optimal"; tail -6 "$ROOT/log_${SID}_optimal_ref.txt"; }
done

echo "==================== 最后一锤:固定阈 WBC 假阳，最优 vs 微孔 vs mixed ===================="
$R -e '
root<-paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_platform_ref_loo_pr"); sids<-c("RM260317-2","RM260323-2","RM260324-2")
cat(sprintf("%-12s %-14s %8s %8s %8s\n","sample","ref","Z>3","Z>5","Z>8"))
for(sid in sids){
  md<-read.csv(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_infercnv_metadata.csv"),sid,sid),row.names=1,check.names=FALSE)
  wb<-grepl("^Ref_",md$Class); names(wb)<-rownames(md)
  for(arm in c("optimal_ref","microwell_ref","mixed_ref")){
    f<-file.path(root,paste0(sid,"__",arm),sid,"processed",paste0(sid,"_final_malignant_barcodes.csv"))
    if(!file.exists(f)){cat(sprintf("%-12s %-14s (无)\n",sid,arm));next}
    d<-read.csv(f,stringsAsFactors=FALSE); w<-wb[d$Barcode]; w[is.na(w)]<-FALSE
    z<-d$CNV_Z_Score[w]; z<-z[!is.na(z)]
    cat(sprintf("%-12s %-14s %8d %8d %8d\n", sid, arm, sum(z>3), sum(z>5), sum(z>8)))
  }
  cat("\n")
}
cat("判定:最优 ref Z>3<~50 且 Z>5<~10(比微孔 451/56 低一数量级)→命题翻盘;仍几百→refute 结构必需。\n")'
