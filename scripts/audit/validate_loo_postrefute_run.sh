#!/bin/bash
# LOO 的 post-refute 重跑：复用已建的两个 holdout ref，但用**每个 ref 自己的 lambdas**让 Numbat 验证
# 真正跑起来（上一轮 lambdas=null 废了 verify → escaper 测不准）。健康测样 → WBC 被判 Verified_Tumor
# = 逃过 refute 的最终假阳。比同平台 vs 跨平台的 escaper，回答"更好 ref 是否削减 refute 漏网的最终 FP"。
set -uo pipefail
cd "$(dirname "$0")/../.."
export SCRNA_REPO_ROOT="$(pwd)"
R="$HOME/miniconda3/envs/sc_env/bin/Rscript"
PROD="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}"
ROOT="$PROD/_platform_ref_loo_pr"; mkdir -p "$ROOT"
TEST_SAMPLES="RM260317-2 RM260323-2 RM260324-2"
MWREF="$PROD/.pooled_wbc_ref_mw_loo_20260605"
DPREF="$PROD/.pooled_wbc_ref_dp_loo_20260605"
declare -A REF=( [microwell_ref]="$MWREF" [droplet_ref]="$DPREF" )

for SID in $TEST_SAMPLES; do
 for ARM in microwell_ref droplet_ref; do
  OUT="$ROOT/${SID}__${ARM}"; SD="$OUT/$SID"
  FMB="$SD/processed/${SID}_final_malignant_barcodes.csv"
  [ -f "$FMB" ] && { echo "[skip] $SID $ARM"; continue; }
  rm -rf "$SD"; mkdir -p "$SD/processed"
  ln -sf "$PROD/$SID/processed/${SID}_normalized.rds"        "$SD/processed/"
  ln -sf "$PROD/$SID/processed/${SID}_infercnv_metadata.csv" "$SD/processed/"
  ln -sf "$PROD/$SID/pileup" "$SD/pileup"; ln -sf "$PROD/$SID/bridge" "$SD/bridge"
  C="$ROOT/cfg_${SID}_${ARM}.yaml"
  cat > "$C" <<EOF
extends: $SCRNA_REPO_ROOT/configs/run_config_all_samples_20260602.yaml
output:
  root_dir: $OUT
  audit_dir: $OUT/_strategy_audit
thresholds:
  infercnv:
    pooled_wbc_ref_path: ${REF[$ARM]}/pooled_wbc_counts.rds
  numbat:
    force_rerun: true
    lambdas_ref_path: ${REF[$ARM]}/lambdas_ref_pooled_wbc.rds
EOF
  echo "[run] $SID $ARM (lambdas=${REF[$ARM]}/lambdas...)"
  setsid bash -c "SCRNA_CONFIG_PATH='$C' bash run_pipeline.sh --from infercnv --samples '$SID' > '$ROOT/log_${SID}_${ARM}.txt' 2>&1" &
  PGID=$!
  for i in $(seq 1 90); do [ -f "$FMB" ] && break; kill -0 "$PGID" 2>/dev/null || break; sleep 30; done
  sleep 10; kill -- -"$PGID" 2>/dev/null; wait "$PGID" 2>/dev/null
  [ -f "$FMB" ] && echo "[done] $SID $ARM" || { echo "[FAIL] $SID $ARM"; tail -6 "$ROOT/log_${SID}_${ARM}.txt"; }
 done
done

echo "==================== LOO post-refute：pre-refute(CNV+) vs escaper(WBC Verified_Tumor) ===================="
$R -e '
root<-paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_platform_ref_loo_pr")
POS<-c("Confident_CNV","Supported_CNV","Expression_Only_CNV","BAF_Only_CNV")
sids<-c("RM260317-2","RM260323-2","RM260324-2")
cat(sprintf("%-12s %26s %26s\n","test(健康)","microwell_ref pre/refuted/escaper","droplet_ref pre/refuted/escaper"))
for(sid in sids){
  md<-read.csv(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_infercnv_metadata.csv"),sid,sid),row.names=1,check.names=FALSE)
  wb<-grepl("^Ref_",md$Class); names(wb)<-rownames(md); o<-c()
  for(arm in c("microwell_ref","droplet_ref")){
    f<-file.path(root,paste0(sid,"__",arm),sid,"processed",paste0(sid,"_final_malignant_barcodes.csv"))
    if(!file.exists(f)){o[arm]<-"NA";next}
    d<-read.csv(f,stringsAsFactors=FALSE); w<-wb[d$Barcode]; w[is.na(w)]<-FALSE
    pre<-sum(w & d$CNV_Evidence_Class %in% POS)
    ref<-sum(w & d$CNV_Verify_Status=="Refuted_Artifact")
    esc<-sum(w & d$CNV_Verify_Status=="Verified_Tumor")
    o[arm]<-sprintf("%d / %d / %d", pre, ref, esc)
  }
  cat(sprintf("%-12s %26s %26s\n", sid, o["microwell_ref"], o["droplet_ref"]))
}
cat("\n判读:escaper=健康 WBC 逃过 refute 被判癌的最终假阳。同平台 escaper < 跨平台 → ref 在 refute 之上有净增量。\n")'
