#!/bin/bash
# 决定性一跑（advisor）：pure-droplet 是稻草人基线（缺中性粒→垃圾 CNV，非生产问题）。
# 生产 ref 是 v3-mixed（含两平台、满是微孔中性粒）。建一个 mixed-holdout ref（dp_loo ∪ mw_loo，
# 两平台、同样留 RM260317/323/324）模拟 v3 组成但**不自指**（v3 含这 3 donor，自指会美化 v3）。
# 比 mixed-holdout vs micro-holdout 的 escaper（健康 WBC 逃 refute 判癌）：
#   mixed ≈ micro(≈0) → 平台 ref 对生产无增量，droplet 结果只是"别用缺谱系的 ref"→ ship depth_match 搁置平台 ref。
#   mixed ≫ 0        → v3-like 基线即便有微孔中性粒仍漏 → 平台 ref 有生产价值。
set -uo pipefail
cd "$(dirname "$0")/../.."
export SCRNA_REPO_ROOT="$(pwd)"
R="$HOME/miniconda3/envs/sc_env/bin/Rscript"
PROD="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}"; CFG=configs/build_platform_refs_20260605.yaml
ROOT="$PROD/_platform_ref_loo_pr"   # 复用 post-refute 根，沿用 micro/droplet 已有结果
MIXREF="$PROD/.pooled_wbc_ref_mixed_loo_20260605"
TEST_SAMPLES="RM260317-2 RM260323-2 RM260324-2"

# ① mixed-holdout 样本 = dp_loo ∪ mw_loo（都已排除 3 个留出 donor）
MIX="$(cat /tmp/dp_loo.txt),$(cat /tmp/mw_loo.txt)"
echo "mixed-holdout samples: $(echo $MIX | tr ',' '\n' | grep -c .) (两平台)"

# ② 建 mixed-holdout ref
echo "==== 建 mixed-holdout ref ===="
[ -f "$MIXREF/pooled_wbc_counts.rds" ] || $R R/10_build_pooled_wbc_ref.R --config "$CFG" --samples "$MIX" --out_dir "$MIXREF"
echo "--- mixed ref 中性粒(应丰富,像 v3)---"; grep -iE "Neut" "$MIXREF/ref_group_counts.csv"

# ③ 3 测样打分 vs mixed-holdout（自己的 lambdas）
for SID in $TEST_SAMPLES; do
  OUT="$ROOT/${SID}__mixed_ref"; SD="$OUT/$SID"
  FMB="$SD/processed/${SID}_final_malignant_barcodes.csv"
  [ -f "$FMB" ] && { echo "[skip] $SID mixed_ref"; continue; }
  rm -rf "$SD"; mkdir -p "$SD/processed"
  ln -sf "$PROD/$SID/processed/${SID}_normalized.rds"        "$SD/processed/"
  ln -sf "$PROD/$SID/processed/${SID}_infercnv_metadata.csv" "$SD/processed/"
  ln -sf "$PROD/$SID/pileup" "$SD/pileup"; ln -sf "$PROD/$SID/bridge" "$SD/bridge"
  C="$ROOT/cfg_${SID}_mixed_ref.yaml"
  cat > "$C" <<EOF
extends: $SCRNA_REPO_ROOT/configs/run_config_all_samples_20260602.yaml
output:
  root_dir: $OUT
  audit_dir: $OUT/_strategy_audit
thresholds:
  infercnv:
    pooled_wbc_ref_path: $MIXREF/pooled_wbc_counts.rds
  numbat:
    force_rerun: true
    lambdas_ref_path: $MIXREF/lambdas_ref_pooled_wbc.rds
EOF
  echo "[run] $SID mixed_ref"
  setsid bash -c "SCRNA_CONFIG_PATH='$C' bash run_pipeline.sh --from infercnv --samples '$SID' > '$ROOT/log_${SID}_mixed_ref.txt' 2>&1" &
  PGID=$!
  for i in $(seq 1 90); do [ -f "$FMB" ] && break; kill -0 "$PGID" 2>/dev/null || break; sleep 30; done
  sleep 10; kill -- -"$PGID" 2>/dev/null; wait "$PGID" 2>/dev/null
  [ -f "$FMB" ] && echo "[done] $SID mixed_ref" || { echo "[FAIL] $SID mixed_ref"; tail -6 "$ROOT/log_${SID}_mixed_ref.txt"; }
done

# ④ 三臂 escaper 对比(micro = 同平台, mixed = v3-like, droplet = 稻草人)
echo "==================== 决定性对比:escaper(健康 WBC Verified_Tumor) ===================="
$R -e '
root<-paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_platform_ref_loo_pr"); sids<-c("RM260317-2","RM260323-2","RM260324-2")
POS<-c("Confident_CNV","Supported_CNV","Expression_Only_CNV","BAF_Only_CNV")
cat(sprintf("%-12s %16s %16s %16s\n","test(健康)","micro escaper","mixed escaper","droplet escaper"))
for(sid in sids){
  md<-read.csv(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_infercnv_metadata.csv"),sid,sid),row.names=1,check.names=FALSE)
  wb<-grepl("^Ref_",md$Class); names(wb)<-rownames(md); o<-c()
  for(arm in c("microwell_ref","mixed_ref","droplet_ref")){
    f<-file.path(root,paste0(sid,"__",arm),sid,"processed",paste0(sid,"_final_malignant_barcodes.csv"))
    if(!file.exists(f)){o[arm]<-"NA";next}
    d<-read.csv(f,stringsAsFactors=FALSE); w<-wb[d$Barcode]; w[is.na(w)]<-FALSE
    o[arm]<-as.character(sum(w & d$CNV_Verify_Status=="Verified_Tumor"))
  }
  cat(sprintf("%-12s %16s %16s %16s\n", sid, o["microwell_ref"],o["mixed_ref"],o["droplet_ref"]))
}
cat("\nmixed≈micro(≈0)→平台ref对生产无增量;mixed≫0→平台ref有生产价值(v3-like 即便有微孔中性粒仍漏)。\n")'
