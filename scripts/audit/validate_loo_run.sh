#!/bin/bash
# 干净重验：leave-one-donor-out 健康 microwell，比 pure-droplet vs pure-microwell（production-built ref）。
# 复现跨平台实验的真命题（A_microwell < B_droplet），但用 R/10 完整卫生(CNV_Z/Phase6/Tukey/mask)建 ref。
# 留出的是**纯健康** donor → 每个 CNV+ 都是 FP（绕开坏掉的 TP 指标）。
#
# 步骤：① 从 candidates 减去留出 donor，按平台出两个 ref-set 列表
#       ② R/10 ×2 建 mw_holdout / dp_holdout ref（外部 out_dir）
#       ③ 每个留出测样 × {droplet-ref, microwell-ref} 跑 R/05+R/06 隔离
#       ④ 比 WBC-FP（健康→Ref_* 的 CNV+ 全是假阳）
# 用法: bash scripts/audit/validate_loo_run.sh
set -uo pipefail
cd "$(dirname "$0")/../.."
export SCRNA_REPO_ROOT="$(pwd)"
R="$HOME/miniconda3/envs/sc_env/bin/Rscript"
PROD="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}"
CFG=configs/build_platform_refs_20260605.yaml
ROOT="$PROD/_platform_ref_loo"; mkdir -p "$ROOT"
HOLDOUT_RE='^RM2603(17|23|24)-'          # 留出 donor（全版本）从两个 ref 排除
TEST_SAMPLES="RM260317-2 RM260323-2 RM260324-2"   # 留出的纯健康 microwell 测样
MWREF="$PROD/.pooled_wbc_ref_mw_loo_20260605"
DPREF="$PROD/.pooled_wbc_ref_dp_loo_20260605"

# ① ref-set 列表（candidates 减留出）
$R -e '
cand<-read.csv("/tmp/platform_ref_candidates.csv",stringsAsFactors=FALSE)
ho<-grepl("^RM2603(17|23|24)-",cand$sid); cand<-cand[!ho,]
writeLines(paste(cand$sid[cand$platform=="droplet"],collapse=","), "/tmp/dp_loo.txt")
writeLines(paste(cand$sid[cand$platform=="microwell"],collapse=","),"/tmp/mw_loo.txt")
cat(sprintf("ref-set: droplet=%d microwell=%d (已减留出 RM260317/323/324)\n",
  sum(cand$platform=="droplet"),sum(cand$platform=="microwell")))'
DP=$(cat /tmp/dp_loo.txt); MW=$(cat /tmp/mw_loo.txt)

# ② 建两个 holdout ref
echo "==== 建 microwell holdout ref ===="
[ -f "$MWREF/pooled_wbc_counts.rds" ] || $R R/10_build_pooled_wbc_ref.R --config "$CFG" --samples "$MW" --out_dir "$MWREF"
echo "==== 建 droplet holdout ref ===="
[ -f "$DPREF/pooled_wbc_counts.rds" ] || $R R/10_build_pooled_wbc_ref.R --config "$CFG" --samples "$DP" --out_dir "$DPREF"

# ③ 每测样 × 2 ref 隔离打分
declare -A REF=( [microwell_ref]="$MWREF/pooled_wbc_counts.rds" [droplet_ref]="$DPREF/pooled_wbc_counts.rds" )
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
    pooled_wbc_ref_path: ${REF[$ARM]}
  numbat:
    force_rerun: true
    lambdas_ref_path: null
EOF
  echo "[run] $SID $ARM"
  setsid bash -c "SCRNA_CONFIG_PATH='$C' bash run_pipeline.sh --from infercnv --samples '$SID' > '$ROOT/log_${SID}_${ARM}.txt' 2>&1" &
  PGID=$!
  for i in $(seq 1 80); do [ -f "$FMB" ] && break; kill -0 "$PGID" 2>/dev/null || break; sleep 30; done
  sleep 8; kill -- -"$PGID" 2>/dev/null; wait "$PGID" 2>/dev/null
  [ -f "$FMB" ] && echo "[done] $SID $ARM" || { echo "[FAIL] $SID $ARM"; tail -6 "$ROOT/log_${SID}_${ARM}.txt"; }
 done
done

# ④ WBC-FP 对比（健康→所有 CNV+ 都是假阳）
echo "==================== leave-one-out 健康 WBC-FP：同平台 vs 跨平台 ===================="
$R -e '
root<-paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_platform_ref_loo")
POS<-c("Confident_CNV","Supported_CNV","Expression_Only_CNV","BAF_Only_CNV")
sids<-c("RM260317-2","RM260323-2","RM260324-2")
cat(sprintf("%-14s %16s %16s %10s\n","test(健康)","microwell_ref FP","droplet_ref FP","同平台胜?"))
for(sid in sids){
  md<-read.csv(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_infercnv_metadata.csv"),sid,sid),row.names=1,check.names=FALSE)
  iswbc<-grepl("^Ref_",md$Class); names(iswbc)<-rownames(md)
  v<-c()
  for(arm in c("microwell_ref","droplet_ref")){
    f<-file.path(root,paste0(sid,"__",arm),sid,"processed",paste0(sid,"_final_malignant_barcodes.csv"))
    if(!file.exists(f)){v[arm]<-NA;next}
    d<-read.csv(f,stringsAsFactors=FALSE); w<-iswbc[d$Barcode]; w[is.na(w)]<-FALSE
    v[arm]<-sum(w & d$CNV_Evidence_Class %in% POS)
  }
  win<-if(!is.na(v[1])&&!is.na(v[2])) ifelse(v[1]<v[2],"是 ✓","否 ✗") else "?"
  cat(sprintf("%-14s %16s %16s %10s\n", sid, v["microwell_ref"], v["droplet_ref"], win))
}
cat("\n复现实验=同平台(microwell_ref) FP < 跨平台(droplet_ref) FP。\n")'
