#!/bin/bash
# 平台匹配 ref 验证 runner：同一 microwell **患者** 样本(非 ref 贡献者，防循环)，2 臂跑 R/05+R/06，
# 比 WBC 假阳(Ref_* 细胞被判 CNV+)与真癌 TP(Verified_Tumor)。
#   v3_mixed      : 生产混池 ref(droplet-heavy)  .pooled_wbc_ref_v3_20260516
#   microwell_new : 新建 microwell 健康平台匹配 ref .pooled_wbc_ref_microwell_20260605
# 隔离：每臂独立 out_dir(output.root_dir) + 只读符号链接输入 + numbat force_rerun。
# 用法: bash scripts/audit/validate_platform_ref_run.sh <TEST_SID> <RESULTS_ROOT> <BASE_CFG>
set -uo pipefail
cd "$(dirname "$0")/../.."
export SCRNA_REPO_ROOT="$(pwd)"
RSCRIPT="$HOME/miniconda3/envs/sc_env/bin/Rscript"
TEST_SID="$1"; RESULTS_ROOT="$2"; BASE_CFG="$3"
PROD="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}"
mkdir -p "$RESULTS_ROOT"

declare -A REF=(
  [v3_mixed]="$PROD/.pooled_wbc_ref_v3_20260516/pooled_wbc_counts.rds"
  [microwell_new]="$PROD/.pooled_wbc_ref_microwell_20260605/pooled_wbc_counts.rds"
)

for ARM in v3_mixed microwell_new; do
  echo "==================== ARM $ARM ===================="
  OUT="$RESULTS_ROOT/run_$ARM"; SD="$OUT/$TEST_SID"
  rm -rf "$SD"; mkdir -p "$SD/processed"
  ln -sf "$PROD/$TEST_SID/processed/${TEST_SID}_normalized.rds"        "$SD/processed/"
  ln -sf "$PROD/$TEST_SID/processed/${TEST_SID}_infercnv_metadata.csv" "$SD/processed/"
  ln -sf "$PROD/$TEST_SID/pileup"  "$SD/pileup"
  ln -sf "$PROD/$TEST_SID/bridge"  "$SD/bridge"
  CFG="$RESULTS_ROOT/cfg_$ARM.yaml"
  cat > "$CFG" <<EOF
extends: $SCRNA_REPO_ROOT/$BASE_CFG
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
  FMB="$SD/processed/${TEST_SID}_final_malignant_barcodes.csv"
  if [ -f "$FMB" ]; then echo "[skip] $ARM 已有输出"; continue; fi
  echo "[run] $ARM → $OUT  (ref: ${REF[$ARM]})"
  setsid bash -c "SCRNA_CONFIG_PATH='$CFG' bash run_pipeline.sh --from infercnv --samples '$TEST_SID' > '$RESULTS_ROOT/log_$ARM.txt' 2>&1" &
  PGID=$!
  for i in $(seq 1 80); do
    [ -f "$FMB" ] && break
    kill -0 "$PGID" 2>/dev/null || break
    sleep 30
  done
  sleep 8
  kill -- -"$PGID" 2>/dev/null; wait "$PGID" 2>/dev/null
  if [ -f "$FMB" ]; then echo "[done] $ARM → $FMB"; else echo "[FAIL] $ARM 无 final_malignant（见 log_$ARM.txt）"; tail -8 "$RESULTS_ROOT/log_$ARM.txt"; fi
done

echo "==================== WBC 假阳 / 真癌 TP 对比 ===================="
$RSCRIPT -e '
a<-commandArgs(trailingOnly=TRUE); root<-a[1]; sid<-a[2]
POS<-c("Confident_CNV","Supported_CNV","Expression_Only_CNV","BAF_Only_CNV")
md<-read.csv(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_infercnv_metadata.csv"),sid,sid),row.names=1,check.names=FALSE)
is_wbc<-grepl("^Ref_", md$Class); names(is_wbc)<-rownames(md)
cat(sprintf("身份: WBC(Ref_*)=%d  非WBC(候选瘤)=%d\n", sum(is_wbc), sum(!is_wbc)))
cat(sprintf("%-16s %8s %12s %14s %12s\n","arm","n_cell","WBC_FP(CNV+)","WBC_FP率","Verified_Tumor"))
for(arm in c("v3_mixed","microwell_new")){
  f<-file.path(root,paste0("run_",arm),sid,"processed",paste0(sid,"_final_malignant_barcodes.csv"))
  if(!file.exists(f)){ cat(sprintf("%-16s (无输出)\n",arm)); next }
  d<-read.csv(f,stringsAsFactors=FALSE)
  w<-is_wbc[d$Barcode]; w[is.na(w)]<-FALSE
  cnvpos<-d$CNV_Evidence_Class %in% POS
  wbc_fp<-sum(w & cnvpos); n_wbc<-sum(w)
  vt<-sum(d$CNV_Verify_Status=="Verified_Tumor",na.rm=TRUE)
  cat(sprintf("%-16s %8d %12d %13.1f%% %12d\n", arm, nrow(d), wbc_fp, 100*wbc_fp/max(n_wbc,1), vt))
}
cat("\n判读：microwell_new 的 WBC_FP 应 < v3_mixed（平台匹配消跨平台假阳）；Verified_Tumor 应不降（TP 保住）。\n")
' "$RESULTS_ROOT" "$TEST_SID"
