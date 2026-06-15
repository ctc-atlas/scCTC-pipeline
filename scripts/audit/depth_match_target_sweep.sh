#!/bin/bash
# depth_match target 扫描：B(跨平台 droplet)ref，扫几个 depth_match_target，找 FP 最低。
# 隔离 + setsid 进程组 kill-after-FMB（不用 pkill，避免 self-kill）。
set -uo pipefail
cd "$(dirname "$0")/../.."; export SCRNA_REPO_ROOT="$(pwd)"
RSCRIPT="$HOME/miniconda3/envs/sc_env/bin/Rscript"
TEST=RM260318-2
PROD=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/$TEST
BREF=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/_xplatform_offset/refs_RM260318-2/B_droplet/pooled_wbc_counts.rds
BASE=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/_xplatform_offset/depth_sweep
mkdir -p "$BASE"
TARGETS=(2200 2900 3200 3400)   # 2588 已知=1820；3518=ref中位(≈无下采样)

for TG in "${TARGETS[@]}"; do
  OUT=$BASE/t$TG; SD=$OUT/$TEST
  F=$SD/processed/${TEST}_final_malignant_barcodes.csv
  [ -f "$F" ] && { echo "[skip] t$TG 已有"; continue; }
  rm -rf "$SD" "$OUT"/.pipeline_checkpoints; mkdir -p "$SD/processed"
  ln -sf "$PROD/processed/${TEST}_normalized.rds" "$SD/processed/"
  ln -sf "$PROD/processed/${TEST}_infercnv_metadata.csv" "$SD/processed/"
  ln -sf "$PROD/pileup" "$SD/pileup"; ln -sf "$PROD/bridge" "$SD/bridge"
  cat > "$OUT/cfg.yaml" <<EOF
extends: $SCRNA_REPO_ROOT/configs/run_config_all_samples_20260602.yaml
output:
  root_dir: $OUT
  audit_dir: $OUT/_strategy_audit
thresholds:
  infercnv:
    pooled_wbc_ref_path: $BREF
    depth_match: true
    depth_match_target: $TG
  numbat:
    force_rerun: true
    lambdas_ref_path: null
EOF
  echo "[run] target=$TG"
  setsid bash -c "SCRNA_CONFIG_PATH='$OUT/cfg.yaml' bash run_pipeline.sh --from infercnv --samples $TEST > '$OUT/run.log' 2>&1" &
  PGID=$!
  for i in $(seq 1 60); do [ -f "$F" ] && break; kill -0 "$PGID" 2>/dev/null || break; sleep 30; done
  sleep 8; kill -- -"$PGID" 2>/dev/null; wait "$PGID" 2>/dev/null
done

echo "==================== depth_match target 扫描结果 ===================="
$RSCRIPT -e '
base<-paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_xplatform_offset/depth_sweep"); test<-"RM260318-2"
POS<-c("Confident_CNV","Supported_CNV","Expression_Only_CNV","BAF_Only_CNV")
cat("target     FP     (基准: B=2570 无depth | 2588=1820 | C离线=1556 | A同平台=762/floor)\n")
for(tg in c(2200,2588,2900,3200,3400)){
  f<-if(tg==2588) paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_xplatform_offset/validate_depthmatch/RM260318-2/processed/RM260318-2_final_malignant_barcodes.csv")
     else file.path(base,paste0("t",tg),test,"processed",paste0(test,"_final_malignant_barcodes.csv"))
  if(file.exists(f)){d<-read.csv(f,stringsAsFactors=FALSE); cat(sprintf("%-6d   %5d\n", tg, sum(d$CNV_Evidence_Class %in% POS)))}
  else cat(sprintf("%-6d   (无)\n", tg))
}'
echo "[sweep] DONE"
