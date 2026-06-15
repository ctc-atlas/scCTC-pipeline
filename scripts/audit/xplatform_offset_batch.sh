#!/bin/bash
# 跨平台偏移实验：8 健康配对(microwell 测样,leave-one-donor-out)+ spike-in 臂。
# 每个 test：建 3 参照(A 同平台 microwell / B 跨平台 droplet / C 深度匹配)→ 跑 3 臂 → 汇总。
# 后台运行,可续跑(已有 FMB 的臂跳过)。
set -uo pipefail
cd "$(dirname "$0")/../.."
export SCRNA_REPO_ROOT="$(pwd)"
RSCRIPT="$HOME/miniconda3/envs/sc_env/bin/Rscript"
BASE=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/_xplatform_offset/batch8
BASE_CFG=configs/run_config_all_samples_20260602.yaml
mkdir -p "$BASE"

# 8 健康 donor：mw(新格元测样) | dp(达普配对)
MW=(RM260316-2 RM260317-2 RM260318-2 RM260318-4 RM260323-2 RM260323-4 RM260324-2 RM260324-4)
DP=(RM260316-1 RM260317-1 RM260318-1 RM260318-3 RM260323-1 RM260323-3 RM260324-1 RM260324-3)
SPIKE=(RM260325-2 RM260402-2)  # microwell Q115 spike-in（真阳验证）

med_depth() { $RSCRIPT -e "cat(round(median(readRDS(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_normalized.rds"),'$1','$1'))\$nCount_RNA)))" 2>/dev/null; }
join() { local IFS=,; echo "$*"; }

run_one() {  # $1=test_sid  $2=mw_ref_csv  $3=dp_ref_csv
  local test="$1" mwref="$2" dpref="$3"
  local refs="$BASE/refs_$test"
  local dep; dep=$(med_depth "$test")
  echo "=================== TEST $test (depth=$dep) ==================="
  $RSCRIPT scripts/audit/xplatform_offset_build_refs.R "$refs" "$dep" "$mwref" "$dpref" \
     > "$BASE/buildrefs_$test.log" 2>&1 || { echo "[FAIL build_refs] $test"; return; }
  bash scripts/audit/xplatform_offset_run.sh "$test" "$refs" "$BASE/runs_$test" "$BASE_CFG" \
     >> "$BASE/run_$test.log" 2>&1
}

# ---- 8 健康配对：leave-one-donor-out ----
for i in "${!MW[@]}"; do
  test="${MW[$i]}"
  mwref=(); dpref=()
  for j in "${!MW[@]}"; do [ "$j" != "$i" ] && { mwref+=("${MW[$j]}"); dpref+=("${DP[$j]}"); }; done
  run_one "$test" "$(join "${mwref[@]}")" "$(join "${dpref[@]}")"
done

# ---- spike-in 臂：参照=全 8 healthy（不 leave-out，spike 非健康 donor）----
for sp in "${SPIKE[@]}"; do
  run_one "$sp" "$(join "${MW[@]}")" "$(join "${DP[@]}")"
done

# ---- 汇总 ----
echo "==================== 全实验汇总 ===================="
$RSCRIPT -e '
base <- paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_xplatform_offset/batch8")
mw <- c("RM260316-2","RM260317-2","RM260318-2","RM260318-4","RM260323-2","RM260323-4","RM260324-2","RM260324-4")
spike <- c("RM260325-2","RM260402-2")
arms <- c("A_microwell","B_droplet","C_droplet_depthmatched")
POS <- c("Confident_CNV","Supported_CNV","Expression_Only_CNV","BAF_Only_CNV")
rows <- list()
for(t in c(mw,spike)){
  typ <- if(t %in% spike) "spike-in" else "healthy"
  rec <- list(sid=t, type=typ)
  for(arm in arms){
    f <- file.path(base, paste0("runs_",t), paste0("run_",arm), t, "processed", paste0(t,"_final_malignant_barcodes.csv"))
    if(file.exists(f)){ d<-read.csv(f,stringsAsFactors=FALSE)
      rec[[paste0(arm,"_n")]]<-nrow(d)
      rec[[paste0(arm,"_FP")]]<-sum(d$CNV_Evidence_Class %in% POS)
      rec[[paste0(arm,"_VT")]]<-sum(d$CNV_Verify_Status=="Verified_Tumor")
    } else { rec[[paste0(arm,"_FP")]]<-NA; rec[[paste0(arm,"_VT")]]<-NA }
  }
  rows[[t]]<-rec
}
df <- do.call(rbind, lapply(rows, function(r) as.data.frame(r, stringsAsFactors=FALSE)))
write.csv(df, file.path(base,"SUMMARY.csv"), row.names=FALSE)
cat("健康(CNV+ 假阳,越低越好):\n")
h <- df[df$type=="healthy",]
cat(sprintf("%-14s %8s %8s %8s\n","sid","A_same","C_depthM","B_cross"))
for(i in 1:nrow(h)) cat(sprintf("%-14s %8s %8s %8s\n", h$sid[i], h$A_microwell_FP[i], h$C_droplet_depthmatched_FP[i], h$B_droplet_FP[i]))
ha<-sum(h$A_microwell_FP,na.rm=T); hc<-sum(h$C_droplet_depthmatched_FP,na.rm=T); hb<-sum(h$B_droplet_FP,na.rm=T)
cat(sprintf("\n合计 FP: A同平台=%d  C深度匹配=%d  B跨平台=%d\n", ha,hc,hb))
cat(sprintf("跨平台总惩罚 B-A=%d (%.1fx)；深度 B-C=%d (%.0f%%)；平台生物学 C-A=%d (%.0f%%)\n",
    hb-ha, hb/ha, hb-hc, 100*(hb-hc)/(hb-ha), hc-ha, 100*(hc-ha)/(hb-ha)))
cat("\nspike-in(Verified_Tumor 真阳,平台匹配应保住):\n")
s <- df[df$type=="spike-in",]
cat(sprintf("%-14s %10s %10s %10s\n","sid","A_same_VT","C_depthM_VT","B_cross_VT"))
for(i in 1:nrow(s)) cat(sprintf("%-14s %10s %10s %10s\n", s$sid[i], s$A_microwell_VT[i], s$C_droplet_depthmatched_VT[i], s$B_droplet_VT[i]))
cat("\n→ SUMMARY.csv\n")
'
echo "[batch] DONE"
