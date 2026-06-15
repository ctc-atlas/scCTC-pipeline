# =============================================================================
# scripts/audit/microwell_fn_audit.R
# -----------------------------------------------------------------------------
# 微孔假阴调查的可复现审计（findings: microwell_false_negative_findings_20260606.md）。
# 复现：① VT 检出率按平台分裂 ② RM260402 配对 spike-in 的 Z>8 细胞下场
#       ③ clone_post 7/7微孔无 vs 5/5达普有 ④ SCEVAN 不可评估 ⑤ 等位覆盖 2.6× 稀疏。
# 用法: ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/microwell_fn_audit.R
# =============================================================================
suppressMessages({ library(yaml); library(Matrix); source("R/report/sample_provenance.R") })
`%||%` <- function(a,b) if(is.null(a)) b else a
RES <- Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
cfg <- yaml::read_yaml("configs/run_config_all_samples_20260602.yaml")
snaps <- sort(Sys.glob("docs/snapshots/scRNA-seq-list-*.csv"), decreasing=TRUE)
src1 <- function(sid){ for(v in unique(c(sid,gsub("_","-",sid)))) for(sp in snaps){
  p<-tryCatch(resolve_sample_provenance(v,snapshot_path=sp),error=function(e)NULL)
  if(!is.null(p)&&nzchar(p$platform_cn %||% "")) return(p$source %||% NA)}; NA }
platn <- function(p) if(grepl("dapu|达普|droplet",p%||%"",ignore.case=T))"droplet" else if(grepl("xingeyuan|新格元|microwell",p%||%"",ignore.case=T))"microwell" else NA
fmb <- function(sid) { f<-sprintf("%s/%s/processed/%s_final_malignant_barcodes.csv",RES,sid,sid); if(file.exists(f)) read.csv(f,stringsAsFactors=FALSE) else NULL }

# ── ① VT 检出率 × 平台（患者样本）──────────────────────────────────────────────
rows <- list()
for(s in cfg$samples){ d<-fmb(s$id); if(is.null(d)) next
  rows[[s$id]] <- data.frame(sid=s$id, platform=platn(s$platform), source=src1(s$id) %||% NA,
    vt=sum(d$CNV_Verify_Status=="Verified_Tumor",na.rm=TRUE), stringsAsFactors=FALSE) }
d <- do.call(rbind, rows); pat <- d[!is.na(d$source) & grepl("患者|肿瘤|组织",d$source),]
cat("=== ① 患者样本 VT 检出 × 平台 ===\n"); print(table(VT=ifelse(pat$vt>0,"VT>0","VT=0"), platform=pat$platform))

# ── ② RM260402 配对 spike-in：Z>8 细胞下场 ──────────────────────────────────────
cat("\n=== ② RM260402 配对（达普 vs 微孔）Z>8 细胞下场 ===\n")
for(sid in c("RM260402-1","RM260402-3","RM260402-2","RM260402-4")){
  d<-fmb(sid); if(is.null(d)) next; hz<-d[d$CNV_Z_Score>8 & !is.na(d$CNV_Z_Score),]
  vt<-sum(hz$CNV_Verify_Status=="Verified_Tumor"); ne<-sum(hz$CNV_Verify_Status=="Not_Evaluated")
  plat<-if(grepl("-1$|-3$",sid))"droplet" else "microwell"
  cat(sprintf("  %-12s [%-9s] Z>8=%3d  Verified=%3d  Not_Evaluated=%3d  (样本VT=%d)\n",sid,plat,nrow(hz),vt,ne,sum(d$CNV_Verify_Status=="Verified_Tumor")))
}

# ── ③ clone_post 平台系统性 + ④ SCEVAN 可评估性 ──────────────────────────────────
cat("\n=== ③ Numbat clone_post 产出（微孔 vs 达普）+ ④ SCEVAN ===\n")
chk <- list(microwell=c("RM260402-2","RM260402-4","RM260325-2","RM260414-4","RM260417-2","CTC-20251220-1","CTC_20250307_Liver"),
            droplet=c("RM260402-3","RM260402-1","RM260420-1","RM260417-3","CTC-20260101-1"))
for(pl in names(chk)) for(sid in chk[[pl]]){
  cp <- length(Sys.glob(sprintf("%s/%s/numbat/clone_post_*.tsv",RES,sid)))>0
  cat(sprintf("  %-22s [%-9s] clone_post=%s\n",sid,pl,if(cp)"有" else "无"))
}
cat("  -- SCEVAN_Evaluable（微孔 Z>8 候选）--\n")
for(sid in c("RM260402-2","RM260325-2")){ d<-fmb(sid); hz<-d[d$CNV_Z_Score>8 & !is.na(d$CNV_Z_Score),]
  cat(sprintf("    %s: Evaluable=FALSE %d / %d\n",sid,sum(hz$SCEVAN_Evaluable==FALSE,na.rm=T),nrow(hz))) }

# ── ⑤ 等位覆盖稀疏（cellSNP het-SNP/cell）+ UMI 深度 ─────────────────────────────
cat("\n=== ⑤ 等位覆盖 vs 整体深度（微孔 RM260402-2 vs 达普 RM260402-3）===\n")
for(sid in c("RM260402-2","RM260402-3")){
  dp <- Sys.glob(sprintf("%s/%s/pileup/cellSNP.tag.DP.mtx*",RES,sid))[1]
  hdr <- if(!is.na(dp)) scan(dp, what="", nlines=3, quiet=TRUE) else NULL
  nnz <- if(!is.null(hdr)) as.numeric(tail(hdr,1)) else NA   # mtx 头第三行第3数=nnz
  ncell <- if(!is.null(hdr)) as.numeric(rev(hdr)[2]) else NA
  s<-readRDS(sprintf("%s/%s/processed/%s_normalized.rds",RES,sid,sid)); umi<-Matrix::colSums(Seurat::GetAssayData(s,layer="counts"))
  plat<-if(grepl("-3$",sid))"droplet" else "microwell"
  cat(sprintf("  %s [%-9s] het-SNP/cell≈%.0f  UMI中位=%.0f\n",sid,plat,nnz/ncell,median(umi)))
}
