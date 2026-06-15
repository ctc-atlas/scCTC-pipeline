suppressPackageStartupMessages({library(Seurat)})

# 在 Q6 + Q115 各取代表样本, 看 WBC anchor 上各轴的 median + n_mads*MAD 与 R/09 固定阈值的对比
sids <- c("RM260414-3","RM260420-2","RM260325-2","RM260423-2","RM260318-1","RM260414-2-paired")
strict <- 5  # R/08 strict n_mads

axes <- list(
  "Identity_Epithelial"   = list(fixed=0.2, where="is_epi (Step 2 exclusion)"),
  "Identity_Erythroid"    = list(fixed=0.3, where="is_ery (Step 2 exclusion)"),
  "Identity_Platelet"     = list(fixed=0.3, where="is_plt (Step 2 exclusion)"),
  "Identity_Artifact"     = list(fixed=0.1, where="pass_safety (Art<ip)"),
  "Identity_Stromal_CAF"  = list(fixed=0.1, where="pass_safety (Str<ip)"),
  "Identity_Endothelial"  = list(fixed=0.1, where="pass_safety (Endo<ip)"),
  "Identity_Hema_Imprint" = list(fixed=0.05, where="sample_hema_floor (already adaptive)"),
  "Doublet_Score"         = list(fixed=0.25,where="dbl_thr (pass_safety)")
)

cat(sprintf("%-25s %-22s %-10s %-10s %-10s %-12s %-12s\n",
            "Sample", "Axis", "fixed", "anchor_med", "anchor_mad", "dyn(n=4)", "dyn(n=5)"))
cat(strrep("-", 110), "\n")
for (sid in sids) {
  rds <- sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_normalized.rds"), sid, sid)
  if (!file.exists(rds)) next
  obj <- readRDS(rds)
  md <- obj@meta.data
  pl <- md$PanLeuko_Class
  wbc_anchor <- pl %in% c("Ref_T_Cell","Ref_B_Cell","Ref_NK_Cell","Ref_Monocyte","Ref_Neutrophil")
  if (sum(wbc_anchor) < 5) next
  for (ax in names(axes)) {
    if (!(ax %in% colnames(md))) next
    vals <- md[[ax]][wbc_anchor]
    med <- median(vals, na.rm=TRUE); mad_ <- mad(vals, constant=1.4826, na.rm=TRUE)
    dyn4 <- max(0.05, med + 4*mad_); dyn5 <- max(0.05, med + 5*mad_)
    cat(sprintf("%-25s %-22s %-10.4f %-10.4f %-10.4f %-12.4f %-12.4f\n",
                sid, ax, axes[[ax]]$fixed, med, mad_, dyn4, dyn5))
  }
  cat("\n")
}
