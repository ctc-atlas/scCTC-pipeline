suppressPackageStartupMessages({library(Seurat); library(Matrix)})

sids <- c("RM260325-2", "RM260414-2", "RM260420-2")

cat("=== Follow-up: cells with HIGH Identity_NK_cell that went to Mono ===\n\n")

for (sid in sids) {
  cat("==================================================\n")
  cat("Sample:", sid, "\n")
  cat("==================================================\n")
  obj <- readRDS(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_normalized.rds"), sid, sid))
  md <- obj@meta.data
  counts <- GetAssayData(obj, layer="data")

  genes <- c("NKG7","GNLY","KLRF1","FGFBP2","KLRD1","CD3D","CD14","LYZ","FCGR3A","MS4A7","CDKN1C","HES4","S100A8","FCGR3B","CXCR2","CST3")
  avail <- intersect(genes, rownames(counts))
  expr <- as.matrix(counts[avail, , drop=FALSE])
  expr_df <- as.data.frame(t(expr))
  colnames(expr_df) <- paste0("e_", colnames(expr_df))
  md <- cbind(md, expr_df[rownames(md), , drop=FALSE])

  # Cells with strong NK signature that ended up as Mono
  hi_nk_to_mono <- md[!is.na(md$Identity_NK_cell) & md$Identity_NK_cell > 0.20 &
                      md$PanLeuko_Class == "Ref_Monocyte", ]
  cat("--- Cells with Identity_NK_cell > 0.20 BUT PanLeuko_Class = Ref_Monocyte ---\n")
  cat("N:", nrow(hi_nk_to_mono), "\n")
  if (nrow(hi_nk_to_mono) > 0) {
    cat(sprintf("  Mean Identity_NK_cell:          %.3f  (range %.3f - %.3f)\n",
        mean(hi_nk_to_mono$Identity_NK_cell), min(hi_nk_to_mono$Identity_NK_cell), max(hi_nk_to_mono$Identity_NK_cell)))
    cat(sprintf("  Mean Identity_Classical_Mono:   %.3f\n", mean(hi_nk_to_mono$Identity_Classical_Mono)))
    cat(sprintf("  Mean Identity_NonClassical_Mono:%.3f\n", mean(hi_nk_to_mono$Identity_NonClassical_Mono)))
    cat(sprintf("  Mean Identity_T_cell:           %.3f\n", mean(hi_nk_to_mono$Identity_T_cell)))
    cat(sprintf("  Mean Identity_Neutrophil_Mature:%.3f\n", mean(hi_nk_to_mono$Identity_Neutrophil_Mature)))
    cat("Gene profile:\n")
    for (g in c("e_NKG7","e_GNLY","e_KLRF1","e_FGFBP2","e_FCGR3A","e_CD14","e_LYZ","e_S100A8","e_MS4A7","e_CDKN1C")) {
      if (g %in% colnames(hi_nk_to_mono)) {
        fp <- mean(hi_nk_to_mono[[g]] > 0)
        mp <- if (fp > 0) mean(hi_nk_to_mono[[g]][hi_nk_to_mono[[g]] > 0]) else 0
        cat(sprintf("  %-12s pos=%5.1f%%  mean(pos)=%.2f\n", g, fp*100, mp))
      }
    }
    cat("\nArgmax check on these cells:\n")
    axes <- c("Identity_T_cell","Identity_B_cell","Identity_NK_cell",
              "Identity_Classical_Mono","Identity_NonClassical_Mono",
              "Identity_DC_cDC1","Identity_DC_cDC2","Identity_DC_pDC",
              "Identity_Eosinophil","Identity_Basophil","Identity_Neutrophil_Mature")
    axes <- intersect(axes, colnames(hi_nk_to_mono))
    score_mat <- as.matrix(hi_nk_to_mono[, axes])
    argmax <- axes[max.col(score_mat, ties.method="first")]
    cat("  Argmax distribution:\n")
    print(sort(table(argmax), decreasing=TRUE))
  }
  cat("\n")
}
