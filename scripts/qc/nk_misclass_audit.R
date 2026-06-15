suppressPackageStartupMessages({library(Seurat); library(Matrix)})

sids <- c("RM260325-2", "RM260414-2", "RM260420-2")

cat("=== NK misclassification audit ===\n")
cat("Strategy: for each cell, compare Identity_NK_cell UCell score and gene markers vs final PanLeuko_Class\n\n")

for (sid in sids) {
  cat("==================================================\n")
  cat("Sample:", sid, "\n")
  cat("==================================================\n")
  obj <- readRDS(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_normalized.rds"), sid, sid))
  md <- obj@meta.data

  # Gene expression vectors (use normalized counts in @data)
  counts <- GetAssayData(obj, layer="data")
  genes_of_interest <- c("NKG7", "GNLY", "KLRF1", "FGFBP2", "KLRD1",  # NK
                         "CD3D", "CD3E",                              # T cell
                         "CD14", "LYZ", "S100A8", "S100A9", "VCAN",  # cMono
                         "FCGR3A", "MS4A7", "CDKN1C", "HES4",        # ncMono
                         "FCGR3B", "CXCR2")                          # neutrophil
  avail <- intersect(genes_of_interest, rownames(counts))
  expr <- as.matrix(counts[avail, , drop=FALSE])
  expr_df <- as.data.frame(t(expr))
  colnames(expr_df) <- paste0("e_", colnames(expr_df))

  bc <- rownames(md)
  expr_df <- expr_df[bc, , drop=FALSE]
  md <- cbind(md, expr_df)

  # Restrict to WBC-like cells: PanLeuko_Class is the final assignment
  wbc <- md[md$Class != "Observation" | md$PanLeuko_Class != "Observation", ]
  cat("Total cells:", nrow(md), "\n")
  cat("Non-Observation cells (in either column):", nrow(wbc), "\n\n")

  # 1) Distribution: PanLeuko_Class
  cat("--- PanLeuko_Class distribution ---\n")
  print(sort(table(md$PanLeuko_Class), decreasing=TRUE))
  cat("\n")

  # 2) For cells with high Identity_NK_cell, what is their PanLeuko_Class?
  cat("--- For cells with Identity_NK_cell > 0.20 (clear NK signature) ---\n")
  hi_nk <- md[!is.na(md$Identity_NK_cell) & md$Identity_NK_cell > 0.20, ]
  cat("N cells with Identity_NK_cell > 0.20:", nrow(hi_nk), "\n")
  print(sort(table(hi_nk$PanLeuko_Class), decreasing=TRUE))
  cat("\n")

  # 3) v4-like NK gate (proxy): NKG7>0 & CD3D==0
  if (all(c("e_NKG7", "e_CD3D") %in% colnames(md))) {
    v4_nk <- md[md$e_NKG7 > 0 & md$e_CD3D == 0, ]
    cat("--- v4-style gate proxy: NKG7>0 & CD3D==0 ---\n")
    cat("N candidates:", nrow(v4_nk), "\n")
    cat("Their PanLeuko_Class distribution:\n")
    print(sort(table(v4_nk$PanLeuko_Class), decreasing=TRUE))
    cat("\n")

    # Among these v4 candidates that ended up as Mono — what do their genes look like?
    lost_nk <- v4_nk[v4_nk$PanLeuko_Class %in% c("Ref_Monocyte"), ]
    cat("--- 'Lost NK': v4-NK proxy AND PanLeuko=Ref_Monocyte ---\n")
    cat("N lost NK:", nrow(lost_nk), "\n")
    if (nrow(lost_nk) > 0) {
      cat("Mean Identity scores:\n")
      cat(sprintf("  Identity_NK_cell:        %.3f\n", mean(lost_nk$Identity_NK_cell, na.rm=TRUE)))
      cat(sprintf("  Identity_T_cell:         %.3f\n", mean(lost_nk$Identity_T_cell, na.rm=TRUE)))
      cat(sprintf("  Identity_Classical_Mono: %.3f\n", mean(lost_nk$Identity_Classical_Mono, na.rm=TRUE)))
      cat(sprintf("  Identity_NonClassical_Mono: %.3f\n", mean(lost_nk$Identity_NonClassical_Mono, na.rm=TRUE)))
      cat(sprintf("  Identity_Neutrophil_Mature: %.3f\n", mean(lost_nk$Identity_Neutrophil_Mature, na.rm=TRUE)))
      cat("Mean gene expression (normalized log):\n")
      for (g in c("e_NKG7","e_GNLY","e_KLRF1","e_FGFBP2","e_FCGR3A","e_CD14","e_LYZ","e_S100A8","e_MS4A7","e_CDKN1C")) {
        if (g %in% colnames(lost_nk)) {
          frac_pos <- mean(lost_nk[[g]] > 0)
          mean_pos <- if (frac_pos > 0) mean(lost_nk[[g]][lost_nk[[g]] > 0]) else 0
          cat(sprintf("  %-12s pos=%.1f%%  mean(pos)=%.2f\n", g, frac_pos*100, mean_pos))
        }
      }
      cat("\n")
    }

    # Sanity: among v4-NK proxy that stayed as NK — what's the mean signature?
    kept_nk <- v4_nk[v4_nk$PanLeuko_Class == "Ref_NK_Cell", ]
    cat("--- 'Kept NK': v4-NK proxy AND PanLeuko=Ref_NK_Cell ---\n")
    cat("N kept NK:", nrow(kept_nk), "\n")
    if (nrow(kept_nk) > 0) {
      cat("Mean Identity scores:\n")
      cat(sprintf("  Identity_NK_cell:        %.3f\n", mean(kept_nk$Identity_NK_cell, na.rm=TRUE)))
      cat(sprintf("  Identity_T_cell:         %.3f\n", mean(kept_nk$Identity_T_cell, na.rm=TRUE)))
      cat(sprintf("  Identity_Classical_Mono: %.3f\n", mean(kept_nk$Identity_Classical_Mono, na.rm=TRUE)))
      cat(sprintf("  Identity_NonClassical_Mono: %.3f\n", mean(kept_nk$Identity_NonClassical_Mono, na.rm=TRUE)))
      cat("Mean gene expression (normalized log):\n")
      for (g in c("e_NKG7","e_GNLY","e_KLRF1","e_FGFBP2","e_FCGR3A","e_CD14","e_LYZ","e_S100A8","e_MS4A7","e_CDKN1C")) {
        if (g %in% colnames(kept_nk)) {
          frac_pos <- mean(kept_nk[[g]] > 0)
          mean_pos <- if (frac_pos > 0) mean(kept_nk[[g]][kept_nk[[g]] > 0]) else 0
          cat(sprintf("  %-12s pos=%.1f%%  mean(pos)=%.2f\n", g, frac_pos*100, mean_pos))
        }
      }
      cat("\n")
    }
  }
}
