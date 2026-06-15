suppressPackageStartupMessages({library(Seurat); library(Matrix)})

# Load the v2 pooled ref counts matrix
counts <- readRDS(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/.pooled_wbc_ref_v2_20260516/pooled_wbc_counts.rds"))
annot  <- read.csv(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/.pooled_wbc_ref_v2_20260516/pooled_wbc_annot.csv"),
                   stringsAsFactors = FALSE)
stopifnot(all(annot$barcode %in% colnames(counts)))
counts <- counts[, annot$barcode, drop = FALSE]

# Total counts per cell (sequencing depth)
depth <- Matrix::colSums(counts)
n_feat <- Matrix::colSums(counts > 0)

annot$nCount <- depth
annot$nFeature <- n_feat
annot$pct_mt <- NA_real_  # would need mt feature list; skip

cat("=== Sequencing depth distribution per pooled_wbc_ref_v2 group ===\n\n")
groups <- sort(unique(annot$group))
for (g in groups) {
  d <- annot$nCount[annot$group == g]
  f <- annot$nFeature[annot$group == g]
  cat(sprintf("--- %s (n=%d) ---\n", g, length(d)))
  cat(sprintf("  nCount   min=%6.0f  Q1=%6.0f  median=%6.0f  Q3=%6.0f  max=%6.0f  (mean=%.0f)\n",
              min(d), quantile(d, 0.25), median(d), quantile(d, 0.75), max(d), mean(d)))
  cat(sprintf("  nFeature min=%6.0f  Q1=%6.0f  median=%6.0f  Q3=%6.0f  max=%6.0f  (mean=%.0f)\n",
              min(f), quantile(f, 0.25), median(f), quantile(f, 0.75), max(f), mean(f)))
  # outlier detection: cells with depth > Q3 + 3*IQR or < Q1 - 3*IQR (tukey extreme)
  iqr <- IQR(d); q1 <- quantile(d, 0.25); q3 <- quantile(d, 0.75)
  lo_thr <- q1 - 3*iqr; hi_thr <- q3 + 3*iqr
  n_lo <- sum(d < lo_thr); n_hi <- sum(d > hi_thr)
  cat(sprintf("  Tukey extreme outliers: low=%d (<%.0f)  high=%d (>%.0f)  total=%d (%.1f%%)\n",
              n_lo, lo_thr, n_hi, hi_thr, n_lo+n_hi, 100*(n_lo+n_hi)/length(d)))
  cat("\n")
}

cat("=== Cross-group comparison (depth median) ===\n")
med_tbl <- aggregate(nCount ~ group, annot, median)
print(med_tbl[order(-med_tbl$nCount), ])
cat("\n")
# Min-max ratio across groups
cat(sprintf("median depth range across groups: %.0f - %.0f  (%.1fx spread)\n",
            min(med_tbl$nCount), max(med_tbl$nCount), max(med_tbl$nCount)/min(med_tbl$nCount)))

# Per-source-sample depth distribution within each group (for the 7 Q6 lymph donors)
cat("\n=== Q6 donor variability in lymph depth ===\n")
q6 <- c("WBC-20250821-1","WBC-20250821-2","WBC-20251124-1",
        "WBC-20251203-1","WBC-20251204-1","RM260414-3","RM260414-4")
for (g in c("Ref_T_Cell","Ref_B_Cell","Ref_NK_Cell")) {
  cat(sprintf("--- %s ---\n", g))
  for (sid in q6) {
    d <- annot$nCount[annot$group == g & annot$source_sid == sid]
    if (length(d) > 0) {
      cat(sprintf("  %s  n=%3d  median=%5.0f  Q1-Q3=%5.0f-%5.0f\n",
                  sid, length(d), median(d), quantile(d, 0.25), quantile(d, 0.75)))
    }
  }
  cat("\n")
}
