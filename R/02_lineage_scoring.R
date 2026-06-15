# R/02_lineage_scoring.R — V12 §1.1 (R side)
# UCell rank-based scores on the full transcriptome define lineage identity axes (e.g. Epithelial,
# Stromal/CAF, Myeloid) from config$identity_axes. V12: each axis is an independent absolute
# continuous score computed in parallel (not a single composite embedding).

suppressWarnings({
  library(Seurat)
  library(UCell)
})

source("scripts/init_pipeline.R")

message("[Module 02] V12 §1.1 — Identity & lineage scoring (UCell, R)")

for (s in config$samples) {
  sid <- s$id
  env <- init_sample(sid, "M02_Lineage")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  v10_log$info(sprintf("Computing identity axes (UCell) for %s", sid))
  in_file <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  if (!file.exists(in_file)) {
    v10_log$warning(sprintf("Skipping %s, missing %s", sid, in_file))
    next
  }
  
  sobj <- readRDS(in_file)
  axes_list <- config$identity_axes
  
  if (is.null(axes_list)) {
    v10_log$error("Fatal config error: 'identity_axes' not found in run_config.yaml.")
    quit(save = "no", status = 1)
  }
  
  # Map YAML axes to UCell feature lists (one module score column per axis).
  ucell_features <- list()
  for (axis_name in names(axes_list)) {
      ucell_features[[sprintf("Identity_%s", axis_name)]] <- unlist(axes_list[[axis_name]])
  }
  
  # slot="data": log-normalized expression; avoids distorting ranks vs raw counts saturation.
  sobj <- AddModuleScore_UCell(sobj, features = ucell_features, slot = "data")
  
  # Strip UCell's _UCell suffix so column names match downstream R/Python contracts (Identity_<axis>).
  for (axis_name in names(axes_list)) {
      query_name <- sprintf("Identity_%s_UCell", axis_name)
      target_name <- sprintf("Identity_%s", axis_name)
      if (query_name %in% colnames(sobj@meta.data)) {
          sobj[[target_name]] <- sobj@meta.data[[query_name]]
          sobj[[query_name]] <- NULL
      }
  }

  # Drop stale Identity_* columns from previous runs that are no longer in the current config.
  # Without this, removing an axis from identity_axes leaves its column in the RDS, and
  # downstream scripts reading it via .gm() get stale non-zero values instead of zeros.
  expected_cols <- sprintf("Identity_%s", names(axes_list))
  stale_cols <- grep("^Identity_", colnames(sobj@meta.data), value = TRUE)
  stale_cols <- setdiff(stale_cols, expected_cols)
  if (length(stale_cols) > 0) {
    for (col in stale_cols) sobj[[col]] <- NULL
    v10_log$info(sprintf("Dropped stale identity columns not in current config: %s",
                         paste(stale_cols, collapse = ", ")))
  }
  
  # Atomic write: saving directly to in_file risks leaving a truncated/corrupt
  # RDS if the process is interrupted mid-write (the input would be destroyed).
  # Write to a temp file in the same directory, then rename.
  tmp_file <- paste0(in_file, ".tmp_", Sys.getpid())
  saveRDS(sobj, tmp_file)
  if (!file.rename(tmp_file, in_file)) {
    # file.rename can fail across filesystems; fall back to copy+unlink.
    if (!file.copy(tmp_file, in_file, overwrite = TRUE)) {
      unlink(tmp_file)
      stop(sprintf("[%s] Failed to atomically update %s", sid, in_file))
    }
    unlink(tmp_file)
  }
  v10_log$info(sprintf("[%s] V12 §1.1 UCell identity scores written to %s (R replaces prior Python module scores if any)", sid, in_file))
}
