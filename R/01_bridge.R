# R/01_bridge.R — V12 cross-architecture data bridge
# Reads Python-exported bridge (sparse MTX + metadata.csv), builds Seurat,
# normalizes, and writes *_normalized.rds for downstream R modules.
# Reference selection is handled separately by R/03_fetch_references.R.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

source("scripts/init_pipeline.R")

message("[Module 01] V12 — Python AnnData → R Seurat (sparse MTX + metadata)")

for (s in config$samples) {
  sid <- s$id
  env <- init_sample(sid, "M01_Bridge")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  bridge_dir <- file.path(sample_dir, "bridge")

  if (!dir.exists(bridge_dir)) {
    message(sprintf("[%s] Bridge directory missing (%s). Skipping...", sid, bridge_dir))
    next
  }

  v10_log$info(sprintf("Loading sparse counts + metadata from %s", bridge_dir))

  meta_file <- file.path(bridge_dir, "metadata.csv")
  required_files <- c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz", "metadata.csv")
  missing_files <- required_files[!file.exists(file.path(bridge_dir, required_files))]
  if (length(missing_files) > 0) {
    v10_log$error(sprintf("Bridge directory is incomplete; missing: %s",
                          paste(missing_files, collapse = ", ")))
    next
  }

  meta <- tryCatch(
    read.csv(meta_file, row.names = 1, stringsAsFactors = FALSE),
    error = function(e) {
      v10_log$error(sprintf("Failed to read bridge metadata %s: %s", meta_file, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(meta)) next

  counts_mat <- tryCatch(
    Read10X(data.dir = bridge_dir, gene.column = 1),
    error = function(e) {
      v10_log$error(sprintf("Failed to read bridge 10x matrix from %s: %s", bridge_dir, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(counts_mat)) next
  if (is.list(counts_mat)) {
    if ("Gene Expression" %in% names(counts_mat)) {
      counts_mat <- counts_mat[["Gene Expression"]]
    } else {
      v10_log$error(sprintf("Read10X returned multiple assays but no 'Gene Expression' assay: %s",
                            paste(names(counts_mat), collapse = ", ")))
      next
    }
  }
  if (ncol(counts_mat) == 0 || nrow(counts_mat) == 0) {
    v10_log$error(sprintf("Bridge matrix is empty (%d cells, %d genes); skipping sample.",
                          ncol(counts_mat), nrow(counts_mat)))
    next
  }

  sobj <- CreateSeuratObject(counts = counts_mat, meta.data = meta)
  sobj <- NormalizeData(sobj, verbose = FALSE)

  proc_dir <- file.path(sample_dir, "processed")
  dir.create(proc_dir, showWarnings = FALSE, recursive = TRUE)

  dest_file <- file.path(proc_dir, paste0(sid, "_normalized.rds"))
  saveRDS(sobj, dest_file)
  v10_log$info(sprintf("Seurat object saved: %s (%d cells, %d genes)", dest_file, ncol(sobj), nrow(sobj)))
}

message("[Module 01] V12 Python→R bridge complete.")
