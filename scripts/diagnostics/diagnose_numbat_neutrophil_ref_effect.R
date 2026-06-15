#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(Seurat)
})

`%||%` <- function(x, y) if (is.null(x) || (length(x) == 1L && is.na(x))) y else x

parse_args <- function(args) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (startsWith(key, "--")) {
      name <- sub("^--", "", key)
      val <- TRUE
      if (i + 1L <= length(args) && !startsWith(args[[i + 1L]], "--")) {
        val <- args[[i + 1L]]
        i <- i + 1L
      }
      out[[name]] <- val
    }
    i <- i + 1L
  }
  out
}

latest_probe_dir <- function(pattern) {
  root <- paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_probes")
  hits <- list.dirs(root, full.names = TRUE, recursive = FALSE)
  hits <- hits[grepl(pattern, basename(hits))]
  if (!length(hits)) stop("No probe directory matching: ", pattern)
  hits[order(file.info(hits)$mtime, decreasing = TRUE)][[1]]
}

classify_neutrophil_state <- function(dt) {
  field_dt <- data.table(
    Class = as.character(dt$Class %||% NA_character_),
    PanLeuko_Class = as.character(dt$PanLeuko_Class %||% NA_character_),
    InferCNV_Reference = as.character(dt$InferCNV_Reference %||% NA_character_)
  )
  txt <- apply(as.data.frame(field_dt, stringsAsFactors = FALSE), 1, function(x) {
    paste(na.omit(as.character(x)), collapse = "|")
  })
  txt_low <- tolower(txt)
  ident_neu <- suppressWarnings(as.numeric(dt$Identity_Neutrophil %||% 0))
  ident_neu[is.na(ident_neu)] <- 0

  out <- rep("other_or_unannotated", nrow(dt))
  out[grepl("neutrophil|pmn", txt_low) | ident_neu > 0.1] <- "neutrophil_other"
  out[grepl("resting", txt_low) & grepl("neutrophil", txt_low)] <- "neutrophil_resting"
  out[grepl("activated|dld", txt_low) & grepl("neutrophil", txt_low)] <- "neutrophil_activated"
  out[grepl("immature|pro.?neu|pre.?neu|band", txt_low) & grepl("neutrophil|pmn", txt_low)] <- "neutrophil_immature"
  out
}

marker_detect_count <- function(counts_layer, genes, cells) {
  genes <- intersect(genes, rownames(counts_layer))
  cells <- intersect(cells, colnames(counts_layer))
  out <- integer(length(cells))
  names(out) <- cells
  if (!length(genes) || !length(cells)) return(out)
  mat <- counts_layer[genes, cells, drop = FALSE]
  out <- Matrix::colSums(mat > 0)
  as.integer(out)
}

classify_marker_neutrophil_state <- function(dt) {
  receptor_n <- suppressWarnings(as.integer(dt$neu_receptor_n %||% 0L))
  granule_n <- suppressWarnings(as.integer(dt$neu_granule_n %||% 0L))
  immature_n <- suppressWarnings(as.integer(dt$neu_immature_marker_n %||% 0L))
  mature_n <- suppressWarnings(as.integer(dt$neu_mature_marker_n %||% 0L))
  ident_neu <- suppressWarnings(as.numeric(dt$Identity_Neutrophil %||% 0))
  receptor_n[is.na(receptor_n)] <- 0L
  granule_n[is.na(granule_n)] <- 0L
  immature_n[is.na(immature_n)] <- 0L
  mature_n[is.na(mature_n)] <- 0L
  ident_neu[is.na(ident_neu)] <- 0

  annotated_neu <- grepl("^neutrophil", dt$neutrophil_state %||% "")
  receptor_supported <- receptor_n >= 2L | (receptor_n >= 1L & ident_neu > 0.1)
  canonical_neu <- annotated_neu | ident_neu > 0.1 | receptor_supported | (receptor_n >= 1L & granule_n >= 3L)

  # Ambient-aware rule: granule/primary-granule genes alone are not enough.
  # They can spill into droplets, so label receptor-negative granule-only cells
  # separately instead of calling them immature neutrophils.
  granule_only_ambient_risk <- !canonical_neu & receptor_n == 0L & granule_n >= 3L
  immature_like <- canonical_neu & immature_n >= 2L & granule_n >= 3L & (receptor_n >= 1L | annotated_neu | ident_neu > 0.1)
  mature_like <- canonical_neu & mature_n >= 2L & receptor_n >= 1L
  activated_like <- canonical_neu & immature_n >= 2L & mature_n >= 2L & receptor_n >= 1L

  out <- rep("marker_other_or_unannotated", nrow(dt))
  out[granule_only_ambient_risk] <- "marker_granule_only_ambient_risk"
  out[canonical_neu] <- "marker_neutrophil_other"
  out[immature_like] <- "marker_neutrophil_immature_like"
  out[mature_like] <- "marker_neutrophil_mature_like"
  out[activated_like] <- "marker_neutrophil_activated_like"
  out
}

read_arm_sample <- function(arm, root, sid) {
  final_path <- file.path(root, sid, "processed", paste0(sid, "_final_malignant_barcodes.csv"))
  sobj_path <- file.path(root, sid, "processed", paste0(sid, "_normalized.rds"))
  if (!file.exists(final_path)) {
    warning("Missing final_malignant_barcodes: ", final_path)
    return(NULL)
  }
  if (!file.exists(sobj_path)) {
    warning("Missing normalized object: ", sobj_path)
    return(NULL)
  }

  df <- fread(final_path)
  sobj <- tryCatch(readRDS(sobj_path), error = function(e) {
    warning("Failed to read normalized object for ", sid, ": ", conditionMessage(e))
    NULL
  })
  if (is.null(sobj)) return(NULL)
  md <- as.data.table(sobj@meta.data, keep.rownames = "Barcode")
  keep <- intersect(
    c("Barcode", "Class", "PanLeuko_Class", "InferCNV_Reference",
      "Identity_Neutrophil", "Identity_Myeloid", "nCount_RNA", "nFeature_RNA",
      "percent.mt", "Doublet_Score"),
    names(md)
  )
  md <- md[, ..keep]
  counts_layer <- tryCatch(GetAssayData(sobj, assay = "RNA", layer = "counts"), error = function(e) NULL)
  if (!is.null(counts_layer)) {
    cells <- intersect(df$Barcode, colnames(counts_layer))
    neu_receptor_genes <- c("CSF3R", "FCGR3B", "CXCR2", "CXCR1", "CEACAM8", "VNN2")
    neu_granule_genes <- c("MPO", "ELANE", "LTF", "LCN2", "AZU1", "PRTN3", "MMP8", "MMP9", "CAMP", "CTSG", "DEFA4")
    neu_immature_genes <- c("MPO", "ELANE", "AZU1", "PRTN3", "CAMP", "CTSG", "DEFA4", "MKI67", "TOP2A")
    neu_mature_genes <- c("FCGR3B", "CXCR2", "CXCR1", "SELL", "CEACAM8")
    marker_dt <- data.table(
      Barcode = cells,
      neu_receptor_n = marker_detect_count(counts_layer, neu_receptor_genes, cells),
      neu_granule_n = marker_detect_count(counts_layer, neu_granule_genes, cells),
      neu_immature_marker_n = marker_detect_count(counts_layer, neu_immature_genes, cells),
      neu_mature_marker_n = marker_detect_count(counts_layer, neu_mature_genes, cells)
    )
    md <- merge(md, marker_dt, by = "Barcode", all.x = TRUE)
  }
  rm(sobj)
  gc(verbose = FALSE)

  dt <- merge(df, md, by = "Barcode", all.x = TRUE)
  dt[, `:=`(
    arm = arm,
    sid = sid,
    role = fifelse(grepl("^WBC-20250725-1$", sid), "WBC_spike",
      fifelse(grepl("^WBC", sid), "WBC_healthy", "patient")
    )
  )]
  dt[, neutrophil_state := classify_neutrophil_state(.SD)]
  for (col in c("neu_receptor_n", "neu_granule_n", "neu_immature_marker_n", "neu_mature_marker_n")) {
    if (!col %in% names(dt)) dt[, (col) := 0L]
    dt[is.na(get(col)), (col) := 0L]
  }
  dt[, marker_neutrophil_state := classify_marker_neutrophil_state(.SD)]
  dt[, verified := CNV_Verify_Status == "Verified_Tumor"]
  dt[, refuted := CNV_Verify_Status == "Refuted_Artifact"]
  dt[, not_evaluated := CNV_Verify_Status == "Not_Evaluated"]
  dt[]
}

write_markdown <- function(sample_summary, state_summary, out_dir) {
  md <- file.path(out_dir, "summary.md")
  marker_path <- file.path(out_dir, "marker_state_summary.csv")
  marker_summary <- if (file.exists(marker_path)) fread(marker_path) else data.table()
  lines <- c(
    "# Numbat Neutrophil Reference-Effect Diagnostic",
    "",
    paste0("- Generated: `", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "`"),
    paste0("- Output directory: `", out_dir, "`"),
    "",
    "## Sample-Level Verified Tumor Counts",
    "",
    capture.output(print(sample_summary[order(sid, arm)])),
    "",
    "## State-Level Verified Tumor Counts",
    "",
    capture.output(print(state_summary[order(role, sid, arm, neutrophil_state)])),
    "",
    "## Marker-Based Neutrophil State Counts",
    "",
    capture.output(print(marker_summary[order(role, sid, arm, marker_neutrophil_state)])),
    "",
    "## Reading Guide",
    "",
    "- `verified_rate_in_state` is the fraction of cells in a state called `Verified_Tumor`.",
    "- `state_share_of_verified` is the fraction of all `Verified_Tumor` cells in a sample/arm contributed by that state.",
    "- Healthy samples with high `state_share_of_verified` from `neutrophil_immature` support the immature-neutrophil false-positive hypothesis."
  )
  writeLines(lines, md)
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
samples <- strsplit(args$samples %||% "WBC-20250702-1,WBC-20250821-3,WBC_20250305_Ficol,WBC-20250725-1,CTC-20260101-1", ",", fixed = TRUE)[[1]]
arms <- list(
  internal = args$internal_root %||% latest_probe_dir("^numbat_internal_ref_"),
  pooled = args$pooled_root %||% latest_probe_dir("^numbat_pooled_ref_"),
  hca = args$hca_root %||% latest_probe_dir("^numbat_hca_ref_")
)
timestamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
out_dir <- args$out_dir %||% file.path(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_diagnostics"), paste0("numbat_neutrophil_ref_effect_", timestamp))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[numbat-neu-ref] output=", out_dir)
message("[numbat-neu-ref] arms=", paste(sprintf("%s=%s", names(arms), unlist(arms)), collapse = " | "))

all_dt <- rbindlist(
  lapply(names(arms), function(arm) {
    rbindlist(lapply(samples, function(sid) read_arm_sample(arm, arms[[arm]], sid)), fill = TRUE)
  }),
  fill = TRUE
)

if (!nrow(all_dt)) stop("No rows loaded")

sample_summary <- all_dt[, .(
  n = .N,
  verified_n = sum(verified, na.rm = TRUE),
  refuted_n = sum(refuted, na.rm = TRUE),
  not_evaluated_n = sum(not_evaluated, na.rm = TRUE),
  neutrophil_n = sum(grepl("^neutrophil", neutrophil_state), na.rm = TRUE),
  neutrophil_verified_n = sum(verified & grepl("^neutrophil", neutrophil_state), na.rm = TRUE),
  immature_neutrophil_n = sum(neutrophil_state == "neutrophil_immature", na.rm = TRUE),
  immature_neutrophil_verified_n = sum(verified & neutrophil_state == "neutrophil_immature", na.rm = TRUE)
), by = .(arm, sid, role)]
sample_summary[, `:=`(
  verified_rate = verified_n / pmax(n, 1L),
  neutrophil_share_of_verified = neutrophil_verified_n / pmax(verified_n, 1L),
  immature_neutrophil_share_of_verified = immature_neutrophil_verified_n / pmax(verified_n, 1L),
  immature_neutrophil_verified_rate = immature_neutrophil_verified_n / pmax(immature_neutrophil_n, 1L)
)]

state_summary <- all_dt[, .(
  n = .N,
  verified_n = sum(verified, na.rm = TRUE),
  refuted_n = sum(refuted, na.rm = TRUE),
  not_evaluated_n = sum(not_evaluated, na.rm = TRUE),
  median_p_cnv = suppressWarnings(median(as.numeric(Numbat_p_cnv), na.rm = TRUE))
), by = .(arm, sid, role, neutrophil_state)]
state_summary[, verified_total := sum(verified_n), by = .(arm, sid)]
state_summary[, `:=`(
  verified_rate_in_state = verified_n / pmax(n, 1L),
  state_share_of_verified = verified_n / pmax(verified_total, 1L)
)]
state_summary[is.infinite(median_p_cnv), median_p_cnv := NA_real_]

marker_state_summary <- all_dt[, .(
  n = .N,
  verified_n = sum(verified, na.rm = TRUE),
  refuted_n = sum(refuted, na.rm = TRUE),
  not_evaluated_n = sum(not_evaluated, na.rm = TRUE),
  median_neu_receptor_n = suppressWarnings(median(as.numeric(neu_receptor_n), na.rm = TRUE)),
  median_neu_granule_n = suppressWarnings(median(as.numeric(neu_granule_n), na.rm = TRUE)),
  median_neu_immature_marker_n = suppressWarnings(median(as.numeric(neu_immature_marker_n), na.rm = TRUE)),
  median_p_cnv = suppressWarnings(median(as.numeric(Numbat_p_cnv), na.rm = TRUE))
), by = .(arm, sid, role, marker_neutrophil_state)]
marker_state_summary[, verified_total := sum(verified_n), by = .(arm, sid)]
marker_state_summary[, `:=`(
  verified_rate_in_state = verified_n / pmax(n, 1L),
  marker_state_share_of_verified = verified_n / pmax(verified_total, 1L)
)]
marker_state_summary[is.infinite(median_p_cnv), median_p_cnv := NA_real_]

fwrite(all_dt[, .(arm, sid, role, Barcode, CNV_Verify_Status, Numbat_p_cnv,
                  CNV_Evidence_Class, Class, PanLeuko_Class, InferCNV_Reference,
                  Identity_Neutrophil, neutrophil_state, marker_neutrophil_state,
                  neu_receptor_n, neu_granule_n, neu_immature_marker_n, neu_mature_marker_n)],
       file.path(out_dir, "cell_neutrophil_flags.csv"))
fwrite(sample_summary, file.path(out_dir, "sample_summary.csv"))
fwrite(state_summary, file.path(out_dir, "state_summary.csv"))
fwrite(marker_state_summary, file.path(out_dir, "marker_state_summary.csv"))
write_markdown(sample_summary, state_summary, out_dir)

message("[numbat-neu-ref] wrote:")
message("  ", file.path(out_dir, "sample_summary.csv"))
message("  ", file.path(out_dir, "state_summary.csv"))
message("  ", file.path(out_dir, "marker_state_summary.csv"))
message("  ", file.path(out_dir, "summary.md"))
