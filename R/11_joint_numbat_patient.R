#!/usr/bin/env Rscript
# R/11_joint_numbat_patient.R
#
# Exploratory patient-level Numbat run across multiple samples from one patient.
# This script does not replace per-sample InferCNV/Numbat evidence. It prefixes
# all barcodes by sample ID, pools clean WBC references and selected tumor-like
# candidate cells, then runs one joint Numbat model into an external output dir.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(Matrix)
  library(Seurat)
  library(numbat)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || is.na(x)) y else x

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

split_csv <- function(x) {
  x <- strsplit(x, ",", fixed = TRUE)[[1]]
  trimws(x[nzchar(trimws(x))])
}

latest_numbered_file <- function(path, pattern) {
  files <- list.files(path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(NA_character_)
  nums <- suppressWarnings(as.integer(sub(
    ".*_([0-9]+)\\.[^.]+(?:\\.gz)?$", "\\1", basename(files), perl = TRUE
  )))
  files[order(nums, files)][length(files)]
}

get_counts <- function(sobj) {
  tryCatch(
    GetAssayData(sobj, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(sobj, assay = "RNA", slot = "counts")
  )
}

compute_infercnv_z <- function(iobj) {
  expr <- iobj@expr.data
  cnv_scores <- colSums((expr - 1)^2)
  ref_idx <- unlist(iobj@reference_grouped_cell_indices)
  ref_scores <- cnv_scores[ref_idx]
  mean_base <- if (length(ref_scores) > 0) mean(ref_scores, na.rm = TRUE) else 0
  sd_base <- if (length(ref_scores) > 1) sd(ref_scores, na.rm = TRUE) else NA_real_
  if (is.na(sd_base) || sd_base == 0) sd_base <- 0.05
  (cnv_scores - mean_base) / sd_base
}

prefix_bc <- function(sid, cells) paste(sid, cells, sep = "::")

summarize_numbat <- function(out_dir) {
  clone_file <- latest_numbered_file(out_dir, "^clone_post_[0-9]+\\.tsv$")
  seg_file <- latest_numbered_file(out_dir, "^segs_consensus_[0-9]+\\.tsv$")

  if (is.na(clone_file) || !file.exists(clone_file)) {
    return(data.frame(
      clone_post_file = NA_character_,
      seg_file = ifelse(is.na(seg_file), NA_character_, seg_file),
      cells = 0L,
      tumor_cells = 0L,
      normal_cells = 0L,
      clone_count = 0L,
      mean_p_cnv_tumor = NA_real_,
      non_neutral_seg_n = 0L,
      non_neutral_mb = 0,
      non_neutral_chrom_n = 0L,
      stringsAsFactors = FALSE
    ))
  }

  cp <- fread(clone_file)
  tumor <- cp[compartment_opt == "tumor" | p_cnv > 0.5]
  seg_n <- 0L
  seg_mb <- 0
  chrom_n <- 0L

  if (!is.na(seg_file) && file.exists(seg_file)) {
    seg <- fread(seg_file)
    state_col <- intersect(c("cnv_state_post", "cnv_state", "state"), names(seg))[1]
    chrom_col <- intersect(c("CHROM", "chrom", "chr"), names(seg))[1]
    len_col <- intersect(c("seg_length", "length", "seg_len"), names(seg))[1]
    if (!is.na(state_col)) {
      nn <- seg[!is.na(get(state_col)) & get(state_col) != "neu"]
      seg_n <- nrow(nn)
      if (!is.na(len_col)) seg_mb <- sum(as.numeric(nn[[len_col]]), na.rm = TRUE) / 1e6
      if (!is.na(chrom_col)) chrom_n <- length(unique(nn[[chrom_col]]))
    }
  }

  data.frame(
    clone_post_file = clone_file,
    seg_file = ifelse(is.na(seg_file), NA_character_, seg_file),
    cells = nrow(cp),
    tumor_cells = nrow(tumor),
    normal_cells = sum(cp$compartment_opt == "normal", na.rm = TRUE),
    clone_count = length(unique(tumor$clone_opt)),
    mean_p_cnv_tumor = if (nrow(tumor) > 0) mean(tumor$p_cnv, na.rm = TRUE) else NA_real_,
    non_neutral_seg_n = seg_n,
    non_neutral_mb = seg_mb,
    non_neutral_chrom_n = chrom_n,
    stringsAsFactors = FALSE
  )
}

harmonize_allele_gt <- function(df_allele, sample_priority) {
  if (!all(c("cell", "snp_id", "GT") %in% colnames(df_allele))) {
    stop("df_allele must contain cell, snp_id, and GT columns")
  }

  unphase_gt <- function(gt) {
    gt <- as.character(gt)
    ifelse(gt %in% c("0|1", "1|0", "0/1", "1/0"), "0/1", gsub("|", "/", gt, fixed = TRUE))
  }

  gt_map <- unique(df_allele[, .(cell, snp_id, GT)])
  gt_map[, unphased_GT := unphase_gt(GT)]

  bad <- unique(gt_map[, .(snp_id, GT, unphased_GT)])[
    , .(n_unphased = uniqueN(unphased_GT),
        unphased_values = paste(sort(unique(unphased_GT)), collapse = ";")),
    by = snp_id
  ][n_unphased > 1]
  if (nrow(bad) > 0) {
    stop(sprintf(
      "Found %d SNPs with true unphased genotype disagreement across samples; refusing to harmonize.",
      nrow(bad)
    ))
  }

  gt_map[, sample_id := sub("::.*$", "", cell)]
  gt_map[, sample_rank := match(sample_id, sample_priority)]
  gt_map[is.na(sample_rank), sample_rank := length(sample_priority) + 1L]
  canonical <- unique(gt_map[, .(snp_id, GT, sample_id, sample_rank)])[
    order(snp_id, sample_rank, sample_id, GT)
  ][, .(
    canonical_GT = GT[1],
    canonical_sample = sample_id[1],
    n_GT_raw = uniqueN(GT),
    raw_GT_values = paste(sort(unique(GT)), collapse = ";")
  ), by = snp_id]

  changed_rows <- merge(
    df_allele[, .(snp_id, GT)],
    canonical[, .(snp_id, canonical_GT)],
    by = "snp_id", all.x = TRUE
  )
  changed_pairs <- unique(changed_rows)

  df_allele <- merge(
    df_allele, canonical[, .(snp_id, canonical_GT)],
    by = "snp_id", all.x = TRUE, sort = FALSE
  )
  df_allele[, GT_original := GT]
  df_allele[, GT := canonical_GT]
  df_allele[, canonical_GT := NULL]

  summary <- data.frame(
    metric = c(
      "snp_total",
      "snp_with_phase_disagreement",
      "unique_snp_gt_pairs_changed",
      "allele_rows_phase_changed"
    ),
    value = c(
      length(unique(df_allele$snp_id)),
      sum(canonical$n_GT_raw > 1),
      sum(changed_pairs$GT != changed_pairs$canonical_GT, na.rm = TRUE),
      sum(changed_rows$GT != changed_rows$canonical_GT, na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )

  list(df_allele = df_allele, canonical = canonical, summary = summary)
}

select_ref_cells <- function(sid, sample_dir, ref_meta, cnv_z, old_clone,
                             ref_z_max, neut_z_max, old_p_max,
                             max_ref_per_group, seed) {
  ref_meta$CNV_Z_Score <- cnv_z[rownames(ref_meta)]
  ref_meta$old_p_cnv <- NA_real_
  ref_meta$old_compartment <- NA_character_
  if (!is.null(old_clone)) {
    old_match <- match(rownames(ref_meta), old_clone$cell)
    ref_meta$old_p_cnv <- old_clone$p_cnv[old_match]
    ref_meta$old_compartment <- old_clone$compartment_opt[old_match]
  }

  non_neut_groups <- c("Ref_T_Cell", "Ref_B_Cell", "Ref_NK_Cell", "Ref_Monocyte")
  neut_groups <- c("Ref_Neutrophil", "Ref_Neutrophil_DLD_Activated",
                   "Ref_Neutrophil_Immature", "Ref_Neutrophil_Resting")

  non_neut <- rownames(ref_meta)[
    ref_meta$Class %in% non_neut_groups &
      !is.na(ref_meta$CNV_Z_Score) &
      ref_meta$CNV_Z_Score < ref_z_max
  ]

  neut <- rownames(ref_meta)[
    ref_meta$Class %in% neut_groups &
      !is.na(ref_meta$CNV_Z_Score) &
      ref_meta$CNV_Z_Score < neut_z_max &
      (
        is.na(ref_meta$old_p_cnv) |
          (ref_meta$old_p_cnv < old_p_max & ref_meta$old_compartment == "normal")
      )
  ]

  ref_cells <- unique(c(non_neut, neut))
  ref_annot <- data.frame(
    sample_id = sid,
    original_cell = ref_cells,
    cell = prefix_bc(sid, ref_cells),
    group = sub("^Ref_", "", ref_meta[ref_cells, "Class"]),
    infercnv_class = ref_meta[ref_cells, "Class"],
    CNV_Z_Score = ref_meta[ref_cells, "CNV_Z_Score"],
    old_p_cnv = ref_meta[ref_cells, "old_p_cnv"],
    old_compartment = ref_meta[ref_cells, "old_compartment"],
    input_role = "clean_ref",
    stringsAsFactors = FALSE
  )

  if (nrow(ref_annot) > 0 && !is.na(max_ref_per_group) && max_ref_per_group > 0) {
    set.seed(seed)
    ref_annot <- do.call(rbind, lapply(split(ref_annot, ref_annot$group), function(x) {
      if (nrow(x) <= max_ref_per_group) return(x)
      x[sample(seq_len(nrow(x)), max_ref_per_group), , drop = FALSE]
    }))
    rownames(ref_annot) <- NULL
  }

  ref_annot
}

select_suspects <- function(sid, sample_dir, subtype_pattern, include_status) {
  rare_path <- file.path(sample_dir, "processed", paste0(sid, "_Verified_Rare_Cells_R.csv"))
  if (!file.exists(rare_path)) {
    stop("Missing rare-cell table: ", rare_path)
  }
  rare <- read.csv(rare_path, row.names = 1, check.names = FALSE)
  keep <- grepl(subtype_pattern, rare$Final_Subtype, ignore.case = TRUE)
  keep <- keep & rare$CNV_Verify_Status %in% include_status

  cells <- rownames(rare)[keep]
  data.frame(
    sample_id = sid,
    original_cell = cells,
    cell = prefix_bc(sid, cells),
    input_role = "suspect",
    Final_Subtype = rare[cells, "Final_Subtype"],
    CNV_Verify_Status = rare[cells, "CNV_Verify_Status"],
    CNV_Z_Score = rare[cells, "CNV_Z_Score"],
    Numbat_Clone_original = rare[cells, "Numbat_Clone"],
    Numbat_p_cnv_original = rare[cells, "Numbat_p_cnv"],
    stringsAsFactors = FALSE
  )
}

args <- parse_args(commandArgs(trailingOnly = TRUE))

samples <- split_csv(args$samples %||% "RM260417-1,RM260417-2,RM260417-3,RM260417-4")
base_dir <- args$base_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
out_dir <- args$out_dir %||% file.path(base_dir, "PT_RM260417_joint", "numbat")
lambdas_ref_path <- args$lambdas_ref_path %||%
  Sys.getenv("LAMBDAS_REF_PATH", file.path(base_dir, ".pooled_wbc_ref", "lambdas_ref_pooled_wbc.rds"))

ref_z_max <- as.numeric(args$ref_z_max %||% Sys.getenv("REF_Z_MAX", "0.5"))
neut_z_max <- as.numeric(args$neut_z_max %||% Sys.getenv("NEUT_Z_MAX", "0"))
old_p_max <- as.numeric(args$old_p_max %||% Sys.getenv("OLD_NUMBAT_P_MAX", "0.1"))
max_ref_per_group <- as.integer(args$max_ref_per_group %||% Sys.getenv("MAX_REF_PER_GROUP", "150"))
seed <- as.integer(args$seed %||% Sys.getenv("SEED", "42"))

subtype_pattern <- args$subtype_pattern %||%
  "CTC|LP-CTC|mCTC|Tumor-like Unresolved|TEC"
include_status <- split_csv(args$include_status %||% "Verified_Tumor")

min_llr <- as.numeric(args$min_llr %||% Sys.getenv("MIN_LLR", "2"))
init_k <- as.integer(args$init_k %||% Sys.getenv("INIT_K", "3"))
max_iter <- as.integer(args$max_iter %||% Sys.getenv("MAX_ITER", "2"))
ncores <- as.integer(args$ncores %||% Sys.getenv("NCORES", "4"))
min_cells <- as.integer(args$min_cells %||% Sys.getenv("MIN_CELLS", "1"))
max_entropy <- as.numeric(args$max_entropy %||% Sys.getenv("MAX_ENTROPY", "0.5"))
plot <- isTRUE(as.logical(args$plot %||% Sys.getenv("PLOT", "FALSE")))
prepare_only <- isTRUE(as.logical(args$prepare_only %||% Sys.getenv("PREPARE_ONLY", "FALSE")))

force <- isTRUE(as.logical(args$force %||% Sys.getenv("FORCE", "FALSE")))
if (dir.exists(out_dir) && length(list.files(out_dir, pattern = "^clone_post_[0-9]+\\.tsv$")) > 0 && !force) {
  stop("Existing clone_post files found in out_dir. Use --force TRUE or a fresh --out_dir: ", out_dir)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[joint-numbat] samples: ", paste(samples, collapse = ", "))
message("[joint-numbat] out_dir: ", out_dir)
message("[joint-numbat] lambdas_ref_path: ", lambdas_ref_path)
message("[joint-numbat] subtype_pattern: ", subtype_pattern)
message("[joint-numbat] include_status: ", paste(include_status, collapse = ", "))

sample_payloads <- list()
input_annots <- list()
ref_annots <- list()
suspect_annots <- list()
alleles <- list()
sample_stats <- list()

for (sid in samples) {
  sample_dir <- file.path(base_dir, sid)
  message("[joint-numbat] loading ", sid)

  required <- c(
    file.path(sample_dir, "processed", paste0(sid, "_normalized.rds")),
    file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv")),
    file.path(sample_dir, "processed", paste0(sid, "_Verified_Rare_Cells_R.csv")),
    file.path(sample_dir, "infercnv", "run.final.infercnv_obj"),
    file.path(sample_dir, "pileup", "phased", "df_allele.tsv.gz")
  )
  missing <- required[!file.exists(required)]
  if (length(missing) > 0) {
    stop("Missing required inputs for ", sid, ":\n", paste(missing, collapse = "\n"))
  }

  sobj <- readRDS(file.path(sample_dir, "processed", paste0(sid, "_normalized.rds")))
  counts <- get_counts(sobj)
  ref_meta <- read.csv(file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv")),
                       row.names = 1, check.names = FALSE)
  iobj <- readRDS(file.path(sample_dir, "infercnv", "run.final.infercnv_obj"))
  cnv_z <- compute_infercnv_z(iobj)

  old_clone_file <- latest_numbered_file(file.path(sample_dir, "numbat"), "^clone_post_[0-9]+\\.tsv$")
  old_clone <- NULL
  if (!is.na(old_clone_file) && file.exists(old_clone_file)) {
    old_clone <- fread(old_clone_file)
  }

  ref_annot <- select_ref_cells(
    sid, sample_dir, ref_meta, cnv_z, old_clone,
    ref_z_max, neut_z_max, old_p_max, max_ref_per_group, seed
  )
  ref_annot <- ref_annot[ref_annot$original_cell %in% colnames(counts), , drop = FALSE]

  suspect_annot <- select_suspects(sid, sample_dir, subtype_pattern, include_status)
  suspect_annot <- suspect_annot[suspect_annot$original_cell %in% colnames(counts), , drop = FALSE]

  selected_original <- unique(c(ref_annot$original_cell, suspect_annot$original_cell))
  if (length(selected_original) == 0) {
    stop("No selected cells for ", sid)
  }

  selected_counts <- counts[, selected_original, drop = FALSE]
  colnames(selected_counts) <- prefix_bc(sid, colnames(selected_counts))

  df_allele <- fread(file.path(sample_dir, "pileup", "phased", "df_allele.tsv.gz"))
  df_allele <- df_allele[df_allele$cell %in% selected_original, ]
  df_allele$cell <- prefix_bc(sid, df_allele$cell)

  sample_payloads[[sid]] <- selected_counts
  ref_annots[[sid]] <- ref_annot
  suspect_annots[[sid]] <- suspect_annot
  alleles[[sid]] <- df_allele
  input_annots[[sid]] <- bind_rows(
    ref_annot,
    suspect_annot %>%
      mutate(group = NA_character_, infercnv_class = NA_character_,
             old_p_cnv = NA_real_, old_compartment = NA_character_)
  )
  sample_stats[[sid]] <- data.frame(
    sample_id = sid,
    ref_cells = nrow(ref_annot),
    suspect_cells = nrow(suspect_annot),
    selected_cells = length(selected_original),
    allele_rows = nrow(df_allele),
    old_numbat_clone_post = ifelse(is.na(old_clone_file), NA_character_, old_clone_file),
    stringsAsFactors = FALSE
  )

  rm(sobj, counts, iobj, ref_meta, cnv_z, old_clone, df_allele)
  gc(verbose = FALSE)
}

common_genes <- Reduce(intersect, lapply(sample_payloads, rownames))
if (length(common_genes) < 1000) stop("Too few common genes across samples: ", length(common_genes))

message("[joint-numbat] common genes: ", length(common_genes))
joint_counts <- do.call(cbind, lapply(sample_payloads, function(m) m[common_genes, , drop = FALSE]))
joint_allele <- rbindlist(alleles, use.names = TRUE, fill = TRUE)
ref_annot <- bind_rows(ref_annots)
suspect_annot <- bind_rows(suspect_annots)
input_annot <- bind_rows(input_annots)
sample_stats <- bind_rows(sample_stats)

if (nrow(ref_annot) == 0) stop("No clean reference cells selected.")
if (nrow(suspect_annot) == 0) stop("No suspect cells selected.")
if (nrow(joint_allele) == 0) stop("No allele rows remained after pooling selected cells.")

gt_harmonized <- harmonize_allele_gt(joint_allele, samples)
joint_allele <- gt_harmonized$df_allele

write.csv(sample_stats, file.path(out_dir, "sample_input_summary.csv"), row.names = FALSE)
write.csv(ref_annot, file.path(out_dir, "joint_ref_cells.csv"), row.names = FALSE)
write.csv(suspect_annot, file.path(out_dir, "joint_suspect_cells.csv"), row.names = FALSE)
write.csv(input_annot, file.path(out_dir, "joint_input_cells.csv"), row.names = FALSE)
write.csv(gt_harmonized$summary, file.path(out_dir, "allele_gt_harmonization_summary.csv"), row.names = FALSE)
fwrite(gt_harmonized$canonical, file.path(out_dir, "allele_gt_harmonization_map.tsv"), sep = "\t")
fwrite(joint_allele, file.path(out_dir, "joint_df_allele.tsv.gz"), sep = "\t")

message("[joint-numbat] reference cells by sample/group:")
print(table(ref_annot$sample_id, ref_annot$group))
message("[joint-numbat] suspect cells by sample/subtype:")
print(table(suspect_annot$sample_id, suspect_annot$Final_Subtype))

if (!is.null(lambdas_ref_path) && nzchar(lambdas_ref_path) && file.exists(lambdas_ref_path)) {
  message("[joint-numbat] loading pooled lambdas_ref: ", lambdas_ref_path)
  lambdas_ref <- readRDS(lambdas_ref_path)
  file.copy(lambdas_ref_path, file.path(out_dir, "joint_lambdas_ref.rds"), overwrite = TRUE)
} else {
  message("[joint-numbat] pooled lambdas_ref missing; building exploratory lambdas_ref from selected clean WBC cells.")
  lambdas_ref <- numbat::aggregate_counts(
    count_mat = joint_counts[, ref_annot$cell, drop = FALSE],
    annot = ref_annot[, c("cell", "group")],
    normalized = TRUE,
    verbose = TRUE
  )
  saveRDS(lambdas_ref, file.path(out_dir, "joint_lambdas_ref.rds"))
}

manifest <- data.frame(
  key = c(
    "samples", "base_dir", "out_dir", "lambdas_ref_path", "lambdas_ref_source",
    "ref_z_max", "neut_z_max", "old_p_max",
    "max_ref_per_group", "seed", "subtype_pattern", "include_status",
    "min_LLR", "init_k", "max_iter", "ncores", "min_cells", "max_entropy", "plot", "prepare_only",
    "common_genes", "reference_cells", "suspect_cells", "joint_cells",
    "allele_rows"
  ),
  value = as.character(c(
    paste(samples, collapse = ","), base_dir, out_dir, lambdas_ref_path,
    ifelse(!is.null(lambdas_ref_path) && nzchar(lambdas_ref_path) && file.exists(lambdas_ref_path),
           "pooled_wbc_ref", "selected_joint_clean_wbc_fallback"),
    ref_z_max, neut_z_max, old_p_max,
    max_ref_per_group, seed, subtype_pattern, paste(include_status, collapse = ","),
    min_llr, init_k, max_iter, ncores, min_cells, max_entropy, plot, prepare_only,
    length(common_genes), nrow(ref_annot), nrow(suspect_annot), ncol(joint_counts),
    nrow(joint_allele)
  )),
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(out_dir, "run_manifest.csv"), row.names = FALSE)

if (prepare_only) {
  message("[joint-numbat] prepare_only=TRUE; inputs written without running Numbat.")
  message("[joint-numbat] manifest: ", file.path(out_dir, "run_manifest.csv"))
  quit(status = 0)
}

message("[joint-numbat] running Numbat...")
nb_status <- numbat::run_numbat(
  count_mat = as.matrix(joint_counts),
  lambdas_ref = lambdas_ref,
  df_allele = joint_allele,
  out_dir = out_dir,
  genome = "hg38",
  min_cells = min_cells,
  init_k = init_k,
  max_iter = max_iter,
  ncores = ncores,
  min_LLR = min_llr,
  max_entropy = max_entropy,
  plot = plot,
  verbose = TRUE
)
message("[joint-numbat] run_numbat status: ", nb_status)

summary <- summarize_numbat(out_dir)
write.csv(summary, file.path(out_dir, "joint_numbat_summary.csv"), row.names = FALSE)

clone_file <- latest_numbered_file(out_dir, "^clone_post_[0-9]+\\.tsv$")
if (!is.na(clone_file) && file.exists(clone_file)) {
  cp <- fread(clone_file)
  annot <- input_annot
  annot$source_sample_id <- annot$sample_id
  cp <- merge(cp, annot, by.x = "cell", by.y = "cell", all.x = TRUE)
  fwrite(cp, file.path(out_dir, "clone_post_annotated.tsv"), sep = "\t")

  by_sample <- cp %>%
    as.data.frame() %>%
    group_by(sample_id, input_role, compartment_opt, clone_opt) %>%
    summarise(
      n = n(),
      median_p_cnv = median(p_cnv, na.rm = TRUE),
      mean_p_cnv = mean(p_cnv, na.rm = TRUE),
      .groups = "drop"
    )
  write.csv(by_sample, file.path(out_dir, "compartment_by_sample_role_clone.csv"), row.names = FALSE)

  suspect_summary <- cp %>%
    as.data.frame() %>%
    filter(input_role == "suspect") %>%
    group_by(sample_id, Final_Subtype, compartment_opt, clone_opt) %>%
    summarise(
      n = n(),
      median_p_cnv = median(p_cnv, na.rm = TRUE),
      .groups = "drop"
    )
  write.csv(suspect_summary, file.path(out_dir, "suspect_compartment_summary.csv"), row.names = FALSE)
}

seg_file <- latest_numbered_file(out_dir, "^segs_consensus_[0-9]+\\.tsv$")
if (!is.na(seg_file) && file.exists(seg_file)) {
  seg <- fread(seg_file)
  state_col <- intersect(c("cnv_state_post", "cnv_state", "state"), names(seg))[1]
  if (!is.na(state_col)) {
    non_neutral <- seg[!is.na(get(state_col)) & get(state_col) != "neu"]
    fwrite(non_neutral, file.path(out_dir, "segs_consensus_non_neutral.tsv"), sep = "\t")
  }
}

message("[joint-numbat] complete")
message("[joint-numbat] summary: ", file.path(out_dir, "joint_numbat_summary.csv"))
