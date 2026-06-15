#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(yaml)
})

source("R/cnv_gene_mask.R")

`%||%` <- function(x, y) if (is.null(x) || (length(x) == 1 && is.na(x))) y else x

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

merge_lists <- function(base, override) {
  for (nm in names(override)) {
    if (nm == "extends") next
    if (is.list(base[[nm]]) && is.list(override[[nm]]) &&
        is.null(names(base[[nm]])) == FALSE &&
        is.null(names(override[[nm]])) == FALSE) {
      base[[nm]] <- merge_lists(base[[nm]], override[[nm]])
    } else {
      base[[nm]] <- override[[nm]]
    }
  }
  base
}

read_config <- function(path) {
  cfg <- yaml::read_yaml(path)
  if (!is.null(cfg$extends)) {
    base_path <- cfg$extends
    if (!grepl("^/", base_path)) {
      base_path <- file.path(dirname(path), base_path)
    }
    cfg <- merge_lists(read_config(normalizePath(base_path)), cfg)
  }
  cfg
}

latest_file <- function(path, pattern) {
  files <- list.files(path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(NA_character_)
  files[order(file.info(files)$mtime, decreasing = TRUE)][1]
}

read_lines_safe <- function(path) {
  if (is.na(path) || !file.exists(path)) return(character())
  readLines(path, warn = FALSE)
}

last_match <- function(lines, pattern) {
  hits <- grep(pattern, lines, value = TRUE)
  if (length(hits) == 0) return(NA_character_)
  hits[length(hits)]
}

numbers_in_line <- function(line) {
  if (is.na(line)) return(numeric())
  as.numeric(unlist(regmatches(line, gregexpr("[0-9]+(?:\\.[0-9]+)?", line, perl = TRUE))))
}

sample_role <- function(sid, disease) {
  disease <- disease %||% ""
  if (grepl("^(WBC|WBC_)", sid)) {
    if (grepl("spike|\\+", disease, ignore.case = TRUE)) return("WBC_spike")
    return("WBC_healthy")
  }
  if (grepl("^(CTC|RM)", sid)) return("patient")
  "other"
}

safe_count <- function(x, value) sum(x == value, na.rm = TRUE)

safe_quantile <- function(x, p) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  as.numeric(quantile(x, p, na.rm = TRUE, names = FALSE))
}

top_table <- function(x, n = 6L) {
  if (length(x) == 0) return("")
  tbl <- sort(table(x, useNA = "ifany"), decreasing = TRUE)
  tbl <- head(tbl, n)
  paste(sprintf("%s=%d", names(tbl), as.integer(tbl)), collapse = "; ")
}

col_or <- function(dt, col, default = NA) {
  if (col %in% names(dt)) return(dt[[col]])
  rep(default, nrow(dt))
}

read_gene_order <- function(path) {
  if (!file.exists(path)) return(data.table(gene = character(), chr = character()))
  go <- fread(path, header = FALSE, col.names = c("gene", "chr", "start", "end"))
  unique(go[, .(gene, chr)])
}

infercnv_matrix_metrics <- function(sample_dir, sid, barcodes, gene_order, max_cells = 1000L) {
  out <- list(
    matrix_cells_evaluated = 0L,
    matrix_genes_evaluated = 0L,
    top_residual_chr = NA_character_,
    top_residual_chr_fraction = NA_real_,
    chr19_residual_fraction = NA_real_,
    noisy_gene_residual_fraction = NA_real_,
    rp_gene_residual_fraction = NA_real_,
    mt_gene_residual_fraction = NA_real_
  )
  icnv_path <- file.path(sample_dir, "infercnv", "run.final.infercnv_obj")
  if (!file.exists(icnv_path) || length(barcodes) == 0) return(out)

  iobj <- tryCatch(readRDS(icnv_path), error = function(e) NULL)
  if (is.null(iobj) || is.null(iobj@expr.data)) return(out)

  expr <- iobj@expr.data
  cells <- intersect(barcodes, colnames(expr))
  if (length(cells) == 0) return(out)
  if (length(cells) > max_cells) cells <- cells[seq_len(max_cells)]

  genes <- intersect(rownames(expr), gene_order$gene)
  if (length(genes) == 0) return(out)

  mat <- expr[genes, cells, drop = FALSE]
  resid_by_gene <- rowSums((mat - 1)^2, na.rm = TRUE)
  total_resid <- sum(resid_by_gene, na.rm = TRUE)
  if (!is.finite(total_resid) || total_resid <= 0) return(out)

  go <- gene_order[match(names(resid_by_gene), gene_order$gene)]
  chr_resid <- tapply(resid_by_gene, go$chr, sum, na.rm = TRUE)
  chr_resid <- sort(chr_resid, decreasing = TRUE)

  noisy <- names(resid_by_gene) %in% cnv_noisy_genes(names(resid_by_gene))
  rp <- grepl("^RP[SL]", names(resid_by_gene))
  mt <- grepl("^MT-", names(resid_by_gene))

  out$matrix_cells_evaluated <- length(cells)
  out$matrix_genes_evaluated <- length(genes)
  out$top_residual_chr <- names(chr_resid)[1]
  out$top_residual_chr_fraction <- as.numeric(chr_resid[1] / total_resid)
  out$chr19_residual_fraction <- as.numeric((chr_resid[["chr19"]] %||% chr_resid[["19"]] %||% 0) / total_resid)
  out$noisy_gene_residual_fraction <- sum(resid_by_gene[noisy], na.rm = TRUE) / total_resid
  out$rp_gene_residual_fraction <- sum(resid_by_gene[rp], na.rm = TRUE) / total_resid
  out$mt_gene_residual_fraction <- sum(resid_by_gene[mt], na.rm = TRUE) / total_resid
  out
}

summarize_sample <- function(sample, cfg, gene_order, max_cells_matrix = 1000L) {
  sid <- sample$id
  disease <- sample$disease %||% ""
  platform <- sample$platform %||% ""
  role <- sample_role(sid, disease)
  sample_dir <- file.path(cfg$out_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), sid)

  final_path <- file.path(sample_dir, "processed", paste0(sid, "_final_malignant_barcodes.csv"))
  sobj_path <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))

  df <- if (file.exists(final_path)) fread(final_path) else data.table()
  if (nrow(df) > 0 && !"Barcode" %in% names(df)) df[, Barcode := character()]

  meta <- data.table(Barcode = character())
  if (file.exists(sobj_path)) {
    sobj <- tryCatch(readRDS(sobj_path), error = function(e) NULL)
    if (!is.null(sobj)) {
      md <- as.data.table(sobj@meta.data, keep.rownames = "Barcode")
      keep_cols <- intersect(
        c("Barcode", "Class", "InferCNV_Reference", "PanLeuko_Class",
          "nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo",
          "Doublet_Score", "Identity_Epithelial", "Identity_Myeloid",
          "Identity_Neutrophil", "Identity_Lymphoid", "Identity_Stromal_CAF",
          "Identity_Endothelial", "Identity_Artifact"),
        names(md)
      )
      meta <- md[, ..keep_cols]
      rm(sobj, md)
      gc(verbose = FALSE)
    }
  }

  if (nrow(df) > 0 && nrow(meta) > 0) {
    dfm <- merge(df, meta, by = "Barcode", all.x = TRUE)
  } else {
    dfm <- df
  }

  z <- suppressWarnings(as.numeric(dfm$CNV_Z_Score))
  p <- suppressWarnings(as.numeric(dfm$Numbat_p_cnv))

  m05_log <- latest_file(file.path(sample_dir, "logs"), paste0("^", sid, "_M05_InferCNV_.*\\.log$"))
  m06_log <- latest_file(file.path(sample_dir, "logs"), paste0("^", sid, "_M06_InferScoring_Numbat_.*\\.log$"))
  m05_lines <- read_lines_safe(m05_log)
  m06_lines <- read_lines_safe(m06_log)

  pooled_line <- last_match(m05_lines, "Pooled WBC ref")
  pooled_nums <- numbers_in_line(pooled_line)
  calib_line <- last_match(m06_lines, "Calibration Triggered")
  calib_nums <- numbers_in_line(calib_line)
  final_z_line <- last_match(m06_lines, "V12 Final Calibrated Z-Score Cutoff")
  final_z_nums <- numbers_in_line(final_z_line)
  scevan_line <- last_match(m06_lines, "SCEVAN completed")
  scevan_nums <- numbers_in_line(scevan_line)

  infer_ev <- col_or(dfm, "InferCNV_Evidence", NA_character_)
  expr_ev <- col_or(dfm, "Expression_CNV_Evidence", NA_character_)
  baf_ev <- col_or(dfm, "BAF_CNV_Evidence", NA_character_)
  cnv_cls <- col_or(dfm, "CNV_Evidence_Class", NA_character_)
  scevan_status <- col_or(dfm, "SCEVAN_Status", NA_character_)
  verify_status <- col_or(dfm, "CNV_Verify_Status", NA_character_)
  class_col <- col_or(dfm, "Class", NA_character_)
  ref_col <- col_or(dfm, "InferCNV_Reference", NA_character_)

  infer_pos <- infer_ev %in% c("high", "moderate")
  expr_pos <- expr_ev %in% c("high", "moderate")
  ref_like <- grepl("^Ref_", class_col) | grepl("^Ref_", ref_col)
  ref_like[is.na(ref_like)] <- FALSE

  matrix_barcodes <- dfm$Barcode[order(z, decreasing = TRUE, na.last = NA)]
  mm <- infercnv_matrix_metrics(
    sample_dir, sid, matrix_barcodes, gene_order,
    max_cells = max_cells_matrix
  )

  cnv_z_cor <- function(col) {
    if (!col %in% names(dfm)) return(NA_real_)
    suppressWarnings(cor(z, as.numeric(dfm[[col]]), use = "pairwise.complete.obs", method = "spearman"))
  }

  summary <- data.table(
    sid = sid,
    role = role,
    platform = platform,
    disease = disease,
    n_cnv_rows = nrow(dfm),
    verified_tumor_n = safe_count(verify_status, "Verified_Tumor"),
    refuted_artifact_n = safe_count(verify_status, "Refuted_Artifact"),
    not_evaluated_n = safe_count(verify_status, "Not_Evaluated"),
    infercnv_high_n = safe_count(infer_ev, "high"),
    infercnv_moderate_n = safe_count(infer_ev, "moderate"),
    expression_only_n = safe_count(cnv_cls, "Expression_Only_CNV"),
    expression_only_high_n = sum(cnv_cls == "Expression_Only_CNV" & expr_ev == "high", na.rm = TRUE),
    baf_refuted_n = safe_count(cnv_cls, "BAF_Refuted_CNV"),
    scevan_tumor_n = safe_count(scevan_status, "tumor"),
    cnv_z_p95 = safe_quantile(z, 0.95),
    cnv_z_p99 = safe_quantile(z, 0.99),
    cnv_z_max = if (length(z[is.finite(z)]) > 0) max(z, na.rm = TRUE) else NA_real_,
    p_cnv_ge_05_n = sum(p >= 0.5, na.rm = TRUE),
    p_cnv_ge_09_n = sum(p >= 0.9, na.rm = TRUE),
    ref_like_expr_pos_n = sum(ref_like & (infer_pos | expr_pos), na.rm = TRUE),
    ref_like_expr_pos_fraction = if (sum(infer_pos | expr_pos, na.rm = TRUE) > 0)
      sum(ref_like & (infer_pos | expr_pos), na.rm = TRUE) / sum(infer_pos | expr_pos, na.rm = TRUE) else NA_real_,
    doublet_high_expr_pos_n = if ("Doublet_Score" %in% names(dfm))
      sum((infer_pos | expr_pos) & suppressWarnings(as.numeric(dfm$Doublet_Score)) > 0.25, na.rm = TRUE) else NA_integer_,
    top_class_expr_pos = top_table(class_col[infer_pos | expr_pos]),
    top_ref_expr_pos = top_table(ref_col[infer_pos | expr_pos]),
    pooled_ref_replaced_n = if (length(pooled_nums) >= 1) pooled_nums[1] else NA_real_,
    pooled_ref_added_n = if (length(pooled_nums) >= 2) pooled_nums[2] else NA_real_,
    pooled_ref_shared_genes = if (length(pooled_nums) >= 3) pooled_nums[3] else NA_real_,
    gmm_threshold = if (length(calib_nums) >= 1) calib_nums[1] else NA_real_,
    pure_immune_p95_threshold = if (length(calib_nums) >= 2) calib_nums[2] else NA_real_,
    adaptive_z = if (length(final_z_nums) >= 1) final_z_nums[1] else NA_real_,
    calibration_triggered = !is.na(calib_line),
    scevan_classified_n = if (length(scevan_nums) >= 1) scevan_nums[1] else NA_real_,
    scevan_log_tumor_n = if (length(scevan_nums) >= 2) scevan_nums[2] else NA_real_,
    cnv_z_cor_ncount = cnv_z_cor("nCount_RNA"),
    cnv_z_cor_nfeature = cnv_z_cor("nFeature_RNA"),
    cnv_z_cor_mt = cnv_z_cor("percent.mt"),
    cnv_z_cor_ribo = cnv_z_cor("percent.ribo"),
    cnv_z_cor_doublet = cnv_z_cor("Doublet_Score"),
    m05_log = basename(m05_log),
    m06_log = basename(m06_log)
  )
  summary <- cbind(summary, as.data.table(mm))

  flags <- data.table()
  if (nrow(dfm) > 0) {
    flags <- data.table(
      sid = sid,
      Barcode = dfm$Barcode,
      role = role,
      Class = class_col,
      InferCNV_Reference = ref_col,
      CNV_Z_Score = z,
      InferCNV_Evidence = infer_ev,
      Expression_CNV_Evidence = expr_ev,
      BAF_CNV_Evidence = baf_ev,
      CNV_Evidence_Class = cnv_cls,
      high_cnv_z_control_cell = role == "WBC_healthy" & (infer_pos | z >= 4),
      ref_lineage_consumed = ref_like & (infer_pos | expr_pos),
      scevan_only_or_expr_only = cnv_cls == "Expression_Only_CNV" |
        (expr_pos & baf_ev %in% c("missing", "negative")),
      pooled_ref_mismatch_candidate = !is.na(summary$pooled_ref_added_n) & ref_like & (infer_pos | expr_pos),
      chr19_dominant_residual = !is.na(mm$chr19_residual_fraction) &
        mm$chr19_residual_fraction >= 0.20 & (infer_pos | expr_pos),
      ribo_mt_dominant_residual = !is.na(mm$noisy_gene_residual_fraction) &
        mm$noisy_gene_residual_fraction >= 0.20 & (infer_pos | expr_pos)
    )
    flags <- flags[
      high_cnv_z_control_cell | ref_lineage_consumed | scevan_only_or_expr_only |
        pooled_ref_mismatch_candidate | chr19_dominant_residual | ribo_mt_dominant_residual
    ]
  }

  list(summary = summary, flags = flags)
}

write_markdown_summary <- function(sample_summary, out_dir, config_path) {
  health <- sample_summary[role == "WBC_healthy"]
  spike <- sample_summary[role == "WBC_spike"]
  patient <- sample_summary[role == "patient"]

  group_totals <- sample_summary[, .(
    samples = .N,
    cnv_rows = sum(n_cnv_rows, na.rm = TRUE),
    infercnv_high = sum(infercnv_high_n, na.rm = TRUE),
    infercnv_moderate = sum(infercnv_moderate_n, na.rm = TRUE),
    expression_only = sum(expression_only_n, na.rm = TRUE),
    baf_refuted = sum(baf_refuted_n, na.rm = TRUE),
    scevan_tumor = sum(scevan_tumor_n, na.rm = TRUE),
    ref_like_expr_pos = sum(ref_like_expr_pos_n, na.rm = TRUE)
  ), by = role][order(role)]

  top_health <- health[order(-expression_only_n, -infercnv_moderate_n)][
    , .(sid, expression_only_n, infercnv_high_n, infercnv_moderate_n,
        scevan_tumor_n, ref_like_expr_pos_n, cnv_z_p99, cnv_z_max,
        top_residual_chr, chr19_residual_fraction, noisy_gene_residual_fraction)
  ][seq_len(min(.N, 10))]

  md <- c(
    "# InferCNV Artifact Diagnostic Baseline",
    "",
    sprintf("- Config: `%s`", config_path),
    sprintf("- Generated: `%s`", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("- Output directory: `%s`", out_dir),
    "",
    "## Group Totals",
    "",
    paste(capture.output(print(group_totals)), collapse = "\n"),
    "",
    "## Top Healthy WBC Samples By Expression-Only Burden",
    "",
    paste(capture.output(print(top_health)), collapse = "\n"),
    "",
    "## Interpretation Hints",
    "",
    "- `expression_only_n` and `infercnv_high/moderate` quantify expression-CNV burden before BAF confirmation.",
    "- `ref_like_expr_pos_n` counts cells that look like immune reference cells but carry expression-CNV evidence.",
    "- `chr19_residual_fraction` and `noisy_gene_residual_fraction` are computed from the top CNV_Z cells per sample.",
    "- Healthy WBC samples with high expression-only burden and high ref-like fraction should be treated as InferCNV artifact-risk candidates.",
    "",
    "## Files",
    "",
    "- `sample_summary.csv`: sample-level diagnostic metrics.",
    "- `cell_level_flags.csv`: per-cell artifact-risk flags.",
    "- `group_totals.csv`: role-stratified totals.",
    ""
  )

  writeLines(md, file.path(out_dir, "summary.md"))
}

cli <- parse_args(commandArgs(trailingOnly = TRUE))
cfg_path <- cli$config %||% Sys.getenv("SCRNA_CONFIG_PATH", "configs/run_config_full.yaml")
cfg_path <- normalizePath(cfg_path)
cfg <- read_config(cfg_path)
timestamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
out_dir <- cli$out_dir %||% file.path(cfg$out_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "_diagnostics", paste0("infercnv_artifacts_", timestamp))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

max_cells_matrix <- as.integer(cli$max_cells_matrix %||% 1000L)
samples <- cfg$samples
if (!is.null(cli$samples)) {
  keep <- strsplit(cli$samples, ",")[[1]]
  samples <- Filter(function(s) s$id %in% keep, samples)
}

gene_order <- read_gene_order("references/gencode_v19_gene_pos.txt")
message(sprintf("[diagnose-infercnv] samples=%d out_dir=%s max_cells_matrix=%d",
                length(samples), out_dir, max_cells_matrix))

results <- lapply(samples, function(s) {
  message(sprintf("[diagnose-infercnv] %s", s$id))
  summarize_sample(s, cfg, gene_order, max_cells_matrix = max_cells_matrix)
})

sample_summary <- rbindlist(lapply(results, `[[`, "summary"), fill = TRUE)
cell_flags <- rbindlist(lapply(results, `[[`, "flags"), fill = TRUE)
group_totals <- sample_summary[, .(
  samples = .N,
  cnv_rows = sum(n_cnv_rows, na.rm = TRUE),
  verified_tumor = sum(verified_tumor_n, na.rm = TRUE),
  infercnv_high = sum(infercnv_high_n, na.rm = TRUE),
  infercnv_moderate = sum(infercnv_moderate_n, na.rm = TRUE),
  expression_only = sum(expression_only_n, na.rm = TRUE),
  baf_refuted = sum(baf_refuted_n, na.rm = TRUE),
  scevan_tumor = sum(scevan_tumor_n, na.rm = TRUE),
  ref_like_expr_pos = sum(ref_like_expr_pos_n, na.rm = TRUE)
), by = role][order(role)]

fwrite(sample_summary, file.path(out_dir, "sample_summary.csv"))
fwrite(cell_flags, file.path(out_dir, "cell_level_flags.csv"))
fwrite(group_totals, file.path(out_dir, "group_totals.csv"))
write_markdown_summary(sample_summary, out_dir, cfg_path)

message("[diagnose-infercnv] wrote:")
message("  ", file.path(out_dir, "sample_summary.csv"))
message("  ", file.path(out_dir, "cell_level_flags.csv"))
message("  ", file.path(out_dir, "summary.md"))
