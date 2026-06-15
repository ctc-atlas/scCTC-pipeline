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
        !is.null(names(base[[nm]])) && !is.null(names(override[[nm]]))) {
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
    if (!grepl("^/", base_path)) base_path <- file.path(dirname(path), base_path)
    cfg <- merge_lists(read_config(normalizePath(base_path)), cfg)
  }
  cfg
}

sample_role <- function(sid, disease) {
  disease <- disease %||% ""
  if (grepl("^(WBC|WBC_)", sid)) {
    if (grepl("spike|\\+", disease, ignore.case = TRUE)) return("WBC_spike")
    return("WBC_healthy")
  }
  if (grepl("^(CTC|RM)", sid)) return("patient_or_RM")
  "other"
}

read_gene_order <- function(path) {
  if (!file.exists(path)) return(data.table(gene = character(), chr = character()))
  unique(fread(path, header = FALSE, col.names = c("gene", "chr", "start", "end"))[, .(gene, chr)])
}

pseudo_prop <- function(mat) {
  sums <- Matrix::rowSums(mat)
  total <- sum(sums)
  if (!is.finite(total) || total <= 0) return(rep(NA_real_, length(sums)))
  as.numeric(sums / total)
}

top_chr_from_genes <- function(genes, gene_order) {
  if (length(genes) == 0 || nrow(gene_order) == 0) return(NA_character_)
  chr <- gene_order$chr[match(genes, gene_order$gene)]
  chr <- chr[!is.na(chr)]
  if (length(chr) == 0) return(NA_character_)
  names(sort(table(chr), decreasing = TRUE))[1]
}

read_infercnv_metadata <- function(path) {
  dt <- fread(path, header = FALSE)
  if (nrow(dt) == 0) return(dt)
  header <- as.character(unlist(dt[1]))
  if (any(header %in% c("Class", "PanLeuko_Class"))) {
    header[1] <- "cell"
    setnames(dt, make.unique(header, sep = "_"))
    dt <- dt[-1]
  } else {
    setnames(dt, names(dt)[1], "cell")
  }
  dt
}

cli <- parse_args(commandArgs(trailingOnly = TRUE))
cfg_path <- normalizePath(cli$config %||% Sys.getenv("SCRNA_CONFIG_PATH", "configs/run_config_all_samples_20260505.yaml"))
cfg <- read_config(cfg_path)
timestamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
out_dir <- cli$out_dir %||% file.path(cfg$out_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "_diagnostics", paste0("pooled_ref_mismatch_", timestamp))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pooled_path <- cfg$thresholds$infercnv$pooled_wbc_ref_path
if (is.null(pooled_path) || !file.exists(pooled_path)) {
  stop("thresholds.infercnv.pooled_wbc_ref_path is missing or not found")
}
pooled_annot_path <- file.path(dirname(pooled_path), "pooled_wbc_annot.csv")
if (!file.exists(pooled_annot_path)) stop("pooled_wbc_annot.csv not found beside pooled_wbc_counts.rds")

message("[pooled-ref-mismatch] loading pooled reference: ", pooled_path)
pooled_counts <- readRDS(pooled_path)
pooled_counts <- mask_cnv_noisy_genes(pooled_counts, label = "pooled ref mismatch diagnostic")
pooled_annot <- fread(pooled_annot_path)
gene_order <- read_gene_order("references/gencode_v19_gene_pos.txt")

pooled_profiles <- list()
for (grp in sort(unique(pooled_annot$group))) {
  cells <- intersect(pooled_annot$barcode[pooled_annot$group == grp], colnames(pooled_counts))
  if (length(cells) < 10) next
  pooled_profiles[[grp]] <- pseudo_prop(pooled_counts[, cells, drop = FALSE])
}
names(pooled_profiles) <- names(pooled_profiles)
pooled_genes <- rownames(pooled_counts)
rm(pooled_counts); gc(verbose = FALSE)

samples <- cfg$samples
if (!is.null(cli$samples)) {
  keep <- strsplit(cli$samples, ",")[[1]]
  samples <- Filter(function(s) s$id %in% keep, samples)
}

base_out <- cfg$out_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
rows <- list()

for (s in samples) {
  sid <- s$id
  sample_dir <- file.path(base_out, sid)
  sobj_path <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  meta_path <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))
  if (!file.exists(sobj_path) || !file.exists(meta_path)) next

  message("[pooled-ref-mismatch] ", sid)
  sobj <- tryCatch(readRDS(sobj_path), error = function(e) NULL)
  if (is.null(sobj)) next
  counts <- GetAssayData(sobj, assay = "RNA", layer = "counts")
  counts <- mask_cnv_noisy_genes(counts, label = paste0(sid, " counts"))
  smeta <- as.data.table(sobj@meta.data, keep.rownames = "cell")
  rmeta <- read_infercnv_metadata(meta_path)
  class_col <- intersect(c("Class", "PanLeuko_Class", "class"), names(rmeta))[1]
  if (is.na(class_col)) {
    warning("No Class/PanLeuko_Class column in ", meta_path)
    next
  }
  rmeta_sub <- rmeta[, .(cell = get("cell"), Class = get(class_col))]
  md <- merge(rmeta_sub, smeta, by = "cell", all.x = TRUE)
  if (!"Class" %in% names(md) && "Class.x" %in% names(md)) setnames(md, "Class.x", "Class")
  rm(sobj, smeta, rmeta); gc(verbose = FALSE)

  common_genes <- intersect(rownames(counts), pooled_genes)
  if (length(common_genes) < 1000) next
  gene_idx_pooled <- match(common_genes, pooled_genes)

  doublet_ok <- if ("Doublet_Score" %in% names(md)) is.na(md$Doublet_Score) | md$Doublet_Score <= 0.25 else rep(TRUE, nrow(md))
  cnv_ok <- if ("CNV_Z_Score" %in% names(md)) is.na(md$CNV_Z_Score) | md$CNV_Z_Score < 0.5 else rep(TRUE, nrow(md))
  clean_ref <- md[grepl("^Ref_", Class) & doublet_ok & cnv_ok]

  for (grp in sort(intersect(unique(clean_ref$Class), names(pooled_profiles)))) {
    cells <- intersect(clean_ref$cell[clean_ref$Class == grp], colnames(counts))
    if (length(cells) < 10) next
    sample_profile <- pseudo_prop(counts[common_genes, cells, drop = FALSE])
    pooled_profile <- pooled_profiles[[grp]][gene_idx_pooled]
    ok <- is.finite(sample_profile) & is.finite(pooled_profile) & sample_profile > 0 & pooled_profile > 0
    if (sum(ok) < 1000) next
    log_fc <- log2((sample_profile[ok] + 1e-8) / (pooled_profile[ok] + 1e-8))
    names(log_fc) <- common_genes[ok]
    top_genes <- names(sort(abs(log_fc), decreasing = TRUE))[seq_len(min(20, length(log_fc)))]
    rows[[length(rows) + 1L]] <- data.table(
      sid = sid,
      role = sample_role(sid, s$disease %||% ""),
      platform = s$platform %||% "",
      disease = s$disease %||% "",
      group = grp,
      sample_cells = length(cells),
      shared_genes = sum(ok),
      spearman_cor = suppressWarnings(cor(sample_profile[ok], pooled_profile[ok], method = "spearman")),
      pearson_cor = suppressWarnings(cor(log2(sample_profile[ok] + 1e-8), log2(pooled_profile[ok] + 1e-8))),
      median_abs_log2fc = median(abs(log_fc), na.rm = TRUE),
      p95_abs_log2fc = as.numeric(quantile(abs(log_fc), 0.95, na.rm = TRUE, names = FALSE)),
      top_chr = top_chr_from_genes(top_genes, gene_order),
      top_genes = paste(top_genes, collapse = ";")
    )
  }
}

summary <- rbindlist(rows, fill = TRUE)
fwrite(summary, file.path(out_dir, "pooled_ref_mismatch_summary.csv"))

role_summary <- if (nrow(summary) > 0) {
  summary[, .(
    comparisons = .N,
    median_spearman = median(spearman_cor, na.rm = TRUE),
    median_abs_log2fc = median(median_abs_log2fc, na.rm = TRUE),
    high_mismatch_n = sum(median_abs_log2fc >= 1 | spearman_cor < 0.6, na.rm = TRUE)
  ), by = .(role, group)][order(role, group)]
} else {
  data.table()
}
fwrite(role_summary, file.path(out_dir, "pooled_ref_mismatch_role_summary.csv"))

md <- c(
  "# Pooled WBC Reference Mismatch Diagnostic",
  "",
  sprintf("- Config: `%s`", cfg_path),
  sprintf("- Pooled ref: `%s`", pooled_path),
  sprintf("- Generated: `%s`", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "## Role Summary",
  "",
  paste(capture.output(print(role_summary)), collapse = "\n"),
  "",
  "## Files",
  "",
  "- `pooled_ref_mismatch_summary.csv`: per-sample, per-reference-group pseudo-bulk comparison.",
  "- `pooled_ref_mismatch_role_summary.csv`: role and group aggregate.",
  ""
)
writeLines(md, file.path(out_dir, "summary.md"))

message("[pooled-ref-mismatch] wrote: ", out_dir)
