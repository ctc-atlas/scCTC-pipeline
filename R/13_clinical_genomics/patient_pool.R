#!/usr/bin/env Rscript
# R/13_clinical_genomics/patient_pool.R
# Phase 1: Patient-level mutation panel pooling (mixed-platform aware)
#
# Aggregates per-position counts across all samples from one patient (same
# patient_id), then applies the same call logic on pooled data. Platform
# visibility guard (advisor #7): if a position is invisible on a sample's
# platform (visibility < 30%), that sample's reads at that position are
# treated as untrustworthy and EXCLUDED from pool. This prevents
# mixed-platform pools from getting noisy reads from platforms that
# can't see the position.
#
# Inputs:
#   --patient-id   Patient ID (e.g., PT_RM260417)
#   --samples-csv  CSV with columns: sample_id, bam_path, platform
#   --panel        Resolved panel YAML
#   --out-dir      Output directory
#
# Outputs:
#   <PT>_clinical_mutation_pool.csv  Pooled call table
#   <PT>_per_sample_inputs.csv       Per-sample summary used in pool

suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || (is.atomic(x) && is.na(x))) y else x

parse_args <- function(args) {
  out <- list(); i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (startsWith(key, "--")) {
      name <- sub("^--", "", key); val <- TRUE
      if (i + 1L <= length(args) && !startsWith(args[[i + 1L]], "--")) {
        val <- args[[i + 1L]]; i <- i + 1L
      }
      out[[name]] <- val
    }
    i <- i + 1L
  }
  out
}

poisson_p_at_least <- function(n_alt, n_total, p_err = 0.01) {
  if (n_total == 0 || n_alt == 0) return(NA_real_)
  1 - ppois(n_alt - 1, n_total * p_err)
}

apply_call_logic <- function(dt, min_n_base = 5L, min_visibility = 0.30,
                              min_n_alt_q30 = 3L, min_maf = 0.05,
                              max_pval = 1e-3, p_err = 0.01) {
  dt[, maf := ifelse(n_base > 0, n_alt / n_base, NA_real_)]
  dt[, p_value := mapply(poisson_p_at_least, n_alt, n_base, MoreArgs = list(p_err = p_err))]
  dt[, call_code := fcase(
    n_base < min_n_base,                                            "INSUFFICIENT_COV",
    visibility < min_visibility,                                     "POSITION_INVISIBLE",
    n_alt_q30 >= min_n_alt_q30 & maf > min_maf & p_value < max_pval, "DETECTED",
    default = "WILD_TYPE"
  )]
  dt[, call_display := fcase(
    call_code == "DETECTED",          "Detected",
    call_code == "WILD_TYPE",         "Wild-type",
    call_code == "INSUFFICIENT_COV",  "Insufficient coverage",
    call_code == "POSITION_INVISIBLE","Not testable on this platform",
    default = "Unknown"
  )]
  dt[]
}

# ── Main ─────────────────────────────────────────────────────────────────

args <- parse_args(commandArgs(trailingOnly = TRUE))
patient_id <- args[["patient-id"]] %||% stop("--patient-id required")
samples_csv <- args[["samples-csv"]] %||% stop("--samples-csv required")
panel <- args[["panel"]] %||% stop("--panel required")
out_dir <- args[["out-dir"]] %||% stop("--out-dir required")
min_per_sample_visibility <- as.numeric(args[["min-per-sample-visibility"]] %||% "0.30")
timestamp <- args[["timestamp"]] %||% format(Sys.time(), "%Y%m%d_%H%M%S")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
repo_root <- Sys.getenv("SCRNA_REPO_ROOT", normalizePath(".", mustWork = FALSE))
helper <- file.path(repo_root, "scripts", "clinical_genomics", "bam_scan_panel.py")
python_bin <- path.expand(Sys.getenv("SCRNA_PYTHON", "~/miniconda3/envs/sc_env/bin/python3"))

samples <- fread(samples_csv)
stopifnot(all(c("sample_id","bam_path","platform") %in% names(samples)))

cat(sprintf("[%s] Pooling %d samples across %d platforms\n",
            patient_id, nrow(samples), uniqueN(samples$platform)))

# Scan each sample (cache by reusing existing TSV if present)
per_sample_dts <- list()
for (i in seq_len(nrow(samples))) {
  sid <- samples$sample_id[i]
  bam <- samples$bam_path[i]
  plat <- samples$platform[i]
  scan_tsv <- file.path(out_dir, paste0(sid, "_clinical_mutation_panel.tsv"))
  if (!file.exists(scan_tsv) || file.size(scan_tsv) < 100) {
    cat(sprintf("  [%s/%s] scanning BAM (%s)\n", sid, plat, basename(bam)))
    rc <- system2(python_bin, c(helper, "--bam", bam, "--panel", panel, "--out", scan_tsv),
                  stdout = "", stderr = "")
    if (rc != 0) stop("bam_scan_panel.py failed for ", sid)
  } else {
    cat(sprintf("  [%s/%s] reusing cached TSV\n", sid, plat))
  }
  dt <- fread(scan_tsv)
  dt[, sample_id := sid]
  dt[, platform := plat]
  per_sample_dts[[sid]] <- dt
}

all_dt <- rbindlist(per_sample_dts)

# Per-sample visibility (sample's own count)
all_dt[, sample_visibility := ifelse(n_total_at_pos > 0, n_base / n_total_at_pos, 0)]

# Pool: for each position, sum reads from samples with sample_visibility >= threshold
# (advisor #7: don't pool reads from platforms where position is invisible)
pool_keys <- c("gene","name","chrom","pos","ref","alt","exon","indication","notes")
pooled <- all_dt[sample_visibility >= min_per_sample_visibility,
  .(n_total_at_pos = sum(n_total_at_pos),
    n_base = sum(n_base),
    n_intron_skip = sum(n_intron_skip),
    n_indel = sum(n_indel),
    n_ref = sum(n_ref),
    n_alt = sum(n_alt),
    n_other = sum(n_other),
    n_alt_q30 = sum(n_alt_q30),
    uniq_cb_total = sum(uniq_cb_total),
    uniq_cb_alt = sum(uniq_cb_alt),
    n_samples_pooled = .N,
    samples_pooled = paste(sort(unique(sample_id)), collapse = ";"),
    platforms_pooled = paste(sort(unique(platform)), collapse = ";")
  ), by = pool_keys]

# Also keep rows where NO sample had sufficient visibility (mark as untestable)
all_visibility <- all_dt[, .(max_vis = max(sample_visibility),
                              n_samples_tested = .N),
                          by = pool_keys]
untestable <- all_visibility[max_vis < min_per_sample_visibility]
if (nrow(untestable) > 0) {
  for (i in seq_len(nrow(untestable))) {
    key_row <- untestable[i]
    pooled <- rbind(pooled,
      data.table(
        gene = key_row$gene, name = key_row$name, chrom = key_row$chrom,
        pos = key_row$pos, ref = key_row$ref, alt = key_row$alt,
        exon = key_row$exon, indication = key_row$indication, notes = key_row$notes,
        n_total_at_pos = 0L, n_base = 0L, n_intron_skip = 0L, n_indel = 0L,
        n_ref = 0L, n_alt = 0L, n_other = 0L, n_alt_q30 = 0L,
        uniq_cb_total = 0L, uniq_cb_alt = 0L,
        n_samples_pooled = 0L, samples_pooled = "",
        platforms_pooled = ""
      ), fill = TRUE)
  }
}

# Pool visibility = n_base / n_total_at_pos
pooled[, visibility := ifelse(n_total_at_pos > 0, n_base / n_total_at_pos, 0)]
pooled <- apply_call_logic(pooled)
pooled[, patient_id := patient_id]

setcolorder(pooled, c("patient_id", "gene","name","chrom","pos","ref","alt",
                       "indication","notes",
                       "n_samples_pooled","samples_pooled","platforms_pooled",
                       "n_base","n_intron_skip","n_indel",
                       "n_ref","n_alt","n_alt_q30","n_other",
                       "visibility","maf","p_value",
                       "call_code","call_display",
                       "uniq_cb_total","uniq_cb_alt","exon","n_total_at_pos"))

out_csv <- file.path(out_dir, paste0(patient_id, "_clinical_mutation_pool_", timestamp, ".csv"))
fwrite(pooled, out_csv)

# Also write per-sample input summary
sample_summary <- all_dt[, .(n_positions = .N,
                              positions_visible = sum(sample_visibility >= min_per_sample_visibility),
                              positions_with_alt = sum(n_alt > 0)),
                          by = .(sample_id, platform)]
fwrite(sample_summary, file.path(out_dir, paste0(patient_id, "_per_sample_inputs_", timestamp, ".csv")))

# Summary
n_detected <- pooled[call_code == "DETECTED", .N]
n_wt <- pooled[call_code == "WILD_TYPE", .N]
n_invisible <- pooled[call_code == "POSITION_INVISIBLE", .N]
n_insufficient <- pooled[call_code == "INSUFFICIENT_COV", .N]

cat(sprintf("\n[%s] POOLED summary:\n", patient_id))
cat(sprintf("  DETECTED            : %d\n", n_detected))
cat(sprintf("  WILD_TYPE           : %d\n", n_wt))
cat(sprintf("  POSITION_INVISIBLE  : %d\n", n_invisible))
cat(sprintf("  INSUFFICIENT_COV    : %d\n", n_insufficient))

if (n_detected > 0) {
  cat("\nDETECTED mutations (pooled):\n")
  print(pooled[call_code == "DETECTED",
               .(gene, name, chrom, pos, ref, alt, n_samples_pooled, n_base, n_alt, n_alt_q30, maf, p_value)],
        row.names = FALSE)
}

cat(sprintf("\nWrote:\n  %s\n  %s\n", out_csv,
            file.path(out_dir, paste0(patient_id, "_per_sample_inputs_", timestamp, ".csv"))))
