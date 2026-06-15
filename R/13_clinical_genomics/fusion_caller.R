#!/usr/bin/env Rscript
# R/13_clinical_genomics/fusion_caller.R
# Phase 2 (EXPERIMENTAL): Per-sample fusion candidate caller
#
# Status: EXPERIMENTAL — validation N=1 (only CTC-20260101-1 CD74-ROS1
# confirmed real positive). Production use requires reader to treat output
# as a screening signal pending wider validation (see lessons §0.11).
#
# Workflow:
#   1. Locate the sample's Chimeric.out.junction file (writes are typically at
#      /path/to/scRNA-results/_chimeric_audit/<SID>/<SID>.Chimeric.out.junction).
#      If absent, this caller emits all panel fusions as "NOT_AVAILABLE" and
#      sets `chimeric_data_present=FALSE` in the output.
#   2. Call scripts/clinical_genomics/chimeric_scan_panel.py:
#        - cluster reads by 10bp breakpoint bin per fusion partner pair
#        - apply healthy-WBC blacklist filter (configs/clinical_panels/
#          healthy_wbc_fusion_blacklist.tsv)
#        - apply low-complexity filter (homopolymer >=8 bp at either bp)
#   3. Apply call logic:
#        DETECTED:        passes_filter == 1 (cluster >=3, not blacklisted,
#                          not low-complexity) — flagged EXPERIMENTAL
#        NOT_DETECTED:    junction file present, no candidate passed
#        NOT_AVAILABLE:   chimeric junction file missing
#   4. Write per-sample fusion calls CSV.
#
# Inputs:
#   --sample-id           Sample ID
#   --panel               Resolved panel YAML (with fusions section)
#   --blacklist           Healthy-WBC fusion blacklist TSV
#   --out-dir             Output directory
#   --timestamp           YYYYMMDD_HHMMSS (defaults to now)
#   --chimeric-junction   Explicit junction file path
#                         (default: search /path/to/scRNA-results/_chimeric_audit/<SID>/)
#   --starsolo-bam        STARsolo BAM with CB tags (for per-cell analysis on DETECTED)
#                         (default: /path/to/starsolo_output/output/<SID>/<SID>.Aligned.sortedByCoord.out.bam)
#   --malig-csv           Malignancy tier CSV (optional)
#                         (default: /path/to/scRNA-results/<SID>/processed/<SID>_final_malignant_barcodes.csv)
#   --panel-yaml          Raw panel YAML (with partner_A/partner_B regions, for per-cell helper)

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

args <- parse_args(commandArgs(trailingOnly = TRUE))
sid <- args[["sample-id"]] %||% stop("--sample-id required")
panel <- args[["panel"]] %||% stop("--panel required")
blacklist <- args[["blacklist"]] %||% stop("--blacklist required")
out_dir <- args[["out-dir"]] %||% stop("--out-dir required")
timestamp <- args[["timestamp"]] %||% format(Sys.time(), "%Y%m%d_%H%M%S")
chimeric_arg <- args[["chimeric-junction"]]
starsolo_bam_arg <- args[["starsolo-bam"]]
malig_csv_arg <- args[["malig-csv"]]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Locate chimeric junction file ────────────────────────────────────────
default_chim_path <- file.path(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_chimeric_audit"), sid,
                                paste0(sid, ".Chimeric.out.junction"))
chim_path <- chimeric_arg %||% default_chim_path

# Also tolerate the legacy /data2 symlink path
if (!file.exists(chim_path)) {
  legacy <- file.path(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_chimeric_audit"), sid,
                       paste0(sid, ".Chimeric.out.junction"))
  if (file.exists(legacy)) chim_path <- legacy
}

chimeric_present <- file.exists(chim_path) && file.size(chim_path) > 1000

# ── Output paths ─────────────────────────────────────────────────────────
scan_tsv  <- file.path(out_dir, paste0(sid, "_clinical_fusion_scan.tsv"))
calls_csv <- file.path(out_dir, paste0(sid, "_clinical_fusion_calls_",
                                        timestamp, ".csv"))

# ── Panel: pre-build list of all fusion names for empty-fallback ────────
panel_yaml <- yaml::read_yaml(panel)
panel_fusions <- vapply(panel_yaml$fusions, function(fu) fu$name, character(1))

if (!chimeric_present) {
  cat(sprintf("[%s] [fusion] WARNING: chimeric junction file not found (%s) — emitting NOT_AVAILABLE for all panel fusions\n",
              sid, chim_path))
  out_dt <- data.table(
    sample_id = sid,
    fusion_name = panel_fusions,
    indication = vapply(panel_yaml$fusions, function(fu) fu$indication %||% "", character(1)),
    chrom_A = "-", pos_A = 0L, chrom_B = "-", pos_B = 0L,
    n_reads = 0L, n_molecules = NA_integer_,
    in_blacklist = 0L, low_complexity = 0L, in_repeat = NA_integer_,
    passes_filter = 0L,
    top_breakpoint = "-",
    chimeric_data_present = FALSE,
    call_code = "NOT_AVAILABLE",
    call_display = "Chimeric data 缺失 — 需先跑 scripts/ops/run_chimeric_per_sample.sh"
  )
  fwrite(out_dt, calls_csv)
  cat(sprintf("Fusion calls (NOT_AVAILABLE) written: %s\n", calls_csv))
  quit(status = 0)
}

# ── Resolve STARsolo BAM (used by scanner for UMI dedup AND by per-cell helper) ─
repo_root <- Sys.getenv("SCRNA_REPO_ROOT", normalizePath(".", mustWork = FALSE))
helper <- file.path(repo_root, "scripts", "clinical_genomics", "chimeric_scan_panel.py")
python_bin <- path.expand(Sys.getenv("SCRNA_PYTHON", "~/miniconda3/envs/sc_env/bin/python3"))
starsolo_bam <- starsolo_bam_arg %||% file.path(
  paste0(Sys.getenv("STARSOLO_OUT_DIR", "/path/to/starsolo_output"), "/output"), sid, paste0(sid, ".Aligned.sortedByCoord.out.bam"))
if (!file.exists(starsolo_bam)) {
  starsolo_bam <- file.path(paste0(Sys.getenv("STARSOLO_OUT_DIR", "/path/to/starsolo_output"), "/output"), sid,
                            paste0(sid, ".Aligned.sortedByCoord.out.bam"))
}
# UMI dedup is OFF when BAM unavailable — scanner falls back to legacy
# read-count threshold and writes n_molecules="". Log so it's not silent.
if (!file.exists(starsolo_bam)) {
  cat(sprintf("[%s] [fusion] WARN: STARsolo BAM not found — UMI dedup disabled, falling back to raw read-count threshold (%s)\n",
              sid, starsolo_bam))
}

# ── Resolve RepeatMasker BED (§3.3 interspersed-repeat pre-filter) ──────
# Built by scripts/ops/build_repeats_bed.sh from UCSC's RepeatMasker track.
# Filter is OFF when the BED is missing — scanner writes empty in_repeat
# and the gate doesn't apply (legacy behavior preserved).
repeats_bed_arg <- args[["repeats-bed"]]
repeats_bed <- repeats_bed_arg %||% "/path/to/references/repeats/hg38_rmsk_interspersed.bed.gz"
if (!file.exists(repeats_bed)) {
  cat(sprintf("[%s] [fusion] WARN: RepeatMasker BED not found — interspersed-repeat filter disabled (%s)\n",
              sid, repeats_bed))
}

# ── Run Python scanner ───────────────────────────────────────────────────
helper_args <- c(helper,
                 "--junction", chim_path,
                 "--panel", panel,
                 "--blacklist", blacklist,
                 "--out", scan_tsv)
if (file.exists(starsolo_bam)) {
  helper_args <- c(helper_args, "--starsolo-bam", starsolo_bam)
}
if (file.exists(repeats_bed)) {
  helper_args <- c(helper_args, "--repeats-bed", repeats_bed)
}
cat(sprintf("[%s] [fusion] scanning %s ...\n", sid, basename(chim_path)))
rc <- system2(python_bin, helper_args, stdout = "", stderr = "")
if (rc != 0) stop("chimeric_scan_panel.py failed (rc=", rc, ")")

# ── Apply call logic + write CSV ────────────────────────────────────────
scan_dt <- fread(scan_tsv)
scan_dt[, call_code := fcase(
  passes_filter == 1L, "DETECTED",
  default = "NOT_DETECTED"
)]
scan_dt[, call_display := fcase(
  call_code == "DETECTED",
  sprintf("检出 (Experimental, N=1 validation)"),
  in_blacklist == 1L, "Healthy-control 黑名单过滤",
  # §3.3 interspersed-repeat filter: breakpoint sits in Alu/L1/LTR/DNA region
  # → classic repeat-mediated chimeric misalignment artifact.
  !is.na(in_repeat) & in_repeat == 1L,
  "断点落在 interspersed repeat 区域 (Alu/L1/LTR/DNA, RepeatMasker)",
  low_complexity == 1L, "低复杂度 (polyA/polyT/repeat) 过滤",
  # Scanner did UMI dedup (n_molecules present, BAM was available) and the
  # molecule count was below threshold despite raw reads being above it —
  # this is the §3.1 artifact path: PCR-amplified single molecule.
  !is.na(n_molecules) & n_reads >= 3 & n_molecules < 3,
  sprintf("Reads 通过 (%d) 但 UMI 去重后 molecules <3 — 可能 PCR 重复 artifact", n_reads),
  n_reads > 0 & n_reads < 3, "Reads 数低于阈值 (<3)",
  n_reads == 0, "未检出",
  default = "未检出"
)]
scan_dt[, sample_id := sid]
scan_dt[, chimeric_data_present := TRUE]

# ── Per-cell analysis (only for DETECTED fusions) ──────────────────────
# Initialize per-cell columns (defaults for non-DETECTED rows)
scan_dt[, n_fusion_cells := 0L]
scan_dt[, n_confcnv_total := NA_integer_]
scan_dt[, n_confcnv_with_fusion := 0L]
scan_dt[, n_malig_other_with_fusion := 0L]
scan_dt[, n_outside_with_fusion := 0L]
scan_dt[, per_cell_csv := ""]

detected_rows <- which(scan_dt$call_code == "DETECTED")
if (length(detected_rows) > 0) {
  # Resolve helper paths
  per_cell_helper <- file.path(repo_root, "scripts", "clinical_genomics", "fusion_per_cell.py")
  if (!file.exists(per_cell_helper)) {
    per_cell_helper <- "scripts/clinical_genomics/fusion_per_cell.py"
  }
  # starsolo_bam already resolved above (used by the scanner's UMI dedup too).
  # Resolve malig CSV
  malig_csv <- malig_csv_arg %||% file.path(
    Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), sid, "processed",
    paste0(sid, "_final_malignant_barcodes.csv"))

  # Need raw panel YAML to get partner_A/B regions
  panel_yaml <- yaml::read_yaml(panel)
  fusion_regions <- list()
  for (fu in panel_yaml$fusions) {
    fusion_regions[[fu$name]] <- list(
      A = c(fu$partner_A$chrom, fu$partner_A$start, fu$partner_A$end),
      B = c(fu$partner_B$chrom, fu$partner_B$start, fu$partner_B$end))
  }

  for (i in detected_rows) {
    r <- scan_dt[i]
    fname <- r$fusion_name
    regs <- fusion_regions[[fname]]
    if (is.null(regs)) next
    per_cell_tsv <- file.path(out_dir, paste0(sid, "_clinical_fusion_per_cell_",
                                               fname, "_", timestamp, ".tsv"))
    if (!file.exists(starsolo_bam)) {
      cat(sprintf("[%s/%s] WARN: STARsolo BAM missing (%s) — per-cell unavailable\n",
                  sid, fname, starsolo_bam))
      scan_dt[i, per_cell_csv := "[BAM_MISSING]"]
      next
    }
    cat(sprintf("[%s/%s] per-cell analysis ...\n", sid, fname))
    rc <- system2(python_bin,
                  c(per_cell_helper,
                    "--sample-id", sid,
                    "--chimeric", chim_path,
                    "--starsolo-bam", starsolo_bam,
                    "--malig-csv", if (file.exists(malig_csv)) malig_csv else "",
                    "--fusion-name", fname,
                    "--chrom-A", regs$A[1], "--start-A", regs$A[2], "--end-A", regs$A[3],
                    "--chrom-B", regs$B[1], "--start-B", regs$B[2], "--end-B", regs$B[3],
                    "--out", per_cell_tsv),
                  stdout = "", stderr = "")
    if (rc != 0 || !file.exists(per_cell_tsv)) {
      # Per-cell helper failed (samtools error, missing index, etc).
      # Surface as "unavailable", NOT as zero cells — silent zero would
      # suppress the page-3 stanza on exactly the samples that need it.
      cat(sprintf("[%s/%s] per-cell helper FAILED rc=%d — marking unavailable\n",
                  sid, fname, rc))
      scan_dt[i, per_cell_csv := "[FAILED]"]
      next
    }
    pc <- fread(per_cell_tsv)
    n_fc       <- nrow(pc)
    n_confcnv  <- sum(pc$malignancy_tier == "ConfCNV")
    n_other    <- sum(pc$malignancy_tier == "malig_other")
    n_outside  <- sum(pc$malignancy_tier %in% c("outside", "unknown"))
    # Total ConfCNV cell count for fraction denominator
    # NOTE: local variable name must differ from data.table column name to avoid
    # the data.table column-shadow gotcha (RHS would refer to the column not the local).
    n_confcnv_total_local <- NA_integer_
    if (file.exists(malig_csv)) {
      malig_dt <- tryCatch(fread(malig_csv), error = function(e) NULL)
      if (!is.null(malig_dt) && "CNV_Evidence_Class" %in% names(malig_dt)) {
        n_confcnv_total_local <- sum(malig_dt$CNV_Evidence_Class == "Confident_CNV")
      }
    }
    scan_dt[i, n_fusion_cells := n_fc]
    scan_dt[i, n_confcnv_total := n_confcnv_total_local]
    scan_dt[i, n_confcnv_with_fusion := n_confcnv]
    scan_dt[i, n_malig_other_with_fusion := n_other]
    scan_dt[i, n_outside_with_fusion := n_outside]
    scan_dt[i, per_cell_csv := basename(per_cell_tsv)]
    cat(sprintf("  → %d fusion+ cells | ConfCNV: %d/%s | malig_other: %d | outside: %d\n",
                n_fc,
                n_confcnv,
                if (is.na(n_confcnv_total_local)) "?" else as.character(n_confcnv_total_local),
                n_other, n_outside))
  }
}

setcolorder(scan_dt, c("sample_id", "fusion_name", "indication",
                       "chrom_A", "pos_A", "chrom_B", "pos_B",
                       "n_reads", "n_molecules", "in_blacklist", "low_complexity",
                       "in_repeat", "passes_filter", "top_breakpoint",
                       "n_fusion_cells", "n_confcnv_total",
                       "n_confcnv_with_fusion", "n_malig_other_with_fusion",
                       "n_outside_with_fusion", "per_cell_csv",
                       "chimeric_data_present",
                       "call_code", "call_display"))
fwrite(scan_dt, calls_csv)

# ── Summary ─────────────────────────────────────────────────────────────
n_detected <- scan_dt[call_code == "DETECTED", .N]
cat(sprintf("\n[%s] Fusion panel summary:\n", sid))
cat(sprintf("  Panel size:           %d fusions\n", nrow(scan_dt)))
cat(sprintf("  Candidates with reads:%d\n", scan_dt[n_reads > 0, .N]))
cat(sprintf("  Blacklist-filtered:   %d\n", scan_dt[in_blacklist == 1L, .N]))
cat(sprintf("  Low-complexity:       %d\n", scan_dt[low_complexity == 1L, .N]))
n_repeat_suppressed <- scan_dt[!is.na(in_repeat) & in_repeat == 1L
                               & in_blacklist == 0L & low_complexity == 0L, .N]
if (n_repeat_suppressed > 0) {
  cat(sprintf("  Repeat-suppressed (in_repeat=1, Alu/L1/LTR/DNA): %d\n", n_repeat_suppressed))
}
n_umi_suppressed <- scan_dt[!is.na(n_molecules) & n_reads >= 3 & n_molecules < 3
                            & in_blacklist == 0L & low_complexity == 0L
                            & (is.na(in_repeat) | in_repeat == 0L), .N]
if (n_umi_suppressed > 0) {
  cat(sprintf("  UMI-suppressed (n_reads>=3 but n_molecules<3): %d\n", n_umi_suppressed))
}
cat(sprintf("  DETECTED (Experimental): %d\n", n_detected))

if (n_detected > 0) {
  cat("\nDETECTED fusions:\n")
  print(scan_dt[call_code == "DETECTED",
                .(fusion_name, indication, n_reads, n_molecules, top_breakpoint)],
        row.names = FALSE)
}
cat(sprintf("\nResults written to:\n  %s\n  %s\n", scan_tsv, calls_csv))
