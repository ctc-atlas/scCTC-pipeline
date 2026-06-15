suppressPackageStartupMessages({
  library(yaml)
  library(jsonlite)
})

if (!exists("%||%")) `%||%` <- function(a, b) if (!is.null(a)) a else b
source("scripts/logger_utils.R")

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
default_out_root <- normalizePath(file.path(repo_root, "..", paste0(basename(repo_root), "-results")),
                                  winslash = "/", mustWork = FALSE)

is_relative_to <- function(path, parent) {
  norm_path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  norm_parent <- normalizePath(parent, winslash = "/", mustWork = FALSE)
  startsWith(norm_path, paste0(norm_parent, "/")) || identical(norm_path, norm_parent)
}

resolve_repo_path <- function(path_value, base_dir = repo_root) {
  if (is.null(path_value) || !nzchar(path_value)) return(NULL)
  expanded <- path.expand(path_value)
  if (!grepl("^/", expanded)) {
    expanded <- file.path(base_dir, expanded)
  }
  normalizePath(expanded, winslash = "/", mustWork = FALSE)
}

infer_platform <- function(platform_label) {
  label <- tolower(platform_label %||% "")
  if (grepl("dapu|droplet", label)) return("droplet")
  if (grepl("xingeyuan|singleron|microwell", label)) return("microwell")
  "unknown"
}

infer_tumor_type <- function(disease, spike_in = FALSE) {
  text <- tolower(disease %||% "")
  if (grepl("结直肠|colorectal|crc", text)) return("colorectal_cancer")
  if (grepl("乳腺|breast", text)) return("breast_cancer")
  if (grepl("sclc|小细胞", text)) return("small_cell_lung_cancer")
  if (grepl("肺|lung|a549", text)) return("non_small_cell_lung_cancer")
  if (grepl("肝|liver|hcc", text)) return("liver_cancer")
  if (grepl("胰|pancre", text)) return("pancreatic_cancer")
  if (isTRUE(spike_in)) return("breast_cancer")
  "unknown"
}

# Deep-merge ``child`` into ``parent``; child keys win on conflicts.
# Scalars and unnamed lists (YAML sequences) in child fully replace the
# parent value. Only named lists (YAML mappings) are recursed. Mirrors
# ``python/config_utils.py::_deep_merge`` so Python and R stay in lock-step.
deep_merge_cfg <- function(parent, child) {
  parent <- parent %||% list()
  child  <- child  %||% list()
  if (length(child) == 0) return(parent)
  out <- parent
  for (key in names(child)) {
    pv <- parent[[key]]
    cv <- child[[key]]
    if (is.list(pv) && is.list(cv) && !is.null(names(pv)) && !is.null(names(cv)) &&
        length(names(pv)) == length(pv) && length(names(cv)) == length(cv)) {
      out[[key]] <- deep_merge_cfg(pv, cv)
    } else {
      out[[key]] <- cv
    }
  }
  out
}

# Load a YAML config and resolve any ``extends:`` chain recursively.
# Accepts either a scalar path or a list of paths (later entries override
# earlier; current file overrides all parents). Paths are resolved
# relative to the file referencing them. Detects circular chains.
load_yaml_with_extends <- function(config_path, .seen = character()) {
  config_path <- normalizePath(config_path, winslash = "/", mustWork = FALSE)
  if (config_path %in% .seen) {
    stop(sprintf("Circular extends chain detected involving %s", config_path))
  }
  .seen <- c(.seen, config_path)

  raw <- read_yaml(config_path)
  extends <- raw$extends
  raw$extends <- NULL
  if (is.null(extends) || length(extends) == 0) return(raw)

  if (is.character(extends) && length(extends) == 1) extends <- as.list(extends)
  if (!is.list(extends) && !is.character(extends)) {
    stop(sprintf("'extends' in %s must be a string or list of strings", config_path))
  }

  merged <- list()
  for (parent_ref in extends) {
    parent_path <- resolve_repo_path(as.character(parent_ref), dirname(config_path))
    if (is.null(parent_path) || !file.exists(parent_path)) {
      stop(sprintf("Parent config referenced by extends in %s not found: %s",
                   config_path, parent_ref))
    }
    parent_cfg <- load_yaml_with_extends(parent_path, .seen)
    merged <- deep_merge_cfg(merged, parent_cfg)
  }
  deep_merge_cfg(merged, raw)
}

discover_samples_from_manifest <- function(cfg, config_path) {
  discovery_cfg <- cfg$sample_discovery %||% list()
  manifest_paths <- discovery_cfg$manifest_paths %||% c("configs/sample_manifest.csv", "configs/sample_manifest_raw.csv")
  config_base <- dirname(config_path)

  for (manifest_rel in manifest_paths) {
    manifest_path <- resolve_repo_path(manifest_rel, config_base)
    if (!file.exists(manifest_path)) next

    df <- tryCatch(read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE),
                   error = function(e) NULL)
    if (is.null(df) || !all(c("Sample_ID", "Raw_Matrix_Path") %in% colnames(df))) next

    discovered <- list()
    for (i in seq_len(nrow(df))) {
      sid <- trimws(df$Sample_ID[i] %||% "")
      raw_path <- trimws(df$Raw_Matrix_Path[i] %||% "")
      if (!nzchar(sid) || !nzchar(raw_path)) next

      is_patient <- tolower(trimws(df$Is_Patient[i] %||% "")) == "yes"
      is_spike <- tolower(trimws(df$Spiked_Cancer_Cell[i] %||% "")) == "yes"
      disease <- trimws(df$Disease[i] %||% if (is_patient) "Patient" else "Healthy Donor")

      discovered[[length(discovered) + 1]] <- list(
        id = sid,
        platform = infer_platform(df$Platform[i] %||% ""),
        matrix_dir = normalizePath(dirname(path.expand(raw_path)), winslash = "/", mustWork = FALSE),
        disease = disease,
        target_tumor_type = infer_tumor_type(disease, is_spike),
        patient_id = sprintf("%s_%s", if (is_patient) "PT" else "HD", sid),
        sample_source = sprintf("manifest:%s", manifest_path),
        sample_class = if (is_patient) "patient" else if (is_spike) "healthy_spike" else "healthy",
        spike_in = is_spike
      )
    }
    if (length(discovered) > 0) return(discovered)
  }

  list()
}

normalize_config <- function(cfg, config_path) {
  cfg <- cfg %||% list()
  config_path <- normalizePath(config_path, winslash = "/", mustWork = FALSE)
  cfg$config_path <- config_path
  cfg$repo_root <- repo_root

  # NOTE: R's %||% only short-circuits on NULL, not on "". Sys.getenv returns
  # "" when the var is unset, which would otherwise mask a real cfg$out_dir.
  # Mirror Python's truthy-`or` chain explicitly via nzchar guards.
  requested_out <- cfg$output$root_dir
  if (is.null(requested_out) || !nzchar(requested_out)) {
    requested_out <- Sys.getenv("SCRNA_ANA_OUT_DIR", unset = "")
  }
  if (!nzchar(requested_out)) {
    requested_out <- cfg$out_dir %||% ""
  }
  resolved_out <- resolve_repo_path(requested_out, dirname(config_path))
  if (is.null(resolved_out) || !nzchar(resolved_out)) resolved_out <- default_out_root

  runtime_notes <- cfg$runtime_notes %||% character()
  if (is_relative_to(resolved_out, repo_root)) {
    runtime_notes <- c(runtime_notes,
                       sprintf("Configured out_dir %s was inside the Git worktree; rerouted to %s.",
                               resolved_out, default_out_root))
    resolved_out <- default_out_root
  }

  cfg$out_dir <- resolved_out
  cfg$output <- cfg$output %||% list()
  cfg$output$root_dir <- resolved_out
  # Honor an explicitly-configured output.audit_dir instead of always defaulting to
  # <out_dir>/_strategy_audit. Mirrors python/config_utils.py::_normalize_out_dir (resolve +
  # in-worktree reroute) so R and Python agree on the audit path. The benchmark keeps its
  # cross-sample strategy audit under benchmark/_strategy_audit (docs/benchmark_panel.md §2.3);
  # previously this line clobbered that, so R wrote the classification audit to the wrong place
  # and the summarizer read a stale copy. Unset → default; in-worktree → rerouted out of the tree.
  requested_audit <- cfg$output$audit_dir
  if (!is.null(requested_audit) && nzchar(requested_audit)) {
    resolved_audit <- resolve_repo_path(requested_audit, dirname(config_path))
    if (is.null(resolved_audit) || !nzchar(resolved_audit)) {
      resolved_audit <- file.path(resolved_out, "_strategy_audit")
    } else if (is_relative_to(resolved_audit, repo_root)) {
      runtime_notes <- c(runtime_notes,
                         sprintf("Configured audit_dir %s was inside the Git worktree; rerouted to %s.",
                                 resolved_audit, file.path(resolved_out, "_strategy_audit")))
      resolved_audit <- file.path(resolved_out, "_strategy_audit")
    }
    cfg$output$audit_dir <- resolved_audit
  } else {
    cfg$output$audit_dir <- file.path(resolved_out, "_strategy_audit")
  }
  cfg$output$reports_dirname <- cfg$output$reports_dirname %||% "reports"
  cfg$output$processed_dirname <- cfg$output$processed_dirname %||% "processed"
  cfg$output$metrics_dirname <- cfg$output$metrics_dirname %||% "clinical_metrics"
  cfg$runtime_notes <- unique(runtime_notes)

  cfg$docs_contract <- cfg$docs_contract %||% list()
  cfg$docs_contract$strategy_docs <- cfg$docs_contract$strategy_docs %||%
    c("docs/rare_cell_strategy_v13.md",   # V13 current baseline (clean V12.8 terminal state)
      "docs/rare_cell_strategy_v12.md",   # V12 chronology (§6 historical narrative)
      "docs/pan_leukocyte_strategy_v4.md")
  cfg$docs_contract$require_sync <- cfg$docs_contract$require_sync %||% TRUE

  cfg$strategy_audit <- cfg$strategy_audit %||% list()
  cfg$strategy_audit$enabled <- cfg$strategy_audit$enabled %||% TRUE
  cfg$strategy_audit$change_id <- cfg$strategy_audit$change_id %||% "runtime_sync_20260416"
  cfg$strategy_audit$summary <- cfg$strategy_audit$summary %||%
    "Synchronize runtime config, sample discovery, external output routing, and strategy audit."
  cfg$strategy_audit$rationale <- cfg$strategy_audit$rationale %||%
    "Reduce docs/code drift and keep classification policy changes reviewable per sample."
  cfg$strategy_audit$theoretical_benefit <- cfg$strategy_audit$theoretical_benefit %||%
    "Improves reproducibility, avoids silent writes inside Git, and preserves FP/FN review context."
  cfg$strategy_audit$tests <- cfg$strategy_audit$tests %||% c("targeted unit tests", "sample-level dry run")
  cfg$strategy_audit$docs <- cfg$strategy_audit$docs %||% cfg$docs_contract$strategy_docs

  if (is.null(cfg$samples) || length(cfg$samples) == 0) {
    cfg$samples <- discover_samples_from_manifest(cfg, config_path)
  }
  if (is.null(cfg$samples) || length(cfg$samples) == 0) {
    stop("No samples configured and no discoverable manifest rows with matrix paths were found.")
  }

  cfg
}

write_strategy_audit <- function(sid, module_name, stage, details = list()) {
  if (!isTRUE(config$strategy_audit$enabled %||% TRUE)) return(invisible(NULL))

  audit_dir <- file.path(config$output$audit_dir, sid)
  dir.create(audit_dir, showWarnings = FALSE, recursive = TRUE)
  timestamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")

  record <- list(
    timestamp_utc = timestamp,
    sample_id = sid,
    module = module_name,
    stage = stage,
    change_id = config$strategy_audit$change_id,
    summary = config$strategy_audit$summary,
    rationale = config$strategy_audit$rationale,
    theoretical_benefit = config$strategy_audit$theoretical_benefit,
    tests = config$strategy_audit$tests,
    docs = config$strategy_audit$docs,
    details = details
  )

  json_path <- file.path(audit_dir, "strategy_change_audit.jsonl")
  cat(toJSON(record, auto_unbox = TRUE, null = "null"), "\n", file = json_path, append = TRUE)

  md_path <- file.path(audit_dir, "strategy_change_audit.md")
  lines <- c(
    sprintf("## %s | %s | %s", timestamp, module_name, stage),
    sprintf("- change_id: %s", config$strategy_audit$change_id),
    sprintf("- summary: %s", config$strategy_audit$summary),
    sprintf("- rationale: %s", config$strategy_audit$rationale),
    sprintf("- theoretical_benefit: %s", config$strategy_audit$theoretical_benefit),
    sprintf("- tests: %s", paste(config$strategy_audit$tests, collapse = ", ")),
    sprintf("- docs: %s", paste(config$strategy_audit$docs, collapse = ", "))
  )
  if (length(details) > 0) {
    for (nm in names(details)) {
      val <- details[[nm]]
      rendered <- if (is.list(val) || length(val) > 1) {
        toJSON(val, auto_unbox = TRUE, null = "null")
      } else {
        as.character(val)
      }
      lines <- c(lines, sprintf("- %s: %s", nm, rendered))
    }
  }
  cat(paste0(lines, collapse = "\n"), "\n\n", file = md_path, append = TRUE)
  invisible(record)
}

# SCRNA_CONFIG_PATH is the new preferred env var; V10_CONFIG_PATH remains as a
# backward-compatible alias for existing scripts/operators.
config_path <- Sys.getenv("SCRNA_CONFIG_PATH", "")
if (!nzchar(config_path)) config_path <- Sys.getenv("V10_CONFIG_PATH", "configs/run_config.yaml")
config <- normalize_config(load_yaml_with_extends(config_path), config_path)

init_sample <- function(sid, module_name) {
  sample_dir <- file.path(config$out_dir, sid)
  dir.create(sample_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(sample_dir, config$output$processed_dirname), showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(sample_dir, config$output$reports_dirname), showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(sample_dir, config$output$metrics_dirname), showWarnings = FALSE, recursive = TRUE)
  v10_log <- get_v10_logger(sid, module_name, sample_dir)
  list(sample_dir = sample_dir, v10_log = v10_log)
}
