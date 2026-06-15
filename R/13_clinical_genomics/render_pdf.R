#!/usr/bin/env Rscript
# R/13_clinical_genomics/render_pdf.R
# Phase 1: Clinical genomics PDF rendering — thin Rscript wrapper.
#
# 镜像 R/08_clinical_report.R 的结构：本文件解析参数 + 加载 CSV，然后委托
# R/report/clinical_genomics_pdf/build.R 的 build_clinical_genomics_pdf() 渲染。
# 所有 page 渲染逻辑、共享 helper、临床注释 lookup 都在 R/report/clinical_genomics_pdf/ 下。
#
# 输入（任选其一）:
#   --calls-csv     Per-sample mutation calls CSV (from mutation_panel.R)
#   --pool-csv      Patient-level pooled mutation calls CSV (from patient_pool.R)
#
# 可选 fusion 输入（Phase 2 EXPERIMENTAL，N=1）:
#   --fusion-csv    Per-sample / patient-pool fusion calls CSV (from fusion_caller.R
#                   or future fusion_pool.R). 若未提供，fusion 页 show 占位说明。
#
# 其他参数:
#   --out-dir       Output directory（filename auto-built with timestamp）
#   --title         Display title（sample ID 或 patient ID）
#   --subtitle      Optional 副标题
#   --timestamp     Optional YYYYMMDD_HHMMSS（缺省 = now）

suppressPackageStartupMessages({
  library(data.table)
  library(showtext)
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
csv_path  <- args[["calls-csv"]] %||% args[["pool-csv"]] %||%
              stop("--calls-csv or --pool-csv required")
out_dir   <- args[["out-dir"]] %||% stop("--out-dir required")
title     <- args[["title"]] %||% basename(csv_path)
subtitle  <- args[["subtitle"]] %||% ""
timestamp <- args[["timestamp"]] %||% format(Sys.time(), "%Y%m%d_%H%M%S")
is_pool   <- !is.null(args[["pool-csv"]])

# 中文字体注册（与 R/08_clinical_report.R 一致）
font_dir <- file.path(Sys.getenv("SCRNA_REPO_ROOT", normalizePath(".", mustWork = FALSE)),
                      "assets", "fonts")
base_family <- ""
if (file.exists(file.path(font_dir, "NotoSansSC-Regular.ttf"))) {
  font_add("notosans",
           regular = file.path(font_dir, "NotoSansSC-Regular.ttf"),
           bold = file.path(font_dir, "NotoSansSC-Bold.ttf"))
  showtext_auto()
  base_family <- "notosans"
}

# Source build.R（含所有 page renderers + shared helpers）
repo_root <- Sys.getenv("SCRNA_REPO_ROOT", normalizePath(".", mustWork = FALSE))
build_path <- file.path(repo_root, "R", "report", "clinical_genomics_pdf", "build.R")
if (!file.exists(build_path)) {
  build_path <- "R/report/clinical_genomics_pdf/build.R"
}
source(build_path)

# 文件名: <title>_clinical_genomics_<timestamp>.pdf
out_pdf <- file.path(out_dir, paste0(title, "_clinical_genomics_", timestamp, ".pdf"))

dt <- fread(csv_path)

fusion_dt <- NULL
fusion_csv <- args[["fusion-csv"]]
if (!is.null(fusion_csv) && nzchar(fusion_csv) && file.exists(fusion_csv)) {
  fusion_dt <- fread(fusion_csv)
}

build_clinical_genomics_pdf(
  dt = dt,
  title = title,
  subtitle = subtitle,
  is_pool = is_pool,
  out_pdf = out_pdf,
  base_family = base_family,
  fusion_dt = fusion_dt
)

cat(sprintf("PDF written: %s\n", out_pdf))
