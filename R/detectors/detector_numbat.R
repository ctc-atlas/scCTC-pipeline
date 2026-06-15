# =============================================================================
# R/detectors/detector_numbat.R — Numbat 等位失衡检测器（kind = cnv_allele）
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §2.1 / §3.1 / §4
#
# 读取 Numbat 原生工件 numbat/clone_post_<iter>.tsv（最后一次迭代），
# 归一化为 cell_evidence_long 行。kind = cnv_allele（BAF 等位失衡）。
#
# §4.1：detector 只 read、不 run。Numbat 重计算仍在 R/06 pipeline step。
# Step 1 阶段不接入分类公式（§12），只产出长表供 Step 2 fusion 消费。
# 迁入自 R/06 的 compute_baf_cnv 阈值逻辑（p_cnv → tier）。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# 找最后一次迭代的 clone_post TSV（与 R/06 选法一致：编号最大者）。
.numbat_latest_clone_post <- function(numbat_dir) {
  files <- list.files(numbat_dir, pattern = "^clone_post_\\d+\\.tsv$",
                      full.names = TRUE)
  if (length(files) == 0L) return(NA_character_)
  utils::tail(sort(files), 1L)
}

# p_cnv → tier，复刻 R/06 compute_baf_cnv 的阈值语义。
.numbat_tier <- function(p_cnv, high_thr, mod_thr) {
  ifelse(is.na(p_cnv), "missing",
    ifelse(p_cnv >= high_thr, "high",
      ifelse(p_cnv >= mod_thr, "moderate", "negative")))
}

numbat_read <- function(ctx) {
  numbat_dir <- file.path(ctx$sample_dir, "numbat")
  clone_post <- .numbat_latest_clone_post(numbat_dir)
  if (is.na(clone_post)) {
    return(empty_evidence_long())   # registry 预检通常已挡住；双保险
  }

  tbl <- if (requireNamespace("data.table", quietly = TRUE)) {
    as.data.frame(data.table::fread(clone_post), stringsAsFactors = FALSE)
  } else {
    utils::read.delim(clone_post, stringsAsFactors = FALSE, check.names = FALSE)
  }
  if (nrow(tbl) == 0L || !"cell" %in% names(tbl)) return(empty_evidence_long())

  # 阈值：与 R/06 同源 —— BAF tier 取 thresholds$cnv_evidence，
  # call 的 p_cnv_threshold 取 thresholds$numbat。
  baf_cfg  <- ctx$config$thresholds$cnv_evidence %||% list()
  high_thr <- baf_cfg$baf_cnv_high_threshold     %||% 0.9
  mod_thr  <- baf_cfg$baf_cnv_moderate_threshold %||% 0.5
  p_call   <- (ctx$config$thresholds$numbat %||% list())$p_cnv_threshold %||% 0.5

  p_cnv       <- suppressWarnings(as.numeric(tbl$p_cnv))
  clone       <- if ("clone_opt" %in% names(tbl)) as.character(tbl$clone_opt) else NA_character_
  compartment <- if ("compartment_opt" %in% names(tbl)) as.character(tbl$compartment_opt) else NA_character_

  tier <- .numbat_tier(p_cnv, high_thr, mod_thr)
  call <- ifelse(is.na(p_cnv), "not_evaluated",
            ifelse(p_cnv > p_call, "tumor", "normal"))

  make_evidence_rows(
    cell            = as.character(tbl$cell),
    detector        = "numbat",
    kind            = "cnv_allele",
    status          = "evaluated",
    in_scope        = TRUE,
    call            = call,
    score           = p_cnv,
    tier            = tier,
    clone_id        = clone,
    source_artifact = clone_post,
    params_hash     = detector_params_hash(list(high = high_thr, mod = mod_thr, p_call = p_call)),
    aux             = lapply(compartment, function(x) list(compartment = x))
  )
}

register_detector_constructor("numbat", function(cfg, name) {
  new_detector(
    name     = name,
    kind     = cfg$kind %||% "cnv_allele",
    read     = numbat_read,
    enabled  = cfg$enabled %||% TRUE,
    weight   = cfg$weight  %||% 1.5,
    requires = c("numbat_dir")
  )
})
