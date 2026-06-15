# =============================================================================
# R/detectors/detector_scevan.R — SCEVAN 表达层 CNV 检测器（kind = cnv_expression）
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §2.1 / §3.1 / §4
#
# 读取 SCEVAN 受限运行的原生工件 scevan/output/scevan_cell_calls.csv，
# 归一化为 cell_evidence_long 行。kind = cnv_expression。
#
# §4.1：detector 只 read、不 run。SCEVAN 重计算（run_scevan_restricted）
# 仍在 R/06 pipeline step。Step 1 不接入分类公式（§12）。
#
# SCEVAN 输出二元 class（tumor/normal/filtered），无分级 tier：
#   tumor → tier moderate（单一表达工具，不宣称 high）；normal → negative；
#   filtered → 不可评估（status no_call、in_scope FALSE，复刻 R/06 scevan_evaluable）。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

scevan_read <- function(ctx) {
  calls_csv <- file.path(ctx$sample_dir, "scevan", "output", "scevan_cell_calls.csv")
  if (!file.exists(calls_csv)) return(empty_evidence_long())

  tbl <- utils::read.csv(calls_csv, row.names = 1, stringsAsFactors = FALSE,
                         check.names = FALSE)
  if (nrow(tbl) == 0L || !"class" %in% names(tbl)) return(empty_evidence_long())

  cls      <- as.character(tbl$class)
  is_filt  <- cls == "filtered"

  call   <- ifelse(cls == "tumor", "tumor",
              ifelse(cls == "normal", "normal", "not_evaluated"))
  tier   <- ifelse(cls == "tumor", "moderate",
              ifelse(cls == "normal", "negative", "missing"))
  score  <- ifelse(cls == "tumor", 1, ifelse(cls == "normal", 0, NA_real_))
  status <- ifelse(is_filt, "no_call", "evaluated")

  make_evidence_rows(
    cell            = rownames(tbl),
    detector        = "scevan",
    kind            = "cnv_expression",
    status          = status,
    in_scope        = !is_filt,
    call            = call,
    score           = score,
    tier            = tier,
    source_artifact = calls_csv,
    fallback_reason = ifelse(is_filt, "scevan_filtered", ""),
    aux             = lapply(cls, function(x) list(scevan_class = x))
  )
}

register_detector_constructor("scevan", function(cfg, name) {
  new_detector(
    name     = name,
    kind     = cfg$kind %||% "cnv_expression",
    read     = scevan_read,
    enabled  = cfg$enabled %||% TRUE,
    weight   = cfg$weight  %||% 1.0,
    requires = c("scevan_output")
  )
})
