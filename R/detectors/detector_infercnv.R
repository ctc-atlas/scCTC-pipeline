# =============================================================================
# R/detectors/detector_infercnv.R — InferCNV 表达层 CNV 检测器（kind = cnv_expression）
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §2.1 / §3.1 / §4
#
# §4.1：detector 只 read、不 run。InferCNV Z-score 计算 + GMM 自适应卡点
# 仍在 R/06 pipeline step。Step 1 不接入分类公式（§12）。
#
# 工件来源说明：InferCNV 目前没有独立的 per-cell 工件 —— 其逐细胞结果
# （CNV_Z_Score + compute_infercnv_evidence 算出的 InferCNV_Evidence tier）
# 只持久化在合并 CSV processed/<sid>_final_malignant_barcodes.csv 里。
# 本 detector 读取该 CSV 的 InferCNV 相关列；理想状态是 R/06 另写一份
# 独立的 infercnv_evidence 工件 —— 列为后续改进（见设计文档 §13）。
# tier 直接取 InferCNV_Evidence 列（即 compute_infercnv_evidence 的产物），
# 不重算，保证 Step 1 逐字节一致。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

infercnv_read <- function(ctx) {
  sid <- basename(ctx$sample_dir)
  csv <- file.path(ctx$sample_dir, "processed",
                    paste0(sid, "_final_malignant_barcodes.csv"))
  if (!file.exists(csv)) return(empty_evidence_long())

  tbl <- utils::read.csv(csv, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(tbl) == 0L || !"Barcode" %in% names(tbl)) return(empty_evidence_long())

  z <- if ("CNV_Z_Score" %in% names(tbl)) suppressWarnings(as.numeric(tbl$CNV_Z_Score)) else NA_real_

  # InferCNV_Evidence 列在 R/06 未跑 Numbat 验证分支时可能缺失 —— 此时
  # InferCNV tier 无持久化来源，整张表标 missing_artifact（不臆造 tier）。
  if (!"InferCNV_Evidence" %in% names(tbl)) {
    return(make_evidence_rows(
      cell = as.character(tbl$Barcode), detector = "infercnv",
      kind = "cnv_expression", status = "missing_artifact",
      in_scope = FALSE, call = "not_evaluated", tier = "missing",
      source_artifact = csv, fallback_reason = "infercnv_evidence_column_absent"))
  }

  tier      <- as.character(tbl$InferCNV_Evidence)
  tier[is.na(tier) | !tier %in% EVIDENCE_TIER] <- "missing"
  is_missing <- tier == "missing"

  call <- ifelse(tier %in% c("high", "moderate"), "tumor",
            ifelse(tier == "negative", "normal", "not_evaluated"))

  make_evidence_rows(
    cell            = as.character(tbl$Barcode),
    detector        = "infercnv",
    kind            = "cnv_expression",
    status          = ifelse(is_missing, "no_call", "evaluated"),
    in_scope        = !is_missing,
    call            = call,
    score           = NA_real_,            # Z 无界，不强行归一化；原始 Z 入 aux
    tier            = tier,
    source_artifact = csv,
    fallback_reason = ifelse(is_missing, "infercnv_z_unavailable", ""),
    aux             = lapply(z, function(x) list(cnv_z = x))
  )
}

register_detector_constructor("infercnv", function(cfg, name) {
  new_detector(
    name     = name,
    kind     = cfg$kind %||% "cnv_expression",
    read     = infercnv_read,
    enabled  = cfg$enabled %||% TRUE,
    weight   = cfg$weight  %||% 1.0,
    requires = c("final_malignant")
  )
})
