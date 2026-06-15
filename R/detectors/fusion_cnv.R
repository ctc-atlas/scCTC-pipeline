# =============================================================================
# R/detectors/fusion_cnv.R — Layer 1：CNV 融合
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §2.2 / §3.1 / §7.1
#
# 消费 cell_evidence_long 中 kind ∈ {cnv_expression, cnv_allele} 的行，
# 逐细胞融合为 CNV_Evidence_Class（V14c 枚举不变）。
#
# 迁入自 R/06 的 compute_expression_cnv（InferCNV + SCEVAN → 表达轴）
# 与 compute_cnv_evidence_class（表达轴 + BAF 轴 → CNV_Evidence_Class），
# 逐字节复刻其 case_when 语义。BAF 轴直接取 numbat 检测器的 tier
# （= R/06 compute_baf_cnv 的 p_cnv→tier 阈值产物）。
#
# §2.1：wbc_similarity / splice / cnv_anomaly 永不进入本融合。
# 纯函数、无副作用、base R only，依赖 contract.R。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# case_when 语义：按顺序首个命中的规则取值（NA 条件视为不命中）。
.fusion_case <- function(n, ...) {
  rules <- list(...)
  out <- rep(NA_character_, n)
  for (i in seq(1L, length(rules), by = 2L)) {
    cond <- rules[[i]]
    cond[is.na(cond)] <- FALSE
    hit <- is.na(out) & cond
    out[hit] <- rules[[i + 1L]]
  }
  out
}

# 表达轴：InferCNV tier + SCEVAN status/evaluable → expression_cnv。
# 逐字节复刻 R/06 compute_expression_cnv。
fuse_expression_cnv <- function(infercnv_evidence, scevan_status, scevan_evaluable) {
  n <- length(infercnv_evidence)
  scevan_valid_tumor <- scevan_status == "tumor" & infercnv_evidence %in% c("high", "moderate")
  infercnv_high      <- infercnv_evidence == "high"
  infercnv_aneu      <- infercnv_evidence %in% c("high", "moderate")
  scevan_eval        <- scevan_evaluable & scevan_status != "missing"
  .fusion_case(n,
    infercnv_high & scevan_valid_tumor,              "high",
    infercnv_aneu & !scevan_eval,                    "moderate",
    infercnv_aneu & !scevan_valid_tumor,             "moderate",
    !infercnv_aneu & scevan_valid_tumor,             "moderate",
    (infercnv_evidence == "negative" | scevan_eval), "negative",
    rep(TRUE, n),                                    "missing")
}

# 表达轴 + BAF 轴 → CNV_Evidence_Class。逐字节复刻 R/06 compute_cnv_evidence_class。
fuse_cnv_evidence_class <- function(expression_cnv, baf_cnv) {
  n <- length(expression_cnv)
  .fusion_case(n,
    expression_cnv == "high"     & baf_cnv %in% c("high", "moderate"),                "Confident_CNV",
    expression_cnv == "moderate" & baf_cnv %in% c("high", "moderate"),                "Supported_CNV",
    expression_cnv %in% c("high", "moderate") & baf_cnv == "negative",                "BAF_Refuted_CNV",
    expression_cnv %in% c("high", "moderate") & baf_cnv == "missing",                 "Expression_Only_CNV",
    expression_cnv %in% c("negative", "missing") & baf_cnv %in% c("high", "moderate"),"BAF_Only_CNV",
    expression_cnv == "negative" & baf_cnv %in% c("negative", "missing"),             "No_CNV_Evidence",
    expression_cnv == "missing"  & baf_cnv %in% c("negative", "missing"),             "No_CNV_Evidence",
    rep(TRUE, n),                                                                    "CNV_Not_Evaluable")
}

# Layer 1 主入口：cell_evidence_long → 逐细胞 CNV_Evidence_Class。
#
# 细胞全集 = InferCNV 检测器覆盖的细胞（= R/06 df_out / malignant barcodes）。
# SCEVAN、Numbat 以左连接稀疏补入；缺行的细胞：scevan_status="missing"、
# scevan_evaluable=FALSE、baf="missing"（与 R/06 的 rep() 默认一致）。
#
# 返回 data.frame(cell, expression_cnv, baf_cnv, CNV_Evidence_Class)。
fuse_cnv_layer1 <- function(evidence_long, config = NULL) {
  ev <- evidence_long
  inf <- ev[ev$detector == "infercnv", , drop = FALSE]
  if (nrow(inf) == 0L) {
    return(data.frame(cell = character(0), expression_cnv = character(0),
                      baf_cnv = character(0), CNV_Evidence_Class = character(0),
                      stringsAsFactors = FALSE))
  }
  cells <- inf$cell
  infercnv_tier <- inf$tier[match(cells, inf$cell)]

  # SCEVAN：status 从 call 还原（tumor/normal/filtered），evaluable = in_scope。
  scv <- ev[ev$detector == "scevan", , drop = FALSE]
  si  <- match(cells, scv$cell)
  scv_call <- scv$call[si]
  scevan_status <- ifelse(is.na(si), "missing",
                     ifelse(scv_call == "tumor", "tumor",
                       ifelse(scv_call == "normal", "normal", "filtered")))
  scevan_evaluable <- ifelse(is.na(si), FALSE, scv$in_scope[si])

  # BAF 轴：numbat 检测器 tier；无 numbat 行的细胞 → "missing"。
  nb  <- ev[ev$detector == "numbat", , drop = FALSE]
  ni  <- match(cells, nb$cell)
  baf_cnv <- ifelse(is.na(ni), "missing", nb$tier[ni])

  expression_cnv <- fuse_expression_cnv(infercnv_tier, scevan_status, scevan_evaluable)
  cnv_class      <- fuse_cnv_evidence_class(expression_cnv, baf_cnv)

  data.frame(cell = cells, expression_cnv = expression_cnv,
             baf_cnv = baf_cnv, CNV_Evidence_Class = cnv_class,
             stringsAsFactors = FALSE)
}
