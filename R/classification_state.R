# =============================================================================
# R/classification_state.R — 映射链 [F]：z_aneu 派生集中 + ClassificationState 构造器
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §5 / §6[F] / §9 Step 3
#
# 两个函数：
#   1. derive_z_aneu()           —— 把 R/08 内联的核型二值化（z_aneu 家族）抽成
#                                   纯函数；CNV_Evidence_Class 是唯一上游来源。
#   2. make_classification_state() —— §5 的冻结 list 构造器（禁 environment）。
#
# Step 3 阶段：derive_z_aneu() 由 R/08 直接调用（逐字节复刻原内联块）；
# make_classification_state() 作为构造器先行落地，门控函数改为消费 cs 是
# Step 5「门控纯函数化」的范围（§9）。本文件纯定义、无副作用、base R only。
#
# §3.3：Step 4 机械拆分后本文件迁入 R/report/classify/；此处先放仓库根 R/。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# ---- 映射链 [F]：z_aneu 派生集中 -------------------------------------------
# 把 CNV 证据二值化为核型判定。逐字节复刻 R/08 run_v12_classification 内
# `has_new_cnv` if/else 块（V14b 分层 CNV → 分级 z_aneu，双路径 fallback）。
#
# 参数：
#   meta   — data.frame，需含 CNV_Evidence_Class / Expression_CNV_Evidence /
#            CNV_Verify_Status（writeback_to_meta() 的产物）。
#   config — 读 config$thresholds$cnv_evidence 的两个 allow_* 开关。
#   logger — 可选；非 NULL 时 info() 记录计数（与原 v10_log$info 等价）。
#
# 返回 list：
#   z_aneu                 — 门控主用核型阳性向量（= z_aneu_for_classic_ctc）。
#   z_aneu_for_classic_ctc — 经典 CTC 门控用（strong_classes + 可选 expr-only）。
#   z_aneu_for_unresolved  — unresolved 谱系门控用（含所有 CNV-positive 类）。
#   has_new_cnv            — 是否走分层 CNV 路径（FALSE = legacy CNV_Verify_Status）。
derive_z_aneu <- function(meta, config, logger = NULL) {
  cnv_cfg <- config$thresholds$cnv_evidence %||% list()
  has_new_cnv <- "CNV_Evidence_Class" %in% colnames(meta) &&
    any(!is.na(meta$CNV_Evidence_Class) & meta$CNV_Evidence_Class != "CNV_Not_Evaluable")

  if (has_new_cnv) {
    allow_expr_concordant <- isTRUE(cnv_cfg$allow_expr_only_concordant_strong_labels %||% FALSE)
    allow_baf_only        <- isTRUE(cnv_cfg$allow_baf_only_strong_labels             %||% TRUE)

    strong_classes <- c("Confident_CNV", "Supported_CNV")
    if (allow_baf_only) strong_classes <- c(strong_classes, "BAF_Only_CNV")

    if (allow_expr_concordant) {
      expr_only_strong <- meta$CNV_Evidence_Class == "Expression_Only_CNV" &
        meta$Expression_CNV_Evidence == "high"
    } else {
      expr_only_strong <- rep(FALSE, nrow(meta))
    }

    z_aneu_for_classic_ctc <- meta$CNV_Evidence_Class %in% strong_classes | expr_only_strong
    z_aneu_for_unresolved  <- meta$CNV_Evidence_Class %in%
      c("Confident_CNV", "Supported_CNV", "BAF_Only_CNV", "Expression_Only_CNV")
    z_aneu <- z_aneu_for_classic_ctc
    if (!is.null(logger)) {
      logger$info(sprintf(
        "V14b 分层 CNV: classic_ctc z_aneu=%d, unresolved z_aneu=%d",
        sum(z_aneu_for_classic_ctc, na.rm = TRUE),
        sum(z_aneu_for_unresolved,  na.rm = TRUE)))
    }
  } else {
    z_aneu <- (meta$CNV_Verify_Status == "Verified_Tumor")
    z_aneu_for_classic_ctc <- z_aneu
    z_aneu_for_unresolved  <- z_aneu
  }

  list(
    z_aneu                 = z_aneu,
    z_aneu_for_classic_ctc = z_aneu_for_classic_ctc,
    z_aneu_for_unresolved  = z_aneu_for_unresolved,
    has_new_cnv            = has_new_cnv
  )
}

# ---- §5：ClassificationState 构造器 ----------------------------------------
# 把分类引擎的全部输入封成一个**冻结 list**。§5 / E2 勘误：明确禁止
# environment —— R environment 是引用语义（mutable by reference），会破坏
# 门控函数的纯函数性质。参考 scGate 的 bplapply + Reduce(cbind, preds) 模式。
#
# precompute_derived()：预计算门控反复要查的派生量。Step 3 仅放 z_aneu 家族
# （映射链 [F] 的核心）；其余派生量（is_dbl / any_leuko / i_*_high …）随
# Step 5「门控纯函数化」逐步并入 —— 见 §5.2。
precompute_derived <- function(meta, evidence, config, logger = NULL) {
  zad <- derive_z_aneu(meta, config, logger = logger)
  list(
    z_aneu                 = zad$z_aneu,
    z_dip                  = !zad$z_aneu,
    z_aneu_for_classic_ctc = zad$z_aneu_for_classic_ctc,
    z_aneu_for_unresolved  = zad$z_aneu_for_unresolved,
    has_new_cnv            = zad$has_new_cnv
  )
}

# make_classification_state(meta, scores, thresholds, evidence, config)
#   -> 冻结 list(meta, scores, thresholds, evidence, config, derived)
# meta / evidence 为只读快照；derived 由 precompute_derived() 派生。
make_classification_state <- function(meta, scores, thresholds, evidence, config,
                                      logger = NULL) {
  if (is.environment(meta) || is.environment(evidence)) {
    stop("make_classification_state(): meta/evidence 必须是值语义对象，禁用 environment（§5 E2）")
  }
  list(
    meta       = meta,
    scores     = scores,
    thresholds = thresholds,
    evidence   = evidence,
    config     = config,
    derived    = precompute_derived(meta, evidence, config, logger = logger)
  )
}
