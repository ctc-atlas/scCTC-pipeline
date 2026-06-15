# =============================================================================
# R/detectors/fusion_anti.R — Layer 2：反证 Shadow 融合
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §2.2 / §3.1 / §7.2
#
# 消费 cell_evidence_long 中 kind ∈ {wbc_similarity, splice} 的行，逐细胞融合为
# 四个 shadow 证据列。V14c 阶段这些列 weight=0：只落盘供人工复核，**绝不**
# 进入 Anti_Evidence_Score 公式、绝不影响 Final_Subtype（§12）。V14d 才激活。
#
# 现状：wbc_similarity（Step 6a）+ splice（Step 6b，detector_splice.R）检测器均
# 已落地；scCAD 计算 step 整体未立项。splice_ambient config 默认 enabled=false
# （4b-1 重跑 BAM 加 Velocyto feature 后才逐样本开启），benchmark 样本无 Velocyto
# 矩阵 → splice 检测器 0 行 → 本函数 splice 分支对全部 6 个 benchmark 样本 no-op。
# Step 2「融合层建立」钉死的 Layer 2 接口与聚合语义无需因检测器落地而改本文件。
#
# 纯函数、无副作用、base R only，依赖 contract.R。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# 空的 Layer 2 shadow 表（0 行、列类型正确）。
.empty_anti_shadow <- function() {
  data.frame(
    cell                             = character(0),
    WBC_Similarity_Score             = numeric(0),
    WBC_Outlier_Consensus            = logical(0),
    Genuine_Hema_Transcription_Score = numeric(0),
    Ambient_Hema_Imprint_Score       = numeric(0),
    stringsAsFactors                 = FALSE
  )
}

ANTI_SHADOW_COLS <- c("WBC_Similarity_Score", "WBC_Outlier_Consensus",
                      "Genuine_Hema_Transcription_Score", "Ambient_Hema_Imprint_Score")

# 逐细胞均值聚合：同一 cell 多行（如 splice 的 per-gene-cell 行）→ 取 score 均值。
# 仅对 in_scope=TRUE & status="evaluated" 的行计入（§4.2 fusion 计票规则）。
.anti_cell_mean <- function(ev) {
  keep <- ev$in_scope & ev$status == "evaluated"
  ev <- ev[keep, , drop = FALSE]
  if (nrow(ev) == 0L) return(setNames(numeric(0), character(0)))
  agg <- tapply(ev$score, ev$cell, function(x) mean(x, na.rm = TRUE))
  v <- as.numeric(agg)
  v[is.nan(v)] <- NA_real_          # 全 NA 分组 → NA，不写 NaN
  setNames(v, names(agg))
}

# wbc_similarity 共识：同一 cell 的 evidence 行 call=="tumor"（= 判离群/像 WBC）
# 占多数则 TRUE。call 当前枚举无 wbc 专用值，沿用 EVIDENCE_CALL：tumor 代表
# 「该模型判定离群」。检测器落地时若改约定，只需改本函数。
.anti_wbc_consensus <- function(ev) {
  keep <- ev$in_scope & ev$status == "evaluated"
  ev <- ev[keep, , drop = FALSE]
  if (nrow(ev) == 0L) return(setNames(logical(0), character(0)))
  agg <- tapply(ev$call == "tumor", ev$cell, function(x) mean(x, na.rm = TRUE) > 0.5)
  setNames(as.logical(agg), names(agg))
}

# Layer 2 主入口：cell_evidence_long → 逐细胞 shadow 证据列。
#
# 返回 data.frame(cell, WBC_Similarity_Score, WBC_Outlier_Consensus,
#                  Genuine_Hema_Transcription_Score, Ambient_Hema_Imprint_Score)。
# cell 全集 = wbc_similarity ∪ splice evidence 行涉及的细胞；两类都缺 → 0 行表。
# 缺某一类的细胞，对应 shadow 列为 NA（writeback 阶段并入 meta 时即 NA 列）。
#
# §7.2：Genuine_Hema_Transcription_Score = splice 行 unspliced fraction（存于 score）
# 的 per-cell 均值；Ambient_Hema_Imprint_Score = 1 - genuine（互补）。
# detector_splice.R（Step 6b）的 score = uf_L = U_L/(U_L+S_L)，ambiguous 按
# config ambiguous_handling=exclude 排除在分母外。故 1 - genuine = S_L/(U_L+S_L)
# 正是「排除 ambiguous 约定下」的 spliced fraction —— 互补式无需改。检测器另在
# aux 里携带 A_L / ambiguous_frac 供人工复核；若未来改 ambiguous_handling=split，
# 需回本函数据 aux 重算 ambient。consensus 约定同理只改本文件。
compute_anti_evidence_shadow <- function(evidence_long, meta = NULL, config = NULL) {
  ev <- evidence_long
  wbc_ev    <- ev[ev$kind == "wbc_similarity", , drop = FALSE]
  splice_ev <- ev[ev$kind == "splice",         , drop = FALSE]
  if (nrow(wbc_ev) == 0L && nrow(splice_ev) == 0L) {
    return(.empty_anti_shadow())
  }

  wbc_score  <- .anti_cell_mean(wbc_ev)
  wbc_cons   <- .anti_wbc_consensus(wbc_ev)
  genuine    <- .anti_cell_mean(splice_ev)

  cells <- unique(c(names(wbc_score), names(genuine)))
  genuine_v <- genuine[cells]

  data.frame(
    cell                             = cells,
    WBC_Similarity_Score             = unname(wbc_score[cells]),
    WBC_Outlier_Consensus            = unname(wbc_cons[cells]),
    Genuine_Hema_Transcription_Score = unname(genuine_v),
    Ambient_Hema_Imprint_Score       = unname(1 - genuine_v),
    stringsAsFactors                 = FALSE
  )
}
