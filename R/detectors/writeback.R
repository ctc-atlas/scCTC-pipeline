# =============================================================================
# R/detectors/writeback.R — 映射链 [E]：融合输出 → meta 列回写
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §6[E]
#
# writeback_to_meta() 取代 R/08_clinical_report.R 中 `new_cnv_fields` 循环
# （旧逻辑：把 7 个分层 CNV 列从 _final_malignant_barcodes.csv 逐列拷进 meta）。
# 新逻辑：同样的 7 列改由 detectors → fusion 链产出 ——
#   · 3 个 fused 列（Expression_CNV_Evidence / BAF_CNV_Evidence /
#     CNV_Evidence_Class）来自 fuse_cnv_layer1()（Layer 1）；
#   · 4 个 detector 级列（InferCNV_Evidence / SCEVAN_Status /
#     SCEVAN_Evaluable / SCEVAN_Fallback_Reason）直接取自 cell_evidence_long。
# 另加 4 个 Layer 2 反证 shadow 列（compute_anti_evidence_shadow()，V14c
# 阶段全 NA = no-op）。
#
# 逐字节回归依据（6 个 benchmark 样本实测）：
#   fuse_cnv_layer1 的 expression_cnv/baf_cnv/CNV_Evidence_Class 与
#   R/06 写出的同名列 mismatch=0；infercnv tier、scevan call→status、
#   scevan in_scope→evaluable 同样 mismatch=0。
#
# 纯函数、无副作用、base R only。依赖 contract.R / fusion_cnv.R / fusion_anti.R
# （由 load_detectors.R 按序 source）。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# scevan 检测器行 → SCEVAN_Status 原始枚举（tumor/normal/filtered）。
# 复刻 fusion_cnv.R 的 call→status 还原：call 已是 detector_scevan.R 对
# 原始 class 的 1:1 映射（tumor/normal/filtered → tumor/normal/not_evaluated）。
.writeback_scevan_status <- function(call) {
  ifelse(call == "tumor", "tumor",
    ifelse(call == "normal", "normal", "filtered"))
}

# 映射链 [E]：cell_evidence_long → meta 的 7 个分层 CNV 列 + 4 个 shadow 列。
#
# 参数：
#   meta          — data.frame，rownames = barcode（只读其 rownames + 行数）。
#   evidence_long — cell_evidence_long（read_all_detectors 产出或读 CSV 均可；
#                   本函数只用 detector/cell/kind/tier/call/in_scope/score/status）。
#   config        — 透传给 fuse_cnv_layer1 / compute_anti_evidence_shadow。
#
# 返回：写入 11 列后的 meta。未被任何 detector 覆盖的细胞取默认值
# （"missing"/FALSE/""），与 R/08 旧 new_cnv_fields 循环的 default 一致。
writeback_to_meta <- function(meta, evidence_long, config = NULL) {
  bc <- rownames(meta)

  # ── 7 个分层 CNV 列：先铺默认值（= R/08 旧循环的 default_val）──────────────
  meta$InferCNV_Evidence       <- "missing"
  meta$SCEVAN_Status           <- "missing"
  meta$SCEVAN_Evaluable        <- FALSE
  meta$SCEVAN_Fallback_Reason  <- ""
  meta$Expression_CNV_Evidence <- "missing"
  meta$BAF_CNV_Evidence        <- "missing"
  meta$CNV_Evidence_Class      <- "missing"

  # ── Layer 1 融合：3 个 fused 列 ────────────────────────────────────────────
  cnv <- fuse_cnv_layer1(evidence_long, config)
  if (nrow(cnv) > 0L) {
    i <- match(cnv$cell, bc); v <- !is.na(i)
    meta$Expression_CNV_Evidence[i[v]] <- cnv$expression_cnv[v]
    meta$BAF_CNV_Evidence[i[v]]        <- cnv$baf_cnv[v]
    meta$CNV_Evidence_Class[i[v]]      <- cnv$CNV_Evidence_Class[v]
  }

  # ── detector 级 4 列：直接取自 evidence_long ───────────────────────────────
  inf <- evidence_long[evidence_long$detector == "infercnv", , drop = FALSE]
  if (nrow(inf) > 0L) {
    i <- match(inf$cell, bc); v <- !is.na(i)
    meta$InferCNV_Evidence[i[v]] <- inf$tier[v]
  }
  scv <- evidence_long[evidence_long$detector == "scevan", , drop = FALSE]
  if (nrow(scv) > 0L) {
    i <- match(scv$cell, bc); v <- !is.na(i)
    meta$SCEVAN_Status[i[v]]           <- .writeback_scevan_status(scv$call[v])
    meta$SCEVAN_Evaluable[i[v]]        <- as.logical(scv$in_scope[v])
    meta$SCEVAN_Fallback_Reason[i[v]]  <- scv$fallback_reason[v]
  }
  # SCEVAN_Fallback_Reason 已知与 legacy 发散且无害：legacy R/08 把
  # _final_malignant_barcodes.csv 的该列经 read.csv 读入 —— 全空列被类型推断
  # 成 logical 全 NA，故 legacy meta 里该列即全 NA（一个 CSV roundtrip 产物，
  # 非真实信息）。本函数改取 detector 的 per-cell fallback_reason
  # （"scevan_filtered" / ""），信息量更高。该列在 R/ 全树无 reader、不进任何
  # audit CSV（含 golden fingerprint 的 _CNV_Verify_Final_Label_Audit.csv），
  # 故此发散对分类结果与逐字节回归完全不可见。

  # ── Layer 2 反证 shadow 列（V14c：全 NA = no-op，§7.2 / §12）───────────────
  meta$WBC_Similarity_Score             <- NA_real_
  meta$WBC_Outlier_Consensus            <- NA
  meta$Genuine_Hema_Transcription_Score <- NA_real_
  meta$Ambient_Hema_Imprint_Score       <- NA_real_
  sh <- compute_anti_evidence_shadow(evidence_long, meta, config)
  if (nrow(sh) > 0L) {
    i <- match(sh$cell, bc); v <- !is.na(i)
    meta$WBC_Similarity_Score[i[v]]             <- sh$WBC_Similarity_Score[v]
    meta$WBC_Outlier_Consensus[i[v]]            <- sh$WBC_Outlier_Consensus[v]
    meta$Genuine_Hema_Transcription_Score[i[v]] <- sh$Genuine_Hema_Transcription_Score[v]
    meta$Ambient_Hema_Imprint_Score[i[v]]       <- sh$Ambient_Hema_Imprint_Score[v]
  }

  meta
}
