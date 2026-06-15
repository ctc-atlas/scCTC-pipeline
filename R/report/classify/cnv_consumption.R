# =============================================================================
# R/report/classify/cnv_consumption.R — 映射链 [F] 消费侧：CNV 证据 → 核型派生量
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §3.3
#
# consume_cnv_evidence() 把 run_v12_classification 开头的「CNV 证据消费」整段
# （adaptive_z 显示截断线 + z_aneu 家族 + z_dip 置信度分层 + is_dbl）抽成一个
# 纯派生函数。逐字节平移自 R/report/classify/engine.R，逻辑一字未改 ——
# 逐字节回归由 tests/golden/ 网保证。
#
# z_aneu 家族本身已在 R/classification_state.R 的 derive_z_aneu() 派生；本函数
# 在其外再包一层，连同 adaptive_z / z_dip 分层 / is_dbl 一并交付，作为
# Step 5-3 precompute_derived() 的 CNV 部分。
# 依赖（全局已 source）：derive_z_aneu / safe_logical / `%||%`。
# =============================================================================

# 返回 named list：adaptive_z / z_aneu / z_aneu_for_classic_ctc /
#   z_aneu_for_unresolved / z_dip / dip_noise_floor / confirmed_diploid /
#   presumed_diploid / unverified_diploid / thr / is_dbl
consume_cnv_evidence <- function(meta, config, v10_log) {

  # ---- V12 §2: 基因组结构证据 → 二值化核型判定 ----
  # adaptive_z = CNV verification 终态 Z-Score 显示截断线（仅用于报告展示下限）。
  if (any(meta$CNV_Verify_Status %in% c("Verified_Tumor", "Refuted_Artifact"))) {
      # V14b: BAF_Only_CNV 细胞的 CNV_Z_Score 可接近 0 或负值（纯 BAF 路径，InferCNV 未检出）
      # 排除这类细胞，避免报告显示负 Z 阈值
      cnv_cls_col <- if ("CNV_Evidence_Class" %in% colnames(meta)) meta$CNV_Evidence_Class else rep(NA_character_, nrow(meta))
      infercnv_valid <- meta$CNV_Verify_Status %in% c("Verified_Tumor", "Refuted_Artifact") &
                        !(cnv_cls_col %in% c("BAF_Only_CNV", "CNV_Not_Evaluable")) &
                        !is.na(meta$CNV_Z_Score) & meta$CNV_Z_Score > 0
      adaptive_z <- if (any(infercnv_valid, na.rm=TRUE)) {
          min(meta$CNV_Z_Score[infercnv_valid], na.rm=TRUE)
      } else {
          min(meta$CNV_Z_Score[meta$CNV_Verify_Status %in% c("Verified_Tumor","Refuted_Artifact")], na.rm=TRUE)
      }
      # 显示下限对齐 infercnv_strong_z 配置值（V14b 设为 4.0）
      infercnv_strong_z_cfg <- config$thresholds$cnv_evidence$expression_cnv$infercnv_strong_z %||% 0.1
      adaptive_z <- max(adaptive_z, infercnv_strong_z_cfg)
      if (is.infinite(adaptive_z)) adaptive_z <- 1.0
      v10_log$info(sprintf("V12 CNV verification 终态 Z-Score 显示截断线: %.4f", adaptive_z))
  } else {
      adaptive_z <- 1.0
      v10_log$info("无 CNV verification 结果，所有细胞视为二倍体基线")
  }

  # ── 映射链 [F]：CNV 证据 → 分级 z_aneu ──────────────────────────────────────
  zad <- derive_z_aneu(meta, config, logger = v10_log)
  z_aneu                 <- zad$z_aneu
  z_aneu_for_classic_ctc <- zad$z_aneu_for_classic_ctc
  z_aneu_for_unresolved  <- zad$z_aneu_for_unresolved
  z_dip <- !z_aneu

  # ---- P3 §2: z_dip 置信度分层 (纯标注，不改任何门控) ----
  # confirmed_diploid  : Numbat 主动验证并拒绝了肿瘤假说 (Refuted_Artifact)
  # presumed_diploid   : 从未被 Numbat 评估，但 CNV_Z_Score < noise_floor (0.5)
  # unverified_diploid : 从未被 Numbat 评估，CNV_Z_Score ∈ [noise_floor, adaptive_z)
  # 三者并集 = z_dip（向后完全兼容）
  dip_noise_floor <- 0.5   # 与 cec_cnv_noise_floor 一致，此处提前声明供分层使用
  confirmed_diploid  <- safe_logical(
      meta$CNV_Verify_Status == "Refuted_Artifact"
  )
  presumed_diploid   <- safe_logical(
      meta$CNV_Verify_Status == "Not_Evaluated" &
      (!is.na(meta$CNV_Z_Score) & meta$CNV_Z_Score < dip_noise_floor)
  )
  unverified_diploid <- safe_logical(
      meta$CNV_Verify_Status == "Not_Evaluated" &
      (is.na(meta$CNV_Z_Score) | meta$CNV_Z_Score >= dip_noise_floor)
  )
  # 完整性断言：三者并集应等于 z_dip（不改门控的前提）
  dip_check <- sum(confirmed_diploid | presumed_diploid | unverified_diploid, na.rm=TRUE)
  dip_ref   <- sum(z_dip, na.rm=TRUE)
  if (!isTRUE(dip_check == dip_ref)) {
      v10_log$warn(sprintf(
          "[P3] z_dip 分层并集不等于 z_dip: check=%d ref=%d 差=%d — 请检查 CNV_Verify_Status 取值",
          dip_check, dip_ref, dip_ref - dip_check))
  } else {
      v10_log$info(sprintf(
          "[P3] z_dip 置信度分层完整: confirmed=%d / presumed=%d / unverified=%d (合计=%d = z_dip)",
          sum(confirmed_diploid,na.rm=TRUE), sum(presumed_diploid,na.rm=TRUE),
          sum(unverified_diploid,na.rm=TRUE), dip_check))
  }

  thr <- config$thresholds
  # V12 §0.4: 双胞软标记阈值 (不删除细胞，仅标记)
  doublet_score <- if ("Doublet_Score" %in% colnames(meta)) meta[["Doublet_Score"]] else rep(0, nrow(meta))
  is_dbl <- doublet_score > (thr$doublet_score %||% 0.25)

  list(
    adaptive_z             = adaptive_z,
    z_aneu                 = z_aneu,
    z_aneu_for_classic_ctc = z_aneu_for_classic_ctc,
    z_aneu_for_unresolved  = z_aneu_for_unresolved,
    z_dip                  = z_dip,
    dip_noise_floor        = dip_noise_floor,
    confirmed_diploid      = confirmed_diploid,
    presumed_diploid       = presumed_diploid,
    unverified_diploid     = unverified_diploid,
    thr                    = thr,
    is_dbl                 = is_dbl
  )
}

# -----------------------------------------------------------------------------
# apply_neutrophil_cnv_isolation() — Step 5-3：canonical-neutrophil CNV 修正步
# -----------------------------------------------------------------------------
# 设计文档 §9 Step 5；方案 A（用户确认）：这是一个**显式 CNV 修正步**，不是纯
# 派生 —— 它读 numbat segs_consensus 文件（I/O），并把高置信宿主中性粒从恶性
# 就地降级回二倍体（改 z_aneu/z_dip/confirmed_diploid/meta$CNV_Verify_*）。
# 保留在 engine.R 编排层显式调用；跑完后才构建冻结 cs（Step 5-6），故门控仍可
# 纯函数化。整体平移自 engine.R，逻辑一字未改 —— 逐字节回归由 golden 网保证。
#
# 返回 as.list(environment())：含被修正的 meta/z_*/diploid 向量 + 新增的
# canonical_neutrophil_* / neu_*_n / tumor_anchor_n 等审计量；调用方 list2env 注入。
# -----------------------------------------------------------------------------
apply_neutrophil_cnv_isolation <- function(meta, layer_data, config, sample_dir, v10_log,
                                           i_neu, is_immature_neu, i_tumor_chimera, any_tumor,
                                           z_aneu, z_aneu_for_classic_ctc, z_aneu_for_unresolved,
                                           z_dip, confirmed_diploid, presumed_diploid,
                                           unverified_diploid) {
  # --------------------------------------------------------------------------
  # 2026-05-19: Dropout / ambient-aware canonical neutrophil CNV isolation.
  # This guard uses positive neutrophil evidence rather than absence of tumor
  # markers. CNV calls remain visible, but high-confidence host neutrophils
  # cannot become malignant solely through expression/BAF CNV artifacts.
  # --------------------------------------------------------------------------
  marker_detect_count <- function(genes, cell_idx = seq_len(nrow(meta)), min_expr = 0) {
    present <- intersect(genes, rownames(layer_data))
    out <- integer(nrow(meta))
    if (length(present) > 0 && length(cell_idx) > 0) {
      out[cell_idx] <- Matrix::colSums(layer_data[present, cell_idx, drop = FALSE] > min_expr)
    }
    out
  }

  neu_receptor_genes <- c("CSF3R", "FCGR3B", "CXCR2", "CXCR1", "CEACAM8", "VNN2")
  neu_granule_genes  <- c("MPO", "ELANE", "LTF", "LCN2", "AZU1", "PRTN3", "MMP8", "MMP9")
  tumor_anchor_genes <- unique(c(
    config$qc_thresholds$rescue$ctc_epithelial_markers %||% c("EPCAM", "KRT8", "KRT18", "KRT19"),
    config$qc_thresholds$rescue$ne_ctc_markers %||% character(0),
    "KRT7", "KRT19", "MUC1", "MUC16", "CEACAM5", "ERBB2", "ALDH1A1"
  ))
  neu_receptor_n <- marker_detect_count(neu_receptor_genes)
  neu_granule_n  <- marker_detect_count(neu_granule_genes)
  tumor_anchor_n <- marker_detect_count(tumor_anchor_genes)

  ref_neu_label <- safe_logical(
    grepl("^Ref_Neutrophil", as.character(meta$Class %||% "")) |
      ("PanLeuko_Class" %in% colnames(meta) &
         grepl("^Ref_Neutrophil", as.character(meta$PanLeuko_Class)))
  )

  multi_seg_clones_for_neu <- character(0)
  seg_file_neu <- tryCatch(
    tail(sort(list.files(file.path(sample_dir, "numbat"),
                         pattern = "^segs_consensus_\\d+\\.tsv$",
                         full.names = TRUE)), 1),
    error = function(e) character(0))
  if (length(seg_file_neu) > 0 && file.exists(seg_file_neu)) {
    sc_neu <- tryCatch(read.delim(seg_file_neu, stringsAsFactors = FALSE),
                       error = function(e) NULL)
    if (!is.null(sc_neu) && nrow(sc_neu) > 0 && all(c("sample", "CHROM") %in% names(sc_neu))) {
      state_col_neu <- if ("cnv_state_post" %in% names(sc_neu)) "cnv_state_post" else "cnv_state"
      nonneu_seg <- sc_neu[as.character(sc_neu[[state_col_neu]]) != "neu", , drop = FALSE]
      if (nrow(nonneu_seg) > 0) {
        seg_per_clone_neu <- tapply(as.character(nonneu_seg$CHROM), nonneu_seg$sample,
                                    function(x) length(unique(x)))
        multi_seg_clones_for_neu <- names(seg_per_clone_neu)[seg_per_clone_neu >= 2]
      }
    }
  }
  numbat_clone_neu <- if ("Numbat_Clone" %in% colnames(meta))
    as.character(meta$Numbat_Clone) else rep(NA_character_, nrow(meta))
  in_multi_seg_neu_clone <- safe_logical(
    !is.na(numbat_clone_neu) & numbat_clone_neu %in% multi_seg_clones_for_neu
  )
  strict_cnv_z_for_neu <- safe_logical(!is.na(meta$CNV_Z_Score) & meta$CNV_Z_Score >= 4.0)

  canonical_neutrophil_positive <- safe_logical(
    ref_neu_label &
      (i_neu | is_immature_neu | neu_receptor_n >= 2L) &
      neu_receptor_n >= 1L &
      (neu_receptor_n + neu_granule_n) >= 3L
  )
  neutrophil_tumor_escape <- safe_logical(
    i_tumor_chimera | any_tumor | tumor_anchor_n >= 2L |
      (in_multi_seg_neu_clone & strict_cnv_z_for_neu)
  )
  canonical_neutrophil_hard_negative <- safe_logical(
    canonical_neutrophil_positive & !neutrophil_tumor_escape
  )

  if (any(canonical_neutrophil_hard_negative, na.rm = TRUE)) {
    demote_idx <- which(canonical_neutrophil_hard_negative)
    z_aneu[demote_idx] <- FALSE
    z_aneu_for_classic_ctc[demote_idx] <- FALSE
    z_aneu_for_unresolved[demote_idx] <- FALSE
    z_dip[demote_idx] <- TRUE
    confirmed_diploid[demote_idx] <- TRUE
    presumed_diploid[demote_idx] <- FALSE
    unverified_diploid[demote_idx] <- FALSE
    meta$CNV_Verify_Status[demote_idx] <- "Refuted_Artifact"
    meta$CNV_Verify_Source[demote_idx] <- "Canonical_Neutrophil_Hard_Negative"
    meta$CNV_Verify_Override[demote_idx] <- FALSE
    meta$CNV_Verify_Override_Reason[demote_idx] <- "CNV_Not_Evaluated_Canonical_Neutrophil"
  }

  meta$Canonical_Neutrophil_Hard_Negative <- canonical_neutrophil_hard_negative
  meta$Neutrophil_Tumor_Escape_Flag <- neutrophil_tumor_escape
  meta$CNV_Not_Evaluated_Canonical_Neutrophil <- canonical_neutrophil_hard_negative
  meta$Neutrophil_Receptor_Marker_Count <- neu_receptor_n
  meta$Neutrophil_Granule_Marker_Count <- neu_granule_n
  meta$Tumor_Anchor_Marker_Count <- tumor_anchor_n
  v10_log$info(sprintf(
    "Canonical neutrophil CNV isolation: positive=%d hard_negative=%d escape=%d multi_seg_escape_clones=[%s]",
    sum(canonical_neutrophil_positive, na.rm = TRUE),
    sum(canonical_neutrophil_hard_negative, na.rm = TRUE),
    sum(neutrophil_tumor_escape & canonical_neutrophil_positive, na.rm = TRUE),
    paste(multi_seg_clones_for_neu, collapse = ",")
  ))

  as.list(environment())
}

# -----------------------------------------------------------------------------
# apply_expression_artifact_clone_isolation() — Step 5-3b：单段表达伪克隆 CNV 修正步
# -----------------------------------------------------------------------------
# 设计文档：pan_leuko_v5_known_caveats.md §6.10 / §I (Option B.7 的"源头版")。
#
# 动机：Numbat 在基因密集染色体（典型 chr19, 679 genes）上会把白细胞群体的
# "集体高表达"误读为单段 amp/bamp，凭空造出一个"肿瘤克隆"。该克隆把整群健康
# 白细胞标成 Verified_Tumor，随后散进 is_unresolved_tumor / is_unresolved_
# immune_imprinted / 甚至 CTC 通道 —— B.3/B.5/B.6 三连 veto 只在 immune_imprinted
# 桶里逐个剔除，碰不到 unresolved_tumor 桶与 CTC 通道，故 healthy negative 假阳
# 漏网（WBC-20251124-1: 12 unresolved_tumor + 1 immune_imprinted + 2 CTC/mCTC FP）。
#
# 本步与 apply_neutrophil_cnv_isolation 同构 —— 在所有分类门控之前就地把伪克隆
# 成员从恶性降级回二倍体（z_aneu/z_dip/confirmed_diploid/meta$CNV_Verify_*），
# 一次性清空所有下游桶；但触发条件是 **克隆级表达伪信号指纹** 而非中性粒个体身份：
#   (1) Numbat 克隆恰好只有 1 段非 neu CNV，且该段为 amp/bamp（扩增方向 = 表达驱动
#       指纹；真肿瘤克隆通常多段、含 LOH/del）
#   (2) 该克隆 ≥ ref_frac_min（默认 0.5）的成员被 PanLeuko R/03 ML 分类器独立判为
#       参考白细胞（Ref_T/NK/B/Monocyte/Neutrophil）—— 真 CTC 克隆绝不会成员过半是
#       确认白细胞
# FN 护栏（逐细胞豁免，保护误聚进伪克隆的真 CTC）：
#   - 仅 tumor_anchor_n >= 2（上皮/肿瘤锚标记，独立于 CNV 的证据）
#   - **不可**用 CNV_Z_Score：单段 chr19 伪信号会把整群成员 CNV_Z 一起抬高，
#     用它豁免等于让 artifact 自己逃过 veto（见函数体 cell_escape 注释）
# multi-seg 克隆天然不满足 (1)，与 B.6 / neutrophil 的多段豁免一致。
# 整体平移自 apply_neutrophil_cnv_isolation 的降级块，逻辑同源。
# -----------------------------------------------------------------------------
apply_expression_artifact_clone_isolation <- function(meta, config, sample_dir, v10_log,
                                                      tumor_anchor_n,
                                                      z_aneu, z_aneu_for_classic_ctc,
                                                      z_aneu_for_unresolved,
                                                      z_dip, confirmed_diploid,
                                                      presumed_diploid, unverified_diploid,
                                                      ref_frac_min = 0.5) {
  n_cells <- nrow(meta)
  expression_artifact_clones    <- character(0)
  expression_artifact_clone_total <- 0L
  expression_artifact_demoted_n <- 0L
  expression_artifact_escape_n  <- 0L
  is_expression_artifact_clone_member <- rep(FALSE, n_cells)

  has_panleuko <- "PanLeuko_Class" %in% colnames(meta)
  has_clone    <- "Numbat_Clone"   %in% colnames(meta)
  if (!has_panleuko || !has_clone) {
    if (!is.null(v10_log)) v10_log$info(
      "Expression-artifact clone isolation: PanLeuko_Class/Numbat_Clone 缺失，跳过")
    meta$Expression_Artifact_Clone_Member <- is_expression_artifact_clone_member
    return(list(meta = meta, z_aneu = z_aneu,
                z_aneu_for_classic_ctc = z_aneu_for_classic_ctc,
                z_aneu_for_unresolved = z_aneu_for_unresolved, z_dip = z_dip,
                confirmed_diploid = confirmed_diploid,
                presumed_diploid = presumed_diploid,
                unverified_diploid = unverified_diploid,
                expression_artifact_clones = expression_artifact_clones,
                expression_artifact_clone_total = expression_artifact_clone_total,
                expression_artifact_demoted_n = expression_artifact_demoted_n,
                expression_artifact_escape_n = expression_artifact_escape_n))
  }

  # ---- 解析 Numbat 终轮 segs_consensus：找"单段 amp/bamp"克隆 ----
  seg_file <- tryCatch(
    tail(sort(list.files(file.path(sample_dir, "numbat"),
                         pattern = "^segs_consensus_\\d+\\.tsv$",
                         full.names = TRUE)), 1),
    error = function(e) character(0))
  single_amp_clones <- character(0)
  if (length(seg_file) > 0 && file.exists(seg_file)) {
    sc <- tryCatch(read.delim(seg_file, stringsAsFactors = FALSE),
                   error = function(e) NULL)
    if (!is.null(sc) && nrow(sc) > 0 && all(c("sample", "CHROM") %in% names(sc))) {
      state_col <- if ("cnv_state_post" %in% names(sc)) "cnv_state_post" else "cnv_state"
      nonneu <- sc[as.character(sc[[state_col]]) != "neu", , drop = FALSE]
      if (nrow(nonneu) > 0) {
        n_nonneu_seg <- tapply(seq_len(nrow(nonneu)), nonneu$sample, length)
        amp_only     <- tapply(as.character(nonneu[[state_col]]), nonneu$sample,
                               function(s) all(s %in% c("amp", "bamp")))
        single_amp_clones <- names(n_nonneu_seg)[n_nonneu_seg == 1 & amp_only[names(n_nonneu_seg)]]
      }
    }
  }

  if (length(single_amp_clones) > 0) {
    ref_classes <- c("Ref_T_Cell", "Ref_NK_Cell", "Ref_B_Cell",
                     "Ref_Monocyte", "Ref_Neutrophil")
    pan          <- as.character(meta$PanLeuko_Class)
    is_ref       <- !is.na(pan) & (pan %in% ref_classes)
    numbat_clone <- as.character(meta$Numbat_Clone)

    # 逐细胞 escape 只用 **独立于 CNV** 的上皮/肿瘤锚标记证据。
    # 注意：不可用 CNV_Z_Score 做 escape —— 单段 chr19 表达伪信号恰恰把整群成员的
    # CNV_Z 一起抬高，用它豁免等于让 artifact 自己逃过 artifact veto（自相矛盾）。
    # 真 CTC 的独立证据是上皮标记；伪克隆里的白细胞 tumor_anchor≈0，会被正确降级。
    anchor_n <- if (is.null(tumor_anchor_n)) rep(0L, n_cells) else tumor_anchor_n
    cell_escape <- safe_logical(!is.na(anchor_n) & anchor_n >= 2L)

    for (cl in single_amp_clones) {
      in_clone <- !is.na(numbat_clone) & numbat_clone == cl
      n_mem    <- sum(in_clone)
      if (n_mem == 0) next
      ref_frac <- mean(is_ref[in_clone])
      if (ref_frac >= ref_frac_min) {
        expression_artifact_clones <- c(expression_artifact_clones, cl)
        is_expression_artifact_clone_member <- is_expression_artifact_clone_member | in_clone
        if (!is.null(v10_log)) v10_log$info(sprintf(
          "Expression-artifact clone candidate: clone=%s members=%d ref_frac=%.3f (>= %.2f)",
          cl, n_mem, ref_frac, ref_frac_min))
      }
    }

    # 仅对当前 Verified_Tumor 的成员降级；逐细胞 escape 保护真 CTC。
    demote_mask <- safe_logical(
      is_expression_artifact_clone_member &
        meta$CNV_Verify_Status == "Verified_Tumor" &
        !cell_escape)
    expression_artifact_clone_total <- length(expression_artifact_clones)
    expression_artifact_escape_n <- sum(is_expression_artifact_clone_member &
                                          meta$CNV_Verify_Status == "Verified_Tumor" &
                                          cell_escape, na.rm = TRUE)

    if (any(demote_mask, na.rm = TRUE)) {
      di <- which(demote_mask)
      z_aneu[di] <- FALSE
      z_aneu_for_classic_ctc[di] <- FALSE
      z_aneu_for_unresolved[di] <- FALSE
      z_dip[di] <- TRUE
      confirmed_diploid[di] <- TRUE
      presumed_diploid[di] <- FALSE
      unverified_diploid[di] <- FALSE
      meta$CNV_Verify_Status[di] <- "Refuted_Artifact"
      meta$CNV_Verify_Source[di] <- "Expression_Artifact_Clone"
      meta$CNV_Verify_Override[di] <- FALSE
      meta$CNV_Verify_Override_Reason[di] <- "Single-segment amp Numbat clone, PanLeuko leukocyte-majority"
      expression_artifact_demoted_n <- length(di)
    }
  }

  meta$Expression_Artifact_Clone_Member <- is_expression_artifact_clone_member
  if (!is.null(v10_log)) v10_log$info(sprintf(
    "Expression-artifact clone isolation: clones=[%s] (n=%d) demoted=%d escape_exempt=%d",
    paste(expression_artifact_clones, collapse = ","),
    expression_artifact_clone_total, expression_artifact_demoted_n,
    expression_artifact_escape_n))

  list(meta = meta, z_aneu = z_aneu,
       z_aneu_for_classic_ctc = z_aneu_for_classic_ctc,
       z_aneu_for_unresolved = z_aneu_for_unresolved, z_dip = z_dip,
       confirmed_diploid = confirmed_diploid,
       presumed_diploid = presumed_diploid,
       unverified_diploid = unverified_diploid,
       expression_artifact_clones = expression_artifact_clones,
       expression_artifact_clone_total = expression_artifact_clone_total,
       expression_artifact_demoted_n = expression_artifact_demoted_n,
       expression_artifact_escape_n = expression_artifact_escape_n)
}
