# =============================================================================
# R/report/classify/subtype_assign.R — Final_Subtype 赋值阶段
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §3.3
#
# assign_final_subtype() 把 run_v12_classification 的「Final_Subtype 赋值 +
# Classification_Audit 赋值 + Phase B DLD 中性粒审计」整段抽成一个函数。
# 逐字节平移自 R/report/classify/engine.R，逻辑一字未改 —— 逐字节回归由
# tests/golden/ 网保证。
#
# 这是「赋值阶段」（映射链 §6 步骤 I），不是门控：它消费各门控产出的掩码，
# 按 last-wins 优先级表写 meta$Final_Subtype / meta$Classification_Audit。
# **优先级即赋值行序**：14+ 行 meta$Final_Subtype[...] <- ... 的先后顺序是
# 载荷语义（B.3→B.5→B.6 override、numbat_residual 在 artifacts 之后等），
# 严禁重排。Phase B DLD 审计是赋值后的 Classification_Audit override，与
# 赋值阶段相邻，一并纳入本函数。
#
# 副作用契约：本函数 mutate 并返回 meta（赋值函数允许，区别于纯门控）；
# Phase B 段保留一条 v10_log$info。返回 named list：更新后的 meta + 三个
# dld_* 审计计数。
# 依赖（全局已 source）：`%||%`。
# =============================================================================

# 返回 named list：meta / dld_neu_refuted_cnv_total /
#   dld_neu_low_complexity_total / dld_neu_cnv_artifact_risk_total
assign_final_subtype <- function(meta,
    is_pmn_mdsc, is_m_mdsc, is_pla, is_caml, is_tic, is_chc, is_caf, is_cf,
    is_cec, is_tec, is_mgk, is_mctc, is_ctm, is_cloaked_ctc, is_naked_ctc,
    is_lp_ctc, is_unresolved_tumor, is_unresolved_immune_imprinted,
    is_unresolved_leukocyte_lineage, is_unresolved_numbat_residual,
    is_dbl, i_art, is_ctc,
    is_ifn_artifact, is_inflammasome_artifact, is_panleuko_ref_confirmed,
    canonical_neutrophil_hard_negative,
    thr, dip_noise_floor, v10_log) {

  # Final_Subtype assignment (priority order: last wins)
  meta$Final_Subtype[is_pmn_mdsc] <- "PMN-MDSC (Polymorphonuclear Suppressor)"
  meta$Final_Subtype[is_m_mdsc] <- "M-MDSC (Monocytic Suppressor)"
  meta$Final_Subtype[is_pla]  <- "PLA (Platelet-Leuko Aggregate)"
  meta$Final_Subtype[is_caml] <- "CAML (Phagocytic Macrophage)"
  meta$Final_Subtype[is_tic]  <- "TIC (Tumor-Immune Cluster)"
  meta$Final_Subtype[is_chc]  <- "CHC (Circulating Hybrid Cell)"
  meta$Final_Subtype[is_caf]  <- "CAF (Cancer Associated Fibroblast)"
  meta$Final_Subtype[is_cf]   <- "CF (Circulating Fibrocyte)"
  meta$Final_Subtype[is_cec]  <- "CEC (Circulating Endothelial Cell)"
  meta$Final_Subtype[is_tec]  <- "TEC (Tumor-derived Endothelial Cell)"
  meta$Final_Subtype[is_mgk]  <- "MGK (Megakaryocyte)"
  meta$Final_Subtype[is_mctc] <- "mCTC (Mesenchymal CTC)"
  meta$Final_Subtype[is_ctm]  <- "CTM (Circulating Tumor Microemboli)"
  meta$Final_Subtype[is_cloaked_ctc] <- "CTC-Cloaked (Platelet-Armored CTC)"
  meta$Final_Subtype[is_naked_ctc]   <- "CTC (Circulating Tumor Cell)"
  meta$Final_Subtype[is_lp_ctc]     <- "LP-CTC (Lineage-Plasticity)"
  meta$Final_Subtype[is_unresolved_tumor] <- "Tumor-like Unresolved (CNV+)"
  meta$Final_Subtype[is_unresolved_immune_imprinted] <- "Tumor-like Unresolved (CNV+, Immune-Imprinted)"
  meta$Final_Subtype[is_unresolved_leukocyte_lineage] <- "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)"
  meta$Final_Subtype[is_dbl & !is_caml & !is_chc & !is_tic & !is_pla & !is_cf & !is_ctm] <- "Technical Doublet (Discard)"
  meta$Final_Subtype[i_art & !is_ctc & !is_chc & !is_tic] <- "Skin/Squamous Contaminant (Discard)"
  meta$Final_Subtype[is_unresolved_numbat_residual] <- "Tumor-like Unresolved (CNV+, Lineage/QC-Limited)"
  # Option B: "Inflammatory Monocyte / IFN+" label — set AFTER all CNV+
  # Immune-Imprinted-derived labels so it cleanly overrides the prior
  # "Tumor-like Unresolved" label. Clinically informative: signals recent
  # vaccination / viral infection / autoimmunity rather than tumor.
  meta$Final_Subtype[is_ifn_artifact] <- "Inflammatory Monocyte / IFN+ (Non-CTC)"
  # Option B.5 label — applied AFTER B.3 so a cell can only be in one bucket.
  meta$Final_Subtype[is_inflammasome_artifact] <- "Inflammatory Monocyte / Innate+ (Non-CTC)"
  # Option B.6 label — applied AFTER B.3 + B.5 so the more specific
  # inflammation labels (IFN+ / Innate+) win when both apply.
  meta$Final_Subtype[is_panleuko_ref_confirmed] <- "Reference-Confirmed Leukocyte (Numbat Artifact)"

  meta$Classification_Audit <- "Background or diploid baseline"
  meta$Classification_Audit[meta$CNV_Verify_Status == "Refuted_Artifact"] <- "CNV-refuted candidate demoted to diploid/artifact background"
  meta$Classification_Audit[meta$CNV_Verify_Status == "Verified_Tumor"] <- "CNV-verified tumor-like cell retained for final lineage resolution"
  meta$Classification_Audit[is_unresolved_tumor] <- "CNV-verified tumor-like cell not captured by named lineage gates; retained as unresolved CNV+ tumor-like"
  meta$Classification_Audit[is_unresolved_immune_imprinted] <- "CNV-verified tumor-like cell with hema imprint retained as immune-imprinted unresolved CNV+ tumor-like; not counted as CTC"
  meta$Classification_Audit[is_unresolved_leukocyte_lineage] <- "Numbat/CNV-supported tumor-compartment cell with strict leukocyte-lineage signal; retained as leukocyte-lineage unresolved tumor-like, not counted as CTC"
  meta$Classification_Audit[is_unresolved_numbat_residual] <- "Numbat-supported tumor-compartment cell retained as lineage/QC-limited unresolved tumor-like; not counted as CTC"
  meta$Classification_Audit[is_ifn_artifact] <- "Inflammatory monocyte with Type-I IFN response signature; Numbat amp/bamp signal is most likely expression-driven from ISG cluster elevation (not real DNA-level CNV). Clinically meaningful as inflammation marker (recent vaccination / viral infection / autoimmunity) but excluded from CTC and tumor-like counts."
  meta$Classification_Audit[is_inflammasome_artifact] <- "Inflammatory monocyte with inflammasome / TLR / innate-immunity activation signature (NLRP3/TLR4/TREM1/AQP9 + S100A); Numbat chr19 amp/bamp signal is most likely expression-driven from monocyte-specific chr19 gene cluster (IFI30 + CEACAM cluster) elevation, not real DNA-level CNV. Clinically meaningful as innate-immune inflammation marker but excluded from CTC and tumor-like counts."
  meta$Classification_Audit[is_panleuko_ref_confirmed] <- "PanLeuko whole-transcriptome ML classifier (R/03 v5) confidently identifies this cell as a reference leukocyte type (Ref_T/NK/B/Monocyte/Neutrophil) via winner-takes-all axis at ip=0.10 with parent-lineage sanity. Cell does NOT meet LP-CTC dual-evidence bar (either single-segment Numbat clone OR CNV_Z_Score < 4.0) — typical expression-driven artifact pattern (e.g., chr19 bamp from leukocyte gene cluster). Cells with multi-segment Numbat clone AND CNV_Z >= 4.0 are exempted as LP-CTC candidates. Excluded from CTC and tumor-like counts; counted as Numbat artifact."
  meta$Classification_Audit[canonical_neutrophil_hard_negative] <- "Canonical neutrophil hard-negative: multi-marker neutrophil receptor/granule evidence with no coherent tumor/hybrid escape signal. CNV evidence is retained for audit but not consumed as malignant evidence."
  meta$Classification_Audit[meta$CNV_Verify_Override] <- paste0(
      "Override rescue applied after CNV verification veto",
      ifelse(nchar(meta$CNV_Verify_Override_Reason) > 0, paste0(" (", meta$CNV_Verify_Override_Reason, ")"), "")
  )

  # ======================================================================
  # Phase B audit: DLD-Activated Neutrophil-like CNV artifact-risk flags
  # docs/archive/improvement/DLD_activated_neutrophil_like_cells.md §5.4
  # Three per-sample counts for longitudinal baseline before Phase C
  # reference split. Zero classification impact (audit-only).
  # ======================================================================
  ip_phB        <- thr$identity_positive %||% 0.1
  i_neu_phB     <- (if ("Identity_Neutrophil" %in% colnames(meta)) meta[["Identity_Neutrophil"]] else rep(0, nrow(meta))) > ip_phB
  cnv_z_phB     <- if ("CNV_Z_Score"  %in% colnames(meta)) meta$CNV_Z_Score  else rep(0, nrow(meta))
  ncount_phB    <- if ("nCount_RNA"   %in% colnames(meta)) meta$nCount_RNA   else rep(Inf, nrow(meta))
  refuted_phB   <- meta$CNV_Verify_Status == "Refuted_Artifact"

  # 1. CNV-refuted neutrophil-like: Refuted_Artifact + neutrophil identity
  neu_refuted_mask <- i_neu_phB & refuted_phB

  # 2. Low-complexity neutrophil-like: neutrophil identity + nCount below sample median
  neu_low_complex_mask <- i_neu_phB & (ncount_phB < median(ncount_phB, na.rm = TRUE))

  # 3. High-InferCNV-burden neutrophil-like: refuted AND CNV_Z_Score above noise
  #    floor (0.5 = dip_noise_floor defined above); implies broad expression-CNV
  #    signal that was then corrected by Numbat.
  neu_artifact_risk_mask <- i_neu_phB & refuted_phB &
                            (!is.na(cnv_z_phB) & cnv_z_phB >= dip_noise_floor)

  dld_neu_refuted_cnv_total       <- sum(neu_refuted_mask,       na.rm = TRUE)
  dld_neu_low_complexity_total    <- sum(neu_low_complex_mask,    na.rm = TRUE)
  dld_neu_cnv_artifact_risk_total <- sum(neu_artifact_risk_mask,  na.rm = TRUE)

  # Refine Classification_Audit for neutrophil-refuted candidates so audit trail
  # distinguishes expression-CNV artifact from other refuted candidates.
  # Must apply AFTER the generic "Refuted_Artifact" line above.
  meta$Classification_Audit[neu_refuted_mask] <- paste0(
    "CNV-refuted neutrophil-like: Identity_Neutrophil high + Refuted_Artifact; ",
    "consistent with DLD-chip activation-compatible expression-CNV artifact, ",
    "not a malignant clone"
  )
  # Override rescue takes precedence even within the neutrophil-refuted group.
  meta$Classification_Audit[meta$CNV_Verify_Override & neu_refuted_mask] <- paste0(
    "Override rescue applied to CNV-refuted neutrophil-like cell",
    ifelse(nchar(meta$CNV_Verify_Override_Reason[meta$CNV_Verify_Override & neu_refuted_mask]) > 0,
           paste0(" (", meta$CNV_Verify_Override_Reason[meta$CNV_Verify_Override & neu_refuted_mask], ")"), "")
  )

  v10_log$info(sprintf(
    "Phase B DLD-neu artifact-risk audit: refuted_cnv=%d | low_complexity=%d | artifact_risk_total=%d",
    dld_neu_refuted_cnv_total, dld_neu_low_complexity_total, dld_neu_cnv_artifact_risk_total
  ))

  list(meta = meta,
       dld_neu_refuted_cnv_total       = dld_neu_refuted_cnv_total,
       dld_neu_low_complexity_total    = dld_neu_low_complexity_total,
       dld_neu_cnv_artifact_risk_total = dld_neu_cnv_artifact_risk_total)
}
