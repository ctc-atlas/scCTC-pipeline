# =============================================================================
# R/report/classify/vetoes.R — B.3/B.5/B.6 artifact veto 注册表
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §3.3
#
# apply_artifact_vetoes() 把 run_v12_classification 的三个姐妹 veto
# （B.3 IFN-Imprinted / B.5 Inflammasome chr19 / B.6 Pan-Leuko Ref-Confirmed）
# 抽成一个函数。三者依次从 is_unresolved_immune_imprinted 桶里剔除 Numbat
# 假阳。compute_*_artifact_mask() 三个 helper 在 R/report/load.R（全局已 source）。
# 逐字节平移自 engine.R，逻辑一字未改 —— 逐字节回归由 tests/golden/ 网保证。
#
# 返回 named list：is_ifn_artifact / is_inflammasome_artifact /
#   is_panleuko_ref_confirmed / is_unresolved_immune_imprinted（被三连 veto 收窄后）。
# =============================================================================

apply_artifact_vetoes <- function(meta, sobj, sample_dir, v10_log,
                                  is_unresolved_immune_imprinted) {
  # === Option B.3: IFN-Imprinted Artifact veto ===============================
  # Reclassify IFN-driven CNV artifacts (Type-I IFN response → Numbat chr19
  # bamp / amp false positive). See compute_ifn_artifact_mask() helper +
  # docs/improvement/pan_leuko_v5_known_caveats.md §6.6.
  ifn_veto <- compute_ifn_artifact_mask(meta, sobj, sample_dir,
                                        base_mask = is_unresolved_immune_imprinted,
                                        v10_log = v10_log)
  is_ifn_artifact <- ifn_veto$is_artifact
  is_unresolved_immune_imprinted <- is_unresolved_immune_imprinted & !is_ifn_artifact

  # === Option B.5: Inflammasome chr19 Artifact veto ==========================
  # Sister veto targeting inflammasome / TLR / innate-immunity driven chr19
  # mono-specific gene cluster expression (different mechanism from B.3 but
  # same downstream Numbat false-positive). Applied AFTER B.3 so cells already
  # vetoed as IFN don't get double-counted. See §6.9 in caveats.
  inflam_veto <- compute_inflammasome_artifact_mask(meta, sobj, sample_dir,
                                                    base_mask = is_unresolved_immune_imprinted,
                                                    v10_log = v10_log)
  is_inflammasome_artifact <- inflam_veto$is_artifact
  is_unresolved_immune_imprinted <- is_unresolved_immune_imprinted & !is_inflammasome_artifact

  # === Option B.6: Pan-Leuko Ref-Confirmed Numbat Artifact veto ==============
  # Final sister-veto. Catches the residual Immune-Imprinted CNV+ cells whose
  # PanLeuko_Class (R/03 whole-transcriptome ML reference classifier) is
  # confidently a leukocyte type (Ref_T/NK/B/Monocyte/Neutrophil). These are
  # cells the strict-aMAD any_leuko cutoff missed but the broader R/03 ip=0.10
  # winner-takes-all test caught. Independent classifier evidence; safe because
  # all CTC variants are already_classified before guard_base.
  # 2026-05-17 refinement: cells in multi-segment Numbat clones (≥2 non-neu
  # CNV chromosomes) are LP-CTC candidates and exempted from B.6 veto — they
  # stay in Immune-Imprinted bucket for clinical review. See §6.10.
  panleuko_veto <- compute_panleuko_ref_confirmed_mask(meta, sample_dir,
                                                       base_mask = is_unresolved_immune_imprinted,
                                                       v10_log = v10_log)
  is_panleuko_ref_confirmed <- panleuko_veto$is_artifact
  is_unresolved_immune_imprinted <- is_unresolved_immune_imprinted & !is_panleuko_ref_confirmed

  list(
    is_ifn_artifact                = is_ifn_artifact,
    is_inflammasome_artifact       = is_inflammasome_artifact,
    is_panleuko_ref_confirmed      = is_panleuko_ref_confirmed,
    is_unresolved_immune_imprinted = is_unresolved_immune_imprinted
  )
}
