# =============================================================================
# R/report/classify/gates/lp_ctc.R — V14 §3.9 LP-CTC 克隆打捞门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_lp_ctc() 把 run_v12_classification 的「§3.9 克隆打捞协议」终末判据
# （LP-CTC 候选门 + 锚克隆交集）抽成纯门控函数。逐字节平移自 engine.R，
# 逻辑一字未改 —— 逐字节回归由 tests/golden/ 网保证。
#
# 方案 A 边界：锚克隆提取（has_numbat_clone 块的 tapply clone-purity 聚合 →
# anchor_malignant_clones + 一众审计标量）留 engine.R 编排层；候选审计变体
# （lp_ctc_candidate_no_clone / lp_ctc_im_neu_vetoed / immature_neu_clone_
# context 等）同样留编排层。门控只消费 lp_ctc_eligible / anchor_malignant_
# clones。lp_ctc_candidate_base 是门控内中间量，不外泄。
#
# guard_base 入参是 already_classified 重算「之前」的版本（engine.R Step 1
# 初版）；LP-CTC 后 engine.R 显式重算 already_classified | is_lp_ctc 与
# guard_base，再喂给 gate_unresolved。
#
# gate_xxx 约定（见 gates/mdsc.R）：入参全部显式传入，返回 named list of
# 逻辑向量。依赖（全局已 source）：safe_logical。
# =============================================================================

# 返回 named list：is_lp_ctc
gate_lp_ctc <- function(guard_base, any_hema_moat_v14a, v, dyn_thr_epi, i_ne,
                        is_immature_neu, numbat_clone,
                        lp_ctc_eligible, anchor_malignant_clones) {
  # V14a LP-CTC 候选门（含 immature-neu 排除 + clone purity gate）
  lp_ctc_candidate_base <- safe_logical(
    guard_base &
    any_hema_moat_v14a &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    !is.na(numbat_clone) &
    nzchar(numbat_clone)
  )

  is_lp_ctc <- if (lp_ctc_eligible) {
    safe_logical(
      lp_ctc_candidate_base &
      (numbat_clone %in% anchor_malignant_clones)
    )
  } else {
    safe_logical(rep(FALSE, length(numbat_clone)))
  }
  list(is_lp_ctc = is_lp_ctc)
}
