# =============================================================================
# R/report/classify/gates/unresolved.R — V12 §3.8 CNV+ 未定类底网门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_unresolved() 把 run_v12_classification 的「§3.8 CNV+ 未定类肿瘤样
# 细胞终极底网」四个掩码抽成纯门控函数。逐字节平移自 engine.R，逻辑一字
# 未改 —— 逐字节回归由 tests/golden/ 网保证。
#
# 重要前提：guard_base / already_classified 入参必须是 LP-CTC 后「重算过」
# 的干净版本（engine.R Step 4：already_classified | is_lp_ctc，再重算
# guard_base）。该重算是 engine.R 编排层的显式步骤，防止 LP-CTC 漏进
# is_unresolved_* 池。
#
# 方案 A 边界：unresolved_guard_* 审计标量留 engine.R 编排层；门控只产出
# 四个掩码。门控内 is_unresolved_numbat_residual 读其余三掩码是门控内依赖。
#
# gate_xxx 约定（见 gates/mdsc.R）：入参全部显式传入，返回 named list of
# 逻辑向量。依赖（全局已 source）：safe_logical。
# =============================================================================

# 返回 named list：is_unresolved_leukocyte_lineage / is_unresolved_immune_imprinted /
#   is_unresolved_tumor / is_unresolved_numbat_residual
gate_unresolved <- function(guard_base, z_aneu, already_classified,
                            any_leuko, any_hema_moat, has_hema_imprint,
                            i_art, i_ery, is_dbl, fatal_trash,
                            numbat_compartment) {
  is_unresolved_leukocyte_lineage <- safe_logical(guard_base & any_leuko)
  is_unresolved_immune_imprinted <- safe_logical(
      guard_base & !any_leuko & has_hema_imprint)
  is_unresolved_tumor <- safe_logical(
      z_aneu & !already_classified &
      !any_hema_moat & !i_art & !i_ery &
      !is_dbl & !fatal_trash)
  is_unresolved_numbat_residual <- safe_logical(
      z_aneu & !already_classified &
      numbat_compartment == "tumor" &
      !is_unresolved_tumor &
      !is_unresolved_immune_imprinted &
      !is_unresolved_leukocyte_lineage)
  list(is_unresolved_leukocyte_lineage = is_unresolved_leukocyte_lineage,
       is_unresolved_immune_imprinted = is_unresolved_immune_imprinted,
       is_unresolved_tumor = is_unresolved_tumor,
       is_unresolved_numbat_residual = is_unresolved_numbat_residual)
}
