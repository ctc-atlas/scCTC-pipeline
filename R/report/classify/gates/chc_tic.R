# =============================================================================
# R/report/classify/gates/chc_tic.R — V12.5 §3.5 CHC/TIC 融合体门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_chc_tic() 把 run_v12_classification 的「§3.5 CHC/TIC 双支构架」整段
# （chimera 单体核 + winner-takes-all 方向分辨 + 双胞/单体并集）抽成纯门控
# 函数。逐字节平移自 R/report/classify/engine.R，逻辑一字未改 —— 逐字节回归
# 由 tests/golden/ 网保证。
#
# 门控间依赖（DAG 内部）：is_tic 读 !is_chc —— 二者均在本门控内一并派生，
# 故 is_tic 对 is_chc 的依赖是「门控内」依赖，调用方无需 accumulator。
#
# gate_xxx 约定（见 gates/mdsc.R）：入参全部显式传入，返回 named list of
# 逻辑向量，无 I/O / 无 v10_log 副作用。
# 依赖（全局已 source）：safe_logical。
# =============================================================================

# 返回 named list：chimera_epi_hema_single_core / is_chc_single / is_tic_single /
#   is_chc_double / is_chc / is_tic_double / is_tic
gate_chc_tic <- function(z_aneu, z_dip, is_dbl, fatal_trash,
                         i_epi_chimera, i_ne_chimera, has_hema_imprint, any_leuko,
                         is_chimera_epi_mye, is_chimera_epi_neu, is_chimera_epi_lym,
                         v) {
  chimera_tumor_hema_single_core <- safe_logical(
      z_aneu & !is_dbl & (i_epi_chimera | i_ne_chimera) & has_hema_imprint & any_leuko &
      !fatal_trash)
  # SNAPSHOT 别名 (向后兼容，修改 chimera_tumor_hema_single_core 后必须同步)
  chimera_epi_hema_single_core <- chimera_tumor_hema_single_core
  # 方向分辨 (winner-takes-all on mye / neu vs lym): 与双胞架构对称
  is_chc_single <- safe_logical(
      chimera_epi_hema_single_core & (pmax(v$mye, v$neu) >= v$lym))
  is_tic_single <- safe_logical(
      chimera_epi_hema_single_core & (v$lym > pmax(v$mye, v$neu)))

  # §3.5 CHC: 双胞 (pre-fusion 共包裹) | 单体 (post-fusion 融合完成)
  is_chc_double <- safe_logical(z_aneu & (is_chimera_epi_mye | is_chimera_epi_neu))
  is_chc <- safe_logical(is_chc_double | is_chc_single)
  # §3.5 TIC: 双胞 lym | 单体 lym (互斥 CHC, 方向 winner-takes-all 统一)
  is_tic_double <- safe_logical(z_aneu & is_chimera_epi_lym)
  is_tic <- safe_logical((is_tic_double | is_tic_single) & !is_chc)

  list(chimera_epi_hema_single_core = chimera_epi_hema_single_core,
       is_chc_single = is_chc_single, is_tic_single = is_tic_single,
       is_chc_double = is_chc_double, is_chc = is_chc,
       is_tic_double = is_tic_double, is_tic = is_tic)
}
