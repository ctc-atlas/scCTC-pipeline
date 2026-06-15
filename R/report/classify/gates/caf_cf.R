# =============================================================================
# R/report/classify/gates/caf_cf.R — V12 §3.2 CAF/CF 基质门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_caf_cf() 把 run_v12_classification 的「§3.2 CAF/CF」终末判据（is_cf /
# is_caf 两个 safe_logical 赋值）抽成纯门控函数。逐字节平移自 engine.R，逻辑
# 一字未改 —— 逐字节回归由 tests/golden/ 网保证。
#
# 方案 A 边界：CAF_Imprint 专属基因 burden（counts 层 GetAssayData I/O）、
# stroma/plastic aMAD 动态阈值、以及配套 v10_log 审计，全部留在 engine.R
# 编排层；门控只消费其结果（has_caf_imprint / has_true_stromal_budget /
# dyn_thr_plastic 等），保持本函数无 I/O / 无副作用。
#
# gate_xxx 约定（见 gates/mdsc.R）：入参全部显式传入，返回 named list of
# 逻辑向量。依赖（全局已 source）：safe_logical。
# =============================================================================

# 返回 named list：is_cf / is_caf
gate_caf_cf <- function(z_dip, i_caf_core, i_epi, is_dbl, fatal_trash,
                        has_hema_imprint, dominates_immune,
                        has_true_stromal_budget, has_caf_imprint,
                        percent_plastic, dyn_thr_plastic) {
  # CF 循环纤维细胞: 非恶性生理修复态，有造血印记，骨架形变越过动态阈值
  # V12.5f 同步加 has_caf_imprint 防 percent.structural 1-UMI 碰瓷
  is_cf <- safe_logical(i_caf_core & has_hema_imprint & dominates_immune &
                        has_caf_imprint &
                        (percent_plastic > dyn_thr_plastic) & !i_epi)
  # CAF 肿瘤相关成纤维细胞: V12 补丁 z_dip 铁锁 — 防止 EMT-CTC 鸠占鹊巢
  # V12.5: 拆除 (Chimeric_Max <= dyn_thr_chimeric) 排他锁 — 几何乘数陷阱已废除;
  # dominates_immune (val_caf > pmax(val_mye, val_lym, val_neu, val_plt)) 已正交
  # 保障 CAF 基质主权碾压免疫底噪, 且 !is_dbl 排除跨界融合, 无需嵌合冰点.
  # V12.5f: 新增 has_caf_imprint (anchor-aMAD 硬锚) 补 percent.structural>0 硬底漏洞
  is_caf <- safe_logical(z_dip & i_caf_core & dominates_immune & has_true_stromal_budget &
                         has_caf_imprint &
                         !is_dbl & !fatal_trash)
  list(is_cf = is_cf, is_caf = is_caf)
}
