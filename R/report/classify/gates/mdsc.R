# =============================================================================
# R/report/classify/gates/mdsc.R — V12 §3.7 MDSC 抑制天平门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_mdsc() 把 run_v12_classification 的「MDSC 髓源性抑制细胞抑制天平分析」
# 整段抽成一个纯门控函数。逐字节平移自 R/report/classify/engine.R，逻辑一字
# 未改 —— 逐字节回归由 tests/golden/ 网保证。
#
# 这是 Step 5-6（门控纯函数化）的第一个门控：MDSC 通道无门控间依赖、无 I/O、
# 无 v10_log 副作用，最适合作为 gate_xxx() 函数签名/返回形状的样板。
#
# 门控函数规范（§5.2）：
#   - 入参全部显式传入，禁止读全局变量（get_dynamic_threshold 是全局已 source
#     的纯 helper，不算状态）
#   - 返回 named list of logical vectors，调用方按名解包
#   - 无副作用：不写 meta、不做 I/O、不打日志（审计计数由编排层从掩码派生）
# 依赖（全局已 source）：get_dynamic_threshold。
# =============================================================================

# 返回 named list：is_mdsc_base / is_m_mdsc / is_pmn_mdsc
gate_mdsc <- function(meta, layer_data, v, z_dip, i_mye, i_neu,
                      anchor_mask, dominates_plasma) {
  burden_suppress <- rep(0, nrow(meta))
  burden_inflam <- rep(0, nrow(meta))
  hla_presentation <- rep(0, nrow(meta))

  valid_sup <- intersect(c("TGFB1", "IL10", "ARG1", "VEGFA", "IDO1"), rownames(layer_data))
  valid_inf <- intersect(c("TNF", "IL1B", "CXCL8", "CCL2", "IFNG"), rownames(layer_data))
  valid_hla <- grep("^HLA-DR|^HLA-DQ|^HLA-DP", rownames(layer_data), value = TRUE)

  diploid_immune <- which(z_dip & (i_mye | i_neu))
  is_mdsc_base <- rep(FALSE, nrow(meta))
  is_m_mdsc <- rep(FALSE, nrow(meta))
  is_pmn_mdsc <- rep(FALSE, nrow(meta))

  if (length(diploid_immune) > 0) {
      if (length(valid_sup) > 0) burden_suppress[diploid_immune] <- colSums(as.matrix(layer_data[valid_sup, diploid_immune, drop=FALSE]))
      if (length(valid_inf) > 0) burden_inflam[diploid_immune] <- colSums(as.matrix(layer_data[valid_inf, diploid_immune, drop=FALSE]))
      if (length(valid_hla) > 0) hla_presentation[diploid_immune] <- colSums(as.matrix(layer_data[valid_hla, diploid_immune, drop=FALSE]))
      dyn_thr_suppress <- get_dynamic_threshold(burden_suppress, anchor_mask, n_mads = 3)  # MDSC: lower mads intentional
      is_mdsc_base[diploid_immune] <- (burden_suppress[diploid_immune] > burden_inflam[diploid_immune]) &
                                      (burden_suppress[diploid_immune] > dyn_thr_suppress) &
                                      !dominates_plasma[diploid_immune]
  }

  mdsc_cells <- which(is_mdsc_base)
  if(length(mdsc_cells) > 0) {
      idx_m <- mdsc_cells[(v$mye[mdsc_cells] > v$neu[mdsc_cells]) & (burden_suppress[mdsc_cells] > hla_presentation[mdsc_cells])]
      is_m_mdsc[idx_m] <- TRUE
      idx_pmn <- mdsc_cells[(v$neu[mdsc_cells] > v$mye[mdsc_cells]) & !(mdsc_cells %in% idx_m)]
      is_pmn_mdsc[idx_pmn] <- TRUE
  }

  list(is_mdsc_base = is_mdsc_base, is_m_mdsc = is_m_mdsc, is_pmn_mdsc = is_pmn_mdsc)
}
