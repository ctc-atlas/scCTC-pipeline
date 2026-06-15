# =============================================================================
# R/report/classify/gates/caml_pla.R — V12 §3.3 CAML + §3.4 PLA 融合体门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_caml() / gate_pla() 把 run_v12_classification 的「§3.3 CAML 巨噬吞噬
# 融合体」与「§3.4 血小板-白细胞聚集体 PLA」两段抽成纯门控函数。逐字节平移
# 自 R/report/classify/engine.R，逻辑一字未改 —— 逐字节回归由 tests/golden/
# 网保证。
#
# 门控间依赖（DAG）：gate_pla 读 !is_caml。is_caml 是上一门控的产物，故
# 编排层须先调 gate_caml、再把其 is_caml 传入 gate_pla（accumulator 模式）。
#
# gate_xxx 约定（见 gates/mdsc.R）：入参全部显式传入，返回 named list of
# 逻辑向量，无 I/O / 无 v10_log 副作用。
# 依赖（全局已 source）：safe_logical。
# =============================================================================

# §3.3 CAML：返回 named list（is_caml）
# caml_chimera_core 是门控内中间量，不外泄。
gate_caml <- function(z_dip, is_dbl, i_epi_chimera, i_ne_chimera,
                      has_hema_imprint, v) {
  # §3.3 CAML 巨噬吞噬融合体: 二倍体双胞 + 独立破上皮 AND 独立破髓/粒系
  # V14a: CAML 只使用 epi+NE chimera，不使用 SCLC-P/Y chimera。
  # chimera_tumor_hema_core（含 SCLC-P/Y）供 CHC/TIC/CTM 消费；CAML 语义是
  # "巨噬吞噬上皮碎片"，SCLC-P/Y 双胞场景走 CHC/TIC 通道，不应进 CAML。
  caml_chimera_core <- is_dbl & (i_epi_chimera | i_ne_chimera) & has_hema_imprint
  is_caml <- safe_logical(z_dip &
      ((caml_chimera_core & (v$mye >= v$neu) & (v$mye >= v$lym)) |
       (caml_chimera_core & (v$neu >  v$mye) & (v$neu >= v$lym))))
  list(is_caml = is_caml)
}

# §3.4 PLA：返回 named list（is_pla）。依赖 gate_caml 产物 is_caml。
gate_pla <- function(z_dip, is_chimera_pla_leuko, is_caml) {
  # §3.4 血小板-白细胞聚集体 (PLA): 二倍体双胞 + 血小板独立破限 AND 白细胞独立破限 (排 CAML)
  is_pla <- safe_logical(z_dip & is_chimera_pla_leuko & !is_caml)
  list(is_pla = is_pla)
}
