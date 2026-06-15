# =============================================================================
# R/report/classify/gates/ctc.R — V12 §3.6 MGK 拦截 + CTC 四亚型门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_mgk() / gate_ctc() 把 run_v12_classification 的「§3.6 CTC 异质性解构 +
# 巨核细胞拦截」抽成纯门控函数。逐字节平移自 engine.R，逻辑一字未改 ——
# 逐字节回归由 tests/golden/ 网保证。
#
# 门控间依赖（DAG）：is_ctc_base / is_ctm / is_mctc 均读 !is_mgk，故编排层
# 须先调 gate_mgk、再把 is_mgk 喂给 gate_ctc（accumulator 模式）。
# gate_ctc 内部 is_ctc 伞变量聚合 naked/cloaked/ctm/mctc 是门控内依赖。
#
# 方案 A 边界：§3.6 的 nFeature_RNA / dyn_thr_capacity（容量 aMAD 阈值）
# precompute 留 engine.R 编排层；门控只消费 dyn_thr_capacity 结果。
#
# gate_xxx 约定（见 gates/mdsc.R）：入参全部显式传入，返回 named list of
# 逻辑向量。依赖（全局已 source）：safe_logical。
# =============================================================================

# §3.6.0 MGK 巨核细胞拦截：返回 named list（is_mgk）
# dominates_plt 是门控内中间量，不外泄。
gate_mgk <- function(v, nFeature_RNA, dyn_thr_plt, dyn_thr_capacity,
                     tumor_identity_break, fatal_trash) {
  # §3.6.0 巨核细胞拦截 (MGK): 血小板标记主导 + 转录量突破白细胞极限 + 未越过上皮/NE红线
  # V14a Part B: dominates_plt 加入 SCLC-P/Y 和 Immature_Neu
  dominates_plt <- (v$plt > pmax(v$mye, v$lym, v$neu, v$epi, v$ne,
                                  v$sclc_p, v$sclc_y, v$im_neu))
  is_mgk <- safe_logical(
      (v$plt > dyn_thr_plt) & dominates_plt &
      (nFeature_RNA > dyn_thr_capacity) &
      !tumor_identity_break & !fatal_trash)
  list(is_mgk = is_mgk)
}

# §3.6 CTC 四亚型（naked/cloaked/CTM/mCTC）+ is_ctc 伞变量。依赖 gate_mgk 产物
# is_mgk。返回 named list：is_ctc_base / is_naked_ctc / is_cloaked_ctc /
#   is_ctm / is_mctc / is_ctc
gate_ctc <- function(z_aneu, is_dbl, fatal_trash, tumor_identity_break,
                     any_leuko, any_hema_moat, chimera_epi_hema_core,
                     i_ne, i_sclc_identity, is_mgk, v, dyn_thr_plt,
                     dyn_thr_epi, percent_plastic, dyn_thr_plastic) {
  # V14a Part B: CTC 扩展至 SCLC-P/Y 身份突破；保留 !any_leuko（有独立第二锚）
  is_ctc_base <- safe_logical(
      z_aneu & tumor_identity_break & !is_dbl & !any_leuko &
      !fatal_trash & !is_mgk)
  # Naked CTC: 无血小板粘附的纯净态
  is_naked_ctc   <- safe_logical(is_ctc_base & (v$plt <= dyn_thr_plt))
  # Cloaked CTC: 血小板包裹的免疫逃逸态
  is_cloaked_ctc <- safe_logical(is_ctc_base & (v$plt > dyn_thr_plt))

  # §3.6.2 循环肿瘤微栓子 (CTM): 同源恶性多胞胎 (恶性双胞但白细胞零破限)
  # V12.5: 拆除 (Chimeric_Max <= dyn_thr_chimeric) 排他锁 — 几何乘数陷阱已废除;
  # is_dbl + z_aneu 刻画"恶性多胞胎", !any_leuko 保障非跨界融合, 无需嵌合冰点.
  # V12.5d §3.6.2 绝缘墙: 真 CHC 双胞的免疫轴被上皮稀释后 any_leuko=FALSE,
  # 恰好落入 CTM 的 (z_aneu & is_dbl & i_epi & !any_leuko) 物理空间. 由于
  # Final_Subtype 优先级 last-wins 序 CHC(619) < CTM(626), 若不显式互斥,
  # 真 CHC 双胞会被 CTM 静默覆盖 (silent overwrite). 新增 !chimera_epi_hema_core
  # 显式隔离: 一旦细胞满足 is_dbl + i_epi_chimera + has_hema_imprint 的嵌合
  # 标志, 就强制退出 CTM 通道, 由 §3.5 CHC 专属通道归属. 此互斥锁仅影响
  # "同时命中两侧判据" 的细胞, 对纯恶性 CTM (has_hema_imprint=FALSE) 零影响.
  # V12.7 升级: !any_leuko → !any_hema_moat (双层免疫神盾); 当前 6-sample bench
  # delta=0 (纯未来防护: 真 CTM 的 is_dbl+i_epi 双硬锚 + chimera_epi_hema_core
  # 互斥锁已是强防线, 本升级为"对称防御"将单体/双胞 CTM 一并防护雾霾反渗)
  # V14a Part B: CTM 扩展至 SCLC-P/Y
  is_ctm <- safe_logical(
      z_aneu & tumor_identity_break & is_dbl & !any_hema_moat &
      !chimera_epi_hema_core &
      !fatal_trash & !is_mgk)

  # §3.6.3 纯间质化 CTC (mCTC): 上皮静默 + 白细胞静默 + 高骨架形变 + 恶性核型
  # 使用 !any_leuko 而非 !any_blood: 允许 mCTC 合法携带血小板铠甲 (血小板悖论修复)
  # V12.7 升级: !any_leuko → !any_hema_moat (双层免疫神盾) —
  # is_mctc 是 V12 最薄弱的恶性通道: 无 i_epi 锚 (v$epi <= dyn_thr_epi),
  # 仅靠 z_aneu + percent.plastic (间质塑性) 识别, 中性粒伪 z_aneu 偶发 VIM
  # 高时可破防. has_hema_imprint 刻意不含血小板基因, 完美继承血小板铠甲豁免权.
  # 当前 6-sample bench delta=0 (零当前 FN/FP), 是对"无上皮独立锚恶性通道"
  # 的必要未来防护
  # V14a Part B: mCTC 加 !i_sclc_identity（与 !i_ne 对称，防 SCLC-P/Y 被 mCTC 后覆盖）
  is_mctc <- safe_logical(
      z_aneu & (v$epi <= dyn_thr_epi) & !i_ne & !i_sclc_identity &
      !any_hema_moat &
      (percent_plastic > dyn_thr_plastic) &
      !is_dbl & !is_mgk & !fatal_trash)

  # 兼容伞变量: 下游统计/画图统一使用 is_ctc
  is_ctc <- is_naked_ctc | is_cloaked_ctc | is_ctm | is_mctc

  list(is_ctc_base = is_ctc_base, is_naked_ctc = is_naked_ctc,
       is_cloaked_ctc = is_cloaked_ctc, is_ctm = is_ctm, is_mctc = is_mctc,
       is_ctc = is_ctc)
}
