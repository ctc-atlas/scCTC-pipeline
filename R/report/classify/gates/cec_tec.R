# =============================================================================
# R/report/classify/gates/cec_tec.R — V12 §3.1 CEC/TEC 内皮门控
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §5.2
#
# gate_cec_tec() 把 run_v12_classification 的「§3.1 内皮通道分叉」终末判据
# （is_cec / is_tec 两个 safe_logical 赋值）抽成纯门控函数。逐字节平移自
# engine.R，逻辑一字未改 —— 逐字节回归由 tests/golden/ 网保证。
#
# 门控间依赖（DAG）：is_tec 读 !is_mgk —— 由编排层把 gate_mgk 产物 is_mgk
# 传入（accumulator 模式）。
#
# 方案 A 边界：endo_gold 5 基因物理 burden（layer_data I/O）、V12.4 正交
# CD45 剥离锁、endo_evidence OR 门、is_not_leuko_noise，以及配套 v10_log
# 审计全部留 engine.R 编排层；门控只消费 endo_evidence / is_not_leuko_noise。
# 门控后的 R2 EMT 软标记 / R4 CNV 灰区 / P3 置信度分层等审计同样留编排层。
#
# gate_xxx 约定（见 gates/mdsc.R）：入参全部显式传入，返回 named list of
# 逻辑向量。依赖（全局已 source）：safe_logical。
# =============================================================================

# 返回 named list：is_cec / is_tec
gate_cec_tec <- function(z_dip, z_aneu, endo_evidence, is_not_leuko_noise,
                         any_tumor, is_dbl, is_mgk) {
  # CEC 良性循环内皮细胞: 二倍体 + 内皮证据 (含非对称正交锁) + 屏蔽白细胞/上皮/伪影/浆细胞底色
  is_cec <- safe_logical(z_dip  & endo_evidence & is_not_leuko_noise & !any_tumor & !is_dbl)
  # TEC 肿瘤衍生内皮细胞: 非整倍体 + 内皮证据 (含非对称正交锁) + 屏蔽白细胞底色
  # 肿瘤干细胞分化为血管内皮 (血管拟态)，携带恶性核型，预示抗血管生成靶向药疗效
  is_tec <- safe_logical(z_aneu & endo_evidence & is_not_leuko_noise & !is_dbl & !is_mgk)
  list(is_cec = is_cec, is_tec = is_tec)
}
