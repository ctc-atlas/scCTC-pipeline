# ==============================================================================
# R/08_clinical_report.R  —  V12 稀有细胞终末分类 & 临床报告生成器
# ==============================================================================
# 架构概览 (参见 docs/rare_cell_strategy_v13.md — V13 current baseline;
#            历史演进见 docs/rare_cell_strategy_v12.md §6 V12 Chronology):
#   Phase 1  load_sample_data()       — 加载 Seurat 对象、计算基质代谢配额、
#                                        提取 11 轴谱系打分 (§1.1)、合并 CNV 结果
#   Phase 2  run_v12_classification()  — V12 分类引擎：aMAD 动态阈值 (§1.1) →
#                                        几何嵌合指数 (§3 前置) → 14 种终末分类门控
#                                        (CEC/TEC/CAF/CF/CAML/CHC/TIC/CTC 5 亚型/
#                                         CNV+未定类/MGK/MDSC 2 亚型/PLA) (§3.1-3.8)
#   Phase 3  profile_hallmarks()       — 12 大癌症标志物下游表型剖析 (§4)
#   Phase 4  build_report_pdf()        — 8 页临床 PDF 报告
#   Orchestr generate_report()         — 薄编排层
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(gridExtra)
  library(showtext)
  library(mclust)
  library(grid)
  library(gtable)
  library(cowplot)
  library(reshape2)
  library(stringr)
})

local({
  font_dir <- file.path(Sys.getenv("SCRNA_REPO_ROOT", normalizePath(".")), "assets", "fonts")
  font_add("notosans",
           regular  = file.path(font_dir, "NotoSansSC-Regular.ttf"),
           bold     = file.path(font_dir, "NotoSansSC-Bold.ttf"))
})
showtext_auto()

source("scripts/init_pipeline.R")
source("R/detectors/load_detectors.R")   # 检测器 + 融合 + writeback_to_meta（映射链 [C][D][E]）
source("R/classification_state.R")        # derive_z_aneu + make_classification_state（映射链 [F]）

# Step 4 机械拆分：R/08 各功能块迁入 R/report/（§9 Step 4 / §3.3）。
source("R/report/shared_thresholds.R")   # safe_logical / read_numbat_* / get_dynamic_threshold
source("R/report/hallmarks.R")           # profile_hallmarks（Phase 3）
source("R/report/pseudobulk.R")          # pseudobulk diagnostic helpers（Page 7c）
source("R/report/load.R")                # load_sample_data + artifact masks（Phase 1）
source("R/report/classify/cnv_consumption.R")  # consume_cnv_evidence（Step 5）
source("R/report/classify/anchors.R")    # derive_anchors（Step 5）
source("R/report/classify/vetoes.R")     # apply_artifact_vetoes（Step 5）
source("R/report/classify/gates/mdsc.R")    # gate_mdsc（Step 5-6）
source("R/report/classify/gates/chc_tic.R") # gate_chc_tic（Step 5-6）
source("R/report/classify/gates/caml_pla.R")# gate_caml / gate_pla（Step 5-6）
source("R/report/classify/gates/caf_cf.R")  # gate_caf_cf（Step 5-6）
source("R/report/classify/gates/ctc.R")     # gate_mgk / gate_ctc（Step 5-6）
source("R/report/classify/gates/cec_tec.R") # gate_cec_tec（Step 5-6）
source("R/report/classify/gates/lp_ctc.R")  # gate_lp_ctc（Step 5-6）
source("R/report/classify/gates/unresolved.R") # gate_unresolved（Step 5-6）
source("R/report/classify/subtype_assign.R")   # assign_final_subtype（Step 5-6）
source("R/report/classify/engine.R")     # run_v12_classification（Phase 2）
source("R/report/pdf/build.R")           # build_report_pdf（Phase 4）

# --- Numbat single-segment artifact refute (B2) ---
# Final_Subtype values that represent a CONFIRMED malignant cell (real CNV that
# survived final-subtype assignment). Single-segment expression-CNV artifacts on
# healthy donors (e.g. chr11/chr19 leukocyte gene-cluster bamp/amp) demote to
# "Reference-Confirmed Leukocyte (Numbat Artifact)" / "Inflammatory Monocyte / IFN+"
# / "Innate+" / "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)" etc. and are NOT in
# this set — so cnv_class_*_malignant_n excludes them while raw cnv_class_*_n
# (observational evidence counts) are left unchanged.
.CONFIRMED_MALIGNANT_SUBTYPES <- c(
  "CTC (Circulating Tumor Cell)",
  "mCTC (Mesenchymal CTC)",
  "CTM (Circulating Tumor Microemboli)",
  "CTC-Cloaked (Platelet-Armored CTC)",
  "LP-CTC (Lineage-Plasticity)"
)

dict_vocab <- list(
  ctc = "循环肿瘤细胞",
  chc = "循环杂交细胞",
  caml = "肿瘤巨噬细胞融合体",
  caf = "肿瘤相关成纤维细胞",
  cec = "循环内皮细胞",
  tec = "肿瘤衍生内皮细胞",
  null_ctc = "CNV+未定类肿瘤样细胞",
  pla = "微血栓聚集体",
  m_mdsc = "单核髓源性抑制细胞",
  pmn_mdsc = "多形核髓源性抑制细胞",
  discard = "质控拦截与技术废弃数据",
  debris = "异常高致密碎片",
  rbc_plt = "红细胞/血小板混杂污染",
  skin = "表皮鳞状细胞污染",
  low_depth = "极低深度测序枯竭",
  wbc = "常规白细胞基线",
  neutro = "中性粒细胞"
)

# ==============================================================================
# Orchestrator: V12 报告生成编排入口
# ==============================================================================
generate_report <- function(sid) {
  env <- init_sample(sid, "M08_ClinicalReport")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  dir.create(file.path(sample_dir, "reports"), showWarnings = FALSE, recursive = TRUE)
  v10_log$info(sprintf("启动 V12 临床液态活检综合报告 — 样本 %s", sid))
  write_strategy_audit(sid, "M08_ClinicalReport", "report_start", list(
    out_dir = config$out_dir,
    docs = config$docs_contract$strategy_docs,
    runtime_notes = config$runtime_notes
  ))

  d <- load_sample_data(sid, sample_dir, v10_log)
  if (is.null(d)) return()

  cls <- run_v12_classification(d, config, v10_log, sample_dir = sample_dir)
  nb_summary <- read_numbat_summary(sample_dir)

  # V12.2: 完整的 14 类终末分类计数 + 动态阈值快照
  # 供 scripts/benchmark_summarize.py 直接消费, 不需要 parse PDF
  write_strategy_audit(sid, "M08_ClinicalReport", "classification_complete", list(
    retained_cells = nrow(cls$meta),
    # CTC 伞变量 + 4 亚型分项
    ctc_total = cls$v_ctc,
    ctc_naked = cls$v_naked,
    ctc_cloaked = cls$v_cloak,
    ctm_total = cls$v_ctm,
    mctc_total = cls$v_mctc,
    # V14 LP-CTC (谱系可塑性CTC, 不并入 CTC 伞变量)
    lp_ctc_total = cls$v_lp_ctc %||% 0L,
    lp_ctc_eligible = as.logical(cls$lp_ctc_eligible %||% FALSE),
    lp_ctc_anchor_clone_ids = paste(cls$anchor_malignant_clones %||% character(0), collapse = ","),
    # V14 NE 轴诊断字段
    dyn_thr_ne = round(cls$dyn_thr_ne %||% NA_real_, 4),
    dyn_thr_ne_chimera = round(cls$dyn_thr_ne_chimera %||% NA_real_, 4),
    i_ne_total = as.integer(cls$i_ne_total %||% 0L),
    i_ne_chimera_total = as.integer(cls$i_ne_chimera_total %||% 0L),
    # V12.1 Unresolved-CNV+ (独立计数, 不并入 CTC)
    unresolved_tumor_total = cls$v_unresolved,
    unresolved_immune_imprinted_total = cls$v_unresolved_immune_imprinted,
    unresolved_leukocyte_lineage_total = cls$v_unresolved_leukocyte_lineage,
    unresolved_numbat_residual_total = cls$v_unresolved_numbat_residual,
    # Option B.3: Inflammatory Monocyte / IFN+ (Type-I IFN driver).
    inflammatory_ifn_monocyte_total = cls$v_ifn_artifact %||% 0L,
    # Option B.5: Inflammatory Monocyte / Innate+ (inflammasome / TLR / innate
    # immunity driver; chr19 mono-specific gene cluster expression triggers
    # Numbat false amp/bamp).
    inflammatory_innate_monocyte_total = cls$v_inflammasome_artifact %||% 0L,
    # Option B.6: Reference-Confirmed Leukocyte (PanLeuko_Class ∈ Ref_* classifier
    # confirmation; cells failed strict-aMAD any_leuko but passed R/03 v5
    # winner-takes-all ip=0.10 test). NOT inflammation-driven.
    reference_confirmed_leukocyte_total = cls$v_panleuko_ref_confirmed %||% 0L,
    # Sample-level Hyper_Inflammation flag: fires when COMBINED B.3 + B.5
    # artifact load ≥ 10 cells. B.6 does NOT contribute (Ref-Leuko cells have
    # no inflammation signature; flag tracks IFN/Innate activity specifically).
    hyper_inflammation_sample_flag = ((cls$v_ifn_artifact %||% 0L) +
                                       (cls$v_inflammasome_artifact %||% 0L)) >= 10,
    unresolved_guard_trimmed = cls$unresolved_guard_trimmed,
    unresolved_guard_blocked_by_any_leuko = as.integer(cls$unresolved_guard_blocked_by_any_leuko %||% 0L),
    unresolved_guard_visible_by_any_leuko = as.integer(cls$unresolved_guard_visible_by_any_leuko %||% 0L),
    # V12.7 §3.8 双层免疫神盾拆分审计 — 幻觉与污染监控雷达
    # by_any_leuko  高 → 环境 ambient 污染 / 免疫活化碰瓷 (V12.1 strict-aMAD 层)
    # by_hema_imprint 高 → CNV 验证粒/淋 z_aneu 幻觉 (V12.7 winner-takes-all 层)
    unresolved_guard_trimmed_by_any_leuko   = as.integer(cls$unresolved_guard_trimmed_by_any_leuko   %||% 0L),
    unresolved_guard_trimmed_by_hema_imprint = as.integer(cls$unresolved_guard_trimmed_by_hema_imprint %||% 0L),
    # 其余 10 种终末类
    chc_total = cls$v_chc,
    tic_total = cls$v_tic,
    caml_total = cls$v_caml,
    pla_total = cls$v_pla,
    caf_total = cls$v_caf,
    cf_total = cls$v_cf,
    cec_total = cls$v_cec,
    tec_total = cls$v_tec,
    mgk_total = cls$v_mgk,
    m_mdsc_total = cls$v_m_mdsc,
    pmn_mdsc_total = cls$v_pmn,
    # 技术/伪影 + 背景
    technical_doublet_total = cls$v_dbl,
    artifact_total = cls$v_art,
    background_wbc = cls$background,
    # 关键动态阈值
    dyn_thr_epi = round(cls$dyn_thr_epi, 4),
    dyn_thr_mye = round(cls$dyn_thr_mye, 4),
    dyn_thr_caf = round(cls$dyn_thr_caf, 4),
    # V13 §3 嵌合 aMAD: epi 保持弱档; plt 可独立收紧并叠加 platelet burden 锁
    mads_chimera        = cls$mads_chimera,
    mads_plt_chimera    = cls$mads_plt_chimera,
    dyn_thr_epi_chimera = round(cls$dyn_thr_epi_chimera, 4),
    dyn_thr_plt_chimera = round(cls$dyn_thr_plt_chimera, 4),
    dyn_thr_plt_burden  = round(cls$dyn_thr_plt_burden, 4),
    pla_burden          = cls$pla_burden_cfg,
    dyn_thr_endo_gold = round(cls$dyn_thr_endo_gold, 4),
    endo_gold = cls$endo_gold_cfg,
    dyn_thr_stroma_burden = round(cls$dyn_thr_stroma_burden, 4),
    stroma_burden = cls$stroma_burden_cfg,
    # V12.3 §3.1 内皮 OR 门 + 血小板悖论修复 — 证据来源诊断
    # 供基准面板纵向监控: OR 门放宽后 burden-only / UCell-only 的分布变化,
    # 以及血小板悖论修复 (!any_leuko 替代 !any_blood) 的新增 CEC/TEC 数量.
    cec_by_burden_only   = cls$cec_by_burden_only,
    cec_by_ucell_only    = cls$cec_by_ucell_only,
    cec_by_both          = cls$cec_by_both,
    cec_platelet_carried = cls$cec_platelet_carried,
    tec_by_burden_only   = cls$tec_by_burden_only,
    tec_by_ucell_only    = cls$tec_by_ucell_only,
    tec_by_both          = cls$tec_by_both,
    tec_platelet_carried = cls$tec_platelet_carried,
    # V12.4 §3.1 正交 CD45 物理剥离锁 — 拦截亚阈值白细胞的数量
    # 零参数反向投票 (burden_endo_gold > burden_strict_leuko)
    # 健康对照上应显著 (亚阈值白细胞 FP 被清除), 癌症样本上应很小 (真 CEC 本就碾压).
    strict_leuko_genes       = cls$strict_leuko_genes,
    cec_leuko_burden_vetoed  = cls$cec_leuko_burden_vetoed,
    tec_leuko_burden_vetoed  = cls$tec_leuko_burden_vetoed,
    cec_emt_flagged          = cls$cec_emt_flagged %||% 0L,
    cec_cnv_grayzone         = cls$cec_cnv_grayzone %||% 0L,
    endo_gold_collapsed      = cls$endo_gold_collapsed %||% FALSE,
    # P3: z_dip 置信度分层计数
    cec_conf_confirmed       = cls$cec_conf_confirmed  %||% 0L,
    cec_conf_presumed        = cls$cec_conf_presumed   %||% 0L,
    cec_conf_unverified      = cls$cec_conf_unverified %||% 0L,
    # V12.5 §3 正交界碑 — 融合体拓扑监控 (取代 V11 几何嵌合指数 + dyn_thr_chimeric)
    # 供基准面板纵向追踪 4 种正交嵌合标记总数:
    #   - chimera_epi_mye / neu / lym: 上皮 × 髓/粒/淋 正交破限的物理双胞数
    #   - chimera_pla_leuko: 血小板 × 白细胞 正交破限的物理双胞数 (PLA 候选池)
    # 健康对照 4 项均应近零; 胸水/术后炎症样本 mye/neu 可上升 (CAML 候选);
    # 重症感染样本 pla_leuko 可上升 (炎性血栓); 肺癌样本 epi_mye/neu 为 CHC/CAML
    # 的物理上限 (最终 CAML/CHC 计数受 z_dip / z_aneu 二分拆分).
    chimera_epi_mye_total   = sum(cls$is_chimera_epi_mye, na.rm = TRUE),
    chimera_epi_neu_total   = sum(cls$is_chimera_epi_neu, na.rm = TRUE),
    chimera_epi_lym_total   = sum(cls$is_chimera_epi_lym, na.rm = TRUE),
    chimera_pla_leuko_pre_burden_total = sum(cls$is_chimera_pla_leuko_pre_burden, na.rm = TRUE),
    chimera_pla_leuko_total = sum(cls$is_chimera_pla_leuko, na.rm = TRUE),
    chimera_pla_leuko_burden_vetoed = as.integer(cls$pla_burden_vetoed %||% 0L),
    pla_burden_positive_total = sum(cls$i_plt_burden, na.rm = TRUE),
    # V12.5c CHC/TIC 双支构架 (double = 双胞 pre-fusion, single = 单体 post-fusion)
    chimera_epi_hema_single_total = sum(cls$chimera_epi_hema_single_core, na.rm = TRUE),
    chc_double_total = sum(cls$is_chc_double, na.rm = TRUE),
    chc_single_total = sum(cls$is_chc_single, na.rm = TRUE),
    tic_double_total = sum(cls$is_tic_double & !cls$is_chc, na.rm = TRUE),
    tic_single_total = sum(cls$is_tic_single & !cls$is_chc, na.rm = TRUE),
    # V12.5d L2 Hema_Imprint 诊断 — 1-UMI 雾霾风险追踪
    # hema_imprint_dist: 全样本每细胞在 5 基因中 > 0 的基因数分布 (0/1/2/3/4/5)
    #   - 单 UMI 雾霾信号 = dist[2] / sum(has_hema_imprint) (仅 1 基因阳性的占比)
    #   - 正常 CAML / 真 WBC 应多基因共表达, 1-基因占比高 = 雾霾污染风险高
    # hema_imprint_genes_present: 本批次实际参与评分的基因 (dropout 剔除后)
    hema_imprint_genes_present       = cls$hema_imprint_genes_present,
    hema_imprint_dist_0              = as.integer(cls$hema_imprint_dist["0"]),
    hema_imprint_dist_1              = as.integer(cls$hema_imprint_dist["1"]),
    hema_imprint_dist_2              = as.integer(cls$hema_imprint_dist["2"]),
    hema_imprint_dist_3              = as.integer(cls$hema_imprint_dist["3"]),
    hema_imprint_dist_4              = as.integer(cls$hema_imprint_dist["4"]),
    hema_imprint_dist_5              = as.integer(cls$hema_imprint_dist["5"]),
    hema_imprint_positive_total      = sum(cls$has_hema_imprint, na.rm = TRUE),
    # 单基因触发占比 (在 has_hema_imprint=TRUE 的细胞里, 仅 1 基因 > 0 的比例).
    # 高 = 雾霾主导; 低 = 真正多基因共表达 imprint 主导.
    hema_imprint_single_gene_trigger = sum(
        cls$has_hema_imprint & (cls$hema_imprint_n_positive_genes == 1),
        na.rm = TRUE),
    # 在单体嵌合候选 (chimera_epi_hema_single_core) 里单基因触发的占比 —
    # 真正关注的风险子集: 如果 chc_single_total > 0 但其中全是 single_gene_trigger,
    # 说明救援可能是雾霾假阳, 需升级 L3 基因清单或 L4 硬核 burden >= 3 底线.
    chimera_single_core_single_gene_trigger = sum(
        cls$chimera_epi_hema_single_core & (cls$hema_imprint_n_positive_genes == 1),
        na.rm = TRUE),
    # V12.6 T1 L2+ 扩展: 单基因触发按基因拆解 (纯审计, 零运行时回归)
    # 语义: 落入 hema_imprint_single_gene_trigger 伞中, 仅该基因 > 0 的细胞数
    # 风险指引:
    #   _PTPRC / _CD14 / _ITGAM 偏高 → 成熟白细胞雾霾污染 (符合预期的"真白"信号)
    #   _CD34  偏高 → 干祖/内皮共享基因误触发, 提示 TEC/CEC 亚群进入 Hema_Imprint=TRUE
    #   _CXCR4 偏高 → 干祖/肿瘤共表达基因误触发, 提示 CTC/CTM 可能挂上造血印记
    # chimera_single_core_* 族: 下钻到 CHC 单体救援候选子集, 核心高危视窗
    hema_single_trigger_global_PTPRC  = as.integer(cls$hema_single_gene_trigger_by_gene[["PTPRC"]]$global  %||% 0L),
    hema_single_trigger_global_CD34   = as.integer(cls$hema_single_gene_trigger_by_gene[["CD34"]]$global   %||% 0L),
    hema_single_trigger_global_CD14   = as.integer(cls$hema_single_gene_trigger_by_gene[["CD14"]]$global   %||% 0L),
    hema_single_trigger_global_ITGAM  = as.integer(cls$hema_single_gene_trigger_by_gene[["ITGAM"]]$global  %||% 0L),
    hema_single_trigger_global_CXCR4  = as.integer(cls$hema_single_gene_trigger_by_gene[["CXCR4"]]$global  %||% 0L),
    chimera_single_core_single_trigger_PTPRC = as.integer(cls$hema_single_gene_trigger_by_gene[["PTPRC"]]$chimera_single_core %||% 0L),
    chimera_single_core_single_trigger_CD34  = as.integer(cls$hema_single_gene_trigger_by_gene[["CD34"]]$chimera_single_core  %||% 0L),
    chimera_single_core_single_trigger_CD14  = as.integer(cls$hema_single_gene_trigger_by_gene[["CD14"]]$chimera_single_core  %||% 0L),
    chimera_single_core_single_trigger_ITGAM = as.integer(cls$hema_single_gene_trigger_by_gene[["ITGAM"]]$chimera_single_core %||% 0L),
    chimera_single_core_single_trigger_CXCR4 = as.integer(cls$hema_single_gene_trigger_by_gene[["CXCR4"]]$chimera_single_core %||% 0L),
    # V12.5f §3.2.1 L2 CAF_Imprint 诊断 — anchor-aMAD 硬物理锚追踪
    # caf_imprint_dist_k: 全样本每细胞在 6 基因 (DCN/LUM/POSTN/PDGFRA/PDGFRB/THY1)
    #   中 > 0 的基因数分布 (k=0..6). 单基因占比高 → 雾霾/泛谱哄抬风险.
    # caf_imprint_genes_present: 本批次实际参与评分的基因 (dropout 剔除后).
    # dyn_thr_caf_imprint: 本批次 anchor-aMAD 天花板 (percent.caf_specific %);
    #   anchor=0 → 天花板=0, 要求 pct>0 严格不等式, 自动拒 HeLa 型 FP.
    # caf_imprint_positive_total: has_caf_imprint=TRUE 总数 (后续 is_caf/is_cf
    #   的潜在容量上限).
    # caf_imprint_single_gene_trigger: 仅 1 基因触发通过的细胞数. 高 = 未来
    #   需升级 L3 基因列表 (剔除 THY1) 或 L4 burden>=k 多基因底线.
    # caf_single_gene_trigger_in_caf: 最终被判 CAF 的细胞里单基因触发数 —
    #   这是核心警报信号, >0 表示实际运行时有 CAF 依赖单锚点通过, 需关注.
    caf_imprint_genes_present        = cls$caf_imprint_genes_present,
    dyn_thr_caf_imprint              = round(cls$dyn_thr_caf_imprint, 6),
    caf_imprint_dist_0               = as.integer(cls$caf_imprint_dist["0"]),
    caf_imprint_dist_1               = as.integer(cls$caf_imprint_dist["1"]),
    caf_imprint_dist_2               = as.integer(cls$caf_imprint_dist["2"]),
    caf_imprint_dist_3               = as.integer(cls$caf_imprint_dist["3"]),
    caf_imprint_dist_4               = as.integer(cls$caf_imprint_dist["4"]),
    caf_imprint_dist_5               = as.integer(cls$caf_imprint_dist["5"]),
    caf_imprint_dist_6               = as.integer(cls$caf_imprint_dist["6"]),
    caf_imprint_positive_total       = sum(cls$has_caf_imprint, na.rm = TRUE),
    caf_imprint_single_gene_trigger  = sum(
        cls$has_caf_imprint & (cls$caf_imprint_n_positive_genes == 1L),
        na.rm = TRUE),
    caf_single_gene_trigger_in_caf   = sum(
        cls$is_caf & (cls$caf_imprint_n_positive_genes == 1L),
        na.rm = TRUE),
    # V14a Part A audit fields
    dyn_thr_im_neu                   = round(cls$dyn_thr_im_neu %||% NA_real_, 4),
    im_neu_anchor_median             = round(cls$im_neu_anchor_median %||% NA_real_, 4),
    im_neu_anchor_mad                = round(cls$im_neu_anchor_mad %||% NA_real_, 4),
    i_immature_neu_total             = as.integer(cls$i_immature_neu_total %||% 0L),
    canonical_neutrophil_positive_total = as.integer(cls$canonical_neutrophil_positive_total %||% 0L),
    canonical_neutrophil_hard_negative_total = as.integer(cls$canonical_neutrophil_hard_negative_total %||% 0L),
    neutrophil_tumor_escape_total = as.integer(cls$neutrophil_tumor_escape_total %||% 0L),
    cnv_not_evaluated_canonical_neutrophil_total = as.integer(cls$cnv_not_evaluated_canonical_neutrophil_total %||% 0L),
    i_ery_total                      = as.integer(cls$i_ery_total %||% 0L),
    erythroid_marker_set_present     = cls$erythroid_marker_set_present %||% "",
    pct_immature_neu                 = round(cls$pct_immature_neu %||% 0, 3),
    lp_ctc_im_neu_vetoed             = as.integer(cls$lp_ctc_im_neu_vetoed %||% 0L),
    lp_ctc_purity_gated_candidates   = as.integer(cls$lp_ctc_purity_gated_candidates %||% 0L),
    anchor_clone_count_total         = as.integer(cls$anchor_clone_count_total %||% 0L),
    anchor_clone_count_pass          = as.integer(cls$anchor_clone_count_pass %||% 0L),
    anchor_clone_purity_min          = round(cls$anchor_clone_purity_min %||% NA_real_, 4),
    anchor_clone_purity_median       = round(cls$anchor_clone_purity_median %||% NA_real_, 4),
    anchor_clone_purity_max          = round(cls$anchor_clone_purity_max %||% NA_real_, 4),
    lp_ctc_clone_min_count           = as.integer(cls$lp_ctc_clone_min_count %||% 2L),
    lp_ctc_clone_min_purity          = round(cls$lp_ctc_clone_min_purity %||% 0.05, 4),
    immature_neu_clone_context_total = as.integer(cls$immature_neu_clone_context_total %||% 0L),
    lp_ctc_candidate_no_clone_total  = as.integer(cls$lp_ctc_candidate_no_clone_total %||% 0L),
    lp_ctc_anchor_clone_size_min     = as.integer(cls$lp_ctc_anchor_clone_size_min %||% NA_integer_),
    lp_ctc_anchor_clone_size_median  = round(cls$lp_ctc_anchor_clone_size_median %||% NA_real_, 2),
    lp_ctc_anchor_clone_size_max     = as.integer(cls$lp_ctc_anchor_clone_size_max %||% NA_integer_),
    # V14a Part B audit fields
    dyn_thr_sclc_p                   = round(cls$dyn_thr_sclc_p %||% NA_real_, 4),
    dyn_thr_sclc_y                   = round(cls$dyn_thr_sclc_y %||% NA_real_, 4),
    i_sclc_p_total                   = as.integer(cls$i_sclc_p_total %||% 0L),
    i_sclc_y_total                   = as.integer(cls$i_sclc_y_total %||% 0L),
    sclc_y_end_high_total            = as.integer(cls$sclc_y_end_high_total %||% 0L),
    sclc_y_str_high_total            = as.integer(cls$sclc_y_str_high_total %||% 0L),
    sclc_y_mye_high_total            = as.integer(cls$sclc_y_mye_high_total %||% 0L),
    sclc_y_plt_chimera_total         = as.integer(cls$sclc_y_plt_chimera_total %||% 0L),
    # Numbat CNV 正交验证指标 (观测性, 不影响分类逻辑)
    numbat_ran             = nb_summary$numbat_ran,
    numbat_iterations      = nb_summary$numbat_iterations,
    numbat_cells_evaluated = nb_summary$numbat_cells_evaluated,
    numbat_tumor_cells_n   = nb_summary$numbat_tumor_cells_n,
    numbat_normal_cells_n  = nb_summary$numbat_normal_cells_n,
    numbat_clone_count     = nb_summary$numbat_clone_count,
    numbat_mean_p_cnv_tumor = nb_summary$numbat_mean_p_cnv_tumor,
    numbat_cnv_seg_n       = nb_summary$numbat_cnv_seg_n,
    numbat_cnv_mb_total    = nb_summary$numbat_cnv_mb_total,
    numbat_cnv_chrom_n     = nb_summary$numbat_cnv_chrom_n,
    # Phase B audit: DLD-Activated Neutrophil-like CNV artifact-risk baseline
    # These counts form the pre-Phase-C baseline for RM260414-4 / RM260323-2 comparison.
    dld_neu_refuted_cnv_total       = as.integer(cls$dld_neu_refuted_cnv_total       %||% 0L),
    dld_neu_low_complexity_total    = as.integer(cls$dld_neu_low_complexity_total    %||% 0L),
    dld_neu_cnv_artifact_risk_total = as.integer(cls$dld_neu_cnv_artifact_risk_total %||% 0L),
    # V14b 分层 CNV 证据审计字段
    infercnv_evidence_high_n        = as.integer(sum(cls$meta$InferCNV_Evidence == "high",     na.rm = TRUE)),
    infercnv_evidence_moderate_n    = as.integer(sum(cls$meta$InferCNV_Evidence == "moderate", na.rm = TRUE)),
    scevan_tumor_n                  = as.integer(sum(cls$meta$SCEVAN_Status == "tumor",         na.rm = TRUE)),
    scevan_evaluable_n              = as.integer(sum(as.logical(cls$meta$SCEVAN_Evaluable),      na.rm = TRUE)),
    scevan_missing_n                = as.integer(sum(cls$meta$SCEVAN_Status == "missing",       na.rm = TRUE)),
    expression_cnv_high_n           = as.integer(sum(cls$meta$Expression_CNV_Evidence == "high", na.rm = TRUE)),
    baf_cnv_high_n                  = as.integer(sum(cls$meta$BAF_CNV_Evidence == "high",        na.rm = TRUE)),
    baf_cnv_missing_n               = as.integer(sum(cls$meta$BAF_CNV_Evidence == "missing",     na.rm = TRUE)),
    cnv_class_confident_n           = as.integer(sum(cls$meta$CNV_Evidence_Class == "Confident_CNV",     na.rm = TRUE)),
    cnv_class_supported_n           = as.integer(sum(cls$meta$CNV_Evidence_Class == "Supported_CNV",     na.rm = TRUE)),
    # B2 refute: confident/supported CNV that SURVIVED final-subtype assignment as a
    # confirmed malignant cell (CTC-family); single-segment leukocyte/IFN artifacts excluded.
    cnv_class_confident_malignant_n = as.integer(sum(cls$meta$CNV_Evidence_Class == "Confident_CNV" &
                                       cls$meta$Final_Subtype %in% .CONFIRMED_MALIGNANT_SUBTYPES, na.rm = TRUE)),
    cnv_class_supported_malignant_n = as.integer(sum(cls$meta$CNV_Evidence_Class == "Supported_CNV" &
                                       cls$meta$Final_Subtype %in% .CONFIRMED_MALIGNANT_SUBTYPES, na.rm = TRUE)),
    cnv_class_expr_only_n           = as.integer(sum(cls$meta$CNV_Evidence_Class == "Expression_Only_CNV", na.rm = TRUE)),
    cnv_class_expr_only_high_n      = as.integer(sum(cls$meta$CNV_Evidence_Class == "Expression_Only_CNV" &
                                       cls$meta$Expression_CNV_Evidence == "high", na.rm = TRUE)),
    cnv_class_baf_only_n            = as.integer(sum(cls$meta$CNV_Evidence_Class == "BAF_Only_CNV",     na.rm = TRUE)),
    cnv_class_baf_refuted_n         = as.integer(sum(cls$meta$CNV_Evidence_Class == "BAF_Refuted_CNV",  na.rm = TRUE)),
    cnv_class_no_cnv_n              = as.integer(sum(cls$meta$CNV_Evidence_Class == "No_CNV_Evidence",   na.rm = TRUE)),
    z_aneu_classic_ctc_n            = as.integer(sum(cls$meta$Z_Aneu_For_Classic_CTC_Bool, na.rm = TRUE)),
    z_aneu_unresolved_n             = as.integer(sum(cls$meta$Z_Aneu_For_Unresolved_Bool, na.rm = TRUE)),
    malignancy_score_evaluable_total     = as.integer(cls$malignancy_score_evaluable_total     %||% 0L),
    malignancy_score_high_total          = as.integer(cls$malignancy_score_high_total          %||% 0L),
    malignancy_score_intermediate_total  = as.integer(cls$malignancy_score_intermediate_total  %||% 0L),
    malignancy_score_low_total           = as.integer(cls$malignancy_score_low_total           %||% 0L),
    malignancy_score_minimal_total       = as.integer(cls$malignancy_score_minimal_total       %||% 0L),
    malignancy_score_blood_favored_total = as.integer(cls$malignancy_score_blood_favored_total %||% 0L),
    unresolved_high_malignancy_score_total = as.integer(cls$unresolved_high_malignancy_score_total %||% 0L)
  ))

  d$sobj$Final_Subtype             <- cls$meta$Final_Subtype
  d$sobj$CNV_Z_Score               <- cls$meta$CNV_Z_Score
  d$sobj$CNV_Verify_Status         <- cls$meta$CNV_Verify_Status
  d$sobj$CNV_Verify_Source         <- cls$meta$CNV_Verify_Source
  d$sobj$CNV_Verify_Override       <- cls$meta$CNV_Verify_Override
  d$sobj$CNV_Verify_Override_Reason <- cls$meta$CNV_Verify_Override_Reason
  d$sobj$Numbat_Clone              <- cls$meta$Numbat_Clone
  d$sobj$Numbat_p_cnv              <- cls$meta$Numbat_p_cnv
  d$sobj$Numbat_Compartment        <- cls$meta$Numbat_Compartment
  d$sobj$Classification_Audit      <- cls$meta$Classification_Audit
  d$sobj$Canonical_Neutrophil_Hard_Negative <- cls$meta$Canonical_Neutrophil_Hard_Negative
  d$sobj$Neutrophil_Tumor_Escape_Flag <- cls$meta$Neutrophil_Tumor_Escape_Flag
  d$sobj$CNV_Not_Evaluated_Canonical_Neutrophil <- cls$meta$CNV_Not_Evaluated_Canonical_Neutrophil
  d$sobj$CEC_EMT_Flag              <- cls$meta$CEC_EMT_Flag
  d$sobj$CEC_CNV_GrayZone          <- cls$meta$CEC_CNV_GrayZone
  d$sobj$CEC_Diploid_Confidence    <- cls$meta$CEC_Diploid_Confidence
  d$sobj$CNV_Evidence_Score          <- cls$meta$CNV_Evidence_Score
  d$sobj$Tumor_Identity_Score        <- cls$meta$Tumor_Identity_Score
  d$sobj$Blood_Distance_Score        <- cls$meta$Blood_Distance_Score
  d$sobj$Anti_Evidence_Score         <- cls$meta$Anti_Evidence_Score
  d$sobj$Cell_Level_Malignancy_Score <- cls$meta$Cell_Level_Malignancy_Score
  d$sobj$Malignancy_Evidence_Tier    <- cls$meta$Malignancy_Evidence_Tier

  hm <- profile_hallmarks(d$sobj, cls$meta, cls$rare_mask, config, sample_dir, sid, v10_log)
  build_report_pdf(d, cls, hm, config, sample_dir, sid, v10_log, nb_summary)
  write_strategy_audit(sid, "M08_ClinicalReport", "report_complete", list(
    report_dir = file.path(sample_dir, "reports"),
    rare_cells_profiled = length(hm$rare_cells)
  ))

  v10_log$info(sprintf("V12 综合报告生成完毕 — 样本 %s", sid))
}

# ==============================================================================
# Main execution loop
# ==============================================================================
failed_samples <- character(0)
for (s in config$samples) {
  tryCatch(
    withCallingHandlers(
      generate_report(s$id),
      error = function(e) {
        cat("=== ERROR TRACEBACK ===\n")
        calls <- sys.calls()
        for(i in seq_along(calls)) {
          cat(sprintf("[%d] %s\n", i, deparse(calls[[i]], width.cutoff = 120)[1]))
        }
      }
    ),
    error = function(e) {
      cat(sprintf("\n[M08] Failed to generate report for %s: %s\n", s$id, conditionMessage(e)))
      # The error handler has its own function environment; write back to the
      # outer script scope so the pipeline exits non-zero after all samples run.
      failed_samples <<- c(failed_samples, s$id)
    }
  )
}
if (length(failed_samples) > 0) {
  # Surface sample-level failures as a pipeline error so orchestrators
  # (run_pipeline.sh / run_batch.sh) halt instead of silently marking M08 as done.
  message(sprintf("[M08] %d sample(s) failed: %s",
                  length(failed_samples), paste(failed_samples, collapse=", ")))
  quit(status = 1)
}
message("[M08] V12 全样本临床综合报告生成完毕")
