# =============================================================================
# R/report/classify/engine.R — Phase 2：V12 分类引擎
# =============================================================================
# Step 4 机械拆分自 R/08_clinical_report.R（§9 Step 4 / §3.3）。
# run_v12_classification 整体平移，函数体一字未改 —— 逐字节回归由 tests/golden/
# 网保证。把 1600+ 行单函数拆成纯函数门控是 Step 5「门控纯函数化」的范围。
# =============================================================================

# ==============================================================================
# Phase 2: V12 分类引擎 (V12 §2-3 终末分类门控)
# ==============================================================================
# 输入: Phase 1 产出的 meta + 11 轴打分 + CNV/Numbat 结果
# 流程: z_aneu/z_dip → aMAD anchor → 14 轴动态阈值 → 几何嵌合指数
#        → MDSC 抑制天平 → 14 种稀有细胞终末分类门控 → Final_Subtype 赋值
# 输出: 包含所有中间变量的列表 (供 PDF 报告消费)
run_v12_classification <- function(data, config, v10_log, sample_dir = NULL) {
  meta <- data$meta
  layer_data <- data$layer_data
  v <- data$vals
  sobj <- data$sobj  # Seurat object — needed by Option B IFN veto (AddModuleScore)

  gm <- function(col) { if (col %in% colnames(meta)) meta[[col]] else rep(0, nrow(meta)) }

  # ---- V12 §2: CNV 证据消费 → 核型派生量（Step 5-1：抽入 cnv_consumption.R）----
  # adaptive_z 显示截断线 + z_aneu 家族 + z_dip 置信度分层 + is_dbl 整段已迁入
  # consume_cnv_evidence()；下游仍按局部变量消费，故在此解包回 11 个名字。
  cc <- consume_cnv_evidence(meta, config, v10_log)
  adaptive_z             <- cc$adaptive_z
  z_aneu                 <- cc$z_aneu
  z_aneu_for_classic_ctc <- cc$z_aneu_for_classic_ctc
  z_aneu_for_unresolved  <- cc$z_aneu_for_unresolved
  z_dip                  <- cc$z_dip
  dip_noise_floor        <- cc$dip_noise_floor
  confirmed_diploid      <- cc$confirmed_diploid
  presumed_diploid       <- cc$presumed_diploid
  unverified_diploid     <- cc$unverified_diploid
  thr                    <- cc$thr
  is_dbl                 <- cc$is_dbl

  # ---- Step 5-2：aMAD 动态引擎抽入 anchors.R（derive_anchors）----
  # anchor_mask + 动态阈值 + 谱系二值化 i_* + chimera cores + burden + any_* 整段
  # 已迁出；list2env 注入 ~95 个派生量。Step 5-3 起改由 precompute_derived 收敛。
  da <- derive_anchors(meta, v, layer_data, config, z_dip, is_dbl, v10_log)
  list2env(da, environment())

  # ---- Step 5-3：canonical-neutrophil CNV 修正步抽入 cnv_consumption.R ----
  # 方案 A：显式 CNV 修正步（numbat segs I/O + 把高置信宿主中性粒从恶性降级回
  # 二倍体，改 z_aneu/z_dip/confirmed_diploid/meta$CNV_Verify_*）。list2env 注入
  # 被修正的 meta/z_*/diploid 向量 + canonical_neutrophil_* 等审计量。
  nz <- apply_neutrophil_cnv_isolation(
      meta, layer_data, config, sample_dir, v10_log,
      i_neu, is_immature_neu, i_tumor_chimera, any_tumor,
      z_aneu, z_aneu_for_classic_ctc, z_aneu_for_unresolved,
      z_dip, confirmed_diploid, presumed_diploid, unverified_diploid)
  list2env(nz, environment())

  # ---- Step 5-3b：单段表达伪克隆 CNV 修正步（cnv_consumption.R）----
  # 与 neutrophil isolation 同构的源头降级：单段 amp/bamp + PanLeuko 白细胞过半的
  # Numbat 克隆（典型 chr19 表达驱动假 amp）整体降级回二倍体，在所有门控前剥 z_aneu，
  # 一次清空 unresolved_tumor / immune_imprinted / CTC 等全部下游桶。逐细胞 escape
  # 仅用 tumor_anchor>=2（独立上皮/肿瘤证据）保护误聚进伪克隆的真 CTC；**不用 CNV_Z**
  # （伪信号会把整群 CNV_Z 抬高，用它豁免=artifact 自己逃 veto）。见 §6.10 / Option B.7。
  ea <- apply_expression_artifact_clone_isolation(
      meta, config, sample_dir, v10_log, tumor_anchor_n,
      z_aneu, z_aneu_for_classic_ctc, z_aneu_for_unresolved,
      z_dip, confirmed_diploid, presumed_diploid, unverified_diploid)
  list2env(ea, environment())

  # V12.7 §3 双层免疫神盾 (Dual-layer Immune Aegis) — 精准分治部署
  # ====================================================================
  # 物理洞察: any_leuko 使用 strict-aMAD 阈值, 存在"反向陷阱":
  # 当锚点 (anchor_mask) 本身主要由髓/粒/淋组成, 实际中性粒/静息 T 的
  # UCell score 常常 <= anchor 中位, 导致真实白细胞 any_leuko=FALSE.
  # 典型场景: xingeyuan 57 个中性粒被 CNV 验证误判 z_aneu 后全部 any_leuko=FALSE,
  # 沦为 unresolved_tumor 伪阳 (P3 warn).
  #
  # 修复: 引入第二层护城河 has_hema_imprint (burden / winner-takes-all 物理层),
  # 它不依赖 anchor 中位, 反而用 UCell_Identity_Hema_Imprint > 0 的物理势能
  # 锁住基线以下的本尊白细胞.
  #
  # 精准分治原则 (为什么不全局铺开):
  #   ✓ 升级: 无 i_epi 硬锚的恶性通道 (is_ctm / is_mctc / is_unresolved_tumor)
  #     — 单靠 z_aneu 识别恶性, 必须双层 moat 防中性粒伪 z_aneu 反渗
  #   ✗ 保留 !any_leuko: 有 i_epi strict-aMAD 硬锚的 is_ctc_base
  #     — val_epi strict 破限本身就是独立第二证据, 中性粒 val_epi≈0 先被挡在
  #     i_epi 关卡; 若盲升 has_hema 会 FN 高雾霾样本的真 CTC (xingeyuan 9/11,
  #     CTC-20260101-1 13/169 的真 CTC 都有 has_hema_imprint=TRUE)
  #   ✗ 保留 !any_leuko: CEC/TEC 的 is_not_leuko_noise — 循环内皮在血源雾霾样本
  #     里天然 has_hema=TRUE (xingeyuan 101/101 CEC 全军命中), 盲升会全军覆没
  #   (反向使用的 chimera_epi_hema_single_core 要求 any_leuko=TRUE 作嵌合证据,
  #    不在此修复范围)
  any_hema_moat <- any_leuko | has_hema_imprint
  any_blood_v14a     <- any_blood     | is_immature_neu
  any_leuko_v14a     <- any_leuko     | is_immature_neu
  any_hema_moat_v14a <- any_hema_moat | is_immature_neu

  # ---- V12 §3.7: MDSC 髓源性抑制细胞抑制天平分析（Step 5-6：抽入 gates/mdsc.R）----
  # gate_mdsc 是 Step 5-6 门控纯函数化的第一个门控：无门控间依赖、无 I/O、无
  # v10_log 副作用，确立 gate_xxx() 的签名与返回形状（named list of 逻辑向量）。
  cfg_report <- config$report_phenotypes
  mdsc <- gate_mdsc(meta, layer_data, v, z_dip, i_mye, i_neu,
                    anchor_mask, dominates_plasma)
  is_mdsc_base <- mdsc$is_mdsc_base
  is_m_mdsc    <- mdsc$is_m_mdsc
  is_pmn_mdsc  <- mdsc$is_pmn_mdsc

  # ================================================================
  # V12 §3: 细胞终末分类通道 — 14 种稀有细胞门控
  # ================================================================
  meta$Final_Subtype <- "Observation / Diploid Baseline"

  # ================================================================
  # V12.5 §3 融合体四通道 — 布尔正交界碑 (无 Chimeric_Max / dyn_thr_chimeric)
  # ================================================================
  # V12.5c §3.5 扩展: CHC / TIC 引入单体 (post-fusion) 分支, 救援 §3.8 免疫
  # 护城河拦截的真杂交单核细胞 (Sutton/Kerbel 文献锚点: 经典 CHC 形态是
  # post-fusion 单核体, 融合完成后细胞核 aneuploid, 同时表达上皮 + 免疫
  # marker, 在血液中以单体形式存在).
  #
  # 双胞分支 (V12.5b 已建立): is_chimera_epi_{mye,neu,lym} 要求 is_dbl,
  # 描述的是 "pre-fusion / 共包裹" 双胞中间态.
  #
  # 单体分支 (V12.5c 新增): chimera_epi_hema_single_core 要求:
  #   - z_aneu           : Numbat 非整倍体 (融合自肿瘤)
  #   - !is_dbl          : 物理单核 (post-fusion 或原生 hybrid 单体)
  #   - i_epi_chimera    : 上皮弱档破限 (保留融合来源的上皮 marker)
  #                        关键: 区分真 CHC vs BCR/TCR 克隆扩增伪 z_aneu
  #                        (白血病/淋巴瘤 val_epi≈0, 无法破 i_epi_chimera)
  #   - has_hema_imprint : 保留白细胞融合证据 (PTPRC/CD14/ITGAM/...)
  #   - any_leuko        : strict 档免疫破限 (与 §3.8 护城河拦截空间对齐,
  #                        确保我们救的正是护城河丢弃的 aneuploid 免疫候选)
  # 几何陷阱防护: 纯 A549 CTM has_hema_imprint=FALSE → 仍走 is_ctc_base;
  # is_ctc_base 的 !any_leuko 与本分支 any_leuko 严格互斥, 无抢票风险.
  # V14a: 单体分支只用 epi+NE chimera，不用 SCLC-P/Y chimera。
  # SCLC-P/Y chimera 弱档（2σ）在高 ambient 样本中可触发 aneuploid HeLa 等进入 TIC，
  # 产生假阳性 TIC 回归。单体救援分支的生物学语义是 post-fusion 单核 CHC/TIC，
  # 触发条件应与上皮/NE 融合证据挂钩，不包含 SCLC-P/Y chimera 场景。
  # Step 5-6：§3.5 CHC/TIC + §3.3 CAML + §3.4 PLA 抽入 gates/chc_tic.R + caml_pla.R。
  # is_tic 对 is_chc 的依赖是门控内依赖；is_pla 读 !is_caml 是门控间依赖，
  # 故先调 gate_caml 再把 is_caml 喂给 gate_pla（accumulator 模式）。
  ct <- gate_chc_tic(z_aneu, z_dip, is_dbl, fatal_trash,
                     i_epi_chimera, i_ne_chimera, has_hema_imprint, any_leuko,
                     is_chimera_epi_mye, is_chimera_epi_neu, is_chimera_epi_lym, v)
  chimera_epi_hema_single_core <- ct$chimera_epi_hema_single_core
  is_chc_single <- ct$is_chc_single
  is_tic_single <- ct$is_tic_single
  is_chc_double <- ct$is_chc_double
  is_chc        <- ct$is_chc
  is_tic_double <- ct$is_tic_double
  is_tic        <- ct$is_tic
  is_caml <- gate_caml(z_dip, is_dbl, i_epi_chimera, i_ne_chimera,
                       has_hema_imprint, v)$is_caml
  is_pla  <- gate_pla(z_dip, is_chimera_pla_leuko, is_caml)$is_pla

  # §3.2 CAF/CF: V12 补丁 — dominates_immune 纳入 val_plt 防止 SPARC 污染
  dominates_immune <- v$caf > pmax(v$mye, v$lym, v$neu, v$plt)
  # V12.2 真实基质代谢配额 aMAD 动态阈 (取代原 percent.stroma > 0.5 硬编码):
  #   - anchor_mask 是本批次纯净健康 WBC, 其 percent.stroma 反映 ambient 胶原污染底噪
  #   - CAF/CF 的 percent.stroma 必须显著高出 anchor aMAD 天花板
  #   - n_mads 默认 5 (strict: CAF 假阳代价高于假阴);
  #     min_floor 默认 0.5 (继承原 0.5% 硬编码语义, 供 anchor 退化时保底)
  stroma_cfg           <- thr$stroma_burden %||% list()
  dyn_thr_stroma_burden <- get_dynamic_threshold(
      gm("percent.stroma"), anchor_mask,
      n_mads    = stroma_cfg$n_mads    %||% strict,
      min_floor = stroma_cfg$min_floor %||% 0.5
  )
  # percent.structural > 0 保留: 仅作附加物理证据 (胶原检出 ≥ 1 分子),
  # 不是单独判据, 与 endo_gold > 0 废弃逻辑不同; 详见 docs §1.3 注释
  has_true_stromal_budget <- (gm("percent.stroma") > dyn_thr_stroma_burden) &
                             (gm("percent.structural") > 0)
  v10_log$info(sprintf(
      "V12.2 §1.2 基质 burden aMAD 动态锁: dyn_thr=%.4f%% | n_anchor=%d | 通过=%d/%d (n_mads=%d, min_floor=%.2f)",
      dyn_thr_stroma_burden, sum(anchor_mask, na.rm = TRUE),
      sum(has_true_stromal_budget, na.rm = TRUE), length(has_true_stromal_budget),
      stroma_cfg$n_mads %||% strict, stroma_cfg$min_floor %||% 0.5))
  # 柔性形变骨架动态阈值 (CF 和 mCTC 共用)
  dyn_thr_plastic <- get_dynamic_threshold(gm("percent.plastic"), anchor_mask)

  # ---- V12.5f §3.2.1 CAF 专属硬物理锚 has_caf_imprint (方案 E / set B) ----
  # 背景 (V12.5e → V12.5f 升级动机):
  #   has_true_stromal_budget 的 `percent.structural > 0` 部分是硬底线
  #   (COL[1-9]|DCN|LUM|POSTN|FAP ≥1 UMI 即过), 对游离 RNA 雾霾无保护.
  #   HeLa spike 样本 WBC-20250725-1 曾误召 2 个 CAF (nFeature<1400, CAF
  #   专属鉴别基因 FAP/PDGFRA/PDGFRB/LUM/DCN/POSTN 全 0, 仅靠 ACTA2/VIM/
  #   TAGLN 等泛谱结构蛋白被 UCell rank 哄抬过 val_caf aMAD 天花板),
  #   体现为 val_caf > strict aMAD + COL1A1=1 UMI 碰瓷 percent.structural>0.
  # 方案 (方案 E / set B, skill 规则 1/10 对齐):
  #   - 精选专属基因: DCN/LUM/POSTN/PDGFRA/PDGFRB/THY1 (config.identity_axes.
  #     CAF_Imprint). 剔除通用间充质 (COL/ACTA2/VIM/TAGLN, 易 rank 哄抬)
  #     和血系交叉 (FAP→activated T/NK, MMP2→neutrophil/endothelial).
  #     保留 THY1 因外周血 anchor 底噪仍为 0 且救回 high-UMI 真 CAF (THY1
  #     单锚点 ≥5 UMI 是硬信号, CTC-20260101-1 CAF#4 nFeature=4267 样例).
  #   - percent.caf_specific = 专属基因 UMI 总和 / nCount_RNA × 100
  #   - anchor-aMAD 动态天花板 (非硬编码数字): dyn_thr = median + n_mads×MAD
  #     on healthy WBC anchor; n_mads=5 (strict: CAF FP 代价高); min_floor=0
  #     (允许 anchor 完全无 imprint, 天花板自然退化为 0).
  #   - 严格不等式 `> dyn_thr`: 当 anchor 底噪=0 时, 只有 percent.caf_specific>0
  #     的细胞过关 → 自动拒掉专属基因全 0 的 HeLa FP.
  # 合规性:
  #   - skill 规则 1: 全 within-run anchor-derived aMAD, 零硬编码生物学阈
  #   - skill 规则 10: 6 基因物理 burden, 非单基因 contamination-prone 触发
  #   - skill 规则 2: 不会因 dropout 误伤高复杂度真 CAF (anchor=0 时, 真 CAF
  #     只需任一专属基因 >0% burden; high-UMI 细胞 per-gene detection≈50%,
  #     6 基因全 dropout 概率 = 0.5^6 ≈ 1.6%)
  caf_imprint_genes <- unlist(config$identity_axes$CAF_Imprint %||%
                              c("DCN", "LUM", "POSTN", "PDGFRA", "PDGFRB", "THY1"))
  counts_layer <- GetAssayData(data$sobj, assay = "RNA", layer = "counts")
  caf_imprint_genes_present <- intersect(caf_imprint_genes, rownames(counts_layer))
  if (length(caf_imprint_genes_present) > 0) {
      caf_specific_sum <- as.numeric(Matrix::colSums(
          counts_layer[caf_imprint_genes_present, , drop = FALSE]))
      percent_caf_specific <- 100 * caf_specific_sum / pmax(meta$nCount_RNA, 1)
      caf_imprint_n_positive_genes <- as.integer(Matrix::colSums(
          counts_layer[caf_imprint_genes_present, , drop = FALSE] > 0))
  } else {
      caf_specific_sum <- rep(0, nrow(meta))
      percent_caf_specific <- rep(0, nrow(meta))
      caf_imprint_n_positive_genes <- rep(0L, nrow(meta))
  }
  caf_imprint_cfg <- thr$caf_imprint %||% list()
  dyn_thr_caf_imprint <- get_dynamic_threshold(
      percent_caf_specific, anchor_mask,
      n_mads    = caf_imprint_cfg$n_mads    %||% strict,
      min_floor = caf_imprint_cfg$min_floor %||% 0.0
  )
  has_caf_imprint <- safe_logical(percent_caf_specific > dyn_thr_caf_imprint)

  # L2 诊断: CAF_Imprint 基因表达分布 + 单基因 trigger 审计
  # - caf_imprint_dist_k: 分别有 k 个 imprint 基因 > 0 的细胞数 (k=0..len(genes))
  # - caf_imprint_single_gene_trigger: 仅 1 基因触发的通过数 (未来若 >>1 需
  #   考虑升级为多基因 burden 硬底, 现阶段仅 warn sentinel)
  n_genes_total <- length(caf_imprint_genes_present)
  caf_dist <- vapply(0:max(n_genes_total, 1L),
                     function(k) sum(caf_imprint_n_positive_genes == k, na.rm = TRUE),
                     integer(1))
  names(caf_dist) <- as.character(0:max(n_genes_total, 1L))
  caf_imprint_single_gene_trigger <- sum(
      has_caf_imprint & caf_imprint_n_positive_genes == 1L, na.rm = TRUE)
  v10_log$info(sprintf(
      "V12.5f §3.2.1 CAF_Imprint 硬物理锚: genes=[%s] | anchor aMAD 天花板=%.5f%% (n_anchor=%d, n_mads=%d, min_floor=%.3f) | has_caf_imprint(TRUE)=%d/%d (%.3f%%) | 1-gene trigger=%d | dist(0..%d 基因>0)=%s",
      paste(caf_imprint_genes_present, collapse = ","),
      dyn_thr_caf_imprint, sum(anchor_mask, na.rm = TRUE),
      caf_imprint_cfg$n_mads %||% strict, caf_imprint_cfg$min_floor %||% 0.0,
      sum(has_caf_imprint, na.rm = TRUE), nrow(meta),
      100 * sum(has_caf_imprint, na.rm = TRUE) / nrow(meta),
      caf_imprint_single_gene_trigger, n_genes_total,
      paste(caf_dist, collapse = "/")))

  # Step 5-6：§3.2 CAF/CF 终末判据抽入 gates/caf_cf.R。CAF_Imprint / stroma /
  # plastic 的重 I/O + aMAD 阈值 + 审计日志（上方）按方案 A 留编排层，门控只
  # 消费结果。
  cafcf <- gate_caf_cf(z_dip, i_caf_core, i_epi, is_dbl, fatal_trash,
                       has_hema_imprint, dominates_immune,
                       has_true_stromal_budget, has_caf_imprint,
                       gm("percent.plastic"), dyn_thr_plastic)
  is_cf  <- cafcf$is_cf
  is_caf <- cafcf$is_caf

  # ---- §3.6 V12 补丁: CTC 异质性彻底解构 + 巨核细胞拦截 ----
  nFeature_RNA <- meta$nFeature_RNA
  # 健康白细胞的物理转录容量极限 (多倍体巨核细胞远超此值)
  dyn_thr_capacity <- get_dynamic_threshold(nFeature_RNA, anchor_mask, n_mads = strict)

  # Step 5-6：§3.6 MGK 拦截 + CTC 四亚型抽入 gates/ctc.R。is_ctc_base/ctm/mctc
  # 读 !is_mgk，故先调 gate_mgk 再把 is_mgk 喂给 gate_ctc（accumulator 模式）。
  is_mgk <- gate_mgk(v, nFeature_RNA, dyn_thr_plt, dyn_thr_capacity,
                     tumor_identity_break, fatal_trash)$is_mgk
  ctcg <- gate_ctc(z_aneu, is_dbl, fatal_trash, tumor_identity_break,
                   any_leuko, any_hema_moat, chimera_epi_hema_core,
                   i_ne, i_sclc_identity, is_mgk, v, dyn_thr_plt,
                   dyn_thr_epi, gm("percent.plastic"), dyn_thr_plastic)
  is_ctc_base    <- ctcg$is_ctc_base
  is_naked_ctc   <- ctcg$is_naked_ctc
  is_cloaked_ctc <- ctcg$is_cloaked_ctc
  is_ctm         <- ctcg$is_ctm
  is_mctc        <- ctcg$is_mctc
  is_ctc         <- ctcg$is_ctc

  # §3.1 内皮通道分叉: CEC (良性) vs TEC (肿瘤衍生)
  # 内皮物理金标 aMAD 动态锁 (V12 取代原 score_endo_gold > 0 硬编码):
  #   - burden_endo_gold = sum(log_norm[CDH5, VWF, CLDN5, ROBO4, PLVAP])
  #   - dyn_thr_endo_gold = median(anchor_WBC_burden) + n_mads × MAD(anchor_WBC_burden)
  #   - anchor 在这 5 个金标上被 ambient 游离 RNA 抬高的底噪 → 自动成为当前批次的"泄漏配额"
  #   - 真内皮共表达多个金标 → burden 会显著高于 anchor 上限
  endo_gold_cfg     <- thr$endo_gold %||% list()
  endo_gold_genes   <- endo_gold_cfg$genes     %||% c("CDH5", "VWF", "CLDN5", "ROBO4", "PLVAP")
  endo_gold_agg     <- endo_gold_cfg$aggregation %||% "sum"
  endo_gold_n_mads  <- endo_gold_cfg$n_mads    %||% strict
  endo_gold_floor   <- endo_gold_cfg$min_floor %||% 0.3

  get_endo_burden <- switch(endo_gold_agg,
      "max"  = get_max_score,
      "sum"  = get_sum_score,
      "mean" = get_mean_score,
      stop(sprintf("Unknown thresholds$endo_gold$aggregation: %s (expected sum/max/mean)", endo_gold_agg))
  )
  burden_endo_gold <- get_endo_burden(endo_gold_genes, 1:nrow(meta))
  dyn_thr_endo_gold <- get_dynamic_threshold(
      burden_endo_gold, anchor_mask,
      n_mads    = endo_gold_n_mads,
      min_floor = endo_gold_floor
  )
  endo_gold_pass <- burden_endo_gold > dyn_thr_endo_gold
  # endo_gold_collapsed: aMAD 动态阈值退化至 min_floor（anchor 样本方差近零，
  # 即高活性健康样本或 anchor 细胞太少）。退化时 burden 门变为固定地板，
  # CEC burden-only FP 风险显著升高；需在 audit 中记录并在报告中提示。
  endo_gold_collapsed <- isTRUE(abs(dyn_thr_endo_gold - endo_gold_floor) < 1e-6)
  v10_log$info(sprintf(
      "V12 §3.1 内皮金标 aMAD 动态锁: dyn_thr=%.4f | n_anchor=%d | 通过=%d/%d (agg=%s, n_mads=%d, min_floor=%.2f, collapsed=%s)",
      dyn_thr_endo_gold, sum(anchor_mask, na.rm = TRUE),
      sum(endo_gold_pass, na.rm = TRUE), length(endo_gold_pass),
      endo_gold_agg, endo_gold_n_mads, endo_gold_floor, endo_gold_collapsed))
  if (endo_gold_collapsed) {
      v10_log$warn(sprintf(
          "V12 §3.1 [endo_gold_collapsed] 内皮金标 aMAD 跌至 min_floor=%.2f — anchor 方差近零（高活性样本/anchor 不足），burden 门退化为固定地板；CEC burden-only FP 风险升高，请核查 cec_by_burden_only 计数",
          endo_gold_floor))
  }

  # V12.4 §3.1 正交 CD45 物理剥离锁 — 绝对算力同级对抗 (零参数反向投票)
  # 设计动机: V12.3 P0 OR 门放宽了 endo_evidence, 同时 V12.3 P1 `!any_leuko`
  # 放行血小板粘附; 但 burden-only 一路仍在 `dyn_thr_endo_gold` 命中 `min_floor`
  # 的高活性健康样本 (如 WBC-20250616-2, 活率 99.2%) 上暴露系统性 FP — 这些
  # 细胞是带 trace 内皮基因捕获的亚阈值白细胞 (any_leuko=FALSE 但仍有造血转录残迹).
  # 原因: 任何阈值 (含 aMAD + min_floor) 在高活性健康样本上都会被 anchor MAD≈0
  # 逼近地板 → trace 噪声也越线.
  #
  # V12.4 绕过阈值引入**物理算力对抗**: 真内皮谱系对 PTPRC/CD14/ITGAM 生物学上
  # 零表达 (这是跨物种保守的身份硬约束), 所以"真内皮的 endo 金标算力必须在
  # log-norm 尺度上物理碾压自身 CD45/CD14/ITGAM 算力"可作为反向一票否决.
  #
  # 三基因选择理由 (刻意不采用 has_hema_imprint 的 5 基因面板):
  #   - PTPRC (CD45): 泛白细胞主标志, 内皮 100% 零表达
  #   - CD14 / ITGAM (CD11b): 髓系核心, 内皮谱系零表达
  #   - 已剔除 CD34 (EPC/新生内皮共享), CXCR4 (炎症内皮可表达) 两个双重身份基因
  #   - 不加 LYZ / S100A8/9: 它们是应激调控基因, 会破坏 SKILL Rule 11 "区分激活 vs 原生"
  strict_leuko_genes  <- intersect(c("PTPRC", "CD14", "ITGAM"), rownames(layer_data))
  burden_strict_leuko <- if (length(strict_leuko_genes) > 0) {
      get_sum_score(strict_leuko_genes, 1:nrow(meta))
  } else {
      rep(0, nrow(meta))
  }
  # 零参数: 只比较同尺度 log-norm burden 的大小, 不引入新阈值
  dominates_leuko_burden <- burden_endo_gold > burden_strict_leuko
  v10_log$info(sprintf(
      "V12.4 §3.1 正交 CD45 物理剥离锁: strict_leuko_genes=[%s] | 通过 dominates_leuko_burden=%d/%d",
      paste(strict_leuko_genes, collapse=","),
      sum(dominates_leuko_burden, na.rm = TRUE), length(dominates_leuko_burden)))

  # V12.3 §3.1 内皮证据 OR 门 + V12.4 §3.1 非对称正交 CD45 剥离锁
  #
  # 旧 V12.2 代码把 `i_end` 和 `endo_gold_pass` 串成硬 AND: 在血小板/中性粒极高
  # 样本 (如 CTC_20260103_1_xingeyuan) 里 ambient 把 UCell rank 压扁致 v$end ≈ 0,
  # 即便 5 基因物理 sum 明显越过 aMAD 锁也被 i_end 单独否决. V12.3 拆成 OR 让
  # 两路互为安全网.
  #
  # V12.4 的 **非对称** 正交 CD45 剥离锁 (dominates_leuko_burden) 只作用于
  # "burden-only" 一路 (endo_gold_pass 通过但 i_end 未通过). 对称应用会误杀
  # UCell-only 真 CEC — 原因: 高 ambient 样本里 CellBender 无法完全清除的 trace
  # CD45 RNA 在每个液滴都有残留, UCell-only 真 CEC 自身 endo burden 本就低
  # (所以需要 rank 救援), 此时 burden_strict_leuko > burden_endo_gold 是 ambient
  # 驱动的伪不等式而非生物学否定.  v12.4 首次回归 (对称锁) 出现 xingeyuan
  # CEC 133 → 0 的灾难性回归确认了这一点 — V12.4 遂改为非对称.
  #
  # 非对称设计的逻辑防线:
  #   - `endo_by_both`        — 两证据齐全, 信心最强, 不需正交锁
  #   - `endo_by_ucell_only`  — UCell rank 通过 ⇒ 该 cell 内部 endo 基因排序优势
  #                             已直接否决白细胞主导, 不需再用 burden 做物理对抗
  #   - `endo_by_burden_only` — 缺失 rank 证据, 需要 `dominates_leuko_burden`
  #                             作为**替代**证据: 真内皮的 endo 金标 log-norm
  #                             burden 必须物理碾压自身 PTPRC/CD14/ITGAM burden.
  #                             这条路径专治高活性健康样本的 min_floor 塌陷 FP.
  # R3: UCell-only 路径内皮主导性检验
  # 真 CEC 的内皮 UCell 轴应在所有非免疫轴中占优；WBC 吸收 ambient 或 EMT 残留时 v$str/v$epi 更高
  # 使用严格大于(>)：并列不等于主导
  non_immune_max          <- pmax(v$epi, v$str, v$caf, v$art, v$plt, v$ery)
  endo_dominates_non_immune <- v$end > non_immune_max

  endo_by_both        <- endo_gold_pass &  i_end
  endo_by_ucell_only  <- !endo_gold_pass &  i_end & endo_dominates_non_immune
  endo_by_burden_only <-  endo_gold_pass & !i_end & dominates_leuko_burden
  endo_evidence       <- endo_by_both | endo_by_ucell_only | endo_by_burden_only

  # V12.3 §3.1 血小板悖论对称修复 (与 mCTC §3.6.3 `!any_leuko` 对齐):
  # CEC 在心血管应激 / 胸水 / 术后炎症样本里本就常被血小板粘附 (脱落内皮暴露
  # vWF / P-selectin, 局部血小板聚集是真实循环内皮的标志而非污染). mCTC 已经
  # 以 `!any_leuko` 放行血小板铠甲; CEC/TEC 在 z_dip/z_aneu + endo_evidence 下
  # 身份已足, 继续纳入 i_plt 反而把真实 CEC 和 ambient 等量齐观.
  is_not_leuko_noise <- !any_leuko & !i_epi & !i_art & !i_ery & !dominates_plasma

  # Step 5-6：§3.1 CEC/TEC 终末判据抽入 gates/cec_tec.R。endo_gold burden I/O +
  # V12.4 CD45 剥离锁 + endo_evidence OR 门（上方）按方案 A 留编排层，门控只
  # 消费 endo_evidence / is_not_leuko_noise。is_tec 读 !is_mgk（accumulator）。
  cectec <- gate_cec_tec(z_dip, z_aneu, endo_evidence, is_not_leuko_noise,
                         any_tumor, is_dbl, is_mgk)
  is_cec <- cectec$is_cec
  is_tec <- cectec$is_tec

  # R2: CEC EMT 软标记 — 对 CEC 候选细胞计算 EMT 基因 burden，高于 anchor 动态阈值时打标
  # 这是纯诊断列，不改变任何细胞的 Final_Subtype，仅供审计追踪
  emt_check_genes_cfg <- thr$cec_emt_check$genes %||% c("VIM","SNAI1","SNAI2","TWIST1","ZEB1","CDH2")
  emt_check_genes     <- intersect(emt_check_genes_cfg, rownames(layer_data))
  if (length(emt_check_genes) > 0) {
      burden_emt_cec   <- get_sum_score(emt_check_genes, 1:nrow(meta))
      dyn_thr_emt_cec  <- get_dynamic_threshold(burden_emt_cec, anchor_mask)
      is_cec_emt_flag  <- safe_logical(is_cec & (burden_emt_cec > dyn_thr_emt_cec))
  } else {
      is_cec_emt_flag  <- rep(FALSE, nrow(meta))
      v10_log$warn("R2: cec_emt_check genes not found in matrix, EMT flag skipped")
  }
  cec_emt_flagged <- sum(is_cec_emt_flag, na.rm = TRUE)
  meta$CEC_EMT_Flag <- is_cec_emt_flag

  # R4: CEC CNV 灰区标记 — CNV Z-Score 在噪声底(0.5)和 Verified_Tumor 阈值之间的 CEC 候选
  # 这些细胞"差点被 CNV 确认为非整倍体但没到"，是 z_dip 盲区的最高风险群体
  # adaptive_z 在同一作用域内（lines 237-243），无 CNV 数据时 meta$CNV_Z_Score=0 → 全部跳过
  cec_cnv_noise_floor <- 0.5
  is_cec_cnv_gray <- safe_logical(
      is_cec &
      !is.na(meta$CNV_Z_Score) &
      (meta$CNV_Z_Score > cec_cnv_noise_floor) &
      (meta$CNV_Z_Score < adaptive_z)
  )
  cec_cnv_grayzone <- sum(is_cec_cnv_gray, na.rm = TRUE)
  meta$CEC_CNV_GrayZone <- is_cec_cnv_gray

  # P3 §3.1 CEC 二倍体置信度分层 — 三级标注，门控不变
  # "Confirmed"   : Numbat Refuted_Artifact（最强，主动验证拒绝了肿瘤假说）
  # "Presumed"    : Not_Evaluated + Z < 0.5（低信号推断二倍体）
  # "Unverified"  : Not_Evaluated + Z ∈ [0.5, adaptive_z)，即 CNV 灰区人群
  meta$CEC_Diploid_Confidence <- NA_character_
  meta$CEC_Diploid_Confidence[is_cec & confirmed_diploid]  <- "Confirmed"
  meta$CEC_Diploid_Confidence[is_cec & presumed_diploid]   <- "Presumed"
  meta$CEC_Diploid_Confidence[is_cec & unverified_diploid] <- "Unverified"
  cec_conf_confirmed   <- sum(is_cec & confirmed_diploid,  na.rm = TRUE)
  cec_conf_presumed    <- sum(is_cec & presumed_diploid,   na.rm = TRUE)
  cec_conf_unverified  <- sum(is_cec & unverified_diploid, na.rm = TRUE)
  v10_log$info(sprintf(
      "[P3] CEC 二倍体置信度分层: Confirmed=%d / Presumed=%d / Unverified=%d (总=%d)",
      cec_conf_confirmed, cec_conf_presumed, cec_conf_unverified,
      sum(is_cec, na.rm=TRUE)))

  # V12.3 §3.1 证据来源诊断 (供基准面板纵向监控 OR 门与血小板悖论修复的贡献)
  cec_by_burden_only   <- sum(is_cec & endo_gold_pass & !i_end,          na.rm = TRUE)
  cec_by_ucell_only    <- sum(is_cec & !endo_gold_pass & i_end,          na.rm = TRUE)
  cec_by_both          <- sum(is_cec & endo_gold_pass & i_end,           na.rm = TRUE)
  cec_platelet_carried <- sum(is_cec & i_plt,                            na.rm = TRUE)
  tec_by_burden_only   <- sum(is_tec & endo_gold_pass & !i_end,          na.rm = TRUE)
  tec_by_ucell_only    <- sum(is_tec & !endo_gold_pass & i_end,          na.rm = TRUE)
  tec_by_both          <- sum(is_tec & endo_gold_pass & i_end,           na.rm = TRUE)
  tec_platelet_carried <- sum(is_tec & i_plt,                            na.rm = TRUE)
  # V12.4 §3.1 非对称正交锁拦截计数 — "burden-only 一路被 dominates_leuko_burden
  # 反向一票否决的细胞数". 只在 burden-only 分支生效 (UCell-only 和 both 两路
  # 绕过正交锁), 所以 veto 计数仅针对"物理 burden 通过但 UCell rank 未通过且
  # 未能碾压自身 CD45/CD14/ITGAM burden"的亚阈值白细胞.
  endo_burden_only_candidate <- endo_gold_pass & !i_end
  cec_prefilter_v123  <- z_dip  & is_not_leuko_noise & !any_tumor & !is_dbl
  tec_prefilter_v123  <- z_aneu & is_not_leuko_noise & !is_dbl & !is_mgk
  cec_leuko_burden_vetoed <- sum(cec_prefilter_v123 & endo_burden_only_candidate & !dominates_leuko_burden, na.rm = TRUE)
  tec_leuko_burden_vetoed <- sum(tec_prefilter_v123 & endo_burden_only_candidate & !dominates_leuko_burden, na.rm = TRUE)
  v10_log$info(sprintf(
      "V12.3 §3.1 内皮 OR 门 | CEC %d (burden-only=%d, UCell-only=%d, both=%d, 携带血小板=%d) | TEC %d (burden-only=%d, UCell-only=%d, both=%d, 携带血小板=%d)",
      sum(is_cec, na.rm=TRUE), cec_by_burden_only, cec_by_ucell_only, cec_by_both, cec_platelet_carried,
      sum(is_tec, na.rm=TRUE), tec_by_burden_only, tec_by_ucell_only, tec_by_both, tec_platelet_carried))
  v10_log$info(sprintf(
      "V12.4 §3.1 非对称正交 CD45 剥离锁 (仅作用于 burden-only 分支) | CEC 否决=%d (占 burden-only 候选的 %.1f%%) | TEC 否决=%d (占 burden-only 候选的 %.1f%%)",
      cec_leuko_burden_vetoed,
      100 * cec_leuko_burden_vetoed / max(1, sum(cec_prefilter_v123 & endo_burden_only_candidate, na.rm = TRUE)),
      tec_leuko_burden_vetoed,
      100 * tec_leuko_burden_vetoed / max(1, sum(tec_prefilter_v123 & endo_burden_only_candidate, na.rm = TRUE))))

  # §3.8 CNV+ 未定类肿瘤样细胞终极底网 (V12.1 Sinkhole Fix)
  # 这里不再把所有未定类 z_aneu 细胞直接命名为“休眠/干样”肿瘤细胞。
  # 规则仅表达“基因组上可疑且未被明确谱系门控认领”，供报告与健康对照假阳性审计。
  #
  # V12.1 免疫受体护城河 (Immune-Receptor Moat) + V12.7 双层免疫神盾 (Dual-layer):
  #   - !any_leuko        : V12.1 防线 — 阻挡 InferCNV 把 BCR/TCR 克隆重排误读
  #                         为 z_aneu 的已知死穴 (免疫应激的老年人 / 重度感染
  #                         者 T/B 扩增群最容易中招)
  #   - !has_hema_imprint : V12.7 新增第二层物理防线 — 锁住 any_leuko strict-aMAD
  #                         "反向陷阱" 漏网的基线以下中性粒/静息 T 伪 z_aneu
  #                         (xingeyuan 57/57 cells any_leuko=FALSE 但 93% has_hema=TRUE)
  #                         合并形式: any_hema_moat = any_leuko | has_hema_imprint
  #   - !i_art            : 阻挡 KRT10 皮肤伪影残余触发伪 z_aneu
  #   - !i_ery            : 阻挡血红蛋白环境 RNA 造出的假性染色体异常
  # 四层护城河同时要求 !already_classified, 所以真正的免疫-肿瘤杂交
  # (CAML/CHC/TIC/PLA/CF/MDSC) 已经被各自命名门控领走, 不会被护城河误伤.
  already_classified <- is_ctc | is_ctm | is_mctc | is_tec | is_chc | is_tic | is_caml |
                        is_caf | is_cf | is_cec | is_mgk | is_pla | is_mdsc_base

  # -----------------------------------------------------------------------
  # §3.9 V14 克隆打捞协议 (Clonal Rescue Gate): LP-CTC — 谱系可塑性 CTC
  # -----------------------------------------------------------------------
  # 前提: Numbat 已运行且存在 Numbat_Clone 列。
  # 零 FP 担保: 健康样本无经典 CTC → anchor_malignant_clones 为空 → is_lp_ctc 全 FALSE。
  # any_hema_moat 在此处为正向条件（与所有其他通道相反）:
  #   这些细胞因谱系重编程获得造血印记被神盾误拦，但 Numbat 克隆 ID 证明其恶性来源。
  # 有意排除 is_mctc 作担保来源: mCTC 无正向肿瘤标志 (i_epi/i_ne)，不适合作克隆锚。

  # Step 1: 计算初始 guard_base（用于 LP-CTC 候选池筛选）
  guard_base <- z_aneu & !already_classified & !is_dbl & !fatal_trash & !i_art & !i_ery

  # Step 2: 提取担保克隆 ID（来自经典 CTC/NE-CTC/CTM 通道，不含 mCTC）
  has_numbat_clone <- !is.null(meta$Numbat_Clone) &&
                      any(!is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone))
  # V14a Part A: LP-CTC anchor clone purity gate
  lp_min_count  <- as.integer(thr$lp_ctc$clone_min_count  %||% 2L)
  lp_min_purity <- as.numeric(thr$lp_ctc$clone_min_purity %||% 0.05)

  anchor_malignant_clones         <- character(0)
  lp_ctc_purity_gated_candidates  <- 0L
  anchor_clone_count_total        <- 0L
  anchor_clone_count_pass         <- 0L
  anchor_clone_purity_min         <- NA_real_
  anchor_clone_purity_median      <- NA_real_
  anchor_clone_purity_max         <- NA_real_
  lp_ctc_anchor_clone_size_min    <- NA_integer_
  lp_ctc_anchor_clone_size_median <- NA_real_
  lp_ctc_anchor_clone_size_max    <- NA_integer_

  if (has_numbat_clone) {
    valid_mask      <- !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone)
    clone_ids_valid <- meta$Numbat_Clone[valid_mask]
    anchor_valid    <- (is_ctc_base | is_ctm)[valid_mask]

    clone_ctc_count <- tapply(as.integer(anchor_valid), clone_ids_valid, sum, na.rm = TRUE)
    clone_total     <- tapply(rep(1L, length(clone_ids_valid)), clone_ids_valid, sum, na.rm = TRUE)
    clone_purity    <- clone_ctc_count / pmax(clone_total, 1L)

    anchor_clone_count_total <- length(clone_purity)

    pure_anchor_clones <- names(clone_purity)[
      clone_purity >= lp_min_purity & clone_ctc_count >= lp_min_count
    ]
    anchor_clone_count_pass <- length(pure_anchor_clones)

    if (length(clone_purity) > 0) {
      anchor_clone_purity_min    <- min(clone_purity, na.rm = TRUE)
      anchor_clone_purity_median <- median(clone_purity, na.rm = TRUE)
      anchor_clone_purity_max    <- max(clone_purity, na.rm = TRUE)
    }
    if (length(pure_anchor_clones) > 0) {
      pass_sizes <- as.integer(clone_total[pure_anchor_clones])
      lp_ctc_anchor_clone_size_min    <- min(pass_sizes, na.rm = TRUE)
      lp_ctc_anchor_clone_size_median <- median(pass_sizes, na.rm = TRUE)
      lp_ctc_anchor_clone_size_max    <- max(pass_sizes, na.rm = TRUE)
    }
    anchor_malignant_clones <- unique(meta$Numbat_Clone[
      (is_ctc_base | is_ctm) & valid_mask &
      (meta$Numbat_Clone %in% pure_anchor_clones)
    ])
  }
  lp_ctc_eligible <- length(anchor_malignant_clones) > 0

  # Step 3 / 5-6：V14a LP-CTC 候选门抽入 gates/lp_ctc.R。锚克隆提取（上方
  # has_numbat_clone 块）+ 候选审计变体（下方）按方案 A 留编排层。
  is_lp_ctc <- gate_lp_ctc(guard_base, any_hema_moat_v14a, v, dyn_thr_epi, i_ne,
                           is_immature_neu, meta$Numbat_Clone,
                           lp_ctc_eligible, anchor_malignant_clones)$is_lp_ctc
  v_lp_ctc <- sum(is_lp_ctc, na.rm = TRUE)

  lp_ctc_candidate_no_clone <- safe_logical(
    guard_base &
    any_hema_moat_v14a &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    (is.na(meta$Numbat_Clone) | !nzchar(meta$Numbat_Clone))
  )

  lp_ctc_im_neu_vetoed <- sum(
    guard_base &
    any_hema_moat_v14a &
    !((v$epi > dyn_thr_epi) | i_ne) &
    is_immature_neu &
    !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone) &
    (meta$Numbat_Clone %in% anchor_malignant_clones),
    na.rm = TRUE
  )

  lp_ctc_purity_gated_candidates <- sum(
    guard_base &
    any_hema_moat_v14a &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone) &
    !(meta$Numbat_Clone %in% anchor_malignant_clones),
    na.rm = TRUE
  )

  # V14a Part A: CAIN 探索性 audit（不作为主分类类目）
  immature_neu_clone_context <- safe_logical(
    z_dip &
    is_immature_neu &
    !already_classified &
    !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone) &
    (meta$Numbat_Clone %in% anchor_malignant_clones)
  )

  # Step 4 (Oracle C1 修正): 更新 already_classified 后立即重算 guard_base
  # 必须在所有 guard_base 派生变量之前执行，防止 LP-CTC 出现在 is_unresolved_* 池中。
  already_classified <- already_classified | is_lp_ctc
  guard_base <- z_aneu & !already_classified & !is_dbl & !fatal_trash & !i_art & !i_ery

  # -----------------------------------------------------------------------
  # V12.7 审计拆分 (以下均使用重算后的干净 guard_base)
  # -----------------------------------------------------------------------
  unresolved_guard_trimmed_by_any_leuko   <- sum(guard_base &  any_leuko,        na.rm = TRUE)
  unresolved_guard_trimmed_by_hema_imprint <- sum(guard_base & !any_leuko &
                                                  has_hema_imprint,              na.rm = TRUE)
  unresolved_guard_trimmed <- sum(guard_base & any_hema_moat, na.rm = TRUE)
  # Step 5-6：§3.8 CNV+ 未定类底网四掩码抽入 gates/unresolved.R。guard_base /
  # already_classified 已是 LP-CTC 后重算的干净版本；unresolved_guard_* 审计
  # 标量按方案 A 留编排层。
  ur <- gate_unresolved(guard_base, z_aneu, already_classified, any_leuko,
                        any_hema_moat, has_hema_imprint, i_art, i_ery,
                        is_dbl, fatal_trash, meta$Numbat_Compartment)
  is_unresolved_leukocyte_lineage <- ur$is_unresolved_leukocyte_lineage
  is_unresolved_immune_imprinted  <- ur$is_unresolved_immune_imprinted
  is_unresolved_tumor             <- ur$is_unresolved_tumor
  is_unresolved_numbat_residual   <- ur$is_unresolved_numbat_residual
  unresolved_guard_visible_by_any_leuko <- sum(is_unresolved_leukocyte_lineage, na.rm = TRUE)
  unresolved_guard_blocked_by_any_leuko <- max(
      unresolved_guard_trimmed_by_any_leuko - unresolved_guard_visible_by_any_leuko, 0L)

  # V12.1: 废除 `is_ctc <- is_ctc | is_unresolved_tumor` 伞变量污染
  # 原注释说“避免静默消失”，但静默消失的真正防线是:
  #   (1) Final_Subtype 独立标签 "Tumor-like Unresolved (CNV+)"
  #   (2) rare_mask 独立布尔
  #   (3) Classification_Audit 独立审计语
  #   (4) return() 独立字段 is_unresolved_tumor / v_unresolved
  # 原 union 反而把 BCR/TCR 假阳性强行塞进 CTC 总数并污染下游所有 is_ctc 消费点
  # (检出率 / FACS 散点 / CNV overlay / 细胞类型标签 ...)

  # === Step 5-4：B.3/B.5/B.6 artifact veto 抽入 vetoes.R ===
  # 三个姐妹 veto 依次从 is_unresolved_immune_imprinted 桶剔除 Numbat 假阳。
  av <- apply_artifact_vetoes(meta, sobj, sample_dir, v10_log,
                              is_unresolved_immune_imprinted)
  is_ifn_artifact                <- av$is_ifn_artifact
  is_inflammasome_artifact       <- av$is_inflammasome_artifact
  is_panleuko_ref_confirmed      <- av$is_panleuko_ref_confirmed
  is_unresolved_immune_imprinted <- av$is_unresolved_immune_imprinted

  # Step 5-6：Final_Subtype / Classification_Audit 赋值 + Phase B DLD 中性粒
  # 审计抽入 classify/subtype_assign.R（映射链 §6 步骤 I）。赋值行序即
  # last-wins 优先级，严禁重排；assign_final_subtype mutate 并返回 meta。
  sa <- assign_final_subtype(meta,
      is_pmn_mdsc, is_m_mdsc, is_pla, is_caml, is_tic, is_chc, is_caf, is_cf,
      is_cec, is_tec, is_mgk, is_mctc, is_ctm, is_cloaked_ctc, is_naked_ctc,
      is_lp_ctc, is_unresolved_tumor, is_unresolved_immune_imprinted,
      is_unresolved_leukocyte_lineage, is_unresolved_numbat_residual,
      is_dbl, i_art, is_ctc,
      is_ifn_artifact, is_inflammasome_artifact, is_panleuko_ref_confirmed,
      canonical_neutrophil_hard_negative,
      thr, dip_noise_floor, v10_log)
  meta                            <- sa$meta
  dld_neu_refuted_cnv_total       <- sa$dld_neu_refuted_cnv_total
  dld_neu_low_complexity_total    <- sa$dld_neu_low_complexity_total
  dld_neu_cnv_artifact_risk_total <- sa$dld_neu_cnv_artifact_risk_total

  # Counting
  v_naked  <- sum(is_naked_ctc, na.rm=TRUE)
  v_cloak  <- sum(is_cloaked_ctc, na.rm=TRUE)
  v_ctm    <- sum(is_ctm, na.rm=TRUE)
  v_mctc   <- sum(is_mctc, na.rm=TRUE)
  v_mgk    <- sum(is_mgk, na.rm=TRUE)
  v_unresolved <- sum(is_unresolved_tumor, na.rm=TRUE)
  v_unresolved_immune_imprinted <- sum(is_unresolved_immune_imprinted, na.rm=TRUE)
  v_unresolved_leukocyte_lineage <- sum(is_unresolved_leukocyte_lineage, na.rm=TRUE)
  v_unresolved_numbat_residual <- sum(is_unresolved_numbat_residual, na.rm=TRUE)
  # Option B: IFN-Imprinted Artifact veto count (cells removed from Immune-Imprinted CNV+
  # pool by the IFN evidence stack — see compute_ifn_artifact_mask). These are NOT counted
  # toward CTC nor toward any unresolved-tumor variant; they get their own subtype label.
  v_ifn_artifact <- sum(is_ifn_artifact, na.rm=TRUE)
  v_inflammasome_artifact <- sum(is_inflammasome_artifact, na.rm=TRUE)
  v_panleuko_ref_confirmed <- sum(is_panleuko_ref_confirmed, na.rm=TRUE)
  v_ctc    <- v_naked + v_cloak + v_ctm + v_mctc  # V12.1: 严格 4 亚型, unresolved 单独计数
  v_chc <- sum(is_chc, na.rm=TRUE)
  v_tic <- sum(is_tic, na.rm=TRUE)
  v_caml <- sum(is_caml, na.rm=TRUE)
  v_caf <- sum(is_caf, na.rm=TRUE)
  v_cf <- sum(is_cf, na.rm=TRUE)
  v_cec <- sum(is_cec, na.rm=TRUE)
  v_tec <- sum(is_tec, na.rm=TRUE)
  v_m_mdsc <- sum(is_m_mdsc, na.rm=TRUE)
  v_pmn <- sum(is_pmn_mdsc, na.rm=TRUE)
  v_pla <- sum(is_pla, na.rm=TRUE)
  v_dbl <- sum(is_dbl & !is_caml & !is_chc & !is_tic & !is_pla & !is_cf & !is_ctm, na.rm=TRUE)
  v_art <- sum(i_art & !is_ctc & !is_chc & !is_tic, na.rm=TRUE)
  background <- nrow(meta) - sum(c(v_ctc, v_unresolved, v_unresolved_immune_imprinted,
                                   v_unresolved_leukocyte_lineage,
                                   v_unresolved_numbat_residual, v_chc, v_tic,
                                   v_caml, v_caf, v_cf, v_m_mdsc, v_pmn, v_pla,
                                   v_cec, v_tec, v_mgk, v_lp_ctc, v_dbl, v_art,
                                   v_ifn_artifact, v_inflammasome_artifact,
                                   v_panleuko_ref_confirmed), na.rm=TRUE)

  rare_mask <- is_caml | is_caf | is_ctc | is_ctm | is_mctc | is_lp_ctc |
      is_unresolved_tumor |
      is_unresolved_immune_imprinted | is_unresolved_leukocyte_lineage |
      is_unresolved_numbat_residual | is_mgk |
      is_cec | is_tec | is_chc | is_tic | is_pla | is_mdsc_base |
      is_ifn_artifact | is_inflammasome_artifact |
      is_panleuko_ref_confirmed   # Option B.3 + B.5 + B.6: keep all
                        # Numbat-artifact buckets in rare_mask for Hallmark
                        # profiling (forensic trail) — Final_Subtype labels
                        # them clearly so clinical never counts them as CTC.

  # V12.6 T1 §1.1 L2+ 扩展诊断: has_hema_imprint "单基因触发" 按基因拆解
  # 目的: 纵向审计 "仅 1 基因 > 0 即触发 Hema_Imprint" 的细胞里, 究竟哪个
  # 基因主导. 关键风险映射:
  #   PTPRC/CD14/ITGAM: 成熟白细胞干线 — 单基因触发 = 真实白细胞残留/雾霾
  #   CD34            : 干祖 + 内皮共享 — 单基因触发 = TEC/CEC 被误打 Hema 印记风险
  #   CXCR4           : 干祖 + 上皮/肿瘤共表达 — 单基因触发 = CTC/CTM 被误打 Hema 印记风险
  # 同时下钻 chimera_epi_hema_single_core (单体 CHC 救援集合) 里的同名分解,
  # 观察是否需要 T2 (L3 基因清单重构: 剔除 CD34/CXCR4) 或 T4 (L4 burden>=3 底线).
  # 本 V12.6 仅收集数据, 不改变运行时判据 (零回归保证).
  if (length(hema_imprint_genes_present) > 0) {
      hema_pos_by_gene <- layer_data[hema_imprint_genes_present, , drop = FALSE] > 0
      single_mask         <- has_hema_imprint & (hema_imprint_n_positive_genes == 1L)
      chimera_single_mask <- chimera_epi_hema_single_core & (hema_imprint_n_positive_genes == 1L)
      hema_single_gene_trigger_by_gene <- setNames(
          lapply(seq_along(hema_imprint_genes_present), function(i) {
              gene_pos <- as.logical(hema_pos_by_gene[i, ])
              list(
                  global              = sum(single_mask         & gene_pos, na.rm = TRUE),
                  chimera_single_core = sum(chimera_single_mask & gene_pos, na.rm = TRUE)
              )
          }),
          hema_imprint_genes_present
      )
  } else {
      hema_single_gene_trigger_by_gene <- list()
  }
  if (length(hema_single_gene_trigger_by_gene) > 0) {
      v10_log$info(sprintf(
          "V12.6 T1 L2+ Hema_Imprint 单基因触发拆解: global=[%s] | chimera_single_core=[%s]",
          paste(sprintf("%s=%d", names(hema_single_gene_trigger_by_gene),
                        vapply(hema_single_gene_trigger_by_gene, function(x) x$global, integer(1))),
                collapse = ","),
          paste(sprintf("%s=%d", names(hema_single_gene_trigger_by_gene),
                        vapply(hema_single_gene_trigger_by_gene, function(x) x$chimera_single_core, integer(1))),
                collapse = ",")))
  }

  v10_log$info(sprintf(
      "V12.2 分类结果: CTC=%d (Naked:%d Cloaked:%d CTM:%d mCTC:%d) | Unresolved-CNV+=%d | Immune-imprinted unresolved=%d | Leukocyte-lineage unresolved=%d | Numbat residual unresolved=%d (§3.8 免疫护城河审计 %d) | MGK=%d CHC=%d (double:%d single:%d) TIC=%d (double:%d single:%d) CAML=%d CAF=%d CF=%d CEC=%d TEC=%d M-MDSC=%d PMN-MDSC=%d | 背景WBC=%d",
      v_ctc, v_naked, v_cloak, v_ctm, v_mctc,
      v_unresolved, v_unresolved_immune_imprinted, v_unresolved_leukocyte_lineage,
      v_unresolved_numbat_residual, unresolved_guard_trimmed,
      v_mgk, v_chc,
      sum(is_chc_double, na.rm = TRUE), sum(is_chc_single, na.rm = TRUE),
      v_tic,
      sum(is_tic_double & !is_chc, na.rm = TRUE), sum(is_tic_single & !is_chc, na.rm = TRUE),
      v_caml, v_caf, v_cf, v_cec, v_tec, v_m_mdsc, v_pmn, background))

  # ==========================================================================
  # Phase 1 Cell-Level Malignancy Evidence Stack — pure audit layer
  # Adds per-cell continuous scores + ordinal tier to metadata.
  # DOES NOT modify Final_Subtype, Malignancy_Status, or any gate logic.
  # ==========================================================================

  # Candidate universe: cells with any CNV evidence (others scored NA)
  # Oracle P2: simplified from original redundant OR - all alternatives are subsets
  scoring_universe <- safe_logical(z_aneu_for_unresolved)

  # Helper: safe read from vals list (returns 0 vector if axis missing/NA)
  safe_v <- function(axis) {
    x <- v[[axis]]
    if (is.null(x)) return(rep(0, nrow(meta)))
    ifelse(is.na(x), 0, x)
  }

  # ---- A. CNV_Evidence_Score (0-1) ----
  cnv_z_norm <- pmin(ifelse(is.na(meta$CNV_Z_Score), 0, meta$CNV_Z_Score), 10) / 10
  cnv_p_norm <- ifelse(is.na(meta$Numbat_p_cnv), 0, meta$Numbat_p_cnv)

  # CNV_Evidence_Class → numeric weight
  cnv_class_lookup <- c(
    Confident_CNV       =  1.0,
    Supported_CNV       =  0.8,
    BAF_Only_CNV        =  0.5,
    Expression_Only_CNV =  0.4,
    No_CNV_Evidence     =  0.0,
    CNV_Not_Evaluable   =  0.0
    # BAF_Refuted_CNV omitted: these cells never reach scoring_universe (Oracle P1)
  )
  cnv_cls_raw <- meta$CNV_Evidence_Class
  if (is.null(cnv_cls_raw) || all(is.na(cnv_cls_raw))) {
    cnv_class_w <- rep(0, nrow(meta))
    has_cnv_cls <- rep(FALSE, nrow(meta))
  } else {
    cnv_class_w <- cnv_class_lookup[cnv_cls_raw]
    cnv_class_w[is.na(cnv_class_w)] <- 0
    has_cnv_cls <- !is.na(cnv_cls_raw) & cnv_cls_raw != "CNV_Not_Evaluable"
  }

  has_numbat <- !is.na(meta$Numbat_p_cnv)

  # Adaptive weighting: only active sources contribute
  w_z <- rep(0.40, nrow(meta))
  w_p <- ifelse(has_numbat, 0.30, 0)
  w_c <- ifelse(has_cnv_cls, 0.30, 0)
  cnv_denom <- w_z + w_p + w_c   # always >= 0.40

  cnv_evidence_score_raw <- (w_z * cnv_z_norm + w_p * cnv_p_norm + w_c * cnv_class_w) / cnv_denom

  # Oracle P0: Numbat-absent penalty — when no BAF data, Evidence_Only CNV is weaker
  numbat_absent_sample <- !any(has_numbat, na.rm = TRUE)
  if (numbat_absent_sample) {
    cnv_evidence_score_raw <- cnv_evidence_score_raw * 0.7
  }

  cnv_evidence_score <- pmin(pmax(cnv_evidence_score_raw, 0), 1)

  # ---- B. Tumor_Identity_Score (0-1) ----
  # Oracle P1: mCTC uses percent.plastic (stromal) as Tumor_Identity substitute
  tumor_identity_base <- pmax(safe_v("epi"), safe_v("ne"), safe_v("sclc_p"))
  # For mCTC cells, use stroma score since epithelial/NE are definitionally absent
  is_mctc_cell <- safe_logical(is_mctc)
  tumor_identity_input <- ifelse(
    is_mctc_cell,
    pmin(pmax(safe_v("str"), 0), 1),
    tumor_identity_base
  )

  # Oracle P0: sigmoid normalization to expand UCell range [0.1, 0.5] → [0, 1]
  sigmoid_ucell <- function(x) 1 / (1 + exp(-10 * (x - 0.2)))
  tumor_identity_score <- sigmoid_ucell(tumor_identity_input)

  # ---- C. Blood_Distance_Score (0-1, high = far from blood lineage) ----
  blood_strength <- pmax(safe_v("mye"), safe_v("lym"), safe_v("neu"), safe_v("im_neu"))
  blood_distance_score <- pmin(pmax(1 - blood_strength, 0), 1)

  # ---- D. Anti_Evidence_Score (0-1) ----
  anti_evidence_score <- pmin(
    as.numeric(is_dbl)         * 0.5 +
    as.numeric(has_hema_imprint) * 0.3 +
    as.numeric(is_immature_neu) * 0.5,
    1)

  # ---- E. Cell_Level_Malignancy_Score (composite, 0-1) ----
  cell_malignancy_score <- pmin(pmax(
    0.35 * cnv_evidence_score +
    0.30 * tumor_identity_score +
    0.20 * blood_distance_score -
    0.50 * anti_evidence_score,
    0), 1)

  # ---- F. Malignancy_Evidence_Tier (ordinal label) ----
  # Oracle P0: High threshold lowered to 0.45 (original 0.60 was too strict for UCell ranges)
  both_primary_absent <- (is.na(meta$CNV_Z_Score) | meta$CNV_Z_Score == 0) &
                         (tumor_identity_input == 0)
  malignancy_tier <- dplyr::case_when(
    !scoring_universe              ~ NA_character_,
    both_primary_absent            ~ "Not_Evaluable",
    anti_evidence_score > 0.5     ~ "Blood_Lineage_Favored",
    cell_malignancy_score >= 0.45 ~ "High",
    cell_malignancy_score >= 0.30 ~ "Intermediate",
    cell_malignancy_score >= 0.10 ~ "Low",
    TRUE                          ~ "Minimal"
  )

  # ---- Write scores to metadata (non-universe cells = NA) ----
  meta$CNV_Evidence_Score          <- ifelse(scoring_universe, round(cnv_evidence_score,    4), NA_real_)
  meta$Tumor_Identity_Score        <- ifelse(scoring_universe, round(tumor_identity_score,  4), NA_real_)
  meta$Blood_Distance_Score        <- ifelse(scoring_universe, round(blood_distance_score,  4), NA_real_)
  meta$Anti_Evidence_Score         <- ifelse(scoring_universe, round(anti_evidence_score,   4), NA_real_)
  meta$Cell_Level_Malignancy_Score <- ifelse(scoring_universe, round(cell_malignancy_score, 4), NA_real_)
  meta$Malignancy_Evidence_Tier    <- malignancy_tier
  # Audit-only boolean columns for Page 7c pseudobulk diagnostic review
  meta$Is_Immature_Neu_Bool       <- is_immature_neu
  meta$Z_Aneu_For_Classic_CTC_Bool <- z_aneu_for_classic_ctc
  meta$Z_Aneu_For_Unresolved_Bool <- z_aneu_for_unresolved
  meta$Canonical_Neutrophil_Hard_Negative <- canonical_neutrophil_hard_negative
  meta$Neutrophil_Tumor_Escape_Flag <- neutrophil_tumor_escape
  meta$CNV_Not_Evaluated_Canonical_Neutrophil <- canonical_neutrophil_hard_negative

  # ---- Audit scalar counts ----
  ms_evaluable      <- as.integer(sum(scoring_universe & malignancy_tier != "Not_Evaluable", na.rm = TRUE))
  ms_high           <- as.integer(sum(malignancy_tier == "High",                 na.rm = TRUE))
  ms_intermediate   <- as.integer(sum(malignancy_tier == "Intermediate",         na.rm = TRUE))
  ms_low            <- as.integer(sum(malignancy_tier == "Low",                  na.rm = TRUE))
  ms_minimal        <- as.integer(sum(malignancy_tier == "Minimal",              na.rm = TRUE))
  ms_blood_favored  <- as.integer(sum(malignancy_tier == "Blood_Lineage_Favored",na.rm = TRUE))
  ms_unresolved_high <- as.integer(sum(
    malignancy_tier == "High" &
    (is_unresolved_tumor | is_unresolved_immune_imprinted |
     is_unresolved_leukocyte_lineage | is_unresolved_numbat_residual),
    na.rm = TRUE))

  v10_log$info(sprintf(
    "Malignancy Evidence Stack (Phase 1 audit): universe=%d | evaluable=%d | High=%d Interm=%d Low=%d Minimal=%d | BloodFav=%d | unresolved_high=%d",
    sum(scoring_universe, na.rm = TRUE), ms_evaluable,
    ms_high, ms_intermediate, ms_low, ms_minimal,
    ms_blood_favored, ms_unresolved_high))

  list(
    meta = meta, adaptive_z = adaptive_z, z_aneu = z_aneu, z_dip = z_dip, is_dbl = is_dbl,
    anchor_mask = anchor_mask, has_hema_imprint = has_hema_imprint,
    hema_imprint_genes_present = hema_imprint_genes_present,
    hema_imprint_n_positive_genes = hema_imprint_n_positive_genes,
    hema_imprint_dist = hema_dist,
    # V12.6 T1 per-gene single-trigger 诊断 (纯审计, 不改判据)
    hema_single_gene_trigger_by_gene = hema_single_gene_trigger_by_gene,
    # V12.5f §3.2.1 CAF_Imprint 硬物理锚
    caf_imprint_genes_present = caf_imprint_genes_present,
    caf_imprint_n_positive_genes = caf_imprint_n_positive_genes,
    caf_imprint_dist = caf_dist,
    percent_caf_specific = percent_caf_specific,
    has_caf_imprint = has_caf_imprint,
    dyn_thr_caf_imprint = dyn_thr_caf_imprint,
    chimera_epi_hema_core = chimera_epi_hema_core,
    dyn_thr_epi = dyn_thr_epi, dyn_thr_mye = dyn_thr_mye, dyn_thr_caf = dyn_thr_caf,
    dyn_thr_plasma = dyn_thr_plasma,
    # V13 §3 嵌合通道专用 aMAD 天花板 (epi/plt 分离; PLA 另加 burden 锁)
    mads_chimera        = mads_chimera,
    mads_plt_chimera    = mads_plt_chimera,
    dyn_thr_epi_chimera = dyn_thr_epi_chimera,
    dyn_thr_plt_chimera = dyn_thr_plt_chimera,
    dyn_thr_plt_burden = dyn_thr_plt_burden,
    pla_burden_cfg = list(
        genes = pla_burden_genes_present,
        aggregation = pla_burden_agg,
        n_mads = pla_burden_cfg$n_mads %||% strict,
        min_floor = pla_burden_cfg$min_floor %||% 0.0,
        n_anchor = sum(anchor_mask, na.rm = TRUE),
        n_pass = sum(i_plt_burden, na.rm = TRUE)
    ),
    dyn_thr_endo_gold = dyn_thr_endo_gold,
    dyn_thr_stroma_burden = dyn_thr_stroma_burden,
    stroma_burden_cfg = list(
        n_mads = stroma_cfg$n_mads %||% strict,
        min_floor = stroma_cfg$min_floor %||% 0.5,
        n_anchor = sum(anchor_mask, na.rm = TRUE),
        n_pass = sum(has_true_stromal_budget, na.rm = TRUE)
    ),
    endo_gold_cfg = list(
        genes = endo_gold_genes, aggregation = endo_gold_agg,
        n_mads = endo_gold_n_mads, min_floor = endo_gold_floor,
        n_anchor = sum(anchor_mask, na.rm = TRUE),
        n_pass = sum(endo_gold_pass, na.rm = TRUE)
    ),
    i_epi = i_epi, i_mye = i_mye, i_str = i_str, i_lym = i_lym, i_neu = i_neu,
    i_art = i_art, i_plt = i_plt, i_ery = i_ery, i_end = i_end,
    i_plasma = i_plasma, i_caf_core = i_caf_core, dominates_plasma = dominates_plasma,
    i_ne = i_ne, i_ne_chimera = i_ne_chimera,
    dyn_thr_ne = dyn_thr_ne, dyn_thr_ne_chimera = dyn_thr_ne_chimera,
    i_ne_total = sum(i_ne, na.rm = TRUE),
    i_ne_chimera_total = sum(i_ne_chimera, na.rm = TRUE),
    # V12.5 正交嵌合布尔标记 (取代 V11 几何嵌合指数)
    is_chimera_epi_mye   = is_chimera_epi_mye,
    is_chimera_epi_neu   = is_chimera_epi_neu,
    is_chimera_epi_lym   = is_chimera_epi_lym,
    is_chimera_pla_leuko_pre_burden = is_chimera_pla_leuko_pre_burden,
    is_chimera_pla_leuko = is_chimera_pla_leuko,
    i_plt_burden = i_plt_burden,
    pla_burden_vetoed = pla_burden_vetoed,
    # V12.5c CHC/TIC 双支构架: double (V12.5b 双胞) + single (V12.5c 单体)
    chimera_epi_hema_single_core = chimera_epi_hema_single_core,
    is_chc_double = is_chc_double, is_chc_single = is_chc_single,
    is_tic_double = is_tic_double, is_tic_single = is_tic_single,
    is_ctc = is_ctc, is_naked_ctc = is_naked_ctc, is_cloaked_ctc = is_cloaked_ctc,
    is_ctm = is_ctm, is_mctc = is_mctc, is_unresolved_tumor = is_unresolved_tumor,
    is_unresolved_immune_imprinted = is_unresolved_immune_imprinted,
    is_unresolved_leukocyte_lineage = is_unresolved_leukocyte_lineage,
    is_unresolved_numbat_residual = is_unresolved_numbat_residual,
    is_mgk = is_mgk,
    is_chc = is_chc, is_tic = is_tic, is_caml = is_caml, is_pla = is_pla,
    is_caf = is_caf, is_cf = is_cf, is_cec = is_cec, is_tec = is_tec,
    is_m_mdsc = is_m_mdsc, is_pmn_mdsc = is_pmn_mdsc, is_mdsc_base = is_mdsc_base,
    fatal_trash = fatal_trash, any_blood = any_blood, any_leuko = any_leuko, any_tumor = any_tumor,
    any_hema_moat = any_hema_moat,  # V12.7 双层免疫神盾 = any_leuko | has_hema_imprint
    v_naked = v_naked, v_cloak = v_cloak, v_ctm = v_ctm, v_mctc = v_mctc,
    is_lp_ctc = is_lp_ctc,
    v_lp_ctc = v_lp_ctc, lp_ctc_eligible = lp_ctc_eligible,
    anchor_malignant_clones = anchor_malignant_clones,
    # V14a Part A audit fields
    dyn_thr_im_neu              = dyn_thr_im_neu,
    im_neu_anchor_median        = im_neu_anchor_median,
    im_neu_anchor_mad           = im_neu_anchor_mad,
    is_immature_neu             = is_immature_neu,
    i_immature_neu_total        = sum(is_immature_neu, na.rm = TRUE),
    canonical_neutrophil_hard_negative = canonical_neutrophil_hard_negative,
    canonical_neutrophil_hard_negative_total = sum(canonical_neutrophil_hard_negative, na.rm = TRUE),
    canonical_neutrophil_positive_total = sum(canonical_neutrophil_positive, na.rm = TRUE),
    neutrophil_tumor_escape_total = sum(neutrophil_tumor_escape & canonical_neutrophil_positive, na.rm = TRUE),
    cnv_not_evaluated_canonical_neutrophil_total = sum(canonical_neutrophil_hard_negative, na.rm = TRUE),
    i_ery_total                 = i_ery_total,
    erythroid_marker_set_present = erythroid_marker_set_present,
    pct_immature_neu            = pct_immature_neu,
    lp_ctc_im_neu_vetoed        = lp_ctc_im_neu_vetoed,
    lp_ctc_purity_gated_candidates = lp_ctc_purity_gated_candidates,
    anchor_clone_count_total    = anchor_clone_count_total,
    anchor_clone_count_pass     = anchor_clone_count_pass,
    anchor_clone_purity_min     = anchor_clone_purity_min,
    anchor_clone_purity_median  = anchor_clone_purity_median,
    anchor_clone_purity_max     = anchor_clone_purity_max,
    lp_ctc_clone_min_count      = lp_min_count,
    lp_ctc_clone_min_purity     = lp_min_purity,
    immature_neu_clone_context_total = sum(immature_neu_clone_context, na.rm = TRUE),
    lp_ctc_candidate_no_clone_total  = sum(lp_ctc_candidate_no_clone, na.rm = TRUE),
    lp_ctc_anchor_clone_size_min    = lp_ctc_anchor_clone_size_min,
    lp_ctc_anchor_clone_size_median = lp_ctc_anchor_clone_size_median,
    lp_ctc_anchor_clone_size_max    = lp_ctc_anchor_clone_size_max,
    # V14a Part B audit fields
    dyn_thr_sclc_p             = dyn_thr_sclc_p,
    dyn_thr_sclc_y             = dyn_thr_sclc_y,
    i_sclc_p_total             = sum(i_sclc_p, na.rm = TRUE),
    i_sclc_y_total             = sum(i_sclc_y, na.rm = TRUE),
    i_sclc_y_strict_total      = sum(i_sclc_y_strict, na.rm = TRUE),
    i_sclc_identity            = i_sclc_identity,
    sclc_y_end_high_total      = sum(sclc_y_end_high, na.rm = TRUE),
    sclc_y_str_high_total      = sum(sclc_y_str_high, na.rm = TRUE),
    sclc_y_mye_high_total      = sum(sclc_y_mye_high, na.rm = TRUE),
    sclc_y_plt_chimera_total   = sum(sclc_y_plt_chimera, na.rm = TRUE),
    v_unresolved = v_unresolved,
    v_unresolved_immune_imprinted = v_unresolved_immune_imprinted,
    v_unresolved_leukocyte_lineage = v_unresolved_leukocyte_lineage,
    v_unresolved_numbat_residual = v_unresolved_numbat_residual,
    v_ifn_artifact = v_ifn_artifact,
    is_ifn_artifact = is_ifn_artifact,
    v_inflammasome_artifact = v_inflammasome_artifact,
    is_inflammasome_artifact = is_inflammasome_artifact,
    v_panleuko_ref_confirmed = v_panleuko_ref_confirmed,
    is_panleuko_ref_confirmed = is_panleuko_ref_confirmed,
    unresolved_guard_trimmed = unresolved_guard_trimmed,
    unresolved_guard_blocked_by_any_leuko = unresolved_guard_blocked_by_any_leuko,
    unresolved_guard_visible_by_any_leuko = unresolved_guard_visible_by_any_leuko,
    # V12.7 拆分审计: 幻觉与污染监控雷达
    unresolved_guard_trimmed_by_any_leuko   = unresolved_guard_trimmed_by_any_leuko,
    unresolved_guard_trimmed_by_hema_imprint = unresolved_guard_trimmed_by_hema_imprint,
    v_mgk = v_mgk,
    v_ctc = v_ctc, v_chc = v_chc, v_tic = v_tic, v_caml = v_caml,
    v_caf = v_caf, v_cf = v_cf, v_cec = v_cec, v_tec = v_tec,
    v_m_mdsc = v_m_mdsc, v_pmn = v_pmn, v_pla = v_pla,
    v_dbl = v_dbl, v_art = v_art, background = background,
    rare_mask = rare_mask,
    # V12.3 §3.1 内皮证据来源审计
    cec_by_burden_only = cec_by_burden_only,
    cec_by_ucell_only  = cec_by_ucell_only,
    cec_by_both        = cec_by_both,
    cec_platelet_carried = cec_platelet_carried,
    tec_by_burden_only = tec_by_burden_only,
    tec_by_ucell_only  = tec_by_ucell_only,
    tec_by_both        = tec_by_both,
    tec_platelet_carried = tec_platelet_carried,
    # V12.4 §3.1 正交 CD45 剥离锁审计
    strict_leuko_genes       = strict_leuko_genes,
    cec_leuko_burden_vetoed  = cec_leuko_burden_vetoed,
    tec_leuko_burden_vetoed  = tec_leuko_burden_vetoed,
    cec_emt_flagged          = cec_emt_flagged,
    cec_cnv_grayzone         = cec_cnv_grayzone,
    endo_gold_collapsed      = endo_gold_collapsed,
    # P3: z_dip 置信度分层计数
    cec_conf_confirmed       = cec_conf_confirmed,
    cec_conf_presumed        = cec_conf_presumed,
    cec_conf_unverified      = cec_conf_unverified,
    # Phase B audit: DLD-Activated Neutrophil-like CNV artifact-risk counts
    # docs/archive/improvement/DLD_activated_neutrophil_like_cells.md §5.4
    dld_neu_refuted_cnv_total       = dld_neu_refuted_cnv_total,
    dld_neu_low_complexity_total    = dld_neu_low_complexity_total,
    dld_neu_cnv_artifact_risk_total = dld_neu_cnv_artifact_risk_total,
    malignancy_score_evaluable_total     = ms_evaluable,
    malignancy_score_high_total          = ms_high,
    malignancy_score_intermediate_total  = ms_intermediate,
    malignancy_score_low_total           = ms_low,
    malignancy_score_minimal_total       = ms_minimal,
    malignancy_score_blood_favored_total = ms_blood_favored,
    unresolved_high_malignancy_score_total = ms_unresolved_high
  )
}
