# =============================================================================
# R/report/classify/anchors.R — aMAD 动态引擎：锚点 + 动态阈值 + chimera + burden
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 5 / §3.3
#
# derive_anchors() 把 run_v12_classification 的「aMAD 动态引擎」整段
# （anchor_mask + 11 轴动态阈值 + 谱系二值化 i_* + 正交界碑 chimera cores +
# burden 聚合 + fatal_trash/any_blood/any_leuko/any_tumor）抽成一个纯派生函数。
# 逐字节平移自 R/report/classify/engine.R，逻辑一字未改 —— 逐字节回归由
# tests/golden/ 网保证。该段已核实纯派生：无 meta 突变、无 z_aneu/z_dip 突变、
# 无文件 I/O（仅 v10_log 日志）。
#
# 返回 as.list(environment())：把全部 ~95 个派生量整体交回；调用方
# list2env() 注入。这是 Step 5 的过渡形态，Step 5-3 起改由 precompute_derived()
# 收敛成 cs$derived。依赖（全局已 source）：safe_logical / get_dynamic_threshold。
# =============================================================================

derive_anchors <- function(meta, v, layer_data, config, z_dip, is_dbl, v10_log) {
  thr <- config$thresholds
  gm <- function(col) { if (col %in% colnames(meta)) meta[[col]] else rep(0, nrow(meta)) }

  # ---- V12 §1.1: aMAD 动态引擎 — 构建纯净生态位锚点 ----
  # anchor_mask: 最纯净的健康二倍体免疫单细胞群
  # 要求: 二倍体 + 非双胞 + 造血印记阳性 + 所有非免疫轴均低于底噪
  has_hema_imprint <- gm("Identity_Hema_Imprint") > 0.0

  # V12.5d §1.1 L2 诊断: Hema_Imprint 单-UMI 雾霾审计
  # UCell 分数 > 0 仅需 5 基因中任一基因 rank <= maxRank(默认 1500),
  # 在坏死样本游离 RNA 雾霾下存在 "1-UMI 假阳" 理论风险 (尤其 CD34/CXCR4
  # 非成熟白细胞特异). 记录每细胞 Hema_Imprint 5 基因中 > 0 的基因数,
  # 用于纵向审计识别 "单基因打点" 触发的细胞占比.
  hema_imprint_genes <- unlist(config$identity_axes$Hema_Imprint %||%
                               c("PTPRC", "CD34", "CD14", "ITGAM", "CXCR4"))
  hema_imprint_genes_present <- intersect(hema_imprint_genes, rownames(layer_data))
  if (length(hema_imprint_genes_present) > 0) {
      hema_imprint_n_positive_genes <- as.integer(Matrix::colSums(
          layer_data[hema_imprint_genes_present, , drop = FALSE] > 0
      ))
  } else {
      hema_imprint_n_positive_genes <- rep(0L, nrow(meta))
  }
  # 细胞分布 (全样本): 0/1/2/3/4/5 基因 > 0 的数量
  hema_dist <- vapply(0:5, function(k) sum(hema_imprint_n_positive_genes == k, na.rm = TRUE), integer(1))
  names(hema_dist) <- as.character(0:5)
  v10_log$info(sprintf(
      "V12.5d §1.1 L2 Hema_Imprint 诊断: genes=[%s] | 分布(0/1/2/3/4/5 基因>0)=%d/%d/%d/%d/%d/%d | has_hema_imprint(TRUE)=%d/%d (%.1f%%)",
      paste(hema_imprint_genes_present, collapse = ","),
      hema_dist[1], hema_dist[2], hema_dist[3], hema_dist[4], hema_dist[5], hema_dist[6],
      sum(has_hema_imprint, na.rm = TRUE), nrow(meta),
      100 * sum(has_hema_imprint, na.rm = TRUE) / nrow(meta)))

  ip <- thr$identity_positive %||% 0.1
  anchor_mask <- z_dip & !is_dbl & has_hema_imprint &
      (v$epi < ip) & (v$str < ip) & (v$end < ip) &
      (v$art < ip) & (v$plt < ip) &
      (v$ery < ip) & (v$ne  < ip) &
      (v$im_neu < ip) &
      (v$sclc_p < ip) &
      (v$sclc_y < ip) &
      !(v$plasma > pmax(v$mye, v$lym, v$neu))

  v10_log$info(sprintf("aMAD 锚点细胞数: %d / %d (%.1f%%)", sum(anchor_mask), nrow(meta),
                       100 * sum(anchor_mask) / nrow(meta)))

  # 计算 11 轴 + 嵌合度的动态阈值; 上皮/CAF/容量用 strict(5σ)，其余用默认(4σ)
  strict <- thr$amad$strict_n_mads %||% 5
  # 2026-05-17 实验过加 min_floor=0.10 想压住 WBC-20251203-1 那 14 个 leiden=0
  # 中性粒被误判 CTC, 但 68-sample cohort 跑发现损失 -1040 真癌细胞:
  # HeLa (鳞癌) / MDA-MB-231 (TNBC mesenchymal) / SK-BR-3 (HER2+) 这些细胞系
  # spike-in 的 Identity_Epithelial 自然 < 0.10 (低 keratin / mesenchymal 表达),
  # 真 patient CTC (CTC-20260101-1, RM260325-2 etc.) 也常 Identity_Epithelial 弱。
  # 已回退; HD CTC FP 暂保留, 等找到 epi-strength-agnostic 的 fix 思路再处理。
  dyn_thr_epi <- get_dynamic_threshold(v$epi, anchor_mask, n_mads = strict)
  dyn_thr_mye <- get_dynamic_threshold(v$mye, anchor_mask, min_floor = 0.08)
  dyn_thr_caf <- get_dynamic_threshold(v$caf, anchor_mask, n_mads = strict)
  dyn_thr_neu <- get_dynamic_threshold(v$neu, anchor_mask)
  dyn_thr_lym <- get_dynamic_threshold(v$lym, anchor_mask)
  dyn_thr_str <- get_dynamic_threshold(v$str, anchor_mask)
  dyn_thr_art <- get_dynamic_threshold(v$art, anchor_mask)
  dyn_thr_plt <- get_dynamic_threshold(v$plt, anchor_mask)
  dyn_thr_ery <- get_dynamic_threshold(v$ery, anchor_mask)
  dyn_thr_end <- get_dynamic_threshold(v$end, anchor_mask)
  dyn_thr_plasma <- get_dynamic_threshold(v$plasma, anchor_mask)

  # 二值化谱系标记: 超过患者专属动态阈值 → 视为该谱系阳性
  i_epi <- v$epi > dyn_thr_epi
  i_mye <- v$mye > dyn_thr_mye
  i_caf_core <- v$caf > dyn_thr_caf
  i_neu <- v$neu > dyn_thr_neu
  i_lym <- v$lym > dyn_thr_lym
  i_str <- v$str > dyn_thr_str
  i_art <- v$art > dyn_thr_art
  i_plt <- v$plt > dyn_thr_plt
  i_ery <- v$ery > dyn_thr_ery
  i_ery_total <- sum(i_ery, na.rm = TRUE)
  erythroid_genes_cfg          <- config$identity_axes$Erythroid %||% character(0)
  erythroid_marker_set_present <- paste(intersect(erythroid_genes_cfg, rownames(layer_data)), collapse = ",")
  i_end <- v$end > dyn_thr_end
  i_plasma <- v$plasma > dyn_thr_plasma
  # V12 §1.3: 势能主权对抗 — 浆细胞相对大小判定 (无硬阈值)
  dominates_plasma <- v$plasma > pmax(v$epi, v$caf, v$end)

  # ================================================================
  # V12.5 §3 前置: 正交界碑 (Orthogonal Bounding Box)
  # ================================================================
  # 彻底废除 V11 几何嵌合指数 Chimeric_Max = sqrt(val_epi × val_immune) +
  # 双胞锚点 bg_doublet_mask + dyn_thr_chimeric — 它们存在两处结构性缺陷:
  #   1. 锚点自含偏差 (Anchor Self-inclusion Bias): bg_doublet_mask 会被真正的
  #      CAML / 游离上皮 ambient 污染 → dyn_thr_chimeric 被抬到 0.89 级 → 胸水
  #      样本 CTC-20260101-1 CAML 漏抓为 0.
  #   2. 几何乘数陷阱 (Geometric Multiplier Trap): 纯正 A549 CTC 上皮分 0.8
  #      × ambient 髓系底噪 0.01 → sqrt(0.008) ≈ 0.089, 在干净样本上 MAD≈0
  #      时 dyn_thr_chimeric 触底到 min_floor=0.08, 纯正单体 CTC 被嵌合排他锁
  #      误杀 (A549 126 个 unresolved_tumor 根因), 同样波及 CTM / CAF 门控.
  #
  # V12.5 物理基础: UCell 秩和 (Rank) 在双胞和单体中同构 — 总 RNA 翻倍,
  # 游离 ambient 沾染量也同比翻倍, 相对排名完全一致. 但**注意**: Rank 同构
  # 只对**同谱系**双胞+单体 (例如 CTC+CTC 同源 CTM) 严格成立. 对**异谱系**
  # 双胞 (CAML = 巨噬 + 吞噬上皮碎片), 吞噬物的秩和分布与"单体同类细胞"
  # 不完全同构 — 吞噬碎片 val_epi 会被母体强髓系基因稀释, 双胞的 val_mye
  # 也会被吞入的上皮基因反向稀释.
  #
  # V12.5b 非对称混合判据: 上皮侧用弱档 aMAD, 免疫侧用 hema_imprint
  #
  # 为什么 strict 档 i_mye / i_neu / i_lym 对 CAML 不适用?
  #   anchor_mask 是纯健康 WBC 单体, anchor val_mye ≈ 0.5-0.7, strict 档
  #   天花板 (median + 5 × MAD) ≈ 0.7+. 真 CAML 双胞的免疫侧被吞噬上皮
  #   反向稀释到 0.1-0.3, 完全达不到 strict 档天花板 — 这是 "碾压 anchor
  #   上界" 语义在 "背景本来就高" 方向上的物理错误.
  #
  # 正确物理语义: 真 CAML 的免疫侧要求的是 "有造血/免疫 imprint", 而不是
  # "免疫信号异常强". 复用 V12.4 久经验证的 has_hema_imprint =
  # Identity_Hema_Imprint > 0 (基于 5 基因造血模块, 实际基因清单由
  # run_config.yaml:identity_axes.Hema_Imprint 定义, 当前为
  # PTPRC/CD34/CD14/ITGAM/CXCR4 的 UCell 分数. 注意 CD34/CXCR4 不是成熟
  # 白细胞特异 marker — CD34 在 TEC / HSC 表达, CXCR4 在部分肿瘤上皮
  # 内源表达 — 特异性不足的风险由 V12.5c 四重护栏 (i_epi_chimera 弱档,
  # any_leuko strict 档, !is_dbl 空间互斥, z_aneu) 联合压制; 详细诊断
  # 审计字段见 §5.1 hema_imprint_n_positive_genes_dist).
  # 它对 anchor 自身恒为 TRUE (anchor_mask 要求已含 has_hema_imprint),
  # 对纯 A549 CTM = FALSE (A549 虽有 CXCR4 内源但单基因 UCell > 0 阈值
  # 在 V12.5c 回归中实测 chimera_epi_hema_single_total=0, 安全), 对真
  # CAML = TRUE (母体巨噬细胞保留 hema 基因表达).
  #
  # epi 侧仍用弱档 aMAD: anchor val_epi ≈ 0, 弱档天花板 ≈ min_floor (0.05),
  # 真 CAML 被稀释的上皮信号 (0.1-0.3) 能破之, 纯 A549 CTM (val_epi ≈ 0.8)
  # 当然也能破. 但布尔 AND: is_dbl & i_epi_chimera & has_hema_imprint, 纯
  # A549 CTM 被 has_hema_imprint 挡住, 进不了 CAML/CHC/TIC 通道 → 几何陷阱
  # 依然安全.
  #
  # 方向分辨 (CHC vs TIC vs CAML mye/neu): 在满足 chimera_core 的前提下用
  # winner-takes-all 看 val_mye / val_neu / val_lym 谁最大归谁, 而不依赖
  # aMAD 天花板. 这样既保留方向语义, 又避免 strict 档对稀释免疫侧的误杀.
  mads_chimera <- thr$amad$chimera_n_mads %||% 2
  mads_plt_chimera <- thr$amad$plt_chimera_n_mads %||% mads_chimera
  dyn_thr_epi_chimera <- get_dynamic_threshold(v$epi, anchor_mask, n_mads = mads_chimera)
  dyn_thr_plt_chimera <- get_dynamic_threshold(v$plt, anchor_mask, n_mads = mads_plt_chimera)

  i_epi_chimera <- v$epi > dyn_thr_epi_chimera
  i_plt_chimera <- v$plt > dyn_thr_plt_chimera

  # V14 §Epic3 NE 轴动态阈值 (standard strict 档 + chimera 弱档)
  ne_n_mads       <- thr$amad$ne_n_mads %||% strict
  dyn_thr_ne      <- get_dynamic_threshold(v$ne, anchor_mask, n_mads = ne_n_mads)
  i_ne            <- safe_logical(v$ne > dyn_thr_ne)
  dyn_thr_ne_chimera <- get_dynamic_threshold(v$ne, anchor_mask, n_mads = mads_chimera)
  i_ne_chimera    <- safe_logical(v$ne > dyn_thr_ne_chimera)

  # V14a Part A: Immature_Neu 动态阈值 + anchor 背景监控
  im_neu_n_mads        <- thr$amad$im_neu_n_mads %||% 4
  dyn_thr_im_neu       <- get_dynamic_threshold(v$im_neu, anchor_mask, n_mads = im_neu_n_mads)
  is_immature_neu      <- safe_logical(v$im_neu > dyn_thr_im_neu)
  pct_immature_neu     <- 100 * mean(is_immature_neu, na.rm = TRUE)
  im_neu_anchor_median <- median(v$im_neu[anchor_mask], na.rm = TRUE)
  im_neu_anchor_mad    <- mad(v$im_neu[anchor_mask], constant = 1.4826, na.rm = TRUE)

  # V14a Part B: SCLC-P/Y strict 身份轴动态阈值
  sclc_p_n_mads   <- thr$amad$sclc_p_n_mads %||% strict
  sclc_y_n_mads   <- thr$amad$sclc_y_n_mads %||% strict
  dyn_thr_sclc_p  <- get_dynamic_threshold(v$sclc_p, anchor_mask, n_mads = sclc_p_n_mads)
  dyn_thr_sclc_y  <- get_dynamic_threshold(v$sclc_y, anchor_mask, n_mads = sclc_y_n_mads)
  i_sclc_p        <- safe_logical(v$sclc_p > dyn_thr_sclc_p)
  i_sclc_y        <- safe_logical(v$sclc_y > dyn_thr_sclc_y)
  i_sclc_y_strict <- safe_logical(i_sclc_y & !(v$end > dyn_thr_end) & !(v$str > dyn_thr_str))
  sclc_y_end_high    <- i_sclc_y & (v$end > dyn_thr_end)
  sclc_y_str_high    <- i_sclc_y & (v$str > dyn_thr_str)
  sclc_y_mye_high    <- i_sclc_y & (v$mye > dyn_thr_mye)
  sclc_y_plt_chimera <- i_sclc_y & i_plt_chimera

  # V14a Part B: SCLC-P/Y chimera 弱档（与 epi/ne 对称，防双胞假阴性）
  dyn_thr_sclc_p_chimera <- get_dynamic_threshold(v$sclc_p, anchor_mask, n_mads = mads_chimera)
  dyn_thr_sclc_y_chimera <- get_dynamic_threshold(v$sclc_y, anchor_mask, n_mads = mads_chimera)
  i_sclc_p_chimera <- safe_logical(v$sclc_p > dyn_thr_sclc_p_chimera)
  i_sclc_y_chimera <- safe_logical(v$sclc_y > dyn_thr_sclc_y_chimera)

  # V14a Part B: 扩展 i_tumor_chimera，加入 SCLC-P/Y 弱档
  i_tumor_chimera <- i_epi_chimera | i_ne_chimera | i_sclc_p_chimera | i_sclc_y_chimera

  # V14 §Epic3 广义嵌合核心 (V13: chimera_epi_hema_core → V14: chimera_tumor_hema_core)
  chimera_tumor_hema_core <- is_dbl & i_tumor_chimera & has_hema_imprint

  # 方向分辨 (winner-takes-all on mye / neu / lym, 不变)
  is_chimera_tumor_mye <- chimera_tumor_hema_core & (v$mye >= v$neu) & (v$mye >= v$lym)
  is_chimera_tumor_neu <- chimera_tumor_hema_core & (v$neu >  v$mye) & (v$neu >= v$lym)
  is_chimera_tumor_lym <- chimera_tumor_hema_core & (v$lym >  v$mye) & (v$lym >  v$neu)

  # SNAPSHOT 别名 (向后兼容: CAML/CHC/TIC/CTM 门控代码引用旧名称自动继承升级)
  # ⚠️ 这是值拷贝快照，非活引用。修改 chimera_tumor_hema_core 后必须同步更新以下别名。
  chimera_epi_hema_core <- chimera_tumor_hema_core
  is_chimera_epi_mye    <- is_chimera_tumor_mye
  is_chimera_epi_neu    <- is_chimera_tumor_neu
  is_chimera_epi_lym    <- is_chimera_tumor_lym

  get_max_score <- function(genes, cell_idx) {
      valid_genes <- intersect(genes, rownames(layer_data))
      if(length(valid_genes) == 0 || length(cell_idx) == 0) return(rep(0, length(cell_idx)))
      if(length(valid_genes) == 1) return(as.vector(layer_data[valid_genes, cell_idx]))
      return(apply(as.matrix(layer_data[valid_genes, cell_idx, drop=FALSE]), 2, max))
  }

  # V12 §3.1: burden 聚合 — 5 基因 log-normalized 求和，供 aMAD 动态锁使用
  # 真内皮共表达多个金标 → sum 高；ambient 单基因泄漏 → sum 低
  # anchor(健康 WBC) 的 sum 同步受 ambient 抬升 → dyn_thr 自动反映本批次泄漏配额
  get_sum_score <- function(genes, cell_idx) {
      valid_genes <- intersect(genes, rownames(layer_data))
      if(length(valid_genes) == 0 || length(cell_idx) == 0) return(rep(0, length(cell_idx)))
      if(length(valid_genes) == 1) return(as.vector(layer_data[valid_genes, cell_idx]))
      return(colSums(as.matrix(layer_data[valid_genes, cell_idx, drop=FALSE])))
  }

  get_mean_score <- function(genes, cell_idx) {
      valid_genes <- intersect(genes, rownames(layer_data))
      if(length(valid_genes) == 0 || length(cell_idx) == 0) return(rep(0, length(cell_idx)))
      if(length(valid_genes) == 1) return(as.vector(layer_data[valid_genes, cell_idx]))
      return(colMeans(as.matrix(layer_data[valid_genes, cell_idx, drop=FALSE])))
  }

  # PLA: 血小板侧弱档 + platelet burden 多基因物理锁 + hema_imprint.
  # i_plt_chimera 保留高敏感 rank 入口; burden_plt_core 要求核心血小板基因
  # 在 log-normalized 物理强度上越过 anchor-aMAD 天花板, 防止 B2M/ambient
  # 把普通 WBC doublet 推入 PLA。
  pla_burden_cfg <- thr$pla_burden %||% list()
  pla_burden_genes <- pla_burden_cfg$genes %||%
      c("PPBP", "PF4", "ITGA2B", "GP9", "SELP", "GP1BA")
  pla_burden_agg <- pla_burden_cfg$aggregation %||% "sum"
  get_pla_burden <- switch(pla_burden_agg,
      "max"  = get_max_score,
      "sum"  = get_sum_score,
      "mean" = get_mean_score,
      stop(sprintf("Unknown thresholds$pla_burden$aggregation: %s (expected sum/max/mean)", pla_burden_agg))
  )
  pla_burden_genes_present <- intersect(pla_burden_genes, rownames(layer_data))
  burden_plt_core <- get_pla_burden(pla_burden_genes, 1:nrow(meta))
  dyn_thr_plt_burden <- get_dynamic_threshold(
      burden_plt_core, anchor_mask,
      n_mads    = pla_burden_cfg$n_mads    %||% strict,
      min_floor = pla_burden_cfg$min_floor %||% 0.0
  )
  i_plt_burden <- burden_plt_core > dyn_thr_plt_burden
  is_chimera_pla_leuko_pre_burden <- is_dbl & i_plt_chimera & has_hema_imprint
  # 浆细胞-血小板聚集比较罕见且难和 PLA 区分, 此处让 plasma 走 hema imprint
  # 一起处理 (plasma 也属于淋巴系的一部分).
  is_chimera_pla_leuko <- is_chimera_pla_leuko_pre_burden & i_plt_burden
  pla_burden_vetoed <- sum(is_chimera_pla_leuko_pre_burden & !i_plt_burden, na.rm = TRUE)

  v10_log$info(sprintf(
      "V13 PLA 正交界碑 (epi n_mads=%d, plt n_mads=%d + platelet burden): dyn_thr_epi_chimera=%.3f | dyn_thr_plt_chimera=%.3f | dyn_thr_plt_burden=%.3f | chimera_epi_hema_core=%d | is_chimera_epi_{mye,neu,lym}=%d/%d/%d | PLA pre_burden=%d final=%d vetoed=%d",
      mads_chimera, mads_plt_chimera, dyn_thr_epi_chimera, dyn_thr_plt_chimera,
      dyn_thr_plt_burden,
      sum(chimera_epi_hema_core, na.rm = TRUE),
      sum(is_chimera_epi_mye, na.rm = TRUE),
      sum(is_chimera_epi_neu, na.rm = TRUE),
      sum(is_chimera_epi_lym, na.rm = TRUE),
      sum(is_chimera_pla_leuko_pre_burden, na.rm = TRUE),
      sum(is_chimera_pla_leuko, na.rm = TRUE),
      pla_burden_vetoed))

  # V12 §3 前置: 废除血小板垃圾论 (V12 补丁)
  # fatal_trash: 仅皮肤伪影 + 红细胞碎片; 血小板已移至 any_blood
  fatal_trash <- i_art | i_ery
  # any_blood: 泛血液底色 (含血小板)，用于 CEC/TEC 等非恶性通道的底色屏蔽
  any_blood <- i_mye | i_lym | i_neu | i_plasma | i_plt
  # any_leuko: 纯白细胞底色 (不含血小板)，专供 mCTC 门控
  # 生物学依据: 间质化 CTC 最易裹挟血小板铠甲 (TGF-β 驱动 EMT + 抗剪切力保护)，
  # 如果用 any_blood 会误杀携带血小板的极危 mCTC; z_aneu 铁锁已保证恶性核型
  # 2026-05-17 实验过把 PanLeuko_Class Ref_* 加入 union, 在 68-sample cohort 上
  # 导致 -1033 cells (HeLa/A549/MDA-MB-231 spike-in + 真 patient CTC 大量误伤),
  # 因为 cytokine 通路 / EMT / 谱系可塑性的真癌细胞 PanLeuko 常被误标 Ref_*。
  # 已回退; PanLeuko Ref 信号仅在下游 B.6 (compute_panleuko_ref_confirmed_mask)
  # 的 Immune-Imprinted bucket 上窄使用 — 那里上游已剔除所有 CTC 变体, 安全。
  any_leuko <- i_mye | i_lym | i_neu | i_plasma
  # V14a Part B: 复合 tumor identity 变量
  i_sclc_identity      <- i_sclc_p | i_sclc_y_strict
  i_tumor_identity     <- i_epi | i_str | i_ne | i_sclc_identity
  tumor_identity_break <- (v$epi > dyn_thr_epi) | i_ne | i_sclc_identity
  any_tumor <- i_tumor_identity

  as.list(environment())
}
