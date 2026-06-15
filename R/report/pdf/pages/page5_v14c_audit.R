# =============================================================================
# R/report/pdf/pages/page5_v14c_audit.R — V14c cell-level malignancy audit page
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 Page 5 ----, has_scores 守卫 + 整块平移）。
# 函数体一字未改，逐字节回归由 tests/golden/ 网保证。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# Task 3: 把 shadow 反证检测器的 per-cell 排除信号接入 meta（供本页展示，不改分类）。
#   · WBC_Similarity_Score：已由 Python 03b → bridge → metadata.csv 写入 meta（[0,1]，越高越像健康 WBC）。
#   · ScVI_OOD_Distance：从 sidecar <sample_dir>/scvi_ood/scores.csv 按 barcode 接入
#     （latent-kNN 距离，未标定、仅平台内可比；越低=越落在良性流形=对疑似癌的排除信号）。
# 两者缺失 → 列为 NA（page5 显示「—」），优雅降级。weight=0：绝不进 Anti_Evidence_Score / Final_Subtype。
attach_exclusion_signals <- function(meta, sample_dir, config) {
  if (is.null(meta) || !is.data.frame(meta)) return(meta)
  if (!"WBC_Similarity_Score" %in% colnames(meta)) meta$WBC_Similarity_Score <- NA_real_
  if (!"ScVI_OOD_Distance"    %in% colnames(meta)) meta$ScVI_OOD_Distance    <- NA_real_

  scores_csv <- file.path(sample_dir, "scvi_ood", "scores.csv")
  if (file.exists(scores_csv)) {
    tbl <- tryCatch(utils::read.csv(scores_csv, stringsAsFactors = FALSE, check.names = FALSE),
                    error = function(e) NULL)
    cfg <- (config$malignancy_detectors %||% list())$scvi_ood %||% list()
    score_col <- cfg$score_column %||% "ScVI_OOD_Score"
    if (!is.null(tbl) && nrow(tbl) > 0 && "barcode" %in% names(tbl) && score_col %in% names(tbl)) {
      idx <- match(rownames(meta), as.character(tbl$barcode))
      meta$ScVI_OOD_Distance <- suppressWarnings(as.numeric(tbl[[score_col]][idx]))
    }
  }
  meta
}

# scVI「像白细胞」二值判定 —— 同样本/同平台内校准。scVI latent-kNN 距离未标定、仅同平台内
# 可比、绝不可用绝对阈值跨样本：此约束来自 scVI detector 设计本身（python/03c_scvi_ood.py
# 头注 + ScanviScorer：原始距离 rank-based、每平台独立参考强制；亦见本页下方 caption 既有说明）。
# 用「本样本负对照」（参考白细胞）定操作点则遵循 lessons §0.18 的样本内负对照原则。
# 参考分布 = 本样本 PanLeuko Ref_* 白细胞的 scVI 距离；一个疑似恶性细胞的 scVI 距离 ≤ 参考
# 白细胞 P90 = scVI 无法把它与白细胞区分 = 判「像白细胞」（排除倾向）。带 scVI 距离的参考
# 白细胞 < 20 个 → 无法校准、返回 NA（列显示「?」）。纯 advisory：weight=0，不改任何细胞分类。
SCVI_WBC_LIKE_REF_Q   <- 0.90   # 参考白细胞距离上分位（操作点）
SCVI_WBC_LIKE_MIN_REF <- 20     # 校准所需最少参考白细胞数
scvi_wbc_like_flag <- function(meta) {
  out <- rep(NA, nrow(meta))
  if (!"ScVI_OOD_Distance" %in% colnames(meta) || !"PanLeuko_Class" %in% colnames(meta)) return(out)
  d <- suppressWarnings(as.numeric(meta$ScVI_OOD_Distance))
  is_ref_leuko <- grepl("^Ref_", as.character(meta$PanLeuko_Class)) & !is.na(d)
  if (sum(is_ref_leuko) < SCVI_WBC_LIKE_MIN_REF) return(out)   # 校准样本不足 → 不判
  thr <- as.numeric(stats::quantile(d[is_ref_leuko], SCVI_WBC_LIKE_REF_Q, na.rm = TRUE))
  ifelse(is.na(d), NA, d <= thr)
}

# Page 5: V14c 细胞级恶性证据栈审计页
render_page5_v14c_audit <- function(meta, cls) {
  has_scores <- "Cell_Level_Malignancy_Score" %in% colnames(meta) &&
                any(!is.na(meta$Cell_Level_Malignancy_Score))
  if (has_scores) {
    # Tier 中文标签与定义（用于 x 轴标签和图例）
    tier_cn_label <- c(
      "High"                 = "高证据\n(≥0.45分)",
      "Intermediate"         = "中等证据\n(≥0.30分)",
      "Low"                  = "低证据\n(≥0.10分)",
      "Minimal"              = "极弱证据\n(<0.10分)",
      "Blood_Lineage_Favored"= "血系反证据\n主导",
      "Not_Evaluable"        = "无法评分"
    )
    tier_order <- names(tier_cn_label)

    # 区块 1：Tier 分布条形图
    plot_df <- meta[!is.na(meta$Malignancy_Evidence_Tier), ]
    plot_df$Tier_CN <- factor(
      tier_cn_label[plot_df$Malignancy_Evidence_Tier],
      levels = unname(tier_cn_label)
    )
    plot_df$细胞大类 <- "其他候选（背景）"
    ctc_labels <- c("CTC-Naked","CTC-Cloaked","CTM","mCTC","LP-CTC")
    plot_df$细胞大类[plot_df$Final_Subtype %in% ctc_labels] <- "CTC 家族"
    plot_df$细胞大类[grepl("Unresolved|未定类", plot_df$Final_Subtype)] <- "肿瘤样未定类细胞"
    plot_df$细胞大类 <- factor(plot_df$细胞大类, levels = c("CTC 家族", "肿瘤样未定类细胞", "其他候选（背景）"))
    # "#DC143C" = crimson 的 RGB hex（farver 2.1.2 不识别 "crimson" 颜色名，会中断渲染）
    category_colors <- c("CTC 家族"="#DC143C", "肿瘤样未定类细胞"="darkorange", "其他候选（背景）"="grey70")

    p_tier_bar <- ggplot(plot_df, aes(x = Tier_CN, fill = 细胞大类)) +
      geom_bar(position = "stack", width = 0.7) +
      geom_text(stat = "count", aes(label = after_stat(count)), position = position_stack(vjust = 0.5),
                size = 2.8, family = "notosans", color = "white", fontface = "bold") +
      scale_fill_manual(values = category_colors) +
      labs(title = "恶性证据分级分布", x = "证据等级", y = "细胞数量", fill = "细胞大类") +
      theme_minimal(base_family = "notosans") +
      theme(axis.text.x = element_text(size = 7.5, lineheight = 1.1),
            axis.title = element_text(size = 9),
            legend.position = "bottom",
            legend.text = element_text(size = 8),
            plot.title = element_text(size = 11, face = "bold", hjust = 0.5))

    # 区块 2：疑似恶性细胞的排除证据明细
    # 范围 = CTC 家族（已判恶性）∪ 高证据未定类。复核者需对所有「被当作癌」的细胞看到
    # 可能的排除信号（WBC 相似 / scVI 落在良性流形），否则看不到「这个 CTC 其实很像 WBC」。
    if (!"WBC_Similarity_Score" %in% colnames(meta)) meta$WBC_Similarity_Score <- NA_real_
    if (!"ScVI_OOD_Distance"    %in% colnames(meta)) meta$ScVI_OOD_Distance    <- NA_real_
    meta$ScVI_WBC_Like <- scvi_wbc_like_flag(meta)   # 二值「像白细胞」（同样本 P90 校准，weight=0）
    ctc_family_labels <- c("CTC-Naked", "CTC-Cloaked", "CTM", "mCTC", "LP-CTC")
    suspect_mask <- (meta$Final_Subtype %in% ctc_family_labels) |
                    (!is.na(meta$Malignancy_Evidence_Tier) & meta$Malignancy_Evidence_Tier == "High" &
                     grepl("Unresolved|未定类", meta$Final_Subtype))
    high_unres_df <- meta[which(suspect_mask), ]
    # scVI「像白细胞」计数 —— 统计全部疑似恶性细胞（非仅展示前20）：K 判像白细胞 / N 有 scVI 评分。
    scvi_suspect_total   <- nrow(high_unres_df)
    scvi_suspect_scored  <- sum(!is.na(high_unres_df$ScVI_WBC_Like))
    scvi_suspect_wbclike <- sum(high_unres_df$ScVI_WBC_Like, na.rm = TRUE)

    subtype_cn <- function(x) {
      dplyr::case_when(
        x == "Tumor-like Unresolved (CNV+)"                     ~ "CNV+未定类肿瘤样",
        x == "Tumor-like Unresolved (CNV+, Immune-Imprinted)"   ~ "CNV+免疫印记未定类",
        x == "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)"  ~ "CNV+白细胞谱系未定类",
        x == "Tumor-like Unresolved (CNV+, Lineage/QC-Limited)" ~ "CNV+谱系/QC受限未定类",
        TRUE ~ substr(x, 1, 18)
      )
    }
    cnv_class_cn <- function(x) {
      dplyr::case_when(
        x == "Confident_CNV"        ~ "双层确认",
        x == "Supported_CNV"        ~ "BAF支持",
        x == "Expression_Only_CNV"  ~ "仅表达层",
        x == "BAF_Only_CNV"         ~ "仅BAF",
        x == "BAF_Refuted_CNV"      ~ "BAF否决",
        x == "No_CNV_Evidence"      ~ "无CNV",
        TRUE ~ ifelse(is.na(x), "未知", as.character(x))
      )
    }

    # 排除信号格式化：NA → "—"；WBC 相似 [0,1]、scVI 距离原始值，均保留 2 位。
    fmt_excl <- function(x) ifelse(is.na(x), "—", formatC(round(as.numeric(x), 2), format = "f", digits = 2))
    # scVI「像白细胞」二值：是/否，未评分或无法校准 → 「?」
    fmt_wbc_like <- function(x) ifelse(is.na(x), "?", ifelse(as.logical(x), "是", "否"))
    if (nrow(high_unres_df) > 0) {
      high_unres_df <- high_unres_df[order(-high_unres_df$Cell_Level_Malignancy_Score), ]
      display_df <- head(high_unres_df, 20)
      table_data <- data.frame(
        条码        = substr(rownames(display_df), 1, 12),
        分类        = subtype_cn(display_df$Final_Subtype),
        综合         = round(display_df$Cell_Level_Malignancy_Score, 3),
        CNV          = round(display_df$CNV_Evidence_Score,          3),
        身份         = round(display_df$Tumor_Identity_Score,        3),
        反证据       = round(display_df$Anti_Evidence_Score,         3),
        CNV分类      = cnv_class_cn(display_df$CNV_Evidence_Class),
        `WBC相似↑`   = fmt_excl(display_df$WBC_Similarity_Score),
        `scVI距离↓`  = fmt_excl(display_df$ScVI_OOD_Distance),
        `scVI≈WBC`   = fmt_wbc_like(display_df$ScVI_WBC_Like),
        check.names = FALSE
      )
      tt <- gridExtra::ttheme_minimal(
        base_size = 6.2, base_family = "notosans",
        core    = list(fg_params = list(hjust = 0, x = 0.05), bg_params = list(col = "grey90", lwd = 0.5)),
        colhead = list(fg_params = list(fontface = "bold", col = "white"), bg_params = list(fill = "#4682B4"))
      )
      p_unres_table <- gridExtra::tableGrob(table_data, theme = tt, rows = NULL)
      p_unres_view  <- wrap_elements(p_unres_table) +
        labs(title = "疑似恶性细胞排除证据明细（CTC 家族 + 高证据未定类，前20名，按综合评分降序）") +
        theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5, family = "notosans"))
    } else {
      max_score <- if (any(!is.na(meta$Cell_Level_Malignancy_Score))) max(meta$Cell_Level_Malignancy_Score, na.rm = TRUE) else 0
      p_unres_view <- ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = sprintf("本样本无 CTC 家族或高证据未定类的疑似恶性细胞\n候选宇宙中最高综合评分 = %.3f", max_score),
                 family = "notosans", size = 3.5, color = "grey40", hjust = 0.5) +
        labs(title = "疑似恶性细胞排除证据明细") +
        theme_void() +
        theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5, family = "notosans"))
    }

    # 区块 3：评分方法说明与摘要
    caption_text <- sprintf(
      paste0(
        "【V14c 细胞级恶性证据栈 — Phase 1 审计层，不改变任何细胞分类】\n",
        "候选宇宙（具有 CNV 证据的细胞）：%d 个 | 可评分：%d 个 | 高证据级：%d 个 | 高证据未定类：%d 个\n\n",
        "【分级定义】\n",
        "高证据（综合评分 ≥ 0.45）：CNV 信号、肿瘤身份信号均较强，血系反证据较弱；建议优先人工复核\n",
        "中等证据（0.30–0.45）：至少一类证据支持，但综合强度不足高级门槛\n",
        "低证据（0.10–0.30）：弱阳性 CNV 或肿瘤身份信号，生物学意义有限\n",
        "极弱证据（< 0.10）：证据极弱或抵消，归入背景波动范围\n",
        "血系反证据主导：反证据评分 > 0.5（高度疑似活化白细胞/双胞子/血系噪声），综合评分无意义\n",
        "无法评分：CNV Z 评分与肿瘤身份评分均为 0 或缺失\n\n",
        "【评分组成】综合分 = 0.35×CNV证据 + 0.30×肿瘤身份 + 0.20×血系距离 − 0.50×反证据。",
        "血系反证据主导（%d个）细胞以紫色标识，已优先标注。\n\n",
        "【排除信号（WBC相似↑ / scVI距离↓）—— 仅供人工复核，当前 weight=0、不参与分类】\n",
        "对一个被判为「疑似恶性」的细胞：WBC相似度越高（↑，越像健康白细胞转录组）、或 scVI OOD 距离越低",
        "（↓，越落在良性参考流形内）= 越可能是误捕白细胞/良性，即排除倾向越强。「—」=该细胞未评估",
        "（Python 03b / scVI sidecar 未跑）。scVI 距离未标定、仅同平台内可比，不可跨样本直接比大小。\n\n",
        "【scVI≈WBC 二值判定（同样本校准）】疑似恶性细胞的 scVI 距离若 ≤ 本样本参考白细胞",
        "（PanLeuko Ref_*）距离 P90，即 scVI 无法将其与白细胞区分 → 判「是」（排除倾向）。",
        "本样本 %d 个疑似恶性细胞中，%d 个有 scVI 评分、其中 %d 个被 scVI 判为像白细胞；",
        "「?」=无评分或参考白细胞 < 20 无法校准。仍 weight=0、不改任何分类。"
      ),
      sum(!is.na(meta$Cell_Level_Malignancy_Score)),
      cls$malignancy_score_evaluable_total     %||% 0L,
      cls$malignancy_score_high_total          %||% 0L,
      cls$unresolved_high_malignancy_score_total %||% 0L,
      cls$malignancy_score_blood_favored_total %||% 0L,
      scvi_suspect_total,
      scvi_suspect_scored,
      scvi_suspect_wbclike
    )
    p_caption <- ggplot() +
      annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "#EBF5FB", color = "#2E86C1", linewidth = 0.5) +
      annotate("text", x = 0.015, y = 0.97, label = caption_text,
               hjust = 0, vjust = 1, size = 2.6, family = "notosans", lineheight = 1.25, color = "#1a5276") +
      theme_void() + xlim(0, 1) + ylim(0, 1)

    # 组合页面：竖向堆叠——证据明细表加了 WBC/scVI 排除两列共 9 列，需占满整页宽度才清晰。
    p_page5 <- (p_tier_bar / p_unres_view / p_caption) +
               plot_layout(heights = c(2.4, 3.2, 2.4)) +
               plot_annotation(
                 title    = "V14c 细胞级恶性证据审计",
                 subtitle = "多维连续评分辅助层（Phase 1）+ scVI/WBC 排除信号——仅供参考，不直接影响稀有细胞分类结果",
                 theme    = theme(
                   plot.title    = element_text(size = 14, face = "bold", family = "notosans", hjust = 0.5),
                   plot.subtitle = element_text(size = 9,  color = "grey40", family = "notosans", hjust = 0.5)
                 )
               )
    print(p_page5)
  }
}
