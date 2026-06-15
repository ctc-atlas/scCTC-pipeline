# =============================================================================
# R/report/pdf/pages/page7d_malignancy_confirmation.R
# Page 7d: 恶性确认置信度分级 + BAF 焦点等位失衡明细 (ADVISORY)
# =============================================================================
# 渲染 malignancy_confirmation.R 的 population 级分级（可伪造性阶梯 §0.18 / §5.10）。
# 三屏：(1) 分级记分卡（焦点等位确认领衔的强层 + 表达/SCEVAN/中性粒中层）；
#      (2) 逐段等位明细表（Numbat segs_consensus 统计场 n_snps/跨度/LLR_y/档）；
#      (3) 内嵌 Numbat bulk 图（per-cell 真 BAF 密度，"看图"核）。
# ADVISORY：不改恶性计数与 CTC 判定。风格平移自 page7b_numbat.R。
# =============================================================================

render_page7d_malignancy_confirmation <- function(conf, sample_dir = NULL) {
  if (is.null(conf)) return(invisible())

  if (conf$grade %in% c("NO_TUMOR", "INSUFFICIENT")) {
    msg <- if (identical(conf$grade, "NO_TUMOR"))
      "无 Verified_Tumor 细胞\n未做恶性确认分级"
    else
      sprintf("Verified_Tumor 仅 %d 颗（< 分级阈值）\n群体过小，不足以给出置信度分级", conf$n_verified_tumor)
    p <- ggplot() + theme_void() +
      annotate("text", x = 0.5, y = 0.5, size = 7, color = "grey50", fontface = "italic", label = msg) +
      labs(title = "恶性确认置信度分级 (Malignancy Confirmation — Advisory)") +
      theme(plot.title = element_text(size = 14, face = "bold", family = "notosans", hjust = 0.5))
    print(p)
    return(invisible())
  }

  th  <- conf$thresholds
  pct <- function(x) if (is.na(x)) "—" else sprintf("%.0f%%", 100 * x)

  # ── 屏 1：分级记分卡 ────────────────────────────────────────────────────────
  rows <- data.frame(
    指标 = c(
      "恶性确认分级",
      "Verified_Tumor 细胞数",
      "【强层】BAF 焦点等位确认",
      "   ·最强等位事件",
      "【中层】表达+Numbat克隆后验强 (Confident_CNV) 占比",
      "   ·相对 spike-in 基线 (faintness)",
      "SCEVAN 独立算法判 tumor 占比",
      "中性粒逃逸占比 (谱系混淆风险)"
    ),
    值 = c(
      sprintf("%s — %s", conf$grade, conf$grade_cn),
      as.character(conf$n_verified_tumor),
      sprintf("%s — %s", conf$baf_verdict, conf$baf_cn),
      conf$baf_best_txt,
      sprintf("%s  (基线 %s；非'等位失衡'，是克隆后验)", pct(conf$confident_frac), pct(th$spikein_confident_baseline)),
      sprintf("%.2f×  (<%.2f× 即判 faint)", conf$faintness_ratio, th$faint_confident_max / th$spikein_confident_baseline),
      sprintf("%s", pct(conf$scevan_frac)),
      sprintf("%s  (多为 ambient 灌注；仅在表达证据不强时才作谱系存疑)", pct(conf$neutro_escape_frac))
    ),
    stringsAsFactors = FALSE
  )

  grade_color <- c(
    ALLELE_CONFIRMED  = "#1B7837",  # 深绿：强等位确认（顶）
    ALLELE_SUPPORTED  = "#7FBF7B",  # 浅绿：弱等位支持
    EXPRESSION_STRONG = "#2C7FB8",  # 蓝：表达强但无等位确认
    MODERATE          = "#D9A300",
    LOW_FAINT         = "#C0392B",
    SUSPECT_LINEAGE   = "#8B0000"
  )[[conf$grade]]
  if (is.null(grade_color)) grade_color <- "grey40"

  tt_theme <- gridExtra::ttheme_minimal(
    core    = list(fg_params = list(fontsize = 10, fontfamily = "notosans", hjust = 0, x = 0.02),
                   bg_params = list(fill = c("grey97", "white"))),
    colhead = list(fg_params = list(fontsize = 12, fontface = "bold", fontfamily = "notosans"))
  )
  p_tbl <- gridExtra::tableGrob(rows, theme = tt_theme, rows = NULL)
  cap   <- stringr::str_wrap(conf$rationale, width = 100)

  p_page7d <- wrap_elements(p_tbl) +
    plot_annotation(
      title    = "恶性确认置信度分级 (Malignancy Confirmation Confidence — ADVISORY)",
      subtitle = sprintf("分级: %s    ·    advisory，不改变恶性计数与 CTC 临床判定", conf$grade),
      caption  = cap,
      theme = theme(
        plot.title    = element_text(size = 14, face = "bold", family = "notosans", hjust = 0.5),
        plot.subtitle = element_text(size = 11, face = "bold", color = grade_color, family = "notosans", hjust = 0.5),
        plot.caption  = element_text(size = 9, color = "grey35", family = "notosans", hjust = 0)
      )
    )
  print(p_page7d)

  # ── 屏 2：逐段等位失衡明细（Numbat segs_consensus 统计场：n_snps/跨度/LLR_y/档）──────
  baf <- conf$baf
  un  <- if (!is.null(baf)) baf$segs else NULL

  if (is.null(un) || nrow(un) == 0) {
    note <- if (!is.null(baf) && identical(baf$verdict, "NO_ALLELE_DATA"))
      "无 Numbat segs_consensus（numbat 未跑）"
    else
      "终轮无非平衡等位段（全平衡 / WGD / 中性）\nBAF 物理上看不到平衡倍增 → 无法等位确认，但不代表非恶性"
    p2 <- ggplot() + theme_void() +
      annotate("text", x = 0.5, y = 0.5, size = 6, color = "grey50", fontface = "italic", label = note) +
      labs(title = "BAF 焦点等位失衡明细 (Allelic Imbalance Detail)") +
      theme(plot.title = element_text(size = 14, face = "bold", family = "notosans", hjust = 0.5))
    print(p2)
  } else {
    truncated <- nrow(un) > 15
    if (truncated) un <- un[1:15, , drop = FALSE]
    state_cn  <- c(amp = "扩增", del = "缺失", loh = "杂合缺失(LOH)")
    tier_cn   <- c(strong = "✓ 强确认", supported = "○ 弱支持", chr19 = "chr19 伪影(排除)", fail = "未达统计阈")
    seg_df <- data.frame(
      `染色体段` = paste0("chr", un$chrom, ":", un$seg),
      `类型`     = ifelse(un$state %in% names(state_cn), state_cn[un$state], un$state),
      n_snps     = ifelse(is.na(un$n_snps), "—", as.character(un$n_snps)),
      `跨度Mb`   = ifelse(is.na(un$mb), "—", sprintf("%.0f", un$mb)),
      `LLR_y(等位)` = ifelse(is.na(un$llr_y), "—", sprintf("%.0f", un$llr_y)),
      `档`       = ifelse(un$tier %in% names(tier_cn), tier_cn[un$tier], un$tier),
      stringsAsFactors = FALSE, check.names = FALSE
    )
    row_col <- ifelse(un$tier == "strong", "#1B7837",
                ifelse(un$tier == "supported", "#D9A300",
                  ifelse(un$tier == "chr19", "grey55", "grey40")))
    tt_seg <- gridExtra::ttheme_minimal(
      core = list(fg_params = list(fontsize = 10, fontfamily = "notosans", col = row_col),
                  bg_params = list(fill = c("grey97", "white"))),
      colhead = list(fg_params = list(fontsize = 11, fontface = "bold", fontfamily = "notosans", col = "black"),
                     bg_params = list(fill = "grey85"))
    )
    p_seg <- gridExtra::tableGrob(seg_df, theme = tt_seg, rows = NULL)
    th <- conf$thresholds_baf %||% tryCatch(baf_imbalance_thresholds(NULL), error = function(e) NULL)
    rule <- if (!is.null(th)) sprintf("确认规则(组合拳): 非 chr19 且 n_snps≥%d 且 跨度≥%dMb 且 LLR_y≥%g(强)/%g(弱支持)",
                                      th$n_snps_min, th$seg_mb_min, th$llr_y_strong, th$llr_y_supported) else ""
    p_seg_page <- wrap_elements(p_seg) +
      plot_annotation(
        title    = "焦点等位失衡明细 — Numbat segs_consensus 统计场",
        subtitle = paste0(rule, if (truncated) "  · 仅显示 LLR_y 最强 15 段" else ""),
        caption  = "LLR_y=Numbat 等位 LLR(已综合 细胞数×SNP数×偏离+within-sample 正常参考，对全局相位偏移 robust)，是主裁; n_snps 防抛硬币、跨度防 ASE。绿=强确认，黄=弱支持，灰=chr19/未达阈。逐细胞真 BAF 密度见下页内嵌图。",
        theme = theme(
          plot.title    = element_text(size = 13, face = "bold", family = "notosans", hjust = 0.5),
          plot.subtitle = element_text(size = 9, color = "grey40", family = "notosans", hjust = 0.5),
          plot.caption  = element_text(size = 8, color = "grey45", family = "notosans", hjust = 0)
        )
      )
    print(p_seg_page)
  }

  # ── 屏 3：嵌入 Numbat bulk 克隆图（"看图"——密度/带状/正常基线，难造假）──────
  render_numbat_plot_page(sample_dir)
  invisible()
}

# 嵌入 Numbat bulk_clones_final.png（终轮各克隆的 expression+BAF 双轨图）。
# 失败（无图 / 无 png 包）→ 文字提示 + 文件路径，不阻断报告。
render_numbat_plot_page <- function(sample_dir) {
  if (is.null(sample_dir) || !nzchar(sample_dir)) return(invisible())
  png_path <- file.path(sample_dir, "numbat", "bulk_clones_final.png")
  title_txt <- "Numbat 克隆等位/表达双轨图 (Allele+Expr per Clone — 看图核密度/带状/正常基线)"
  ok <- requireNamespace("png", quietly = TRUE) && file.exists(png_path)
  if (ok) {
    img <- tryCatch(png::readPNG(png_path), error = function(e) NULL)
    if (!is.null(img)) {
      g <- grid::rasterGrob(img, interpolate = TRUE)
      p <- wrap_elements(g) +
        plot_annotation(
          title   = title_txt,
          caption = "下轨 pHF=相位化 BAF：真等位事件须为密集点构成的带状偏移、横跨臂级、且正常克隆(灰)稳在 0.5；稀疏散点/单基因深坑=噪声(§5.10)。",
          theme = theme(
            plot.title   = element_text(size = 13, face = "bold", family = "notosans", hjust = 0.5),
            plot.caption = element_text(size = 8, color = "grey45", family = "notosans", hjust = 0)
          )
        )
      print(p)
      return(invisible())
    }
  }
  msg <- if (!file.exists(png_path)) "Numbat bulk_clones_final.png 不存在（numbat 未跑或无克隆）"
         else sprintf("（png 包不可用，无法内嵌）请直接打开:\n%s", png_path)
  p <- ggplot() + theme_void() +
    annotate("text", x = 0.5, y = 0.5, size = 5, color = "grey50", fontface = "italic", label = msg) +
    labs(title = title_txt) +
    theme(plot.title = element_text(size = 13, face = "bold", family = "notosans", hjust = 0.5))
  print(p)
  invisible()
}
