# =============================================================================
# R/report/pdf/pages/page7b_numbat.R — Numbat clonal CNV summary page (+segs)
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 L1041-1138 整块平移）。
# 函数体一字未改，逐字节回归由 tests/golden/ 网保证。
# =============================================================================

# Page 7b: Numbat 克隆组学摘要 + 染色体段明细
render_page7b_numbat <- function(nb_summary) {
      nb <- if (!is.null(nb_summary)) nb_summary else list(numbat_ran = FALSE)
      if (isTRUE(nb$numbat_ran)) {
          fmt_na <- function(x, digits = 0)
              if (is.na(x)) "—" else if (digits > 0) format(round(x, digits), nsmall = digits) else as.character(x)
          nb_rows <- data.frame(
            指标 = c("Numbat 状态", "EM 迭代轮次", "评估细胞总数",
                     "Numbat 验证肿瘤细胞", "Numbat 正常细胞",
                     "检测恶性克隆数", "肿瘤细胞均值 p_cnv",
                     "CNV 片段数 (非二倍体)", "LOH 片段 / 扩增 / 缺失",
                     "受累染色体数", "CNV 总覆盖 (Mb)"),
            值 = c(
              sprintf("已运行 (%d 轮迭代)", nb$numbat_iterations),
              fmt_na(nb$numbat_iterations),
              fmt_na(nb$numbat_cells_evaluated),
              fmt_na(nb$numbat_tumor_cells_n),
              fmt_na(nb$numbat_normal_cells_n),
              fmt_na(nb$numbat_clone_count),
              fmt_na(nb$numbat_mean_p_cnv_tumor, 4),
              fmt_na(nb$numbat_cnv_seg_n),
              sprintf("%s / %s / %s",
                      fmt_na(nb$numbat_loh_seg_n),
                      fmt_na(nb$numbat_amp_seg_n),
                      fmt_na(nb$numbat_del_seg_n)),
              fmt_na(nb$numbat_cnv_chrom_n),
              fmt_na(nb$numbat_cnv_mb_total, 2)
            ),
            stringsAsFactors = FALSE
          )
          nb_rows <- nb_rows[c(1, 3:11), ]  # 去掉冗余的"迭代轮次"行 (已在状态行显示)
          tt_theme_nb <- gridExtra::ttheme_minimal(
            core    = list(fg_params = list(fontsize = 11, fontfamily = "notosans")),
            colhead = list(fg_params = list(fontsize = 12, fontface = "bold", fontfamily = "notosans"))
          )
          p_nb_tbl <- gridExtra::tableGrob(nb_rows, theme = tt_theme_nb, rows = NULL)
          p_page7b <- wrap_elements(p_nb_tbl) +
            plot_annotation(
              title    = "Numbat 等位基因 CNV 克隆组学摘要 (Allele-aware Clonal CNV Summary)",
              subtitle = "基于 clone_post + segs_consensus 最终迭代",
              theme = theme(
                plot.title    = element_text(size = 14, face = "bold", family = "notosans", hjust = 0.5),
                plot.subtitle = element_text(size = 10, color = "grey40", family = "notosans", hjust = 0.5)
              )
            )
          print(p_page7b)

          # ── 染色体级 CNV 段明细表 ──────────────────────────────────────────
          # 仅渲染非中性段（已在 read_numbat_summary 中提取，零额外 IO）
          if (!is.null(nb$numbat_segs_df) && nrow(nb$numbat_segs_df) > 0) {
            seg_df <- nb$numbat_segs_df
            # 变异类型着色：扩增=红系，缺失=蓝系，LOH=橙系
            state_color_map <- c(
              "扩增"       = "#DC143C", "双倍扩增"  = "#8B0000",
              "缺失"       = "#1E90FF", "双倍缺失"  = "#00008B",
              "杂合性缺失" = "#FF8C00"
            )
            row_colors <- state_color_map[seg_df$变异类型]
            row_colors[is.na(row_colors)] <- "grey40"

            tt_theme_seg <- gridExtra::ttheme_minimal(
              core = list(
                fg_params = list(fontsize = 10, fontfamily = "notosans",
                                 col = row_colors, fontface = "plain"),
                bg_params = list(fill = c("grey97", "white"))
              ),
              colhead = list(
                fg_params = list(fontsize = 11, fontface = "bold",
                                 fontfamily = "notosans", col = "black"),
                bg_params = list(fill = "grey85")
              )
            )
            p_seg_tbl <- gridExtra::tableGrob(seg_df, theme = tt_theme_seg, rows = NULL)
            p_seg_page <- wrap_elements(p_seg_tbl) +
              plot_annotation(
                title    = "Numbat CNV 染色体段明细 (Chromosomal CNV Segment Details)",
                subtitle = sprintf(
                  "共 %d 个非二倍体段 | 受累染色体 %d 条 | 总覆盖 %.1f Mb  ·  颜色: 红=扩增  蓝=缺失  橙=LOH",
                  nrow(seg_df),
                  nb$numbat_cnv_chrom_n,
                  nb$numbat_cnv_mb_total %||% 0
                ),
                theme = theme(
                  plot.title    = element_text(size = 14, face = "bold",
                                               family = "notosans", hjust = 0.5),
                  plot.subtitle = element_text(size = 9, color = "grey40",
                                               family = "notosans", hjust = 0.5)
                )
              )
            print(p_seg_page)
          }
      } else {
          p_page7b <- ggplot() + theme_void() +
            annotate("text", x = 0.5, y = 0.5, size = 7, color = "grey50", fontface = "italic",
                     label = "Numbat 未执行\n（pileup 不可用或疑似恶性细胞数不足阈值）") +
            labs(title = "Numbat 等位基因 CNV 克隆组学摘要") +
            theme(plot.title = element_text(size = 14, face = "bold", family = "notosans", hjust = 0.5))
          print(p_page7b)
      }
}
