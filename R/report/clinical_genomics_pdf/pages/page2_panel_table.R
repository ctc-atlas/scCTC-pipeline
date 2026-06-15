# =============================================================================
# R/report/clinical_genomics_pdf/pages/page2_panel_table.R — Page 2: 完整 panel 表
# =============================================================================
# 镜像 R/report/pdf/pages/page6_cell_table.R 的 tableGrob 用法。
# 显示所有扫描位点的逐行详情，按 DETECTED → WT → POSITION_INVISIBLE → INSUFFICIENT_COV
# 排序，便于审阅。
# =============================================================================

render_cg_page2_panel_table <- function(dt, title, base_family) {
  n_total       <- nrow(dt)
  n_detected    <- sum(dt$call_code == "DETECTED")
  n_wt          <- sum(dt$call_code == "WILD_TYPE")
  n_invisible   <- sum(dt$call_code == "POSITION_INVISIBLE")
  n_insufficient<- sum(dt$call_code == "INSUFFICIENT_COV")

  display_dt <- dt[, .(
    `基因` = gene, `变异` = name,
    `位点 (GRCh38)` = sprintf("%s:%d %s>%s", chrom, pos, ref, alt),
    `总碱基` = n_base, REF = n_ref, ALT = n_alt, `Q30+` = n_alt_q30,
    `可见度` = fmt_pct(visibility), MAF = fmt_pct(maf),
    `P 值` = fmt_pval(p_value),
    `结论` = fcase(
      call_code == "DETECTED",          "检出",
      call_code == "WILD_TYPE",         "野生型",
      call_code == "POSITION_INVISIBLE","此平台不可测",
      call_code == "INSUFFICIENT_COV",  "覆盖不足",
      default = "未知")
  )]

  row_colors <- fcase(
    dt$call_code == "DETECTED",           "#ffd7d7",
    dt$call_code == "POSITION_INVISIBLE", "#e6e6e6",
    dt$call_code == "INSUFFICIENT_COV",   "#fff3cd",
    default = "white")

  tt <- ttheme_minimal(
    base_size = 7, base_family = base_family,
    padding = unit(c(2, 2), "mm"),
    core = list(
      fg_params = list(fontsize = 7),
      bg_params = list(fill = row_colors)),
    colhead = list(fg_params = list(fontface = "bold", fontsize = 7)))

  grid.newpage()
  grid.text(paste0("完整 Panel 表 — ", title),
            x = 0.5, y = 0.97,
            gp = gpar(fontfamily = base_family, fontface = "bold", fontsize = 14))
  grid.text(sprintf("(%d 个位点 — 阳性=%d, 野生型=%d, 不可测=%d, 覆盖不足=%d)",
                    n_total, n_detected, n_wt, n_invisible, n_insufficient),
            x = 0.5, y = 0.935,
            gp = gpar(fontfamily = base_family, fontsize = 10, col = "gray40"))

  # Place table centered in middle region; leave 0.08 at top for title and 0.05 at bottom for banner.
  pushViewport(viewport(y = 0.46, height = 0.82))
  grid.draw(tableGrob(display_dt, rows = NULL, theme = tt))
  popViewport()

  pushViewport(viewport(y = 0.025, height = 0.04))
  grid.draw(make_ruo_banner(base_family))
  popViewport()
}
