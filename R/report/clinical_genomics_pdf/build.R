# =============================================================================
# R/report/clinical_genomics_pdf/build.R — clinical genomics PDF 组装
# =============================================================================
# 镜像 R/report/pdf/build.R 的设计：薄编排层，sources 共享 + 各 page，
# 在一次 pdf() 调用内串联所有 page。
#
# Page 顺序:
#   1. Mutation summary (临床总结 + 检出的突变 + 解读建议)
#   2. Mutation full panel table (38-row)
#   3. Fusion panel (Phase 2 EXPERIMENTAL — fusion_dt 为 NULL 时 show 占位说明)
#   4. Methods / Limitations
# =============================================================================

source("R/report/clinical_genomics_pdf/shared.R")
source("R/report/sample_provenance.R")   # 统一样本头（resolve_sample_provenance 等）
source("R/report/clinical_genomics_pdf/pages/page1_summary.R")
source("R/report/clinical_genomics_pdf/pages/page2_panel_table.R")
source("R/report/clinical_genomics_pdf/pages/page3_fusion.R")
source("R/report/clinical_genomics_pdf/pages/page4_methods.R")

# -----------------------------------------------------------------------------
# build_clinical_genomics_pdf — 主入口
#
# 输入:
#   dt          : data.table — mutation calls / pool CSV 已加载
#   title       : 显示标题（SID 或 PID）
#   subtitle    : 显示副标题（tumor type · platform 等）
#   is_pool     : 是否患者级合并
#   out_pdf     : 完整输出路径（含 timestamp，调用方负责拼）
#   base_family : 字体名（默认 notosans）
#   fusion_dt   : 可选 data.table — fusion calls CSV 已加载
#                 (NULL 表示本次未跑 fusion；page 3 会 show 占位说明)
# -----------------------------------------------------------------------------
build_clinical_genomics_pdf <- function(dt, title, subtitle, is_pool, out_pdf,
                                         base_family = "notosans",
                                         fusion_dt = NULL) {
  dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)

  # Sort mutation table: DETECTED first, then WT, INVISIBLE, INSUFFICIENT_COV
  dt <- dt[order(fcase(call_code == "DETECTED", 1L,
                       call_code == "WILD_TYPE", 2L,
                       call_code == "POSITION_INVISIBLE", 3L,
                       call_code == "INSUFFICIENT_COV", 4L, default = 5L),
                 gene, name)]

  # Sort fusion table (when present): DETECTED first, then by fusion_name
  if (!is.null(fusion_dt) && nrow(fusion_dt) > 0) {
    fusion_dt <- fusion_dt[order(fcase(call_code == "DETECTED", 1L,
                                        call_code == "NOT_DETECTED", 2L,
                                        default = 3L),
                                  fusion_name)]
  }

  pdf(out_pdf, width = 11, height = 8.5)

  # Page 1: Mutation summary
  render_cg_page1_summary(dt, title, subtitle, is_pool, base_family)

  # Page 2: Mutation full panel table
  render_cg_page2_panel_table(dt, title, base_family)

  # Page 3: Fusion panel (Phase 2 EXPERIMENTAL)
  render_cg_page3_fusion(fusion_dt, title, is_pool, base_family)

  # Page 4: Methods / limitations
  render_cg_page4_methods(base_family)

  dev.off()

  invisible(out_pdf)
}
