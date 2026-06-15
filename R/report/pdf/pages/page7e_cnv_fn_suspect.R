# =============================================================================
# R/report/pdf/pages/page7e_cnv_fn_suspect.R — 微孔 CNV 假阴疑似告警页
# =============================================================================
# 设计：docs/improvement/todo/microwell_mutation_gate_design_20260606.md §Tier 1。
#
# 把 standalone cnv_fn_flag.R 的 Tier-1 判定 surface 进主报告：对微孔样本，若
# Verified_Tumor==0 但有 ≥N 强表达候选 + 正交突变层报告 Detected driver，则不再
# 静默呈现 VT=0，而是显式告警“CNV 验证器结构性失效，建议靶向突变/BAM 正交 workup”。
#
# 自门控（self-gate）：判定不触发（非微孔 / VT>0 / 候选不足 / 无 Detected driver）
# 时不产出任何页面。**不改任何细胞 CNV_Verify_Status**（post-hoc 对账，与设计一致）。
# 判定逻辑复用 R/13_clinical_genomics/cnv_fn_flag_core.R（单一真理源）。
#
# 关键：本页必须在 build.R 的 `c_mask>0` CTC 块**之外**无条件调用 —— 微孔 FN 样本
# 恰恰没有 confirmed CTC（c_mask==0），CTC 块被整体跳过，否则告警永不出现。
# =============================================================================

# Page 7e: 微孔 CNV 假阴疑似（正交突变阳性 vs CNV VT=0）
render_page7e_cnv_fn_suspect <- function(sid, config, sample_dir, v10_log = NULL) {
  s <- NULL
  for (e in config$samples %||% list()) if ((e$id %||% "") == sid) { s <- e; break }
  if (is.null(s)) return(invisible(NULL))

  res_dir  <- dirname(sample_dir)
  z_bar    <- config$thresholds$cnv_fn_flag$z_bar          %||% 8
  min_cand <- config$thresholds$cnv_fn_flag$min_candidates %||% 3

  flag <- tryCatch(
    cnv_fn_flag_for_sample(sid, s$platform, s$patient_id %||% NA, res_dir,
                           z_bar = z_bar, min_cand = min_cand),
    error = function(e) NULL)
  if (is.null(flag)) return(invisible(NULL))   # 自门控：不触发 → 不出页

  if (!is.null(v10_log)) v10_log$info(sprintf(
    "Page 7e CNV-FN-suspect: %s 触发 (微孔, VT=0, %d 强候选 @max CNV_Z=%.1f, drivers: %s)",
    sid, flag$n_strong_candidates, flag$max_candidate_cnv_z, flag$detected_drivers))

  body <- stringr::str_wrap(sprintf(
    "正交突变证据（原始 BAM 碱基覆盖，独立于 CNV 管线）报告 Detected driver：%s。\n但 CNV 正交验证返回 Verified_Tumor = 0：本样本 %d 颗强表达肿瘤候选（CNV_Z 最高 %.1f）全部停留在 Not_Evaluated —— 微孔平台下 Numbat 等位 CNV 验证对这些候选结构性失效（已知平台局限，非真阴性）。\n\n建议：对该样本走靶向突变 / BAM 正交 workup 复核；切勿据 VT=0 直接报告“未检出肿瘤”。本页仅为人工复核提示，未改任何细胞的 CNV 判定。",
    flag$detected_drivers, flag$n_strong_candidates, flag$max_candidate_cnv_z),
    width = 64)

  p <- ggplot() + theme_void() +
    annotate("rect", xmin = 0.02, xmax = 0.98, ymin = 0.78, ymax = 0.96,
             fill = "#DC143C", alpha = 0.12, color = "#DC143C", linewidth = 1) +
    annotate("text", x = 0.5, y = 0.90, size = 7, fontface = "bold", family = "notosans",
             color = "#B22222",
             label = "⚠ 微孔 CNV 假阴疑似：正交突变阳性，但 CNV 验证 VT=0") +
    annotate("text", x = 0.5, y = 0.82, size = 4.2, family = "notosans", color = "grey25",
             label = sprintf("样本 %s · 平台 microwell · 状态 CNV_FN_SUSPECT_MUTATION_POSITIVE", sid)) +
    annotate("text", x = 0.5, y = 0.45, size = 4.6, family = "notosans", color = "black",
             label = body) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = "CNV 假阴交叉核对 (Microwell CNV False-Negative Review)") +
    theme(plot.title = element_text(size = 16, face = "bold", family = "notosans",
                                    hjust = 0.5, color = "black"))
  print(p)
  invisible(flag)
}
