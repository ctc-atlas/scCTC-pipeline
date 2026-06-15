# =============================================================================
# R/report/pdf/build.R — Phase 4：PDF 临床报告组装
# =============================================================================
# Step 4 机械拆分自 R/08_clinical_report.R（§9 Step 4 / §3.3）。
# Step 7（PDF 按页拆分）：逐步把每页 render 块抽到 R/report/pdf/pages/。
# 函数体一字未改 —— 逐字节回归由 tests/golden/ 网保证。
# =============================================================================

source("R/report/pdf/shared.R")
source("R/report/sample_provenance.R")   # resolve_sample_provenance / provenance_header_text（统一样本头）
source("R/report/pdf/pages/page1_summary.R")
source("R/report/pdf/pages/page2_criteria.R")
source("R/report/pdf/pages/page2_hallmarks.R")
source("R/report/pdf/pages/page3_4_phenotype.R")
source("R/report/pdf/pages/page5_v14c_audit.R")
source("R/report/pdf/pages/page6_cell_table.R")
source("R/report/pdf/pages/page7_cnv_verify.R")
source("R/report/pdf/pages/page7b_numbat.R")
source("R/report/pdf/pages/page7c_pseudobulk.R")
source("R/report/pdf/pages/page7d_malignancy_confirmation.R")
source("R/13_clinical_genomics/cnv_fn_flag_core.R")    # 微孔 CNV 假阴判定核心（单一真理源，CLI 与本页共用）
source("R/report/pdf/pages/page7e_cnv_fn_suspect.R")   # 微孔 CNV 假阴疑似告警页（自门控）
source("R/report/classify/baf_imbalance.R")            # BAF 焦点等位失衡确认 (§0.18 强层)
source("R/report/classify/malignancy_confirmation.R")  # advisory 恶性确认分级 (§0.18)

# ==============================================================================
# Phase 4: PDF 临床报告组装
# ==============================================================================
# Page 1: A/B 风险层 rare-cell 摘要 — 高度疑似恶性与未定复核池优先展示。
# Page 2: C 风险层背景页 — 较可能非癌、炎症背景、技术来源和内皮说明。
# Later pages: 分类判据、Hallmark / Z-score、细胞级证据、CNV 正交验证、
#              Numbat 摘要/段明细与 pseudobulk diagnostic review。
# Legacy whole-genome CNV heatmaps are intentionally omitted from the main PDF;
# their interpretable evidence is retained in summary/verification pages and raw
# InferCNV/Numbat artifacts remain available under the sample output directory.
build_report_pdf <- function(data, cls, hm, config, sample_dir, sid, v10_log,
                              nb_summary = NULL) {
  meta <- cls$meta
  layer_data <- data$layer_data
  sobj <- hm$sobj
  verified_df <- hm$verified_df
  sample_ids <- vapply(config$samples, function(s) s$id %||% "", character(1))
  sample_idx <- match(sid, sample_ids)
  sample_cfg <- if (!is.na(sample_idx)) config$samples[[sample_idx]] else list()

  list2env(cls, envir = environment())
  # Restore meta since list2env overwrites it from cls (which is correct — it has Final_Subtype)

  # Task 3: 把 scVI OOD sidecar 距离 + WBC 相似度接入 meta（list2env 之后，避免被 cls$meta 覆盖），
  # 供 page5 审计页展示为疑似恶性细胞的「可能排除证据」。shadow：weight=0，不改 Final_Subtype。
  meta <- attach_exclusion_signals(meta, sample_dir, config)

  # target_tumor 从 sample_cfg 派生，提前到顶层方便被 Page 2 Hallmarks 和 Page 6 共享。
  target_tumor <- sample_cfg$target_tumor_type %||% NULL

  # Resolve patient metadata for PDF filename
  pid <- sample_cfg$patient_id %||% sid
  disease_status <- if (grepl("Healthy|Control", sample_cfg$disease %||% "", ignore.case = TRUE)) "Control" else "Patient"
  manu <- if ((sample_cfg$platform %||% "") == "microwell") "Xingeyuan" else if ((sample_cfg$platform %||% "") == "droplet") "Dapu" else "Unknown"

  # =========================================================
  # Assemble and write PDF
  # =========================================================
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  pdf_file <- file.path(sample_dir, "reports", paste0("report_", disease_status, "_", manu, "_", pid, "_", timestamp, ".pdf"))
  pdf(pdf_file, width = 10, height = 12)

  # Page 1 + Page 1.5: Risk-priority summary + Background C panel
  # 返回 z_desc2（"%.2f"格式 adaptive_z）供下游 Page 2 Criteria 复用。
  z_desc2 <- render_page1_summary(cls, sample_cfg, sid, nb_summary)

  # Page 2: Full classification criteria reference table
  render_page2_criteria(z_desc2)

  render_page2_hallmarks(meta, cls, hm, data, config, sample_cfg, sid, target_tumor)
  render_page3_4_phenotype(meta, cls, hm, sample_dir)

   # ---- Page 5: V14c 细胞级恶性证据栈审计页 ----
  render_page5_v14c_audit(meta, cls)

  # ---- Page 7d 数据：恶性确认置信度分级（ADVISORY，可伪造性阶梯 §0.18 / §5.10）----
  # 报告期纯后处理：消费已定稿的 meta，不改判定/计数/golden。CSV 无条件落盘。
  mconf <- compute_malignancy_confirmation(meta, sid, config, sample_dir)
  write_malignancy_confirmation(mconf, sample_dir, sid)
  write_baf_imbalance_table(mconf$baf, sample_dir, sid)   # 逐段 BAF 表（一眼可核）

  # Page 6: Per-cell identity & hallmark table
  c_mask <- is_ctc | is_chc | is_lp_ctc
  if(sum(c_mask, na.rm=TRUE) > 0) {
      render_page6_cell_table(meta, is_ctc, is_chc, is_lp_ctc,
                              target_tumor, config, layer_data, verified_df)

      # Page 7: CNV 正交验证 Structural Review
      render_page7_cnv_verify(meta, adaptive_z)

      # Page 7b: Numbat 克隆组学摘要 + 染色体段明细
      render_page7b_numbat(nb_summary)

      # Page 7d: 恶性确认置信度分级 (ADVISORY，可伪造性阶梯 §0.18)
      render_page7d_malignancy_confirmation(mconf, sample_dir)

      # Page 8 (legacy): whole-genome CNV heatmap removed from the main
      # clinical report. CNV evidence is still preserved in the Z-score panel,
      # CNV verification review, Numbat clone/segment tables, and pseudobulk
      # diagnostic page. The raw InferCNV object remains available under the
      # sample output directory for technical follow-up.

  }

  # Page 7e: 微孔 CNV 假阴疑似告警 — 必须在 c_mask>0 CTC 块之外无条件评估，
  # 因为微孔 FN 样本恰恰没有 confirmed CTC（c_mask==0），上面整块被跳过。
  # 自门控：非微孔 / VT>0 / 候选不足 / 无 Detected driver → 不产出任何页面。
  render_page7e_cnv_fn_suspect(sid, config, sample_dir, v10_log)

  # Page 7c: Pseudobulk diagnostic review against healthy WBC references
  render_page7c_pseudobulk(meta, sobj, config, sample_dir, sid, v10_log)

  dev.off()
  v10_log$info(sprintf("V12 临床综合报告已保存: %s", pdf_file))
}
