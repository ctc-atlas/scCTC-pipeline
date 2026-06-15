# =============================================================================
# R/report/hallmarks.R — Phase 3：12 大癌症标志物下游表型剖析（V12 §4）
# =============================================================================
# Step 4 机械拆分自 R/08_clinical_report.R（§9 Step 4 / §3.3）。
# 整体平移，函数体一字未改 —— 逐字节回归由 tests/golden/ 网保证。
# =============================================================================

# 身份鉴别(你是谁)与状态表型(你在干什么)彻底分拆:
# 终末分类门控先确认稀有细胞身份，再用 Hallmark 模块刻画其危险程度
profile_hallmarks <- function(sobj, meta, rare_mask, config, sample_dir, sid, v10_log) {
  if(inherits(rare_mask, "logical") || inherits(rare_mask, "integer") || inherits(rare_mask, "numeric")) {
     rare_cells <- rownames(meta)[which(rare_mask)]
  } else {
     rare_cells <- character(0)
  }

  hallmarks <- config$cancer_hallmarks
  verified_df <- NULL

  if (length(rare_cells) > 0 && !is.null(hallmarks)) {
      v10_log$info(sprintf("V12 §4: 对 %d 个稀有靶标细胞进行 12 Hallmark 通路剖析...", length(rare_cells)))
      rare_sobj <- subset(sobj, cells = rare_cells)
      # AddModuleScore bins the control gene pool into nbin=24 quantiles; with very
      # few rare cells (e.g. 4–6) the per-gene average expression has too few
      # distinct values and ggplot2::cut_number aborts ("Insufficient data values
      # to produce 24 bins"). That is an error, not a warning, so suppressWarnings
      # does not catch it — wrap in tryCatch (matching R/report/load.R) and leave
      # the Hallmark_ columns NA. The binning failure is a property of the shared
      # cell pool, not any one gene set, so warn at most once.
      bin_fail_warned <- FALSE
      for (hm_name in names(hallmarks)) {
          hm_genes <- hallmarks[[hm_name]]
          col_name <- paste0("Hallmark_", hm_name)
          hm_genes_present <- intersect(hm_genes, rownames(sobj))
          sobj[[col_name]] <- NA_real_
          if (length(hm_genes_present) >= 5) {
              actual_name <- paste0(col_name, "1")
              scored <- tryCatch(
                  suppressWarnings(AddModuleScore(rare_sobj, features=list(hm_genes_present), name=col_name, ctrl=5)),
                  error = function(e) NULL)
              if (!is.null(scored) && actual_name %in% colnames(scored@meta.data)) {
                  rare_sobj <- scored
                  sobj@meta.data[rare_cells, col_name] <- rare_sobj@meta.data[rare_cells, actual_name]
                  rare_sobj[[actual_name]] <- NULL
              } else if (!bin_fail_warned) {
                  v10_log$warn(sprintf("Hallmark scoring skipped: AddModuleScore could not bin %d rare cells (nbin=24); all Hallmark_ columns left NA", length(rare_cells)))
                  bin_fail_warned <- TRUE
              }
          } else {
              v10_log$warn(sprintf("Hallmark %s: only %d genes present in object (need >=5), skipping scoring", hm_name, length(hm_genes_present)))
          }
      }
      hm_cols <- paste0("Hallmark_", names(hallmarks))
      export_cols <- c("Final_Subtype", "CNV_Z_Score", "Doublet_Score", "CNV_Verify_Status",
                       "CNV_Verify_Source", "CNV_Verify_Override", "CNV_Verify_Override_Reason",
                       "Numbat_Clone", "Numbat_p_cnv", "Numbat_Compartment",
                       "Canonical_Neutrophil_Hard_Negative", "Neutrophil_Tumor_Escape_Flag",
                       "CNV_Not_Evaluated_Canonical_Neutrophil",
                       "Classification_Audit",
                       "CEC_EMT_Flag", "CEC_CNV_GrayZone", "CEC_Diploid_Confidence",
                       hm_cols)
      available_cols <- intersect(export_cols, colnames(sobj@meta.data))
      verified_df <- sobj@meta.data[rare_cells, available_cols, drop=FALSE]
      write.csv(verified_df, file.path(sample_dir, "processed", paste0(sid, "_Verified_Rare_Cells_R.csv")))
  }

  audit_cols <- c("Final_Subtype", "CNV_Z_Score", "Doublet_Score", "CNV_Verify_Status",
                  "CNV_Verify_Source", "CNV_Verify_Override", "CNV_Verify_Override_Reason",
                  "Numbat_Clone", "Numbat_p_cnv", "Numbat_Compartment",
                  "Canonical_Neutrophil_Hard_Negative", "Neutrophil_Tumor_Escape_Flag",
                  "CNV_Not_Evaluated_Canonical_Neutrophil",
                  "Classification_Audit")
  available_audit_cols <- intersect(audit_cols, colnames(sobj@meta.data))
  if (length(available_audit_cols) > 0 && "CNV_Verify_Status" %in% colnames(sobj@meta.data)) {
      audit_mask <- sobj@meta.data$CNV_Verify_Status %in% c("Verified_Tumor", "Refuted_Artifact")
      cnv_verify_audit_df <- sobj@meta.data[audit_mask, available_audit_cols, drop=FALSE]
      write.csv(cnv_verify_audit_df, file.path(sample_dir, "processed", paste0(sid, "_CNV_Verify_Final_Label_Audit.csv")))
  }

  list(sobj = sobj, verified_df = verified_df, rare_cells = rare_cells)
}
