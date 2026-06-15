# R/09_pan_leuko.R — V12 pan-leukocyte immune strata (see docs/pan_leukocyte_strategy_v4.md)
# From WBC reference barcodes in metadata: stratifies CD4/CD8, Treg, Tex, M-MDSC, PMN-MDSC using
# config$pan_leuko_ana gene panels; exports static tables, longitudinal tracker, and optional PDFs.

suppressWarnings({
  library(Seurat)
  library(dplyr)
})

source("scripts/init_pipeline.R")
source("R/report/sample_provenance.R")   # 统一样本头（整合报告 + pan-leuko 技术附录）

message("[Module 09] V12 — Pan-leukocyte immune strata matrix")

adaptive_upper <- function(values, n_mads = 3, min_floor = 0.05) {
  if (length(values) == 0) return(min_floor)
  med <- median(values, na.rm = TRUE)
  spread <- mad(values, constant = 1.4826, na.rm = TRUE)
  max(min_floor, med + n_mads * spread)
}

adaptive_lower <- function(values, n_mads = 2, max_ceiling = 0.05) {
  if (length(values) == 0) return(max_ceiling)
  med <- median(values, na.rm = TRUE)
  spread <- mad(values, constant = 1.4826, na.rm = TRUE)
  min(max_ceiling, max(0, med - n_mads * spread))
}

# adaptive_down_threshold: 返回 "低于此值视为下调" 的 MAD-稳健阈值。
# 与 adaptive_upper 对称 (后者返回"高于此值视为上调"), 但不套 max_ceiling,
# 适用于在一个已经定义好的细胞池内部再切"下调/活化"亚群 (例: Treg 里
# LTB/IL7R 下调 => Activated Treg; Monocyte 里 HLA-DRA/CD74 下调 => AP-low)。
adaptive_down_threshold <- function(values, n_mads = 1.5, min_floor = 0) {
  if (length(values) == 0) return(min_floor)
  med <- median(values, na.rm = TRUE)
  spread <- mad(values, constant = 1.4826, na.rm = TRUE)
  max(min_floor, med - n_mads * spread)
}

first_scalar <- function(x, default = NA) {
  if (is.null(x) || length(x) == 0) return(default)
  x[[1]]
}

fmt_count <- function(x) {
  x <- first_scalar(x)
  if (is.na(x)) return("NA")
  format(as.integer(x), big.mark = ",")
}

fmt_pct <- function(x, digits = 1) {
  x <- first_scalar(x)
  if (is.na(x)) return("NA")
  sprintf(paste0("%.", digits, "f%%"), as.numeric(x))
}

# Chip-type lookup (Q6 vs Q115). Q6 / 免疫细胞分选 chips resolve lymphocytes
# and faithfully represent the WBC population; Q115 / 大细胞分选 chips do not
# (lymphocytes are size-gated out, and the size-biased sort also skews
# neutrophil-maturity composition), so the WBC differential reference ranges
# and any chip-composition-dependent alert (lymphocyte- AND
# neutrophil-maturity-dependent) are only valid for Q6 samples. Canonical
# source: the chip-model column in
# docs/snapshots/scRNA-seq-list-*.csv (distinct from the 分选方式 method
# column). We parse with read.csv (which correctly joins quoted multiline note
# fields — line-based parsing breaks on rows whose note column contains
# embedded newlines), then scan the matched record's cells for a Q6*/Q115*
# token rather than relying on fragile positional column indices. Returns
# "Q6", "Q115", or "Unknown"; the caller must log "Unknown" explicitly
# (rule #9: no silent fallback) and treat it conservatively as non-Q6.
get_chip_type <- function(sid, snapshot_path = NULL,
                          snapshot_dir = "docs/snapshots") {
  if (is.null(snapshot_path) || all(is.na(snapshot_path)) || !nzchar(snapshot_path)) {
    cands <- sort(Sys.glob(file.path(snapshot_dir, "scRNA-seq-list-*.csv")),
                  decreasing = TRUE)
    if (length(cands) == 0) return("Unknown")
    snapshot_path <- cands[[1]]
  }
  if (!file.exists(snapshot_path)) return("Unknown")
  df <- tryCatch(
    read.csv(snapshot_path, header = FALSE, stringsAsFactors = FALSE,
             check.names = FALSE, colClasses = "character", fill = TRUE),
    error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return("Unknown")
  m <- as.matrix(df); m[is.na(m)] <- ""; m <- trimws(m)
  rows <- which(apply(m, 1, function(r) sid %in% r))
  for (i in rows) {
    chip_tok <- m[i, ][grepl("^Q(6|115)", m[i, ])]
    if (length(chip_tok) == 0) next
    if (grepl("^Q6",   chip_tok[[1]])) return("Q6")
    if (grepl("^Q115", chip_tok[[1]])) return("Q115")
  }
  "Unknown"
}

latest_report_file <- function(dir, pattern) {
  if (!dir.exists(dir)) return(NA_character_)
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(NA_character_)
  files[which.max(file.info(files)$mtime)]
}

read_latest_audit_details <- function(sid, stage, module = NULL) {
  audit_path <- file.path(config$out_dir, "_strategy_audit", sid, "strategy_change_audit.jsonl")
  if (!file.exists(audit_path)) return(list())
  lines <- readLines(audit_path, warn = FALSE)
  if (length(lines) == 0) return(list())
  records <- lapply(lines, function(x) {
    tryCatch(jsonlite::fromJSON(x, simplifyVector = FALSE), error = function(e) NULL)
  })
  records <- Filter(Negate(is.null), records)
  records <- Filter(function(x) {
    same_stage <- identical(x$stage %||% NULL, stage)
    same_module <- is.null(module) || identical(x$module %||% NULL, module)
    same_stage && same_module
  }, records)
  if (length(records) == 0) return(list())
  records[[length(records)]]$details %||% list()
}

audit_int <- function(rare, key, default = 0L) {
  val <- rare[[key]] %||% default
  val <- first_scalar(val, default)
  if (is.na(val)) return(as.integer(default))
  as.integer(val)
}

audit_num <- function(rare, key, default = 0) {
  val <- rare[[key]] %||% default
  val <- first_scalar(val, default)
  if (is.na(val)) return(as.numeric(default))
  as.numeric(val)
}

audit_bool <- function(rare, key, default = FALSE) {
  val <- rare[[key]] %||% default
  val <- first_scalar(val, default)
  isTRUE(val)
}

immune_num <- function(immune, key, default = NA_real_) {
  val <- immune[[key]] %||% default
  val <- first_scalar(val, default)
  if (is.na(val)) return(as.numeric(default))
  as.numeric(val)
}

immune_chr <- function(immune, key, default = "NA") {
  val <- immune[[key]] %||% default
  val <- first_scalar(val, default)
  if (is.na(val)) return(default)
  as.character(val)
}

wrap_cell <- function(x, width = 18) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

format_path_short <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x)) return("未生成")
  basename(as.character(x))
}

add_row_if <- function(rows, condition, ...) {
  if (!isTRUE(condition)) return(rows)
  rbind(rows, data.frame(..., stringsAsFactors = FALSE))
}

build_integrated_report_model <- function(sid, sample_dir, p_id, immune_summary,
                                          pan_leuko_appendix_pdf = NA_character_,
                                          immune_summary_pdf = NA_character_) {
  reports_dir <- file.path(sample_dir, "reports")
  rare <- read_latest_audit_details(sid, "classification_complete")
  immune <- as.list(immune_summary)

  ctc_family_total <- audit_int(rare, "ctc_total") + audit_int(rare, "lp_ctc_total")
  named_malignant_total <- ctc_family_total + audit_int(rare, "chc_total") + audit_int(rare, "tic_total")
  tumor_associated_total <- audit_int(rare, "caml_total") + audit_int(rare, "tec_total") + audit_int(rare, "caf_total")
  unresolved_total <- sum(c(
    audit_int(rare, "unresolved_tumor_total"),
    audit_int(rare, "unresolved_immune_imprinted_total"),
    audit_int(rare, "unresolved_leukocyte_lineage_total"),
    audit_int(rare, "unresolved_numbat_residual_total")
  ), na.rm = TRUE)
  inflammatory_artifact_total <- audit_int(rare, "inflammatory_ifn_monocyte_total") +
    audit_int(rare, "inflammatory_innate_monocyte_total")
  likely_non_malignant_total <- audit_int(rare, "cec_total") + audit_int(rare, "cf_total") +
    audit_int(rare, "m_mdsc_total") + audit_int(rare, "pmn_mdsc_total") +
    inflammatory_artifact_total + audit_int(rare, "reference_confirmed_leukocyte_total")
  false_negative_watch_total <- audit_int(rare, "unresolved_high_malignancy_score_total") +
    audit_int(rare, "lp_ctc_candidate_no_clone_total") +
    audit_int(rare, "lp_ctc_purity_gated_candidates") +
    audit_int(rare, "lp_ctc_im_neu_vetoed")
  false_positive_pressure_total <- inflammatory_artifact_total +
    audit_int(rare, "reference_confirmed_leukocyte_total") +
    audit_int(rare, "malignancy_score_blood_favored_total") +
    audit_int(rare, "cnv_class_baf_refuted_n") +
    audit_int(rare, "cnv_class_expr_only_high_n")
  cohort_type <- immune_chr(immune, "Cohort_Type", "Unknown")
  artifact_pressure <- false_positive_pressure_total >= 20 ||
    isTRUE(immune[["Hyper_Inflammation_Sample_Flag"]] %||% FALSE)
  strong_malignant <- ctc_family_total >= 10 ||
    audit_int(rare, "malignancy_score_high_total") >= 10 ||
    audit_int(rare, "unresolved_high_malignancy_score_total") >= 10
  borderline_malignant <- named_malignant_total > 0 || unresolved_total > 0 ||
    tumor_associated_total > 0 || audit_int(rare, "malignancy_score_intermediate_total") > 0

  risk_level <- if (strong_malignant && !artifact_pressure) {
    "高风险恶性信号"
  } else if (strong_malignant && artifact_pressure) {
    "高风险信号伴明显混杂"
  } else if (borderline_malignant && artifact_pressure) {
    "可疑信号，需优先排除混杂"
  } else if (borderline_malignant) {
    "低到中度可疑信号"
  } else {
    "未见明确恶性信号"
  }
  risk_color <- switch(risk_level,
    "高风险恶性信号" = "#B91C1C",
    "高风险信号伴明显混杂" = "#C2410C",
    "可疑信号，需优先排除混杂" = "#D97706",
    "低到中度可疑信号" = "#2563EB",
    "未见明确恶性信号" = "#059669",
    "#6B7280"
  )
  doctor_summary <- if (ctc_family_total > 0) {
    sprintf("本样本识别到 %d 个 CTC-family/LP-CTC 相关细胞。优先查看其 CNV/Numbat 支持和是否被炎症或白细胞参照分类解释。", ctc_family_total)
  } else if (unresolved_total > 0) {
    sprintf("未见明确 CTC-family 计数，但保留 %d 个 CNV 或谱系受限未定类细胞，应作为疑难复核池，而不是直接计入 CTC。", unresolved_total)
  } else {
    "未见明确 CTC-family 或 CNV 支持的未定类肿瘤样细胞；仍需结合样本量、dropout 和临床背景解释。"
  }
  if (artifact_pressure) {
    doctor_summary <- paste0(doctor_summary, " 同时存在炎症/白细胞参照支持的混杂信号，恶性解释需更保守。")
  }
  patient_summary <- if (risk_level %in% c("高风险恶性信号", "高风险信号伴明显混杂")) {
    "患者可读: 本次检测发现较值得关注的肿瘤相关细胞信号，但该结果仍需医生结合影像、病理和治疗背景综合判断。"
  } else if (risk_level == "未见明确恶性信号") {
    "患者可读: 本次检测未见明确恶性细胞信号；阴性结果不能完全排除极少量或低表达肿瘤细胞。"
  } else {
    "患者可读: 本次检测有少量可疑或未定类信号，其中一部分可能来自炎症、白细胞背景或技术限制，需要医生复核。"
  }

  rare_cell_appendix_pdf <- latest_report_file(
    reports_dir,
    "^report_(Patient|Control)_.+_[0-9]{8}_[0-9]{6}\\.pdf$"
  )
  if (is.na(pan_leuko_appendix_pdf)) {
    pan_leuko_appendix_pdf <- latest_report_file(
      reports_dir,
      "^pan_leuko_technical_appendix_.+\\.pdf$"
    )
  }
  if (is.na(immune_summary_pdf)) {
    immune_summary_pdf <- latest_report_file(
      reports_dir,
      "^report_Immune_Summary_v5_.+\\.pdf$"
    )
  }

  list(
    schema_version = "integrated_clinical_report_v2",
    generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    sample_id = sid,
    patient_id = p_id,
    cohort_type = cohort_type,
    clinical_assessment = list(
      risk_level = risk_level,
      risk_color = risk_color,
      doctor_summary = doctor_summary,
      patient_summary = patient_summary,
      named_malignant_total = as.integer(named_malignant_total),
      tumor_associated_total = as.integer(tumor_associated_total),
      unresolved_total = as.integer(unresolved_total),
      likely_non_malignant_total = as.integer(likely_non_malignant_total),
      false_negative_watch_total = as.integer(false_negative_watch_total),
      false_positive_pressure_total = as.integer(false_positive_pressure_total),
      artifact_pressure = artifact_pressure
    ),
    rare_cell = list(
      retained_cells = audit_int(rare, "retained_cells"),
      background_wbc = audit_int(rare, "background_wbc"),
      ctc_total = audit_int(rare, "ctc_total"),
      ctc_naked = audit_int(rare, "ctc_naked"),
      ctc_cloaked = audit_int(rare, "ctc_cloaked"),
      ctm_total = audit_int(rare, "ctm_total"),
      mctc_total = audit_int(rare, "mctc_total"),
      lp_ctc_total = audit_int(rare, "lp_ctc_total"),
      ctc_family_total = as.integer(ctc_family_total),
      chc_total = audit_int(rare, "chc_total"),
      tic_total = audit_int(rare, "tic_total"),
      caml_total = audit_int(rare, "caml_total"),
      pla_total = audit_int(rare, "pla_total"),
      caf_total = audit_int(rare, "caf_total"),
      cf_total = audit_int(rare, "cf_total"),
      cec_total = audit_int(rare, "cec_total"),
      tec_total = audit_int(rare, "tec_total"),
      m_mdsc_total = audit_int(rare, "m_mdsc_total"),
      pmn_mdsc_total = audit_int(rare, "pmn_mdsc_total"),
      unresolved_tumor_total = audit_int(rare, "unresolved_tumor_total"),
      unresolved_immune_imprinted_total = audit_int(rare, "unresolved_immune_imprinted_total"),
      unresolved_leukocyte_lineage_total = audit_int(rare, "unresolved_leukocyte_lineage_total"),
      unresolved_numbat_residual_total = audit_int(rare, "unresolved_numbat_residual_total"),
      unresolved_total = as.integer(unresolved_total),
      inflammatory_ifn_monocyte_total = audit_int(rare, "inflammatory_ifn_monocyte_total"),
      inflammatory_innate_monocyte_total = audit_int(rare, "inflammatory_innate_monocyte_total"),
      reference_confirmed_leukocyte_total = audit_int(rare, "reference_confirmed_leukocyte_total"),
      technical_doublet_total = audit_int(rare, "technical_doublet_total"),
      artifact_total = audit_int(rare, "artifact_total")
    ),
    evidence = list(
      numbat_ran = audit_bool(rare, "numbat_ran"),
      numbat_tumor_cells_n = audit_int(rare, "numbat_tumor_cells_n"),
      numbat_cnv_seg_n = audit_int(rare, "numbat_cnv_seg_n"),
      numbat_clone_count = audit_int(rare, "numbat_clone_count"),
      cnv_class_confident_n = audit_int(rare, "cnv_class_confident_n"),
      cnv_class_supported_n = audit_int(rare, "cnv_class_supported_n"),
      cnv_class_confident_malignant_n = audit_int(rare, "cnv_class_confident_malignant_n"),
      cnv_class_supported_malignant_n = audit_int(rare, "cnv_class_supported_malignant_n"),
      cnv_class_expr_only_high_n = audit_int(rare, "cnv_class_expr_only_high_n"),
      cnv_class_baf_refuted_n = audit_int(rare, "cnv_class_baf_refuted_n"),
      malignancy_score_high_total = audit_int(rare, "malignancy_score_high_total"),
      malignancy_score_intermediate_total = audit_int(rare, "malignancy_score_intermediate_total"),
      malignancy_score_blood_favored_total = audit_int(rare, "malignancy_score_blood_favored_total"),
      unresolved_high_malignancy_score_total = audit_int(rare, "unresolved_high_malignancy_score_total")
    ),
    false_negative_watch = list(
      lp_ctc_candidate_no_clone_total = audit_int(rare, "lp_ctc_candidate_no_clone_total"),
      lp_ctc_purity_gated_candidates = audit_int(rare, "lp_ctc_purity_gated_candidates"),
      lp_ctc_im_neu_vetoed = audit_int(rare, "lp_ctc_im_neu_vetoed"),
      unresolved_high_malignancy_score_total = audit_int(rare, "unresolved_high_malignancy_score_total"),
      cnv_class_expr_only_high_n = audit_int(rare, "cnv_class_expr_only_high_n"),
      numbat_missing = !audit_bool(rare, "numbat_ran")
    ),
    immune_state = immune,
    artifacts = list(
      rare_cell_technical_appendix_pdf = rare_cell_appendix_pdf,
      pan_leuko_technical_appendix_pdf = pan_leuko_appendix_pdf,
      immune_summary_pdf = immune_summary_pdf
    )
  )
}

make_report_table <- function(df, widths = NULL, base_size = 8.5, zh_f = "wqy-microhei") {
  if (!is.null(widths)) {
    for (nm in intersect(names(widths), names(df))) {
      df[[nm]] <- wrap_cell(df[[nm]], widths[[nm]])
    }
  }
  tableGrob(df, rows = NULL,
    theme = ttheme_minimal(
      base_size = base_size,
      base_family = zh_f,
      padding = unit(c(4, 4), "mm"),
      core = list(fg_params = list(fontfamily = zh_f, col = "#111827", lineheight = 0.9),
                  bg_params = list(fill = rep(c("#FFFFFF", "#F8FAFC"), length.out = nrow(df)))),
      colhead = list(fg_params = list(fontfamily = zh_f, fontface = "bold", col = "white"),
                     bg_params = list(fill = "#334155"))
    )
  )
}

make_empty_note <- function(text, zh_f = "wqy-microhei") {
  textGrob(text, x = 0.02, hjust = 0, gp = gpar(fontfamily = zh_f, fontsize = 10, col = "#475569"))
}

write_integrated_clinical_report <- function(sid, sample_dir, p_id, immune_summary,
                                             pan_leuko_appendix_pdf = NA_character_,
                                             immune_summary_pdf = NA_character_,
                                             v10_log = NULL) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(gridExtra)
    library(grid)
    library(showtext)
    library(sysfonts)
    library(jsonlite)
  })
  reports_dir <- file.path(sample_dir, "reports")
  dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)
  model <- build_integrated_report_model(
    sid, sample_dir, p_id, immune_summary,
    pan_leuko_appendix_pdf = pan_leuko_appendix_pdf,
    immune_summary_pdf = immune_summary_pdf
  )
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  pdf_path <- file.path(
    reports_dir,
    sprintf("integrated_clinical_report_%s_%s_%s.pdf", p_id, sid, timestamp)
  )
  json_path <- file.path(
    reports_dir,
    sprintf("integrated_clinical_report_model_%s_%s_%s.json", p_id, sid, timestamp)
  )
  jsonlite::write_json(model, json_path, auto_unbox = TRUE, pretty = TRUE, null = "null")

  showtext_auto(enable = TRUE)
  on.exit(showtext_auto(enable = FALSE), add = TRUE)
  zh_f <- "wqy-microhei"
  rc <- model$rare_cell
  ev <- model$evidence
  ca <- model$clinical_assessment
  immune <- model$immune_state

  header <- ggplot() +
    annotate("rect", xmin = 0, xmax = 10, ymin = 0, ymax = 2.55, fill = "#F8FAFC") +
    annotate("text", x = 0.35, y = 2.15, hjust = 0,
             label = "综合临床摘要报告", size = 6.2, fontface = "bold", family = zh_f, color = "#111827") +
    annotate("text", x = 0.35, y = 1.65, hjust = 0,
             label = sprintf("患者/样本: %s | %s    生成日期: %s", p_id, sid, format(Sys.time(), "%Y-%m-%d")),
             size = 3.6, family = zh_f, color = "#334155") +
    annotate("rect", xmin = 0.35, xmax = 9.65, ymin = 0.35, ymax = 1.20,
             fill = ca$risk_color, alpha = 0.94) +
    annotate("text", x = 0.65, y = 0.92, hjust = 0, label = "当前风险分层", color = "white", size = 3.2, family = zh_f) +
    annotate("text", x = 3.0, y = 0.75, hjust = 0, label = ca$risk_level, color = "white", size = 5.2, fontface = "bold", family = zh_f) +
    xlim(0, 10) + ylim(0, 2.55) + theme_void()

  summary_df <- data.frame(
    问题 = c("医生先看", "患者可读", "最高风险细胞", "未定/复核池", "混杂压力"),
    摘要 = c(ca$doctor_summary, ca$patient_summary,
             sprintf("CTC-family/LP-CTC %d；CHC/TIC %d；高恶性证据评分 %d。",
                     rc$ctc_family_total, rc$chc_total + rc$tic_total, ev$malignancy_score_high_total),
             sprintf("CNV/谱系/QC 未定类合计 %d，其中高恶性评分未定类 %d。",
                     rc$unresolved_total, ev$unresolved_high_malignancy_score_total),
             sprintf("炎症单核 %d；参照确认白细胞 %d；blood-favored 证据 %d。",
                     rc$inflammatory_ifn_monocyte_total + rc$inflammatory_innate_monocyte_total,
                     rc$reference_confirmed_leukocyte_total,
                     ev$malignancy_score_blood_favored_total)),
    stringsAsFactors = FALSE
  )
  key_df <- data.frame(
    指标 = c("保留细胞", "背景 WBC", "Numbat 肿瘤细胞", "Numbat CNV 片段", "免疫分层", "覆盖率", "芯片"),
    数值 = c(fmt_count(rc$retained_cells), fmt_count(rc$background_wbc),
             fmt_count(ev$numbat_tumor_cells_n), fmt_count(ev$numbat_cnv_seg_n),
             immune_chr(immune, "Immune_Response_Tier", "NA"),
             immune_chr(immune, "Coverage_Warning", "NA"),
             immune_chr(immune, "Chip_Type", "NA")),
    stringsAsFactors = FALSE
  )
  key_y <- seq(4.18, 2.88, length.out = nrow(key_df))
  key_plot_df <- data.frame(
    指标 = key_df$指标,
    数值 = key_df$数值,
    y = key_y,
    stringsAsFactors = FALSE
  )
  advanced_cbc_focus <- sprintf(
    "五分类: Neu %s, Lym %s, Mono %s；左移指数 %.2f；MDSC %s；IFN %s；HLA低表达 %s。",
    fmt_pct(immune$CBC_Neutrophils_Pct),
    fmt_pct(immune$CBC_Lymphocytes_Pct),
    fmt_pct(immune$CBC_Monocytes_Pct),
    immune_num(immune, "Left_Shift_Index", 0),
    fmt_pct(immune$MDSC_Total_Burden_Pct),
    fmt_pct(immune$Type_I_IFN_Response_Pct),
    fmt_pct(immune$HLA_Loss_Burden_Pct)
  )
  focus_df <- data.frame(
    标签 = c("最高风险细胞", "未定/复核池", "高级血常规"),
    内容 = c(summary_df$摘要[3], summary_df$摘要[4], advanced_cbc_focus),
    y = c(1.70, 1.25, 0.80),
    stringsAsFactors = FALSE
  )
  # 统一样本溯源单行（样本类型/来源/芯片/平台）；config 兜底用于 snapshot 未命中样本。
  scfg_prov <- NULL
  if (exists("config") && !is.null(config$samples)) {
    for (s in config$samples) if (isTRUE(s$id == sid)) { scfg_prov <- s; break }
  }
  provenance_line <- tryCatch(provenance_oneline_text(sid, scfg_prov),
                              error = function(e) NULL)
  page1_plot <- ggplot() +
    annotate("rect", xmin = 0, xmax = 10, ymin = 0, ymax = 7, fill = "#FFFFFF") +
    annotate("rect", xmin = 0.35, xmax = 9.65, ymin = 5.40, ymax = 6.78, fill = "#F8FAFC") +
    annotate("text", x = 0.65, y = 6.48, hjust = 0, label = "综合临床摘要报告",
             size = 6.2, fontface = "bold", family = zh_f, color = "#111827") +
    annotate("text", x = 0.65, y = 6.10, hjust = 0,
             label = sprintf("患者/样本: %s | %s    生成日期: %s", p_id, sid, format(Sys.time(), "%Y-%m-%d")),
             size = 3.2, family = zh_f, color = "#334155") +
    annotate("text", x = 0.65, y = 5.74, hjust = 0,
             label = provenance_line %||% "样本信息: 未记录",
             size = 2.85, family = zh_f, color = "#1a3a5c") +
    annotate("rect", xmin = 0.65, xmax = 9.35, ymin = 5.00, ymax = 5.48, fill = ca$risk_color, alpha = 0.96) +
    annotate("text", x = 0.95, y = 5.24, hjust = 0, label = "当前风险分层", color = "white", size = 3.1, family = zh_f) +
    annotate("text", x = 3.05, y = 5.24, hjust = 0, label = ca$risk_level, color = "white", size = 4.6, fontface = "bold", family = zh_f) +
    annotate("rect", xmin = 0.65, xmax = 6.55, ymin = 2.45, ymax = 4.78, fill = "#F8FAFC", color = "#E2E8F0") +
    annotate("text", x = 0.95, y = 4.48, hjust = 0, label = "医生先看", size = 3.8, fontface = "bold", family = zh_f, color = "#111827") +
    annotate("text", x = 0.95, y = 4.12, hjust = 0, label = wrap_cell(ca$doctor_summary, 50),
             size = 3.0, family = zh_f, color = "#111827", lineheight = 0.90) +
    annotate("text", x = 0.95, y = 3.25, hjust = 0, label = "患者可读", size = 3.6, fontface = "bold", family = zh_f, color = "#334155") +
    annotate("text", x = 0.95, y = 2.92, hjust = 0, label = wrap_cell(ca$patient_summary, 52),
             size = 3.0, family = zh_f, color = "#334155", lineheight = 0.90) +
    annotate("rect", xmin = 6.80, xmax = 9.35, ymin = 2.45, ymax = 4.78, fill = "#FFFFFF", color = "#CBD5E1") +
    annotate("text", x = 7.05, y = 4.48, hjust = 0, label = "关键数字", size = 3.8, fontface = "bold", family = zh_f, color = "#111827") +
    geom_text(data = key_plot_df, aes(x = 7.05, y = y, label = 指标), hjust = 0, size = 2.9, family = zh_f, color = "#475569") +
    geom_text(data = key_plot_df, aes(x = 9.10, y = y, label = 数值), hjust = 1, size = 2.9, family = zh_f, color = "#111827") +
    annotate("rect", xmin = 0.65, xmax = 9.35, ymin = 0.55, ymax = 2.20, fill = "#FFFFFF", color = "#CBD5E1") +
    annotate("text", x = 0.95, y = 2.03, hjust = 0, label = "必须复核的三件事", size = 3.7, fontface = "bold", family = zh_f, color = "#111827") +
    geom_text(data = focus_df, aes(x = 0.95, y = y, label = 标签), hjust = 0, size = 3.0, fontface = "bold", family = zh_f, color = "#334155") +
    geom_text(data = focus_df, aes(x = 2.20, y = y, label = wrap_cell(内容, 68)), hjust = 0, size = 2.85, family = zh_f, color = "#111827", lineheight = 0.88) +
    coord_cartesian(xlim = c(0, 10), ylim = c(0, 7), expand = FALSE) +
    theme_void()
  page1 <- ggplotGrob(page1_plot)

  malignant_rows <- data.frame(风险层 = character(), 细胞群 = character(), 数量 = character(), 判读 = character(), stringsAsFactors = FALSE)
  malignant_rows <- add_row_if(malignant_rows, rc$ctc_family_total > 0, 风险层 = "最高风险", 细胞群 = "CTC-family / LP-CTC", 数量 = fmt_count(rc$ctc_family_total), 判读 = sprintf("直接肿瘤相关主线。CTC=%d (naked=%d, cloaked=%d, CTM=%d, mCTC=%d), LP-CTC=%d。", rc$ctc_total, rc$ctc_naked, rc$ctc_cloaked, rc$ctm_total, rc$mctc_total, rc$lp_ctc_total))
  malignant_rows <- add_row_if(malignant_rows, (rc$chc_total + rc$tic_total) > 0, 风险层 = "最高风险", 细胞群 = "CHC / TIC", 数量 = fmt_count(rc$chc_total + rc$tic_total), 判读 = "肿瘤-免疫杂交或聚集相关信号；需要结合双胞/融合证据和 CNV 支持。")
  malignant_rows <- add_row_if(malignant_rows, rc$caml_total > 0, 风险层 = "肿瘤相关", 细胞群 = "CAML", 数量 = fmt_count(rc$caml_total), 判读 = "巨噬细胞吞噬/融合样肿瘤相关细胞，不等同于游离 CTC，但对肿瘤负荷和炎症背景有提示价值。")
  malignant_rows <- add_row_if(malignant_rows, (rc$tec_total + rc$caf_total) > 0, 风险层 = "肿瘤相关", 细胞群 = "TEC / CAF", 数量 = fmt_count(rc$tec_total + rc$caf_total), 判读 = "肿瘤相关内皮/基质信号；通常作为肿瘤微环境证据，不单独等同于恶性上皮细胞。")
  malignant_rows <- add_row_if(malignant_rows, rc$unresolved_tumor_total > 0, 风险层 = "未定但需复核", 细胞群 = "Tumor-like unresolved", 数量 = fmt_count(rc$unresolved_tumor_total), 判读 = "CNV 支持但谱系证据不足；保留为可见复核池，避免静默漏检。")
  malignant_rows <- add_row_if(malignant_rows, (rc$unresolved_immune_imprinted_total + rc$unresolved_leukocyte_lineage_total + rc$unresolved_numbat_residual_total) > 0, 风险层 = "未定但需复核", 细胞群 = "免疫印记/白细胞谱系/QC 受限未定类", 数量 = fmt_count(rc$unresolved_immune_imprinted_total + rc$unresolved_leukocyte_lineage_total + rc$unresolved_numbat_residual_total), 判读 = "这些细胞可能包含真实肿瘤相关信号，也可能来自炎症、白细胞或 CNV 表达伪信号；不并入 CTC。")
  if (nrow(malignant_rows) == 0) {
    malignant_rows <- data.frame(风险层 = "总体", 细胞群 = "未见明确恶性细胞群", 数量 = "0", 判读 = "当前模型未识别到明确 CTC-family、CHC/TIC 或 CNV 支持未定类；仍需结合采样量和临床背景。", stringsAsFactors = FALSE)
  }
  non_malignant_rows <- data.frame(类别 = character(), 数量 = character(), 判读 = character(), stringsAsFactors = FALSE)
  non_malignant_rows <- add_row_if(non_malignant_rows, rc$cec_total > 0, 类别 = "CEC", 数量 = fmt_count(rc$cec_total), 判读 = "循环内皮细胞，多数提示血管损伤或心血管/炎症应激，不直接作为癌细胞计数。")
  non_malignant_rows <- add_row_if(non_malignant_rows, (rc$m_mdsc_total + rc$pmn_mdsc_total) > 0, 类别 = "MDSC", 数量 = fmt_count(rc$m_mdsc_total + rc$pmn_mdsc_total), 判读 = "免疫抑制性髓系背景，对治疗反应解释有价值，但不是肿瘤细胞。")
  non_malignant_rows <- add_row_if(non_malignant_rows, (rc$inflammatory_ifn_monocyte_total + rc$inflammatory_innate_monocyte_total) > 0, 类别 = "炎症性单核", 数量 = fmt_count(rc$inflammatory_ifn_monocyte_total + rc$inflammatory_innate_monocyte_total), 判读 = "已从 CTC 计数中剔除；提示 IFN/innate 炎症可能造成 CNV 表达伪信号。")
  non_malignant_rows <- add_row_if(non_malignant_rows, rc$reference_confirmed_leukocyte_total > 0, 类别 = "参照确认白细胞", 数量 = fmt_count(rc$reference_confirmed_leukocyte_total), 判读 = "Pan-leuko 参考分类支持白细胞来源，作为假阳性压力而非癌细胞报告。")
  if (nrow(non_malignant_rows) == 0) {
    non_malignant_rows <- data.frame(类别 = "未见主要非癌稀有细胞混杂", 数量 = "0", 判读 = "当前报告未记录明显炎症单核、参照确认白细胞或 MDSC 混杂。", stringsAsFactors = FALSE)
  }
  page2 <- arrangeGrob(
    textGrob("恶性风险分层: 先看最高风险，再看未定类", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 17, fontface = "bold", col = "#111827")),
    make_report_table(malignant_rows, widths = list(风险层 = 8, 细胞群 = 18, 数量 = 8, 判读 = 50), base_size = 8.3, zh_f = zh_f),
    textGrob("较可能非癌或背景相关的稀有细胞", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 13, fontface = "bold", col = "#334155")),
    make_report_table(non_malignant_rows, widths = list(类别 = 18, 数量 = 8, 判读 = 55), base_size = 8.3, zh_f = zh_f),
    ncol = 1, heights = c(0.10, 0.52, 0.08, 0.30)
  )

  fn_rows <- data.frame(source = character(), count = character(), importance = character(), stringsAsFactors = FALSE)
  fn_rows <- add_row_if(fn_rows, ev$unresolved_high_malignancy_score_total > 0, source = "高恶性评分未定类", count = fmt_count(ev$unresolved_high_malignancy_score_total), importance = "这类细胞已有较强恶性证据，但谱系或 QC 信息不足，可能代表被保守处理的真实肿瘤相关细胞。")
  fn_rows <- add_row_if(fn_rows, rc$unresolved_total > 0, source = "CNV/谱系/QC 未定类总池", count = fmt_count(rc$unresolved_total), importance = "主报告不把它们并入 CTC，但医生复核时应优先查看，尤其在治疗监测或低丰度样本中。")
  fn_rows <- add_row_if(fn_rows, model$false_negative_watch$lp_ctc_candidate_no_clone_total > 0, source = "LP-CTC 候选缺克隆锚定", count = fmt_count(model$false_negative_watch$lp_ctc_candidate_no_clone_total), importance = "谱系可塑性候选若缺少克隆背景，会被保守排除，可能低估去分化/耐药相关 CTC。")
  fn_rows <- add_row_if(fn_rows, model$false_negative_watch$lp_ctc_purity_gated_candidates > 0, source = "LP-CTC 候选被纯度门限制", count = fmt_count(model$false_negative_watch$lp_ctc_purity_gated_candidates), importance = "候选细胞所在克隆纯度或背景不足，提示存在假阴性与假阳性之间的权衡。")
  fn_rows <- add_row_if(fn_rows, model$false_negative_watch$lp_ctc_im_neu_vetoed > 0, source = "被未成熟中性粒背景拦截", count = fmt_count(model$false_negative_watch$lp_ctc_im_neu_vetoed), importance = "该拦截保护阴性对照，但在骨髓应激强的患者中也可能压低某些可塑性 CTC 候选。")
  fn_rows <- add_row_if(fn_rows, model$false_negative_watch$cnv_class_expr_only_high_n > 0, source = "仅表达型 CNV 高信号", count = fmt_count(model$false_negative_watch$cnv_class_expr_only_high_n), importance = "表达型 CNV 高但缺少 BAF/Numbat 支持时不会直接升级为最高置信；需要正交验证。")
  if (isTRUE(model$false_negative_watch$numbat_missing)) {
    fn_rows <- add_row_if(fn_rows, TRUE, source = "Numbat 未运行", count = "NA", importance = "缺少单细胞等位基因层面的 CNV 正交验证，恶性证据强度需要下调。")
  }
  if (nrow(fn_rows) == 0) {
    fn_rows <- data.frame(source = "未见显著漏检哨兵", count = "0", importance = "当前 audit 未提示明显被保守排除的高风险候选池。", stringsAsFactors = FALSE)
  }
  fp_rows <- data.frame(source = character(), count = character(), importance = character(), stringsAsFactors = FALSE)
  fp_rows <- add_row_if(fp_rows, (rc$inflammatory_ifn_monocyte_total + rc$inflammatory_innate_monocyte_total) > 0, source = "IFN/innate 炎症单核", count = fmt_count(rc$inflammatory_ifn_monocyte_total + rc$inflammatory_innate_monocyte_total), importance = "炎症程序可造成 Numbat/CNV 表达伪信号；这些细胞已从 CTC 计数中剔除。")
  fp_rows <- add_row_if(fp_rows, rc$reference_confirmed_leukocyte_total > 0, source = "参照确认白细胞", count = fmt_count(rc$reference_confirmed_leukocyte_total), importance = "全转录组参考分类支持白细胞来源，说明部分 CNV-like 信号可能来自白细胞背景。")
  fp_rows <- add_row_if(fp_rows, ev$malignancy_score_blood_favored_total > 0, source = "blood-favored 恶性评分", count = fmt_count(ev$malignancy_score_blood_favored_total), importance = "恶性评分框架更支持血系/免疫解释的细胞，不宜升级为癌细胞。")
  fp_rows <- add_row_if(fp_rows, ev$cnv_class_baf_refuted_n > 0, source = "BAF 反证 CNV", count = fmt_count(ev$cnv_class_baf_refuted_n), importance = "表达型 CNV 被等位基因证据反驳时，应作为假阳性压力处理。")
  fp_rows <- add_row_if(fp_rows, (rc$technical_doublet_total + rc$artifact_total) > 0, source = "技术双胞/伪影", count = fmt_count(rc$technical_doublet_total + rc$artifact_total), importance = "技术来源信号可能混入稀有细胞池，需要在附录中查看细胞级证据。")
  if (nrow(fp_rows) == 0) {
    fp_rows <- data.frame(source = "未见主要高估压力", count = "0", importance = "当前 audit 未提示明显炎症单核、参照白细胞或技术伪影压力。", stringsAsFactors = FALSE)
  }
  fn_display <- fn_rows
  names(fn_display) <- c("漏检/低估来源", "计数", "为什么重要")
  fp_display <- fp_rows
  names(fp_display) <- c("误判/高估来源", "计数", "为什么重要")

  page3 <- arrangeGrob(
    textGrob("漏检与误判风险: 为什么没有直接把所有稀有细胞都叫癌", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 16.5, fontface = "bold", col = "#111827")),
    textGrob("可能造成假阴性或低估的来源", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 12.5, fontface = "bold", col = "#334155")),
    make_report_table(fn_display, widths = list(`漏检/低估来源` = 18, 计数 = 8, 为什么重要 = 56), base_size = 8.1, zh_f = zh_f),
    textGrob("可能造成假阳性或高估的来源", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 12.5, fontface = "bold", col = "#334155")),
    make_report_table(fp_display, widths = list(`误判/高估来源` = 18, 计数 = 8, 为什么重要 = 56), base_size = 8.1, zh_f = zh_f),
    ncol = 1, heights = c(0.09, 0.06, 0.40, 0.06, 0.39)
  )

  # WBC 比例参考区间仅对 Q6/免疫细胞分选芯片有效；Q115/大细胞分选不分淋巴，
  # 淋巴比例是分选假象，不能与参考区间比较。
  chip_valid_ir <- isTRUE(immune$WBC_Differential_Reference_Valid)
  lymph_hint <- if (chip_valid_ir)
    "反映 T/B/NK 主池规模，需结合活化和耗竭状态。"
  else
    sprintf("芯片 %s 不分淋巴：淋巴比例为分选假象，不能与参考区间比较。",
            immune_chr(immune, "Chip_Type", "NA"))
  cbc_df <- data.frame(
    项目 = c("中性粒细胞", "淋巴细胞", "单核细胞", "嗜酸细胞", "嗜碱细胞"),
    比例 = c(
      fmt_pct(immune$CBC_Neutrophils_Pct),
      fmt_pct(immune$CBC_Lymphocytes_Pct),
      fmt_pct(immune$CBC_Monocytes_Pct),
      fmt_pct(immune$CBC_Eosinophils_Pct),
      fmt_pct(immune$CBC_Basophils_Pct)
    ),
    临床提示 = c(
      "结合 immature/boundary 与左移指数判断粒系应激。",
      lymph_hint,
      "单核偏高或炎症单核重分类可提示炎症背景与 CNV-like 混杂。",
      "当前为 expanded 五分类的一部分；异常时提示过敏/药物/免疫相关背景。",
      "当前为 expanded 五分类的一部分；低丰度时解释需谨慎。"
    ),
    stringsAsFactors = FALSE
  )
  bm_t_applied_ir <- chip_valid_ir
  mat_eval_ir <- isTRUE(immune$Neutrophil_Maturation_Evaluable) ||
                 identical(toupper(as.character(immune$Neutrophil_Maturation_Evaluable %||% "")), "TRUE")
  advanced_df <- data.frame(
    异常轴 = c("总体免疫等级", "覆盖率", "芯片 / WBC 比例参考", "骨髓抑制判定门", "左移/紧急造血", "中性粒成熟分期", "MDSC 免疫抑制", "IFN/炎症", "活化淋巴", "HLA 低表达", "炎症性单核重分类"),
    数值 = c(
      immune_chr(immune, "Immune_Response_Tier", "NA"),
      immune_chr(immune, "Coverage_Warning", "NA"),
      sprintf("%s（参考区间%s）", immune_chr(immune, "Chip_Type", "NA"),
              ifelse(chip_valid_ir, "适用", "不适用")),
      sprintf("Mono/WBC %s(<3%%, %s) / 未成熟Neu/PMN %s(>70%%, %s) / T/WBC %s(<10%%, %s)（BM 仅 Q6 评估）",
              ifelse(bm_t_applied_ir, fmt_pct(immune$Mono_Frac_Of_WBC_Pct), "非Q6不评估"),
              ifelse(bm_t_applied_ir, "计入", "非Q6不计入"),
              ifelse(bm_t_applied_ir, ifelse(mat_eval_ir, fmt_pct(immune$Immature_Neu_Frac_Of_PMN_Pct), "中性粒不足"), "非Q6不评估"),
              ifelse(bm_t_applied_ir, "计入", "非Q6不计入"),
              fmt_pct(immune$T_Cell_Frac_Of_WBC_Pct),
              ifelse(bm_t_applied_ir, "计入", "非Q6不计入")),
      sprintf("左移 %.2f / 紧急造血 %.2f / boundary %s",
              immune_num(immune, "Left_Shift_Index", 0),
              immune_num(immune, "Emergency_Granulopoiesis_Score", 0),
              fmt_pct(immune$Immature_Myeloid_Boundary_Fraction_Pct)),
      if (mat_eval_ir) sprintf("早幼 %s / 杆状-中晚幼 %s / 成熟分叶 %s",
              fmt_pct(immune$Neu_Promyelocyte_Frac_Of_PMN_Pct),
              fmt_pct(immune$Neu_Band_Frac_Of_PMN_Pct),
              fmt_pct(immune$Neu_Mature_Frac_Of_PMN_Pct))
      else "中性粒不足 / droplet 平台 — 不评估",
      fmt_pct(immune$MDSC_Total_Burden_Pct),
      sprintf("IFN %s / CRS %s", fmt_pct(immune$Type_I_IFN_Response_Pct), fmt_pct(immune$CRS_Signature_Pct)),
      fmt_pct(immune$Activated_Lymphocyte_Pct),
      fmt_pct(immune$HLA_Loss_Burden_Pct),
      sprintf("IFN+ %d / Innate+ %d / Ref-Leuko %d",
              rc$inflammatory_ifn_monocyte_total,
              rc$inflammatory_innate_monocyte_total,
              rc$reference_confirmed_leukocyte_total)
    ),
    判读 = c(
      "高级血常规的总览层，可帮助医生快速判断免疫状态是否偏离。",
      "低覆盖或不可评估时，白细胞比例和功能状态解释都应下调置信度。",
      "仅 Q6/免疫细胞分选芯片可分出全部白细胞，WBC 五分类参考区间才适用；Q115/大细胞分选不分淋巴，淋巴比例及其相关警告应按假象处理。",
      "骨髓抑制警报的三个判定门实测值（任一计入门越过阈值即触发）；非 Q6 芯片大细胞分选混淆中性粒成熟度、淋巴为分选假象，故未成熟Neu/PMN 与 T/WBC 两门均不计入以免假阳性（Mono/WBC 仍计入）。",
      "提示骨髓/粒系应激；也可能解释部分低表达或未定类细胞来源。",
      "循环中性粒成熟分期 (ambient-robust 颗粒程序共表达)：健康/静息几乎全为成熟分叶 (早幼<2%)；早幼/杆状升高提示左移/紧急造血 (化疗 nadir、感染、G-CSF)。比例为同平台/纵向口径，跨分选 (Q115 vs Q6) 绝对值不可直接横比；仅在中性粒充足且非 droplet 平台时评估。",
      "升高提示免疫抑制性髓系背景，影响治疗反应和肿瘤相关炎症解释。",
      "升高时需警惕感染、疫苗、治疗或系统炎症背景，也会影响 rare-cell 假阳性压力。",
      "提示免疫活化程度，但不等同于抗肿瘤疗效。",
      "抗原呈递低可能提示免疫逃逸、治疗抗性或样本背景限制。",
      "这些细胞不是癌细胞计数；它们解释了部分 CTC-like 或 Numbat-like 信号为何被保守剔除。"
    ),
    stringsAsFactors = FALSE
  )
  artifact_df <- data.frame(
    附录 = c("Rare-cell 技术附录", "Pan-leuko 技术附录", "Immune summary", "机器可读模型"),
    文件 = c(format_path_short(model$artifacts$rare_cell_technical_appendix_pdf),
             format_path_short(model$artifacts$pan_leuko_technical_appendix_pdf),
             format_path_short(model$artifacts$immune_summary_pdf),
             basename(json_path)),
    用途 = c("细胞级分类、CNV/Numbat、pseudobulk 与技术证据。",
             "白细胞组成、suppressive arrays 与 checkpoint 表。",
             "免疫状态 2 页摘要，供免疫背景快速查看。",
             "供程序读取的整合 report model。"),
    stringsAsFactors = FALSE
  )
  page4 <- arrangeGrob(
    textGrob("高级血常规 / Pan-leuko 异常概览", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 17, fontface = "bold", col = "#111827")),
    textGrob("这部分用于观察白细胞组成和异常免疫细胞群，定位类似升级版血常规；它与 rare-cell 恶性风险互补。", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 10, col = "#475569")),
    make_report_table(cbc_df, widths = list(项目 = 12, 比例 = 10, 临床提示 = 54), base_size = 7.7, zh_f = zh_f),
    make_report_table(advanced_df, widths = list(异常轴 = 14, 数值 = 22, 判读 = 44), base_size = 7.25, zh_f = zh_f),
    textGrob("附录用于复核每一个高风险、异常或被剔除的细胞群。", x = 0.02, hjust = 0,
             gp = gpar(fontfamily = zh_f, fontsize = 9.5, col = "#475569")),
    make_report_table(artifact_df, widths = list(附录 = 18, 文件 = 32, 用途 = 34), base_size = 6.6, zh_f = zh_f),
    ncol = 1, heights = c(0.07, 0.05, 0.24, 0.38, 0.05, 0.21)
  )

  cairo_pdf(pdf_path, width = 11, height = 8.5, onefile = TRUE)
  grid::grid.newpage(); grid::grid.draw(page1)
  grid::grid.newpage(); grid::grid.draw(page2)
  grid::grid.newpage(); grid::grid.draw(page3)
  grid::grid.newpage(); grid::grid.draw(page4)
  dev.off()
  if (!is.null(v10_log)) {
    v10_log$info(sprintf("Integrated Clinical Report generated: %s", basename(pdf_path)))
  }
  list(pdf_path = pdf_path, json_path = json_path)
}

build_pan_leuko <- function(sid) {
  env <- init_sample(sid, "M09_PanLeuko")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  v10_log$info("Rendering Tier 1-4 Suppressive Arrays...")
  write_strategy_audit(sid, "M09_PanLeuko", "pan_leuko_start", list(
    out_dir = config$out_dir,
    docs = config$docs_contract$strategy_docs
  ))
  
  adata_path <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  meta_path <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))
  
  if (!file.exists(adata_path) || !file.exists(meta_path)) {
    v10_log$warning("Missing files. Skipping.")
    return()
  }
  
  sobj <- readRDS(adata_path)
  meta <- read.csv(meta_path, row.names=1)
  smeta <- sobj@meta.data
  
  # input_estimated: denominator proxy so small cohorts are comparable to expected library size.
  dataset_cfg <- NULL
  for (s in config$samples) {
      if (s$id == sid) dataset_cfg <- s
  }
  input_est <- if(!is.null(dataset_cfg$input_estimated)) dataset_cfg$input_estimated else 30000
  capture_eff <- ncol(sobj) / input_est
  
  v10_log$info(sprintf("Absolute Proxy Constraints: Input %d cells | Capture Efficiency: %.2f%%", input_est, capture_eff * 100))
  
  base_col <- if("PanLeuko_Class" %in% colnames(meta)) "PanLeuko_Class" else "Class"
  wbc_classes <- c('Ref_T_Cell', 'Ref_B_Cell', 'Ref_NK_Cell', 'Ref_Monocyte', 'Ref_Neutrophil')
  base_wbc_cells <- intersect(rownames(meta)[meta[[base_col]] %in% wbc_classes], colnames(sobj))

  get_score <- function(col) {
    if (col %in% colnames(smeta)) return(smeta[[col]])
    setNames(rep(0, nrow(smeta)), rownames(smeta))
  }
  thr <- config$thresholds %||% list()
  ip <- thr$identity_positive %||% 0.1
  dbl_thr <- thr$doublet_score %||% 0.25
  amad <- thr$amad %||% list()

  im_neu_score <- get_score("Identity_Immature_Neu")
  im_neu_thr <- adaptive_upper(
    im_neu_score,
    n_mads = amad$im_neu_n_mads %||% amad$default_n_mads %||% 4,
    min_floor = amad$min_floor %||% 0.05
  )
  clean_im_neu <- (im_neu_score > im_neu_thr) &
                  (get_score("Identity_Artifact") < ip) &
                  (get_score("Identity_Epithelial") < ip) &
                  (get_score("Identity_Stromal_CAF") < ip) &
                  (get_score("Identity_Endothelial") < ip) &
                  (get_score("Doublet_Score") < dbl_thr)
  immune_override_classes <- c('Ref_T_Cell', 'Ref_B_Cell', 'Ref_NK_Cell')
  immature_neu_cells <- intersect(
    rownames(smeta)[clean_im_neu],
    rownames(meta)[!(meta[[base_col]] %in% immune_override_classes)]
  )
  immature_neu_cells <- intersect(immature_neu_cells, colnames(sobj))
  wbc_cells <- union(base_wbc_cells, immature_neu_cells)
  if (length(wbc_cells) == 0) {
      v10_log$warning(paste("No WBC Reference cells found in metadata! Classes present:", paste(unique(meta$Class), collapse=", ")))
      return()
  }

  # Unresolved WBC-like gate: cells absent from reference-label classes but with
  # Hema_Imprint at or above the lower tail of known base_wbc_cells, and no
  # competing non-WBC identity signal.  Threshold is anchored to the existing WBC
  # distribution so it self-adjusts per sample without a hard-coded magic number.
  hema_scores_wbc <- setNames(get_score("Identity_Hema_Imprint"), rownames(smeta))[base_wbc_cells]
  wbc_hema_floor  <- max(
    0.05,
    median(hema_scores_wbc, na.rm = TRUE) - 2 * mad(hema_scores_wbc, constant = 1.4826, na.rm = TRUE)
  )
  unresolved_wbc_gate <-
    (get_score("Identity_Hema_Imprint") > wbc_hema_floor) &
    (get_score("Identity_Artifact")     < ip) &
    (get_score("Identity_Epithelial")   < ip) &
    (get_score("Identity_Stromal_CAF")  < ip) &
    (get_score("Identity_Endothelial")  < ip) &
    (get_score("Doublet_Score")         < dbl_thr)
  unresolved_wbc_cells <- setdiff(
    intersect(rownames(smeta)[unresolved_wbc_gate], colnames(sobj)),
    wbc_cells
  )
  wbc_cells <- union(wbc_cells, unresolved_wbc_cells)
  v10_log$info(sprintf(
    "Unresolved WBC-like: wbc_hema_floor=%.4f | unresolved=%d | total_wbc=%d (was %d)",
    wbc_hema_floor, length(unresolved_wbc_cells),
    length(wbc_cells), length(wbc_cells) - length(unresolved_wbc_cells)
  ))
  
  layer_data <- GetAssayData(sobj, assay = "RNA", layer = "data")
  
  g_max <- function(genes, cells) {
    v <- intersect(unlist(genes), rownames(layer_data))
    if (length(v) == 0 || length(cells) == 0) return(setNames(rep(0, length(cells)), cells))
    if (length(v) == 1) return(setNames(as.vector(layer_data[v, cells]), cells))
    return(setNames(as.vector(apply(as.matrix(layer_data[v, cells, drop=FALSE]), 2, max)), cells))
  }
  
  g_mean <- function(genes, cells) {
    v <- intersect(unlist(genes), rownames(layer_data))
    if (length(v) == 0 || length(cells) == 0) return(setNames(rep(0, length(cells)), cells))
    if (length(v) == 1) return(setNames(as.vector(layer_data[v, cells]), cells))
    return(setNames(as.vector(colMeans(layer_data[v, cells, drop=FALSE])), cells))
  }
  
  cfg <- config$pan_leuko_ana
  if (is.null(cfg$cd4_t) || is.null(cfg$cd8_t)) {
    v10_log$error("Fatal config error: pan_leuko_ana.cd4_t and pan_leuko_ana.cd8_t are required for CD4/CD8 split.")
    return()
  }

  # Default marker panels for monocyte subtypes and dendritic cells follow the
  # canonical peripheral-blood definitions; these can be overridden per YAML.
  classical_mono_markers     <- cfg$classical_mono     %||% c("CD14", "S100A8", "S100A9", "VCAN", "CCR2")
  nonclassical_mono_markers  <- cfg$nonclassical_mono  %||% c("FCGR3A", "CX3CR1", "MS4A7", "LYPD2")
  intermediate_mono_markers  <- cfg$intermediate_mono  %||% c("CD14", "FCGR3A", "HLA-DRA", "CLEC10A")
  dc_markers                 <- cfg$dendritic_cell     %||% c("CLEC9A", "IRF8", "IRF4", "CD1C", "FCER1A", "LAMP3", "CLEC4C", "IL3RA")

  # --- docs/pan_leukocyte_strategy_v4.md §第二层: T 细胞功能状态层 ---
  # Tex-term 已在 cfg$tex 中定义; 以下为效应功能对照 + Texstem/Tpex + CD4 辅助 / 功能障碍。
  cd8_effector_markers   <- cfg$cd8_effector          %||% c("GZMB", "PRF1", "IFNG")
  texstem_markers        <- cfg$tex_stem              %||% c("TCF7", "SLAMF6", "CXCR5")
  cd4_helper_markers     <- cfg$cd4_helper            %||% c("CD40LG", "IL2")
  cd4_dysfunc_markers    <- cfg$cd4_dysfunctional     %||% c("PDCD1", "LAG3")

  # --- docs/pan_leukocyte_strategy_v4.md §第三层: 免疫抑制生态层 ---
  # PMN-MDSC / M-MDSC 已在上文; 新增 TAM-like / AP-low / Inflammatory Myeloid / Treg 活化态。
  tam_markers            <- cfg$tam_like              %||% c("CD163", "MRC1", "APOE", "C1QA")
  ap_markers             <- cfg$antigen_presentation  %||% c("HLA-DRA", "CD74")
  inflam_mye_markers     <- cfg$inflammatory_myeloid  %||% c("IL1B", "TNF", "CXCL8", "NFKBIA")
  # Treg 活化态: LTB / IL7R 表达下调 => Activated Treg (doc §第三层 Treg 功能模块)
  treg_activation_markers <- cfg$treg_activation_low  %||% c("LTB", "IL7R")

  # --- docs/pan_leukocyte_strategy_v4.md §第四层: 免疫治疗相关靶点层 ---
  # Checkpoint / 抑制轴 / 髓系调节轴在各谱系上的平均表达, 作为纵向监控快照输出。
  checkpoint_t_markers   <- cfg$checkpoint_t          %||% c("PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2")
  checkpoint_treg_markers <- cfg$checkpoint_treg      %||% c("CTLA4", "TIGIT", "TNFRSF18", "TNFRSF4", "IL2RA")
  checkpoint_mye_markers <- cfg$checkpoint_mye        %||% c("CD274", "PDCD1LG2", "IDO1", "LGALS9", "PVR", "VSIR")

  t_cells <- intersect(rownames(meta)[meta[[base_col]] == 'Ref_T_Cell'], wbc_cells)
  b_cells <- intersect(rownames(meta)[meta[[base_col]] == 'Ref_B_Cell'], wbc_cells)
  nk_cells <- intersect(rownames(meta)[meta[[base_col]] == 'Ref_NK_Cell'], wbc_cells)
  mono_cells <- setdiff(intersect(rownames(meta)[meta[[base_col]] == 'Ref_Monocyte'], wbc_cells), immature_neu_cells)
  pmn_cells <- union(intersect(rownames(meta)[meta[[base_col]] == 'Ref_Neutrophil'], wbc_cells), immature_neu_cells)
  mature_neu_cells <- setdiff(pmn_cells, immature_neu_cells)
  v10_log$info(sprintf(
    "V14a neutrophil-like composition rescue: mature_ref=%d immature_like=%d total_neutrophil_like=%d (Identity_Immature_Neu thr=%.4f)",
    length(mature_neu_cells), length(immature_neu_cells), length(pmn_cells), im_neu_thr
  ))

  # ============================================================================
  # v5 Phase 2 — EARLY 5-step lineage assignment (docs/pan_leuko_strategy_v5.md §2.3)
  # Runs BEFORE v4 overlay / df / Strata PDF generation so that:
  #   - v4 overlays (Treg/Tex/TAM/MDSC/etc.) compute on v5 cell pools
  #   - v4 df Population counts reflect v5 main lineage assignments
  #   - v4 Strata PDF visually shows v5 numbers (incl. Unresolved %)
  # The late Phase 2 block at end of build_pan_leuko reuses these results for
  # subtype refinement, CSV writes, and audit (recomputation is benign — same
  # output, same fields; we accept the wasted ~1s per sample for simplicity).
  # ============================================================================
  v5_p2_enabled <- isTRUE(config$pan_leuko_v5_phase2_enabled %||% TRUE)
  if (v5_p2_enabled) {
    v10_log$info("v5 Phase 2 (early): argmax lineage for df/PDF rendering")
    all_cells <- colnames(sobj)
    n_all <- length(all_cells)
    get_axis <- function(name) {
      if (name %in% colnames(smeta)) smeta[all_cells, name] else rep(0, n_all)
    }
    ax_T     <- get_axis("Identity_T_cell")
    ax_B     <- get_axis("Identity_B_cell")
    ax_NK    <- get_axis("Identity_NK_cell")
    ax_Plas  <- get_axis("Identity_Plasma_Cell")
    ax_CMono <- get_axis("Identity_Classical_Mono")
    ax_NMono <- get_axis("Identity_NonClassical_Mono")
    ax_cDC1  <- get_axis("Identity_DC_cDC1")
    ax_cDC2  <- get_axis("Identity_DC_cDC2")
    ax_pDC   <- get_axis("Identity_DC_pDC")
    ax_Eos   <- get_axis("Identity_Eosinophil")
    ax_Baso  <- get_axis("Identity_Basophil")
    ax_NMat  <- get_axis("Identity_Neutrophil_Mature")
    ax_NImm  <- get_axis("Identity_Immature_Neu")
    ax_Epi   <- get_axis("Identity_Epithelial")
    ax_Hema  <- get_axis("Identity_Hema_Imprint")
    ax_Art   <- get_axis("Identity_Artifact")
    ax_Str   <- get_axis("Identity_Stromal_CAF")
    ax_Endo  <- get_axis("Identity_Endothelial")
    ax_Ery   <- get_axis("Identity_Erythroid")
    ax_Plt   <- get_axis("Identity_Platelet")
    ax_Dbl   <- if ("Doublet_Score" %in% colnames(smeta)) smeta[all_cells, "Doublet_Score"] else rep(0, n_all)
    ax_nFeat <- if ("nFeature_RNA"  %in% colnames(smeta)) smeta[all_cells, "nFeature_RNA"]  else rep(1000, n_all)

    raw_layer <- GetAssayData(sobj, assay = "RNA", layer = "counts")
    has_count <- function(g) {
      if (g %in% rownames(raw_layer)) as.numeric(raw_layer[g, all_cells] > 0) else rep(0, n_all)
    }
    # Tier-1 neutrophil-specific (3 markers; CSF3R/S100A12 removed per RM260420-2 实证)
    neu_tier1 <- (has_count("FCGR3B") + has_count("CXCR2") + has_count("CEACAM3")) > 0
    neu_granule_sum <- has_count("MPO") + has_count("ELANE") + has_count("PRTN3") +
                       has_count("AZU1") + has_count("CAMP") + has_count("DEFA4") +
                       has_count("CTSG") + has_count("LCN2") + has_count("LTF")
    neu_hard <- neu_tier1 | (neu_granule_sum >= 2)
    eos_tier1 <- (has_count("IL5RA") + has_count("SIGLEC8")) > 0
    neu_hard_final <- neu_hard & !eos_tier1

    # Safety net
    ref_hema_vals <- ax_Hema[rownames(meta)[meta[[base_col]] %in% wbc_classes] %in% all_cells]
    sample_hema_floor <- if (length(ref_hema_vals) >= 3) {
      max(0.05, median(ref_hema_vals, na.rm = TRUE) - 2 * mad(ref_hema_vals, constant = 1.4826, na.rm = TRUE))
    } else 0.05
    if (!is.finite(sample_hema_floor)) sample_hema_floor <- 0.05
    pass_safety <- (ax_Art < ip) & (ax_Str < ip) & (ax_Endo < ip) &
                   (ax_Hema > sample_hema_floor) & (ax_Epi < ax_Hema) & (ax_Dbl < dbl_thr)
    is_ery <- ax_Ery > 0.3 & ax_Hema < 0.3
    is_plt <- ax_Plt > 0.3 & ax_nFeat < 500
    is_epi <- (ax_Epi > ax_Hema) & (ax_Epi > 0.2)

    # Anti-evidence penalty stack (与 R/03 v5 path 同源, 解 NK/ncMono/CD8-T 三重身份混淆)
    # docs/pan_leuko_strategy_v5.md §3.2 anti-evidence layer; weights configurable.
    ae_cfg_p2 <- config$thresholds$lineage_anti_evidence %||% list()
    nk_adj_p2    <- pmax(0, pmin(1, ax_NK    - (ae_cfg_p2$nk_penalty_from_nmono   %||% 0.60) * ax_NMono - (ae_cfg_p2$nk_penalty_from_t      %||% 0.80) * ax_T))
    nmono_adj_p2 <- pmax(0, pmin(1, ax_NMono - (ae_cfg_p2$nmono_penalty_from_nk   %||% 0.70) * ax_NK    - (ae_cfg_p2$nmono_penalty_from_t   %||% 0.80) * ax_T))
    tcell_adj_p2 <- pmax(0, pmin(1, ax_T     + (ae_cfg_p2$t_bonus_from_nk         %||% 0.30) * ax_NK    - (ae_cfg_p2$t_penalty_from_nmono   %||% 0.80) * ax_NMono))

    # Main argmax (9 axes) — NK/ncMono/T 用 anti-evidence 调整后的分数
    ax_DC <- pmax(ax_cDC1, ax_cDC2, ax_pDC, na.rm = TRUE)
    ax_mat <- cbind(T_cell = tcell_adj_p2, B_cell = ax_B, NK_cell = nk_adj_p2,
                    Plasma_cell = ax_Plas,
                    Classical_Mono = ax_CMono, NonClassical_Mono = nmono_adj_p2,
                    DC_APC = ax_DC, Eosinophil = ax_Eos, Basophil = ax_Baso)
    top1_axis  <- apply(ax_mat, 1, function(r) colnames(ax_mat)[which.max(r)])
    top1_score <- apply(ax_mat, 1, max, na.rm = TRUE)
    top2_score <- apply(ax_mat, 1, function(r) sort(r, decreasing = TRUE)[2])
    margin     <- top1_score - top2_score

    # strict-ref low-tail anchored entry thresholds
    ref_pool_for_axis <- list(
      T_cell           = rownames(meta)[meta[[base_col]] == "Ref_T_Cell"],
      B_cell           = rownames(meta)[meta[[base_col]] == "Ref_B_Cell"],
      NK_cell          = rownames(meta)[meta[[base_col]] == "Ref_NK_Cell"],
      Plasma_cell      = rownames(meta)[meta[[base_col]] == "Ref_B_Cell"],
      Classical_Mono   = rownames(meta)[meta[[base_col]] == "Ref_Monocyte"],
      NonClassical_Mono = rownames(meta)[meta[[base_col]] == "Ref_Monocyte"],
      DC_APC           = rownames(meta)[meta[[base_col]] == "Ref_Monocyte"],
      Eosinophil       = character(0),
      Basophil         = character(0)
    )
    axis_col <- list(T_cell = ax_T, B_cell = ax_B, NK_cell = ax_NK, Plasma_cell = ax_Plas,
                     Classical_Mono = ax_CMono, NonClassical_Mono = ax_NMono,
                     DC_APC = ax_DC, Eosinophil = ax_Eos, Basophil = ax_Baso)
    entry_thr_per_axis <- list()
    min_ref_n <- 30L
    for (ax in names(ref_pool_for_axis)) {
      pool_cells <- intersect(ref_pool_for_axis[[ax]], all_cells)
      if (length(pool_cells) >= min_ref_n) {
        ref_vals <- axis_col[[ax]][match(pool_cells, all_cells)]
        entry_thr_per_axis[[ax]] <- as.numeric(quantile(ref_vals, 0.10, na.rm = TRUE))
      } else {
        entry_thr_per_axis[[ax]] <- 0.10
      }
    }
    cell_entry_thr <- vapply(top1_axis, function(a) entry_thr_per_axis[[a]], numeric(1))

    # 5-step main flow
    Assigned_Lineage          <- rep("Not_WBC", n_all)
    Lineage_Subtype           <- rep(NA_character_, n_all)
    Lineage_Assignment_Source <- rep("Excluded_Pre_Gate", n_all)
    Lineage_Confidence        <- rep("Not_Evaluable", n_all)
    nonwbc_hema <- pass_safety & (is_ery | is_plt | is_epi)
    Assigned_Lineage[nonwbc_hema]          <- "Non_WBC_Hema"
    Lineage_Assignment_Source[nonwbc_hema] <- "NonWBC_Hema"
    Lineage_Confidence[nonwbc_hema]        <- "High"
    neu_assignable <- pass_safety & !nonwbc_hema & neu_hard_final
    Assigned_Lineage[neu_assignable]          <- "Neutrophil"
    Lineage_Assignment_Source[neu_assignable] <- "Neutrophil_Hierarchy_Gate"
    mono_sig <- (has_count("CD14") + has_count("LYZ") + has_count("FCN1")) > 0
    is_imm_myeloid_boundary <- (neu_granule_sum >= 2) & mono_sig & !neu_tier1
    neu_subtype <- ifelse(is_imm_myeloid_boundary, "Immature_Myeloid_Boundary",
                          ifelse(ax_NImm > ax_NMat, "Immature", "Mature"))
    Lineage_Subtype[neu_assignable] <- neu_subtype[neu_assignable]
    Lineage_Confidence[neu_assignable] <- "High"
    strict_map <- c(Ref_T_Cell = "T_cell", Ref_B_Cell = "B_cell",
                    Ref_NK_Cell = "NK_cell", Ref_Monocyte = "Monocyte_Macrophage",
                    Ref_Neutrophil = "Neutrophil")
    cell_strict_label <- meta[all_cells, base_col]
    has_strict <- pass_safety & !nonwbc_hema & !neu_assignable & cell_strict_label %in% names(strict_map)
    Assigned_Lineage[has_strict]          <- strict_map[cell_strict_label[has_strict]]
    Lineage_Assignment_Source[has_strict] <- "Ref_Label"
    Lineage_Confidence[has_strict]        <- "High"
    needs_expand <- pass_safety & !nonwbc_hema & !neu_assignable & !has_strict
    expand_passes <- needs_expand & (top1_score >= cell_entry_thr)
    is_plasma_top <- expand_passes & top1_axis == "Plasma_cell"
    main_map <- c(T_cell = "T_cell", B_cell = "B_cell", NK_cell = "NK_cell",
                  Plasma_cell = "B_cell",
                  Classical_Mono = "Monocyte_Macrophage",
                  NonClassical_Mono = "Monocyte_Macrophage",
                  DC_APC = "DC_APC", Eosinophil = "Eosinophil", Basophil = "Basophil")
    Assigned_Lineage[expand_passes]          <- main_map[top1_axis[expand_passes]]
    Lineage_Assignment_Source[expand_passes] <- "GeneSet_Rescue"
    Lineage_Subtype[is_plasma_top]           <- "Plasma"
    conf_levels <- rep("Low", sum(expand_passes))
    if (any(expand_passes)) {
      idx <- which(expand_passes)
      for (i in seq_along(idx)) {
        a <- top1_axis[idx[i]]
        pool_cells <- intersect(ref_pool_for_axis[[a]], all_cells)
        if (length(pool_cells) >= min_ref_n) {
          ref_vals <- axis_col[[a]][match(pool_cells, all_cells)]
          q50 <- quantile(ref_vals, 0.50, na.rm = TRUE)
          q25 <- quantile(ref_vals, 0.25, na.rm = TRUE)
          mg_thr <- as.numeric(quantile(margin[match(pool_cells, all_cells)], 0.10, na.rm = TRUE))
          if (top1_score[idx[i]] >= q50 && margin[idx[i]] >= mg_thr) conf_levels[i] <- "High"
          else if (top1_score[idx[i]] >= q25 && margin[idx[i]] >= mg_thr) conf_levels[i] <- "Intermediate"
        }
      }
    }
    Lineage_Confidence[expand_passes] <- conf_levels
    residual_cells <- needs_expand & !expand_passes
    Assigned_Lineage[residual_cells]          <- "Residual_Unresolved"
    Lineage_Assignment_Source[residual_cells] <- "Not_Evaluable"
    Lineage_Confidence[residual_cells]        <- "Not_Evaluable"
    send_to_rare <- (ax_Epi > ax_Hema) & (ax_Epi > 0.2)

    # ---- Cell pool overwrite (v5 partitioning takes over) ----
    t_cells   <- all_cells[Assigned_Lineage == "T_cell"]
    b_cells   <- all_cells[Assigned_Lineage == "B_cell"]
    nk_cells  <- all_cells[Assigned_Lineage == "NK_cell"]
    mono_cells <- all_cells[Assigned_Lineage == "Monocyte_Macrophage"]
    pmn_cells <- all_cells[Assigned_Lineage == "Neutrophil"]
    eosinophil_cells_v5 <- all_cells[Assigned_Lineage == "Eosinophil"]
    basophil_cells_v5   <- all_cells[Assigned_Lineage == "Basophil"]
    dc_apc_cells_v5     <- all_cells[Assigned_Lineage == "DC_APC"]
    unresolved_wbc_cells <- all_cells[Assigned_Lineage == "Residual_Unresolved"]
    # Neutrophil subtypes from Lineage_Subtype
    idx_pmn <- match(pmn_cells, all_cells)
    sub_pmn <- Lineage_Subtype[idx_pmn]
    immature_neu_cells <- pmn_cells[sub_pmn == "Immature"]
    mature_neu_cells   <- pmn_cells[sub_pmn %in% c("Mature","Immature_Myeloid_Boundary")]
    # wbc_cells = all WBC-like (T+B+NK+Mono+Neu+Eos+Baso+DC + Residual_Unresolved)
    wbc_cells <- c(t_cells, b_cells, nk_cells, mono_cells, pmn_cells,
                   eosinophil_cells_v5, basophil_cells_v5, dc_apc_cells_v5,
                   unresolved_wbc_cells)
    v10_log$info(sprintf(
      "v5 Phase 2 early lineage: WBC=%d (T=%d B=%d NK=%d Mo=%d Neu=%d[mat=%d/imm=%d] Eo=%d Ba=%d DC=%d Residual=%d)",
      length(wbc_cells), length(t_cells), length(b_cells), length(nk_cells),
      length(mono_cells), length(pmn_cells), length(mature_neu_cells), length(immature_neu_cells),
      length(eosinophil_cells_v5), length(basophil_cells_v5), length(dc_apc_cells_v5),
      length(unresolved_wbc_cells)))
  }
  # ============================================================================

  cd4_score <- g_max(cfg$cd4_t, t_cells)
  cd8_score <- g_max(cfg$cd8_t, t_cells)
  cd4_thr <- adaptive_upper(cd4_score, min_floor = 0.05)
  cd8_thr <- adaptive_upper(cd8_score, min_floor = 0.05)

  cd4_dropout_floor <- cfg$cd4_dropout_floor %||% 0.01
  cd8_dropout_floor <- cfg$cd8_dropout_floor %||% 0.01
  cd4_t_cells <- t_cells[(cd4_score > cd4_dropout_floor) & (cd4_score > cd8_score)]
  cd8_t_cells <- t_cells[(cd8_score > cd8_dropout_floor) & (cd8_score >= cd4_score)]
  other_t_cells <- setdiff(t_cells, c(cd4_t_cells, cd8_t_cells))

  v10_log$info(sprintf(
    "[P3] CD4/CD8 split: CD4+=%d CD8+=%d Other(DN/γδ)=%d (floor=%.3f/%.3f; aMAD cd4_thr=%.4f cd8_thr=%.4f [audit only])",
    length(cd4_t_cells), length(cd8_t_cells), length(other_t_cells),
    cd4_dropout_floor, cd8_dropout_floor, cd4_thr, cd8_thr))
  
  treg_score <- g_mean(cfg$treg, cd4_t_cells)
  treg_thr <- adaptive_upper(treg_score, min_floor = 0.1)
  treg_cells <- cd4_t_cells[treg_score > treg_thr]
  
  tex_score <- g_mean(cfg$tex, cd8_t_cells)
  tex_thr <- adaptive_upper(tex_score, min_floor = 0.1)
  tex_cells <- cd8_t_cells[tex_score > tex_thr]
  
  pmn_mdsc_score <- g_mean(cfg$pmn_mdsc, pmn_cells)
  pmn_mdsc_thr <- adaptive_upper(pmn_mdsc_score, min_floor = 0.1)
  pmn_mdsc_cells <- pmn_cells[pmn_mdsc_score > pmn_mdsc_thr]

  # ======================================================================
  # DLD-Activated Neutrophil-like overlay (Phase A — audit only)
  # docs/archive/improvement/DLD_activated_neutrophil_like_cells.md §5
  # Oracle recommendation: 4 separate axes scored independently via
  # adaptive_upper(); composite rule ≥2/4 axes above aMAD threshold.
  # This does NOT affect InferCNV references or rare-cell classification.
  # ======================================================================
  dld_neu_inflam_markers   <- cfg$dld_neu_inflam   %||% c("CXCL8", "IL1B", "NFKBIA", "TNFAIP3")
  dld_neu_stress_markers   <- cfg$dld_neu_stress   %||% c("FOS", "JUN", "DUSP1", "IER3")
  dld_neu_degranu_markers  <- cfg$dld_neu_degranu  %||% c("MMP9", "LTF", "LCN2", "MPO", "ELANE")
  dld_neu_adhesion_markers <- cfg$dld_neu_adhesion %||% c("ITGAM", "ITGB2")

  if (length(pmn_cells) > 0) {
    dld_neu_n_mads    <- amad$dld_neu_n_mads    %||% amad$default_n_mads %||% 3
    dld_neu_min_floor <- amad$dld_neu_min_floor %||% amad$min_floor      %||% 0.05

    dld_neu_inflam_score   <- g_mean(dld_neu_inflam_markers,   pmn_cells)
    dld_neu_stress_score   <- g_mean(dld_neu_stress_markers,   pmn_cells)
    dld_neu_degranu_score  <- g_mean(dld_neu_degranu_markers,  pmn_cells)
    dld_neu_adhesion_score <- g_mean(dld_neu_adhesion_markers, pmn_cells)

    dld_neu_inflam_thr   <- adaptive_upper(dld_neu_inflam_score,   n_mads = dld_neu_n_mads, min_floor = dld_neu_min_floor)
    dld_neu_stress_thr   <- adaptive_upper(dld_neu_stress_score,   n_mads = dld_neu_n_mads, min_floor = dld_neu_min_floor)
    dld_neu_degranu_thr  <- adaptive_upper(dld_neu_degranu_score,  n_mads = dld_neu_n_mads, min_floor = dld_neu_min_floor)
    dld_neu_adhesion_thr <- adaptive_upper(dld_neu_adhesion_score, n_mads = dld_neu_n_mads, min_floor = dld_neu_min_floor)

    dld_axis_flags <- (
      (dld_neu_inflam_score   > dld_neu_inflam_thr)  +
      (dld_neu_stress_score   > dld_neu_stress_thr)  +
      (dld_neu_degranu_score  > dld_neu_degranu_thr) +
      (dld_neu_adhesion_score > dld_neu_adhesion_thr)
    )
    dld_neu_min_axes        <- as.integer(cfg$dld_neu_min_axes %||% 2L)
    dld_activated_neu_cells <- pmn_cells[dld_axis_flags >= dld_neu_min_axes]
    dld_activated_pmn_mdsc_overlap_cells <- intersect(dld_activated_neu_cells, pmn_mdsc_cells)

    v10_log$info(sprintf(
      "DLD_Activated_Neutrophil_like (Phase A audit): n=%d / %d neutrophil-like (%.1f%%) | PMN-MDSC overlap=%d | thr=[inflam=%.3f stress=%.3f degranu=%.3f adhesion=%.3f] min_axes=%d",
      length(dld_activated_neu_cells), length(pmn_cells),
      100 * length(dld_activated_neu_cells) / max(length(pmn_cells), 1L),
      length(dld_activated_pmn_mdsc_overlap_cells),
      dld_neu_inflam_thr, dld_neu_stress_thr, dld_neu_degranu_thr, dld_neu_adhesion_thr,
      dld_neu_min_axes
    ))
  } else {
    dld_activated_neu_cells              <- character(0)
    dld_activated_pmn_mdsc_overlap_cells <- character(0)
    dld_neu_inflam_thr <- dld_neu_stress_thr <- dld_neu_degranu_thr <- dld_neu_adhesion_thr <- 0
    dld_neu_min_axes   <- 2L
  }

  m_mdsc_pos <- g_max(cfg$m_mdsc, mono_cells)
  m_mdsc_neg <- g_max(cfg$m_mdsc_negative_hla, mono_cells)
  m_mdsc_pos_thr <- adaptive_upper(m_mdsc_pos, min_floor = 0.05)
  m_mdsc_neg_thr <- adaptive_lower(m_mdsc_neg, max_ceiling = 0.05)
  m_mdsc_cells <- mono_cells[(m_mdsc_pos > m_mdsc_pos_thr) & (m_mdsc_neg <= m_mdsc_neg_thr)]

  # --- Monocyte subtypes (Classical / Intermediate / Non-classical) & DC ---
  # Fix A: use the full multi-gene panels already defined above instead of CD14
  # alone. CD14 suffers 70-95% dropout on microwell platforms, causing near-
  # complete Classical Monocyte collapse when used as the sole gate. S100A8,
  # S100A9, and VCAN are expressed at high rates in classical monocytes and act
  # as robust dropout-resistant fallback markers. cd14_score is retained only
  # to anchor the DC exclusion gate (DCs are CD14-low by definition).
  cd14_score      <- g_max("CD14", mono_cells)          # DC gate anchor only
  cd14_thr        <- adaptive_upper(cd14_score, min_floor = 0.05)

  classical_score <- g_max(classical_mono_markers, mono_cells)   # CD14+S100A8+S100A9+VCAN+CCR2
  nonclas_score   <- g_max(nonclassical_mono_markers, mono_cells) # FCGR3A+CX3CR1+MS4A7+LYPD2
  hla_score       <- g_max(c("HLA-DRA", "HLA-DRB1"), mono_cells)

  classical_thr   <- adaptive_upper(classical_score, min_floor = 0.05)
  nonclas_thr     <- adaptive_upper(nonclas_score,   min_floor = 0.05)
  hla_thr         <- adaptive_upper(hla_score,        min_floor = 0.05)

  classical_mono_cells    <- mono_cells[(classical_score > classical_thr) &
                                        (classical_score >= nonclas_score)]
  nonclassical_mono_cells <- mono_cells[(nonclas_score > nonclas_thr) &
                                        (nonclas_score > classical_score)]
  intermediate_mono_cells <- setdiff(
    mono_cells[(classical_score > classical_thr) & (nonclas_score > nonclas_thr) &
               (hla_score > hla_thr)],
    c(classical_mono_cells, nonclassical_mono_cells)
  )

  # DC: 从单核参照池里抽出 CD14^low 且 DC 特异 marker 富集的细胞 (cDC1/cDC2/pDC 合并为总 DC 层级)
  dc_score <- g_max(dc_markers, mono_cells)
  dc_thr   <- adaptive_upper(dc_score, min_floor = 0.05)
  dc_cells <- mono_cells[(dc_score > dc_thr) & (cd14_score <= cd14_thr)]
  # 避免 DC 被 monocyte 亚型重复计数
  classical_mono_cells    <- setdiff(classical_mono_cells, dc_cells)
  intermediate_mono_cells <- setdiff(intermediate_mono_cells, dc_cells)
  nonclassical_mono_cells <- setdiff(nonclassical_mono_cells, dc_cells)

  # ======================================================================
  # docs/pan_leukocyte_strategy_v4.md §第二层: T 细胞功能状态层
  # 上文已算 Tex-term (cfg$tex). 以下为 CD8 效应功能对照 + Texstem/Tpex
  # + CD4 辅助 / 功能障碍 overlay (非互斥, 允许同细胞多重标签).
  # ======================================================================
  cd8_effector_score <- g_mean(cd8_effector_markers, cd8_t_cells)
  cd8_effector_thr   <- adaptive_upper(cd8_effector_score, min_floor = 0.1)
  cd8_effector_cells <- cd8_t_cells[cd8_effector_score > cd8_effector_thr]

  texstem_score <- g_max(texstem_markers, cd8_t_cells)
  texstem_thr   <- adaptive_upper(texstem_score, min_floor = 0.1)
  texstem_cells <- cd8_t_cells[texstem_score > texstem_thr]

  cd4_helper_score <- g_mean(cd4_helper_markers, cd4_t_cells)
  cd4_helper_thr   <- adaptive_upper(cd4_helper_score, min_floor = 0.1)
  cd4_helper_cells <- cd4_t_cells[cd4_helper_score > cd4_helper_thr]

  cd4_dys_score <- g_mean(cd4_dysfunc_markers, cd4_t_cells)
  cd4_dys_thr   <- adaptive_upper(cd4_dys_score, min_floor = 0.1)
  cd4_dys_cells <- cd4_t_cells[cd4_dys_score > cd4_dys_thr]

  # ======================================================================
  # docs/pan_leukocyte_strategy_v4.md §第三层: 免疫抑制生态层 (overlay)
  # PMN-MDSC / M-MDSC 已在上文. 以下新增 TAM-like / AP-low / Inflammatory
  # Myeloid / Treg 活化态 (Activated vs Resting).
  # ======================================================================
  # Fix B: two-stage TAM gate to reduce false positives from APOE/C1QA broad
  # baseline expression in normal peripheral blood monocytes.
  # Stage 1 (specificity gate): CD163 or MRC1 must show genuine M2 signal.
  #   Both are restricted to M2-polarised/tissue-macrophage states in blood;
  #   min_floor raised to 0.3 so the floor is biologically meaningful.
  # Stage 2 (confirmation gate): 4-gene mean must also exceed its floor (0.2).
  #   APOE and C1QA contribute as confirming evidence, not entry criteria.
  # Fix C: exclude dc_cells from the overlay to prevent TAM-DC double-counting.
  tam_spec_markers <- c("CD163", "MRC1")
  tam_spec_score   <- g_max(tam_spec_markers, mono_cells)
  tam_full_score   <- g_mean(tam_markers, mono_cells)
  tam_spec_thr     <- adaptive_upper(tam_spec_score, min_floor = 0.3)
  tam_full_thr     <- adaptive_upper(tam_full_score,  min_floor = 0.2)
  tam_cells        <- setdiff(
    mono_cells[(tam_spec_score > tam_spec_thr) & (tam_full_score > tam_full_thr)],
    dc_cells
  )

  ap_score       <- g_mean(ap_markers, mono_cells)
  ap_down_thr    <- adaptive_down_threshold(ap_score, n_mads = 1.5)
  ap_low_cells   <- mono_cells[ap_score < ap_down_thr]

  inflam_score <- g_mean(inflam_mye_markers, mono_cells)
  inflam_thr   <- adaptive_upper(inflam_score, min_floor = 0.1)
  inflam_cells <- mono_cells[inflam_score > inflam_thr]

  # Treg 活化态: LTB/IL7R 下调 => Activated; 其余保留在 Resting.
  # Partition (与 TAM-like 等 overlay 不同, Treg 内部必须互斥, 避免重复计数)。
  treg_act_score       <- g_mean(treg_activation_markers, treg_cells)
  treg_activated_thr   <- adaptive_down_threshold(treg_act_score, n_mads = 1.0)
  treg_activated_cells <- treg_cells[treg_act_score < treg_activated_thr]
  treg_resting_cells   <- setdiff(treg_cells, treg_activated_cells)

  # Unresolved Myeloid-like: subset of unresolved_wbc_cells with elevated myeloid
  # marker expression (adaptive upper MAD threshold within the unresolved pool).
  unresolved_myeloid_markers <- cfg$unresolved_myeloid %||%
    c("LYZ", "LST1", "FCN1", "S100A8", "S100A9", "MS4A7")
  if (length(unresolved_wbc_cells) > 0) {
    unresolved_mye_score <- g_mean(unresolved_myeloid_markers, unresolved_wbc_cells)
    unresolved_mye_thr   <- adaptive_upper(
      unresolved_mye_score,
      n_mads    = amad$default_n_mads %||% 4,
      min_floor = amad$min_floor %||% 0.05
    )
    unresolved_myeloid_cells <- unresolved_wbc_cells[unresolved_mye_score > unresolved_mye_thr]
  } else {
    unresolved_mye_thr       <- 0.05
    unresolved_myeloid_cells <- character(0)
  }

  # ======================================================================
  # docs/pan_leukocyte_strategy_v4.md §第四层: 免疫治疗相关靶点层
  # 按谱系输出 checkpoint / 抑制轴 / 髓系调节轴 的平均 log-norm 表达快照。
  # 结果落在独立 CSV, 不进 Population 计数表; 详见下文 CSV 导出块。
  # ======================================================================
  checkpoint_union <- unique(c(checkpoint_t_markers, checkpoint_treg_markers, checkpoint_mye_markers))

  Population <- c('Total WBC', 'T Cells (Total)',
                  'CD4+ T Cells', 'CD4+ Helper-like', 'CD4+ Dysfunctional',
                  'CD8+ T Cells', 'Tex (Exhausted)', 'Texstem/Tpex (CD8)',
                  'Other T Cells (DN/\u03b3\u03b4)',
                  'Treg (Suppressive)', 'Treg Activated', 'Treg Resting',
                  'B Cells', 'NK Cells',
                  'Monocytes & Macrophages', 'Classical Monocyte', 'Intermediate Monocyte', 'Non-classical Monocyte',
                  'TAM-like', 'Antigen-Presentation-Low', 'Inflammatory Myeloid',
                  'Dendritic Cells (DC)', 'M-MDSC',
                  'Neutrophils', 'Immature Neutrophil-like', 'PMN-MDSC',
                  'DLD-Activated Neutrophil-like',
                  'Unresolved WBC-like', 'Unresolved Myeloid-like')
  Count <- c(length(wbc_cells), length(t_cells),
             length(cd4_t_cells), length(cd4_helper_cells), length(cd4_dys_cells),
             length(cd8_t_cells), length(tex_cells), length(texstem_cells),
             length(other_t_cells),
             length(treg_cells), length(treg_activated_cells), length(treg_resting_cells),
             length(b_cells), length(nk_cells),
             length(mono_cells), length(classical_mono_cells), length(intermediate_mono_cells), length(nonclassical_mono_cells),
             length(tam_cells), length(ap_low_cells), length(inflam_cells),
             length(dc_cells), length(m_mdsc_cells),
             length(pmn_cells), length(immature_neu_cells), length(pmn_mdsc_cells),
             length(dld_activated_neu_cells),
             length(unresolved_wbc_cells), length(unresolved_myeloid_cells))
  
  df <- data.frame(Population=Population, Count=Count, stringsAsFactors=FALSE)
  df$Fraction_of_WBC <- paste0(sprintf("%.2f", df$Count / length(wbc_cells) * 100), "%")

  # Option B.3 + B.5 + B.6 cross-link: read R/08's IFN+ / Innate+ / Ref-Leuko
  # counts from Verified_Rare_Cells_R.csv and surface them as rows in
  # Pan_Leuko_Metrics. IFN+/Innate+ are inflammation markers; Ref-Leuko is a
  # PanLeuko classifier-confirmed leukocyte caught by the residual Numbat
  # artifact veto. All three are excluded from CTC counts.
  vr_path_optb <- file.path(sample_dir, "processed", paste0(sid, "_Verified_Rare_Cells_R.csv"))
  ifn_artifact_n_optb <- 0L
  innate_artifact_n_optb <- 0L
  refleuko_n_optb <- 0L
  if (file.exists(vr_path_optb)) {
    vr_df_optb <- tryCatch(read.csv(vr_path_optb, stringsAsFactors = FALSE),
                            error = function(e) NULL)
    if (!is.null(vr_df_optb) && "Final_Subtype" %in% colnames(vr_df_optb)) {
      ifn_artifact_n_optb <- sum(vr_df_optb$Final_Subtype == "Inflammatory Monocyte / IFN+ (Non-CTC)",
                                  na.rm = TRUE)
      innate_artifact_n_optb <- sum(vr_df_optb$Final_Subtype == "Inflammatory Monocyte / Innate+ (Non-CTC)",
                                     na.rm = TRUE)
      refleuko_n_optb <- sum(vr_df_optb$Final_Subtype == "Reference-Confirmed Leukocyte (Numbat Artifact)",
                              na.rm = TRUE)
    }
  }
  df <- rbind(df, data.frame(
    Population      = "Inflammatory Monocyte / IFN+ (excluded from rare cell)",
    Count           = ifn_artifact_n_optb,
    Fraction_of_WBC = sprintf("%.2f%%", 100 * ifn_artifact_n_optb / max(length(wbc_cells), 1L)),
    stringsAsFactors = FALSE
  ))
  df <- rbind(df, data.frame(
    Population      = "Inflammatory Monocyte / Innate+ (excluded from rare cell)",
    Count           = innate_artifact_n_optb,
    Fraction_of_WBC = sprintf("%.2f%%", 100 * innate_artifact_n_optb / max(length(wbc_cells), 1L)),
    stringsAsFactors = FALSE
  ))
  df <- rbind(df, data.frame(
    Population      = "Reference-Confirmed Leukocyte (excluded from rare cell)",
    Count           = refleuko_n_optb,
    Fraction_of_WBC = sprintf("%.2f%%", 100 * refleuko_n_optb / max(length(wbc_cells), 1L)),
    stringsAsFactors = FALSE
  ))

  df$Fraction_in_Lineage <- "-"
  if (length(t_cells) > 0) df$Fraction_in_Lineage[df$Population %in% c('CD4+ T Cells', 'CD8+ T Cells', 'Other T Cells (DN/\u03b3\u03b4)')] <- sprintf("T\u7ec6\u80de\u5185\u5360%.2f%%", df$Count[df$Population %in% c('CD4+ T Cells', 'CD8+ T Cells', 'Other T Cells (DN/\u03b3\u03b4)')] / length(t_cells) * 100)
  if (length(cd4_t_cells) > 0) df$Fraction_in_Lineage[df$Population == 'Treg (Suppressive)'] <- sprintf("CD4\u5185\u5360%.2f%%", length(treg_cells) / length(cd4_t_cells) * 100)
  if (length(cd8_t_cells) > 0) df$Fraction_in_Lineage[df$Population == 'Tex (Exhausted)'] <- sprintf("CD8\u5185\u5360%.2f%%", length(tex_cells) / length(cd8_t_cells) * 100)
  if (length(pmn_cells) > 0) df$Fraction_in_Lineage[df$Population == 'PMN-MDSC'] <- sprintf("\u4e2d\u6027\u7c92\u7ec6\u80de\u5185\u5360%.2f%%", length(pmn_mdsc_cells) / length(pmn_cells) * 100)
  if (length(pmn_cells) > 0) df$Fraction_in_Lineage[df$Population == 'Immature Neutrophil-like'] <- sprintf("\u4e2d\u6027\u7c92\u7ec6\u80de\u5185\u5360%.2f%%", length(immature_neu_cells) / length(pmn_cells) * 100)
  if (length(pmn_cells) > 0) df$Fraction_in_Lineage[df$Population == 'DLD-Activated Neutrophil-like'] <- sprintf("\u4e2d\u6027\u7c92\u7ec6\u80de\u5185\u5360%.2f%%\uff08overlay\uff09", length(dld_activated_neu_cells) / length(pmn_cells) * 100)
  if (length(mono_cells) > 0) df$Fraction_in_Lineage[df$Population == 'M-MDSC'] <- sprintf("\u5355\u6838\u5185\u5360%.2f%%", length(m_mdsc_cells) / length(mono_cells) * 100)
  # Option B.3 + B.5: IFN+ and Innate+ inflammatory monocytes originally
  # classified as monocyte. Lineage internal fraction uses total mono pool
  # (Ref_Monocyte + the reclassified-out cells) as denominator.
  total_mono_inc_inflam <- length(mono_cells) + ifn_artifact_n_optb + innate_artifact_n_optb
  if (total_mono_inc_inflam > 0 && ifn_artifact_n_optb > 0) {
    df$Fraction_in_Lineage[df$Population == 'Inflammatory Monocyte / IFN+ (excluded from rare cell)'] <- sprintf(
      "\u5355\u6838\u6c60\u5185\u5360%.2f%% (\u4ece\u7a00\u6709\u7ec6\u80de\u91cd\u5206\u7c7b)",
      100 * ifn_artifact_n_optb / total_mono_inc_inflam)
  }
  if (total_mono_inc_inflam > 0 && innate_artifact_n_optb > 0) {
    df$Fraction_in_Lineage[df$Population == 'Inflammatory Monocyte / Innate+ (excluded from rare cell)'] <- sprintf(
      "\u5355\u6838\u6c60\u5185\u5360%.2f%% (\u4ece\u7a00\u6709\u7ec6\u80de\u91cd\u5206\u7c7b)",
      100 * innate_artifact_n_optb / total_mono_inc_inflam)
  }
  if (length(mono_cells) > 0) {
    mono_sub_idx <- df$Population %in% c('Classical Monocyte', 'Intermediate Monocyte',
                                         'Non-classical Monocyte', 'Dendritic Cells (DC)')
    df$Fraction_in_Lineage[mono_sub_idx] <- sprintf(
      "\u5355\u6838\u6c60\u5185\u5360%.2f%%",
      df$Count[mono_sub_idx] / length(mono_cells) * 100
    )
  }
  # docs/pan_leukocyte_strategy_v4.md §第二/三层新增亚群的谱系内占比
  if (length(cd4_t_cells) > 0) {
    cd4_sub_idx <- df$Population %in% c('CD4+ Helper-like', 'CD4+ Dysfunctional')
    df$Fraction_in_Lineage[cd4_sub_idx] <- sprintf("CD4\u5185\u5360%.2f%%",
      df$Count[cd4_sub_idx] / length(cd4_t_cells) * 100)
  }
  if (length(cd8_t_cells) > 0) {
    df$Fraction_in_Lineage[df$Population == 'Texstem/Tpex (CD8)'] <- sprintf("CD8\u5185\u5360%.2f%%",
      length(texstem_cells) / length(cd8_t_cells) * 100)
  }
  if (length(treg_cells) > 0) {
    treg_sub_idx <- df$Population %in% c('Treg Activated', 'Treg Resting')
    df$Fraction_in_Lineage[treg_sub_idx] <- sprintf("Treg\u5185\u5360%.2f%%",
      df$Count[treg_sub_idx] / length(treg_cells) * 100)
  }
  if (length(mono_cells) > 0) {
    mye_overlay_idx <- df$Population %in% c('TAM-like', 'Antigen-Presentation-Low', 'Inflammatory Myeloid')
    df$Fraction_in_Lineage[mye_overlay_idx] <- sprintf("\u5355\u6838\u5185\u5360%.2f%%\uff08\u53e0\u52a0\uff09",
      df$Count[mye_overlay_idx] / length(mono_cells) * 100)
  }
  if (length(unresolved_wbc_cells) > 0)
    df$Fraction_in_Lineage[df$Population == 'Unresolved Myeloid-like'] <- sprintf(
      "\u672a\u89e3\u6790WBC\u5185\u5360%.2f%%", length(unresolved_myeloid_cells) / length(unresolved_wbc_cells) * 100
    )
  
  # Absolute_Count_Proxy column removed (commit 47e8dd1+): clinician feedback
  # said the metric was confusing relative to Count. capture_eff and
  # input_estimated are still recorded in the audit jsonl below for downstream
  # longitudinal-tracker analyses that need cross-batch normalization.


  # One row per sample per patient; append/replace by Sample_ID for reproducible re-runs.
  p_id <- if(!is.null(dataset_cfg$patient_id)) dataset_cfg$patient_id else "UNKNOWN_PATIENT"
  t_days <- if(!is.null(dataset_cfg$timepoint_days)) as.numeric(dataset_cfg$timepoint_days) else 0
  
  # Extract explicit metrics
  get_frac <- function(pop) {
      if (pop %in% df$Population) {
          str_val <- df$Fraction_of_WBC[df$Population == pop]
          return(as.numeric(gsub("%", "", str_val)))
      }
      return(0)
  }
  
  cd4_c <- sum(df$Count[df$Population == 'CD4+ T Cells'])
  cd8_c <- sum(df$Count[df$Population == 'CD8+ T Cells'])
  cd4_cd8_ratio <- if (cd8_c > 0) cd4_c / cd8_c else 0
  
  new_row <- data.frame(
      Patient_ID = p_id,
      Sample_ID = sid,
      Timepoint_Days = t_days,
      Date = format(Sys.Date(), "%Y-%m-%d"),
      Treg_Fraction = get_frac('Treg (Suppressive)'),
      Tex_Fraction = get_frac('Tex (Exhausted)'),
      PMN_MDSC_Fraction = get_frac('PMN-MDSC'),
      M_MDSC_Fraction = get_frac('M-MDSC'),
      CD4_CD8_Ratio = cd4_cd8_ratio,
      T_Cell_Fraction = get_frac('T Cells (Total)'),
      B_Cell_Fraction = get_frac('B Cells'),
      NK_Cell_Fraction = get_frac('NK Cells'),
      Mono_Mac_Fraction = get_frac('Monocytes & Macrophages'),
      Classical_Mono_Fraction = get_frac('Classical Monocyte'),
      Intermediate_Mono_Fraction = get_frac('Intermediate Monocyte'),
      NonClassical_Mono_Fraction = get_frac('Non-classical Monocyte'),
      DC_Fraction = get_frac('Dendritic Cells (DC)'),
      Neutrophil_Fraction = get_frac('Neutrophils'),
      # docs/pan_leukocyte_strategy_v4.md §第二/三层新增 — 纵向监控
      CD4_Helper_Fraction        = get_frac('CD4+ Helper-like'),
      CD4_Dysfunctional_Fraction = get_frac('CD4+ Dysfunctional'),
      Texstem_Fraction           = get_frac('Texstem/Tpex (CD8)'),
      Treg_Activated_Fraction    = get_frac('Treg Activated'),
      Treg_Resting_Fraction      = get_frac('Treg Resting'),
      TAM_Like_Fraction          = get_frac('TAM-like'),
      AP_Low_Fraction            = get_frac('Antigen-Presentation-Low'),
      Inflammatory_Myeloid_Fraction = get_frac('Inflammatory Myeloid'),
      # docs/archive/improvement/DLD_activated_neutrophil_like_cells.md §5 (Phase A audit)
      DLD_Activated_Neu_Fraction           = get_frac('DLD-Activated Neutrophil-like'),
      DLD_Activated_PMN_MDSC_Overlap_N     = length(dld_activated_pmn_mdsc_overlap_cells),
      Unresolved_WBC_Fraction              = get_frac('Unresolved WBC-like'),
      Unresolved_Myeloid_Fraction          = get_frac('Unresolved Myeloid-like')
  )

  metrics_dir <- file.path(sample_dir, "clinical_metrics")
  reports_dir <- file.path(sample_dir, "reports")
  pan_leuko_appendix_pdf <- NA_character_
  integrated_report_pdf_path <- NA_character_
  integrated_report_model_path <- NA_character_
  dir.create(metrics_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(reports_dir, showWarnings = FALSE, recursive = TRUE)
  tracker_file <- file.path(metrics_dir, sprintf("%s_longitudinal_immune_tracker.csv", p_id))

  # Tracker schema migration: doc v4 §第二/三层新列可能在旧 CSV 里缺失;
  # 这里做"双向并集"补齐, 避免因列差直接 rbind 失败。
  if (file.exists(tracker_file)) {
      tracker <- read.csv(tracker_file, stringsAsFactors=FALSE)
      tracker <- tracker[tracker$Sample_ID != sid, , drop = FALSE] # Remove stale run
      # Guard: if tracker previously contained ONLY this sid, filter returns a
      # 0-row df. Subsequent `tracker[[col]] <- NA` throws "replacement has 1
      # row, data has 0" because NA is a length-1 scalar vs nrow(df)=0.
      # Fall back to the empty-tracker path so schema migration works from
      # new_row's columns.
      if (nrow(tracker) == 0) {
          tracker <- new_row
      } else {
          missing_in_old <- setdiff(names(new_row), names(tracker))
          for (col in missing_in_old) tracker[[col]] <- NA
          extra_in_old <- setdiff(names(tracker), names(new_row))
          for (col in extra_in_old) new_row[[col]] <- NA
          tracker <- rbind(tracker[, names(new_row), drop = FALSE], new_row)
      }
  } else {
      tracker <- new_row
  }
  tracker <- tracker[order(tracker$Timepoint_Days), ]
  write.csv(tracker, tracker_file, row.names=FALSE)
  v10_log$info(sprintf("Appended immune metrics to longitudinal tracker: %s", tracker_file))
  
  # Trajectory plots need ≥2 registry rows (otherwise axes are degenerate).
  if (nrow(tracker) > 1) {
      v10_log$info("Multiple timepoints detected! Triggering Temporal Trajectory PDF Generation...")
      suppressPackageStartupMessages({ library(ggplot2); library(gridExtra) })
      
      # Suppressive Plot
      long_suppress <- data.frame(
        Timepoint_Days = rep(tracker$Timepoint_Days, 4),
        Metric = rep(c("Treg\u5206\u6570", "Tex\u5206\u6570", "PMN-MDSC\u5206\u6570", "M-MDSC\u5206\u6570"), each=nrow(tracker)),
        Percentage = c(tracker$Treg_Fraction, tracker$Tex_Fraction, tracker$PMN_MDSC_Fraction, tracker$M_MDSC_Fraction)
      )
      
      p_sup <- ggplot(long_suppress, aes(x=Timepoint_Days, y=Percentage, color=Metric, group=Metric)) +
          geom_line(linewidth=1.2) + geom_point(size=3) +
          theme_minimal() + labs(title="\u514d\u75ab\u6291\u5236\u5fae\u73af\u5883\u7eb5\u5411\u8f68\u8ff9", y="\u5360\u603bWBC\u767e\u5206\u6bd4\uff08%\uff09", x="\u8ddd\u57fa\u7ebf\u5929\u6570") +
          theme(legend.position="bottom")
          
      # Macro-Lineages Plot
      long_macro <- data.frame(
        Timepoint_Days = rep(tracker$Timepoint_Days, 4),
        Metric = rep(c("B\u7ec6\u80de\u5206\u6570", "NK\u7ec6\u80de\u5206\u6570", "\u5355\u6838\u5206\u6570", "\u4e2d\u6027\u7c92\u5206\u6570"), each=nrow(tracker)),
        Percentage = c(tracker$B_Cell_Fraction, tracker$NK_Cell_Fraction, tracker$Mono_Mac_Fraction, tracker$Neutrophil_Fraction)
      )
      
      p_mac <- ggplot(long_macro, aes(x=Timepoint_Days, y=Percentage, color=Metric, group=Metric)) +
          geom_line(linewidth=1.2, linetype="twodash") + geom_point(size=3) +
          theme_minimal() + labs(title="\u5b8f\u89c2\u7ec6\u80de\u7ec4\u6210\u7eb5\u5411\u8f68\u8ff9", y="\u5360\u603bWBC\u767e\u5206\u6bd4\uff08%\uff09", x="\u8ddd\u57fa\u7ebf\u5929\u6570") +
          theme(legend.position="bottom")
          
      p2 <- ggplot(tracker, aes(x=Timepoint_Days, y=CD4_CD8_Ratio)) +
          geom_line(color="#191970", linewidth=1.2) + geom_point(size=3, color="blue") +
          theme_minimal() + labs(title="\u5168\u8eabCD4/CD8\u6bd4\u503c\u7eb5\u5411\u53d8\u5316", y="\u6bd4\u503c", x="\u8ddd\u57fa\u7ebf\u5929\u6570")
          
      pdf_out <- file.path(reports_dir, sprintf("%s_Temporal_Immune_Trajectory.pdf", p_id))
      pdf(pdf_out, width=12, height=12)
      suppressWarnings(print(grid.arrange(p_mac, p_sup, p2, ncol=1)))
      dev.off()
      v10_log$info(sprintf("Temporal Immune Trajectory saved: %s", pdf_out))
  } else {
      v10_log$info("Insufficient timepoints for Trajectory Graph Generation (Requires >1).")
  }
  
  v10_log$info("Clinical Diagnostics Output:")
  
   for (i in seq_len(nrow(df))) {
       v10_log$info(sprintf("  - %-20s : %5d cells | %s | %s", df$Population[i], df$Count[i], df$Fraction_of_WBC[i], df$Fraction_in_Lineage[i]))
   }

   pct_im_neu_wbc <- if (length(wbc_cells) > 0) length(immature_neu_cells) / length(wbc_cells) * 100 else 0
   if (pct_im_neu_wbc > 2) {
     v10_log$warning(sprintf(
       "[Immature Neu \u9ad8\u8d1f\u8377] pct_immature_neu_of_wbc=%.2f%% (n=%d/%d) \u8d85\u51fa 2%% \u9884\u8b66\u7ebf\u3002\u53ef\u80fd\u539f\u56e0\uff1a(1) \u80bf\u7624\u5206\u6ccc G-CSF \u9a71\u52a8\u7d27\u6025\u7c92\u7ec6\u80de\u751f\u6210\uff08SCLC\u3001\u80ba\u764c\u3001\u5927\u80a0\u764c\u7b49\uff09\uff1b(2) \u611f\u67d3/\u7cfb\u7edf\u6027\u708e\u75c7\uff1b(3) \u9aa8\u9ad3\u5165\u8840\u3002\u5efa\u8bae\u7ed3\u5408 i_ne_total \u4e0e i_sclc_p_total \u7efc\u5408\u5224\u65ad\uff0c\u975e\u5355\u4e00\u8bc1\u636e\u3002",
       pct_im_neu_wbc, length(immature_neu_cells), length(wbc_cells)
     ))
   }

   dir.create(metrics_dir, showWarnings = FALSE)
  csv_out_static <- file.path(metrics_dir, sprintf("%s_%s_Pan_Leuko_Metrics_R.csv", p_id, sid))
  write.csv(df, csv_out_static, row.names=FALSE)
  v10_log$info(sprintf("Metrics exported to %s", csv_out_static))

  # ======================================================================
  # docs/pan_leukocyte_strategy_v4.md §第四层: 免疫治疗相关靶点层
  # 按谱系 (lineage / overlay) 输出 checkpoint / 抑制轴 / 髓系调节轴 的
  # 平均 log-norm 表达快照, 供纵向监控耐药与治疗反应。
  # ======================================================================
  compartments <- list(
    "T_Cells_Total"              = t_cells,
    "CD4_Total"                  = cd4_t_cells,
    "CD4_Helper_like"            = cd4_helper_cells,
    "CD4_Dysfunctional"          = cd4_dys_cells,
    "CD8_Total"                  = cd8_t_cells,
    "Tex"                        = tex_cells,
    "Texstem_Tpex"               = texstem_cells,
    "CD8_Effector"               = cd8_effector_cells,
    "Treg_Total"                 = treg_cells,
    "Treg_Activated"             = treg_activated_cells,
    "Treg_Resting"               = treg_resting_cells,
    "B_Cells"                    = b_cells,
    "NK_Cells"                   = nk_cells,
    "Monocytes_Total"            = mono_cells,
    "Classical_Monocyte"         = classical_mono_cells,
    "Intermediate_Monocyte"      = intermediate_mono_cells,
    "NonClassical_Monocyte"      = nonclassical_mono_cells,
    "TAM_like"                   = tam_cells,
    "AP_Low"                     = ap_low_cells,
    "Inflammatory_Myeloid"       = inflam_cells,
    "DC"                         = dc_cells,
    "M_MDSC"                     = m_mdsc_cells,
    "Neutrophils"                    = pmn_cells,
    "Immature_Neutrophil_like"       = immature_neu_cells,
    "PMN_MDSC"                       = pmn_mdsc_cells,
    "DLD_Activated_Neutrophil_like"  = dld_activated_neu_cells
  )
  genes_avail <- intersect(checkpoint_union, rownames(layer_data))
  missing_check <- setdiff(checkpoint_union, genes_avail)
  if (length(missing_check) > 0) {
    v10_log$warning(sprintf("[Checkpoint surveillance] Genes absent from matrix (skipped in CSV): %s",
                            paste(missing_check, collapse = ", ")))
  }
  if (length(genes_avail) > 0) {
    check_rows <- list()
    for (comp_name in names(compartments)) {
      cells <- intersect(compartments[[comp_name]], colnames(layer_data))
      row <- list(Compartment = comp_name, N_Cells = length(cells))
      if (length(cells) == 0) {
        for (g in genes_avail) row[[g]] <- NA_real_
      } else if (length(cells) == 1) {
        sub <- as.matrix(layer_data[genes_avail, cells, drop = FALSE])
        for (g in genes_avail) row[[g]] <- round(as.numeric(sub[g, 1]), 4)
      } else {
        sub <- as.matrix(layer_data[genes_avail, cells, drop = FALSE])
        means <- rowMeans(sub)
        for (g in genes_avail) row[[g]] <- round(as.numeric(means[g]), 4)
      }
      check_rows[[length(check_rows) + 1]] <- as.data.frame(row, stringsAsFactors = FALSE)
    }
    check_df <- do.call(rbind, check_rows)
    check_df$Axis_Role <- vapply(as.character(check_df$Compartment), function(c) {
      if (grepl("^Treg", c)) "Treg_Suppressive_Axis"
      else if (grepl("^(Monocyte|Classical|Intermediate|NonClassical|TAM|AP_Low|Inflammatory|DC|M_MDSC|PMN|Neutro)", c)) "Myeloid_Regulatory_Axis"
      else if (grepl("^(CD4|CD8|Tex|Texstem|T_Cells|B_Cells|NK)", c)) "T_Checkpoint_Axis"
      else "Other"
    }, character(1))
    check_csv <- file.path(metrics_dir, sprintf("%s_%s_Checkpoint_Surveillance.csv", p_id, sid))
    write.csv(check_df, check_csv, row.names = FALSE)
    v10_log$info(sprintf("Checkpoint surveillance exported to %s (%d genes × %d compartments)",
                          check_csv, length(genes_avail), length(compartments)))
  } else {
    v10_log$warning("[Checkpoint surveillance] No configured checkpoint genes present in matrix; CSV skipped.")
  }

  write_strategy_audit(sid, "M09_PanLeuko", "pan_leuko_metrics", list(
    total_wbc = length(wbc_cells),
    capture_efficiency = round(capture_eff, 4),
    input_estimated = input_est,
    cd4_t = length(cd4_t_cells),
    cd8_t = length(cd8_t_cells),
    other_t = length(other_t_cells),
    treg = length(treg_cells),
    tex = length(tex_cells),
    classical_mono = length(classical_mono_cells),
    intermediate_mono = length(intermediate_mono_cells),
    nonclassical_mono = length(nonclassical_mono_cells),
    dc_cells = length(dc_cells),
    neutrophils = length(pmn_cells),
    mature_neutrophils = length(mature_neu_cells),
    immature_neutrophil_like = length(immature_neu_cells),
    m_mdsc = length(m_mdsc_cells),
    pmn_mdsc = length(pmn_mdsc_cells),
    # docs/archive/improvement/DLD_activated_neutrophil_like_cells.md §5 (Phase A audit)
    dld_activated_neutrophil_like        = length(dld_activated_neu_cells),
    dld_activated_pmn_mdsc_overlap       = length(dld_activated_pmn_mdsc_overlap_cells),
    # docs §第二/三层新增类 (overlay + partition)
    cd8_effector        = length(cd8_effector_cells),
    texstem             = length(texstem_cells),
    cd4_helper          = length(cd4_helper_cells),
    cd4_dysfunctional   = length(cd4_dys_cells),
    treg_activated      = length(treg_activated_cells),
    treg_resting        = length(treg_resting_cells),
    tam_like            = length(tam_cells),
    ap_low              = length(ap_low_cells),
    inflammatory_myeloid = length(inflam_cells),
    # aMAD 动态阈值快照
    cd4_thr = round(cd4_thr, 4),
    cd8_thr = round(cd8_thr, 4),
    treg_thr = round(treg_thr, 4),
    tex_thr = round(tex_thr, 4),
    pmn_mdsc_thr = round(pmn_mdsc_thr, 4),
    im_neu_pan_leuko_thr = round(im_neu_thr, 4),
    m_mdsc_pos_thr = round(m_mdsc_pos_thr, 4),
    m_mdsc_neg_thr = round(m_mdsc_neg_thr, 4),
    mono_cd14_thr        = round(cd14_thr, 4),
    mono_classical_thr   = round(classical_thr, 4),
    mono_nonclas_thr     = round(nonclas_thr, 4),
    dc_thr               = round(dc_thr, 4),
    cd8_effector_thr      = round(cd8_effector_thr, 4),
    texstem_thr           = round(texstem_thr, 4),
    cd4_helper_thr        = round(cd4_helper_thr, 4),
    cd4_dys_thr           = round(cd4_dys_thr, 4),
    tam_spec_thr          = round(tam_spec_thr, 4),
    tam_full_thr          = round(tam_full_thr, 4),
    ap_down_thr           = round(ap_down_thr, 4),
    inflam_thr            = round(inflam_thr, 4),
    treg_activated_thr    = round(treg_activated_thr, 4),
    dld_neu_inflam_thr    = round(dld_neu_inflam_thr, 4),
    dld_neu_stress_thr    = round(dld_neu_stress_thr, 4),
    dld_neu_degranu_thr   = round(dld_neu_degranu_thr, 4),
    dld_neu_adhesion_thr  = round(dld_neu_adhesion_thr, 4),
    dld_neu_min_axes      = dld_neu_min_axes,
    # unresolved WBC-like audit
    unresolved_wbc        = length(unresolved_wbc_cells),
    unresolved_myeloid    = length(unresolved_myeloid_cells),
    wbc_hema_floor        = round(wbc_hema_floor, 4),
    unresolved_mye_thr    = round(unresolved_mye_thr, 4),
    # docs §第四层: checkpoint 矩阵几何尺寸
    checkpoint_genes_resolved = length(genes_avail),
    checkpoint_genes_missing  = length(missing_check),
    checkpoint_compartments   = length(compartments)
  ))
  
  v10_log$info("Generating static cross-sectional immune strata report PDF...")
  suppressPackageStartupMessages({ library(ggplot2); library(gridExtra); library(patchwork) })

  # SKILL Rule 14: within a single report, every table/figure must share one
  # canonical ordering and drop zero-count categories (row + legend + slice).
  # df itself is preserved for CSV/metrics/tracker/audit; df_vis is the
  # report-only view that removes 0-count rows before pie/bar/table rendering.
  canonical_order <- df$Population
  df_vis <- df[df$Count > 0, , drop = FALSE]
  if (nrow(df_vis) > 0) {
    df_vis$Population <- factor(df_vis$Population, levels = canonical_order)
    df_vis <- df_vis[order(df_vis$Population), , drop = FALSE]
    df_vis$Population <- droplevels(df_vis$Population)
  }

  # Chinese display name mapping — internal Population keys remain English for
  # CSV / tracker / matching logic; Pop_CN is used only in report figures/tables.
  zh_pop_map <- c(
    'Total WBC'                              = '\u5168\u90e8WBC',
    'T Cells (Total)'                        = 'T\u7ec6\u80de\uff08\u603b\u8ba1\uff09',
    'CD4+ T Cells'                           = 'CD4+ T\u7ec6\u80de',
    'CD4+ Helper-like'                       = 'CD4+\u8f85\u52a9\u6837T\u7ec6\u80de',
    'CD4+ Dysfunctional'                     = 'CD4+\u529f\u80fd\u969c\u788dT\u7ec6\u80de',
    'CD8+ T Cells'                           = 'CD8+ T\u7ec6\u80de',
    'Tex (Exhausted)'                        = 'Tex\uff08\u8017\u7aed\uff09',
    'Texstem/Tpex (CD8)'                     = 'Texstem/Tpex\uff08CD8\uff09',
    'Other T Cells (DN/\u03b3\u03b4)'        = '\u5176\u4ed6T\u7ec6\u80de\uff08DN/\u03b3\u03b4\uff09',
    'Treg (Suppressive)'                     = 'Treg\uff08\u6291\u5236\u6027\uff09',
    'Treg Activated'                         = 'Treg\u6d3b\u5316\u6001',
    'Treg Resting'                           = 'Treg\u9759\u606f\u6001',
    'B Cells'                                = 'B\u7ec6\u80de',
    'NK Cells'                               = 'NK\u7ec6\u80de',
    'Monocytes & Macrophages'                = '\u5355\u6838\u7ec6\u80de\uff06\u5de8\u566c\u7ec6\u80de',
    'Classical Monocyte'                     = '\u7ecf\u5178\u5355\u6838\u7ec6\u80de',
    'Intermediate Monocyte'                  = '\u4e2d\u95f4\u578b\u5355\u6838\u7ec6\u80de',
    'Non-classical Monocyte'                 = '\u975e\u7ecf\u5178\u5355\u6838\u7ec6\u80de',
    'TAM-like'                               = 'TAM\u6837\u7ec6\u80de',
    'Antigen-Presentation-Low'               = '\u4f4e\u6297\u539f\u63d0\u5448\u5355\u6838\u7ec6\u80de',
    'Inflammatory Myeloid'                   = '\u708e\u6027\u9ab8\u7cfb\u7ec6\u80de',
    'Dendritic Cells (DC)'                   = '\u6811\u7a81\u72b6\u7ec6\u80de\uff08DC\uff09',
    'M-MDSC'                                 = 'M-MDSC',
    'Neutrophils'                            = '\u4e2d\u6027\u7c92\u7ec6\u80de',
    'Immature Neutrophil-like'               = '\u672a\u6210\u719f\u4e2d\u6027\u7c92\u6837\u7ec6\u80de',
    'PMN-MDSC'                               = 'PMN-MDSC',
    'DLD-Activated Neutrophil-like'          = 'DLD\u82af\u7247\u6fc0\u6d3b\u4e2d\u6027\u7c92\u6837\u7ec6\u80de',
    'Unresolved WBC-like'                    = '\u672a\u89e3\u6790WBC\u6837\u7ec6\u80de',
    'Unresolved Myeloid-like'                = '\u672a\u89e3\u6790\u9ad3\u7cfb\u6837\u7ec6\u80de',
    'Inflammatory Monocyte / IFN+ (excluded from rare cell)' = '\u708e\u75c7\u6027\u5355\u6838 / IFN+ (\u975e CTC, \u4ece\u7a00\u6709\u7ec6\u80de\u6392\u9664)'
  )
  zh_pop <- function(x) {
    x <- as.character(x)
    ifelse(x %in% names(zh_pop_map), zh_pop_map[x], x)
  }
  if (nrow(df_vis) > 0) {
    df_vis$Pop_CN <- zh_pop(as.character(df_vis$Population))
  } else {
    df_vis$Pop_CN <- character(0)
  }
  dropped_zero <- setdiff(canonical_order, as.character(df_vis$Population))
  if (length(dropped_zero) > 0) {
    v10_log$info(sprintf("Zero-count categories dropped from this report: %s",
                         paste(dropped_zero, collapse = ", ")))
  }

  pie_pool <- c("T Cells (Total)", "B Cells", "NK Cells", "Monocytes & Macrophages", "Neutrophils")
  bar_pool <- c("Treg (Suppressive)", "Tex (Exhausted)", "PMN-MDSC", "M-MDSC")
  df_pie <- df_vis[as.character(df_vis$Population) %in% pie_pool, ]
  df_bar <- df_vis[as.character(df_vis$Population) %in% bar_pool, ]

  if (nrow(df_vis) > 0) {
      pct_num <- function(x) as.numeric(gsub("%", "", x))
      format_pct <- function(x) sprintf("%.1f%%", x)
      display_pop <- function(x) zh_pop(as.character(x))
      wrap_pop <- function(x, width = 26) vapply(strwrap(display_pop(x), width = width, simplify = FALSE),
                                                 paste, collapse = "\n", FUN.VALUE = character(1))
      # Chinese font setup: use wqy-microhei (WenQuanYi Micro Hei) bundled with
      # the sysfonts package — always available, no network required.
      suppressPackageStartupMessages({ library(showtext); library(sysfonts) })
      zh_family <- "wqy-microhei"
      zh_font_loaded <- TRUE
      showtext_auto(enable = TRUE)

      plot_empty <- function(label) {
        ggplot() + theme_void(base_size = 12, base_family = zh_family) +
          annotate("text", x = 0.5, y = 0.5, size = 4, fontface = "italic", color = "#6B7280", label = label)
      }
      report_theme <- theme_minimal(base_size = 11, base_family = zh_family) +
        theme(
          plot.title = element_text(face = "bold", size = 14, color = "#111827", margin = margin(b = 8)),
          plot.subtitle = element_text(size = 9.5, color = "#4B5563", margin = margin(b = 8)),
          axis.title = element_text(size = 9, color = "#374151"),
          axis.text = element_text(size = 9, color = "#374151"),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          legend.position = "bottom",
          legend.title = element_blank(),
          plot.margin = margin(8, 12, 8, 12)
        )

      df_vis$Fraction_pct <- pct_num(df_vis$Fraction_of_WBC)
      df_vis$Layer <- dplyr::case_when(
        as.character(df_vis$Population) %in% c("Total WBC", "T Cells (Total)", "B Cells", "NK Cells",
                                               "Monocytes & Macrophages", "Neutrophils") ~ "\u7ec6\u80de\u7ec4\u6210",
        as.character(df_vis$Population) == "DLD-Activated Neutrophil-like" ~ "\u9ab8\u7cfb/\u514d\u75ab\u6291\u5236",
        as.character(df_vis$Population) == "Inflammatory Monocyte / IFN+ (excluded from rare cell)" ~ "\u708e\u75c7\u6027\u5355\u6838 / IFN+ (\u975e CTC)",
        as.character(df_vis$Population) %in% c("CD4+ T Cells", "CD4+ Helper-like", "CD4+ Dysfunctional",
                                               "CD8+ T Cells", "Tex (Exhausted)", "Texstem/Tpex (CD8)",
                                               "Other T Cells (DN/\u03b3\u03b4)", "Treg (Suppressive)",
                                               "Treg Activated", "Treg Resting") ~ "T\u7ec6\u80de\u72b6\u6001",
        TRUE ~ "\u9ab8\u7cfb/\u514d\u75ab\u6291\u5236"
      )

      macro_palette <- c(
        "T\u7ec6\u80de\uff08\u603b\u8ba1\uff09" = "#2563EB",
        "B\u7ec6\u80de" = "#059669",
        "NK\u7ec6\u80de" = "#7C3AED",
        "\u5355\u6838\u7ec6\u80de\uff06\u5de8\u566c\u7ec6\u80de" = "#D97706",
        "\u4e2d\u6027\u7c92\u7ec6\u80de" = "#DC2626"
      )
      p_macro <- if (nrow(df_pie) > 0) {
        df_macro <- df_pie
        df_macro$Fraction_pct <- pct_num(df_macro$Fraction_of_WBC)
        df_macro$Pop_CN <- zh_pop(as.character(df_macro$Population))
        ggplot(df_macro, aes(x = reorder(Pop_CN, Fraction_pct), y = Fraction_pct, fill = Pop_CN)) +
          geom_col(width = 0.68, color = "white", linewidth = 0.3) +
          geom_text(aes(label = sprintf("%s | n=%s", format_pct(Fraction_pct), Count)),
                    hjust = -0.05, size = 3.1, color = "#111827") +
          coord_flip(clip = "off") +
          scale_fill_manual(values = macro_palette, drop = FALSE) +
          scale_y_continuous(limits = c(0, max(df_macro$Fraction_pct) * 1.22), expand = expansion(mult = c(0, 0.02))) +
          labs(title = "\u514d\u75ab\u7ec6\u80de\u7ec4\u6210", subtitle = "\u5360\u6355\u83b7WBC\u7684\u6bd4\u4f8b", x = NULL, y = "\u5360WBC\u767e\u5206\u6bd4\uff08%\uff09") +
          report_theme + theme(legend.position = "none")
      } else {
        plot_empty(sprintf("\u8be5\u6837\u672c\u65e0\u975e\u96f6\u8ba1\u6570\u7684\u5b8f\u89c2\u8c31\u7cfb\uff08%s\uff09", sid))
      }

      t_state_pool <- c("CD4+ T Cells", "CD4+ Helper-like", "CD4+ Dysfunctional",
                        "CD8+ T Cells", "Tex (Exhausted)", "Texstem/Tpex (CD8)",
                        "Other T Cells (DN/\u03b3\u03b4)", "Treg (Suppressive)")
      df_tstate <- df_vis[as.character(df_vis$Population) %in% t_state_pool, , drop = FALSE]
      p_tstate <- if (nrow(df_tstate) > 0) {
        df_tstate$Population_Label <- wrap_pop(df_tstate$Population, 22)
        ggplot(df_tstate, aes(x = reorder(Population_Label, Fraction_pct), y = Fraction_pct, fill = Layer)) +
          geom_col(width = 0.68, color = "white", linewidth = 0.3) +
          geom_text(aes(label = sprintf("%s", Count)), hjust = -0.08, size = 3, color = "#111827") +
          coord_flip(clip = "off") +
          scale_y_continuous(limits = c(0, max(df_tstate$Fraction_pct) * 1.25), expand = expansion(mult = c(0, 0.02))) +
          scale_fill_manual(values = c("\u7ec6\u80de\u7ec4\u6210" = "#2563EB", "T\u7ec6\u80de\u72b6\u6001" = "#7C3AED",
                                       "\u9ab8\u7cfb/\u514d\u75ab\u6291\u5236" = "#D97706"), drop = FALSE) +
          labs(title = "T\u7ec6\u80de\u529f\u80fd\u72b6\u6001", subtitle = "\u67f1\u72b6\u6807\u7b7e\u4e3a\u7ec6\u80de\u6570\u91cf", x = NULL, y = "\u5360WBC\u767e\u5206\u6bd4\uff08%\uff09") +
          report_theme + theme(legend.position = "none")
      } else {
        plot_empty("\u65e0\u975e\u96f6\u8ba1\u6570\u7684T\u7ec6\u80de\u72b6\u6001")
      }

      p_bar <- if (nrow(df_bar) > 0) {
          df_bar$Fraction_pct <- pct_num(df_bar$Fraction_of_WBC)
          df_bar$Pop_CN <- zh_pop(as.character(df_bar$Population))
          ggplot(df_bar, aes(x = reorder(Pop_CN, Fraction_pct), y = Fraction_pct)) +
              geom_col(width = 0.64, fill = "#B91C1C", color = "white", linewidth = 0.3) +
              geom_text(aes(label = sprintf("%s | n=%s", format_pct(Fraction_pct), Count)),
                        hjust = -0.05, size = 3.1, color = "#111827") +
              coord_flip(clip = "off") +
              scale_y_continuous(limits = c(0, max(df_bar$Fraction_pct) * 1.25), expand = expansion(mult = c(0, 0.02))) +
              labs(title = "\u514d\u75ab\u6291\u5236\u8282\u70b9", subtitle = "\u4ec5\u663e\u793a\u975e\u96f6\u8ba1\u6570\u7c7b\u522b", y = "\u5360WBC\u767e\u5206\u6bd4\uff08%\uff09", x = NULL) +
              report_theme
      } else {
          plot_empty("\u65e0\u975e\u96f6\u8ba1\u6570\u7684\u514d\u75ab\u6291\u5236\u7ec6\u80de\u7fa4")
      }

      key_rows <- data.frame(
        Metric = c("\u6355\u83b7WBC\u6570", "T\u7ec6\u80de", "NK\u7ec6\u80de", "\u5355\u6838\u7ec6\u80de", "CD4/CD8\u6bd4\u503c", "Treg/CD4", "Tex/CD8", "\u4f4e\u6297\u539f\u63d0\u5448\u5355\u6838"),
        Value = c(
          format(length(wbc_cells), big.mark = ","),
          sprintf("%s (%s)", format(length(t_cells), big.mark = ","), format_pct(get_frac("T Cells (Total)"))),
          sprintf("%s (%s)", format(length(nk_cells), big.mark = ","), format_pct(get_frac("NK Cells"))),
          sprintf("%s (%s)", format(length(mono_cells), big.mark = ","), format_pct(get_frac("Monocytes & Macrophages"))),
          sprintf("%.2f", cd4_cd8_ratio),
          if (length(cd4_t_cells) > 0) sprintf("%s", df$Fraction_in_Lineage[df$Population == "Treg (Suppressive)"]) else "-",
          if (length(cd8_t_cells) > 0) sprintf("%s", df$Fraction_in_Lineage[df$Population == "Tex (Exhausted)"]) else "-",
          if (length(mono_cells) > 0) sprintf("%s", df$Fraction_in_Lineage[df$Population == "Antigen-Presentation-Low"]) else "-"
        ),
        stringsAsFactors = FALSE
      )
      tt_key <- ttheme_minimal(
        base_size = 10,
        core = list(fg_params = list(col = "#111827"), bg_params = list(fill = c("#F9FAFB", "#FFFFFF"), col = "#E5E7EB")),
        colhead = list(fg_params = list(fontface = "bold", col = "#111827"), bg_params = list(fill = "#E5E7EB", col = "#E5E7EB"))
      )
      p_key <- wrap_elements(tableGrob(key_rows, theme = tt_key, rows = NULL))

      table_df <- df_vis[, c("Layer", "Pop_CN", "Count", "Fraction_of_WBC", "Fraction_in_Lineage")]
      names(table_df) <- c("\u5c42\u6b21", "\u7ec6\u80de\u7fa4", "\u6570\u91cf", "\u5360WBC%", "\u8c31\u7cfb\u5185\u5360\u6bd4")
      tt <- ttheme_minimal(
        base_size = 8.2,
        core = list(
          fg_params = list(col = "#111827"),
          bg_params = list(fill = rep(c("#FFFFFF", "#F9FAFB"), length.out = nrow(table_df)), col = "#E5E7EB")
        ),
        colhead = list(
          fg_params = list(fontface = "bold", col = "#111827"),
          bg_params = list(fill = "#E5E7EB", col = "#E5E7EB")
        )
      )
      p_table <- tableGrob(table_df, theme = tt, rows = NULL)

      prov_line_appendix <- tryCatch(
        provenance_oneline_text(sid, if (exists("dataset_cfg")) dataset_cfg else NULL),
        error = function(e) NULL)
      p_header <- ggplot() + theme_void(base_family = zh_family) +
        annotate("text", x = 0, y = 0.80, hjust = 0, label = "\u5168\u767d\u7ec6\u80de\u514d\u75ab\u5c42\u6b21\u5206\u6790\uff08Pan-leukocyte Immune Strata\uff09",
                 size = 7.0, fontface = "bold", color = "#111827", family = zh_family) +
        annotate("text", x = 0, y = 0.46, hjust = 0,
                 label = sprintf("%s | %s | \u6355\u83b7WBC\u6570 n=%s | \u6355\u83b7\u6548\u7387\u8fd1\u4f3c\u503c %.1f%%",
                                 sid, p_id, format(length(wbc_cells), big.mark = ","), capture_eff * 100),
                 size = 3.6, color = "#4B5563", family = zh_family) +
        annotate("text", x = 0, y = 0.14, hjust = 0,
                 label = prov_line_appendix %||% "\u6837\u672c\u4fe1\u606f: \u672a\u8bb0\u5f55",
                 size = 3.3, color = "#1a3a5c", family = zh_family) +
        xlim(0, 1) + ylim(0, 1)

      p_checkpoint <- NULL
      if (exists("check_df") && exists("genes_avail") && length(genes_avail) > 0 && nrow(check_df) > 0) {
        check_plot_df <- check_df[check_df$N_Cells > 0, , drop = FALSE]
        if (nrow(check_plot_df) > 0) {
          check_plot_df <- check_plot_df[check_plot_df$Compartment %in%
            c("T_Cells_Total", "CD4_Total", "CD8_Total", "Tex", "Treg_Total", "NK_Cells",
              "Monocytes_Total", "TAM_like", "AP_Low", "Inflammatory_Myeloid", "DC", "M_MDSC", "Neutrophils", "PMN_MDSC"), , drop = FALSE]
          check_long <- do.call(rbind, lapply(genes_avail, function(g) {
            data.frame(
              Compartment = check_plot_df$Compartment,
              N_Cells = check_plot_df$N_Cells,
              Gene = g,
              Mean_Expression = as.numeric(check_plot_df[[g]]),
              stringsAsFactors = FALSE
            )
          }))
          check_long <- check_long[is.finite(check_long$Mean_Expression), , drop = FALSE]
          if (nrow(check_long) > 0) {
            check_long$Compartment_Label <- gsub("_", " ", check_long$Compartment)
            p_checkpoint <- ggplot(check_long, aes(x = Gene, y = reorder(Compartment_Label, N_Cells), fill = Mean_Expression)) +
              geom_tile(color = "white", linewidth = 0.35) +
              scale_fill_gradient(low = "#F3F4F6", high = "#7F1D1D", na.value = "#F9FAFB") +
              labs(title = "\u514d\u75ab\u68c0\u67e5\u70b9\u76d1\u63a7\u5feb\u7167",
                   subtitle = "\u975e\u96f6\u7ec6\u80de\u7fa4\u7684\u5e73\u5747log\u6807\u51c6\u5316\u8868\u8fbe\u91cf",
                   x = NULL, y = NULL, fill = "\u5747\u503c") +
              report_theme +
              theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
          }
        }
      }

      disease_status <- "Patient"
      manu <- "Unknown"
      for (s in config$samples) {
          if(s$id == sid) {
              if(grepl("Healthy|Control", s$disease, ignore.case=TRUE)) disease_status <- "Control"
              if(s$platform == "microwell") manu <- "Xingeyuan"
              else if(s$platform == "droplet") manu <- "Dapu"
          }
      }

      timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
      pdf_out_static <- file.path(reports_dir, sprintf("pan_leuko_technical_appendix_%s_%s_%s_%s.pdf", disease_status, manu, p_id, timestamp))
      pan_leuko_appendix_pdf <- pdf_out_static
      # cairo_pdf renders Unicode / CJK characters correctly; requires cairo device
      # (standard on Linux/macOS). If fonts render as rectangles, install Noto CJK:
      #   sudo apt install fonts-noto-cjk  &&  fc-cache -fv
      cairo_pdf(pdf_out_static, width=13.5, height=8.2, onefile=TRUE)
      suppressWarnings(print(
        p_header / (p_key | p_macro) / (p_tstate | p_bar) +
          plot_layout(heights = c(0.55, 1.15, 1.25), widths = c(0.42, 0.58))
      ))
      grid::grid.newpage()
      grid::grid.draw(p_table)
      if (!is.null(p_checkpoint)) {
        suppressWarnings(print(p_checkpoint))
      }
      dev.off()
      if (zh_font_loaded) showtext_auto(enable = FALSE)
      v10_log$info(sprintf("Pan-Leuko technical appendix generated: %s", pdf_out_static))
  } else {
      v10_log$warning("All Pan-Leuko populations are zero for this sample; cross-sectional PDF skipped.")
  }

  # ============================================================================
  # v5 Phase 2 — argmax classification + CBC alignment (docs/pan_leuko_strategy_v5.md §8)
  # 5 步骤主流程 (§2.3): safety net → non-WBC 排除 → Neutrophil-first 优先级 →
  # strict path (Ref_*) → expanded path (UCell argmax + strict-ref 锚定阈值).
  # 输出 3 个新 CSV (CBC alignment / Lineage / Residual decomposition).
  # 不改 v4 Pan_Leuko_Metrics_R.csv、不改 PDF、不动 R/03 (rare-cell 完全隔离).
  # ============================================================================
  v5_p2_enabled <- isTRUE(config$pan_leuko_v5_phase2_enabled %||% TRUE)
  if (v5_p2_enabled) {
    v10_log$info("v5 Phase 2: argmax classification (audit-only, side-by-side with v4)")
    all_cells <- colnames(sobj)
    n_all <- length(all_cells)

    # --- §3.1 表中 13 个谱系 Identity axes (v4 已存在的复用名称) ---
    # 主 argmax 包含 9 个 (Plasma_cell 视为 B 子型, DC_APC 由 3 子型最大值 collapse,
    # Neutrophil 已由 §3.2.4 优先级处理, 不参与主 argmax)
    get_axis <- function(name) {
      if (name %in% colnames(smeta)) smeta[all_cells, name]
      else rep(0, n_all)
    }
    ax_T     <- get_axis("Identity_T_cell")
    ax_B     <- get_axis("Identity_B_cell")
    ax_NK    <- get_axis("Identity_NK_cell")
    ax_Plas  <- get_axis("Identity_Plasma_Cell")     # 复用 v4 名称
    ax_CMono <- get_axis("Identity_Classical_Mono")
    ax_NMono <- get_axis("Identity_NonClassical_Mono")
    ax_cDC1  <- get_axis("Identity_DC_cDC1")
    ax_cDC2  <- get_axis("Identity_DC_cDC2")
    ax_pDC   <- get_axis("Identity_DC_pDC")
    ax_Eos   <- get_axis("Identity_Eosinophil")
    ax_Baso  <- get_axis("Identity_Basophil")
    ax_NMat  <- get_axis("Identity_Neutrophil_Mature")
    ax_NImm  <- get_axis("Identity_Immature_Neu")    # 复用 v4 名称
    ax_Epi   <- get_axis("Identity_Epithelial")
    ax_Hema  <- get_axis("Identity_Hema_Imprint")
    ax_Art   <- get_axis("Identity_Artifact")
    ax_Str   <- get_axis("Identity_Stromal_CAF")
    ax_Endo  <- get_axis("Identity_Endothelial")
    ax_Ery   <- get_axis("Identity_Erythroid")
    ax_Plt   <- get_axis("Identity_Platelet")
    ax_Dbl   <- if ("Doublet_Score" %in% colnames(smeta)) smeta[all_cells, "Doublet_Score"] else rep(0, n_all)
    ax_nFeat <- if ("nFeature_RNA"  %in% colnames(smeta)) smeta[all_cells, "nFeature_RNA"]  else rep(1000, n_all)

    # --- §3.2.4 Neutrophil-first 硬证据 (Tier 1 特异 OR 颗粒程序 sum ≥ 2) ---
    # Tier-1 list 经 RM260420-2 实证收紧 (commit 43c9385+):
    #   CSF3R: 68.7% in Ref_Mono (G-CSF 受体共表达, 不特异) — 移除
    #   S100A12: 69.5% in Ref_Mono > 17.9% in Ref_Neu (反向特异) — 移除
    # 保留 FCGR3B (0%/98.5%), CXCR2 (2.9%/71.5%), CEACAM3 (1.7%/7.9%) 三个真特异
    raw_layer <- GetAssayData(sobj, assay = "RNA", layer = "counts")
    has_count <- function(g) {
      if (g %in% rownames(raw_layer)) as.numeric(raw_layer[g, all_cells] > 0)
      else rep(0, n_all)
    }
    neu_tier1 <- (has_count("FCGR3B") + has_count("CXCR2") + has_count("CEACAM3")) > 0
    neu_granule_sum <- has_count("MPO") + has_count("ELANE") + has_count("PRTN3") +
                       has_count("AZU1") + has_count("CAMP") + has_count("DEFA4") +
                       has_count("CTSG") + has_count("LCN2") + has_count("LTF")
    neu_hard <- neu_tier1 | (neu_granule_sum >= 2)
    eos_tier1 <- (has_count("IL5RA") + has_count("SIGLEC8")) > 0
    # Eos 例外: 同时有 Tier 1 Eos marker 时让位 Eosinophil 优先 (§3.2.4 例外)
    neu_hard_final <- neu_hard & !eos_tier1

    # --- §3.2.1 安全网 ---
    sample_hema_floor <- max(0.05, median(ax_Hema[meta[[base_col]] %in% wbc_classes &
                                                   rownames(meta)[meta[[base_col]] %in% wbc_classes] %in% all_cells],
                                          na.rm = TRUE) -
                              2 * mad(ax_Hema[meta[[base_col]] %in% wbc_classes &
                                              rownames(meta)[meta[[base_col]] %in% wbc_classes] %in% all_cells],
                                      constant = 1.4826, na.rm = TRUE))
    if (!is.finite(sample_hema_floor)) sample_hema_floor <- 0.05
    pass_safety <- (ax_Art < ip) & (ax_Str < ip) & (ax_Endo < ip) &
                   (ax_Hema > sample_hema_floor) & (ax_Epi < ax_Hema) & (ax_Dbl < dbl_thr)

    # --- §3.2.1 非 WBC 排除 ---
    is_ery <- ax_Ery > 0.3 & ax_Hema < 0.3
    is_plt <- ax_Plt > 0.3 & ax_nFeat < 500
    is_epi <- (ax_Epi > ax_Hema) & (ax_Epi > 0.2)

    # --- §3.2.1 安全网 fallback 路径 (即使不通过安全网, Epi-dominant 也要标 send-to-rare) ---
    send_to_rare <- (ax_Epi > ax_Hema) & (ax_Epi > 0.2)

    # --- Anti-evidence penalty stack (与 R/03 v5 + Phase 2 early block 同源) ---
    # weights configurable via config$thresholds$lineage_anti_evidence
    ae_cfg_late <- config$thresholds$lineage_anti_evidence %||% list()
    nk_adj_late    <- pmax(0, pmin(1, ax_NK    - (ae_cfg_late$nk_penalty_from_nmono   %||% 0.60) * ax_NMono - (ae_cfg_late$nk_penalty_from_t      %||% 0.80) * ax_T))
    nmono_adj_late <- pmax(0, pmin(1, ax_NMono - (ae_cfg_late$nmono_penalty_from_nk   %||% 0.70) * ax_NK    - (ae_cfg_late$nmono_penalty_from_t   %||% 0.80) * ax_T))
    tcell_adj_late <- pmax(0, pmin(1, ax_T     + (ae_cfg_late$t_bonus_from_nk         %||% 0.30) * ax_NK    - (ae_cfg_late$t_penalty_from_nmono   %||% 0.80) * ax_NMono))

    # --- §3.2.1 主 argmax (9 axes); DC 子型取 max 合并 ---
    ax_DC <- pmax(ax_cDC1, ax_cDC2, ax_pDC, na.rm = TRUE)
    ax_mat <- cbind(T_cell = tcell_adj_late, B_cell = ax_B, NK_cell = nk_adj_late,
                    Plasma_cell = ax_Plas,
                    Classical_Mono = ax_CMono, NonClassical_Mono = nmono_adj_late,
                    DC_APC = ax_DC,
                    Eosinophil = ax_Eos, Basophil = ax_Baso)
    top1_axis  <- apply(ax_mat, 1, function(r) colnames(ax_mat)[which.max(r)])
    top1_score <- apply(ax_mat, 1, max, na.rm = TRUE)
    top2_score <- apply(ax_mat, 1, function(r) sort(r, decreasing = TRUE)[2])
    margin     <- top1_score - top2_score

    # --- strict-ref 低尾锚定阈值 (per axis) ---
    ref_pool_for_axis <- list(
      T_cell           = rownames(meta)[meta[[base_col]] == "Ref_T_Cell"],
      B_cell           = rownames(meta)[meta[[base_col]] == "Ref_B_Cell"],
      NK_cell          = rownames(meta)[meta[[base_col]] == "Ref_NK_Cell"],
      Plasma_cell      = rownames(meta)[meta[[base_col]] == "Ref_B_Cell"],
      Classical_Mono   = rownames(meta)[meta[[base_col]] == "Ref_Monocyte"],
      NonClassical_Mono = rownames(meta)[meta[[base_col]] == "Ref_Monocyte"],
      DC_APC           = rownames(meta)[meta[[base_col]] == "Ref_Monocyte"],
      Eosinophil       = character(0),  # 无 ref pool, 用 fallback 0.10
      Basophil         = character(0)
    )
    axis_col <- list(T_cell = ax_T, B_cell = ax_B, NK_cell = ax_NK, Plasma_cell = ax_Plas,
                     Classical_Mono = ax_CMono, NonClassical_Mono = ax_NMono,
                     DC_APC = ax_DC, Eosinophil = ax_Eos, Basophil = ax_Baso)
    entry_thr_per_axis <- list()
    min_ref_n <- 30L
    for (ax in names(ref_pool_for_axis)) {
      pool_cells <- intersect(ref_pool_for_axis[[ax]], all_cells)
      if (length(pool_cells) >= min_ref_n) {
        ref_vals <- axis_col[[ax]][match(pool_cells, all_cells)]
        entry_thr_per_axis[[ax]] <- as.numeric(quantile(ref_vals, 0.10, na.rm = TRUE))
      } else {
        entry_thr_per_axis[[ax]] <- 0.10
      }
    }
    cell_entry_thr <- vapply(top1_axis, function(a) entry_thr_per_axis[[a]], numeric(1))

    # --- §3.2.1 5 步骤主流程 ---
    Assigned_Lineage          <- rep("Not_WBC", n_all)
    Lineage_Subtype           <- rep(NA_character_, n_all)
    Lineage_Assignment_Source <- rep("Excluded_Pre_Gate", n_all)
    Lineage_Confidence        <- rep("Not_Evaluable", n_all)

    # Step 1: !pass_safety_net → Not_WBC
    # (默认值已经是 Not_WBC)
    # Step 2: 非 WBC Hema (red/platelet/epi)
    nonwbc_hema <- pass_safety & (is_ery | is_plt | is_epi)
    Assigned_Lineage[nonwbc_hema]          <- "Non_WBC_Hema"
    Lineage_Assignment_Source[nonwbc_hema] <- "NonWBC_Hema"
    Lineage_Confidence[nonwbc_hema]        <- "High"
    # Step 3: Neutrophil-first
    neu_assignable <- pass_safety & !nonwbc_hema & neu_hard_final
    Assigned_Lineage[neu_assignable]          <- "Neutrophil"
    Lineage_Assignment_Source[neu_assignable] <- "Neutrophil_Hierarchy_Gate"
    # Neutrophil subtype: Mature vs Immature vs Immature_Myeloid_Boundary (§3.2.3)
    # Immature_Myeloid_Boundary = granule_sum ≥ 2 AND mono signature (CD14/LYZ/FCN1)
    #                            AND NOT Tier-1 mature neu markers
    # 临床意义: GMP-like / promyelocyte / 紧急造血 / M-MDSC 候选 (§4.5)
    mono_sig <- (has_count("CD14") + has_count("LYZ") + has_count("FCN1")) > 0
    is_imm_myeloid_boundary <- (neu_granule_sum >= 2) & mono_sig & !neu_tier1
    neu_subtype <- ifelse(is_imm_myeloid_boundary, "Immature_Myeloid_Boundary",
                          ifelse(ax_NImm > ax_NMat, "Immature", "Mature"))
    Lineage_Subtype[neu_assignable] <- neu_subtype[neu_assignable]
    Lineage_Confidence[neu_assignable] <- "High"  # hard evidence pass
    # Step 4: Strict path (Ref_* labels)
    strict_map <- c(Ref_T_Cell = "T_cell", Ref_B_Cell = "B_cell",
                    Ref_NK_Cell = "NK_cell", Ref_Monocyte = "Monocyte_Macrophage",
                    Ref_Neutrophil = "Neutrophil")
    cell_strict_label <- meta[all_cells, base_col]
    has_strict <- pass_safety & !nonwbc_hema & !neu_assignable & cell_strict_label %in% names(strict_map)
    Assigned_Lineage[has_strict]          <- strict_map[cell_strict_label[has_strict]]
    Lineage_Assignment_Source[has_strict] <- "Ref_Label"
    Lineage_Confidence[has_strict]        <- "High"
    # Step 5: Expanded path (argmax)
    needs_expand <- pass_safety & !nonwbc_hema & !neu_assignable & !has_strict
    expand_passes <- needs_expand & (top1_score >= cell_entry_thr)
    # Plasma_cell 参与 9 轴主 argmax, 但映射到 B_cell main lineage 加 Subtype="Plasma"
    # 设计取舍: 1) 让 Plasma 与 B 在主竞争层公平比拼 (避免 MZB1/JCHAIN-only 的 plasmablast
    #          被 B argmax 抢走), 2) 但 CBC 五分类把 Plasma 归 Lymphocytes 大类下的 B 子项,
    #          所以 main lineage 仍是 B. (docs/improvement/pan_leuko_v5_known_caveats.md §4)
    is_plasma_top <- expand_passes & top1_axis == "Plasma_cell"
    # 把 DC_APC argmax → DC_APC main
    main_map <- c(T_cell = "T_cell", B_cell = "B_cell", NK_cell = "NK_cell",
                  Plasma_cell = "B_cell",
                  Classical_Mono = "Monocyte_Macrophage",
                  NonClassical_Mono = "Monocyte_Macrophage",
                  DC_APC = "DC_APC", Eosinophil = "Eosinophil", Basophil = "Basophil")
    Assigned_Lineage[expand_passes]          <- main_map[top1_axis[expand_passes]]
    Lineage_Assignment_Source[expand_passes] <- "GeneSet_Rescue"
    Lineage_Subtype[is_plasma_top]           <- "Plasma"
    # Confidence (High/Intermediate/Low) 用 strict-ref 池的中位数和 q25 来定档
    conf_levels <- rep("Low", sum(expand_passes))
    if (any(expand_passes)) {
      idx <- which(expand_passes)
      for (i in seq_along(idx)) {
        a <- top1_axis[idx[i]]
        pool_cells <- intersect(ref_pool_for_axis[[a]], all_cells)
        if (length(pool_cells) >= min_ref_n) {
          ref_vals <- axis_col[[a]][match(pool_cells, all_cells)]
          q50 <- quantile(ref_vals, 0.50, na.rm = TRUE)
          q25 <- quantile(ref_vals, 0.25, na.rm = TRUE)
          mg_thr <- as.numeric(quantile(margin[match(pool_cells, all_cells)], 0.10, na.rm = TRUE))
          if (top1_score[idx[i]] >= q50 && margin[idx[i]] >= mg_thr) conf_levels[i] <- "High"
          else if (top1_score[idx[i]] >= q25 && margin[idx[i]] >= mg_thr) conf_levels[i] <- "Intermediate"
        }
      }
    }
    Lineage_Confidence[expand_passes] <- conf_levels
    # Residual: needs_expand but expand failed
    residual_cells <- needs_expand & !expand_passes
    Assigned_Lineage[residual_cells]          <- "Residual_Unresolved"
    Lineage_Assignment_Source[residual_cells] <- "Not_Evaluable"
    Lineage_Confidence[residual_cells]        <- "Not_Evaluable"

    # --- §3.2.5 Residual decomposition ---
    residual_decomp_map <- c(T_cell = "Residual_T_like", B_cell = "Residual_B_like",
                             NK_cell = "Residual_NK_like", Plasma_cell = "Residual_B_like",
                             Classical_Mono = "Residual_Mono_like",
                             NonClassical_Mono = "Residual_Mono_like",
                             DC_APC = "Residual_DC_APC_like",
                             Eosinophil = "Residual_Granulocyte_like",
                             Basophil = "Residual_Granulocyte_like")
    Lineage_Subtype[residual_cells] <- residual_decomp_map[top1_axis[residual_cells]]
    # 添加 Neutrophil-residual: 没通过 hard evidence 但 Identity_Neutrophil_* 主导
    has_neu_id_dom <- residual_cells & (pmax(ax_NMat, ax_NImm) > top1_score)
    Lineage_Subtype[has_neu_id_dom] <- "Residual_Neutrophil_like"
    # 完全无 axis 主导
    all_low <- residual_cells & (top1_score < 0.05)
    Lineage_Subtype[all_low] <- "Residual_Hema_NOS"

    # --- §3.2.3 Subtype within main lineage (复用 v4 计算结果) ---
    # T cell subtypes (CD4/CD8/Treg/Other) - 复用 v4 cd4_t_cells / cd8_t_cells / treg_cells / other_t_cells
    v5_t_cells <- all_cells[Assigned_Lineage == "T_cell"]
    Lineage_Subtype[match(intersect(v5_t_cells, treg_cells), all_cells)] <- "Treg"
    cd4_no_treg <- setdiff(intersect(v5_t_cells, cd4_t_cells), treg_cells)
    Lineage_Subtype[match(cd4_no_treg, all_cells)] <- "CD4"
    Lineage_Subtype[match(intersect(v5_t_cells, cd8_t_cells), all_cells)] <- "CD8"
    Lineage_Subtype[match(intersect(v5_t_cells, other_t_cells), all_cells)] <- "Other_T"

    # B cell subtypes - Plasma (already set above for argmax route); 其他归 Naive_Memory
    v5_b_cells <- all_cells[Assigned_Lineage == "B_cell"]
    # 对 strict-path 进入 B 的细胞额外检测 Plasma markers
    b_strict <- v5_b_cells[is.na(Lineage_Subtype[match(v5_b_cells, all_cells)])]
    if (length(b_strict) > 0) {
      is_plasma_b <- (has_count("MZB1")[match(b_strict, all_cells)] +
                      has_count("JCHAIN")[match(b_strict, all_cells)] > 0) |
                     (has_count("IGHG1")[match(b_strict, all_cells)] +
                      has_count("IGHA1")[match(b_strict, all_cells)] +
                      has_count("IGHM")[match(b_strict, all_cells)] > 0)
      Lineage_Subtype[match(b_strict, all_cells)] <- ifelse(is_plasma_b, "Plasma", "Naive_Memory")
    }

    # Mono subtypes — v5 §3.2.3: UCell argmax on Identity_Classical_Mono vs
    # Identity_NonClassical_Mono within v5 expanded mono pool (NOT v4 cell lists).
    # Intermediate fallback: both high + HLA high (复用 v4 cd14_thr 不再适用,
    # 改用 §2.4.2.bis 实证驱动: 各轴 strict-ref 池 q25 作为阈值).
    v5_mono_cells <- all_cells[Assigned_Lineage == "Monocyte_Macrophage"]
    if (length(v5_mono_cells) > 0) {
      idx_mono <- match(v5_mono_cells, all_cells)
      cmono_s <- ax_CMono[idx_mono]
      nmono_s <- ax_NMono[idx_mono]
      hla_s   <- if (length(intersect(c("HLA-DRA","HLA-DRB1"), rownames(raw_layer))) > 0)
        as.numeric(Matrix::colMeans(raw_layer[intersect(c("HLA-DRA","HLA-DRB1"), rownames(raw_layer)),
                                              v5_mono_cells, drop=FALSE]))
      else rep(0, length(v5_mono_cells))
      # 锚到 strict Ref_Monocyte 池上的低尾分布 (q10) 作 entry 阈值
      ref_mono_v5 <- intersect(rownames(meta)[meta[[base_col]] == "Ref_Monocyte"], all_cells)
      if (length(ref_mono_v5) >= 30) {
        thr_cmono <- as.numeric(quantile(ax_CMono[match(ref_mono_v5, all_cells)], 0.10, na.rm = TRUE))
        thr_nmono <- as.numeric(quantile(ax_NMono[match(ref_mono_v5, all_cells)], 0.10, na.rm = TRUE))
      } else { thr_cmono <- 0.10; thr_nmono <- 0.10 }
      thr_hla   <- 0.5  # raw count mean threshold for HLA-DR (rough sanity)
      # argmax: Classical vs NonClassical, with Intermediate as overlap zone
      is_cmono <- cmono_s > thr_cmono & cmono_s >= nmono_s
      is_nmono <- nmono_s > thr_nmono & nmono_s > cmono_s
      is_inter <- cmono_s > thr_cmono & nmono_s > thr_nmono & hla_s > thr_hla & !is_cmono & !is_nmono
      sub_lab <- rep(NA_character_, length(v5_mono_cells))
      sub_lab[is_cmono] <- "Classical"
      sub_lab[is_nmono] <- "NonClassical"
      sub_lab[is_inter] <- "Intermediate"
      # 余下 (mono 池但两轴都低): 标 "Mono_NOS"
      sub_lab[is.na(sub_lab)] <- "Mono_NOS"
      Lineage_Subtype[idx_mono] <- sub_lab
    }

    # --- §4.5 中性粒成熟分期 (granulopoiesis stage) — canonical, ambient-robust ---
    # 绝对多基因共表达计数判据 (抗 dropout / ambient MPO/ELANE 噪声; 见 item K +
    # docs/improvement/todo/neutrophil_maturation_stage_production_spec_20260529.md).
    # 基底 = Assigned_Lineage=="Neutrophil" (与 Left_Shift_Index 同源)，**不**用作用域
    # 歧义的 pmn_cells/mature_neu_cells 变量；显示口径，不回流进 BM gate。
    stage_primary_genes   <- cfg$neu_stage_primary   %||% c("MPO","ELANE","PRTN3","AZU1","DEFA4","CTSG")
    stage_secondary_genes <- cfg$neu_stage_secondary %||% c("LTF","LCN2","CAMP","CEACAM8","MMP8")
    stage_mature_genes    <- cfg$neu_stage_mature    %||% c("FCGR3B","CXCR2","S100A12","SELL","FPR1")
    sum_has <- function(genes) {
      if (length(genes) == 0) return(rep(0, n_all))
      Reduce(`+`, lapply(genes, has_count))
    }
    primary_sum   <- sum_has(stage_primary_genes)
    secondary_sum <- sum_has(stage_secondary_genes)
    secretory_sum <- sum_has(stage_mature_genes)
    neu_idx_stage <- which(Assigned_Lineage == "Neutrophil")
    neu_stage <- rep(NA_character_, n_all)
    if (length(neu_idx_stage) > 0) {
      ps <- primary_sum[neu_idx_stage]; ss <- secondary_sum[neu_idx_stage]; ms <- secretory_sum[neu_idx_stage]
      neu_stage[neu_idx_stage] <- ifelse(
        ps >= 3, "Promyelocyte",
        ifelse(ss >= 2 & ps < 3, "Band_Metamyelocyte",
               ifelse(ms >= 2 & ps < 2, "Mature_Segmented", "Unclassified")))
    }
    n_neu_stage_total <- length(neu_idx_stage)
    n_stage_promyelo  <- sum(neu_stage == "Promyelocyte",       na.rm = TRUE)
    n_stage_band      <- sum(neu_stage == "Band_Metamyelocyte", na.rm = TRUE)
    n_stage_mature    <- sum(neu_stage == "Mature_Segmented",   na.rm = TRUE)
    n_stage_unclass   <- sum(neu_stage == "Unclassified",       na.rm = TRUE)
    # 真未成熟 = promyelo + band (ambient-robust 显示口径)
    neu_immature_frac_display <- (n_stage_promyelo + n_stage_band) / max(n_neu_stage_total, 1)
    # 评估门: 中性粒数 >= 阈值 AND 非 droplet 平台 (droplet 即使 Q6 芯片也丢中性粒,
    # HD 最高 ~292 会漏过纯 count gate, 故显式排除; 见 spec §2.4)。
    neu_mat_min <- config$thresholds$neu_maturation_min_cells %||% 200L
    is_droplet_platform <- grepl("达普|Dapu|dapu|droplet",
                                 paste(p_id, sid, dataset_cfg$platform %||% ""), ignore.case = TRUE)
    neu_maturation_evaluable <- (n_neu_stage_total >= neu_mat_min) && !is_droplet_platform

    # --- 主 lineage 计数 ---
    lin_levels <- c("T_cell","B_cell","NK_cell","Monocyte_Macrophage","Neutrophil",
                    "Eosinophil","Basophil","DC_APC",
                    "Residual_Unresolved","Non_WBC_Hema","Not_WBC")
    lin_counts <- table(factor(Assigned_Lineage, levels = lin_levels))

    # --- strict vs expanded 计数 ---
    cbc_strict_cat <- function(lin) sum(Assigned_Lineage == lin & Lineage_Assignment_Source == "Ref_Label")
    cbc_expanded_cat <- function(lin) sum(Assigned_Lineage == lin)
    # Plasma_cell 单独计 (B 池子型)
    n_plasma_strict <- sum(Assigned_Lineage == "B_cell" & Lineage_Subtype == "Plasma" &
                           Lineage_Assignment_Source == "Ref_Label")
    n_plasma_expanded <- sum(Assigned_Lineage == "B_cell" & Lineage_Subtype == "Plasma")

    # CBC 5 类聚合
    cbc_def <- list(
      Neutrophils = "Neutrophil",
      Lymphocytes = c("T_cell","B_cell","NK_cell"),  # Plasma 已在 B
      Monocytes   = "Monocyte_Macrophage",
      Eosinophils = "Eosinophil",
      Basophils   = "Basophil"
    )
    cbc_strict_n <- sapply(cbc_def, function(lins) sum(sapply(lins, cbc_strict_cat)))
    cbc_expand_n <- sapply(cbc_def, function(lins) sum(sapply(lins, cbc_expanded_cat)))
    cbc_total_strict <- sum(cbc_strict_n)
    cbc_total_expanded <- sum(cbc_expand_n)
    cbc_strict_pct <- if (cbc_total_strict > 0) 100 * cbc_strict_n / cbc_total_strict else rep(0, 5)
    cbc_expand_pct <- if (cbc_total_expanded > 0) 100 * cbc_expand_n / cbc_total_expanded else rep(0, 5)

    # Total_WBC_like (不含 Non_WBC_Hema / Not_WBC)
    total_wbc_like_v5 <- cbc_total_expanded + lin_counts[["DC_APC"]] + lin_counts[["Residual_Unresolved"]]
    residual_frac_v5  <- if (total_wbc_like_v5 > 0) lin_counts[["Residual_Unresolved"]] / total_wbc_like_v5 else 0
    lowconf_frac_v5   <- sum(Lineage_Assignment_Source == "GeneSet_Rescue" & Lineage_Confidence == "Low") /
                        max(cbc_total_expanded, 1)
    gap_mono <- cbc_expand_pct["Monocytes"] - cbc_strict_pct["Monocytes"]

    # --- §6.5 I 组 (v5 audit fields) ---
    mono_subtype_sum_v5 <- sum(Assigned_Lineage == "Monocyte_Macrophage" &
                                Lineage_Subtype %in% c("Classical","Intermediate","NonClassical"), na.rm = TRUE)
    mono_subtype_nos_v5 <- sum(Assigned_Lineage == "Monocyte_Macrophage" &
                                Lineage_Subtype %in% "Mono_NOS", na.rm = TRUE)
    mono_total_v5 <- as.integer(lin_counts[["Monocyte_Macrophage"]])
    # mono_subtype_fail: mono 池 ≥100 但能分子型的比例 < 25%
    mono_subtype_fail_v5 <- mono_total_v5 >= 100 &
                            mono_subtype_sum_v5 / max(mono_total_v5, 1) < 0.25
    dc_mono_ratio_v5 <- if (mono_total_v5 > 0) as.numeric(lin_counts[["DC_APC"]]) / mono_total_v5 else NA
    denom_invariant_v5 <- sum(lin_counts) == n_all  # 必为 TRUE: argmax 全分配
    geneset_rescue_frac <- sum(Lineage_Assignment_Source == "GeneSet_Rescue") /
                            max(sum(Lineage_Assignment_Source %in% c("Ref_Label","GeneSet_Rescue","Neutrophil_Hierarchy_Gate")), 1)
    # cohort detection: prefer explicit config field, fallback to patient_id prefix
    # (^HD_ or ^HD- to avoid matching "HDLstudy" etc.)
    is_hd_cohort_v5 <- if (!is.null(dataset_cfg$cohort)) {
      tolower(as.character(dataset_cfg$cohort)) %in% c("hd","healthy","control","healthy_donor")
    } else {
      grepl("^HD[_-]", p_id, ignore.case = TRUE)
    }

    # --- §4.2 / §4.3 L1 临床指标 (左移 / MDSC / 紧急造血) ---
    # Neutrophil subtype 计数 (含 Phase 2 §3.2.3 新增 Immature_Myeloid_Boundary)
    n_neu_mature_v5   <- sum(Assigned_Lineage == "Neutrophil" & Lineage_Subtype == "Mature", na.rm = TRUE)
    n_neu_immature_v5 <- sum(Assigned_Lineage == "Neutrophil" & Lineage_Subtype == "Immature", na.rm = TRUE)
    n_imm_myeloid_bd  <- sum(Assigned_Lineage == "Neutrophil" & Lineage_Subtype == "Immature_Myeloid_Boundary", na.rm = TRUE)
    # Left_Shift_Index = (Immature + Immature_Myeloid_Boundary) / Mature
    left_shift_index <- (n_neu_immature_v5 + n_imm_myeloid_bd) / max(n_neu_mature_v5, 1)
    # MDSC_Total_Burden = (PMN_MDSC + M_MDSC) / Total_WBC_like (复用 v4 计数)
    mdsc_total_burden <- (length(pmn_mdsc_cells) + length(m_mdsc_cells)) / max(total_wbc_like_v5, 1)
    # Emergency_Granulopoiesis_Score = composite (左移 + 增殖 + boundary)
    # 用 pmin(left_shift_index, 1) 归一化 (>1 的极端值 cap 到 1)
    cycling_neu_frac <- 0
    if (length(pmn_cells) > 0) {
      cycling_neu_frac <- sum(has_count("MKI67")[match(pmn_cells, all_cells)] +
                              has_count("TOP2A")[match(pmn_cells, all_cells)] > 0) / length(pmn_cells)
    }
    imm_myeloid_bd_frac <- n_imm_myeloid_bd / max(total_wbc_like_v5, 1)
    emergency_granulopoiesis_score <- mean(c(pmin(left_shift_index, 1.0),
                                              cycling_neu_frac,
                                              imm_myeloid_bd_frac), na.rm = TRUE)
    # 2 个新 alert + 1 个复合 flag
    left_shift_alert    <- left_shift_index > 0.20
    mdsc_burden_alert   <- mdsc_total_burden > 0.10
    emergency_granulo_flag <- left_shift_alert &
                              (any(c(mdsc_burden_alert,
                                     (length(mono_cells)/max(total_wbc_like_v5,1)) < 0.03 ||
                                     (length(mature_neu_cells)/max(length(pmn_cells),1)) < 0.30 ||
                                     (length(t_cells)/max(total_wbc_like_v5,1)) < 0.10)))

    # --- Write 3 new CSV outputs ---
    # 1. CBC alignment
    cbc_df <- data.frame(
      CBC_Category   = names(cbc_def),
      Strict_Count   = cbc_strict_n,
      Expanded_Count = cbc_expand_n,
      Strict_Pct     = sprintf("%.2f%%", cbc_strict_pct),
      Expanded_Pct   = sprintf("%.2f%%", cbc_expand_pct),
      Strict_to_Expanded_Gap_pp = sprintf("%+.2f", cbc_expand_pct - cbc_strict_pct),
      stringsAsFactors = FALSE
    )
    cbc_total_row <- data.frame(
      CBC_Category = "CBC_Total",
      Strict_Count = cbc_total_strict, Expanded_Count = cbc_total_expanded,
      Strict_Pct = "100.00%", Expanded_Pct = "100.00%", Strict_to_Expanded_Gap_pp = "—",
      stringsAsFactors = FALSE
    )
    cbc_out <- rbind(cbc_df, cbc_total_row)
    cbc_path <- file.path(metrics_dir, sprintf("%s_%s_CBC_Alignment_v5.csv", p_id, sid))
    write.csv(cbc_out, cbc_path, row.names = FALSE)

    # 2. Lineage assignment summary
    lin_df <- data.frame(
      Main_Lineage = lin_levels,
      Count_Strict = sapply(lin_levels, cbc_strict_cat),
      Count_Expanded = as.integer(lin_counts),
      Fraction_of_WBC_like = if (total_wbc_like_v5 > 0)
                                sprintf("%.2f%%", 100 * as.integer(lin_counts) / total_wbc_like_v5)
                              else rep("0.00%", length(lin_levels)),
      stringsAsFactors = FALSE
    )
    # Append B Plasma subrow
    if (n_plasma_expanded > 0) {
      lin_df <- rbind(lin_df, data.frame(
        Main_Lineage = "  └ Plasma (B subtype)",
        Count_Strict = n_plasma_strict, Count_Expanded = n_plasma_expanded,
        Fraction_of_WBC_like = sprintf("%.2f%%", 100 * n_plasma_expanded / max(total_wbc_like_v5, 1)),
        stringsAsFactors = FALSE
      ))
    }
    lin_path <- file.path(metrics_dir, sprintf("%s_%s_Lineage_Assignment_v5.csv", p_id, sid))
    write.csv(lin_df, lin_path, row.names = FALSE)

    # 3. Residual decomposition
    residual_subtypes <- c("Residual_T_like","Residual_B_like","Residual_NK_like",
                           "Residual_Mono_like","Residual_Neutrophil_like",
                           "Residual_DC_APC_like","Residual_Granulocyte_like",
                           "Residual_Hema_NOS")
    res_counts <- sapply(residual_subtypes, function(s) sum(Lineage_Subtype == s & Assigned_Lineage == "Residual_Unresolved", na.rm = TRUE))
    res_df <- data.frame(
      Residual_Subtype = residual_subtypes,
      Count = as.integer(res_counts),
      Fraction_of_Residual = if (lin_counts[["Residual_Unresolved"]] > 0)
                                sprintf("%.2f%%", 100 * res_counts / lin_counts[["Residual_Unresolved"]])
                              else rep("0.00%", length(residual_subtypes)),
      stringsAsFactors = FALSE
    )
    res_path <- file.path(metrics_dir, sprintf("%s_%s_Residual_Decomposition_v5.csv", p_id, sid))
    write.csv(res_df, res_path, row.names = FALSE)

    v10_log$info(sprintf(
      "v5 Phase 2 outputs: residual=%.1f%% | mono_subtype_fail=%s | dc/mono=%.3f | gap_mono=%+.1fpp | rescue_frac=%.1f%%",
      100 * residual_frac_v5, mono_subtype_fail_v5, dc_mono_ratio_v5, gap_mono, 100 * geneset_rescue_frac
    ))

    # --- §9.2 Phase 2 audit jsonl ---
    write_strategy_audit(sid, "M09_PanLeuko", "pan_leuko_v5_phase2_audit", list(
      # A. 候选宇宙与分母
      total_analyzed_cells           = n_all,
      total_wbc_like_v5              = as.integer(total_wbc_like_v5),
      cbc_total_strict_v5            = as.integer(cbc_total_strict),
      cbc_total_expanded_v5          = as.integer(cbc_total_expanded),
      residual_unresolved_total_v5   = as.integer(lin_counts[["Residual_Unresolved"]]),
      residual_unresolved_fraction_v5 = round(residual_frac_v5, 4),
      # B. CBC 5 类双口径
      cbc_neutrophils_strict_count   = as.integer(cbc_strict_n["Neutrophils"]),
      cbc_neutrophils_expanded_count = as.integer(cbc_expand_n["Neutrophils"]),
      cbc_neutrophils_strict_pct     = round(cbc_strict_pct["Neutrophils"], 2),
      cbc_neutrophils_expanded_pct   = round(cbc_expand_pct["Neutrophils"], 2),
      cbc_lymphocytes_strict_count   = as.integer(cbc_strict_n["Lymphocytes"]),
      cbc_lymphocytes_expanded_count = as.integer(cbc_expand_n["Lymphocytes"]),
      cbc_lymphocytes_strict_pct     = round(cbc_strict_pct["Lymphocytes"], 2),
      cbc_lymphocytes_expanded_pct   = round(cbc_expand_pct["Lymphocytes"], 2),
      cbc_monocytes_strict_count     = as.integer(cbc_strict_n["Monocytes"]),
      cbc_monocytes_expanded_count   = as.integer(cbc_expand_n["Monocytes"]),
      cbc_monocytes_strict_pct       = round(cbc_strict_pct["Monocytes"], 2),
      cbc_monocytes_expanded_pct     = round(cbc_expand_pct["Monocytes"], 2),
      cbc_eosinophils_expanded_count = as.integer(cbc_expand_n["Eosinophils"]),
      cbc_eosinophils_expanded_pct   = round(cbc_expand_pct["Eosinophils"], 2),
      cbc_basophils_expanded_count   = as.integer(cbc_expand_n["Basophils"]),
      cbc_basophils_expanded_pct     = round(cbc_expand_pct["Basophils"], 2),
      strict_to_expanded_gap_mono    = round(gap_mono, 2),
      # C. Lineage_Confidence + Assignment_Source
      lineage_high_confidence_total         = sum(Lineage_Confidence == "High"),
      lineage_intermediate_confidence_total = sum(Lineage_Confidence == "Intermediate"),
      lineage_low_confidence_total          = sum(Lineage_Confidence == "Low"),
      lineage_not_evaluable_total           = sum(Lineage_Confidence == "Not_Evaluable"),
      lineage_assignment_source_ref_label_total          = sum(Lineage_Assignment_Source == "Ref_Label"),
      lineage_assignment_source_geneset_rescue_total     = sum(Lineage_Assignment_Source == "GeneSet_Rescue"),
      lineage_assignment_source_neutrophil_hierarchy_total = sum(Lineage_Assignment_Source == "Neutrophil_Hierarchy_Gate"),
      lineage_assignment_source_nonwbc_hema_total        = sum(Lineage_Assignment_Source == "NonWBC_Hema"),
      lineage_assignment_source_excluded_pre_gate_total  = sum(Lineage_Assignment_Source == "Excluded_Pre_Gate"),
      geneset_rescue_fraction        = round(geneset_rescue_frac, 4),
      low_confidence_dependency_fraction = round(lowconf_frac_v5, 4),
      # D. 主谱系 + 子型
      lineage_t_cell_total           = as.integer(lin_counts[["T_cell"]]),
      lineage_b_cell_total           = as.integer(lin_counts[["B_cell"]]),
      lineage_nk_cell_total          = as.integer(lin_counts[["NK_cell"]]),
      lineage_monocyte_macrophage_total = mono_total_v5,
      lineage_neutrophil_total       = as.integer(lin_counts[["Neutrophil"]]),
      lineage_eosinophil_total       = as.integer(lin_counts[["Eosinophil"]]),
      lineage_basophil_total         = as.integer(lin_counts[["Basophil"]]),
      lineage_dc_apc_total           = as.integer(lin_counts[["DC_APC"]]),
      lineage_residual_unresolved_total = as.integer(lin_counts[["Residual_Unresolved"]]),
      lineage_subtype_plasma_total   = as.integer(n_plasma_expanded),
      lineage_subtype_classical_mono_total = sum(Assigned_Lineage == "Monocyte_Macrophage" & Lineage_Subtype == "Classical", na.rm = TRUE),
      lineage_subtype_intermediate_mono_total = sum(Assigned_Lineage == "Monocyte_Macrophage" & Lineage_Subtype == "Intermediate", na.rm = TRUE),
      lineage_subtype_nonclassical_mono_total = sum(Assigned_Lineage == "Monocyte_Macrophage" & Lineage_Subtype == "NonClassical", na.rm = TRUE),
      lineage_subtype_mono_nos_total = as.integer(mono_subtype_nos_v5),
      lineage_subtype_neu_mature_total       = as.integer(n_neu_mature_v5),
      lineage_subtype_neu_immature_total     = as.integer(n_neu_immature_v5),
      lineage_subtype_immature_myeloid_boundary_total = as.integer(n_imm_myeloid_bd),
      # E. 非 WBC 排除
      erythroid_contaminant_total    = sum(is_ery & pass_safety),
      platelet_mk_contaminant_total  = sum(is_plt & pass_safety),
      epi_dominant_send_to_rare_cell_total = sum(is_epi & pass_safety),
      non_wbc_total                  = as.integer(lin_counts[["Non_WBC_Hema"]] + lin_counts[["Not_WBC"]]),
      # F. Residual decomposition
      residual_t_like_total          = as.integer(res_counts["Residual_T_like"]),
      residual_b_like_total          = as.integer(res_counts["Residual_B_like"]),
      residual_nk_like_total         = as.integer(res_counts["Residual_NK_like"]),
      residual_mono_like_total       = as.integer(res_counts["Residual_Mono_like"]),
      residual_neutrophil_like_total = as.integer(res_counts["Residual_Neutrophil_like"]),
      residual_dc_apc_like_total     = as.integer(res_counts["Residual_DC_APC_like"]),
      residual_granulocyte_like_total = as.integer(res_counts["Residual_Granulocyte_like"]),
      residual_hema_nos_total        = as.integer(res_counts["Residual_Hema_NOS"]),
      # G. Operational
      mono_subtype_coverage_failure  = mono_subtype_fail_v5,
      mono_subtype_sum_v5            = mono_subtype_sum_v5,
      dc_to_mono_ratio_v5            = round(dc_mono_ratio_v5, 4),
      metrics_denominator_invariant_pass_v5 = denom_invariant_v5,
      sample_hema_floor_v5           = round(sample_hema_floor, 4),
      is_hd_cohort_v5                = is_hd_cohort_v5,
      # H. L1 临床友好指标 (§4.2 / §4.3 — 核左移 / MDSC / 紧急造血)
      left_shift_index               = round(left_shift_index, 4),
      mdsc_total_burden              = round(mdsc_total_burden, 4),
      emergency_granulopoiesis_score = round(emergency_granulopoiesis_score, 4),
      cycling_neutrophil_fraction    = round(cycling_neu_frac, 4),
      immature_myeloid_boundary_fraction = round(imm_myeloid_bd_frac, 4),
      left_shift_alert               = left_shift_alert,
      mdsc_burden_alert              = mdsc_burden_alert,
      emergency_granulopoiesis_flag  = emergency_granulo_flag,
      v5_phase                       = "Phase 2 — argmax classification (side-by-side with v4)"
    ))

    # ==========================================================================
    # v5 Phase 3 — Immune State Summary (docs/pan_leuko_strategy_v5.md §8 Phase 3)
    # 把 Phase 2 audit 的临床指标 + Tier + Risk Flags 整理成医生友好的:
    #   3a) <patient>_<sid>_Immune_State_Summary_v5.csv  (per-sample 单行)
    #   3b) <patient>_longitudinal_immune_tracker_v5.csv (per-patient 多时间点)
    # 与 v4 现有 longitudinal_immune_tracker.csv **并行不覆盖** (新文件名 _v5)
    # ==========================================================================
    v5_p3_enabled <- isTRUE(config$pan_leuko_v5_phase3_enabled %||% TRUE)
    if (v5_p3_enabled) {
      # 复用 Phase 1 audit 块的 risk flags + Tier (这些在 Phase 1 audit 计算)
      # Phase 1 块跑在 Phase 3 之后，但我们在 Phase 3 里独立重算几个关键指标
      # 以避免依赖 Phase 1 局部变量
      crs_alert_v5            <- crs_sig_v5  <- NA
      hyper_ifn_alert_v5      <- bm_alert_v5 <- NA
      hla_loss_alert_v5       <- eos_alert_v5 <- NA
      # 重算（独立于 Phase 1）
      v3_ifn_genes  <- cfg$v5_type_i_ifn   %||% c("ISG15","IFI6","IFIT1","IFIT3","MX1","OAS1","RSAD2","IFI44L","USP18")
      v3_crs_genes  <- cfg$v5_crs_signature %||% c("IL6","IL1B","TNF","S100A8","S100A9","CXCL8","NFKBIA","IFNG")
      v3_act_genes  <- cfg$v5_activated_lymphocyte %||% c("GZMK","GZMB","GZMA","PRF1","IFNG","TNF","NKG7","GNLY","CD69","MKI67")
      v3_cyto_genes <- cfg$v5_cytotoxic_effector %||% c("GZMB","PRF1","NKG7","GNLY","KLRD1","FCGR3A")
      v3_hla_genes  <- cfg$v5_hla_loss %||% c("HLA-A","HLA-B","HLA-C","HLA-DRA","HLA-DRB1")
      frac_p3 <- function(genes, pool) {
        if (length(pool) == 0) return(0)
        sc <- g_mean(genes, pool); thr <- adaptive_upper(sc, min_floor = 0.10)
        sum(sc > thr, na.rm = TRUE) / length(pool)
      }
      crs_frac_p3      <- frac_p3(v3_crs_genes, mono_cells)
      ifn_frac_p3      <- frac_p3(v3_ifn_genes, wbc_cells)
      act_frac_p3      <- frac_p3(v3_act_genes, union(t_cells, nk_cells))
      cyto_frac_p3     <- frac_p3(v3_cyto_genes, union(cd8_t_cells, nk_cells))
      hla_loss_frac_p3 <- 0
      apc_p3 <- union(union(mono_cells, dc_cells), b_cells)
      if (length(apc_p3) > 0) {
        hla_sc_p3  <- g_mean(v3_hla_genes, apc_p3)
        hla_thr_p3 <- adaptive_down_threshold(hla_sc_p3, n_mads = 1.5)
        hla_loss_frac_p3 <- sum(hla_sc_p3 < hla_thr_p3, na.rm = TRUE) / length(apc_p3)
      }
      # Composite Immune_Response_Tier (策略 §4.3)
      pmn_mdsc_frac_p3 <- length(pmn_mdsc_cells) / max(length(wbc_cells), 1)
      m_mdsc_frac_p3   <- length(m_mdsc_cells)   / max(length(wbc_cells), 1)
      tam_frac_p3      <- length(tam_cells)      / max(length(wbc_cells), 1)
      ap_low_frac_p3   <- length(ap_low_cells)   / max(length(wbc_cells), 1)
      composite_p3 <- 0.30 * act_frac_p3 +
                     0.20 * cyto_frac_p3 +
                     0.20 * pmin(ifn_frac_p3, 0.30) -
                     0.30 * (pmn_mdsc_frac_p3 + m_mdsc_frac_p3 + tam_frac_p3) -
                     0.20 * ap_low_frac_p3
      tier_p3 <- if (composite_p3 > 0.40 && crs_frac_p3 < 0.05) "Strong_Activation"
                 else if (composite_p3 > 0.20) "Moderate_Activation"
                 else if (composite_p3 >= -0.10) "Mixed"
                 else "Suppression_Dominant"
      # 覆盖率告警 § 4.4 守则: residual > 30% → Tier 抑制
      residual_p3 <- length(unresolved_wbc_cells) / max(length(wbc_cells), 1)
      if (residual_p3 > 0.30) tier_p3 <- "Not_Evaluable"
      # Chip type (Q6 resolves lymphocytes; Q115 / 大细胞分选 does not). Drives
      # the WBC-differential reference validity and gates lymphocyte-dependent
      # alerts below. Snapshot path is config-driven with a glob fallback.
      chip_type_p3 <- get_chip_type(sid, snapshot_path = config$chip_snapshot %||% NULL)
      wbc_ref_valid_p3 <- identical(chip_type_p3, "Q6")
      if (!wbc_ref_valid_p3) {
        v10_log$warning(sprintf(
          "[Chip] sample %s chip=%s (non-Q6): WBC differential reference ranges are NOT applicable (lymphocytes are size-gated out; large-cell sort enriches monocytes and skews neutrophil maturity), so all three BM-suppression criteria (Mono/WBC, immature-neutrophil/PMN, T-cell/WBC) are disabled — BM_Suppression is not evaluable / not triggered on non-Q6 chips.",
          sid, chip_type_p3))
      }

      # Risk flags
      crs_alert_p3       <- crs_frac_p3 > 0.05
      # 2026-05-16: lowered from 0.50 → 0.25. Empirical: WBC-20250616-2 HD
      # sample at 41.52% IFN response (likely peri-vaccine/infection draw)
      # did not trigger Hyper_IFN at 0.50, but downstream R/08 then called
      # 210 IFN-driven cells as CNV+ Immune-Imprinted. 25% covers typical
      # vaccine/viral-response distributions while still discriminating HD.
      hyper_ifn_alert_p3 <- ifn_frac_p3 > 0.25
      # BM-suppression gating fractions — persisted to the summary CSV so the
      # alert is backed by visible numbers (the report previously showed only
      # a triggered/not flag with no supporting value). T_Cell/WBC < 10% is a
      # lymphocyte-dependent criterion: on non-Q6 chips lymphocytes are
      # size-gated out so this fraction is an artifact (~2%) and would fire a
      # spurious alert — only evaluate it for Q6.
      mono_frac_wbc_p3   <- length(mono_cells)       / max(length(wbc_cells), 1)
      mature_neu_frac_p3 <- length(mature_neu_cells) / max(length(pmn_cells), 1)
      # Persist/display the IMMATURE fraction (left-shift proxy): clinically the
      # gate is about immature dominance, and "mature" overstates a healthy pool
      # (it lumps in PMN-MDSC / activated neutrophils). Gate logic stays on
      # mature < 30% (≡ immature > 70%); presentation uses immature.
      immature_neu_frac_p3 <- 1 - mature_neu_frac_p3
      t_frac_wbc_p3      <- length(t_cells)          / max(length(wbc_cells), 1)
      # BM_Suppression 的三个判定门都是 WBC-比例派生量，**全部仅对 Q6 芯片有效**：
      # 非 Q6 (Q115/达普大细胞分选) 按尺寸富集大细胞、滤掉淋巴 → WBC 比例整体不可靠，
      # 故 BM 抑制在非 Q6 上不可评估、不触发。各门混淆方向：
      #   - Mono/WBC < 3%：大细胞分选**富集**单核 → mono/WBC 偏高、该门更难触发 (漏检)；
      #     非 Q6 上仍 mono<3% 可能是真单核减少，但比例不可靠 → 不在非 Q6 评估。
      #   - 未成熟Neu/PMN > 70%：富集更大的未成熟前体 → 抬高 immature/PMN (HD 实测
      #     Q6 median 5.7% ≪ Q115 10.7% ≪ 达普 max 51.7%；且 70% 在 Q6 也不可达)。
      #   - T/WBC < 10%：淋巴被分选漏掉 → 假性偏低 → 假阳触发。
      # 依据见 docs/improvement/todo/pan_leuko_v5_known_caveats.md item K。
      bm_alert_p3        <- wbc_ref_valid_p3 &&
                            (mono_frac_wbc_p3   < 0.03 ||
                             mature_neu_frac_p3 < 0.30 ||
                             t_frac_wbc_p3      < 0.10)
      hla_alert_p3       <- hla_loss_frac_p3 > 0.30
      # Eosinophilia: CBC_Eosinophils_Pct > 5 (= Eosinophil_Frac > 0.05).
      # Q6-gated like the other WBC-differential flags (BM/Mono/T/CBC band):
      # eos% is a WBC-ratio and on non-Q6 the denominator (total captured WBC)
      # is lymphocyte-depleted by size-gating, inflating every other fraction —
      # so a non-Q6 eos% would false-fire. Eosinophils have no Ref_Label pool
      # (strict eos ≈ 0), so the whole eos% is GeneSet_Rescue-derived; we
      # threshold the expanded fraction that the report displays.
      eos_alert_p3       <- wbc_ref_valid_p3 &&
                            isTRUE(as.numeric(cbc_expand_pct["Eosinophils"]) > 5)
      # ICI AE + ambig 复合 (ICI_AE now lives once eos_alert is wired; it
      # inherits the Q6 gate via eos_alert_p3).
      ici_ae_flag_p3     <- eos_alert_p3 && hyper_ifn_alert_p3
      ambig_inflam_bm_p3 <- crs_alert_p3 && bm_alert_p3
      # 紧急造血复合 flag
      emergency_granulo_p3 <- left_shift_alert && (mdsc_burden_alert || bm_alert_p3)

      # ----- 3a) per-sample CSV -----
      summary_row <- data.frame(
        Patient_ID = p_id,
        Sample_ID  = sid,
        Timepoint_Days = t_days,
        Report_Date = format(Sys.Date(), "%Y-%m-%d"),
        # patient-level composite
        Immune_Response_Tier       = tier_p3,
        Immune_Response_Composite  = round(composite_p3, 4),
        # 临床友好指标 (§4.2)
        Left_Shift_Index           = round(left_shift_index, 4),
        MDSC_Total_Burden_Pct      = round(mdsc_total_burden * 100, 2),
        Emergency_Granulopoiesis_Score = round(emergency_granulopoiesis_score, 4),
        Cycling_Neutrophil_Fraction_Pct = round(cycling_neu_frac * 100, 2),
        Immature_Myeloid_Boundary_Fraction_Pct = round(imm_myeloid_bd_frac * 100, 2),
        # overlay fractions
        Activated_Lymphocyte_Pct   = round(act_frac_p3 * 100, 2),
        Type_I_IFN_Response_Pct    = round(ifn_frac_p3 * 100, 2),
        CRS_Signature_Pct          = round(crs_frac_p3 * 100, 2),
        Cytotoxic_Effector_Pct     = round(cyto_frac_p3 * 100, 2),
        HLA_Loss_Burden_Pct        = round(hla_loss_frac_p3 * 100, 2),
        # CBC 5-part (expanded, §4.1)
        CBC_Neutrophils_Pct        = round(as.numeric(cbc_expand_pct["Neutrophils"]), 2),
        CBC_Lymphocytes_Pct        = round(as.numeric(cbc_expand_pct["Lymphocytes"]), 2),
        CBC_Monocytes_Pct          = round(as.numeric(cbc_expand_pct["Monocytes"]), 2),
        CBC_Eosinophils_Pct        = round(as.numeric(cbc_expand_pct["Eosinophils"]), 2),
        CBC_Basophils_Pct          = round(as.numeric(cbc_expand_pct["Basophils"]), 2),
        # BM-suppression supporting fractions (back the BM_Suppression_Alert with
        # visible numbers). Triggers: Mono/WBC < 3%, Immature-Neu/PMN > 70%
        # (≡ mature < 30%), T/WBC < 10%. ALL THREE criteria are Q6-only (see
        # WBC_Differential_Reference_Valid) — BM_Suppression is WBC-differential
        # based and not evaluable on non-Q6 chips (not evaluated / not triggered).
        Mono_Frac_Of_WBC_Pct          = round(mono_frac_wbc_p3     * 100, 2),
        # Immature_Neu_Frac_Of_PMN_Pct: 现用 ambient-robust 的成熟分期口径
        # (promyelo+band / 全中性粒, 基底=Assigned_Lineage=="Neutrophil", 同 LSI;
        # 旧 early-block immature_neu_frac_p3 被 ambient MPO/ELANE 噪声主导, 见 item K).
        # 不可评估 (中性粒不足 / droplet 平台) → NA。BM gate 仍用未改动的 mature_neu_frac_p3。
        Immature_Neu_Frac_Of_PMN_Pct  = if (neu_maturation_evaluable) round(neu_immature_frac_display * 100, 2) else NA_real_,
        T_Cell_Frac_Of_WBC_Pct        = round(t_frac_wbc_p3        * 100, 2),
        # 中性粒成熟分期分布 (四项和=100%; 不可评估→NA)
        Neutrophil_Maturation_Evaluable   = neu_maturation_evaluable,
        Neu_Promyelocyte_Frac_Of_PMN_Pct  = if (neu_maturation_evaluable) round(n_stage_promyelo / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        Neu_Band_Frac_Of_PMN_Pct          = if (neu_maturation_evaluable) round(n_stage_band     / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        Neu_Mature_Frac_Of_PMN_Pct        = if (neu_maturation_evaluable) round(n_stage_mature   / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        Neu_Unclassified_Frac_Of_PMN_Pct  = if (neu_maturation_evaluable) round(n_stage_unclass  / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        # Risk flags
        CRS_Alert                  = crs_alert_p3,
        Hyper_IFN_Alert            = hyper_ifn_alert_p3,
        BM_Suppression_Alert       = bm_alert_p3,
        HLA_Loss_Alert             = hla_alert_p3,
        Eosinophilia_Alert         = eos_alert_p3,
        Left_Shift_Alert           = left_shift_alert,
        MDSC_Burden_Alert          = mdsc_burden_alert,
        # 复合 flags
        ICI_AE_High_Concern_Flag   = ici_ae_flag_p3,
        Ambiguous_Inflammation_BM_Co_Alert = ambig_inflam_bm_p3,
        Emergency_Granulopoiesis_Flag = emergency_granulo_p3,
        # 覆盖率
        Residual_Unresolved_Pct    = round(residual_p3 * 100, 2),
        Coverage_Warning           = if (residual_p3 >= 0.40) "RED-不可判读"
                                     else if (residual_p3 >= 0.20) "AMBER-低覆盖"
                                     else if (residual_p3 >= 0.10) "YELLOW-提示"
                                     else "GREEN-OK",
        # §9 救援负担告警 (动作层): 之前只持久化分数到 audit, 现补阈值标记到 summary。
        # lowconf_frac_v5 为 0-1 比例 (low-conf GeneSet rescue / WBC 分母);
        # gap_mono 为 0-100 百分点 (cbc_expand_pct - cbc_strict_pct), 故 0.15 fraction = 15。
        Low_Confidence_Rescue_Dependency_Alert = as.numeric(lowconf_frac_v5) >= 0.30,
        Mono_Rescue_Burden_Alert               = as.numeric(gap_mono) >= 15,
        # Chip type + WBC-differential reference validity. The CBC 5-part
        # reference band and ALL THREE BM-suppression criteria (Mono/WBC,
        # immature-neutrophil/PMN, T-cell/WBC) are only meaningful for Q6 chips
        # (lymphocyte-resolving + faithful neutrophil/monocyte composition) →
        # BM_Suppression is not evaluable on non-Q6 chips.
        Chip_Type                  = chip_type_p3,
        WBC_Differential_Reference_Valid = wbc_ref_valid_p3,
        Cohort_Type                = ifelse(is_hd_cohort_v5, "HD", "PT"),
        # Option B.3 + B.5 + B.6 cross-link: cells reclassified by R/08 as
        # IFN+/Innate+ inflammatory monocytes or Ref-Confirmed leukocytes
        # (vetoed out of CTC counts). Ref-Leuko has NO inflammation signature —
        # it's the residual Numbat artifact caught by classifier-agreement.
        Inflammatory_IFN_Monocytes_Excluded_From_CTC    = as.integer(ifn_artifact_n_optb    %||% 0L),
        Inflammatory_Innate_Monocytes_Excluded_From_CTC = as.integer(innate_artifact_n_optb %||% 0L),
        Reference_Confirmed_Leukocytes_Excluded_From_CTC = as.integer(refleuko_n_optb       %||% 0L),
        # Sample-level Hyper_Inflammation flag: COMBINED B.3 + B.5 ≥ 10 cells.
        # B.6 (Ref-Leuko) is INTENTIONALLY excluded — these are leukocytes
        # without inflammation signatures, not inflammation events.
        Hyper_Inflammation_Sample_Flag = ((as.integer(ifn_artifact_n_optb %||% 0L) +
                                            as.integer(innate_artifact_n_optb %||% 0L)) >= 10L),
        stringsAsFactors = FALSE
      )
      summary_path <- file.path(metrics_dir, sprintf("%s_%s_Immune_State_Summary_v5.csv", p_id, sid))
      write.csv(summary_row, summary_path, row.names = FALSE)
      v10_log$info(sprintf("Phase 3a: Immune State Summary CSV → %s", basename(summary_path)))
      if (isTRUE(summary_row$Hyper_Inflammation_Sample_Flag)) {
        v10_log$warning(sprintf(
          "[Hyper_Inflammation_Sample] %d cells reclassified out of CTC bucket as inflammatory monocyte (IFN+ %d + Innate+ %d). Sample has substantive inflammation-driven Numbat artifact load. Clinicians: interpret remaining Tumor-like Unresolved (CNV+, Immune-Imprinted) cells with caution — expression-driven artifacts in monocytes may inflate the unresolved bucket beyond what B.3 + B.5 catch. Consider correlation with recent vaccination / viral infection / autoimmunity / acute inflammation / bacterial infection.",
          as.integer((ifn_artifact_n_optb %||% 0L) + (innate_artifact_n_optb %||% 0L)),
          as.integer(ifn_artifact_n_optb %||% 0L),
          as.integer(innate_artifact_n_optb %||% 0L)))
      }
      if (isTRUE(summary_row$Low_Confidence_Rescue_Dependency_Alert)) {
        v10_log$warning(sprintf(
          "[Low_Confidence_Rescue] low-confidence GeneSet rescue 占 WBC 分母 %.1f%% (>= 30%%): 主要谱系结论显著依赖 low-confidence rescue, CBC/谱系比例仅供参考。",
          lowconf_frac_v5 * 100))
      }
      if (isTRUE(summary_row$Mono_Rescue_Burden_Alert)) {
        v10_log$warning(sprintf(
          "[Mono_Rescue_Burden] 单核 strict→expanded gap %.1f 百分点 (>= 15): 单核救援负担显著, strict 与 expanded 单核比例差异大, 单核相关结论需注意。",
          gap_mono))
      }

      # ----- 3b) per-patient longitudinal tracker (v5, separate file) -----
      tracker_v5_file <- file.path(metrics_dir, sprintf("%s_longitudinal_immune_tracker_v5.csv", p_id))
      if (file.exists(tracker_v5_file)) {
        tr_v5 <- read.csv(tracker_v5_file, stringsAsFactors = FALSE)
        tr_v5 <- tr_v5[tr_v5$Sample_ID != sid, , drop = FALSE]  # 删除该 sid 的旧记录
        if (nrow(tr_v5) == 0) {
          tr_v5 <- summary_row
        } else {
          # column union (schema 演化兼容)
          miss_old <- setdiff(names(summary_row), names(tr_v5))
          for (c in miss_old) tr_v5[[c]] <- NA
          miss_new <- setdiff(names(tr_v5), names(summary_row))
          for (c in miss_new) summary_row[[c]] <- NA
          tr_v5 <- rbind(tr_v5[, names(summary_row), drop = FALSE], summary_row)
        }
      } else {
        tr_v5 <- summary_row
      }
      tr_v5 <- tr_v5[order(tr_v5$Timepoint_Days, tr_v5$Sample_ID), ]
      write.csv(tr_v5, tracker_v5_file, row.names = FALSE)
      v10_log$info(sprintf("Phase 3b: longitudinal tracker v5 → %s (n=%d rows)",
                            basename(tracker_v5_file), nrow(tr_v5)))

      # ----- 3c) PDF Immune Summary (新 PDF, 不动 v4 Strata.pdf) -----
      v5_p3c_pdf_enabled <- isTRUE(config$pan_leuko_v5_phase3c_pdf_enabled %||% TRUE)
      pdf_v5_path <- NA_character_
      if (v5_p3c_pdf_enabled) {
        tryCatch({
          suppressPackageStartupMessages({
            library(ggplot2); library(gridExtra); library(grid); library(patchwork)
            library(showtext); library(sysfonts)
          })
          showtext_auto(enable = TRUE)
          zh_f <- "wqy-microhei"

          # --- 中文翻译 ---
          tier_zh <- c(Strong_Activation="强激活", Moderate_Activation="中等激活",
                       Mixed="混合状态", Suppression_Dominant="抑制主导",
                       Not_Evaluable="不可评估")
          tier_zh_str <- ifelse(tier_p3 %in% names(tier_zh), tier_zh[[tier_p3]], tier_p3)
          tier_color <- switch(tier_p3,
            "Strong_Activation"="#10B981", "Moderate_Activation"="#3B82F6",
            "Mixed"="#F59E0B", "Suppression_Dominant"="#EF4444",
            "Not_Evaluable"="#6B7280", "#6B7280")
          cov_zh <- c("GREEN-OK"="绿-数据可靠", "YELLOW-提示"="黄-提示",
                      "AMBER-低覆盖"="橙-低覆盖", "RED-不可判读"="红-不可判读")
          cov_zh_str <- ifelse(summary_row$Coverage_Warning %in% names(cov_zh),
                                cov_zh[[summary_row$Coverage_Warning]], summary_row$Coverage_Warning)
          cov_color <- switch(summary_row$Coverage_Warning,
            "GREEN-OK"="#10B981", "YELLOW-提示"="#F59E0B",
            "AMBER-低覆盖"="#F97316", "RED-不可判读"="#EF4444", "#6B7280")

          # ===== 第 1 页 — 数据 dashboard =====
          # Header (患者 + 样本 + 日期 + 队列 + Tier + Coverage)
          chip_hdr_note <- if (isTRUE(summary_row$WBC_Differential_Reference_Valid))
            sprintf("芯片 %s（免疫细胞分选，WBC 比例参考区间适用）", summary_row$Chip_Type)
          else
            sprintf("芯片 %s（大细胞分选，不分淋巴：WBC 比例参考区间不适用）", summary_row$Chip_Type)
          header_df <- data.frame(x = 1, y = 1,
            txt = sprintf("患者 %s   |   样本 %s   |   日期 %s   |   队列 %s",
                          p_id, sid, format(Sys.Date(), "%Y-%m-%d"),
                          summary_row$Cohort_Type))
          prov_line_immune <- tryCatch(
            provenance_oneline_text(sid, if (exists("dataset_cfg")) dataset_cfg else NULL),
            error = function(e) NULL)
          p_hdr <- ggplot(header_df, aes(x, y)) +
            annotate("rect", xmin=0, xmax=10, ymin=0.3, ymax=3.05, fill="#F3F4F6") +
            geom_text(aes(label=txt), x=5, y=2.72, hjust=0.5, size=4.2, family=zh_f) +
            annotate("text", x=5, y=2.36, label=prov_line_immune %||% "样本信息: 未记录",
                     hjust=0.5, size=2.9, family=zh_f, color="#1a3a5c") +
            annotate("text", x=5, y=2.04, label=chip_hdr_note, hjust=0.5,
                     size=3.0, family=zh_f, color="#374151") +
            annotate("rect", xmin=0.3, xmax=4.8, ymin=0.5, ymax=1.9, fill=tier_color, alpha=0.9) +
            annotate("text", x=2.55, y=1.55, label="免疫反应等级", color="white", size=3.2, family=zh_f) +
            annotate("text", x=2.55, y=1.0, label=tier_zh_str, color="white", size=5.5, fontface="bold", family=zh_f) +
            annotate("rect", xmin=5.2, xmax=9.7, ymin=0.5, ymax=1.9, fill=cov_color, alpha=0.9) +
            annotate("text", x=7.45, y=1.55, label="覆盖率告警", color="white", size=3.2, family=zh_f) +
            annotate("text", x=7.45, y=1.0, label=cov_zh_str, color="white",
                     size=5.0, fontface="bold", family=zh_f) +
            xlim(0,10) + ylim(0,3.1) + theme_void()

          # 临床指标表 (中文化)
          clin_tbl <- data.frame(
            指标 = c("核左移指数 (Left Shift Index)",
                     "MDSC 总负担 (MDSC Total Burden)",
                     "紧急造血分数 (Emergency Granulopoiesis)",
                     "增殖性中性粒细胞 %",
                     "未成熟髓系边界 %"),
            数值 = c(sprintf("%.3f", summary_row$Left_Shift_Index),
                     sprintf("%.2f%%", summary_row$MDSC_Total_Burden_Pct),
                     sprintf("%.3f", summary_row$Emergency_Granulopoiesis_Score),
                     sprintf("%.2f%%", summary_row$Cycling_Neutrophil_Fraction_Pct),
                     sprintf("%.2f%%", summary_row$Immature_Myeloid_Boundary_Fraction_Pct)),
            阈值 = c("> 0.20","> 10%","—","—","—"),
            状态 = c(ifelse(summary_row$Left_Shift_Alert, "[!] 警报", "正常"),
                     ifelse(summary_row$MDSC_Burden_Alert, "[!] 警报", "正常"),
                     ifelse(summary_row$Emergency_Granulopoiesis_Flag, "[!] 警报", "正常"),
                     "观测", "观测"),
            stringsAsFactors = FALSE
          )
          p_clin <- tableGrob(clin_tbl, rows = NULL,
            theme = ttheme_minimal(base_size = 9, base_family = zh_f,
              core = list(fg_params = list(col = c("black"), fontfamily = zh_f),
                          bg_params = list(fill = "#FAFAFA"))))

          # 警报表 (中文化警报名)
          flag_zh_names <- c("CRS / 细胞因子释放",
                              "干扰素高激活 (Hyper-IFN)",
                              "骨髓抑制 (BM Suppression)",
                              "HLA 抗原呈递缺陷",
                              "嗜酸性粒细胞增多",
                              "核左移 (Left Shift)",
                              "MDSC 负担",
                              "免疫治疗 AE 高度关注",
                              "炎症-骨髓抑制并发",
                              "紧急造血状态",
                              sprintf("炎症性单核 高发样本 (IFN+ %d + Innate+ %d, 重分类自 CTC)",
                                       as.integer(summary_row$Inflammatory_IFN_Monocytes_Excluded_From_CTC %||% 0L),
                                       as.integer(summary_row$Inflammatory_Innate_Monocytes_Excluded_From_CTC %||% 0L)))
          # 每个警报附带触发它的实测值 + 阈值，使警告有可见数据支撑 (此前仅
          # 显示触发/未触发)。复合警报显示其构成项；BM 抑制显示三个判定门的
          # 分数，并在非 Q6 芯片下标注 中性粒成熟度 / T 判据不适用 (大细胞分选混淆 /
          # 淋巴被分选漏掉)。
          fmt_p1 <- function(v) { v <- as.numeric(first_scalar(v)); if (is.na(v)) "—" else sprintf("%.1f%%", v) }
          chip_valid_flags <- isTRUE(summary_row$WBC_Differential_Reference_Valid)
          mat_eval_flags   <- isTRUE(summary_row$Neutrophil_Maturation_Evaluable)
          mono_disp <- if (chip_valid_flags)
                         sprintf("Mono %s", fmt_p1(summary_row$Mono_Frac_Of_WBC_Pct))
                       else "Mono —(非 Q6 芯片不适用)"
          # 未成熟Neu 现用 ambient-robust 成熟分期口径 (promyelo+band/全中性粒)，
          # 评估门 = 中性粒数充足 AND 非 droplet 平台 (不再仅看 Q6 芯片)。
          neu_disp <- if (mat_eval_flags)
                        sprintf("未成熟Neu %s", fmt_p1(summary_row$Immature_Neu_Frac_Of_PMN_Pct))
                      else "未成熟Neu —(中性粒不足/droplet平台不评估)"
          t_disp <- if (chip_valid_flags)
                      sprintf("T %s", fmt_p1(summary_row$T_Cell_Frac_Of_WBC_Pct))
                    else "T —(非 Q6 芯片不适用)"
          flag_vals <- c(
            fmt_p1(summary_row$CRS_Signature_Pct),
            fmt_p1(summary_row$Type_I_IFN_Response_Pct),
            sprintf("%s / %s / %s", mono_disp, neu_disp, t_disp),
            fmt_p1(summary_row$HLA_Loss_Burden_Pct),
            fmt_p1(summary_row$CBC_Eosinophils_Pct),
            sprintf("%.3f", summary_row$Left_Shift_Index),
            fmt_p1(summary_row$MDSC_Total_Burden_Pct),
            sprintf("嗜酸 %s & IFN %s", fmt_p1(summary_row$CBC_Eosinophils_Pct),
                    fmt_p1(summary_row$Type_I_IFN_Response_Pct)),
            sprintf("CRS %s & 骨髓抑制 %s",
                    ifelse(isTRUE(summary_row$CRS_Alert), "触发", "否"),
                    ifelse(isTRUE(summary_row$BM_Suppression_Alert), "触发", "否")),
            sprintf("左移 %.3f & MDSC/骨髓抑制 %s", summary_row$Left_Shift_Index,
                    ifelse(isTRUE(summary_row$MDSC_Burden_Alert) ||
                           isTRUE(summary_row$BM_Suppression_Alert), "触发", "否")),
            sprintf("IFN+ %d / Innate+ %d",
                    as.integer(summary_row$Inflammatory_IFN_Monocytes_Excluded_From_CTC %||% 0L),
                    as.integer(summary_row$Inflammatory_Innate_Monocytes_Excluded_From_CTC %||% 0L)))
          flag_thr <- c("> 5%", "> 25%", "Mono<3% / 未成熟Neu>70% / T<10%", "> 30%",
                        "> 5%", "> 0.20", "> 10%", "嗜酸 & IFN 同触发",
                        "CRS & 骨髓抑制 同触发", "左移 &(MDSC 或 骨髓抑制)", "≥ 10 细胞")
          flags_active <- c(summary_row$CRS_Alert, summary_row$Hyper_IFN_Alert,
                       summary_row$BM_Suppression_Alert, summary_row$HLA_Loss_Alert,
                       summary_row$Eosinophilia_Alert, summary_row$Left_Shift_Alert,
                       summary_row$MDSC_Burden_Alert, summary_row$ICI_AE_High_Concern_Flag,
                       summary_row$Ambiguous_Inflammation_BM_Co_Alert,
                       summary_row$Emergency_Granulopoiesis_Flag,
                       summary_row$Hyper_Inflammation_Sample_Flag)
          # Eosinophilia (idx 5) + ICI_AE (idx 8) are Q6-gated WBC-differential
          # flags. On non-Q6 chips they are NOT evaluable (lymph-depleted
          # denominator inflates eos%); mirror the BM rows and show
          # 「未评估（非 Q6）」 rather than 「—」 so a high non-Q6 eos% is not
          # misread as normal/not-triggered.
          flag_status <- ifelse(flags_active, "[!] 触发", "—")
          if (!chip_valid_flags) {
            flag_status[c(5L, 8L)] <- "未评估（非 Q6）"
            flag_vals[5L] <- sprintf("%s（非 Q6 不适用）", fmt_p1(summary_row$CBC_Eosinophils_Pct))
            flag_vals[8L] <- sprintf("嗜酸 未评估(非Q6) & IFN %s",
                                     fmt_p1(summary_row$Type_I_IFN_Response_Pct))
          }
          flags_tbl <- data.frame(
            警报项 = flag_zh_names,
            数值   = flag_vals,
            阈值   = flag_thr,
            状态   = flag_status,
            stringsAsFactors = FALSE
          )
          # 全部警报证据表移到独立的「证据明细」页，全宽 + 可读字号 (此前挤在第 1 页
          # 右半 base_size=7，临床上读不清)。
          p_flags_full <- tableGrob(flags_tbl, rows = NULL,
            theme = ttheme_minimal(base_size = 9, base_family = zh_f,
              padding = unit(c(5, 5), "mm")))

          # 专门的骨髓抑制 (BM) 判定门证据表 —— 三个门各一行。中性粒门以「未成熟/PMN」
          # 呈现 (左移代理，> 70% 触发)，而非「成熟/PMN < 30%」：后者数值近 100% 且「成熟」
          # 会被误读为功能正常 (实含 PMN-MDSC/活化)。门控逻辑仍是 mature_neu_frac_p3 < 0.30
          # (≡ 未成熟 > 70%)，未改判定阈值。
          # BM 三门全部仅对 Q6 芯片有效：非 Q6 (大细胞分选) 富集大细胞/单核、漏掉淋巴、
          # 混淆中性粒成熟度 → WBC 比例整体不可靠 → 三门均不评估，BM 抑制不可判。
          bm_chip_valid  <- isTRUE(summary_row$WBC_Differential_Reference_Valid)  # = Q6
          bm_mono_trig   <- bm_chip_valid && isTRUE(summary_row$Mono_Frac_Of_WBC_Pct < 3)
          bm_matneu_trig <- bm_chip_valid && isTRUE(mature_neu_frac_p3 < 0.30)   # ≡ 未成熟/PMN > 70%, 仅 Q6
          bm_t_applied   <- bm_chip_valid
          bm_t_trig      <- bm_t_applied && isTRUE(summary_row$T_Cell_Frac_Of_WBC_Pct < 10)
          # 列名用「异常判定范围」而非「阈值」(各门方向不同，逐格内联标 < / >，「阈值」
          # 易被误读方向)。未触发状态用「未触发」而非「正常」：本表只判该门是否触发，
          # 不等于完整临床正常区间。
          chip_na_mono <- "否（非 Q6 芯片，大细胞分选富集单核扭曲比例）"
          chip_na_neu  <- "否（非 Q6 芯片，大细胞分选混淆中性粒成熟度）"
          chip_na_lym  <- "否（非 Q6 芯片，淋巴被分选漏掉）"
          bm_gate_tbl <- data.frame(
            判定门       = c("Mono / WBC", "未成熟中性粒 / PMN", "T 细胞 / WBC"),
            数值         = c(fmt_p1(summary_row$Mono_Frac_Of_WBC_Pct),
                             fmt_p1(summary_row$Immature_Neu_Frac_Of_PMN_Pct),
                             fmt_p1(summary_row$T_Cell_Frac_Of_WBC_Pct)),
            异常判定范围 = c("< 3%", "> 70%", "< 10%"),
            是否计入     = c(if (bm_chip_valid) "是" else chip_na_mono,
                             if (bm_chip_valid) "是" else chip_na_neu,
                             if (bm_t_applied)  "是" else chip_na_lym),
            状态         = c(if (!bm_chip_valid) "未评估" else ifelse(bm_mono_trig, "[!] 触发", "未触发"),
                             if (!bm_chip_valid) "未评估" else ifelse(bm_matneu_trig, "[!] 触发", "未触发"),
                             if (!bm_t_applied)  "未评估" else ifelse(bm_t_trig, "[!] 触发", "未触发")),
            stringsAsFactors = FALSE
          )
          p_bm_gate <- tableGrob(bm_gate_tbl, rows = NULL,
            theme = ttheme_minimal(base_size = 9.5, base_family = zh_f,
              padding = unit(c(5, 5), "mm")))

          # 第 1 页只放「活跃警报」精简速览（警报项 + 数值两列，阈值/状态/完整 11 项
          # 都在第 2 页证据明细页），避免长串被页边裁切。
          active_idx <- which(flags_active)
          active_tbl <- if (length(active_idx) > 0)
            data.frame(`活跃警报（详见第2页证据明细）` = flag_zh_names[active_idx],
                       数值 = flag_vals[active_idx],
                       check.names = FALSE, stringsAsFactors = FALSE)
          else
            data.frame(`活跃警报` = "本样本无活跃免疫警报",
                       数值 = "—", check.names = FALSE, stringsAsFactors = FALSE)
          p_active <- tableGrob(active_tbl, rows = NULL,
            theme = ttheme_minimal(base_size = 9, base_family = zh_f))

          # CBC 五分类图 (中文 X 轴)
          cbc_zh <- c("中性粒细胞","淋巴细胞","单核细胞","嗜酸性粒细胞","嗜碱性粒细胞")
          cbc_df <- data.frame(
            Compartment = factor(cbc_zh, levels = cbc_zh),
            Pct = c(summary_row$CBC_Neutrophils_Pct, summary_row$CBC_Lymphocytes_Pct,
                    summary_row$CBC_Monocytes_Pct, summary_row$CBC_Eosinophils_Pct,
                    summary_row$CBC_Basophils_Pct),
            Normal_low  = c(40, 20, 5, 0, 0),
            Normal_high = c(70, 40, 10, 5, 1)
          )
          # WBC 比例参考区间 (浅绿带) 仅对 Q6/免疫细胞分选芯片有效。Q115/大细胞
          # 分选芯片把淋巴细胞按尺寸滤掉，淋巴比例是分选假象，不能与正常区间比较，
          # 因此非 Q6 样本不画绿带并在标题注明。
          show_ref_band <- isTRUE(summary_row$WBC_Differential_Reference_Valid)
          cbc_title <- if (show_ref_band)
            sprintf("CBC 五分类（浅绿带 = HD 正常区间，仅参考；芯片 %s）", summary_row$Chip_Type)
          else
            sprintf("CBC 五分类（芯片 %s 不分淋巴：无参考区间，比例仅供观测）",
                    summary_row$Chip_Type)
          p_cbc <- ggplot(cbc_df, aes(x=Compartment, y=Pct))
          if (show_ref_band) {
            p_cbc <- p_cbc +
              geom_rect(aes(xmin=as.numeric(Compartment)-0.45, xmax=as.numeric(Compartment)+0.45,
                            ymin=Normal_low, ymax=Normal_high),
                        fill="#D1FAE5", alpha=0.6, inherit.aes=FALSE)
          }
          p_cbc <- p_cbc +
            geom_col(fill="#3B82F6", width=0.6, alpha=0.85) +
            geom_text(aes(label=sprintf("%.1f%%", Pct)), vjust=-0.5, size=3.2, family=zh_f) +
            scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
            labs(title = cbc_title, x = "", y = "占 CBC 总数 %") +
            theme_minimal(base_size = 10, base_family = zh_f) +
            theme(plot.title = element_text(size = 9, family = zh_f),
                  axis.text.x = element_text(family = zh_f, size = 8))

          # 治疗 overlay 图 (中文 Y 轴 + 修复溢出)
          ov_zh <- c("激活淋巴细胞","I 型干扰素应答","细胞因子释放 (CRS)",
                     "细胞毒效应","HLA 抗原呈递缺陷")
          ov_df <- data.frame(
            Overlay = ov_zh,
            Pct = c(summary_row$Activated_Lymphocyte_Pct, summary_row$Type_I_IFN_Response_Pct,
                    summary_row$CRS_Signature_Pct, summary_row$Cytotoxic_Effector_Pct,
                    summary_row$HLA_Loss_Burden_Pct)
          )
          # 数字标签防截断: y 轴扩 30% 余量 + label_pct 带 % 号
          ov_max <- max(ov_df$Pct, na.rm = TRUE)
          ov_pad <- max(ov_max * 0.30, 5)
          p_ov <- ggplot(ov_df, aes(x=reorder(Overlay, Pct), y=Pct)) +
            geom_col(fill="#8B5CF6", width=0.6, alpha=0.85) +
            geom_text(aes(label=sprintf("%.1f%%", Pct)), hjust=-0.15, size=3.2, family=zh_f) +
            coord_flip(clip = "off") +
            scale_y_continuous(limits = c(0, ov_max + ov_pad),
                               expand = expansion(mult = c(0, 0))) +
            labs(title="治疗价值通路 overlay（占池内 %）", x="", y="") +
            theme_minimal(base_size = 10, base_family = zh_f) +
            theme(plot.title = element_text(size = 10, family = zh_f),
                  axis.text.y = element_text(family = zh_f),
                  plot.margin = margin(8, 25, 8, 8))

          # ===== 第 2 页 — 临床解释 =====
          # 用 ggplot2 + annotate 完全控制布局; 关键: 让 ggplot 填满 viewport
          # 不能依赖默认 panel.aspect, 必须让 theme 移除所有内边距
          mk_explain_gg <- function(title_zh, rows, x_label = 0.02, x_desc = 0.27,
                                     title_size = 5.0, body_size = 3.6,
                                     header_color = "#374151",
                                     wrap_label = 200, wrap_desc = 200) {
            # 2026-05-16: wrap widths effectively disabled (200) since body_size
            # 3.6 is small enough to fit even the longest description on one
            # line. Earlier per-row wrapping caused multi-line rows to overlap
            # when adjacent — single-line keeps row heights uniform.
            n <- length(rows)
            # 2026-05-16: pre-wrap labels + descriptions so long Chinese strings
            # don't overflow the right edge. Row heights are then sized
            # PROPORTIONALLY to each row's max line count so adjacent multi-line
            # rows don't overlap (earlier fixed row_h caused 2-line rows next
            # to each other to collide).
            labels_raw <- vapply(rows, `[[`, character(1), 1)
            descs_raw  <- vapply(rows, `[[`, character(1), 2)
            label_lines <- lapply(labels_raw, function(s) strwrap(s, width = wrap_label))
            desc_lines  <- lapply(descs_raw,  function(s) strwrap(s, width = wrap_desc))
            labels <- vapply(label_lines, paste, character(1), collapse = "\n")
            descs  <- vapply(desc_lines,  paste, character(1), collapse = "\n")
            # Row weights = max(label_lines, desc_lines) per row. Total weight
            # determines how the body band (row_top - row_bot) is partitioned.
            row_weights <- mapply(function(a, b) max(length(a), length(b), 1L),
                                  label_lines, desc_lines, USE.NAMES = FALSE)
            # y 网格: 顶 标题 表头 行... 底
            y_title  <- 0.95
            y_header <- 0.85
            row_top  <- 0.79
            row_bot  <- 0.04
            band     <- row_top - row_bot
            row_h_i  <- band * row_weights / sum(row_weights)
            # Center y of each row = top - cumulative previous heights - half this row
            cum_top  <- row_top - c(0, cumsum(row_h_i)[-n])
            y_rows   <- cum_top - row_h_i / 2
            ggplot() +
              # 标题
              annotate("text", x = x_label, y = y_title, label = title_zh, hjust = 0, vjust = 0.5,
                       size = title_size, family = zh_f, fontface = "bold", color = "#111827") +
              # 表头
              annotate("rect", xmin = 0, xmax = 1, ymin = y_header - 0.035, ymax = y_header + 0.035,
                       fill = header_color) +
              annotate("text", x = x_label, y = y_header, label = "项", hjust = 0, vjust = 0.5,
                       size = body_size, family = zh_f, fontface = "bold", color = "white") +
              annotate("text", x = x_desc,  y = y_header, label = "含义", hjust = 0, vjust = 0.5,
                       size = body_size, family = zh_f, fontface = "bold", color = "white") +
              # 行交替背景 — 每行高度根据 row_weights 自适应
              annotate("rect", xmin = 0, xmax = 1,
                       ymin = y_rows - row_h_i / 2, ymax = y_rows + row_h_i / 2,
                       fill = ifelse(seq_len(n) %% 2 == 0, "#F9FAFB", "#FFFFFF")) +
              # 项 + 含义
              annotate("text", x = x_label, y = y_rows, label = labels, hjust = 0, vjust = 0.5,
                       size = body_size, family = zh_f, color = "#111827", lineheight = 0.95) +
              annotate("text", x = x_desc,  y = y_rows, label = descs, hjust = 0, vjust = 0.5,
                       size = body_size - 0.2, family = zh_f, color = "#374151", lineheight = 0.95) +
              scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
              scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
              theme_void() +
              theme(plot.margin = margin(4, 8, 4, 8))
          }
          mk_explain <- function(title_zh, rows, col_w_npc = NULL) {
            mk_explain_gg(title_zh, rows)
          }

          # 上半页两栏: 等级 + 覆盖率
          explain_tier <- mk_explain("免疫反应等级 (Immune Response Tier)：综合复合分判读", list(
            c("强激活",       "活跃免疫监视/细胞毒效应。CRS 警报阴性下方可判强激活。"),
            c("中等激活",     "部分激活但不充分，需结合其他指标。"),
            c("混合状态",     "激活与抑制并存，个案判断。"),
            c("抑制主导",     "MDSC/TAM/抗原呈递低 主导，提示免疫逃逸或耐药。"),
            c("不可评估",     "残余未解析 ≥ 30%，分类置信度不足。")
          ), col_w_npc = c(0.22, 0.78))

          explain_cov <- mk_explain("覆盖率告警：本次测序能可靠分类的细胞比例", list(
            c("绿-数据可靠",   "残余未解析 < 10%，本次大部分细胞都成功分类，结论可靠。"),
            c("黄-提示",       "残余 10–20%，略多细胞难以归类，主要结论仍可参考。"),
            c("橙-低覆盖",     "残余 20–40%，较多细胞无法分类，重要决策需结合其他证据。"),
            c("红-不可判读",   "残余 ≥ 40%，大量细胞无法归类，不应据此判断比例是否正常。")
          ), col_w_npc = c(0.22, 0.78))

          explain_clin <- mk_explain("临床指标 (Clinical Metrics)", list(
            c("I 型干扰素应答",
              "ISG15/IFI6/MX1 等 9 个干扰素诱导基因阳性比例。<10% 稳态；10-30% 病毒清除或 ICI 起效；30-50% 强应答；>50% 持续异常 (可能 ICI-AE)。"),
            c("核左移指数",
              "未成熟中性粒 / 成熟中性粒比值；> 0.20 警报。化疗后骨髓恢复、严重感染、紧急造血常升高。"),
            c("MDSC 总负担",
              "PMN-MDSC + M-MDSC 占总 WBC %；> 10% 警报。SCLC 等高 MDSC 癌种典型升高，与免疫治疗抗性相关。"),
            c("紧急造血分数",
              "核左移 + 增殖性中性粒 + 未成熟髓系边界 综合分；高值提示骨髓应激。"),
            c("增殖性中性粒细胞 %",
              "MKI67/TOP2A+ 中性粒比例；化疗后骨髓恢复或感染应激典型升高。"),
            c("未成熟髓系边界 %",
              "颗粒程序+单核标志 共表达细胞 (GMP-like / 早幼粒 / M-MDSC 候选)；罕见但临床高价值。"),
            c("HLA 抗原呈递负担",
              "髓系+B+浆细胞 HLA-A/B/C 与 HLA-DR 低表达比例。>30% 触发警报，提示免疫治疗抗性或肿瘤逃逸。")
          ))

          explain_flags <- mk_explain("警报说明 (Risk Flags)", list(
            c("CRS / 细胞因子释放",
              "单核细胞 IL6+IL1B+TNF+S100A8/9+CXCL8 高表达 > 5%；CAR-T / 双抗 治疗后细胞因子风暴风险。"),
            c("干扰素高激活",
              "I 型干扰素应答基因高表达 > 25%；既可能为免疫治疗起效信号，也可能是 IFN 介导的自身免疫 AE (甲状腺炎/心肌炎/间质性肺炎)。"),
            c("骨髓抑制",
              "单核 < 3% 或 未成熟中性粒 / 总中性粒 > 70%（≡ 成熟 < 30%）或 T < 10% WBC；化疗后骨髓抑制期典型表现。注：三项判据均为 WBC 比例派生量，**全部仅对 Q6/免疫细胞分选芯片有效**；大细胞分选 (Q115/达普) 富集大细胞/单核、漏掉淋巴、混淆中性粒成熟度，WBC 比例整体不可靠，故非 Q6 下 BM 抑制不可评估、整体停用（不触发），避免芯片造成的假阳/假阴。"),
            c("HLA 抗原呈递缺陷",
              "髓系+B+浆细胞 HLA-A/B/C 与 HLA-DR 低表达 > 30%；免疫治疗抗性独立预测因子。"),
            c("嗜酸性粒细胞增多",
              "嗜酸 > 5% WBC；免疫治疗 AE / 类过敏 / Th2 反应 / 寄生虫鉴别。"),
            c("核左移",
              "未成熟 / 成熟中性粒比值 > 0.20；骨髓应激 / 紧急造血 / 严重感染常见。"),
            c("MDSC 负担",
              "MDSC > 10% WBC；强免疫抑制环境证据，与免疫治疗耐药相关。"),
            c("免疫治疗 AE 高度关注",
              "嗜酸增多 + 干扰素高激活 同时触发；提示 ICI-AE 高风险 (嗜酸性肺炎 / 心肌炎)。"),
            c("炎症-骨髓抑制并发",
              "CRS 警报 + 骨髓抑制 同时触发；需鉴别 sepsis / CRS / 化疗后等。"),
            c("紧急造血状态",
              "核左移 + (MDSC 或 骨髓抑制) 同时触发；强证据紧急造血。"),
            c("炎症性单核 高发样本",
              "≥ 10 个细胞被识别为炎症驱动 Numbat 表达伪 CNV (IFN+: Type-I IFN response → 全 amp/bamp Numbat 克隆 + 单核; Innate+: NLRP3/TLR4/TREM1/inflammasome 激活 → chr19 amp Numbat 克隆 + 单核)，已从 CTC 计数中剔除并重分类为 “炎症性单核 / IFN+ 或 / Innate+”。临床意义：IFN+ 提示近期接种 / 病毒感染 / 自身免疫; Innate+ 提示急性炎症 / 细菌感染。残余 CNV+ Immune-Imprinted 可能仍含表达伪信号, 建议结合临床信息判读。"),
            c("参考确认白细胞 (Ref-Leuko)",
              "Pan-Leuko 全转录组 ML 参考分类器 (R/03 v5, ip=0.10 winner-takes-all + 父系谱系) 确认为白细胞 (Ref_T/NK/B/Monocyte/Neutrophil) 但 R/08 strict-aMAD any_leuko 阈值未通过的细胞; Numbat 单染色体 amp/bamp 表达驱动 (非真 DNA 异常)。无典型炎症 signature; 不计入 CTC, 也不计入 Hyper_Inflammation_Sample 警报。临床意义: 仅说明分类器一致性 — 是常规白细胞底色 (无炎症 / 无感染信号)。")
          ))

          # 写 PDF (2 页)
          pdf_v5_path <- file.path(reports_dir,
            sprintf("report_Immune_Summary_v5_%s_%s_%s.pdf",
                    p_id, sid, format(Sys.time(), "%Y%m%d_%H%M%S")))
          # cairo_pdf with onefile=TRUE: 多页输出
          # 第 1 页：抬头 + [临床指标 | 活跃警报] + [CBC | overlay]，保持精简可读。
          layout_top  <- p_hdr
          layout_mid  <- arrangeGrob(p_clin, p_active, ncol = 2, widths = c(1.0, 0.9))
          layout_bot  <- arrangeGrob(p_cbc, p_ov, ncol = 2, widths = c(1.1, 0.9))
          page1_grob  <- arrangeGrob(layout_top, layout_mid, layout_bot, ncol = 1,
                                      heights = c(0.18, 0.42, 0.40))
          # 第 2 页（证据明细）：全宽。BM 判定门证据表 + 全部 11 项警报数值/阈值/状态。
          ev_title    <- textGrob("免疫警报证据明细", x = 0.02, hjust = 0,
                           gp = gpar(fontfamily = zh_f, fontsize = 17, fontface = "bold", col = "#111827"))
          bm_total_verdict <- if (!isTRUE(summary_row$WBC_Differential_Reference_Valid))
                                "未评估（非 Q6 芯片：WBC 比例不可靠，三门停用）"
                              else if (isTRUE(summary_row$BM_Suppression_Alert)) "[!] 触发"
                              else "未触发"
          bm_title    <- textGrob(sprintf("骨髓抑制 (BM Suppression) 判定门证据 — 总判定: %s（任一计入门触发即触发；全部判据仅 Q6 芯片有效）",
                                          bm_total_verdict),
                           x = 0.02, hjust = 0,
                           gp = gpar(fontfamily = zh_f, fontsize = 12, fontface = "bold", col = "#334155"))
          # 未成熟中性粒占比为左移代理 (> 70% 提示骨髓抑制/紧急造血)；其余成熟池含
          # PMN-MDSC / 活化中性粒，不等于功能正常，MDSC 负担见警报表。
          bm_note     <- textGrob("注：未成熟中性粒/PMN 为左移代理 (> 70% 触发)，仅 Q6 芯片有效（非 Q6 大细胞分选混淆中性粒成熟度，标未评估）；其余成熟池含 PMN-MDSC / 活化中性粒，不代表功能正常，MDSC 负担见下方警报表。",
                           x = 0.02, hjust = 0,
                           gp = gpar(fontfamily = zh_f, fontsize = 8.5, col = "#6B7280"))
          fl_title    <- textGrob("全部免疫警报 — 数值 / 阈值 / 状态（阈值含方向，逐行标注）", x = 0.02, hjust = 0,
                           gp = gpar(fontfamily = zh_f, fontsize = 12, fontface = "bold", col = "#334155"))
          evidence_grob <- arrangeGrob(ev_title, bm_title, p_bm_gate, bm_note, fl_title, p_flags_full,
                                       ncol = 1, heights = c(0.07, 0.06, 0.25, 0.04, 0.06, 0.52))
          page3_top   <- arrangeGrob(explain_tier, explain_cov, ncol = 2, widths = c(1.0, 1.0))
          page3_grob  <- arrangeGrob(page3_top, explain_clin, explain_flags, ncol = 1,
                                      heights = c(0.25, 0.30, 0.45))
          cairo_pdf(pdf_v5_path, width = 13.5, height = 9.5, onefile = TRUE)
          grid::grid.newpage(); grid::grid.draw(page1_grob)
          grid::grid.newpage(); grid::grid.draw(evidence_grob)
          grid::grid.newpage(); grid::grid.draw(page3_grob)
          dev.off()
          showtext_auto(enable = FALSE)
          v10_log$info(sprintf("Phase 3c: PDF Immune Summary (3 pages) → %s", basename(pdf_v5_path)))
        }, error = function(e) {
          v10_log$warning(sprintf("Phase 3c PDF generation failed (non-fatal): %s",
                                   conditionMessage(e)))
        })
      }

      integrated_report <- tryCatch({
        write_integrated_clinical_report(
          sid, sample_dir, p_id, summary_row,
          pan_leuko_appendix_pdf = pan_leuko_appendix_pdf,
          immune_summary_pdf = pdf_v5_path,
          v10_log = v10_log
        )
      }, error = function(e) {
        v10_log$warning(sprintf("Integrated Clinical Report generation failed (non-fatal): %s",
                                conditionMessage(e)))
        list(pdf_path = NA_character_, json_path = NA_character_)
      })
      integrated_report_pdf_path <- integrated_report$pdf_path
      integrated_report_model_path <- integrated_report$json_path

      # Phase 3 audit jsonl stage
      write_strategy_audit(sid, "M09_PanLeuko", "pan_leuko_v5_phase3_summary", list(
        immune_response_tier_p3          = tier_p3,
        immune_response_composite_p3     = round(composite_p3, 4),
        chip_type                        = chip_type_p3,
        wbc_differential_reference_valid = wbc_ref_valid_p3,
        bm_mono_frac_of_wbc_pct          = round(mono_frac_wbc_p3 * 100, 2),
        # LEGACY BM-gate input (early-block-derived, ambient-noisy — item K). This is
        # the quantity the BM_Suppression gate keys on (mature_neu_frac_p3 < 0.30 ≡
        # this > 70%); kept for gate audit trail, NOT the displayed immature fraction.
        bm_gate_immature_neu_frac_legacy_pct = round(immature_neu_frac_p3 * 100, 2),
        bm_t_frac_of_wbc_pct             = round(t_frac_wbc_p3 * 100, 2),
        bm_t_criterion_applied           = wbc_ref_valid_p3,
        # NEW ambient-robust maturation-stage fields (display口径; basis =
        # Assigned_Lineage=="Neutrophil"). NA when not evaluable (中性粒不足/droplet).
        neutrophil_maturation_evaluable  = neu_maturation_evaluable,
        immature_neu_frac_display_pct    = if (neu_maturation_evaluable) round(neu_immature_frac_display * 100, 2) else NA_real_,
        neu_promyelocyte_frac_of_pmn_pct = if (neu_maturation_evaluable) round(n_stage_promyelo / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        neu_band_frac_of_pmn_pct         = if (neu_maturation_evaluable) round(n_stage_band     / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        neu_mature_frac_of_pmn_pct       = if (neu_maturation_evaluable) round(n_stage_mature   / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        neu_unclassified_frac_of_pmn_pct = if (neu_maturation_evaluable) round(n_stage_unclass  / max(n_neu_stage_total,1) * 100, 2) else NA_real_,
        coverage_warning_color           = summary_row$Coverage_Warning,
        n_risk_alerts_active             = sum(c(crs_alert_p3, hyper_ifn_alert_p3,
                                                  bm_alert_p3, hla_alert_p3, eos_alert_p3,
                                                  left_shift_alert, mdsc_burden_alert), na.rm = TRUE),
        n_composite_flags_active         = sum(c(ici_ae_flag_p3, ambig_inflam_bm_p3,
                                                  emergency_granulo_p3), na.rm = TRUE),
        immune_state_summary_csv_path    = summary_path,
        longitudinal_tracker_v5_path     = tracker_v5_file,
        immune_summary_pdf_v5_path       = ifelse(is.na(pdf_v5_path), "(disabled)", pdf_v5_path),
        pan_leuko_technical_appendix_pdf_path = ifelse(is.na(pan_leuko_appendix_pdf), "(disabled)", pan_leuko_appendix_pdf),
        integrated_clinical_report_pdf_path = ifelse(is.na(integrated_report_pdf_path), "(disabled)", integrated_report_pdf_path),
        integrated_clinical_report_model_path = ifelse(is.na(integrated_report_model_path), "(disabled)", integrated_report_model_path),
        v5_phase                          = "Phase 3 — Immune State Summary + Integrated Clinical Report"
      ))
    }
  }

  # ============================================================================
  # v5 Phase 1 — Audit only (docs/pan_leuko_strategy_v5.md §8)
  # 计算 8 个治疗价值 overlay + 患者级 composite Tier + 数据完整性审计字段。
  # 仅写入 _strategy_change_audit.jsonl 的 pan_leuko_v5_phase1_audit stage；
  # 不改 PanLeuko_Class，不改 Pan_Leuko_Metrics CSV 主表，不改 PDF，不动 sobj.rds。
  # 上游 R/03 InferCNV reference 标签完全不变 → R/08 rare-cell clinical report 不受影响。
  # ============================================================================
  v5_enabled <- isTRUE(config$pan_leuko_v5_phase1_enabled %||% TRUE)
  if (v5_enabled) {
    v10_log$info("v5 Phase 1 audit: computing therapy-value overlays + integrity flags")

    # --- 候选基因集（缺则 0 分数）---
    v5_act_lymph_genes  <- cfg$v5_activated_lymphocyte %||% c("GZMK","GZMB","GZMA","PRF1","IFNG","TNF","NKG7","GNLY","CD69","MKI67")
    v5_ifn_genes        <- cfg$v5_type_i_ifn          %||% c("ISG15","IFI6","IFIT1","IFIT3","MX1","OAS1","RSAD2","IFI44L","USP18")
    v5_crs_genes        <- cfg$v5_crs_signature       %||% c("IL6","IL1B","TNF","S100A8","S100A9","CXCL8","NFKBIA","IFNG")
    v5_cyto_genes       <- cfg$v5_cytotoxic_effector  %||% c("GZMB","PRF1","NKG7","GNLY","KLRD1","FCGR3A")
    v5_hla_genes        <- cfg$v5_hla_loss            %||% c("HLA-A","HLA-B","HLA-C","HLA-DRA","HLA-DRB1")
    v5_cycling_genes    <- cfg$v5_cycling_immune      %||% c("MKI67","TOP2A","MCM2","MCM5","PCNA","UBE2C","BIRC5")
    v5_stress_genes     <- cfg$v5_stress_apoptotic    %||% c("HSPA1A","HSPA1B","DNAJB1","FOS","JUN","JUNB","DDIT3","BAX","BCL2L11")

    # --- 计算 fraction = (g_mean score > adaptive_upper) 比例 ---
    frac_overlay <- function(genes, pool_cells, min_floor = 0.05) {
      if (length(pool_cells) == 0) return(list(frac = 0, thr = min_floor, n_pos = 0))
      score <- g_mean(genes, pool_cells)
      thr <- adaptive_upper(score, min_floor = min_floor)
      n_pos <- sum(score > thr, na.rm = TRUE)
      list(frac = n_pos / length(pool_cells), thr = thr, n_pos = n_pos)
    }

    t_nk_cells   <- union(t_cells, nk_cells)
    nk_cd8_cells <- union(nk_cells, cd8_t_cells)
    apc_cells    <- union(union(mono_cells, dc_cells), b_cells)

    act_lymph <- frac_overlay(v5_act_lymph_genes, t_nk_cells, 0.10)
    ifn_resp  <- frac_overlay(v5_ifn_genes, wbc_cells, 0.10)
    crs_sig   <- frac_overlay(v5_crs_genes, mono_cells, 0.10)
    cyto_eff  <- frac_overlay(v5_cyto_genes, nk_cd8_cells, 0.10)
    cycling   <- frac_overlay(v5_cycling_genes, wbc_cells, 0.10)
    stress_ap <- frac_overlay(v5_stress_genes, wbc_cells, 0.10)

    # HLA_Loss_Burden: 反向 — fraction of cells with HLA_score < adaptive_down_threshold
    hla_loss_frac <- 0; hla_loss_thr <- 0.05
    if (length(apc_cells) > 0) {
      hla_score <- g_mean(v5_hla_genes, apc_cells)
      hla_loss_thr <- adaptive_down_threshold(hla_score, n_mads = 1.5)
      hla_loss_frac <- sum(hla_score < hla_loss_thr, na.rm = TRUE) / length(apc_cells)
    }

    # Hyper_IFN_Alert: 复合 — Type_I_IFN 极端高 (> aMAD * 1.5) AND Activated_Lymph 同时高
    hyper_ifn_thr  <- ifn_resp$thr * 1.5
    hyper_ifn_frac <- 0
    if (length(wbc_cells) > 0) {
      ifn_sc <- g_mean(v5_ifn_genes, wbc_cells)
      act_sc <- g_mean(v5_act_lymph_genes, wbc_cells)
      hyper_ifn_frac <- sum(ifn_sc > hyper_ifn_thr & act_sc > act_lymph$thr, na.rm = TRUE) / length(wbc_cells)
    }

    # --- 患者级 composite Immune_Response_Tier ---
    pmn_mdsc_frac    <- length(pmn_mdsc_cells) / max(length(wbc_cells), 1)
    m_mdsc_frac      <- length(m_mdsc_cells)   / max(length(wbc_cells), 1)
    tam_frac         <- length(tam_cells)      / max(length(wbc_cells), 1)
    ap_low_frac      <- length(ap_low_cells)   / max(length(wbc_cells), 1)
    immune_composite <- 0.30 * act_lymph$frac +
                       0.20 * cyto_eff$frac +
                       0.20 * pmin(ifn_resp$frac, 0.30) -
                       0.30 * (pmn_mdsc_frac + m_mdsc_frac + tam_frac) -
                       0.20 * ap_low_frac

    immune_tier <- if (immune_composite > 0.40 && crs_sig$frac < 0.05) "Strong_Activation"
                  else if (immune_composite > 0.20) "Moderate_Activation"
                  else if (immune_composite >= -0.10) "Mixed"
                  else "Suppression_Dominant"

    # 覆盖率告警: residual > 30% 时 Tier 抑制 (§4.4 守则)
    total_wbc_like <- length(wbc_cells)
    residual_frac  <- length(unresolved_wbc_cells) / max(total_wbc_like, 1)
    if (residual_frac > 0.30) immune_tier <- "Not_Evaluable"

    # --- Treatment Risk Flags (§4.3) ---
    # Phase 1 audit-only: 仍用 strict 占位 0 (嗜酸无 Ref_Label 池, strict eos ≈ 0)。
    # 故此处 v5_eosinophilia_alert 恒 FALSE，与 phase-3 生产 Eosinophilia_Alert
    # (Q6 门 + expanded eos% > 5, 已激活) 口径不同——这是有意分流: phase-1 是
    # strict-only audit, phase-3 是 §11.2 合约字段。不要据此误判 phase-3 未实现。
    eos_strict_frac  <- 0  # Phase 1: strict 占位 (见上注); 生产口径在 phase-3
    crs_alert            <- crs_sig$frac > 0.05
    hyper_ifn_alert      <- hyper_ifn_frac > 0.05  # 调小阈值，Phase 1 收集分布
    # BM_Suppression 三门全部 WBC-比例派生，仅 Q6 芯片有效（与 phase-3
    # BM_Suppression_Alert 同口径）：非 Q6 大细胞分选使 WBC 比例整体不可靠 → 不评估、
    # 不触发。本地重算芯片门（phase-3 的 wbc_ref_valid_p3 在本审计块作用域不保证可用）。
    bm_wbc_ref_valid     <- identical(get_chip_type(sid, snapshot_path = config$chip_snapshot %||% NULL), "Q6")
    bm_suppression_alert <- bm_wbc_ref_valid &&
                            ((length(mono_cells) / max(total_wbc_like, 1)) < 0.03 ||
                             (length(mature_neu_cells) / max(length(pmn_cells), 1)) < 0.30 ||
                             (length(t_cells) / max(total_wbc_like, 1)) < 0.10)
    hla_loss_alert       <- hla_loss_frac > 0.30
    eosinophilia_alert   <- eos_strict_frac > 0.05
    ici_ae_flag          <- eosinophilia_alert && hyper_ifn_alert
    ambig_inflam_bm_flag <- crs_alert && bm_suppression_alert

    # --- §6.5 I 组: operational / data integrity ---
    # mono_subtype_coverage_failure
    mono_subtype_sum <- length(classical_mono_cells) + length(intermediate_mono_cells) + length(nonclassical_mono_cells)
    mono_subtype_fail <- length(mono_cells) >= 100 && mono_subtype_sum == 0

    # dc_to_mono_ratio
    dc_mono_ratio <- if (length(mono_cells) > 0) length(dc_cells) / length(mono_cells) else NA

    # denominator_invariant: Total WBC == T + B + NK + Mono + Neu + Unresolved
    sum_main <- length(t_cells) + length(b_cells) + length(nk_cells) +
                length(mono_cells) + length(pmn_cells) + length(unresolved_wbc_cells)
    denom_residual <- abs(sum_main - total_wbc_like)
    denom_invariant_pass <- denom_residual <= 1

    # duplicate_pan_leuko_metrics_flag
    metric_files <- list.files(metrics_dir, pattern = "_Pan_Leuko_Metrics_R\\.csv$", full.names = TRUE)
    dup_flag  <- length(metric_files) > 1
    dup_paths <- if (dup_flag) paste(basename(metric_files), collapse = ";") else ""

    # --- 检测 HD vs PT cohort 用于 rescue specificity ---
    is_hd_cohort <- if (!is.null(dataset_cfg$cohort)) {
      tolower(as.character(dataset_cfg$cohort)) %in% c("hd","healthy","control","healthy_donor")
    } else {
      grepl("^HD[_-]", p_id, ignore.case = TRUE)
    }

    # --- 写 v5 Phase 1 audit stage ---
    write_strategy_audit(sid, "M09_PanLeuko", "pan_leuko_v5_phase1_audit", list(
      # A. overlay fractions
      v5_activated_lymphocyte_frac      = round(act_lymph$frac, 4),
      v5_activated_lymphocyte_thr       = round(act_lymph$thr, 4),
      v5_activated_lymphocyte_n_pos     = act_lymph$n_pos,
      v5_type_i_ifn_response_frac       = round(ifn_resp$frac, 4),
      v5_type_i_ifn_response_thr        = round(ifn_resp$thr, 4),
      v5_crs_signature_frac             = round(crs_sig$frac, 4),
      v5_crs_signature_thr              = round(crs_sig$thr, 4),
      v5_hyper_ifn_alert_frac           = round(hyper_ifn_frac, 4),
      v5_hyper_ifn_alert_thr            = round(hyper_ifn_thr, 4),
      v5_cytotoxic_effector_frac        = round(cyto_eff$frac, 4),
      v5_cytotoxic_effector_thr         = round(cyto_eff$thr, 4),
      v5_hla_loss_burden_frac           = round(hla_loss_frac, 4),
      v5_hla_loss_burden_thr            = round(hla_loss_thr, 4),
      v5_cycling_immune_like_frac       = round(cycling$frac, 4),
      v5_stress_apoptotic_score_frac    = round(stress_ap$frac, 4),
      # B. patient-level composite
      v5_immune_response_composite      = round(immune_composite, 4),
      v5_immune_response_tier           = immune_tier,
      v5_exhaustion_reactivation_index  = round(length(texstem_cells) / max(length(tex_cells) + 1, 1), 4),
      v5_bm_suppression_immature_ratio  = round(length(immature_neu_cells) / max(length(pmn_cells), 1), 4),
      # C. risk flags
      v5_crs_alert                      = crs_alert,
      v5_hyper_ifn_alert                = hyper_ifn_alert,
      v5_bm_suppression_alert           = bm_suppression_alert,
      v5_hla_loss_alert                 = hla_loss_alert,
      v5_eosinophilia_alert             = eosinophilia_alert,
      v5_ici_ae_high_concern_flag       = ici_ae_flag,
      v5_ambig_inflam_bm_co_alert       = ambig_inflam_bm_flag,
      # D. data integrity (§6.5 I 组)
      v5_mono_subtype_coverage_failure  = mono_subtype_fail,
      v5_mono_subtype_sum               = mono_subtype_sum,
      v5_dc_to_mono_ratio               = round(dc_mono_ratio, 4),
      v5_metrics_denominator_invariant_pass = denom_invariant_pass,
      v5_metrics_denominator_residual   = denom_residual,
      v5_duplicate_pan_leuko_metrics_flag   = dup_flag,
      v5_duplicate_pan_leuko_csv_paths      = dup_paths,
      # E. cohort + coverage
      v5_is_hd_cohort                   = is_hd_cohort,
      v5_residual_unresolved_fraction   = round(residual_frac, 4),
      v5_total_wbc_like                 = total_wbc_like,
      v5_phase                          = "Phase 1 — audit only (no classification change)"
    ))

    v10_log$info(sprintf(
      "v5 Phase 1 audit complete: tier=%s | composite=%.3f | residual=%.1f%% | mono_subtype_fail=%s | dc/mono=%.2f | denom_pass=%s | flags(CRS=%s,IFN=%s,BM=%s,HLA=%s)",
      immune_tier, immune_composite, 100 * residual_frac,
      mono_subtype_fail, dc_mono_ratio, denom_invariant_pass,
      crs_alert, hyper_ifn_alert, bm_suppression_alert, hla_loss_alert
    ))
  }
}

for (s in config$samples) {
  build_pan_leuko(s$id)
}
