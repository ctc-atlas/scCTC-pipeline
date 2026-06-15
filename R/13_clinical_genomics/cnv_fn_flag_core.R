# R/13_clinical_genomics/cnv_fn_flag_core.R
# -----------------------------------------------------------------------------
# Tier-1 微孔假阴不一致 flag —— 可 source 的核心判定（无副作用、无 CLI）。
# 设计：docs/improvement/todo/microwell_mutation_gate_design_20260606.md §Tier 1。
#
# 单一真理源：standalone CLI（cnv_fn_flag.R）与主报告（page7e）都 source 本文件，
# 调用 cnv_fn_flag_for_sample()，保证两侧判定逐字段一致。
#
# 判定（post-hoc 对账，**不改任何细胞 CNV_Verify_Status**）：对一个微孔样本，若
#   (a) Verified_Tumor == 0，且
#   (b) 有 ≥ min_cand 个强表达肿瘤候选（非 Ref_* 身份 + Expression_Only_CNV +
#       Not_Evaluated + CNV_Z_Score > z_bar），且
#   (c) 该患者/样本的临床突变池报告 ≥1 个 Detected driver，
# 则返回 sample-level flag `CNV_FN_SUSPECT_MUTATION_POSITIVE`（仅供人工复核）。
# 突变 visibility = 原始 BAM 碱基覆盖，独立于 CNV 管线 → 真正交；健康样本无
# Detected driver → 自然不触发。
# =============================================================================
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

# config$samples 的 platform 原值 → 规范平台标签
cnv_fn_platform <- function(p) {
  if (grepl("dapu|达普|droplet", p %||% "", ignore.case = TRUE)) "droplet"
  else if (grepl("xingeyuan|新格元|microwell", p %||% "", ignore.case = TRUE)) "microwell"
  else NA_character_
}

# 患者池 / 样本 call 里的 Detected driver（原始 BAM 突变层，独立于 CNV）
cnv_fn_detected_drivers <- function(sid, patient, res_dir) {
  fs <- character(0)
  if (!is.na(patient %||% NA)) fs <- Sys.glob(sprintf("%s/%s/reports/*mutation_pool*.csv", res_dir, patient))
  if (length(fs) == 0)         fs <- Sys.glob(sprintf("%s/%s/reports/*mutation*call*.csv", res_dir, sid))
  if (length(fs) == 0) return(NULL)
  p <- tryCatch(read.csv(sort(fs, decreasing = TRUE)[1], stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(p) || !"call_display" %in% colnames(p)) return(NULL)
  det <- p[grepl("Detected", p$call_display, ignore.case = TRUE), , drop = FALSE]
  if (nrow(det) == 0) return(NULL)
  det[, intersect(c("gene", "name", "maf", "n_alt_q30", "visibility"), colnames(det)), drop = FALSE]
}

# 核心判定。reads 规范产物（final_malignant_barcodes.csv + infercnv_metadata.csv +
# 患者突变池），返回单行 data.frame（触发）或 NULL（不触发）。
# res_dir = 输出根（每样本目录的上一级，例如 /path/to/scRNA-results）。
cnv_fn_flag_for_sample <- function(sid, platform, patient_id, res_dir,
                                   z_bar = 8, min_cand = 3) {
  plat <- cnv_fn_platform(platform)
  if (is.na(plat) || plat != "microwell") return(NULL)              # 仅微孔
  fmb <- sprintf("%s/%s/processed/%s_final_malignant_barcodes.csv", res_dir, sid, sid)
  md  <- sprintf("%s/%s/processed/%s_infercnv_metadata.csv", res_dir, sid, sid)
  if (!file.exists(fmb)) return(NULL)
  d <- tryCatch(read.csv(fmb, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0 || !"CNV_Verify_Status" %in% colnames(d)) return(NULL)
  vt <- sum(d$CNV_Verify_Status == "Verified_Tumor", na.rm = TRUE)
  if (vt > 0) return(NULL)                                          # 已检出肿瘤 → 不 flag
  # 强表达肿瘤候选：非 Ref_* 身份 + Expression_Only_CNV + Not_Evaluated + CNV_Z > z_bar
  is_tumor_cand <- rep(TRUE, nrow(d))
  if (file.exists(md)) {
    m <- tryCatch(read.csv(md, row.names = 1, check.names = FALSE), error = function(e) NULL)
    if (!is.null(m) && "Class" %in% colnames(m)) {
      cls <- m[d$Barcode, "Class"]
      is_tumor_cand <- !grepl("^Ref_", cls) | is.na(cls)
    }
  }
  cand <- is_tumor_cand & d$CNV_Evidence_Class == "Expression_Only_CNV" &
          d$CNV_Verify_Status == "Not_Evaluated" & d$CNV_Z_Score > z_bar & !is.na(d$CNV_Z_Score)
  n_cand <- sum(cand, na.rm = TRUE)
  if (n_cand < min_cand) return(NULL)                               # 候选太少 → 不 flag
  det <- cnv_fn_detected_drivers(sid, patient_id, res_dir)
  if (is.null(det)) return(NULL)                                    # 无 Detected driver → 不触发（健康样本天然被挡）
  drv <- paste(sprintf("%s %s(MAF %.3f)", det$gene, det$name, det$maf %||% NA), collapse = "; ")
  data.frame(sample_id = sid, patient = patient_id %||% NA, platform = plat,
             status = "CNV_FN_SUSPECT_MUTATION_POSITIVE", verified_tumor = vt,
             n_strong_candidates = n_cand,
             max_candidate_cnv_z = round(max(d$CNV_Z_Score[cand], na.rm = TRUE), 1),
             detected_drivers = drv, z_bar = z_bar, min_candidates = min_cand,
             stringsAsFactors = FALSE)
}
