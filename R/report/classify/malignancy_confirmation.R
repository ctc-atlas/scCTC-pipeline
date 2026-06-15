# =============================================================================
# R/report/classify/malignancy_confirmation.R
# Advisory population-level malignancy-confirmation confidence ("可伪造性阶梯").
#
# 对一个样本的 Verified_Tumor 群体，整合多条**失效机制不同**的证据，给出恶性确认
# 置信度分级（§0.18 / 案例 §5.10）。ADVISORY ONLY：不改 CNV_Verify_Status / 计数 /
# CTC 判定 / benchmark golden，只新增 advisory 列 + 报告面板。
#
# 阶梯（顶 → 底）：
#   ALLELE_CONFIRMED  — 有 **焦点等位失衡**（二倍体不可伪造，§0.18"强"层）。由
#                       baf_imbalance.R 给出，采信终轮 numbat **segs_consensus** 的统计场
#                       (LLR_y/n_snps/span)。这是唯一能单独定"顶级"的轴。
#   EXPRESSION_STRONG — 表达 + **Numbat 克隆后验**(Confident_CNV) 强 + SCEVAN 一致，但
#                       **无焦点等位失衡**（如 WGD：等位静默，BAF 物理上看不见）。注意
#                       Confident_CNV 的"BAF"指克隆归属后验 p_cnv，**不是**杂合 SNP 失衡，
#                       故不能据此判"等位确认"——这是相对旧版的**降级**（旧版叫 HIGH）。
#   MODERATE / LOW_FAINT(强证据细胞极少) / SUSPECT_LINEAGE(中性粒逃逸高)
#
# NONE/无焦点失衡 **≠ 不恶性**：WGD 等位静默 + Numbat min_LLR 滤弱段；这些群恶性性靠
# 表达 + SCEVAN + 非中性粒(转录组)支撑，BAF 只是加不了独立的"强"层一条腿。
#
# 阈值见 R/report/shared_thresholds.R（malignancy_confirmation_thresholds / baf_imbalance_thresholds）。
# 依赖：R/report/classify/baf_imbalance.R 须先 source。
# =============================================================================

compute_malignancy_confirmation <- function(meta, sid = NA_character_, config = NULL, sample_dir = NULL) {
  th <- malignancy_confirmation_thresholds(config)
  has <- function(col) col %in% names(meta)
  `%or%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

  status <- if (has("CNV_Verify_Status")) as.character(meta$CNV_Verify_Status) else rep(NA_character_, nrow(meta))
  vt <- which(status == "Verified_Tumor")
  n_vt <- length(vt)

  # ── "强"层：焦点等位失衡确认（采信 numbat segs_consensus 统计场；需 sample_dir）──────
  baf <- tryCatch(
    compute_baf_imbalance_confirmation(meta, sample_dir, config),
    error = function(e) list(verdict = "NO_ALLELE_DATA", segs = NULL, best = NULL,
                             n_strong = 0L, n_supported = 0L, n_chr19 = 0L,
                             n_vt = NA_integer_, low_cells = FALSE)
  )
  baf_verdict <- baf$verdict %or% "NO_ALLELE_DATA"
  caveat <- if (isTRUE(baf$low_cells)) sprintf("（小群 n_cells=%s，ADO 风险，建议看图核）", baf$n_vt %or% "?") else ""
  baf_cn <- c(
    ALLELE_CONFIRMED = paste0("有强等位失衡（LLR_y≥强阈，臂级+密 SNP）", caveat),
    ALLELE_SUPPORTED = paste0("有弱等位支持（LLR_y 中等/小群，未达强阈）", caveat),
    CHR19_ONLY       = "仅 chr19（已知伪影热点，已排除）",
    NONE             = "无焦点等位失衡（如 WGD 等位静默）",
    NO_ALLELE_DATA   = "无 allele 数据（numbat 未跑或无 segs_consensus）"
  )[[baf_verdict]]
  baf_best_txt <- if (!is.null(baf$best))
    with(baf$best, sprintf("chr%s:%s（%s）LLR_y=%.1f · n_snps=%d · 跨度%.0fMb",
                           chrom, state, tier, llr_y, n_snps, mb))
  else "—"

  base <- list(
    sample_id = sid, n_verified_tumor = n_vt, grade = "NO_TUMOR",
    grade_cn = "无 Verified_Tumor", confident_frac = NA_real_, scevan_frac = NA_real_,
    neutro_escape_frac = NA_real_, faintness_ratio = NA_real_,
    baf = baf, baf_verdict = baf_verdict, baf_cn = baf_cn, baf_best_txt = baf_best_txt,
    rationale = "无 Verified_Tumor 细胞，未做恶性确认分级。", thresholds = th
  )
  if (n_vt == 0L) return(base)

  ev   <- if (has("CNV_Evidence_Class")) as.character(meta$CNV_Evidence_Class[vt]) else rep(NA_character_, n_vt)
  scev <- if (has("SCEVAN_Status"))      as.character(meta$SCEVAN_Status[vt])      else rep(NA_character_, n_vt)
  esc  <- if (has("Neutrophil_Tumor_Escape_Flag")) as.logical(meta$Neutrophil_Tumor_Escape_Flag[vt]) else rep(NA, n_vt)

  # confident_frac = Confident_CNV 占比 = 表达 high + Numbat 克隆后验 p_cnv high/moderate。
  # 注意：这是"表达 + 克隆后验"强，**不是焦点等位失衡**（见文件头降级说明）。
  confident_frac     <- mean(ev == "Confident_CNV", na.rm = TRUE)
  scevan_frac        <- if (all(is.na(scev))) NA_real_ else mean(scev == "tumor", na.rm = TRUE)
  neutro_escape_frac <- if (all(is.na(esc)))  0       else mean(esc, na.rm = TRUE)
  faintness_ratio    <- confident_frac / th$spikein_confident_baseline
  allele_confirmed   <- identical(baf_verdict, "ALLELE_CONFIRMED")
  allele_supported   <- identical(baf_verdict, "ALLELE_SUPPORTED")

  # 强表达证据：表达 + Numbat 克隆后验(Confident_CNV) + SCEVAN 一致。
  # 注意**不含** neutro 约束：neutro_escape_frac 由 Neutrophil_Tumor_Escape_Flag 聚合，
  # 触发阈值低、在中性粒高背景下被 ambient 灌爆（§0.18"均匀=ambient不是身份"；本季已直接
  # 证 SCLC CTC 谱系基因比真中性粒低 10×）。真中性粒已被上游 Canonical_Neutrophil_Hard_
  # Negative 降级出 Verified_Tumor，这里不会再出现。故 escape 不作 EXPRESSION_STRONG 否决项。
  expr_strong <- !is.na(confident_frac) && !is.na(scevan_frac) &&
                 confident_frac >= th$high_confident_min &&
                 scevan_frac    >= th$high_scevan_min
  # 分级（顺序即优先级）：强等位确认 > 弱等位支持 > 表达强 > 谱系存疑(兜底) > faint/中等
  grade <-
    if (n_vt < th$min_population) "INSUFFICIENT"
    else if (allele_confirmed) "ALLELE_CONFIRMED"
    else if (allele_supported) "ALLELE_SUPPORTED"
    else if (expr_strong) "EXPRESSION_STRONG"
    else if (!is.na(confident_frac) && confident_frac < th$faint_confident_max &&
             !is.na(neutro_escape_frac) && neutro_escape_frac > th$suspect_neutro_min) "SUSPECT_LINEAGE"
    else if (!is.na(confident_frac) && confident_frac < th$faint_confident_max) "LOW_FAINT"
    else "MODERATE"

  grade_cn <- c(
    ALLELE_CONFIRMED  = "强等位确认（臂级 del/loh/amp 失衡，LLR_y≥强阈、密 SNP，二倍体不可伪造）",
    ALLELE_SUPPORTED  = "弱等位支持（有真焦点失衡但 LLR_y 中等/小群，未达强确认阈）",
    EXPRESSION_STRONG = "表达强（表达+Numbat克隆后验+SCEVAN 一致；无焦点等位失衡，如 WGD 等位静默。中性粒逃逸即便高也多为 ambient，不否决）",
    MODERATE          = "中置信（证据中等/独立方法部分一致）",
    LOW_FAINT         = "低置信·faint（强证据细胞极少，疑低纯度/低捕获）",
    SUSPECT_LINEAGE   = "低置信·谱系存疑（表达证据不强 + 中性粒逃逸高，疑 ambient/伪影）",
    INSUFFICIENT      = "群体过小，不足以分级",
    NO_TUMOR          = "无 Verified_Tumor"
  )[[grade]]

  rationale <- sprintf(
    "恶性确认分级 = %s（%s）。Verified_Tumor=%d。【强层】BAF 焦点等位确认 = %s（%s；最强 %s）。【中层】表达+Numbat克隆后验强(Confident_CNV)占比=%.0f%%（spike-in 基线 %.0f%%，faintness=%.2f×）；SCEVAN(独立算法)判 tumor=%.0f%%；中性粒逃逸=%.0f%%。本分级为 ADVISORY，不改恶性计数与 CTC 判定。WGD/平衡群天然无焦点失衡（NONE≠不恶性）。（§0.18 / docs/lessons_learned.md §5.10）",
    grade, grade_cn, n_vt, baf_verdict, baf_cn, baf_best_txt,
    100 * confident_frac, 100 * th$spikein_confident_baseline, faintness_ratio,
    100 * ifelse(is.na(scevan_frac), NA, scevan_frac),
    100 * ifelse(is.na(neutro_escape_frac), NA, neutro_escape_frac)
  )

  list(
    sample_id = sid, n_verified_tumor = n_vt, grade = grade, grade_cn = grade_cn,
    confident_frac = confident_frac, scevan_frac = scevan_frac,
    neutro_escape_frac = neutro_escape_frac, faintness_ratio = faintness_ratio,
    baf = baf, baf_verdict = baf_verdict, baf_cn = baf_cn, baf_best_txt = baf_best_txt,
    rationale = rationale, thresholds = th
  )
}

# 落盘 advisory CSV（摘要；per-segment BAF 表由 write_baf_imbalance_table 另写）。
write_malignancy_confirmation <- function(conf, sample_dir, sid) {
  df <- data.frame(
    sample_id = conf$sample_id, n_verified_tumor = conf$n_verified_tumor,
    grade = conf$grade,
    baf_imbalance_verdict = conf$baf_verdict %||% NA_character_,
    baf_n_strong = conf$baf$n_strong %||% NA_integer_,
    baf_n_supported = conf$baf$n_supported %||% NA_integer_,
    baf_low_cells = isTRUE(conf$baf$low_cells),
    baf_best = conf$baf_best_txt %||% NA_character_,
    confident_frac = conf$confident_frac, scevan_frac = conf$scevan_frac,
    neutro_escape_frac = conf$neutro_escape_frac, faintness_ratio = conf$faintness_ratio,
    rationale = conf$rationale, stringsAsFactors = FALSE
  )
  proc <- file.path(sample_dir, "processed")
  if (!dir.exists(proc)) dir.create(proc, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(proc, paste0(sid, "_malignancy_confirmation.csv"))
  utils::write.csv(df, out, row.names = FALSE)
  out
}
