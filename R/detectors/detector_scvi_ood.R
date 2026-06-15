# =============================================================================
# R/detectors/detector_scvi_ood.R — scVI OOD anti-evidence 检测器（kind = scvi_ood，shadow）
# =============================================================================
# 读取 sidecar 工件 scvi_ood/scores.csv（python/03c_scvi_ood.py --mode score 在
# scvi-spikein env 产出；run_pipeline.sh 的 scvi_ood 步）。镜像 detector_scevan 的
# "只读工件"模式：detector 不跑 scVI（scVI 训练/编码全在 scvi-spikein env，sc_env 无 scvi-tools）。
#
# OOD 分数 = 冻结参考编码器 latent 到最近 k 个参考细胞的距离（越大 = 越不像参考良性流形 =
# 稀有细胞候选）。依据 scripts/audit/scvi_spikein/ 验证：softmax 置信度已证伪（不用）、
# 每平台独立参考强制（跨平台距离反转）、B/T 良性特异度偏低是 latent 几何（已知 caveat）。
#
# shadow（weight=0）：fusion_anti 只消费 wbc_similarity/splice、不消费 scvi_ood kind，
# 故本检测器仅产出 cell_evidence_long 行（audit 可见），**不进 Anti_Evidence_Score / Final_Subtype**。
# 缺 sidecar（平台未知 / 无匹配参考 / 03c 未跑）→ registry 预检跳过 或 返回 0 行 → 自然 no-op。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

scvi_ood_read <- function(ctx) {
  scores_csv <- file.path(ctx$sample_dir, "scvi_ood", "scores.csv")
  if (!file.exists(scores_csv)) return(empty_evidence_long())

  tbl <- utils::read.csv(scores_csv, stringsAsFactors = FALSE, check.names = FALSE)
  cfg <- (ctx$config$malignancy_detectors %||% list())$scvi_ood %||% list()
  score_col <- cfg$score_column %||% "ScVI_OOD_Score"
  if (nrow(tbl) == 0L || !"barcode" %in% names(tbl) || !score_col %in% names(tbl)) {
    return(empty_evidence_long())
  }

  cells <- as.character(tbl$barcode)
  # 原始 latent-kNN 距离（越大越 OOD）。注意：契约 score ∈ [0,1] 归一化置信度，
  # 而本检测器尚无标定置信度 → score 留 NA_real_，原始距离放 aux（review B2：勿把
  # 越界原始距离塞进公共 score 字段，避免下游按 schema 误读）。距离另在 sidecar CSV 可见。
  dist <- suppressWarnings(as.numeric(tbl[[score_col]]))
  ref_version <- if ("ref_version" %in% names(tbl)) as.character(tbl$ref_version[[1]]) else NA_character_
  platform    <- if ("platform"    %in% names(tbl)) as.character(tbl$platform[[1]])    else NA_character_

  # 可选阈值（绝对 latent-kNN 距离）：高于=候选(tumor)、否则 normal；未配置→uncertain（shadow 默认）。
  thr <- cfg$score_threshold
  call <- if (!is.null(thr)) {
    ifelse(is.na(dist), "not_evaluated", ifelse(dist > as.numeric(thr), "tumor", "normal"))
  } else {
    ifelse(is.na(dist), "not_evaluated", "uncertain")
  }
  status   <- ifelse(is.na(dist), "no_call", "evaluated")
  in_scope <- !is.na(dist)
  aux <- lapply(seq_along(cells), function(i) list(
    scvi_ood_distance = if (is.na(dist[i])) NA_real_ else as.numeric(dist[i]),
    ref_version = ref_version, platform = platform))

  make_evidence_rows(
    cell            = cells,
    detector        = "scvi_ood",
    kind            = "scvi_ood",
    status          = status,
    in_scope        = in_scope,
    call            = call,
    score           = NA_real_,         # 契约 [0,1]：暂无标定置信度 → NA；原始距离在 aux$scvi_ood_distance
    tier            = "missing",        # anti-evidence，无 CNV tier
    source_artifact = scores_csv,
    params_hash     = detector_params_hash(list(score_col = score_col, threshold = thr,
                                                 ref_version = ref_version)),
    aux             = aux
  )
}

register_detector_constructor("scvi_ood", function(cfg, name) {
  new_detector(
    name     = name,
    kind     = cfg$kind %||% "scvi_ood",
    read     = scvi_ood_read,
    enabled  = cfg$enabled %||% TRUE,
    weight   = cfg$weight  %||% 0.0,     # shadow：不进分类
    requires = c("scvi_ood")
  )
})
