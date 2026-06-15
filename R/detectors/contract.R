# =============================================================================
# R/detectors/contract.R — 恶性检测器注册表的接口契约
# =============================================================================
# 设计文档：docs/improvement/malignancy_detector_refactor_design_opencode_v1_20260521.md §4
#
# 定义三样东西，后续所有 detector_*.R / registry.R / fusion_*.R 共用：
#   1. 检测器 list 结构 + 构造器 new_detector()
#   2. 公共长表 cell_evidence_long 的 schema（列名 + 类型 + 枚举）
#   3. 校验器：validate_detector() / validate_evidence_long()
#
# 本文件纯定义、无副作用、可独立 source()，只依赖 base R。
# Step 1 阶段不改变任何分类行为 —— 见 §12。
# =============================================================================

# ---- 枚举常量 ---------------------------------------------------------------

# 检测器 kind（§2.1 五类 + scvi_ood）
DETECTOR_KINDS <- c("cnv_expression", "cnv_allele", "wbc_similarity",
                    "splice", "cnv_anomaly", "scvi_ood")

# evidence 行 status 五态（§4.2）
EVIDENCE_STATUS <- c(
  disabled         = "disabled",          # config 关闭
  missing_artifact = "missing_artifact",   # 工件不存在
  failed           = "failed",             # 解析失败
  no_call          = "no_call",            # 不在评估范围
  evaluated        = "evaluated"           # 正常评估
)

# 每细胞 call（§4.2）
EVIDENCE_CALL <- c("tumor", "normal", "uncertain", "not_evaluated")

# tier（§4.2）
EVIDENCE_TIER <- c("high", "moderate", "low", "negative", "missing")

# ---- 公共长表 schema --------------------------------------------------------
# 列顺序固定；aux 为 list-col，落 CSV 前由 evidence_long_to_serializable() 转 aux_json。

EVIDENCE_LONG_SCHEMA <- list(
  cell            = "character",   # barcode
  detector        = "character",   # 检测器 name
  kind            = "character",   # DETECTOR_KINDS 之一
  in_scope        = "logical",     # 该细胞是否在评估范围内
  call            = "character",   # EVIDENCE_CALL 之一
  score           = "numeric",     # 归一化置信度 [0,1]
  tier            = "character",   # EVIDENCE_TIER 之一
  n_segments      = "integer",     # CNV 段数（NA = 不适用）
  cnv_mb          = "numeric",     # CNV 覆盖 Mb（NA = 不适用）
  clone_id        = "character",   # 克隆 ID（Numbat；NA = 不适用）
  status          = "character",   # EVIDENCE_STATUS 之一
  source_artifact = "character",   # 工件文件路径（provenance）
  params_hash     = "character",   # config 关键参数 MD5
  fallback_reason = "character",   # 降级原因（"" = 无）
  aux             = "list"         # 检测器特有附加字段
)

EVIDENCE_LONG_COLS <- names(EVIDENCE_LONG_SCHEMA)

# 空的 cell_evidence_long（0 行、列类型正确）。
empty_evidence_long <- function() {
  df <- data.frame(
    cell            = character(0),
    detector        = character(0),
    kind            = character(0),
    in_scope        = logical(0),
    call            = character(0),
    score           = numeric(0),
    tier            = character(0),
    n_segments      = integer(0),
    cnv_mb          = numeric(0),
    clone_id        = character(0),
    status          = character(0),
    source_artifact = character(0),
    params_hash     = character(0),
    fallback_reason = character(0),
    stringsAsFactors = FALSE
  )
  df$aux <- vector("list", 0L)
  df[, EVIDENCE_LONG_COLS, drop = FALSE]
}

# 构造一批 evidence 行：标量参数自动回收到 cell 的长度，aux 缺省为空 list。
# 返回的 data.frame 通过 validate_evidence_long()。
make_evidence_rows <- function(cell, detector, kind, status,
                               in_scope = TRUE,
                               call = "not_evaluated",
                               score = NA_real_,
                               tier = "missing",
                               n_segments = NA_integer_,
                               cnv_mb = NA_real_,
                               clone_id = NA_character_,
                               source_artifact = NA_character_,
                               params_hash = NA_character_,
                               fallback_reason = "",
                               aux = NULL) {
  n <- length(cell)
  if (n == 0L) return(empty_evidence_long())
  rc <- function(x, mode) {
    x <- rep(x, length.out = n)
    if (mode == "integer") as.integer(x)
    else if (mode == "numeric") as.numeric(x)
    else if (mode == "logical") as.logical(x)
    else as.character(x)
  }
  df <- data.frame(
    cell            = as.character(cell),
    detector        = rc(detector, "character"),
    kind            = rc(kind, "character"),
    in_scope        = rc(in_scope, "logical"),
    call            = rc(call, "character"),
    score           = rc(score, "numeric"),
    tier            = rc(tier, "character"),
    n_segments      = rc(n_segments, "integer"),
    cnv_mb          = rc(cnv_mb, "numeric"),
    clone_id        = rc(clone_id, "character"),
    status          = rc(status, "character"),
    source_artifact = rc(source_artifact, "character"),
    params_hash     = rc(params_hash, "character"),
    fallback_reason = rc(fallback_reason, "character"),
    stringsAsFactors = FALSE
  )
  if (is.null(aux)) {
    df$aux <- vector("list", n)
  } else if (is.list(aux) && !is.data.frame(aux)) {
    df$aux <- rep(aux, length.out = n)
  } else {
    stop("make_evidence_rows(): `aux` must be NULL or a list")
  }
  df[, EVIDENCE_LONG_COLS, drop = FALSE]
}

# ---- 检测器构造器 -----------------------------------------------------------
# §4.1：检测器只有 read slot，无 run slot。重计算在各自 pipeline step 完成。
# read(ctx) -> cell_evidence_long；ctx = list(sample_dir, meta, config, logger)。

new_detector <- function(name, kind, read,
                          enabled = TRUE, weight = 1.0,
                          requires = character(0)) {
  detector <- list(
    name     = name,
    kind     = kind,
    enabled  = isTRUE(enabled),
    weight   = as.numeric(weight),
    requires = as.character(requires),
    read     = read
  )
  validate_detector(detector)
  detector
}

# ---- 校验器 -----------------------------------------------------------------

validate_detector <- function(detector) {
  req_slots <- c("name", "kind", "enabled", "weight", "requires", "read")
  miss <- setdiff(req_slots, names(detector))
  if (length(miss)) {
    stop(sprintf("detector 缺少 slot: %s", paste(miss, collapse = ", ")))
  }
  if (!is.character(detector$name) || length(detector$name) != 1L ||
      !nzchar(detector$name)) {
    stop("detector$name 必须是非空单字符串")
  }
  if (!detector$kind %in% DETECTOR_KINDS) {
    stop(sprintf("detector '%s' 的 kind '%s' 非法；合法值: %s",
                 detector$name, detector$kind,
                 paste(DETECTOR_KINDS, collapse = ", ")))
  }
  if (!is.function(detector$read)) {
    stop(sprintf("detector '%s' 的 read 必须是函数（只读 slot，无 run slot）",
                 detector$name))
  }
  if (!is.logical(detector$enabled) || length(detector$enabled) != 1L) {
    stop(sprintf("detector '%s' 的 enabled 必须是单 logical", detector$name))
  }
  if (!is.numeric(detector$weight) || length(detector$weight) != 1L) {
    stop(sprintf("detector '%s' 的 weight 必须是单 numeric", detector$name))
  }
  invisible(TRUE)
}

# 校验一张 cell_evidence_long：列齐全、类型正确、枚举值合法。
# strict=TRUE 时枚举越界即报错；FALSE 时返回问题清单字符向量。
validate_evidence_long <- function(df, strict = TRUE) {
  problems <- character(0)
  add <- function(msg) problems <<- c(problems, msg)

  if (!is.data.frame(df)) {
    msg <- "cell_evidence_long 必须是 data.frame"
    if (strict) stop(msg) else return(msg)
  }
  miss <- setdiff(EVIDENCE_LONG_COLS, names(df))
  if (length(miss)) add(sprintf("缺少列: %s", paste(miss, collapse = ", ")))
  extra <- setdiff(names(df), EVIDENCE_LONG_COLS)
  if (length(extra)) add(sprintf("多余列: %s", paste(extra, collapse = ", ")))

  if (length(problems) == 0L && nrow(df) > 0L) {
    type_ok <- list(
      character = is.character, logical = is.logical,
      numeric = is.numeric, integer = is.integer, list = is.list
    )
    for (col in EVIDENCE_LONG_COLS) {
      want <- EVIDENCE_LONG_SCHEMA[[col]]
      if (!type_ok[[want]](df[[col]])) {
        add(sprintf("列 '%s' 类型应为 %s", col, want))
      }
    }
    bad_kind <- setdiff(unique(df$kind), DETECTOR_KINDS)
    if (length(bad_kind)) add(sprintf("非法 kind: %s", paste(bad_kind, collapse = ", ")))
    bad_status <- setdiff(unique(df$status), unname(EVIDENCE_STATUS))
    if (length(bad_status)) add(sprintf("非法 status: %s", paste(bad_status, collapse = ", ")))
    bad_call <- setdiff(unique(df$call), EVIDENCE_CALL)
    if (length(bad_call)) add(sprintf("非法 call: %s", paste(bad_call, collapse = ", ")))
    bad_tier <- setdiff(unique(df$tier), EVIDENCE_TIER)
    if (length(bad_tier)) add(sprintf("非法 tier: %s", paste(bad_tier, collapse = ", ")))
  }

  if (length(problems)) {
    if (strict) stop(paste0("cell_evidence_long 校验失败:\n  ",
                            paste(problems, collapse = "\n  ")))
    return(problems)
  }
  if (strict) invisible(TRUE) else character(0)
}

# config 关键参数 → 稳定 MD5（provenance / 缓存失效用）。
detector_params_hash <- function(params) {
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(params, algo = "md5"))
  }
  tf <- tempfile()
  on.exit(unlink(tf), add = TRUE)
  saveRDS(params, tf)
  unname(tools::md5sum(tf))
}

# aux list-col → aux_json 字符列（落 CSV 前调用；§4.2）。
evidence_long_to_serializable <- function(df) {
  validate_evidence_long(df)
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("evidence_long_to_serializable() 需要 jsonlite 包")
  }
  out <- df[, setdiff(EVIDENCE_LONG_COLS, "aux"), drop = FALSE]
  out$aux_json <- vapply(df$aux, function(a) {
    if (is.null(a) || length(a) == 0L) "" else jsonlite::toJSON(a, auto_unbox = TRUE)
  }, character(1))
  out
}
