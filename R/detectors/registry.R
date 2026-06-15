# =============================================================================
# R/detectors/registry.R — 从 config 构建检测器列表 + read 调度 + 依赖预检
# =============================================================================
# 设计文档：docs/improvement/malignancy_detector_refactor_design_opencode_v1_20260521.md §3.1 / §4 / §6[C]
#
# 职责：
#   1. 检测器构造器注册表：detector_*.R 用 register_detector_constructor() 登记自己。
#   2. build_detector_registry(config)：读 config$malignancy_detectors，逐项实例化。
#   3. 依赖预检：detector$requires 的工件是否就位。
#   4. read 调度：read_all_detectors() 调用各 detector$read(ctx)，校验后纵向拼接成
#      公共长表 cell_evidence_long。
#
# 本文件纯机制、无分类逻辑，依赖 contract.R。Step 1 阶段不改变分类行为（§12）。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# contract.R 必须先 source（提供 new_detector / validate_* / empty_evidence_long /
# EVIDENCE_LONG_COLS）。由 detectors 加载器按 contract.R → registry.R → detector_*.R
# 顺序 source；此处只做硬性前置检查。
if (!exists("EVIDENCE_LONG_COLS")) {
  stop("registry.R 依赖 contract.R —— 请先 source('R/detectors/contract.R')")
}

# ---- 检测器构造器注册表 -----------------------------------------------------
# detector_*.R 在被 source 时调用 register_detector_constructor()。
# 构造器签名：function(detector_cfg, name) -> detector（经 new_detector 校验）。

.detector_ctors <- new.env(parent = emptyenv())

register_detector_constructor <- function(name, ctor) {
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    stop("register_detector_constructor(): name 必须是非空单字符串")
  }
  if (!is.function(ctor)) {
    stop(sprintf("register_detector_constructor('%s'): ctor 必须是函数", name))
  }
  assign(name, ctor, envir = .detector_ctors)
  invisible(TRUE)
}

registered_detector_names <- function() ls(.detector_ctors, sorted = TRUE)

# ---- 依赖预检 ---------------------------------------------------------------
# detector$requires 里的 token → 相对 sample_dir 的工件路径。
# 新检测器加 token 时在此登记；resolver 只判断"文件/目录是否存在"。

REQUIREMENT_PATHS <- list(
  infercnv_obj      = file.path("infercnv", "run.final.infercnv_obj"),
  numbat_dir        = "numbat",
  scevan_output     = file.path("scevan", "output"),
  final_malignant   = file.path("processed", "%s_final_malignant_barcodes.csv"),
  phased_allele     = file.path("pileup", "phased", "df_allele.tsv.gz"),
  scvi_ood          = file.path("scvi_ood", "scores.csv")
)

# 返回 list(ok = logical, missing = character)。
detector_requires_satisfied <- function(detector, ctx) {
  reqs <- detector$requires
  if (length(reqs) == 0L) return(list(ok = TRUE, missing = character(0)))
  sid <- basename(ctx$sample_dir)
  missing <- character(0)
  for (tok in reqs) {
    rel <- REQUIREMENT_PATHS[[tok]]
    if (is.null(rel)) {
      stop(sprintf("detector '%s' 的 requires token '%s' 未在 REQUIREMENT_PATHS 登记",
                   detector$name, tok))
    }
    if (grepl("%s", rel, fixed = TRUE)) rel <- sprintf(rel, sid)
    if (!file.exists(file.path(ctx$sample_dir, rel))) missing <- c(missing, tok)
  }
  list(ok = length(missing) == 0L, missing = missing)
}

# ---- 从 config 构建注册表 ---------------------------------------------------
# config$malignancy_detectors 是 named list（§8）：每个名字对应一个检测器配置块，
# 含 kind / weight / enabled / requires 等。只实例化已登记构造器的检测器。

build_detector_registry <- function(config, logger = NULL) {
  log_warn <- function(m) if (!is.null(logger)) logger$warning(m) else warning(m)
  det_cfgs <- config$malignancy_detectors %||% list()
  if (length(det_cfgs) == 0L) {
    log_warn("config$malignancy_detectors 为空；检测器注册表为空。")
    return(list())
  }
  registry <- list()
  for (name in names(det_cfgs)) {
    if (!exists(name, envir = .detector_ctors, inherits = FALSE)) {
      log_warn(sprintf("config 列出检测器 '%s' 但无对应构造器（detector_%s.R 未 source？）跳过。",
                       name, name))
      next
    }
    ctor <- get(name, envir = .detector_ctors, inherits = FALSE)
    detector <- ctor(det_cfgs[[name]], name)
    validate_detector(detector)
    registry[[name]] <- detector
  }
  registry
}

# ---- read 调度 --------------------------------------------------------------
# ctx = list(sample_dir, meta, config, logger)。不含 sobj（§4.1：detectors 不消费原始 counts）。

# 单个检测器：enabled 门控 + requires 预检 + 调 read + 校验。
# disabled / 预检失败 → 返回 0 行长表并记录原因（fusion 自然忽略；audit 另行记录缺席）。
read_detector <- function(detector, ctx) {
  log_info <- function(m) if (!is.null(ctx$logger)) ctx$logger$info(m) else message(m)
  if (!isTRUE(detector$enabled)) {
    log_info(sprintf("[detector:%s] disabled — 跳过。", detector$name))
    return(empty_evidence_long())
  }
  pre <- detector_requires_satisfied(detector, ctx)
  if (!pre$ok) {
    log_info(sprintf("[detector:%s] 缺工件 [%s] — 跳过。",
                     detector$name, paste(pre$missing, collapse = ", ")))
    return(empty_evidence_long())
  }
  ev <- tryCatch(
    detector$read(ctx),
    error = function(e) {
      log_info(sprintf("[detector:%s] read() 失败: %s", detector$name, conditionMessage(e)))
      empty_evidence_long()
    }
  )
  validate_evidence_long(ev)
  ev
}

# 全部检测器 → 单张 cell_evidence_long。
read_all_detectors <- function(registry, ctx) {
  if (length(registry) == 0L) return(empty_evidence_long())
  parts <- lapply(registry, read_detector, ctx = ctx)
  out <- do.call(rbind, c(parts, list(make.row.names = FALSE)))
  if (is.null(out)) out <- empty_evidence_long()
  validate_evidence_long(out)
  out[, EVIDENCE_LONG_COLS, drop = FALSE]
}
