# =============================================================================
# R/detectors/load_detectors.R — 按依赖顺序加载检测器框架
# =============================================================================
# 用法（从仓库根目录）：source("R/detectors/load_detectors.R")
#
# 顺序：contract.R（接口/schema）→ registry.R（构建/调度）→ detector_*.R（各检测器，
# 各自 register_detector_constructor() 登记自己）→ fusion_*.R（Layer 1/2 融合函数）
# → writeback.R（映射链 [E]：融合输出 → meta 回写）。
# 加载后即可 build_detector_registry(config) / read_all_detectors(registry, ctx)，
# 以及 fuse_cnv_layer1()（Layer 1）/ compute_anti_evidence_shadow()（Layer 2）/
# writeback_to_meta()（[E]）。
# =============================================================================

local({
  this <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA_character_)
  dir  <- if (!is.na(this)) dirname(this) else file.path("R", "detectors")
  if (!file.exists(file.path(dir, "contract.R"))) {
    stop("load_detectors.R 找不到 R/detectors/ —— 请从仓库根目录 source。")
  }
  source(file.path(dir, "contract.R"),  local = FALSE)
  source(file.path(dir, "registry.R"),  local = FALSE)
  for (f in sort(list.files(dir, pattern = "^detector_.*\\.R$", full.names = TRUE))) {
    source(f, local = FALSE)
  }
  for (f in sort(list.files(dir, pattern = "^fusion_.*\\.R$", full.names = TRUE))) {
    source(f, local = FALSE)
  }
  source(file.path(dir, "writeback.R"), local = FALSE)   # 依赖 fusion_*.R
})
