# R/06_infercnv_scoring.R
# V14b §3「分层 CNV 证据模型」：InferCNV Z-score + SCEVAN (受限 bundle) → Expression_CNV_Evidence；
# Numbat BAF → BAF_CNV_Evidence；融合为 CNV_Evidence_Class；派生向后兼容的 CNV_Verify_Status。
# 详见 docs/rare_cell_strategy_v14b.md §3 和 docs/cnv_evidence_model.md。

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(numbat)
})

for (pkg in c("mclust", "data.table")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Required package '%s' is not installed; cannot run R/06_infercnv_scoring.R", pkg))
  }
}

# =============================================================================
# V14b 分层 CNV 证据函数（Phase A 骨架；Phase B/C 填充实现）
# =============================================================================

run_scevan_restricted <- function(sobj, suspect_cells, ref_cells,
                                   sample_dir, sid, cfg, v10_log,
                                   counts_layer = NULL) {
  scevan_cfg <- cfg$thresholds$cnv_evidence$scevan %||% list()
  min_suspect_cells <- scevan_cfg$min_suspect_cells %||% 20L
  timeout_s         <- scevan_cfg$timeout_s         %||% 3600L
  par_cores         <- scevan_cfg$par_cores         %||% 4L
  # 重构 Step 0a（malignancy detector refactor §9）：SCEVAN pipelineCNA 含随机步骤，
  # 在 callr 子进程里默认无种子 → 重跑结果漂移，golden 逐字节验证失效。注入确定性种子。
  seed              <- cfg$seed %||% 42L
  output_dir        <- file.path(sample_dir, "scevan", "output")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  if (length(suspect_cells) < min_suspect_cells) {
    v10_log$info(sprintf(
      "SCEVAN skipped: only %d suspect cells (min_suspect_cells=%d).",
      length(suspect_cells), min_suspect_cells
    ))
    return(list(status = "skipped", reason = "too_few_suspects"))
  }

  if (!requireNamespace("SCEVAN", quietly = TRUE)) {
    v10_log$warning("SCEVAN package not available. Skipping SCEVAN restricted run.")
    return(list(status = "skipped", reason = "package_missing"))
  }

  scevan_cells <- unique(c(suspect_cells, ref_cells))
  scevan_cells <- intersect(scevan_cells, colnames(sobj))
  if (is.null(counts_layer)) {
    counts_layer <- GetAssayData(sobj, assay = "RNA", layer = "counts")
  }
  count_mat    <- as.matrix(
    counts_layer[, scevan_cells, drop = FALSE]
  )
  norm_cells   <- intersect(ref_cells, scevan_cells)

  # ── Step 0a：SCEVAN 缓存 ────────────────────────────────────────────────────
  # SCEVAN pipelineCNA 的并行矩阵运算存在浮点归约序非确定性（多线程 BLAS），
  # set.seed 与 par_cores=1 均无法消除（已实测两次）→ 逐次重跑结果漂移，使重构
  # 的 golden 逐字节验证失效。镜像 R/06 既有 Numbat 缓存模式：scevan_cell_calls.csv
  # 存在、比 normalized.rds 新、且输入细胞集哈希一致 → 复用，不重跑。SCEVAN 仅在
  # 输入真变化时重跑；scevan.force_rerun 为逃生开关。
  calls_csv <- file.path(output_dir, "scevan_cell_calls.csv")
  key_file  <- file.path(output_dir, "scevan_cache_key.txt")
  sobj_rds  <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  cells_key <- local({
    tf <- tempfile(); on.exit(unlink(tf), add = TRUE)
    writeLines(sort(scevan_cells), tf)
    paste0(length(scevan_cells), ":", unname(tools::md5sum(tf)))
  })
  cache_valid <- file.exists(calls_csv) && file.exists(key_file) &&
    file.exists(sobj_rds) &&
    file.mtime(calls_csv) > file.mtime(sobj_rds) &&
    identical(readLines(key_file, n = 1L, warn = FALSE), cells_key)
  if (cache_valid && !isTRUE(scevan_cfg$force_rerun)) {
    cached <- tryCatch(
      utils::read.csv(calls_csv, row.names = 1, stringsAsFactors = FALSE,
                      check.names = FALSE),
      error = function(e) NULL)
    if (!is.null(cached) && is.data.frame(cached) && "class" %in% names(cached)) {
      v10_log$info(sprintf(
        "Using cached SCEVAN output: scevan_cell_calls.csv (%d cells).", nrow(cached)))
      return(list(status = "success", classDf = cached))
    }
    v10_log$warning("SCEVAN cache key matched but CSV unreadable; rerunning.")
  }

  use_callr <- requireNamespace("callr", quietly = TRUE)
  if (!use_callr) {
    v10_log$warning("callr package not available. Running SCEVAN without timeout isolation.")
  }

  result <- tryCatch({
    if (use_callr) {
      callr::r(
        function(mat, norm_cells, output_dir, par_cores, seed) {
          suppressPackageStartupMessages(library(SCEVAN))
          set.seed(seed)   # Step 0a：子进程确定性播种
          res <- pipelineCNA(
            mat,
            sample          = "scevan_run",
            norm_cell       = norm_cells,
            FIXED_NORMAL_CELLS = FALSE,
            par_cores       = par_cores,
            SUBCLONES       = FALSE,
            output_dir      = output_dir
          )
          write.csv(
            res,
            file.path(output_dir, "scevan_cell_calls.csv"),
            row.names = TRUE,
            quote     = FALSE
          )
          res
        },
        args    = list(mat = count_mat, norm_cells = norm_cells,
                       output_dir = output_dir, par_cores = par_cores,
                       seed = seed),
        timeout = timeout_s,
        wd      = dirname(output_dir)
      )
    } else {
      suppressPackageStartupMessages(library(SCEVAN))
      set.seed(seed)   # Step 0a：确定性播种（无 callr 隔离时）
      res <- pipelineCNA(
        count_mat,
        sample          = "scevan_run",
        norm_cell       = norm_cells,
        FIXED_NORMAL_CELLS = FALSE,
        par_cores       = par_cores,
        SUBCLONES       = FALSE,
        output_dir      = output_dir
      )
      write.csv(
        res,
        file.path(output_dir, "scevan_cell_calls.csv"),
        row.names = TRUE,
        quote     = FALSE
      )
      res
    }
  }, error = function(e) {
    v10_log$warning(sprintf("SCEVAN execution failed: %s", conditionMessage(e)))
    NULL
  })

  if (is.null(result) || !is.data.frame(result)) {
    return(list(status = "failed", reason = "scevan_returned_null_or_non_df"))
  }

  v10_log$info(sprintf(
    "SCEVAN completed: %d cells classified (tumor=%d, normal=%d, filtered=%d).",
    nrow(result),
    sum(result$class == "tumor",    na.rm = TRUE),
    sum(result$class == "normal",   na.rm = TRUE),
    sum(result$class == "filtered", na.rm = TRUE)
  ))

  # 写缓存键：下次相同输入细胞集即可复用 scevan_cell_calls.csv（见上方缓存块）。
  writeLines(cells_key, key_file)

  list(status = "success", classDf = result)
}

compute_infercnv_evidence <- function(df_out, adaptive_z, cfg) {
  expr_cfg    <- cfg$thresholds$cnv_evidence$expression_cnv %||% list()
  strong_z_floor <- expr_cfg$infercnv_strong_z %||% 0
  strong_z       <- max(adaptive_z, strong_z_floor)
  moderate_z     <- expr_cfg$infercnv_moderate_z %||% (0.5 * adaptive_z)

  z <- df_out$CNV_Z_Score
  dplyr::case_when(
    is.na(z)         ~ "missing",
    z >= strong_z    ~ "high",
    z >= moderate_z  ~ "moderate",
    TRUE             ~ "negative"
  )
}

compute_expression_cnv <- function(infercnv_evidence, scevan_status,
                                    scevan_evaluable, cfg) {
  scevan_valid_tumor <- scevan_status == "tumor" & infercnv_evidence %in% c("high", "moderate")
  infercnv_high      <- infercnv_evidence == "high"
  infercnv_aneu      <- infercnv_evidence %in% c("high", "moderate")
  scevan_eval        <- scevan_evaluable & scevan_status != "missing"

  dplyr::case_when(
    infercnv_high & scevan_valid_tumor                 ~ "high",
    infercnv_aneu & !scevan_eval                       ~ "moderate",
    infercnv_aneu & !scevan_valid_tumor                ~ "moderate",
    !infercnv_aneu & scevan_valid_tumor                ~ "moderate",
    (infercnv_evidence == "negative" | scevan_eval)    ~ "negative",
    TRUE                                               ~ "missing"
  )
}

compute_baf_cnv <- function(df_out, numbat_ran, numbat_attempted, cfg) {
  baf_cfg    <- cfg$thresholds$cnv_evidence %||% list()
  high_thr   <- baf_cfg$baf_cnv_high_threshold     %||% 0.9
  mod_thr    <- baf_cfg$baf_cnv_moderate_threshold %||% 0.5

  p_cnv <- df_out$Numbat_p_cnv

  dplyr::case_when(
    !numbat_ran & !numbat_attempted           ~ "missing",
    is.na(p_cnv)                              ~ "missing",
    p_cnv >= high_thr                         ~ "high",
    p_cnv >= mod_thr                          ~ "moderate",
    TRUE                                      ~ "negative"
  )
}

compute_cnv_evidence_class <- function(expression_cnv, baf_cnv) {
  dplyr::case_when(
    expression_cnv == "high"     & baf_cnv %in% c("high", "moderate")          ~ "Confident_CNV",
    expression_cnv == "moderate" & baf_cnv %in% c("high", "moderate")          ~ "Supported_CNV",
    expression_cnv %in% c("high", "moderate") & baf_cnv == "negative"          ~ "BAF_Refuted_CNV",
    expression_cnv %in% c("high", "moderate") & baf_cnv == "missing"           ~ "Expression_Only_CNV",
    expression_cnv %in% c("negative", "missing") & baf_cnv %in% c("high", "moderate") ~ "BAF_Only_CNV",
    expression_cnv == "negative" & baf_cnv %in% c("negative", "missing")       ~ "No_CNV_Evidence",
    expression_cnv == "missing"  & baf_cnv %in% c("negative", "missing")       ~ "No_CNV_Evidence",
    TRUE                                                                        ~ "CNV_Not_Evaluable"
  )
}

derive_legacy_cnv_fields <- function(cnv_evidence_class, expression_cnv, cfg) {
  baf_cfg          <- cfg$thresholds$cnv_evidence %||% list()
  allow_baf_only   <- isTRUE(baf_cfg$allow_baf_only_strong_labels              %||% TRUE)
  allow_expr_conc  <- isTRUE(baf_cfg$allow_expr_only_concordant_strong_labels  %||% FALSE)

  expr_only_strong <- cnv_evidence_class == "Expression_Only_CNV" &
    expression_cnv == "high" & allow_expr_conc

  dplyr::case_when(
    cnv_evidence_class %in% c("Confident_CNV", "Supported_CNV")     ~ "Verified_Tumor",
    cnv_evidence_class == "BAF_Only_CNV" & allow_baf_only            ~ "Verified_Tumor",
    expr_only_strong                                                  ~ "Verified_Tumor",
    cnv_evidence_class %in% c("BAF_Refuted_CNV", "No_CNV_Evidence") ~ "Refuted_Artifact",
    TRUE                                                              ~ "Not_Evaluated"
  )
}

source("scripts/init_pipeline.R")
source("R/cnv_gene_mask.R")

message("[Module 06] Malignant Z-Score Federation & Numbat CNV Verification")

# V12 §2 GMM 自适应卡点：二成分高斯拟合，在二倍体主峰与异常峰之间取密度交叉（波谷）作阈值；失败则回退 default。
get_gmm_threshold <- function(z_vals) {
    gp <- config$thresholds$gmm
    min_n <- gp$min_cells %||% 100
    max_n <- gp$max_subsample %||% 4000
    default_thr <- gp$default_threshold %||% 1.0
    min_thr <- gp$min_threshold %||% 0.5

    if (length(z_vals) < min_n) return(default_thr)
    if (length(z_vals) > max_n) z_vals <- sample(z_vals, max_n)
    if (var(z_vals, na.rm=TRUE) < 1e-5) return(default_thr)

    fit <- tryCatch({
        suppressWarnings(mclust::Mclust(z_vals, G=2, modelNames="V", verbose=FALSE))
    }, error=function(e) NULL)

    if (is.null(fit)) return(default_thr)
    means <- fit$parameters$mean
    vars <- fit$parameters$variance$sigmasq
    pro <- fit$parameters$pro
    dip_idx <- which.min(means)
    aneu_idx <- setdiff(1:2, dip_idx)

    if (means[aneu_idx] <= means[dip_idx] + sqrt(vars[dip_idx])) return(default_thr)

    z_grid <- seq(means[dip_idx]-1, means[aneu_idx] + 2.0, length.out=1000)
    d_dip <- pro[dip_idx] * dnorm(z_grid, means[dip_idx], sqrt(vars[dip_idx]))
    d_aneu <- pro[aneu_idx] * dnorm(z_grid, means[aneu_idx], sqrt(vars[aneu_idx]))
    cross_idx <- which(d_aneu > d_dip)[1]

    thresh <- if (!is.na(cross_idx)) max(min_thr, z_grid[cross_idx]) else means[dip_idx] + 3 * sqrt(vars[dip_idx])
    return(thresh)
}

for (s in config$samples) {
  sid <- s$id
  env <- init_sample(sid, "M06_InferScoring_Numbat")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  # Step 0a（malignancy detector refactor §9）：每样本固定 RNG 种子。
  # base_cand 参照池抽样（sample()）、GMM 子采样等若不播种 → base_cand 成员漂移
  # → SCEVAN/Numbat 参照集漂移 → final_malignant_barcodes.csv 不可逐字节复现，
  # 重构 golden 验证失效。每样本独立播种，与样本顺序解耦。
  set.seed(config$seed %||% 42L)
  v10_log$info("Z-Score Calibration, Identity Merging & Deep Topological Review...")
  
  infercnv_obj_file <- file.path(sample_dir, "infercnv", "run.final.infercnv_obj")
  if (!file.exists(infercnv_obj_file)) {
    v10_log$warning("InferCNV pipeline payload missing. Skipping.")
    next
  }

  iobj <- readRDS(infercnv_obj_file)
  expr <- iobj@expr.data
  cnv_scores <- colSums((expr - 1)^2)
  
  ref_idx <- unlist(iobj@reference_grouped_cell_indices)
  obs_idx <- unlist(iobj@observation_grouped_cell_indices)

  ref_scores <- cnv_scores[ref_idx]
  obs_scores <- cnv_scores[obs_idx]
  
  if (length(ref_scores) > 0) {
      mean_base <- mean(ref_scores)
      sd_base <- sd(ref_scores)
      if (is.na(sd_base) || sd_base == 0) sd_base <- 0.05
  } else {
      mean_base <- 0
      sd_base <- 0.05
  }
  
  obs_z_scores <- (obs_scores - mean_base) / sd_base
  ref_z_scores <- (ref_scores - mean_base) / sd_base
  malig_cells <- colnames(expr)[obs_idx]
  ref_cells   <- colnames(expr)[ref_idx]
  
  if (length(malig_cells) == 0) {
      df_out <- data.frame(Barcode=character(), CNV_Burden=numeric(), CNV_Z_Score=numeric(), CNV_Verify_Status=character())
      write.csv(df_out, file.path(sample_dir, "processed", paste0(sid, "_final_malignant_barcodes.csv")), row.names = FALSE)
      next
  }
  
  sobj_file <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  sobj <- readRDS(sobj_file)
  meta <- sobj@meta.data
  counts_layer <- GetAssayData(sobj, assay = "RNA", layer = "counts")
  
  valid_malig <- intersect(malig_cells, rownames(meta))
  df_out <- data.frame(Barcode = valid_malig, stringsAsFactors = FALSE)
  
  df_out$CNV_Burden <- cnv_scores[valid_malig]
  df_out$CNV_Z_Score <- obs_z_scores[match(valid_malig, colnames(expr)[obs_idx])]
  
  meta$CNV_Z_Score <- NA
  meta[valid_malig, "CNV_Z_Score"] <- df_out$CNV_Z_Score
  valid_ref <- intersect(ref_cells, rownames(meta))
  meta[valid_ref, "CNV_Z_Score"] <- ref_z_scores[match(valid_ref, ref_cells)]
  
  safe_extract <- function(col) { if (col %in% colnames(meta)) meta[[col]] else rep(0, nrow(meta)) }
  thr <- config$thresholds
  ip <- thr$identity_positive %||% 0.1

  i_epi <- (safe_extract("Identity_Epithelial") > ip) | (safe_extract("Epithelial_Score") > ip)
  i_str <- (safe_extract("Identity_Stromal_CAF") > ip)
  i_mye <- (safe_extract("Identity_Myeloid") > ip)
  i_lym <- (safe_extract("Identity_Lymphoid") > ip)
  i_neu <- (safe_extract("Identity_Neutrophil") > ip)
  i_end <- (safe_extract("Identity_Endothelial") > ip)
  i_art <- (safe_extract("Identity_Artifact") > ip)
  
  z_param <- config$qc_thresholds$cnv_z_threshold
  if (is.null(z_param)) z_param <- config$doublet_rescue$cnv_z_threshold
  if (is.null(z_param)) z_param <- "gmm"
  
  # V12 §2：GMM 阈值 + 纯免疫本底 95% 分位保底，防止 GMM 过度切割把正常拖入嫌疑区。
  if (tolower(as.character(z_param)) == "gmm") {
      valid_gmm_mask <- (i_epi | i_str | i_mye | i_lym | i_neu) & !is.na(meta$CNV_Z_Score)
      adaptive_z <- get_gmm_threshold(meta$CNV_Z_Score[valid_gmm_mask])
      
      pure_base_mask <- (i_mye | i_lym | i_neu) & !(i_epi | i_str | i_art | i_end) & !is.na(meta$CNV_Z_Score)
      pb_min <- thr$gmm$pure_base_min_cells %||% 10
      pb_q <- thr$gmm$pure_base_quantile %||% 0.95
      if (sum(pure_base_mask) > pb_min) {
          visual_max_z <- as.numeric(quantile(meta$CNV_Z_Score[pure_base_mask], pb_q, na.rm=TRUE))
          if (visual_max_z > adaptive_z) {
              v10_log$info(sprintf("Calibration Triggered: GMM (%.4f) was lower than pure immune 95%% threshold (%.4f). Escalating.", adaptive_z, visual_max_z))
              adaptive_z <- visual_max_z
          }
      }
      v10_log$info(sprintf("V12 Final Calibrated Z-Score Cutoff: %.4f", adaptive_z))
  } else {
      adaptive_z <- as.numeric(z_param)
      v10_log$info(sprintf("Native Configuration enforced Z-Score Cutoff: %.4f", adaptive_z))
  }
  
  df_out$CNV_Verify_Status <- "Not_Evaluated"
  df_out$CNV_Verify_Override <- FALSE
  df_out$CNV_Verify_Override_Reason <- ""
  df_out$Numbat_Clone <- NA_character_
  df_out$Numbat_p_cnv <- NA_real_

  # ── Step 3：InferCNV 表达轴 tier 无条件落盘 ──────────────────────────────────
  # malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 3。
  # compute_infercnv_evidence（CNV_Z_Score → high/moderate/negative）此前被埋在
  # 下方 Numbat 验证块（L576 `if (numbat_ran || numbat_attempted)`）内 —— 无
  # phased allele 的样本不进该块，InferCNV_Evidence 列因此缺失，detector_infercnv.R
  # 只能返回 missing_artifact，融合层拿不到表达轴 tier。表达轴 tier 只依赖
  # CNV_Z_Score + adaptive_z，与 Numbat/SCEVAN 正交，提到此处无条件计算。
  # SCEVAN 列一并在此预声明（默认值 = 验证块内的 rep() 初值），把这 4 列固定在
  # InferCNV_Evidence 之前 —— Numbat 跑过的样本（含 golden panel）列序与值逐字节
  # 不变；无 allele 样本新增这 4 列。SCEVAN 本身的运行仍留在验证块内（本步不动）。
  df_out$SCEVAN_Status          <- "missing"
  df_out$SCEVAN_Evaluable       <- FALSE
  df_out$SCEVAN_Fallback_Reason <- ""
  df_out$InferCNV_Evidence      <- compute_infercnv_evidence(df_out, adaptive_z, config)

  # V12 §2：仅对 CNV_Z_Score > adaptive_z 的嫌疑细胞做 CNV 正交验证（减算力、控假阳）。
  suspect_cells <- rownames(meta)[meta$CNV_Z_Score > adaptive_z & !is.na(meta$CNV_Z_Score)]
  is_dbl <- safe_extract("Doublet_Score") > (thr$doublet_score %||% 0.25)
  suspect_cells <- setdiff(suspect_cells, rownames(meta)[is_dbl])
  
  if(length(suspect_cells) > 0) {
      v10_log$info(sprintf("Triggering CNV verification Deep Structural Validation on %d Suspected Malignant Targets...", length(suspect_cells)))
      
      # V12 §2「暗桩混悬液」：固定规模 ref_pool（默认 500），从各 InferCNV 参照群等额抽样，均衡 T 细胞支配并重建 CNV 正交验证健康地基。
      ref_list <- iobj@reference_grouped_cell_indices
      base_cand <- c()
      
      sp <- thr$cnv_verify
      ref_pool <- sp$ref_pool_size %||% 500
      z_dip_max <- sp$z_diploid_max %||% 0.5
      if (length(ref_list) > 0) {
          cells_per_class <- ceiling(ref_pool / length(ref_list))
          for (cls_name in names(ref_list)) {
              cls_cells <- colnames(expr)[ref_list[[cls_name]]]
              cls_cells <- intersect(cls_cells, rownames(meta)[meta$CNV_Z_Score < z_dip_max & !is.na(meta$CNV_Z_Score)])
              
              if (length(cls_cells) > cells_per_class) {
                  base_cand <- c(base_cand, sample(cls_cells, cells_per_class))
              } else {
                  base_cand <- c(base_cand, cls_cells)
              }
          }
      }
      
      # Fallback to generic immune pooling only if extreme depletion occurs
      min_ref <- sp$min_ref_cells %||% 100
      if (length(base_cand) < min_ref) {
          fallback_cand <- rownames(meta)[(i_mye | i_lym | i_neu) & !(i_epi | i_str | i_end | i_art) & meta$CNV_Z_Score < z_dip_max & !is.na(meta$CNV_Z_Score)]
          if (length(fallback_cand) > ref_pool) fallback_cand <- sample(fallback_cand, ref_pool)
          base_cand <- unique(c(base_cand, fallback_cand))
      }
      
      # ── Numbat CNV 正交验证 ──────────────────────────────────────────────────
      numbat_cfg  <- config$thresholds$numbat %||% list()
      numbat_cells <- c(base_cand, suspect_cells)
      min_input    <- sp$min_input_cells %||% 10

      # 初始化验证结果（fallback: Not_Evaluated）
      passed_names      <- character(0)
      veto_names        <- suspect_cells
      numbat_ran        <- FALSE
      numbat_attempted  <- FALSE   # TRUE = Numbat 被执行（即使 LLR 过滤后无 CNV 输出）

      # 1. 检查相位等位基因数据
      allele_file <- file.path(sample_dir, "pileup", "phased", "df_allele.tsv.gz")
      if (!file.exists(allele_file)) {
          v10_log$warning("No phased allele data found. Falling back to expression-only mode (no Numbat verification). All suspects remain Not_Evaluated.")
      } else if (length(numbat_cells) > min_input) {
          # 2. 载入等位基因数据并裁剪到验证细胞集
          df_allele_full <- data.table::fread(allele_file)
          df_allele      <- df_allele_full[df_allele_full$cell %in% numbat_cells, ]
          count_mat      <- as.matrix(counts_layer[, numbat_cells, drop = FALSE])
          count_mat      <- mask_cnv_noisy_genes(count_mat, label = "Numbat count_mat", logger = v10_log)

           # 3. 载入参考表达谱：三级优先级
           #    (1) YAML 显式路径 lambdas_ref_path
           #    (2) 内部构建：从本次 run 的 base_cand（二倍体 WBC）用 aggregate_counts() 构建
           #        — 比例矩阵，列和 ≈ 1.0，每列为一个 InferCNV 参照细胞类型，与 ref_hca 格式一致
           #    (3) 兜底：numbat::ref_hca（外部 HCA 参照）
           use_internal_ref     <- isTRUE(numbat_cfg$use_internal_ref %||% TRUE)
           min_cells_for_lambda <- numbat_cfg$min_ref_cells_for_lambda %||% 50
           lambdas_ref_path     <- numbat_cfg$lambdas_ref_path

           if (!is.null(lambdas_ref_path) && file.exists(lambdas_ref_path)) {
               lambdas_ref <- readRDS(lambdas_ref_path)
               lambdas_ref <- mask_and_renormalize_cnv_lambdas_ref(
                   lambdas_ref, label = "Numbat external lambdas_ref", logger = v10_log
               )
               v10_log$info("Numbat lambdas_ref: loaded from external path.")

           } else if (use_internal_ref && length(base_cand) >= min_cells_for_lambda) {
               ref_annot     <- data.frame(
                   cell  = base_cand,
                   group = meta[base_cand, "InferCNV_Reference"],
                   stringsAsFactors = FALSE
               )
               ref_count_mat <- counts_layer[, base_cand, drop = FALSE]
               ref_count_mat <- mask_cnv_noisy_genes(ref_count_mat, label = "Numbat internal ref counts", logger = v10_log)
               lambdas_ref <- numbat::aggregate_counts(ref_count_mat, ref_annot, verbose = FALSE)
               v10_log$info(sprintf(
                   "Numbat lambdas_ref: built from %d internal diploid WBC cells, %d types: [%s].",
                   length(base_cand), ncol(lambdas_ref),
                   paste(colnames(lambdas_ref), collapse = ", ")
               ))

           } else {
               lambdas_ref <- numbat::ref_hca
               lambdas_ref <- mask_and_renormalize_cnv_lambdas_ref(
                   lambdas_ref, label = "Numbat built-in ref_hca", logger = v10_log
               )
               if (use_internal_ref) {
                   v10_log$warning(sprintf(
                       "Numbat lambdas_ref: base_cand only %d cells (< min %d). Falling back to ref_hca.",
                       length(base_cand), min_cells_for_lambda
                   ))
               } else {
                   v10_log$info("Numbat lambdas_ref: use_internal_ref=FALSE, using built-in ref_hca.")
               }
           }

           # 4. 运行 Numbat (缓存: numbat 输出目录中 clone_post_*.tsv，失效条件: allele 文件更新)
          #    注：run_numbat() 返回 "Success" 字符串而非 R6 对象，结果仅存于 out_dir 下的 TSV 文件。
          numbat_out_dir <- file.path(sample_dir, "numbat")
          dir.create(numbat_out_dir, showWarnings = FALSE, recursive = TRUE)

          clone_post_files <- sort(list.files(numbat_out_dir, pattern = "^clone_post_\\d+\\.tsv$", full.names = TRUE))
          cache_valid <- length(clone_post_files) > 0 &&
              file.mtime(tail(clone_post_files, 1)) > file.mtime(allele_file)

          if (cache_valid && !isTRUE(numbat_cfg$force_rerun)) {
              v10_log$info(sprintf("Using cached Numbat output: %s", tail(clone_post_files, 1)))
          } else {
              numbat_min_llr <- numbat_cfg$min_LLR %||% 5
              numbat_plot <- isTRUE(numbat_cfg$plot %||% TRUE)
              v10_log$info(sprintf(
                  "Running Numbat CNV verification on %d cells (min_cells=%d, init_k=%d, max_iter=%d, ncores=%d, min_LLR=%.0f, plot=%s)...",
                  length(numbat_cells),
                  numbat_cfg$min_cells  %||% 1,
                  numbat_cfg$init_k     %||% 3,
                  numbat_cfg$max_iter   %||% 2,
                  numbat_cfg$ncores     %||% 4,
                  numbat_min_llr,
                  numbat_plot
              ))

              nb_status <- tryCatch({
                  set.seed(config$seed %||% 42L)   # Step 0a：Numbat 确定性播种
                  numbat::run_numbat(
                      count_mat   = count_mat,
                      lambdas_ref = lambdas_ref,
                      df_allele   = df_allele,
                      out_dir     = numbat_out_dir,
                      genome      = "hg38",
                      min_cells   = numbat_cfg$min_cells  %||% 1,
                      init_k      = numbat_cfg$init_k     %||% 3,
                      max_iter    = numbat_cfg$max_iter   %||% 2,
                      ncores      = numbat_cfg$ncores     %||% 4,
                      min_LLR     = numbat_min_llr,
                      plot        = numbat_plot,
                      verbose     = TRUE
                  )
              }, error = function(e) {
                  v10_log$warning(sprintf("Numbat execution failed: %s", e$message))
                  NULL
              })
              numbat_attempted <- TRUE   # Numbat 被调用（无论是否产出 clone_post）

              # 刷新输出文件列表（run_numbat 写入新迭代文件）
              clone_post_files <- sort(list.files(numbat_out_dir, pattern = "^clone_post_\\d+\\.tsv$", full.names = TRUE))
          }

           # 5. 从 Numbat 输出目录读取最终迭代的 clone_post TSV，提取 p_cnv，映射为 passed / veto
          if (length(clone_post_files) > 0) {
              clone_post  <- data.table::fread(tail(clone_post_files, 1))
              p_threshold <- numbat_cfg$p_cnv_threshold %||% 0.5
              tumor_bc    <- clone_post$cell[clone_post$p_cnv > p_threshold]

              passed_names <- intersect(suspect_cells, tumor_bc)
              veto_names   <- setdiff(suspect_cells, tumor_bc)
              numbat_ran   <- TRUE

              v10_log$info(sprintf(
                  "Numbat verification: %d/%d cells verified aneuploid (p_cnv > %.2f), %d refuted (read from %s)",
                  length(passed_names), length(suspect_cells), p_threshold, length(veto_names),
                  basename(tail(clone_post_files, 1))
              ))

              # 保存 Numbat 亚克隆信息（Rule #7）
              clone_post_bc <- clone_post$cell
              for (bc in df_out$Barcode) {
                  cp_idx <- match(bc, clone_post_bc)
                  if (!is.na(cp_idx)) {
                      idx_bc <- which(df_out$Barcode == bc)
                      df_out$Numbat_Clone[idx_bc] <- as.character(clone_post$clone_opt[cp_idx])
                      df_out$Numbat_p_cnv[idx_bc] <- clone_post$p_cnv[cp_idx]
                  }
              }
          } else {
              v10_log$warning("No Numbat clone_post output found. All suspects remain Not_Evaluated.")
          }
      }

      if (numbat_ran || numbat_attempted) {
          # V12 §2 强制覆盖规则：Z 极端或上皮阳性高 Z 时，即使 CNV 正交验证未确认仍判恶性（避免拓扑假阴性）。
          # numbat_attempted=TRUE 但 numbat_ran=FALSE（LLR 过滤无输出）：veto_names 保持 suspect_cells，
          # override 规则仍可为极端 Z 细胞设置 Verified_Tumor（独立于 Numbat p_cnv 的兜底路径）。
          # 兼容旧键名 supreme_court_* (已弃用)，仍可读取以免旧 YAML 配置瞬间报错
          z_extreme <- sp$supreme_override_z_extreme %||% sp$supreme_court_z_extreme %||% 11.0
          z_epi     <- sp$supreme_override_z_epi     %||% sp$supreme_court_z_epi     %||% 6.0
          override_mask  <- (meta$CNV_Z_Score >= z_extreme) | (i_epi & meta$CNV_Z_Score >= z_epi) | (safe_extract("Class") == "Spike_In")
          override_names <- intersect(veto_names, rownames(meta)[override_mask & !is.na(override_mask)])

          if (length(override_names) > 0) {
              v10_log$info(sprintf("Override rule triggered: %d cells vetoed by CNV verification carry absolute tumor qualities (Z-Score >= %.1f or EpCAM+ with Z-Score >= %.1f) and are reinstated.", length(override_names), z_extreme, z_epi))
              veto_names   <- setdiff(veto_names, override_names)
              passed_names <- union(passed_names, override_names)
              for (bc in override_names) {
                  idx_bc <- which(df_out$Barcode == bc)
                  if (length(idx_bc) != 1) next
                  reason_parts <- character()
                  bc_idx <- match(bc, rownames(meta))
                  if (!is.na(bc_idx)) {
                      if (!is.na(meta$CNV_Z_Score[bc_idx]) && meta$CNV_Z_Score[bc_idx] >= z_extreme) {
                          reason_parts <- c(reason_parts, "Extreme_Z")
                      }
                      if (isTRUE(i_epi[bc_idx]) && !is.na(meta$CNV_Z_Score[bc_idx]) && meta$CNV_Z_Score[bc_idx] >= z_epi) {
                          reason_parts <- c(reason_parts, "Epithelial_High_Z")
                      }
                      cls_val <- safe_extract("Class")[bc_idx]
                      if (!is.na(cls_val) && cls_val == "Spike_In") {
                          reason_parts <- c(reason_parts, "Spike_In")
                      }
                  }
                  df_out$CNV_Verify_Override[idx_bc] <- TRUE
                  df_out$CNV_Verify_Override_Reason[idx_bc] <- paste(unique(reason_parts), collapse = ";")
              }
          }

          # ── V14b 分层 CNV 证据模型（Phase C）──────────────────────────────────────
          # override 逻辑已完成（passed_names / veto_names 最终确定），此处调用分层函数
          scevan_result <- run_scevan_restricted(
              sobj, suspect_cells, base_cand, sample_dir, sid, config, v10_log,
              counts_layer = counts_layer
          )
          scevan_status          <- rep("missing", nrow(df_out))
          scevan_evaluable       <- rep(FALSE,     nrow(df_out))
          scevan_fallback_reason <- rep("",        nrow(df_out))

          if (scevan_result$status == "success" && is.data.frame(scevan_result$classDf)) {
              cls_df  <- scevan_result$classDf
              idx_sc  <- match(rownames(cls_df), df_out$Barcode)
              valid_sc <- !is.na(idx_sc)
              scevan_status[idx_sc[valid_sc]]    <- cls_df$class[valid_sc]
              scevan_evaluable[idx_sc[valid_sc]] <- cls_df$class[valid_sc] != "filtered"
          } else {
              scevan_fallback_reason[] <- scevan_result$reason %||% scevan_result$status
          }

          df_out$SCEVAN_Status          <- scevan_status
          df_out$SCEVAN_Evaluable       <- scevan_evaluable
          df_out$SCEVAN_Fallback_Reason <- scevan_fallback_reason

          # InferCNV_Evidence 已在上方 Step 3 块无条件落盘；此处复用，不重算。
          infercnv_ev <- df_out$InferCNV_Evidence

          expr_cnv_ev <- compute_expression_cnv(
              infercnv_ev, scevan_status, scevan_evaluable, config
          )
          df_out$Expression_CNV_Evidence <- expr_cnv_ev

          baf_cnv_ev <- compute_baf_cnv(df_out, numbat_ran, numbat_attempted, config)
          df_out$BAF_CNV_Evidence <- baf_cnv_ev

          cnv_class <- compute_cnv_evidence_class(expr_cnv_ev, baf_cnv_ev)
          df_out$CNV_Evidence_Class <- cnv_class

          legacy_status <- derive_legacy_cnv_fields(cnv_class, expr_cnv_ev, config)
          df_out$CNV_Verify_Status <- legacy_status

          if (length(veto_names) > 0) {
              v10_log$warning(sprintf("CNV verification structural veto! %d cells failed Numbat ploidy confirmation and are demoted to Artifact.", length(veto_names)))
          } else {
              v10_log$info("Numbat CNV verification successfully confirmed all candidates as aneuploid.")
          }
      }
  }
  
  out_file <- file.path(sample_dir, "processed", paste0(sid, "_final_malignant_barcodes.csv"))
  write.csv(df_out, out_file, row.names = FALSE)
  v10_log$info("Post-Review CNV bundle Dispatched >> final_malignant_barcodes.csv")

  # ── Step 1（恶性检测器注册表重构）：检测器 → cell_evidence_long ───────────────
  # malignancy_detector_refactor_design_opencode_v1_20260521.md §6[C]。
  # 新增工件 <sid>_cell_evidence_long.csv，不改上方已写出的 _final_malignant_barcodes.csv。
  # 整块 tryCatch 兜底：失败只记日志，绝不影响既有产物 —— 保证重构期间 golden 逐字节一致。
  tryCatch({
    source("R/detectors/load_detectors.R")
    det_registry       <- build_detector_registry(config, logger = v10_log)
    det_ctx            <- list(sample_dir = sample_dir, meta = meta,
                               config = config, logger = v10_log)
    cell_evidence_long <- read_all_detectors(det_registry, det_ctx)
    evidence_csv       <- file.path(sample_dir, "processed",
                                    paste0(sid, "_cell_evidence_long.csv"))
    write.csv(evidence_long_to_serializable(cell_evidence_long),
              evidence_csv, row.names = FALSE)
    v10_log$info(sprintf("cell_evidence_long: %d rows / %d detectors >> %s",
                         nrow(cell_evidence_long), length(det_registry),
                         basename(evidence_csv)))
  }, error = function(e) {
    v10_log$warning(sprintf("cell_evidence_long generation failed (non-fatal): %s",
                            conditionMessage(e)))
  })
}
