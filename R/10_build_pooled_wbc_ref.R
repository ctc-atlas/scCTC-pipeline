#!/usr/bin/env Rscript
# R/10_build_pooled_wbc_ref.R
#
# 跨样本汇聚洁净白细胞参照系，供 InferCNV 和 Numbat 使用。
#
# 问题背景:
#   单样本内健康参照细胞数量不足（尤其是 CTC 患者样本），导致 CNV 参照系质量不稳定。
#   本脚本从全部 68 个已完成 InferCNV 评分的样本中提取洁净健康细胞，构建高覆盖度跨样本参照。
#
# 筛选标准（与 build_clean_wbc_lambdas_ref.R 一致）:
#   非中性粒细胞（T/B/NK/单核）: CNV_Z_Score < ref_z_max AND Doublet_Score < doublet_max
#   中性粒细胞亚型:              同上 AND (Numbat p_cnv < old_p_max AND compartment == "normal")
#
# 产出文件 (out_dir/):
#   lambdas_ref_pooled_wbc.rds   — Numbat 用，配置到 numbat.lambdas_ref_path
#   pooled_wbc_counts.rds        — InferCNV 用，稀疏计数矩阵（barcode 带样本前缀）
#   pooled_wbc_annot.csv         — InferCNV 用，barcode → Class 映射 + 来源样本 + platform 列
#                                  （platform 供 R/05 平台匹配 ref 选择 pooled_wbc_ref_by_platform；
#                                   按平台分别建 droplet/microwell 健康 ref 时各自单一平台）
#   ref_group_counts.csv         — 各细胞类型汇总（总数 + 覆盖样本数）
#   manifest.csv                 — 逐样本处理统计
#   build_params.yaml            — 本次构建参数记录
#
# InferCNV 集成方式（05_run_infercnv.R 侧）:
#   若 YAML 配置了 infercnv.pooled_wbc_ref_path，则将 pooled_wbc_counts.rds + annot
#   按基因取交集后 cbind 到样本矩阵，参照细胞 barcode 带前缀不与样本 barcode 冲突。
#
# 使用方法:
#   Rscript R/10_build_pooled_wbc_ref.R \
#     --config configs/run_config_all_samples_20260505.yaml
#   # 默认产出到 {config.out_dir}/.pooled_wbc_ref/（即 /path/to/scRNA-results/.pooled_wbc_ref/）
#   # 可用 --out_dir 覆盖
#
# YAML config 可选配置节（覆盖默认值）:
#   pooled_wbc_ref:
#     ref_z_max:                  0.5
#     neut_z_max:                 0.5
#     old_p_max:                  0.1
#     doublet_max:                0.25
#     max_per_group_per_sample:   200  # 非中性粒细胞每样本每类型上限
#     max_per_neut_per_sample:         # 中性粒细胞亚型上限（留空 = 不限制，推荐）
#     min_cells_per_group_global: 50   # 全局不足此数的类型将被剔除
#     seed:                       42
#     lymph_only_samples:              # 列出的样本 ID 才贡献 T/B/NK 池；其他样本只
#                                      # 贡献 Mono+Neu。留空 = 全样本贡献全类型 (旧默认)。
#                                      # 用途: Q115 大细胞分选不含淋巴, 仅 Q6 (WBC分选)
#                                      # 应进入淋巴参照池, 否则淋巴池被分选漏网细胞污染。
#       - WBC-20250821-1
#       - RM260414-3

suppressPackageStartupMessages({
  library(yaml)
  library(Matrix)
  library(Seurat)
  library(numbat)
  library(data.table)
})

`%||%` <- function(x, y) if (is.null(x) || (length(x) == 1 && is.na(x))) y else x
source("R/cnv_gene_mask.R")

# ── CLI ────────────────────────────────────────────────────────────────────────
parse_args <- function(args) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (startsWith(key, "--")) {
      name <- sub("^--", "", key)
      val  <- TRUE
      if (i + 1L <= length(args) && !startsWith(args[[i + 1L]], "--")) {
        val <- args[[i + 1L]]; i <- i + 1L
      }
      out[[name]] <- val
    }
    i <- i + 1L
  }
  out
}

# ── Helpers ────────────────────────────────────────────────────────────────────
LYMPH_GROUPS    <- c("Ref_T_Cell", "Ref_B_Cell", "Ref_NK_Cell")
MONO_GROUPS     <- c("Ref_Monocyte")
# Phase 6 derivative groups: cells reassigned out of LYMPH/MONO based on
# subtype markers. Plasma split from B_Cell (uses Identity_Plasma_Cell axis);
# DC split from Monocyte (uses FCER1A+CD1C+FLT3 marker check).
PLASMA_GROUP    <- "Ref_Plasma_Cell"
DC_GROUP        <- "Ref_DC"
NON_NEUT_GROUPS <- c(LYMPH_GROUPS, MONO_GROUPS)
NEUT_GROUPS     <- c("Ref_Neutrophil", "Ref_Neutrophil_DLD_Activated",
                     "Ref_Neutrophil_Immature", "Ref_Neutrophil_Resting")

latest_numbered_file <- function(path, pattern) {
  files <- list.files(path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(NA_character_)
  nums <- suppressWarnings(as.integer(sub(
    ".*_([0-9]+)\\.[^.]+(?:\\.gz)?$", "\\1", basename(files), perl = TRUE
  )))
  files[order(nums, files)][length(files)]
}

get_counts <- function(sobj) {
  tryCatch(
    GetAssayData(sobj, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(sobj, assay = "RNA", slot = "counts")
  )
}

compute_infercnv_z <- function(iobj) {
  expr       <- iobj@expr.data
  cnv_scores <- colSums((expr - 1)^2)
  ref_idx    <- unlist(iobj@reference_grouped_cell_indices)
  ref_scores <- cnv_scores[ref_idx]
  mean_base  <- if (length(ref_scores) > 0) mean(ref_scores, na.rm = TRUE) else 0
  sd_base    <- if (length(ref_scores) > 1) sd(ref_scores, na.rm = TRUE) else 0.05
  if (is.na(sd_base) || sd_base == 0) sd_base <- 0.05
  (cnv_scores - mean_base) / sd_base
}

# ── Per-sample processing ──────────────────────────────────────────────────────
# 返回 list(counts, annot, stats) 或 NULL（跳过）
process_sample <- function(sid, sample_dir, cfg_ref, platform = NA_character_) {
  sobj_path  <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  meta_path  <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))
  icnv_path  <- file.path(sample_dir, "infercnv",  "run.final.infercnv_obj")

  for (p in c(sobj_path, meta_path)) {
    if (!file.exists(p)) {
      message(sprintf("  [SKIP] %s — 文件缺失: %s", sid, basename(p)))
      return(NULL)
    }
  }

  message(sprintf("  [%s] 加载 Seurat 对象...", sid))
  sobj   <- readRDS(sobj_path)
  counts <- get_counts(sobj)
  smeta  <- sobj@meta.data
  rm(sobj); gc(verbose = FALSE)

  ref_meta <- read.csv(meta_path, row.names = 1, check.names = FALSE)

  # CNV_Z_Score: 优先从 Seurat 元数据取（06 步已写入），否则从 infercnv_obj 重算
  cnv_z <- setNames(rep(NA_real_, nrow(ref_meta)), rownames(ref_meta))
  if ("CNV_Z_Score" %in% colnames(smeta)) {
    shared <- intersect(rownames(ref_meta), rownames(smeta))
    cnv_z[shared] <- smeta[shared, "CNV_Z_Score"]
  }
  n_missing_z <- sum(is.na(cnv_z))
  if (n_missing_z > 0) {
    if (!file.exists(icnv_path)) {
      message(sprintf("  [SKIP] %s — CNV_Z_Score 缺失 (%d cells)，且无 infercnv_obj", sid, n_missing_z))
      return(NULL)
    }
    message(sprintf("  [%s] %d 个细胞缺 CNV_Z_Score，从 infercnv_obj 重算...", sid, n_missing_z))
    iobj    <- readRDS(icnv_path)
    z_fresh <- compute_infercnv_z(iobj)
    rm(iobj); gc(verbose = FALSE)
    na_cells <- names(cnv_z)[is.na(cnv_z)]
    cnv_z[intersect(na_cells, names(z_fresh))] <- z_fresh[intersect(na_cells, names(z_fresh))]
  }
  ref_meta$CNV_Z_Score <- cnv_z[rownames(ref_meta)]

  # Doublet_Score（可选，缺失则不过滤）
  doublet_score <- setNames(rep(NA_real_, nrow(ref_meta)), rownames(ref_meta))
  if ("Doublet_Score" %in% colnames(smeta)) {
    shared <- intersect(rownames(ref_meta), rownames(smeta))
    doublet_score[shared] <- smeta[shared, "Doublet_Score"]
  }
  ref_meta$Doublet_Score <- doublet_score[rownames(ref_meta)]
  # Keep Identity_Plasma_Cell for Phase 6 reassignment (will rm smeta after)
  plasma_score <- if ("Identity_Plasma_Cell" %in% colnames(smeta)) {
    setNames(smeta$Identity_Plasma_Cell, rownames(smeta))
  } else {
    setNames(rep(NA_real_, nrow(ref_meta)), rownames(ref_meta))
  }
  rm(smeta); gc(verbose = FALSE)

  # Numbat clone_post（中性粒细胞二次过滤，可选）
  old_clone <- NULL
  nbat_dir  <- file.path(sample_dir, "numbat")
  if (dir.exists(nbat_dir)) {
    clone_file <- latest_numbered_file(nbat_dir, "^clone_post_[0-9]+\\.tsv$")
    if (!is.na(clone_file)) {
      old_clone <- tryCatch({
        df <- as.data.frame(fread(clone_file))
        rownames(df) <- df$cell
        df
      }, error = function(e) NULL)
    }
  }
  ref_meta$old_p_cnv       <- NA_real_
  ref_meta$old_compartment <- NA_character_
  if (!is.null(old_clone)) {
    m <- match(rownames(ref_meta), rownames(old_clone))
    ref_meta$old_p_cnv       <- old_clone$p_cnv[m]
    ref_meta$old_compartment <- old_clone$compartment_opt[m]
  }

  # 读取阈值
  ref_z_max   <- as.numeric(cfg_ref$ref_z_max   %||% 0.5)
  neut_z_max  <- as.numeric(cfg_ref$neut_z_max  %||% 0.5)
  old_p_max   <- as.numeric(cfg_ref$old_p_max   %||% 0.1)
  doublet_max <- as.numeric(cfg_ref$doublet_max %||% 0.25)

  doublet_ok <- is.na(ref_meta$Doublet_Score) | ref_meta$Doublet_Score <= doublet_max

  # Chip-aware lymph filter: lymph_only_samples (if set) lists sample IDs
  # whose lymphocyte-class cells (T/B/NK) are eligible. Samples NOT in this
  # list still contribute Mono + Neut but their lymphocyte calls are dropped
  # (rationale: Q115 large-cell sort cannot resolve lymphocytes, so any
  # T/B/NK in those samples is contamination / leak, not biology).
  lymph_only_samples <- cfg_ref$lymph_only_samples
  if (is.null(lymph_only_samples) || sid %in% lymph_only_samples) {
    allowed_non_neut <- NON_NEUT_GROUPS
  } else {
    allowed_non_neut <- MONO_GROUPS
  }

  non_neut <- rownames(ref_meta)[
    ref_meta$Class %in% allowed_non_neut &
    !is.na(ref_meta$CNV_Z_Score) &
    ref_meta$CNV_Z_Score < ref_z_max &
    doublet_ok
  ]
  neut <- rownames(ref_meta)[
    ref_meta$Class %in% NEUT_GROUPS &
    !is.na(ref_meta$CNV_Z_Score) &
    ref_meta$CNV_Z_Score < neut_z_max &
    doublet_ok &
    (is.na(ref_meta$old_p_cnv) |
       (ref_meta$old_p_cnv < old_p_max & ref_meta$old_compartment == "normal"))
  ]

  clean_cells <- intersect(unique(c(non_neut, neut)), colnames(counts))
  n_candidate <- length(clean_cells)

  if (n_candidate == 0) {
    message(sprintf("  [SKIP] %s — 无洁净 WBC 细胞通过过滤", sid))
    return(NULL)
  }

  # 保留中性粒细胞亚型标签（Ref_Neutrophil_DLD_Activated / Immature / Resting）。
  # 泛型 Ref_Neutrophil（Phase C 未分裂的患者样本）保持原样作为 catch-all 列。
  group_raw <- ref_meta[clean_cells, "Class"]

  # ─── Phase 6 ─────────────────────────────────────────────────────────────
  # Reclassify subtypes that biologically bias the diploid baseline if pooled:
  #   - Ref_Plasma_Cell:  cells with high Identity_Plasma_Cell UCell axis
  #                       (massive Ig + MHC-II loss → distorts B_Cell baseline)
  #   - Ref_DC:           cells with ≥2 of FCER1A / CD1C / FLT3 expressed
  #                       (DC-specific markers; common in Ref_Monocyte pool but
  #                       have IFN-induced gene signature that biases Mono baseline)
  # MDSC exclusion: cells with suppressor checkpoint ligands + HLA-DR loss
  # are dropped entirely (no reassignment); they are not a valid diploid
  # baseline because of their suppressed antigen-presentation phenotype.
  phase6_cfg <- cfg_ref$phase6 %||% list()
  plasma_thr <- as.numeric(phase6_cfg$plasma_thr %||% 0.2)
  enable_plasma <- isTRUE(phase6_cfg$enable_plasma_split %||% TRUE)
  enable_dc     <- isTRUE(phase6_cfg$enable_dc_split     %||% TRUE)
  enable_mdsc   <- isTRUE(phase6_cfg$enable_mdsc_exclude %||% TRUE)

  reassign_plasma <- character(0)
  reassign_dc     <- character(0)
  exclude_mdsc    <- character(0)

  if (enable_plasma && any(!is.na(plasma_score))) {
    bcell_mask  <- ref_meta[clean_cells, "Class"] == "Ref_B_Cell"
    ps          <- plasma_score[clean_cells]
    plasma_hits <- clean_cells[bcell_mask & !is.na(ps) & ps > plasma_thr]
    reassign_plasma <- plasma_hits
  }
  if (enable_dc) {
    dc_markers <- c("FCER1A", "CD1C", "FLT3")
    present    <- intersect(dc_markers, rownames(counts))
    if (length(present) >= 2) {
      cand <- intersect(clean_cells, colnames(counts))
      mono_mask <- ref_meta[cand, "Class"] == "Ref_Monocyte"
      mono_cand <- cand[mono_mask]
      if (length(mono_cand) > 0) {
        dc_expr   <- counts[present, mono_cand, drop = FALSE] > 0
        n_dc_pos  <- Matrix::colSums(dc_expr)
        reassign_dc <- mono_cand[n_dc_pos >= 2]
      }
    }
  }
  if (enable_mdsc) {
    # M-MDSC: suppressor ligands + HLA-DR loss
    suppr <- intersect(c("PDCD1LG2","IDO1","LGALS9","VSIR"), rownames(counts))
    hladr <- intersect(c("HLA-DRA","HLA-DRB1"),               rownames(counts))
    if (length(suppr) >= 2 && length(hladr) >= 1) {
      n_suppr <- Matrix::colSums(counts[suppr, clean_cells, drop = FALSE] > 0)
      n_hladr_zero <- Matrix::colSums(counts[hladr, clean_cells, drop = FALSE] == 0)
      mdsc_mask <- (n_suppr >= 2) & (n_hladr_zero == length(hladr)) &
                   (ref_meta[clean_cells, "Class"] == "Ref_Monocyte")
      exclude_mdsc <- clean_cells[mdsc_mask]
    }
  }

  # Apply Phase 6 mutations to group_raw + clean_cells
  if (length(exclude_mdsc) > 0) {
    keep <- !(clean_cells %in% exclude_mdsc)
    group_raw   <- group_raw[keep]
    clean_cells <- clean_cells[keep]
  }
  if (length(reassign_plasma) > 0) {
    group_raw[clean_cells %in% reassign_plasma] <- PLASMA_GROUP
  }
  if (length(reassign_dc) > 0) {
    group_raw[clean_cells %in% reassign_dc] <- DC_GROUP
  }
  phase6_stats <- list(plasma = length(reassign_plasma),
                       dc     = length(reassign_dc),
                       mdsc   = length(exclude_mdsc))
  # ─────────────────────────────────────────────────────────────────────────

  # 每类型每样本上限：非中性粒细胞用标准 cap，防止 WBC 大样本主导；
  # 中性粒细胞亚型用独立的更高 cap（默认不限制），因为 DLD_Activated / Immature
  # 是 DLD 分选最关键的参照细胞类型，数量越多越好。
  max_per_grp  <- as.integer(cfg_ref$max_per_group_per_sample      %||% 200L)
  max_per_neut <- cfg_ref$max_per_neut_per_sample  # NULL = 不限制
  if (!is.null(max_per_neut)) max_per_neut <- as.integer(max_per_neut)

  annot_raw <- data.frame(
    cell  = clean_cells,
    group = group_raw,
    stringsAsFactors = FALSE
  )
  annot_capped <- do.call(rbind, lapply(split(annot_raw, annot_raw$group), function(x) {
    grp <- x$group[1]
    cap <- if (grp %in% NEUT_GROUPS) max_per_neut else max_per_grp
    if (is.null(cap) || nrow(x) <= cap) return(x)
    x[sample(seq_len(nrow(x)), cap, replace = FALSE), , drop = FALSE]
  }))
  rownames(annot_capped) <- NULL
  final_cells <- annot_capped$cell

  # Barcode 加样本前缀，确保跨样本唯一性（格式: "{sid}::{barcode}"）
  prefixed <- paste0(sid, "::", final_cells)
  annot_out <- data.frame(
    barcode    = prefixed,
    orig_bc    = final_cells,
    group      = annot_capped$group,
    source_sid = sid,
    platform   = platform,           # 供 R/05 平台匹配 ref 选择（pooled_wbc_ref_by_platform）
    stringsAsFactors = FALSE
  )

  sub_counts <- counts[, final_cells, drop = FALSE]
  colnames(sub_counts) <- prefixed

  group_tbl <- table(annot_capped$group)
  message(sprintf("  [%s] 洁净=%d  采样=%d  类型: %s",
    sid, n_candidate, length(final_cells),
    paste(sprintf("%s=%d", names(group_tbl), as.integer(group_tbl)), collapse=" | ")))
  if (any(unlist(phase6_stats) > 0)) {
    message(sprintf("  [%s] Phase6: plasma=%d dc=%d mdsc_excluded=%d",
      sid, phase6_stats$plasma, phase6_stats$dc, phase6_stats$mdsc))
  }

  stats <- data.frame(
    sid         = sid,
    n_candidate = n_candidate,
    n_sampled   = length(final_cells),
    groups      = paste(sort(names(group_tbl)), collapse = ","),
    stringsAsFactors = FALSE
  )
  list(counts = sub_counts, annot = annot_out, stats = stats)
}

# ── Main ───────────────────────────────────────────────────────────────────────
cli <- parse_args(commandArgs(trailingOnly = TRUE))

cfg_path <- cli$config %||% Sys.getenv("SCRNA_CONFIG_PATH", "")
if (cfg_path == "") stop("需要 --config 参数或 SCRNA_CONFIG_PATH 环境变量")

cfg     <- yaml::read_yaml(cfg_path)
cfg_ref <- cfg$pooled_wbc_ref %||% list()

# 命令行参数覆盖 YAML 节
for (key in c("ref_z_max", "neut_z_max", "old_p_max", "doublet_max",
              "max_per_group_per_sample", "min_cells_per_group_global", "seed")) {
  if (!is.null(cli[[key]])) cfg_ref[[key]] <- cli[[key]]
}

out_dir    <- cli$out_dir %||% cfg_ref$out_dir %||%
               file.path(cfg$out_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), ".pooled_wbc_ref")
seed       <- as.integer(cfg_ref$seed %||% 42L)
min_global <- as.integer(cfg_ref$min_cells_per_group_global %||% 50L)

# --samples 过滤（逗号分隔，可选）
samples_filter <- NULL
if (!is.null(cli$samples)) samples_filter <- strsplit(cli$samples, ",")[[1]]

set.seed(seed)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

samples_cfg  <- cfg$samples
base_out_dir <- cfg$out_dir %||% Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")

if (!is.null(samples_filter)) {
  samples_cfg <- Filter(function(s) s$id %in% samples_filter, samples_cfg)
  message(sprintf("[pooled-wbc-ref] --samples 过滤后: %d 个样本", length(samples_cfg)))
}

message(sprintf("[pooled-wbc-ref] 开始处理 %d 个样本 → %s", length(samples_cfg), out_dir))
if (!is.null(cfg_ref$lymph_only_samples)) {
  message(sprintf("[pooled-wbc-ref] lymph_only_samples 过滤启用: %d 样本贡献 T/B/NK, 其余仅贡献 Mono+Neu",
                  length(cfg_ref$lymph_only_samples)))
}
message(sprintf("[pooled-wbc-ref] 阈值: ref_z=%.2f  neut_z=%.2f  old_p=%.2f  doublet=%.2f  cap/grp=%d",
  as.numeric(cfg_ref$ref_z_max  %||% 0.5),
  as.numeric(cfg_ref$neut_z_max %||% 0.5),
  as.numeric(cfg_ref$old_p_max  %||% 0.1),
  as.numeric(cfg_ref$doublet_max %||% 0.25),
  as.integer(cfg_ref$max_per_group_per_sample %||% 200L)))

results  <- list()
manifest <- list()

for (s in samples_cfg) {
  sid        <- s$id
  sample_dir <- file.path(base_out_dir, sid)
  res <- process_sample(sid, sample_dir, cfg_ref, s$platform %||% NA_character_)
  if (!is.null(res)) {
    results[[sid]]  <- res
    manifest[[sid]] <- res$stats
  } else {
    manifest[[sid]] <- data.frame(
      sid = sid, n_candidate = NA_integer_, n_sampled = 0L, groups = "",
      stringsAsFactors = FALSE
    )
  }
}

n_ok <- length(results)
if (n_ok == 0) stop("没有任何样本产出洁净 WBC 细胞，请检查输入文件和过滤阈值。")
message(sprintf("\n[pooled-wbc-ref] %d / %d 个样本有效，开始汇聚...", n_ok, length(samples_cfg)))

# ── 取基因交集 ────────────────────────────────────────────────────────────────
common_genes <- Reduce(intersect, lapply(results, function(r) rownames(r$counts)))
message(sprintf("[pooled-wbc-ref] 公共基因数: %d", length(common_genes)))

# ── 拼合计数矩阵 ──────────────────────────────────────────────────────────────
pooled_counts <- do.call(cbind, lapply(results, function(r) r$counts[common_genes, , drop = FALSE]))
pooled_counts <- mask_cnv_noisy_genes(pooled_counts, label = "Pooled WBC reference counts")

# ── 拼合注释 ─────────────────────────────────────────────────────────────────
pooled_annot <- do.call(rbind, lapply(results, function(r) r$annot))
rownames(pooled_annot) <- NULL

# ── 剔除全局数量不足的类型 ────────────────────────────────────────────────────
group_n <- table(pooled_annot$group)
keep_groups <- names(group_n)[group_n >= min_global]
dropped_groups <- setdiff(names(group_n), keep_groups)
if (length(dropped_groups) > 0) {
  message(sprintf("[pooled-wbc-ref] 剔除细胞数不足 %d 的类型: %s",
    min_global, paste(dropped_groups, collapse = ", ")))
  keep_bc      <- pooled_annot$barcode[pooled_annot$group %in% keep_groups]
  pooled_annot <- pooled_annot[pooled_annot$group %in% keep_groups, , drop = FALSE]
  pooled_counts <- pooled_counts[, keep_bc, drop = FALSE]
}

# ── Phase 6: per-group Tukey high outlier cap (3×IQR above Q3) ────────────────
# Drop cells whose sequencing depth (nCount) is an extreme high outlier within
# their assigned group. Justification: high-depth outliers in homogeneous
# reference pools are typically heterotypic doublets or contamination-bearing
# cells; their gene expression baseline is biased and pollutes the pool.
tukey_enable <- isTRUE((cfg_ref$phase6 %||% list())$enable_tukey_cap %||% TRUE)
tukey_k      <- as.numeric((cfg_ref$phase6 %||% list())$tukey_iqr_mult  %||% 3.0)
if (tukey_enable) {
  cell_depth <- Matrix::colSums(pooled_counts)
  drop_mask  <- logical(length(cell_depth))
  for (g in unique(pooled_annot$group)) {
    grp_idx <- which(pooled_annot$group == g)
    d_g     <- cell_depth[grp_idx]
    q1 <- quantile(d_g, 0.25, na.rm = TRUE); q3 <- quantile(d_g, 0.75, na.rm = TRUE)
    iqr_g <- q3 - q1
    hi_thr <- q3 + tukey_k * iqr_g
    n_drop <- sum(d_g > hi_thr, na.rm = TRUE)
    if (n_drop > 0) {
      drop_mask[grp_idx[d_g > hi_thr]] <- TRUE
      message(sprintf("[pooled-wbc-ref] Tukey cap (%s): dropped %d/%d cells with nCount > %.0f (Q3+%g×IQR)",
                      g, n_drop, length(grp_idx), hi_thr, tukey_k))
    }
  }
  n_kept <- sum(!drop_mask)
  if (any(drop_mask)) {
    pooled_annot  <- pooled_annot[!drop_mask, , drop = FALSE]
    pooled_counts <- pooled_counts[, !drop_mask, drop = FALSE]
    message(sprintf("[pooled-wbc-ref] Tukey cap total: %d cells dropped, %d remain",
                    sum(drop_mask), n_kept))
  }
}

# ── Numbat lambdas_ref ────────────────────────────────────────────────────────
message("[pooled-wbc-ref] 构建 Numbat lambdas_ref (aggregate_counts)...")
lambdas_ref <- numbat::aggregate_counts(
  count_mat  = pooled_counts,
  annot      = data.frame(cell  = pooled_annot$barcode,
                          group = pooled_annot$group,
                          stringsAsFactors = FALSE),
  normalized = TRUE,
  verbose    = FALSE
)
lambdas_path <- file.path(out_dir, "lambdas_ref_pooled_wbc.rds")
saveRDS(lambdas_ref, lambdas_path)
message(sprintf("[pooled-wbc-ref] lambdas_ref: %d 基因 × %d 类型 → %s",
  nrow(lambdas_ref), ncol(lambdas_ref), lambdas_path))

# ── InferCNV 计数矩阵 ──────────────────────────────────────────────────────────
counts_path <- file.path(out_dir, "pooled_wbc_counts.rds")
saveRDS(pooled_counts, counts_path)
message(sprintf("[pooled-wbc-ref] InferCNV 计数矩阵: %d 基因 × %d 细胞 → %s",
  nrow(pooled_counts), ncol(pooled_counts), counts_path))

# ── 注释 CSV ──────────────────────────────────────────────────────────────────
write.csv(pooled_annot, file.path(out_dir, "pooled_wbc_annot.csv"), row.names = FALSE)

# ── 汇总表 ────────────────────────────────────────────────────────────────────
grp_summary <- as.data.frame(group_n[names(group_n) %in% keep_groups])
colnames(grp_summary) <- c("group", "n_cells")
grp_summary$n_samples <- vapply(grp_summary$group, function(g)
  length(unique(pooled_annot$source_sid[pooled_annot$group == g])),
  integer(1))
grp_summary <- grp_summary[order(-grp_summary$n_cells), ]
write.csv(grp_summary, file.path(out_dir, "ref_group_counts.csv"), row.names = FALSE)

manifest_df <- do.call(rbind, manifest)
write.csv(manifest_df, file.path(out_dir, "manifest.csv"), row.names = FALSE)

# ── 构建参数记录 ──────────────────────────────────────────────────────────────
params <- c(
  list(
    config_path  = cfg_path,
    out_dir      = out_dir,
    built_at     = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    n_samples_ok = n_ok,
    n_cells      = ncol(pooled_counts),
    n_genes      = nrow(pooled_counts),
    n_cell_types = ncol(lambdas_ref),
    seed         = seed,
    min_cells_per_group_global = min_global
  ),
  cfg_ref
)
yaml::write_yaml(params, file.path(out_dir, "build_params.yaml"))

message("\n[pooled-wbc-ref] 细胞类型汇总:")
print(grp_summary)
message(sprintf(
  "\n[pooled-wbc-ref] 完成。总计 %d 细胞 | %d 基因 | %d 类型 | 覆盖 %d 样本",
  ncol(pooled_counts), nrow(pooled_counts), ncol(lambdas_ref), n_ok))
message("[pooled-wbc-ref] 产出目录: ", out_dir)
message("  Numbat:   设置 numbat.lambdas_ref_path: ", lambdas_path)
message("  InferCNV: 设置 infercnv.pooled_wbc_ref_path: ", counts_path)
