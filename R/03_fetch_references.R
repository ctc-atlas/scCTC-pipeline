# R/03_fetch_references.R — V12 §2: 健康白细胞参照选择与分层采样
# 使用 R/02 UCell 产生的 Identity_* 分数选择 5 类参照 (T/B/NK/Mono/Neutrophil)，
# 确保参照筛选和终端分类使用同一打分源 (UCell)。
# 按测序深度十分位分层抽样，避免仅抽高深度细胞导致的参照偏移。
# 输出: 更新 Seurat metadata 中的 InferCNV_Reference / PanLeuko_Class 列。

suppressPackageStartupMessages({
  library(Seurat)
})

source("scripts/init_pipeline.R")

message("[Module 03] V12 §2 — Healthy leukocyte reference selection (UCell-based)")

for (s in config$samples) {
  sid <- s$id
  env <- init_sample(sid, "M03_FetchRef")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log

  in_file <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  if (!file.exists(in_file)) {
    message(sprintf("[%s] Skipping — missing %s", sid, in_file))
    next
  }

  sobj <- readRDS(in_file)
  meta <- sobj@meta.data
  n_cells <- nrow(meta)

  thr <- config$thresholds %||% list()
  ip <- thr$identity_positive %||% 0.1
  dbl_thr <- thr$doublet_score %||% 0.25

  get_col <- function(col) {
    if (col %in% colnames(meta)) return(meta[[col]])
    rep(0, n_cells)
  }

  # §2: 排除污染轴与高分双胞
  is_clean <- (get_col("Identity_Artifact") < ip) &
              (get_col("Identity_Epithelial") < ip) &
              (get_col("Identity_Stromal_CAF") < ip) &
              (get_col("Identity_Endothelial") < ip) &
              (get_col("Doublet_Score") < dbl_thr)

  counts_mat <- GetAssayData(sobj, layer = "counts")
  get_expr <- function(gene) {
    if (gene %in% rownames(counts_mat)) {
      as.numeric(counts_mat[gene, ])
    } else {
      rep(0, n_cells)
    }
  }

  cd3d  <- get_expr("CD3D")
  cd79a <- get_expr("CD79A")
  cd14  <- get_expr("CD14")
  fcgr3b <- get_expr("FCGR3B")
  nkg7  <- get_expr("NKG7")

  val_lym <- get_col("Identity_Lymphoid")
  val_mye <- get_col("Identity_Myeloid")
  val_neu <- get_col("Identity_Neutrophil")
  val_im_neu <- get_col("Identity_Immature_Neu")

  adaptive_upper <- function(values, n_mads = 4, min_floor = 0.05) {
    if (length(values) == 0) return(min_floor)
    med <- median(values, na.rm = TRUE)
    spread <- mad(values, constant = 1.4826, na.rm = TRUE)
    max(min_floor, med + n_mads * spread)
  }

  amad <- thr$amad %||% list()
  im_neu_thr <- adaptive_upper(
    val_im_neu[is_clean],
    n_mads = amad$im_neu_n_mads %||% amad$default_n_mads %||% 4,
    min_floor = amad$min_floor %||% 0.05
  )
  im_neu_burden <- get_expr("MPO") + get_expr("ELANE") + get_expr("PRTN3") +
                   get_expr("AZU1") + get_expr("CAMP") + get_expr("DEFA4")

  # ============================================================================
  # v5 Phase 4 — R/03 upstream sync (docs/pan_leuko_strategy_v5.md §8 Phase 4)
  # Replaces v4 single-gene cardinal gates with v5 UCell argmax + Neutrophil-first.
  # Same 5-step logic as R/09 Phase 2 (verified there to reduce Mono over-collect
  # from 66% median down to physiological levels). config flag for safe rollback.
  # ============================================================================
  # Default FALSE (2026-05-15 rollback): v5 R/03 改造在 38 RM 上实证失败
  # — UCell argmax 在 R/03 这层让 NK 池崩塌, 配合 pooled_wbc_ref 切换共同导致
  # HD 假阳性 CTC +281% (Phase 4 first run) → +528% (NK fix attempt).
  # 保留代码 + flag 以便后续 (Phase 4 alt) 单独评估"只去 FCGR3A"路径.
  # Phase 1-3 已成功落地, 不依赖此 flag — 用 v4 单基因门即可.
  use_v5_gates <- isTRUE(config$pan_leuko_v5_r03_soft_gates_enabled %||% FALSE)
  if (use_v5_gates) {
    # v5 UCell axes (written by R/02 v5 Phase 1)
    ax_T_v5     <- get_col("Identity_T_cell")
    ax_B_v5     <- get_col("Identity_B_cell")
    ax_NK_v5    <- get_col("Identity_NK_cell")
    ax_Plas_v5  <- get_col("Identity_Plasma_Cell")
    ax_CMono_v5 <- get_col("Identity_Classical_Mono")
    ax_NMono_v5 <- get_col("Identity_NonClassical_Mono")
    ax_cDC1_v5  <- get_col("Identity_DC_cDC1")
    ax_cDC2_v5  <- get_col("Identity_DC_cDC2")
    ax_pDC_v5   <- get_col("Identity_DC_pDC")
    ax_NMat_v5  <- get_col("Identity_Neutrophil_Mature")
    ax_Eos_v5   <- get_col("Identity_Eosinophil")
    ax_Baso_v5  <- get_col("Identity_Basophil")
    ax_DC_v5    <- pmax(ax_cDC1_v5, ax_cDC2_v5, ax_pDC_v5, na.rm = TRUE)

    # Neutrophil-first hard evidence (Tier-1: FCGR3B/CXCR2/CEACAM3 only — verified
    # specific per RM260420-2 实证. CSF3R/S100A12 removed: 68%/69% in Ref_Mono.)
    cxcr2_v5   <- get_expr("CXCR2")
    ceacam3_v5 <- get_expr("CEACAM3")
    neu_tier1_v5 <- (as.numeric(fcgr3b > 0) + as.numeric(cxcr2_v5 > 0) +
                     as.numeric(ceacam3_v5 > 0)) > 0
    neu_granule_v5 <- as.numeric(get_expr("MPO") > 0)   + as.numeric(get_expr("ELANE") > 0) +
                      as.numeric(get_expr("PRTN3") > 0) + as.numeric(get_expr("AZU1") > 0) +
                      as.numeric(get_expr("CAMP") > 0)  + as.numeric(get_expr("DEFA4") > 0) +
                      as.numeric(get_expr("CTSG") > 0)  + as.numeric(get_expr("LCN2") > 0) +
                      as.numeric(get_expr("LTF") > 0)
    neu_hard_v5 <- neu_tier1_v5 | (neu_granule_v5 >= 2)
    eos_tier1_v5 <- (as.numeric(get_expr("IL5RA") > 0) +
                     as.numeric(get_expr("SIGLEC8") > 0)) > 0
    neu_hard_final_v5 <- neu_hard_v5 & !eos_tier1_v5

    # ===========================================================================
    # Anti-evidence penalty stack — solves NK ↔ NonClassical_Mono ↔ CD8-effector T
    # "三重身份混淆" (FCGR3A NK+ncMono 共享 / GNLY-NKG7 NK+CD8 共享).
    # 权重通过 config$thresholds$lineage_anti_evidence 可调; 默认 v14c §3.4 风格.
    # ===========================================================================
    ae_cfg <- config$thresholds$lineage_anti_evidence %||% list()
    w_nk_vs_nmono   <- ae_cfg$nk_penalty_from_nmono   %||% 0.60
    w_nk_vs_t       <- ae_cfg$nk_penalty_from_t       %||% 0.80
    w_nmono_vs_nk   <- ae_cfg$nmono_penalty_from_nk   %||% 0.70
    w_nmono_vs_t    <- ae_cfg$nmono_penalty_from_t    %||% 0.80
    w_t_bonus_nk    <- ae_cfg$t_bonus_from_nk         %||% 0.30
    w_t_vs_nmono    <- ae_cfg$t_penalty_from_nmono    %||% 0.80
    nk_adj      <- pmax(0, pmin(1, ax_NK_v5    - w_nk_vs_nmono   * ax_NMono_v5 - w_nk_vs_t   * ax_T_v5))
    nmono_adj   <- pmax(0, pmin(1, ax_NMono_v5 - w_nmono_vs_nk   * ax_NK_v5    - w_nmono_vs_t * ax_T_v5))
    tcell_adj   <- pmax(0, pmin(1, ax_T_v5     + w_t_bonus_nk    * ax_NK_v5    - w_t_vs_nmono * ax_NMono_v5))

    # UCell argmax over 9 main lineage axes
    # NK / NonClassical_Mono / T_cell 用 anti-evidence 调整后的分数,
    # 其他轴 (B, Classical_Mono, DC, Eos, Baso, Plasma) 保持纯 UCell.
    ax_mat_v5 <- cbind(T_cell = tcell_adj, B_cell = ax_B_v5, NK_cell = nk_adj,
                       Plasma = ax_Plas_v5,
                       Classical_Mono = ax_CMono_v5, NonClassical_Mono = nmono_adj,
                       DC_APC = ax_DC_v5,
                       Eosinophil = ax_Eos_v5, Basophil = ax_Baso_v5)
    top1_axis_v5  <- apply(ax_mat_v5, 1, function(r) colnames(ax_mat_v5)[which.max(r)])
    top1_score_v5 <- apply(ax_mat_v5, 1, max, na.rm = TRUE)

    # 5-step main flow (R/03 doesn't have a "strict path" — Neu-first overrides argmax)
    # Threshold: top1_score > ip AND parent-lineage axis > ip (sanity net to keep
    # v5 a strict refinement of v4 — without it, RM260325-2 expanded Mono pool
    # from 4031 to 10202 cells by recruiting cells with Identity_Myeloid < 0.1).
    is_t    <- is_clean & !neu_hard_final_v5 & top1_axis_v5 == "T_cell" &
               top1_score_v5 > ip & val_lym > ip
    is_b    <- is_clean & !neu_hard_final_v5 & top1_axis_v5 %in% c("B_cell", "Plasma") &
               top1_score_v5 > ip & val_lym > ip
    is_nk   <- is_clean & !neu_hard_final_v5 & top1_axis_v5 == "NK_cell" &
               top1_score_v5 > ip & val_lym > ip
    is_mono <- is_clean & !neu_hard_final_v5 &
               top1_axis_v5 %in% c("Classical_Mono","NonClassical_Mono") &
               top1_score_v5 > ip & val_mye > ip
    is_neut <- is_clean & neu_hard_final_v5
    # Within Neutrophil: immature subset by UCell argmax (Immature > Mature)
    val_im_neu_score <- val_im_neu  # alias kept for downstream Phase C compatibility
    is_im_neut <- is_neut & (val_im_neu > ax_NMat_v5) & (val_im_neu > 0)

    message(sprintf("[R/03] v5 Phase 4 gates: T=%d B=%d NK=%d Mono=%d Neut=%d (Imm=%d)",
                    sum(is_t), sum(is_b), sum(is_nk), sum(is_mono), sum(is_neut), sum(is_im_neut)))
  } else {
    # v4 fallback: single-gene cardinal gates (legacy)
    is_t    <- is_clean & (val_lym > ip) & (cd3d > 0)
    is_b    <- is_clean & (val_lym > ip) & (cd79a > 0)
    is_nk   <- is_clean & (val_lym > ip) & (cd3d == 0) & (nkg7 > 0)
    is_mono <- is_clean & (val_mye > ip) & (cd14 > 0)
    is_neut <- is_clean & (val_neu > ip) & (fcgr3b > 0)
    is_im_neut <- is_clean & (val_im_neu > im_neu_thr) & (im_neu_burden > 0)
  }

  # ======================================================================
  # Phase C: Split Ref_Neutrophil into Resting / DLD_Activated / Immature
  # docs/archive/improvement/DLD_activated_neutrophil_like_cells.md §6
  # InferCNV_Reference / Class column gets split labels (used by R/05).
  # PanLeuko_Class always keeps "Ref_Neutrophil" so R/09 needs no change.
  # Oracle safeguard: any subgroup below min_ref_per_group → explicit log
  # and full fallback to single Ref_Neutrophil (legacy behaviour).
  # ======================================================================
  min_ref_split <- as.integer(config$infercnv_baseline$min_ref_per_group %||% 10L)

  # Inflammatory activation proxy: NF-kB axis (CXCL8, IL1B, NFKBIA, TNFAIP3)
  # per-cell raw count sum — specific to chip-induced activation without
  # confounding ubiquitous stress genes (FOS/JUN per Oracle review).
  dld_inflam_split_genes <- thr$dld_neu_inflam_split_genes %||%
                            c("CXCL8", "IL1B", "NFKBIA", "TNFAIP3")
  inflam_act_score <- rowSums(vapply(
    dld_inflam_split_genes,
    get_expr,
    FUN.VALUE = numeric(n_cells)
  ))

  # Mature neutrophil pool (is_neut, excluding immature subset)
  mature_neut_mask <- is_neut & !is_im_neut
  n_immature_split <- sum(is_im_neut)

  if (sum(mature_neut_mask) >= 2L) {
    inflam_median_mature <- median(inflam_act_score[mature_neut_mask], na.rm = TRUE)
    is_neut_activated <- mature_neut_mask & (inflam_act_score > inflam_median_mature)
    is_neut_resting   <- mature_neut_mask & !is_neut_activated
  } else {
    is_neut_activated <- rep(FALSE, n_cells)
    is_neut_resting   <- mature_neut_mask
  }

  n_resting_split   <- sum(is_neut_resting)
  n_activated_split <- sum(is_neut_activated)

  # Promotion gate: ALL required subgroups must have enough cells.
  # Immature can be 0 (sample may simply lack immature neutrophils);
  # Resting and Activated must each meet min_ref_split.
  immature_ok <- (n_immature_split == 0L) || (n_immature_split >= min_ref_split)
  use_split   <- (n_resting_split   >= min_ref_split) &&
                 (n_activated_split >= min_ref_split) &&
                 immature_ok

  if (use_split) {
    # Assign neutrophil sub-labels for InferCNV_Reference / Class column.
    # Immature: separate group when cells ≥ min_ref_split, else merge into Resting.
    neu_lbl_activated <- "Ref_Neutrophil_DLD_Activated"
    neu_lbl_resting   <- "Ref_Neutrophil_Resting"
    neu_lbl_immature  <- if (n_immature_split >= min_ref_split) "Ref_Neutrophil_Immature" else "Ref_Neutrophil_Resting"
    neu_ref_types_vec <- unique(c(neu_lbl_resting, neu_lbl_activated, neu_lbl_immature))
    v10_log$info(sprintf(
      "Phase C ref split ACTIVE: Resting=%d Activated=%d Immature=%d (min_ref=%d) | InferCNV groups: %s",
      n_resting_split, n_activated_split, n_immature_split, min_ref_split,
      paste(neu_ref_types_vec, collapse = ", ")
    ))
  } else {
    # Explicit fallback log (Oracle safeguard).
    neu_lbl_activated <- "Ref_Neutrophil"
    neu_lbl_resting   <- "Ref_Neutrophil"
    neu_lbl_immature  <- "Ref_Neutrophil"
    neu_ref_types_vec <- "Ref_Neutrophil"
    v10_log$info(sprintf(
      "Phase C ref split FALLBACK → single Ref_Neutrophil: Resting=%d Activated=%d Immature=%d (min_ref=%d — one or more below threshold)",
      n_resting_split, n_activated_split, n_immature_split, min_ref_split
    ))
  }

  ref_label <- rep("Observation", n_cells)
  ref_label[is_neut_resting]   <- neu_lbl_resting
  ref_label[is_neut_activated] <- neu_lbl_activated
  ref_label[is_im_neut]        <- neu_lbl_immature
  ref_label[is_mono] <- "Ref_Monocyte"
  ref_label[is_b]    <- "Ref_B_Cell"
  ref_label[is_nk]   <- "Ref_NK_Cell"
  ref_label[is_t]    <- "Ref_T_Cell"

  # PanLeuko_Class always uses "Ref_Neutrophil" regardless of split so that
  # R/09_pan_leuko.R needs no modification (it matches on "Ref_Neutrophil").
  pan_label <- ref_label
  pan_im_neut <- is_im_neut & !(is_t | is_b | is_nk)
  pan_label[is_neut_resting]   <- "Ref_Neutrophil"
  pan_label[is_neut_activated] <- "Ref_Neutrophil"
  pan_label[pan_im_neut]       <- "Ref_Neutrophil"

  # §2: 按测序深度十分位分层抽样, 每类不超过 max_cells_per_type
  max_ref <- config$infercnv_baseline$max_cells_per_type %||% 300
  if (!"nFeature_RNA" %in% colnames(meta)) {
    v10_log$error("Required metadata column nFeature_RNA is missing; cannot stratify InferCNV references by depth.")
    stop(sprintf("[%s] Missing nFeature_RNA in Seurat metadata", sid))
  }
  depth <- meta$nFeature_RNA

  ref_types <- c("Ref_T_Cell", "Ref_B_Cell", "Ref_NK_Cell", "Ref_Monocyte", neu_ref_types_vec)
  keep_idx <- c()

  set.seed(42)
  for (rt in ref_types) {
    pool_idx <- which(ref_label == rt)
    n_pool <- length(pool_idx)
    v10_log$info(sprintf("  %s: %d cells in pool", rt, n_pool))

    if (n_pool <= max_ref) {
      keep_idx <- c(keep_idx, pool_idx)
      next
    }

    pool_depth <- depth[pool_idx]
    bins <- tryCatch(
      as.integer(cut(pool_depth, breaks = quantile(pool_depth, probs = seq(0, 1, 0.1)),
                      include.lowest = TRUE, labels = FALSE)),
      error = function(e) rep(1L, n_pool)
    )
    n_bins <- length(unique(bins))
    n_per_bin <- ceiling(max_ref / n_bins)

    sampled <- c()
    for (b in unique(bins)) {
      bin_idx <- pool_idx[bins == b]
      take <- min(length(bin_idx), n_per_bin)
      sampled <- c(sampled, sample(bin_idx, take))
    }
    if (length(sampled) > max_ref) {
      sampled <- sample(sampled, max_ref)
    }
    keep_idx <- c(keep_idx, sampled)
  }

  keep_idx <- unique(keep_idx[keep_idx > 0])
  if (length(keep_idx) > 0) {
    ref_label[-keep_idx] <- "Observation"
  } else {
    v10_log$warning("No reference cells retained after downsampling; all cells remain Observation.")
    ref_label[] <- "Observation"
  }

  sobj$InferCNV_Reference <- ref_label
  sobj$PanLeuko_Class <- pan_label
  sobj$Class <- ref_label

  # Write InferCNV metadata CSV
  meta_export <- data.frame(
    Class = sobj$Class,
    PanLeuko_Class = sobj$PanLeuko_Class,
    row.names = colnames(sobj)
  )
  meta_dest <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))
  write.csv(meta_export, meta_dest)

  tmp_file <- paste0(in_file, ".tmp_", Sys.getpid())
  saveRDS(sobj, tmp_file)
  if (!file.rename(tmp_file, in_file)) {
    if (!file.copy(tmp_file, in_file, overwrite = TRUE)) {
      unlink(tmp_file)
      stop(sprintf("[%s] Failed to atomically update %s", sid, in_file))
    }
    unlink(tmp_file)
  }

  ref_counts <- table(ref_label[ref_label != "Observation"])
  pan_counts <- table(pan_label[pan_label != "Observation"])
  v10_log$info(sprintf("V12 §2 references selected: %s | total=%d",
    paste(names(ref_counts), ref_counts, sep="=", collapse=", "),
    sum(ref_counts)))
  v10_log$info(sprintf(
    "V14a pan-leuko neutrophil-like rescue: Identity_Immature_Neu threshold=%.4f | immature_neutrophil_like=%d | PanLeuko refs: %s",
    im_neu_thr,
    sum(pan_im_neut),
    paste(names(pan_counts), pan_counts, sep="=", collapse=", ")
  ))
}

message("[Module 03] V12 §2 — Reference selection complete.")
