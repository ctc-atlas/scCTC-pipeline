# =============================================================================
# R/report/load.R — Phase 1：样本数据加载 + artifact mask 工具
# =============================================================================
# Step 4 机械拆分自 R/08_clinical_report.R（§9 Step 4 / §3.3）。
# 整体平移，函数体一字未改 —— 逐字节回归由 tests/golden/ 网保证。
# 含：compute_ifn_artifact_mask / compute_inflammasome_artifact_mask /
#     compute_panleuko_ref_confirmed_mask / load_sample_data（Phase 1）
# =============================================================================

# Option B.3: IFN-Imprinted Artifact veto - narrow IFN-mechanism-specific rule
# (docs/improvement/pan_leuko_v5_known_caveats.md §6.6)
# ---------------------------------------------------------------------------------
# Mechanism: Type-I IFN response activates 100+ ISG (interferon-stimulated genes)
# in concerted patterns. Some chromosomes carry ISG clusters (chr19q13 IFI16/IFI30
# /KIR; chr16 innate-immunity scattered; chr1q21 S100A; chr12q24 OAS cluster).
# When a cell has active IFN signaling, expression rises broadly. Numbat's
# posterior CNV inference uses gene-expression elevation as a primary signal
# for amp/bamp; its BAF (allele) data CANNOT distinguish IFN-driven expression
# from real biallelic amplification (both yield MAF approx 0.5). Result:
# IFN-active immune cells get misclassified as Numbat tumor-compartment with
# amp/bamp segments.
#
# Three-condition narrow rule (B.3) - only fires on cells matching the
# IFN-driven Numbat artifact fingerprint:
#   (1) Cell is in base_mask (already Immune-Imprinted CNV+) - restricts to the
#       gray-zone bucket; never touches real CTC/CAML/CHC/etc. that have their
#       own R/08 lineage gates.
#   (2) Cell has cell-level Type-I IFN UCell score above a sample-adaptive
#       threshold (max of 0.05 absolute floor and median + 1.5*MAD). Real CTCs
#       (epi-derived) don't mount IFN responses; only immune cells do.
#   (3) Cell's Numbat clone consensus segments are *all* amp/bamp (no LOH or
#       del). Real malignant clones typically carry mixed amp+loh+del events;
#       a pure-amp/bamp pattern is consistent with expression-driven mimicry.
#   (4) Cell looks monocytic (Identity_Myeloid > 0.20 AND > Identity_Neutrophil).
#       The clinical label is "Inflammatory Monocyte / IFN+ (Non-CTC)", so we
#       restrict to cells whose lineage actually supports that label. Cells that
#       fail this guard stay in the original Immune-Imprinted bucket.
#
# Cells failing any condition remain in their original Immune-Imprinted bucket
# (conservative - manual review surface preserved). Cells matching all four
# get reclassified as "Inflammatory Monocyte / IFN+ (Non-CTC)" - clinically
# valuable signal (recent vaccination / viral infection / autoimmunity).
#
# Calibrated on WBC-20250616-2 (HD outlier where Numbat called chr19 whole-chr
# bamp on clone 2 + chr9 partial amp on clone 3; both clones' segs are pure
# amp/bamp and ~30% of their cells personally have high IFN UCell).
compute_ifn_artifact_mask <- function(meta, sobj, sample_dir, base_mask,
                                      v10_log = NULL) {
  n_cells <- nrow(meta)
  null_result <- list(is_artifact = rep(FALSE, n_cells),
                      ifn_score   = rep(0,     n_cells),
                      ifn_thr     = NA_real_,
                      pure_amp_clones = character(0))
  if (!any(base_mask, na.rm = TRUE)) return(null_result)

  # ---- (a) Cell-level Type-I IFN UCell score with sample-adaptive threshold ---
  ifn_genes <- c("ISG15","IFIT1","IFIT3","MX1","OAS1","RSAD2",
                 "IFI44L","USP18","IFI6","STAT1")
  ifn_present <- intersect(ifn_genes, rownames(sobj))
  ifn_score <- rep(0, n_cells)
  ifn_thr   <- NA_real_
  if (length(ifn_present) >= 4) {
    sobj_ifn <- tryCatch(
      suppressWarnings(Seurat::AddModuleScore(sobj, features = list(ifn_present),
                                               name = "IFN_Module_OptB", ctrl = 5)),
      error = function(e) NULL)
    if (!is.null(sobj_ifn) && "IFN_Module_OptB1" %in% colnames(sobj_ifn@meta.data)) {
      sc <- sobj_ifn@meta.data$IFN_Module_OptB1
      names(sc) <- rownames(sobj_ifn@meta.data)
      ifn_score <- sc[rownames(meta)]
      ifn_score[is.na(ifn_score)] <- 0
      # Sample-adaptive: median + 1.5*MAD, floored at 0.05 absolute.
      # In low-IFN samples MAD is tiny so threshold sits at floor (rare hits);
      # in high-IFN samples threshold rises so only clear outliers get flagged.
      ifn_med <- median(ifn_score, na.rm = TRUE)
      ifn_mad <- mad(ifn_score, constant = 1.4826, na.rm = TRUE)
      ifn_thr <- max(0.05, ifn_med + 1.5 * ifn_mad)
    }
  } else if (!is.null(v10_log)) {
    v10_log$info(sprintf("Option B.3 IFN veto: only %d/%d IFN genes present, skipping",
                         length(ifn_present), length(ifn_genes)))
  }
  ifn_high <- is.finite(ifn_thr) & ifn_score > ifn_thr

  # ---- (b) Numbat clones with pure-amp/bamp consensus (no LOH/del) ------------
  # Real malignant clones typically carry mixed amp+loh+del; pure-amp/bamp is
  # consistent with expression-driven mimicry from IFN-induced ISG cluster
  # elevation. Parse the latest segs_consensus_*.tsv and bucket clones.
  pure_amp_clones <- character(0)
  seg_file <- tryCatch(
    tail(sort(list.files(file.path(sample_dir, "numbat"),
                          pattern = "^segs_consensus_\\d+\\.tsv$",
                          full.names = TRUE)), 1),
    error = function(e) character(0))
  if (length(seg_file) > 0 && file.exists(seg_file)) {
    sc <- tryCatch(read.delim(seg_file, stringsAsFactors = FALSE),
                   error = function(e) NULL)
    if (!is.null(sc) && nrow(sc) > 0 && "sample" %in% names(sc)) {
      state_col <- if ("cnv_state_post" %in% names(sc)) "cnv_state_post" else "cnv_state"
      states <- as.character(sc[[state_col]])
      non_neu <- !is.na(states) & states != "neu"
      for (cl in unique(as.character(sc$sample[non_neu]))) {
        cl_states <- states[as.character(sc$sample) == cl & non_neu]
        if (length(cl_states) > 0 && all(cl_states %in% c("amp", "bamp"))) {
          pure_amp_clones <- c(pure_amp_clones, cl)
        }
      }
    }
  }

  # ---- (c) Monocyte-specificity guard (clinical label says "Monocyte") -------
  ax_mye <- if ("Identity_Myeloid"    %in% colnames(meta)) meta$Identity_Myeloid    else rep(0, n_cells)
  ax_neu <- if ("Identity_Neutrophil" %in% colnames(meta)) meta$Identity_Neutrophil else rep(0, n_cells)
  is_monocytic <- !is.na(ax_mye) & ax_mye > 0.20 & !is.na(ax_neu) & ax_mye > ax_neu

  # ---- (d) Apply four-condition veto: base AND ifn_high AND pure_amp AND mono -
  numbat_clone <- if ("Numbat_Clone" %in% colnames(meta))
                    as.character(meta$Numbat_Clone) else rep(NA_character_, n_cells)
  in_pure_amp_clone <- !is.na(numbat_clone) & numbat_clone %in% pure_amp_clones

  is_artifact <- base_mask & ifn_high & in_pure_amp_clone & is_monocytic
  is_artifact[is.na(is_artifact)] <- FALSE

  if (!is.null(v10_log)) {
    n_base       <- sum(base_mask, na.rm = TRUE)
    n_base_ifn   <- sum(base_mask & ifn_high, na.rm = TRUE)
    n_base_clone <- sum(base_mask & in_pure_amp_clone, na.rm = TRUE)
    n_base_mono  <- sum(base_mask & is_monocytic, na.rm = TRUE)
    v10_log$info(sprintf(
      "Option B.3 IFN-Imprinted Artifact veto: pure_amp_clones=[%s] ifn_thr=%.3f base=%d base_ifn_high=%d base_in_pure_amp=%d base_mono=%d artifact_n=%d",
      paste(pure_amp_clones, collapse=","), ifn_thr,
      n_base, n_base_ifn, n_base_clone, n_base_mono, sum(is_artifact)))
  }

  list(is_artifact      = is_artifact,
       ifn_score        = ifn_score,
       ifn_thr          = ifn_thr,
       pure_amp_clones  = pure_amp_clones)
}

# Option B.5: Inflammasome / TLR-driven chr19 Numbat artifact veto
# (docs/improvement/pan_leuko_v5_known_caveats.md §6.9)
# ---------------------------------------------------------------------------------
# Sister veto to B.3 (IFN-driven). Targets a DIFFERENT activation pathway:
# inflammasome / TLR / innate-immunity activation in monocytes drives elevated
# expression of chr19-resident monocyte-specific genes (IFI30 at 19p13.11 is
# the dominant driver; CEACAM cluster at 19q13 also contributes). Numbat reads
# this concerted chr19 expression rise as amp/bamp.
#
# Mechanistically distinct from B.3 because the cells DO NOT mount a classical
# Type-I IFN response (ISG15/IFIT/MX1 are not elevated above sample baseline).
# Empirically identified on WBC-20251124-1 (HD outlier with 250 cells called
# CNV+ by Numbat clone 2 chr19 bamp; leiden 7 monocyte cluster has IFI30 at
# 91% pos vs other clusters 8.2% pos, plus NLRP3/TREM1/AQP9/TLR4 top DE genes
# — classical inflammasome + TLR signature).
#
# Four-condition narrow rule (B.5) parallel to B.3:
#   (1) Cell ∈ base_mask (already Immune-Imprinted CNV+ and not B.3-vetoed)
#   (2) Cell has cell-level Inflammasome UCell score above sample-adaptive
#       threshold (max of 0.05 absolute floor and median + 1.5*MAD on
#       {NLRP3, TLR4, TREM1, AQP9, CSF3R, FPR1, S100A8, S100A9, S100A12,
#        CXCL8, IER3}).
#   (3) Cell's Numbat clone consensus seg(s) include chr19 amp or bamp (this
#       is the chromosome where monocyte-specific gene clusters drive the
#       expression-based mimicry; B.3 uses 'all pure amp' broader test).
#   (4) Cell looks monocytic (Identity_Myeloid > 0.20 AND > Identity_Neutrophil).
#
# Cells matching all four get reclassified as
# "Inflammatory Monocyte / Inflammasome+ (Non-CTC)" — distinct clinical label
# from B.3's "IFN+" so reports can distinguish IFN-driven vs inflammasome-driven
# inflammatory monocyte states.
compute_inflammasome_artifact_mask <- function(meta, sobj, sample_dir, base_mask,
                                               v10_log = NULL) {
  n_cells <- nrow(meta)
  null_result <- list(is_artifact = rep(FALSE, n_cells),
                      inflam_score = rep(0, n_cells),
                      inflam_thr   = NA_real_,
                      chr19_amp_clones = character(0))
  if (!any(base_mask, na.rm = TRUE)) return(null_result)

  # ---- (a) Cell-level Inflammasome / TLR UCell score, sample-adaptive thr ----
  inflam_panel <- c("NLRP3","TLR4","TREM1","AQP9","CSF3R","FPR1",
                    "S100A8","S100A9","S100A12","CXCL8","IER3")
  inflam_present <- intersect(inflam_panel, rownames(sobj))
  inflam_score <- rep(0, n_cells)
  inflam_thr   <- NA_real_
  if (length(inflam_present) >= 5) {
    sobj_im <- tryCatch(
      suppressWarnings(Seurat::AddModuleScore(sobj, features = list(inflam_present),
                                              name = "Inflam_OptB5", ctrl = 5)),
      error = function(e) NULL)
    if (!is.null(sobj_im) && "Inflam_OptB51" %in% colnames(sobj_im@meta.data)) {
      sc <- sobj_im@meta.data$Inflam_OptB51
      names(sc) <- rownames(sobj_im@meta.data)
      inflam_score <- sc[rownames(meta)]
      inflam_score[is.na(inflam_score)] <- 0
      inflam_med <- median(inflam_score, na.rm = TRUE)
      inflam_mad <- mad(inflam_score, constant = 1.4826, na.rm = TRUE)
      inflam_thr <- max(0.05, inflam_med + 1.5 * inflam_mad)
    }
  } else if (!is.null(v10_log)) {
    v10_log$info(sprintf("Option B.5 inflammasome veto: only %d/%d genes present, skipping",
                         length(inflam_present), length(inflam_panel)))
  }
  inflam_high <- is.finite(inflam_thr) & inflam_score > inflam_thr

  # ---- (b) Numbat clones with chr19 amp/bamp segment ------------------------
  chr19_amp_clones <- character(0)
  seg_file <- tryCatch(
    tail(sort(list.files(file.path(sample_dir, "numbat"),
                          pattern = "^segs_consensus_\\d+\\.tsv$",
                          full.names = TRUE)), 1),
    error = function(e) character(0))
  if (length(seg_file) > 0 && file.exists(seg_file)) {
    sc <- tryCatch(read.delim(seg_file, stringsAsFactors = FALSE),
                   error = function(e) NULL)
    if (!is.null(sc) && nrow(sc) > 0 && all(c("sample","CHROM") %in% names(sc))) {
      state_col <- if ("cnv_state_post" %in% names(sc)) "cnv_state_post" else "cnv_state"
      sc_19_amp <- sc[as.character(sc$CHROM) == "19" &
                       sc[[state_col]] %in% c("amp", "bamp"), , drop = FALSE]
      if (nrow(sc_19_amp) > 0) {
        chr19_amp_clones <- unique(as.character(sc_19_amp$sample))
      }
    }
  }

  # ---- (c) Monocyte guard (same as B.3) -----------------------------------
  ax_mye <- if ("Identity_Myeloid"    %in% colnames(meta)) meta$Identity_Myeloid    else rep(0, n_cells)
  ax_neu <- if ("Identity_Neutrophil" %in% colnames(meta)) meta$Identity_Neutrophil else rep(0, n_cells)
  is_monocytic <- !is.na(ax_mye) & ax_mye > 0.20 & !is.na(ax_neu) & ax_mye > ax_neu

  # ---- (d) Four-condition veto ---------------------------------------------
  numbat_clone <- if ("Numbat_Clone" %in% colnames(meta))
                    as.character(meta$Numbat_Clone) else rep(NA_character_, n_cells)
  in_chr19_amp_clone <- !is.na(numbat_clone) & numbat_clone %in% chr19_amp_clones

  is_artifact <- base_mask & inflam_high & in_chr19_amp_clone & is_monocytic
  is_artifact[is.na(is_artifact)] <- FALSE

  if (!is.null(v10_log)) {
    n_base       <- sum(base_mask, na.rm = TRUE)
    n_base_inf   <- sum(base_mask & inflam_high, na.rm = TRUE)
    n_base_chr19 <- sum(base_mask & in_chr19_amp_clone, na.rm = TRUE)
    n_base_mono  <- sum(base_mask & is_monocytic, na.rm = TRUE)
    v10_log$info(sprintf(
      "Option B.5 Inflammasome Artifact veto: chr19_amp_clones=[%s] inflam_thr=%.3f base=%d base_inflam_high=%d base_in_chr19_amp=%d base_mono=%d artifact_n=%d",
      paste(chr19_amp_clones, collapse=","), inflam_thr,
      n_base, n_base_inf, n_base_chr19, n_base_mono, sum(is_artifact)))
  }

  list(is_artifact      = is_artifact,
       inflam_score     = inflam_score,
       inflam_thr       = inflam_thr,
       chr19_amp_clones = chr19_amp_clones)
}

# Option B.6: Pan-Leuko Reference-Confirmed Numbat Artifact veto
# (docs/improvement/pan_leuko_v5_known_caveats.md §6.10)
# ---------------------------------------------------------------------------------
# Third sister-veto in the Numbat-artifact stack (B.3 + B.5 + B.6). Targets the
# residual cells that B.3 (IFN-driven) and B.5 (inflammasome-driven) leave in
# the Tumor-like Unresolved (CNV+, Immune-Imprinted) bucket but that are
# nonetheless reference-confirmed leukocytes by the upstream R/03 PanLeuko_Class
# whole-transcriptome ML classifier. These cells fail the strict-aMAD anchor
# threshold for any_leuko (i_mye / i_lym / i_neu / i_plasma) but pass the
# information-prior threshold ip=0.10 in R/03 — so they ARE leukocytes by
# the more permissive whole-transcriptome reference classifier; they're just
# below the anchor-mediated strict cutoff used by R/08.
#
# Mechanism: Numbat over-clusters such cells onto a "tumor" clone driven by a
# single chromosomal segment (e.g., chr19 bamp in WBC-20251124-1) that's
# actually expression-driven from leukocyte-specific gene clusters rather than
# real DNA-level CNV. The PanLeuko_Class call IS independent (it uses the v5
# winner-takes-all axis test + parent-lineage axis sanity), so a Ref_T_Cell /
# Ref_NK_Cell / Ref_B_Cell / Ref_Monocyte / Ref_Neutrophil tag is strong
# evidence the cell is the named leukocyte type.
#
# Safety: B.6 operates ONLY on is_unresolved_immune_imprinted (cells already
# in the unresolved CNV+ Immune-Imprinted bucket). Real CTC variants
# (CTC / mCTC / CTM / LP-CTC / CHC / TIC / CAML / CEC / TEC / MDSC / PLA /
# MGK / CF / CAF) are already classified upstream and excluded from this pool
# via guard_base & !already_classified, so B.6 cannot clobber them.
#
# Trigger (three-condition rule):
#   (1) Cell ∈ base_mask (still in is_unresolved_immune_imprinted after
#       B.3 + B.5 vetoes; base_mask already requires z_aneu via guard_base).
#   (2) PanLeuko_Class ∈ {Ref_T_Cell, Ref_NK_Cell, Ref_B_Cell, Ref_Monocyte,
#       Ref_Neutrophil}.
#   (3) NOT (Numbat clone is multi-segment AND CNV_Z_Score ≥ z_strict).
#       Cells with TWO independent strong CNV streams (multi-seg Numbat clone
#       carrying ≥2 non-neu chromosomes + cell-level CNV_Z above the strict
#       LP-CTC threshold z_strict=4.0) are LP-CTC candidates and exempted —
#       they stay in Tumor-like Unresolved (CNV+, Immune-Imprinted) for
#       clinical review. Cells with only single-seg Numbat OR CNV_Z below
#       z_strict do NOT meet the LP-CTC bar and are still B.6-vetoed.
#
# Why z_strict=4.0 (not sample-adaptive z_aneu): cells in base_mask already
# pass sample-adaptive z_aneu (which can be ≈1-2 in noisy samples). For LP-CTC
# eligibility we want the STRICTER, sample-independent floor that historically
# anchored real tumor classification — 4.0 is the explicit threshold the
# deep_check verification script flagged 128 cells against. In HD samples
# (e.g. WBC-20250616-2) the multi-seg clones are themselves expression
# artifacts and their cells mostly fall below CNV_Z=4.0, so B.6 still cleans
# them up. In patient samples (RM/CTC) real-tumor multi-seg clones host cells
# above CNV_Z=4.0, and B.6 correctly abstains.
# (Added 2026-05-17 after 68-sample cohort validation; see
# docs/improvement/option_b6_panleuko_ref_confirmed_design.md §15.)
#
# Cells matching all three get reclassified as
# "Reference-Confirmed Leukocyte (Numbat Artifact)" — distinct clinical label
# making it explicit that R/03's classifier confirmed leukocyte identity
# (vs B.3/B.5's mechanism-specific labels).
#
# Does NOT contribute to Hyper_Inflammation_Sample_Flag — B.6 captures
# Ref-confirmed leukocytes that did NOT exhibit IFN/Innate inflammation
# signatures (otherwise they'd already be in B.3/B.5). The flag remains
# tied to IFN+Innate counts only.
compute_panleuko_ref_confirmed_mask <- function(meta, sample_dir, base_mask,
                                                v10_log = NULL) {
  n_cells <- nrow(meta)
  null_result <- list(is_artifact = rep(FALSE, n_cells),
                      panleuko_breakdown = integer(0),
                      multi_seg_clones = character(0))
  if (!any(base_mask, na.rm = TRUE)) return(null_result)
  if (!"PanLeuko_Class" %in% colnames(meta)) {
    if (!is.null(v10_log)) v10_log$info(
      "Option B.6 Pan-Leuko Ref-Confirmed: PanLeuko_Class column missing, skipping")
    return(null_result)
  }

  ref_classes <- c("Ref_T_Cell","Ref_NK_Cell","Ref_B_Cell",
                   "Ref_Monocyte","Ref_Neutrophil")
  pan <- as.character(meta$PanLeuko_Class)
  is_ref_confirmed <- !is.na(pan) & (pan %in% ref_classes)

  # Identify multi-segment Numbat clones (≥2 non-neu CNV chromosomes).
  # These are real-tumor-likely clones; cells in them with z_aneu + Ref_*
  # PanLeuko are LP-CTC candidates and must NOT be vetoed by B.6.
  multi_seg_clones <- character(0)
  seg_file <- tryCatch(
    tail(sort(list.files(file.path(sample_dir, "numbat"),
                          pattern = "^segs_consensus_\\d+\\.tsv$",
                          full.names = TRUE)), 1),
    error = function(e) character(0))
  if (length(seg_file) > 0 && file.exists(seg_file)) {
    sc <- tryCatch(read.delim(seg_file, stringsAsFactors = FALSE),
                   error = function(e) NULL)
    if (!is.null(sc) && nrow(sc) > 0 && all(c("sample","CHROM") %in% names(sc))) {
      state_col <- if ("cnv_state_post" %in% names(sc)) "cnv_state_post" else "cnv_state"
      nonneu <- sc[as.character(sc[[state_col]]) != "neu", , drop = FALSE]
      if (nrow(nonneu) > 0) {
        # Count unique non-neu chromosomes per clone (handles potential dup rows)
        seg_per_clone <- tapply(as.character(nonneu$CHROM), nonneu$sample,
                                 function(x) length(unique(x)))
        multi_seg_clones <- names(seg_per_clone)[seg_per_clone >= 2]
      }
    }
  }

  numbat_clone <- if ("Numbat_Clone" %in% colnames(meta))
                    as.character(meta$Numbat_Clone) else rep(NA_character_, n_cells)
  in_multi_seg_clone <- !is.na(numbat_clone) & numbat_clone %in% multi_seg_clones

  # LP-CTC candidate exemption: cells with TWO independent strong CNV streams
  # (multi-seg Numbat clone AND CNV_Z_Score >= z_strict). z_strict=4.0 matches
  # the strict CNV verification threshold used by the cohort deep-check.
  z_strict <- 4.0
  cnv_z <- if ("CNV_Z_Score" %in% colnames(meta)) meta$CNV_Z_Score else rep(NA_real_, n_cells)
  has_strict_cnv <- !is.na(cnv_z) & cnv_z >= z_strict
  is_lp_ctc_candidate <- in_multi_seg_clone & has_strict_cnv

  is_artifact <- base_mask & is_ref_confirmed & !is_lp_ctc_candidate
  is_artifact[is.na(is_artifact)] <- FALSE

  panleuko_breakdown <- table(pan[is_artifact])

  if (!is.null(v10_log)) {
    n_base       <- sum(base_mask, na.rm = TRUE)
    n_ref        <- sum(base_mask & is_ref_confirmed, na.rm = TRUE)
    n_exempt     <- sum(base_mask & is_ref_confirmed & is_lp_ctc_candidate, na.rm = TRUE)
    n_caught     <- sum(is_artifact, na.rm = TRUE)
    n_resid      <- n_base - n_caught
    breakdown_str <- if (length(panleuko_breakdown) > 0)
                       paste(names(panleuko_breakdown), panleuko_breakdown, sep="=", collapse=" ")
                     else "(none)"
    v10_log$info(sprintf(
      "Option B.6 Pan-Leuko Ref-Confirmed veto: multi_seg_clones=[%s] z_strict=%.1f base=%d ref_confirmed=%d lp_ctc_exempt=%d caught=%d residual_in_immune_imprinted=%d breakdown=[%s]",
      paste(multi_seg_clones, collapse=","), z_strict,
      n_base, n_ref, n_exempt, n_caught, n_resid, breakdown_str))
  }

  list(is_artifact         = is_artifact,
       panleuko_breakdown  = panleuko_breakdown,
       multi_seg_clones    = multi_seg_clones)
}

# ==============================================================================
# Phase 1: 加载样本数据 & 准备元数据 (V12 §0-1.3)
# ==============================================================================
# 读取 Seurat 对象（已包含 UCell 谱系打分），计算双轨制基质代谢配额
# (percent.stroma / percent.structural / percent.plastic)，提取 11 轴
# 谱系连续打分值，以及从上游 R/06 合并 CNV Z-Score 与 Numbat 判定结果。
load_sample_data <- function(sid, sample_dir, v10_log) {
  in_file <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  if (!file.exists(in_file)) {
      v10_log$warning(sprintf("缺少归一化对象 %s，跳过", in_file))
      return(NULL)
  }

  sobj <- readRDS(in_file)
  meta <- sobj@meta.data

  # V12 §1.3 双轨制基质代谢配额:
  #   percent.stroma      — 总基质(COL+ACTA2+FN1+VIM+DCN+LUM)
  #   percent.structural  — 刚性结构工厂(胶原/DCN/LUM/POSTN/FAP)，真 CAF 独有
  #   percent.plastic     — 柔性形变骨架(VIM+FN1+ACTA2)，巨噬/EMT-CTC 也可高表达
  sobj <- PercentageFeatureSet(sobj, pattern = "^COL|^ACTA2$|^FN1$|^VIM$|^DCN$|^LUM$", col.name = "percent.stroma")
  sobj <- PercentageFeatureSet(sobj, pattern = "^COL[1-9]|^DCN$|^LUM$|^POSTN$|^FAP$", col.name = "percent.structural")
  sobj <- PercentageFeatureSet(sobj, pattern = "^VIM$|^FN1$|^ACTA2$", col.name = "percent.plastic")
  meta$percent.stroma <- sobj@meta.data$percent.stroma
  meta$percent.structural <- sobj@meta.data$percent.structural
  meta$percent.plastic <- sobj@meta.data$percent.plastic

  # 提取 V12 §1.1 定义的 11 轴连续谱系打分 (由 R/04 UCell 计算)
  .gm <- function(col) { if (col %in% colnames(meta)) meta[[col]] else rep(0, nrow(meta)) }
  vals <- list(
    epi = .gm("Identity_Epithelial"), str = .gm("Identity_Stromal_CAF"),
    mye = .gm("Identity_Myeloid"), lym = .gm("Identity_Lymphoid"),
    neu = .gm("Identity_Neutrophil"), caf = .gm("Identity_CAF_Core"),
    art = .gm("Identity_Artifact"), plt = .gm("Identity_Platelet"),
    ery = .gm("Identity_Erythroid"), end = .gm("Identity_Endothelial"),
    plasma = .gm("Identity_Plasma_Cell"),
    ne  = .gm("Identity_Neuroendocrine"),
    # V14a: 读入新身份轴；仅当 config 中存在时才读，否则返回 0（防止 RDS 中的旧列污染）
    im_neu = .gm("Identity_Immature_Neu"),
    sclc_p = .gm("Identity_SCLC_P"),
    sclc_y = if (!is.null(config$identity_axes[["SCLC_Y"]])) .gm("Identity_SCLC_Y")
             else rep(0, nrow(meta))
  )

  # 合并 V12 §2 基因组结构推断结果 (来自 R/05 InferCNV + R/06 Numbat)
  final_cnv_path <- file.path(sample_dir, "processed", paste0(sid, "_final_malignant_barcodes.csv"))
  meta$CNV_Verify_Source <- "Not_Evaluated"
  meta$Numbat_Clone <- NA_character_
  meta$Numbat_p_cnv <- NA_real_
  meta$Numbat_Compartment <- NA_character_
  final_cnv_df <- NULL
  if(file.exists(final_cnv_path)) {
      final_cnv_df <- read.csv(final_cnv_path)
      meta$CNV_Z_Score <- NA
      idx <- match(final_cnv_df$Barcode, rownames(meta))
      valid_rows <- !is.na(idx)
      meta$CNV_Z_Score[idx[valid_rows]] <- final_cnv_df$CNV_Z_Score[valid_rows]
      if (any(!valid_rows)) {
          v10_log$warning(sprintf("[%s] %d CNV bundle barcode(s) not found in report metadata; unmatched rows were skipped.",
                                  sid, sum(!valid_rows)))
      }
      if (!("CNV_Verify_Status" %in% names(final_cnv_df))) {
          final_cnv_df$CNV_Verify_Status <- "Verified_Tumor"
      }
      if (!("CNV_Verify_Override" %in% names(final_cnv_df))) {
          final_cnv_df$CNV_Verify_Override <- FALSE
      }
      if (!("CNV_Verify_Override_Reason" %in% names(final_cnv_df))) {
          final_cnv_df$CNV_Verify_Override_Reason <- ""
      }
      meta$CNV_Verify_Status <- "Not_Evaluated"
      meta$CNV_Verify_Override <- FALSE
      meta$CNV_Verify_Override_Reason <- ""
      meta$CNV_Verify_Status[idx[valid_rows]] <- final_cnv_df$CNV_Verify_Status[valid_rows]
      meta$CNV_Verify_Override[idx[valid_rows]] <- as.logical(final_cnv_df$CNV_Verify_Override[valid_rows])
      meta$CNV_Verify_Override_Reason[idx[valid_rows]] <- final_cnv_df$CNV_Verify_Override_Reason[valid_rows]
      meta$CNV_Verify_Source[idx[valid_rows]] <- "R06_CNV_bundle"
      if ("Numbat_Clone" %in% names(final_cnv_df)) {
          meta$Numbat_Clone[idx[valid_rows]] <- as.character(final_cnv_df$Numbat_Clone[valid_rows])
      }
      if ("Numbat_p_cnv" %in% names(final_cnv_df)) {
          meta$Numbat_p_cnv[idx[valid_rows]] <- suppressWarnings(as.numeric(final_cnv_df$Numbat_p_cnv[valid_rows]))
      }
  } else {
      meta$CNV_Z_Score <- 0.0
      meta$CNV_Verify_Status <- "Not_Evaluated"
      meta$CNV_Verify_Override <- FALSE
      meta$CNV_Verify_Override_Reason <- ""
  }

  # ── 映射链 [C][D][E]：检测器证据长表 → 融合 → 7 个分层 CNV 列 + 4 个 shadow 列 ──
  # 取代旧 new_cnv_fields 循环（逐列从 _final_malignant_barcodes.csv 拷入）。
  # writeback_to_meta() 内部跑 fuse_cnv_layer1()（Layer 1）+
  # compute_anti_evidence_shadow()（Layer 2，V14c shadow=NA）。
  # 逐字节回归：tests/golden/verify_writeback.R 实测 6 个 benchmark 样本与旧
  # 循环一致（SCEVAN_Fallback_Reason 已知无害发散，见该 detector/writeback 注释）。
  evidence_long_path <- file.path(sample_dir, "processed",
                                  paste0(sid, "_cell_evidence_long.csv"))
  if (file.exists(evidence_long_path)) {
      evidence_long <- read.csv(evidence_long_path, stringsAsFactors = FALSE,
                                check.names = FALSE)
      meta <- writeback_to_meta(meta, evidence_long, config)
  } else if (!is.null(final_cnv_df) && is.data.frame(final_cnv_df)) {
      # 无 cell_evidence_long 工件，但 _final_malignant_barcodes.csv 仍在 ——
      # R/06 早于 387b52c（Step 1）的存量 run。回退到 legacy new_cnv_fields
      # 循环（逐列从 final_cnv_df 拷入），逐字节复刻 Step 3 前的 R/08，避免对
      # 未重跑 R/06 的样本造成 CNV 列信息回归。重跑 R/06（infercnv_score 步）
      # 即生成 cell_evidence_long，自动走上面的 writeback 路径。
      new_cnv_fields <- c("InferCNV_Evidence", "SCEVAN_Status", "SCEVAN_Evaluable",
                          "SCEVAN_Fallback_Reason", "Expression_CNV_Evidence",
                          "BAF_CNV_Evidence", "CNV_Evidence_Class")
      for (fld in new_cnv_fields) {
          default_val <- if (fld == "SCEVAN_Evaluable") FALSE else "missing"
          meta[[fld]] <- default_val
          if (fld %in% names(final_cnv_df)) {
              idx_fld <- match(final_cnv_df$Barcode, rownames(meta))
              valid_fld <- !is.na(idx_fld)
              meta[[fld]][idx_fld[valid_fld]] <- final_cnv_df[[fld]][valid_fld]
          }
      }
      v10_log$info(sprintf(
          "[%s] cell_evidence_long 工件缺失，分层 CNV 列回退 legacy（从 CNV bundle 读取）。", sid))
  } else {
      # final_cnv_df 与 evidence_long 都缺失：分层列全降级 missing，
      # 与 Step 3 前的旧 else 分支行为一致。
      for (fld in c("InferCNV_Evidence", "SCEVAN_Status", "SCEVAN_Fallback_Reason",
                    "Expression_CNV_Evidence", "BAF_CNV_Evidence", "CNV_Evidence_Class")) {
          meta[[fld]] <- "missing"
      }
      meta$SCEVAN_Evaluable <- FALSE
  }

  numbat_cell_calls <- read_numbat_cell_calls(sample_dir)
  if (!is.null(numbat_cell_calls)) {
      idx_nb <- match(numbat_cell_calls$cell, rownames(meta))
      valid_nb <- !is.na(idx_nb)
      if ("clone_opt" %in% names(numbat_cell_calls)) {
          meta$Numbat_Clone[idx_nb[valid_nb]] <- as.character(numbat_cell_calls$clone_opt[valid_nb])
      }
      if ("p_cnv" %in% names(numbat_cell_calls)) {
          meta$Numbat_p_cnv[idx_nb[valid_nb]] <- numbat_cell_calls$p_cnv[valid_nb]
      }
      if ("compartment_opt" %in% names(numbat_cell_calls)) {
          meta$Numbat_Compartment[idx_nb[valid_nb]] <- as.character(numbat_cell_calls$compartment_opt[valid_nb])
          tumor_backfill <- valid_nb &
              !is.na(numbat_cell_calls$compartment_opt) &
              numbat_cell_calls$compartment_opt == "tumor" &
              meta$CNV_Verify_Status[idx_nb] == "Not_Evaluated"
          if (any(tumor_backfill, na.rm = TRUE)) {
              fill_idx <- idx_nb[tumor_backfill]
              meta$CNV_Verify_Status[fill_idx] <- "Verified_Tumor"
              meta$CNV_Verify_Source[fill_idx] <- "Numbat_clone_post_backfill"
              meta$CNV_Verify_Override[fill_idx] <- FALSE
              meta$CNV_Verify_Override_Reason[fill_idx] <- "Numbat_Tumor_Backfill"
              v10_log$info(sprintf(
                  "Numbat per-cell backfill: %d tumor-compartment cells not present in R/06 suspect bundle were retained as Verified_Tumor for unresolved-lineage reporting.",
                  length(fill_idx)))
          }
      }
  }

  layer_data <- GetAssayData(sobj, assay = "RNA", layer = "data")

  list(sobj = sobj, meta = meta, layer_data = layer_data, vals = vals)
}
