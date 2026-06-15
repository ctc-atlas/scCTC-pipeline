# =============================================================================
# R/report/pseudobulk.R — Pseudobulk Diagnostic Review helpers（Page 7c）
# =============================================================================
# Step 4 机械拆分自 R/08_clinical_report.R（§9 Step 4 / §3.3）。
# 整体平移，函数体一字未改 —— 逐字节回归由 tests/golden/ 网保证。
# 含：build_pseudobulk_review_groups / compute_pseudobulk_counts /
#     build_pseudobulk_signature_sets / score_pseudobulk_signatures /
#     plot_pseudobulk_diagnostic_page
# =============================================================================

build_pseudobulk_review_groups <- function(meta) {
  fs  <- meta$Final_Subtype %||% character(nrow(meta))
  cls <- meta$Class          %||% character(nrow(meta))
  bcs <- function(mask) rownames(meta)[which(!is.na(mask) & mask)]

  candidate_groups <- list(
    CTC_Family = bcs(fs %in% c(
      "CTC (Circulating Tumor Cell)", "CTC-Cloaked (Platelet-Armored CTC)",
      "CTM (Circulating Tumor Microemboli)", "mCTC (Mesenchymal CTC)",
      "LP-CTC (Lineage-Plasticity)")),
    Classic_CTC = bcs(fs %in% c(
      "CTC (Circulating Tumor Cell)", "CTC-Cloaked (Platelet-Armored CTC)")),
    Plastic_CTC = bcs(fs %in% c(
      "CTM (Circulating Tumor Microemboli)", "mCTC (Mesenchymal CTC)",
      "LP-CTC (Lineage-Plasticity)")),
    CHC_TIC_CAML = bcs(fs %in% c(
      "CHC (Circulating Hybrid Cell)", "TIC (Tumor-Immune Cluster)",
      "CAML (Phagocytic Macrophage)")),
    Tumor_Unresolved_CNV =
      bcs(fs == "Tumor-like Unresolved (CNV+)"),
    Tumor_Unresolved_Immune_Imprinted =
      bcs(fs == "Tumor-like Unresolved (CNV+, Immune-Imprinted)"),
    Tumor_Unresolved_Leukocyte_Lineage =
      bcs(fs == "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)"),
    Tumor_Unresolved_QC_Limited =
      bcs(fs == "Tumor-like Unresolved (CNV+, Lineage/QC-Limited)"),
    Immature_Neu_CNV_Suspect = {
      if ("Is_Immature_Neu_Bool" %in% colnames(meta) &&
          "Z_Aneu_For_Unresolved_Bool" %in% colnames(meta)) {
        bcs(!is.na(meta$Is_Immature_Neu_Bool) & meta$Is_Immature_Neu_Bool &
            !is.na(meta$Z_Aneu_For_Unresolved_Bool) & meta$Z_Aneu_For_Unresolved_Bool)
      } else {
        character(0)
      }
    },
    MDSC = bcs(fs %in% c(
      "PMN-MDSC (Polymorphonuclear Suppressor)",
      "M-MDSC (Monocytic Suppressor)")),
    CEC_TEC = bcs(fs %in% c(
      "CEC (Circulating Endothelial Cell)",
      "TEC (Tumor-derived Endothelial Cell)")),
    CAF_CF = bcs(fs %in% c(
      "CAF (Cancer Associated Fibroblast)",
      "CF (Circulating Fibrocyte)"))
  )

  healthy_ref_groups <- list(
    Healthy_Ref_T    = bcs(grepl("^Ref_T_Cell",                   cls)),
    Healthy_Ref_B    = bcs(grepl("^Ref_B_Cell",                   cls)),
    Healthy_Ref_NK   = bcs(grepl("^Ref_NK_Cell",                  cls)),
    Healthy_Ref_Mono = bcs(grepl("^Ref_Monocyte",                 cls)),
    Healthy_Ref_Neu_Resting  = bcs(grepl("^Ref_Neutrophil_Resting",       cls)),
    Healthy_Ref_Neu_DLD      = bcs(grepl("^Ref_Neutrophil_DLD_Activated",  cls)),
    Healthy_Ref_Neu_Immature = bcs(grepl("^Ref_Neutrophil_Immature",       cls))
  )

  # Pool neutrophil subgroups if all three are empty
  if (all(vapply(healthy_ref_groups[c("Healthy_Ref_Neu_Resting",
                                       "Healthy_Ref_Neu_DLD",
                                       "Healthy_Ref_Neu_Immature")],
                 length, integer(1)) == 0)) {
    healthy_ref_groups$Healthy_Ref_Neutrophil <- bcs(grepl("^Ref_Neutrophil", cls))
  }

  keep <- function(lst) Filter(function(x) length(x) > 0, lst)
  list(candidate = keep(candidate_groups), reference = keep(healthy_ref_groups))
}

compute_pseudobulk_counts <- function(sobj, groups_flat, extra_counts = NULL) {
  using_counts <- TRUE
  fallback_note <- NULL

  counts_mat <- tryCatch(
    GetAssayData(sobj, assay = "RNA", layer = "counts"),
    error = function(e) NULL
  )
  if (is.null(counts_mat) || !any(counts_mat > 0, na.rm = TRUE)) {
    counts_mat <- tryCatch(
      expm1(GetAssayData(sobj, assay = "RNA", layer = "data")),
      error = function(e) NULL
    )
    using_counts  <- FALSE
    fallback_note <- "counts layer unavailable; using expm1(log-normalized) for pseudobulk"
  }
  if (is.null(counts_mat)) return(NULL)

  sobj_bcs    <- rownames(sobj@meta.data)
  sample_bcs  <- colnames(counts_mat)
  all_genes   <- rownames(counts_mat)

  # Pooled ref barcodes live in extra_counts, NOT in the sample Seurat object.
  # Compute pseudobulk per-group: sample groups use the full sample gene set;
  # pooled ref groups use common genes and are zero-padded to full gene set so
  # that candidate signature coverage is not penalised by WBC gene filtering.
  pooled_bcs <- if (!is.null(extra_counts)) colnames(extra_counts) else character(0)
  common_genes <- if (!is.null(extra_counts))
                    intersect(all_genes, rownames(extra_counts))
                  else character(0)

  pb_list <- lapply(groups_flat, function(bcs) {
    sample_bc_use <- intersect(bcs, sample_bcs)
    pooled_bc_use <- intersect(bcs, pooled_bcs)

    if (length(sample_bc_use) > 0) {
      sub <- counts_mat[, sample_bc_use, drop = FALSE]
      if (ncol(sub) == 1) as.numeric(sub) else rowSums(sub)
    } else if (length(pooled_bc_use) > 0 && !is.null(extra_counts)) {
      # Aggregate pooled ref cells on common genes, then zero-pad to full gene set
      sub <- extra_counts[common_genes, pooled_bc_use, drop = FALSE]
      agg <- if (ncol(sub) == 1) as.numeric(sub) else rowSums(sub)
      vec <- numeric(length(all_genes))
      names(vec) <- all_genes
      vec[common_genes] <- agg
      vec
    } else {
      NULL
    }
  })
  valid <- !vapply(pb_list, is.null, logical(1))
  if (!any(valid)) return(NULL)

  pb_counts <- do.call(cbind, pb_list[valid])
  rownames(pb_counts) <- all_genes
  colnames(pb_counts) <- names(groups_flat)[valid]

  qc <- do.call(rbind, lapply(names(groups_flat)[valid], function(gn) {
    bcs          <- groups_flat[[gn]]
    bc_use_meta  <- intersect(bcs, sobj_bcs)
    n_c          <- length(intersect(bcs, c(sample_bcs, pooled_bcs)))
    md           <- sobj@meta.data[bc_use_meta, , drop = FALSE]
    data.frame(
      group     = gn,
      n_cells   = n_c,
      total_UMI = sum(pb_counts[, gn]),
      median_nCount = if ("nCount_RNA" %in% colnames(md) && nrow(md) > 0)
                        median(md$nCount_RNA, na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))

  list(pb_counts = pb_counts, qc = qc,
       using_counts = using_counts, fallback_note = fallback_note,
       pooled_ref_genes = if (!is.null(extra_counts)) rownames(extra_counts) else character(0))
}

build_pseudobulk_signature_sets <- function(config) {
  sets <- list()

  identity_keys <- c("Epithelial","Stromal_CAF","Myeloid","Lymphoid","Neutrophil",
                     "Immature_Neu","Hema_Imprint","Endothelial","Platelet",
                     "Erythroid","Artifact","SCLC_P","CAF_Imprint")
  for (k in identity_keys) {
    genes <- config$identity_axes[[k]]
    if (length(genes) > 0) sets[[paste0("Identity_", k)]] <- unlist(genes)
  }

  # SCLC phenotype axes — same source as 07_run_aucell.R
  sets$SCLC_A <- c("FOXA2","NKX2-1","PROX1","SEZ6","ISL1","RET","CALCA",
                   "GRP","SCG2","CHGA","CHGB","SYP","NCAM1","DDC")
  sets$SCLC_N <- c("NHLH1","SEMA6A","NTNG2","CHRNA3","LSAMP","NTRK2","MYC",
                   "NEUROD1","HES6","INSM1")
  sets$SCLC_P <- c("POU2F3","AVIL","CHAT","SOX9","ASCL2","POU2AF2","DCLK1","TRPM5")
  sets$SCLC_Y <- c("YAP1","WWTR1","CTGF","CYR61","CAV1","REST","ITGAV","AXL")

  # Hallmarks: high-value subset for PDF; full set written to CSV
  hallmark_keys <- c("emt","proliferation","hypoxia","angiogenesis",
                     "inflammation","immune_evasion","stemness","invasion")
  for (k in hallmark_keys) {
    genes <- config$cancer_hallmarks[[k]]
    if (length(genes) > 0) sets[[paste0("Hallmark_", k)]] <- unlist(genes)
  }

  sets$ArtifactRisk_Myeloid_Granule_Burst <-
    c("ELANE","PRTN3","AZU1","MPO","CAMP","DEFA1","DEFA3","DEFA4","LCN2")
  sets$ArtifactRisk_Inflammatory_S100 <-
    c("S100A8","S100A9","LYZ","LST1","CXCL8","IL1B")

  sets
}

score_pseudobulk_signatures <- function(pb_logcpm, sig_sets, ref_names,
                                         pooled_ref_genes = NULL) {
  groups       <- colnames(pb_logcpm)
  sig_names    <- names(sig_sets)
  genes_in_mat <- rownames(pb_logcpm)

  ref_in_mat  <- intersect(ref_names, groups)
  cand_in_mat <- setdiff(groups, ref_in_mat)

  # Candidates score on full sample gene space so tissue-specific signatures
  # (e.g. Identity_Epithelial) are not suppressed by the WBC-limited pooled ref.
  # Refs score on pooled ref gene space so their × marks are consistent across
  # samples (the pooled ref is the intersection of all 68 samples' gene sets).
  ref_genes <- if (!is.null(pooled_ref_genes) && length(pooled_ref_genes) > 0)
                 intersect(genes_in_mat, pooled_ref_genes)
               else
                 genes_in_mat

  raw_scores <- matrix(NA_real_, nrow = length(groups), ncol = length(sig_names),
                       dimnames = list(groups, sig_names))
  coverage   <- matrix(NA_real_, nrow = length(groups), ncol = length(sig_names),
                       dimnames = list(groups, sig_names))

  for (sn in sig_names) {
    if (length(cand_in_mat) > 0) {
      present_c <- intersect(sig_sets[[sn]], genes_in_mat)
      cov_c     <- length(present_c) / max(length(sig_sets[[sn]]), 1)
      coverage[cand_in_mat, sn] <- cov_c
      if (length(present_c) >= 2 && cov_c >= 0.25) {
        sub <- pb_logcpm[present_c, cand_in_mat, drop = FALSE]
        raw_scores[cand_in_mat, sn] <- colMeans(sub, na.rm = TRUE)
      }
    }
    if (length(ref_in_mat) > 0) {
      present_r <- intersect(sig_sets[[sn]], ref_genes)
      cov_r     <- length(present_r) / max(length(sig_sets[[sn]]), 1)
      coverage[ref_in_mat, sn] <- cov_r
      if (length(present_r) >= 2 && cov_r >= 0.25) {
        sub <- pb_logcpm[present_r, ref_in_mat, drop = FALSE]
        raw_scores[ref_in_mat, sn] <- colMeans(sub, na.rm = TRUE)
      }
    }
  }

  centered <- raw_scores
  if (length(ref_in_mat) >= 2) {
    bg_mads_valid <- numeric(0)
    for (sn in sig_names) {
      ref_vals <- raw_scores[ref_in_mat, sn]
      ref_vals <- ref_vals[!is.na(ref_vals)]
      if (length(ref_vals) < 2) next
      bg_med <- median(ref_vals)
      bg_mad <- max(mad(ref_vals, constant = 1.4826), 0.05)
      bg_mads_valid <- c(bg_mads_valid, bg_mad)
      centered[, sn] <- (raw_scores[, sn] - bg_med) / bg_mad
    }
    # Fallback for signatures where refs can't score (pooled ref limited gene
    # coverage): center candidates using median noise from signatures where refs
    # do have valid scores. WBC baseline ≈ 0 is assumed (biologically correct:
    # WBCs don't express tissue-specific genes such as epithelial markers).
    if (length(cand_in_mat) > 0 && length(bg_mads_valid) > 0) {
      global_noise <- median(bg_mads_valid)
      for (sn in sig_names) {
        if (all(is.na(raw_scores[ref_in_mat, sn])) &&
            any(!is.na(raw_scores[cand_in_mat, sn]))) {
          centered[cand_in_mat, sn] <- raw_scores[cand_in_mat, sn] / global_noise
        }
      }
    }
  } else {
    centered[] <- NA_real_
  }

  list(raw = raw_scores, centered = centered, coverage = coverage)
}

.pb7c_abbr <- c(
  "CTC_Family"                          = "CTC Family",
  "Classic_CTC"                         = "Classic CTC",
  "Plastic_CTC"                         = "Plastic CTC",
  "CHC_TIC_CAML"                        = "CHC/TIC/CAML",
  "Tumor_Unresolved_CNV"                = "Unresolved CNV+",
  "Tumor_Unresolved_Immune_Imprinted"   = "Unresolved Immune",
  "Tumor_Unresolved_Leukocyte_Lineage"  = "Unresolved Leuko",
  "Tumor_Unresolved_QC_Limited"         = "Unresolved QC",
  "Immature_Neu_CNV_Suspect"            = "Imm.Neu CNV?",
  "MDSC"                                = "MDSC",
  "CEC_TEC"                             = "CEC/TEC",
  "CAF_CF"                              = "CAF/CF",
  "Healthy_Ref_T"                       = "Ref: T cell",
  "Healthy_Ref_B"                       = "Ref: B cell",
  "Healthy_Ref_NK"                      = "Ref: NK",
  "Healthy_Ref_Mono"                    = "Ref: Monocyte",
  "Healthy_Ref_Neu_Resting"             = "Ref: Neu(rest)",
  "Healthy_Ref_Neu_DLD"                 = "Ref: Neu(DLD)",
  "Healthy_Ref_Neu_Immature"            = "Ref: Neu(imm)",
  "Healthy_Ref_Neutrophil"              = "Ref: Neutrophil",
  # pooled WBC ref group names (Ref_* format from 10_build_pooled_wbc_ref.R)
  "Ref_T_Cell"                          = "Ref: T cell",
  "Ref_B_Cell"                          = "Ref: B cell",
  "Ref_NK_Cell"                         = "Ref: NK",
  "Ref_Monocyte"                        = "Ref: Monocyte",
  "Ref_Neutrophil"                      = "Ref: Neutrophil",
  "Ref_Neutrophil_DLD_Activated"        = "Ref: Neu(DLD)",
  "Ref_Neutrophil_Immature"             = "Ref: Neu(imm)",
  "Ref_Neutrophil_Resting"              = "Ref: Neu(rest)"
)

plot_pseudobulk_diagnostic_page <- function(scores, group_summary,
                                             candidate_names, ref_names,
                                             sig_col_groups, sid,
                                             using_pooled_ref = FALSE) {
  centered <- scores$centered
  if (is.null(centered) || nrow(centered) == 0) return(NULL)

  heat_mat <- pmin(pmax(centered, -3), 3)

  row_order <- c(intersect(candidate_names, rownames(heat_mat)),
                 intersect(ref_names,       rownames(heat_mat)))
  col_order <- intersect(names(sig_col_groups), colnames(heat_mat))
  heat_mat  <- heat_mat[row_order, col_order, drop = FALSE]

  abbr_label <- function(x) unname(ifelse(is.na(.pb7c_abbr[x]), x, .pb7c_abbr[x]))
  fmt_umi <- function(x) {
    ifelse(is.na(x), "—",
           ifelse(x >= 1e6, sprintf("%.1fM", x / 1e6),
                  ifelse(x >= 1e3, sprintf("%.0fk", x / 1e3), as.character(x))))
  }

  gs_lookup <- group_summary[group_summary$group %in% row_order, , drop = FALSE]
  gs_lookup <- gs_lookup[match(row_order, gs_lookup$group), , drop = FALSE]
  n_lookup <- setNames(gs_lookup$n_cells, gs_lookup$group)
  group_label_map <- setNames(
    sprintf("%s  (n=%s)", abbr_label(row_order),
            ifelse(is.na(n_lookup[row_order]), "?", n_lookup[row_order])),
    row_order
  )

  df_heat <- reshape2::melt(heat_mat, varnames = c("Group", "Signature"), value.name = "Score")
  df_heat$Group     <- factor(df_heat$Group,     levels = rev(row_order))
  df_heat$Signature <- factor(df_heat$Signature, levels = col_order)
  df_heat$ColGroup  <- factor(sig_col_groups[as.character(df_heat$Signature)],
                               levels = unique(sig_col_groups))
  df_heat$Block     <- factor(ifelse(as.character(df_heat$Group) %in% candidate_names,
                                     "Candidate groups", "Healthy WBC references"),
                              levels = c("Candidate groups", "Healthy WBC references"))
  df_heat$Group_Label <- factor(group_label_map[as.character(df_heat$Group)],
                                levels = rev(group_label_map[row_order]))

  na_mask <- is.na(scores$centered[row_order, col_order, drop = FALSE])
  df_na   <- reshape2::melt(na_mask, varnames = c("Group","Signature"), value.name = "IsNA")
  df_na   <- df_na[df_na$IsNA, , drop = FALSE]
  df_na$Group     <- factor(df_na$Group,     levels = rev(row_order))
  df_na$Signature <- factor(df_na$Signature, levels = col_order)
  df_na$Block     <- factor(ifelse(as.character(df_na$Group) %in% candidate_names,
                                   "Candidate groups", "Healthy WBC references"),
                            levels = levels(df_heat$Block))
  df_na$Group_Label <- factor(group_label_map[as.character(df_na$Group)],
                               levels = levels(df_heat$Group_Label))
  df_na$ColGroup <- factor(sig_col_groups[as.character(df_na$Signature)],
                            levels = levels(df_heat$ColGroup))

  sig_labels <- c(
    Identity_Epithelial = "Epi", Identity_Stromal_CAF = "CAF",
    Identity_Myeloid = "Myeloid", Identity_Lymphoid = "Lymph",
    Identity_Neutrophil = "Neu", Identity_Immature_Neu = "ImmNeu",
    Identity_Hema_Imprint = "Hema", Identity_Endothelial = "Endo",
    Identity_Platelet = "Platelet", Identity_Erythroid = "Ery",
    Identity_Artifact = "Artifact", Identity_SCLC_P = "SCLC-Pid",
    Identity_CAF_Imprint = "CAFimp", SCLC_A = "SCLC-A",
    SCLC_N = "SCLC-N", SCLC_P = "SCLC-P", SCLC_Y = "SCLC-Y",
    Hallmark_emt = "EMT", Hallmark_proliferation = "Prolif.",
    Hallmark_hypoxia = "Hypoxia", Hallmark_angiogenesis = "Angio.",
    Hallmark_inflammation = "Inflam.", Hallmark_immune_evasion = "ImmEv",
    Hallmark_stemness = "Stemness", Hallmark_invasion = "Invasion",
    ArtifactRisk_Myeloid_Granule_Burst = "Granule",
    ArtifactRisk_Inflammatory_S100 = "S100"
  )
  sig_labels <- setNames(ifelse(is.na(sig_labels[col_order]),
                                gsub("^(Identity_|SCLC_|Hallmark_|ArtifactRisk_)", "", col_order),
                                sig_labels[col_order]),
                         col_order)

  df_cand <- droplevels(df_heat[as.character(df_heat$Block) == "Candidate groups",      , drop = FALSE])
  df_ref  <- droplevels(df_heat[as.character(df_heat$Block) == "Healthy WBC references", , drop = FALSE])
  df_label <- df_cand[!is.na(df_cand$Score) & abs(df_cand$Score) >= 2.5, , drop = FALSE]
  df_label$Score_Label <- sprintf("%.1f", pmax(pmin(df_label$Score, 3), -3))
  df_na_c <- droplevels(df_na[as.character(df_na$Block) == "Candidate groups",      , drop = FALSE])
  df_na_r <- droplevels(df_na[as.character(df_na$Block) == "Healthy WBC references", , drop = FALSE])

  fill_scale <- scale_fill_gradient2(
    low = "#2C7BB6", mid = "white", high = "#D7191C",
    midpoint = 0, limits = c(-3, 3), oob = scales::squish,
    breaks = c(-3, -1.5, 0, 1.5, 3), na.value = "grey88",
    name = "WBC-centered\nz-score"
  )
  base_tile_theme <- list(
    theme_minimal(base_family = "notosans"),
    theme(
      axis.text.y        = element_text(size = 8.2, face = "bold"),
      axis.title         = element_blank(),
      strip.text.x       = element_text(size = 8.5, face = "bold",
                                        margin = margin(2, 2, 2, 2)),
      strip.background.x = element_rect(fill = "grey94", color = "grey80", linewidth = 0.3),
      strip.text.y       = element_blank(),
      strip.background.y = element_blank(),
      panel.grid         = element_blank(),
      panel.spacing.x    = unit(0.05, "lines"),
      panel.spacing.y    = unit(0.25, "lines")
    )
  )

  n_cand_rows <- length(unique(as.character(df_cand$Group_Label)))
  n_ref_rows  <- length(unique(as.character(df_ref$Group_Label)))
  # Single combined ggplot so all tile columns share the same x-axis positions
  # regardless of how wide the ref y-axis labels are (pooled WBC names are
  # longer than single-sample Ref_* names and used to shift columns).
  # levels = c(ref-levels, cand-levels) preserves each group's original
  # top-to-bottom ordering: ggplot y-axis places level[1] at bottom, so
  # refs fill positions 1..n_ref, candidates n_ref+1..n_ref+n_cand.
  # geom_hline at n_ref_rows + 0.5 draws the separator between the two sections.
  all_gl     <- c(levels(df_ref$Group_Label), levels(df_cand$Group_Label))
  reorder_gl <- function(x) factor(as.character(x), levels = all_gl)
  df_all      <- rbind(df_cand, df_ref)
  df_all$Group_Label   <- reorder_gl(df_all$Group_Label)
  df_label$Group_Label <- reorder_gl(df_label$Group_Label)
  df_na_all   <- rbind(df_na_c, df_na_r)
  if (nrow(df_na_all) > 0)
    df_na_all$Group_Label <- reorder_gl(df_na_all$Group_Label)

  p_heat <- ggplot(df_all, aes(x = Signature, y = Group_Label, fill = Score)) +
    geom_tile(color = "grey96", linewidth = 0.25) +
    {if (nrow(df_label) > 0)
      geom_text(data = df_label, aes(label = Score_Label),
                size = 2.2, family = "notosans", color = "grey10",
                inherit.aes = TRUE)
    else NULL} +
    fill_scale +
    scale_x_discrete(labels = sig_labels, position = "top") +
    facet_grid(. ~ ColGroup, scales = "free_x", space = "free_x") +
    {if (nrow(df_na_all) > 0)
      geom_point(data = df_na_all, aes(x = Signature, y = Group_Label),
                 shape = 4, size = 1.8, stroke = 0.5, color = "grey50",
                 inherit.aes = FALSE)
    else NULL} +
    geom_hline(yintercept = n_ref_rows + 0.5, color = "grey50", linewidth = 0.5) +
    base_tile_theme +
    theme(
      axis.text.x     = element_text(angle = 90, hjust = 0, vjust = 0.5,
                                     size = 6.4, margin = margin(b = 4)),
      legend.position = "right",
      legend.title    = element_text(size = 8),
      legend.text     = element_text(size = 7),
      plot.margin     = margin(t = 8, r = 4, b = 2, l = 4)
    )

  gs_show <- group_summary[group_summary$group %in% row_order, , drop = FALSE]
  gs_show <- gs_show[match(row_order, gs_show$group), , drop = FALSE]
  gs_show <- gs_show[!is.na(gs_show$group), , drop = FALSE]

  if (nrow(gs_show) > 0) {
    tbl_df <- data.frame(
      Group          = abbr_label(gs_show$group),
      Role           = ifelse(gs_show$group %in% candidate_names, "Candidate", "WBC ref"),
      N              = gs_show$n_cells,
      UMI            = fmt_umi(gs_show$total_UMI),
      `CNV-Z`        = ifelse(is.na(gs_show$median_cnv_z), "—",
                              as.character(round(gs_show$median_cnv_z, 2))),
      `Top CNV`      = ifelse(is.na(gs_show$top_cnv_class), "—",
                              gsub("_", " ", gs_show$top_cnv_class)),
      Anti           = ifelse(is.na(gs_show$mean_anti_ev), "—",
                              as.character(round(gs_show$mean_anti_ev, 2))),
      Malig          = ifelse(is.na(gs_show$mean_malig_score), "—",
                              as.character(round(gs_show$mean_malig_score, 2))),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    tt <- gridExtra::ttheme_minimal(
      core    = list(fg_params = list(fontsize = 7.2, fontfamily = "notosans"),
                     padding = unit(c(2, 2), "pt")),
      colhead = list(fg_params = list(fontsize = 7.5, fontface = "bold",
                                      fontfamily = "notosans"),
                     padding = unit(c(2, 2), "pt"))
    )
    p_tbl <- wrap_elements(gridExtra::tableGrob(tbl_df, rows = NULL, theme = tt))
  } else {
    p_tbl <- ggplot() + theme_void()
  }

  ref_source_label <- if (using_pooled_ref)
    "WBC references: pooled cross-sample WBC ref (replace mode; counts reflect pooled ref, not this sample's own WBC cells)."
  else
    "WBC references: this sample's own Ref_* healthy WBC cells."
  p_note <- ggplot() + theme_void() +
    annotate("text", x = 0, y = 0.5, hjust = 0, size = 3, color = "grey40",
             label = paste(
               "Audit-only view: pseudobulk scores do not alter final classification.",
               ref_source_label,
               "Numbers over candidate tiles mark clipped |z| >= 2.5 signals. N<5 groups require caution. × = low coverage (NA).",
               sep = "\n")) +
    xlim(0, 1) + ylim(0, 1)

  (p_heat / p_tbl / p_note) +
    plot_layout(heights = c(7.1, 2.4, 0.8)) +
    plot_annotation(
      title    = sprintf("Pseudobulk Diagnostic Review vs Healthy WBC References  [%s]", sid),
      subtitle = paste("Group-level expression portrait scored against identity axes,",
                       "SCLC phenotype, hallmark pathways, and artifact-risk signatures"),
      theme = theme(
        plot.title    = element_text(size = 13, face = "bold", family = "notosans", hjust = 0.5),
        plot.subtitle = element_text(size =  9, color = "grey40", family = "notosans", hjust = 0.5)
      )
    )
}
