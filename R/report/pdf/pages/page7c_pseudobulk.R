# =============================================================================
# R/report/pdf/pages/page7c_pseudobulk.R — Pseudobulk diagnostic review page
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 L1146-1295 整块平移）。
# 函数体一字未改，逐字节回归由 tests/golden/ 网保证。
# =============================================================================

# Page 7c: Pseudobulk diagnostic review against healthy WBC references
render_page7c_pseudobulk <- function(meta, sobj, config, sample_dir, sid, v10_log) {
  tryCatch({
    ts  <- format(Sys.time(), "%Y%m%d_%H%M%S")
    pg  <- build_pseudobulk_review_groups(meta)

    if (!("Is_Immature_Neu_Bool" %in% colnames(meta)))
      v10_log$warn("Page 7c: Is_Immature_Neu_Bool not in meta; Immature_Neu_CNV_Suspect group unavailable")

    # When pooled WBC ref (replace mode) is configured, substitute ref groups
    # with the pooled ref barcodes so page 7c reflects what InferCNV actually used.
    pooled_counts   <- NULL
    pooled_ref_path <- config$thresholds$infercnv$pooled_wbc_ref_path
    using_pooled_ref <- FALSE
    if (!is.null(pooled_ref_path) && nzchar(pooled_ref_path %||% "") &&
        file.exists(pooled_ref_path)) {
      annot_csv <- file.path(dirname(pooled_ref_path), "pooled_wbc_annot.csv")
      if (file.exists(annot_csv)) {
        pooled_cts <- readRDS(pooled_ref_path)
        pooled_ann <- read.csv(annot_csv, stringsAsFactors = FALSE)
        pool_groups <- split(pooled_ann$barcode, pooled_ann$group)
        pool_groups <- Filter(function(x) length(x) > 0, pool_groups)
        if (length(pool_groups) > 0) {
          pg$reference     <- pool_groups
          pooled_counts    <- pooled_cts
          using_pooled_ref <- TRUE
          v10_log$info(sprintf(
            "Page 7c: pooled WBC ref substituted for reference groups (%d groups, %d cells)",
            length(pool_groups), ncol(pooled_cts)
          ))
        }
      }
    }

    groups_flat <- c(pg$candidate, pg$reference)
    ref_names   <- names(pg$reference)

    v10_log$info(sprintf("Page 7c: candidate_groups=%d, ref_groups=%d",
                         length(pg$candidate), length(pg$reference)))

    pb_res <- compute_pseudobulk_counts(sobj, groups_flat, extra_counts = pooled_counts)

    if (!is.null(pb_res)) {
      if (!is.null(pb_res$fallback_note))
        v10_log$warn(sprintf("Page 7c: %s", pb_res$fallback_note))

      col_totals <- pmax(colSums(pb_res$pb_counts), 1)
      pb_logcpm  <- log1p(sweep(pb_res$pb_counts * 1e6, 2, col_totals, "/"))

      sig_sets <- build_pseudobulk_signature_sets(config)
      scores   <- score_pseudobulk_signatures(pb_logcpm, sig_sets, ref_names,
                    pooled_ref_genes = if (using_pooled_ref) pb_res$pooled_ref_genes else NULL)

      group_summary <- do.call(rbind, lapply(names(groups_flat), function(gn) {
        is_ref_group <- using_pooled_ref && (gn %in% ref_names)
        # Pooled ref barcodes are not in the sample's meta; use full group length
        # for n_cells and skip meta-derived CNV columns (NA for pooled refs).
        bcs_g_meta <- intersect(groups_flat[[gn]], rownames(meta))
        md         <- meta[bcs_g_meta, , drop = FALSE]
        n_c        <- if (is_ref_group) length(groups_flat[[gn]]) else length(bcs_g_meta)
        data.frame(
          group            = gn,
          n_cells          = n_c,
          total_UMI        = pb_res$qc$total_UMI[match(gn, pb_res$qc$group)],
          median_cnv_z     = if (!is_ref_group && "CNV_Z_Score" %in% colnames(md))
                               median(md$CNV_Z_Score, na.rm = TRUE) else NA_real_,
          top_cnv_class    = if (!is_ref_group && "CNV_Evidence_Class" %in% colnames(md) && nrow(md) > 0) {
                               tbl <- sort(table(md$CNV_Evidence_Class), decreasing = TRUE)
                               names(tbl)[1]
                             } else NA_character_,
          mean_anti_ev     = if (!is_ref_group && "Anti_Evidence_Score" %in% colnames(md))
                               mean(md$Anti_Evidence_Score, na.rm = TRUE) else NA_real_,
          mean_malig_score = if (!is_ref_group && "Cell_Level_Malignancy_Score" %in% colnames(md))
                               mean(md$Cell_Level_Malignancy_Score, na.rm = TRUE) else NA_real_,
          stringsAsFactors = FALSE
        )
      }))

      low_cov <- colnames(scores$coverage)[
        apply(scores$coverage, 2, function(x) all(x < 0.25 | is.na(x)))
      ]
      if (length(low_cov) > 0)
        v10_log$info(sprintf("Page 7c: low-coverage sigs (all groups NA): %s",
                             paste(low_cov, collapse = ",")))

      sig_col_groups <- c(
        setNames(rep("Identity",      length(grep("^Identity_",    names(sig_sets)))),
                 grep("^Identity_",    names(sig_sets), value = TRUE)),
        setNames(rep("SCLC",          length(grep("^SCLC_",        names(sig_sets)))),
                 grep("^SCLC_",        names(sig_sets), value = TRUE)),
        setNames(rep("Hallmarks",     length(grep("^Hallmark_",    names(sig_sets)))),
                 grep("^Hallmark_",    names(sig_sets), value = TRUE)),
        setNames(rep("Artifact Risk", length(grep("^ArtifactRisk_",names(sig_sets)))),
                 grep("^ArtifactRisk_",names(sig_sets), value = TRUE))
      )
      sig_col_groups <- sig_col_groups[
        names(sig_col_groups) %in% colnames(scores$centered)
      ]

      rdir <- file.path(sample_dir, "reports")
      if (!dir.exists(rdir)) dir.create(rdir, recursive = TRUE)

      scores_long <- data.frame(
        group           = rep(rownames(scores$raw),   times = ncol(scores$raw)),
        signature       = rep(colnames(scores$raw),   each  = nrow(scores$raw)),
        raw_logcpm_mean = as.vector(scores$raw),
        wbc_centered_z  = as.vector(scores$centered),
        coverage        = as.vector(scores$coverage)
      )
      write.csv(scores_long,
                file.path(rdir, sprintf("%s_pseudobulk_diagnostic_scores_%s.csv",  sid, ts)),
                row.names = FALSE)

      groups_out <- merge(group_summary,
        data.frame(group = names(groups_flat),
                   is_reference = names(groups_flat) %in% ref_names,
                   stringsAsFactors = FALSE),
        by = "group", all.x = TRUE)
      write.csv(groups_out,
                file.path(rdir, sprintf("%s_pseudobulk_diagnostic_groups_%s.csv", sid, ts)),
                row.names = FALSE)

      if (length(pg$candidate) >= 1 && length(pg$reference) >= 2) {
        p_page7c <- plot_pseudobulk_diagnostic_page(
          scores, group_summary,
          names(pg$candidate), ref_names,
          sig_col_groups, sid,
          using_pooled_ref = using_pooled_ref
        )
        if (!is.null(p_page7c)) print(p_page7c)
      } else {
        print(ggplot() + theme_void() +
          annotate("text", x = 0.5, y = 0.5, size = 7, color = "grey50",
                   fontface = "italic",
                   label = sprintf(
                     "Page 7c skipped: %d candidate group(s), %d reference group(s)\n(requires ≥1 candidate and ≥2 healthy WBC reference groups)",
                     length(pg$candidate), length(pg$reference))) +
          labs(title = "Pseudobulk Diagnostic Review (skipped)") +
          theme(plot.title = element_text(size = 12, face = "bold",
                                          family = "notosans", hjust = 0.5)))
      }
    }
  }, error = function(e) {
    v10_log$warn(sprintf("Page 7c pseudobulk diagnostic review error: %s", conditionMessage(e)))
    print(ggplot() + theme_void() +
      annotate("text", x = 0.5, y = 0.5, size = 7, color = "grey50", fontface = "italic",
               label = sprintf("Page 7c error:\n%s", conditionMessage(e))) +
      labs(title = "Pseudobulk Diagnostic Review (error)") +
      theme(plot.title = element_text(size = 12, face = "bold",
                                      family = "notosans", hjust = 0.5)))
  })
}
