# =============================================================================
# R/report/pdf/pages/page2_hallmarks.R — Biological Hallmarks & Antigen Profiles
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 L353-479 build + L595 render）。
# 函数体一字未改，逐字节回归由 tests/golden/ 网保证。
# hallmark_desc / cats_abbr 来自 R/report/pdf/shared.R。
# =============================================================================

# Page 2 alt (PDF 第 4 页): Biological Hallmarks heatmap + CAML antigen pie + target marker bars
render_page2_hallmarks <- function(meta, cls, hm, data, config, sample_cfg, sid, target_tumor) {
  list2env(cls, envir = environment())
  verified_df <- hm$verified_df
  layer_data <- data$layer_data

  p_hallmarks <- NULL
  if (!is.null(verified_df) && nrow(verified_df) > 0) {
      hm_cols <- grep("^Hallmark_", colnames(verified_df), value=TRUE)
      df_hm_melt <- if (length(hm_cols) > 0)
          reshape2::melt(verified_df, id.vars='Final_Subtype', measure.vars=hm_cols) else NULL
      # Drop unscored Hallmark cells up front. Columns are NA when a hallmark was
      # skipped (e.g. stemness with <5 genes present, every run) or when the whole
      # panel could not be scored (too few rare cells to bin — see
      # R/report/hallmarks.R). aggregate() below would otherwise abort with
      # "no rows to aggregate" once every value is NA. This pre-filter is a no-op
      # for scored panels: aggregate(FUN=mean) already na.omit's NA rows.
      if (!is.null(df_hm_melt)) df_hm_melt <- df_hm_melt[!is.na(df_hm_melt$value), ]
      if (!is.null(df_hm_melt) && nrow(df_hm_melt) > 0) {
          df_hm_melt$variable <- gsub("Hallmark_", "", df_hm_melt$variable)
          mapped_vals <- hallmark_desc[df_hm_melt$variable]
          df_hm_melt$variable <- unname(ifelse(is.na(mapped_vals), df_hm_melt$variable, mapped_vals))
          df_hm_agg <- aggregate(value ~ Final_Subtype + variable, data=df_hm_melt, FUN=mean)
          f_to_abbr <- c(
              "CTC (Circulating Tumor Cell)" = "CTC-Naked",
              "CTC-Cloaked (Platelet-Armored CTC)" = "CTC-Cloaked",
              "CTM (Circulating Tumor Microemboli)" = "CTM",
              "mCTC (Mesenchymal CTC)" = "mCTC",
              "Tumor-like Unresolved (CNV+)" = "Tumor-Unresolved",
              "Tumor-like Unresolved (CNV+, Immune-Imprinted)" = "Tumor-Unresolved",
              "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)" = "Tumor-Leuko",
              "Tumor-like Unresolved (CNV+, Lineage/QC-Limited)" = "Tumor-QC",
              "Inflammatory Monocyte / IFN+ (Non-CTC)" = "Inflam-Mono-IFN",
              "Inflammatory Monocyte / Innate+ (Non-CTC)" = "Inflam-Mono-Innate",
              "Reference-Confirmed Leukocyte (Numbat Artifact)" = "Ref-Leuko",
              "MGK (Megakaryocyte)" = "MGK",
              "CHC (Circulating Hybrid Cell)" = "CHC",
              "TIC (Tumor-Immune Cluster)" = "CHC",
              "CAML (Phagocytic Macrophage)" = "CAML",
              "CAML (Macrophage-Tumor Syncytium)" = "CAML",
              "CAF (Cancer Associated Fibroblast)" = "CAF",
              "CF (Circulating Fibrocyte)" = "CF",
              "CEC (Circulating Endothelial Cell)" = "CEC",
              "TEC (Tumor-derived Endothelial Cell)" = "TEC",
              "PLA (Platelet-Leuko Aggregate)" = "PLA",
              "M-MDSC (Monocytic Suppressor)" = "M-MDSC",
              "PMN-MDSC (Polymorphonuclear Suppressor)" = "PMN-MDSC",
              "LP-CTC (Lineage-Plasticity)" = "LP-CTC",
              "Technical Doublet (Discard)" = "Discard"
          )
          mapped_fs <- f_to_abbr[as.character(df_hm_agg$Final_Subtype)]
          df_hm_agg$Final_Subtype <- factor(mapped_fs, levels=rev(cats_abbr))
          df_hm_agg <- df_hm_agg[!is.na(df_hm_agg$Final_Subtype), ]
          p_hallmarks <- ggplot(df_hm_agg, aes(x=variable, y=Final_Subtype, fill=value)) +
              geom_tile(color="white") + scale_fill_gradient2(low="blue", mid="white", high="red", midpoint=0) +
              theme_minimal(base_family="notosans") + theme(text=element_text(size=12), axis.text.y=element_text(size=10, face="bold")) +
              labs(title="均值归一化后的恶性核心生物学\n通路激活态 (12 Hallmarks)", x="癌症通路", y="鉴别细胞亚群", fill="平均得分") +
              theme(axis.text.x = element_text(angle = 45, hjust = 1))
      }
  }

  p_aucell <- NULL
  if (sum(is_caml, na.rm=TRUE) > 0) {
      caml_bcs <- rownames(meta)[which(is_caml)]
      genes_avail <- intersect(c("EPCAM", "VIM", "CD44", "PROM1", "MKI67", "VEGFA", "KRT18", "KRT19", "PTPRC"), rownames(layer_data))
      if(length(genes_avail) > 0) {
          mat <- as.matrix(layer_data[genes_avail, caml_bcs, drop=FALSE])
          # Deterministic tie-break: inject a sample-specific seeded jitter so
          # the CAML antigen pie is reproducible across reruns/hosts while
          # preserving the intent of breaking exact-zero ties on which gene
          # "dominates" a given cell. Save/restore the global RNG state to
          # avoid leaking this seed into downstream random draws.
          caml_seed <- sum(utf8ToInt(sid)) + length(caml_bcs)
          prev_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
          zero_mask <- mat == 0
          mat[zero_mask] <- local({
              on.exit({
                  if (is.null(prev_seed)) {
                      if (exists(".Random.seed", envir = .GlobalEnv)) {
                          rm(".Random.seed", envir = .GlobalEnv)
                      }
                  } else {
                      assign(".Random.seed", prev_seed, envir = .GlobalEnv)
                  }
              }, add = TRUE)
              set.seed(caml_seed)
              runif(sum(zero_mask), 0, 0.001)
          })
          dom_genes <- rownames(mat)[apply(mat, 2, which.max)]
          uq_genes <- unique(dom_genes)
          counts <- sapply(uq_genes, function(x) sum(dom_genes == x))
          df_caml_genes <- data.frame(Gene=uq_genes, Count=counts, stringsAsFactors=FALSE)
          if(nrow(df_caml_genes) > 0) {
              p_aucell <- ggplot(df_caml_genes, aes(x="", y=Count, fill=Gene)) +
                  geom_bar(stat="identity", width=1, color="white") + coord_polar("y", start=0) +
                  theme_void(base_family="notosans", base_size=12) +
                  labs(title="巨噬吞噬体优势主导抗原", fill="突变抗原") +
                  geom_text(aes(label=paste0(Count)), position=position_stack(vjust=0.5), size=5, fontface="bold", color="grey20") +
                  theme(plot.title=element_text(hjust=0.5, face="bold", size=16, color="black"))
          }
      }
  }

  p_antigen <- NULL
  if (!is.null(target_tumor) && !is.null(config$doublet_rescue$absolute_tumor_markers[[target_tumor]])) {
      t_markers <- config$doublet_rescue$absolute_tumor_markers[[target_tumor]]
      combined_markers <- unique(c(t_markers, c("EPCAM", "CD44", "PROM1", "VIM", "MKI67", "VEGFA")))
      valid_t <- intersect(combined_markers, rownames(layer_data))
      ctc_family_mask <- is_ctc | is_lp_ctc
      if (length(valid_t) > 0 && sum(ctc_family_mask) > 0) {
          ctc_data <- as.matrix(layer_data[valid_t, ctc_family_mask, drop=FALSE])
          det_rate <- rowSums(ctc_data > 0) / sum(ctc_family_mask) * 100
          df_antigen <- data.frame(Marker=names(det_rate), DetectionRate=det_rate)
          df_antigen$Type <- ifelse(df_antigen$Marker %in% t_markers, "疾病专属标靶", "泛转移恶性驱动簇")
          p_antigen <- ggplot(df_antigen, aes(x=Marker, y=DetectionRate, fill=Type)) +
              geom_bar(stat="identity", width=0.6) +
              theme_minimal(base_family="notosans") + theme(text=element_text(size=12)) +
              labs(title=stringr::str_wrap(sprintf("靶标癌种 [%s] 决定性抗原表达检出率 (CTC)", target_tumor), width=22), y="检测阳性率 (%)", x="",
                   caption="*注: 若靶标归零，预示发生极强的耐药性表型逃逸(Phenotype Escape)或受 Dropout 影响。") +
              scale_fill_manual(values=c("疾病专属标靶"="#191970", "泛转移恶性驱动簇"="#B22222")) + ylim(0, 100) +
              theme(legend.position="bottom",
                    plot.title = element_text(size=11, face="bold", lineheight=0.95),
                    plot.caption = element_text(color="gray40", size=8),
                    axis.text.x = element_text(angle=45, hjust=1))
      }
  }

  p_page2 <- NULL
  if(!is.null(p_hallmarks) || !is.null(p_aucell) || !is.null(p_antigen)) {
      empty_plot <- ggplot() + theme_void() + labs(title="无充足样本可用数据")
      pl1 <- if(!is.null(p_hallmarks)) p_hallmarks else empty_plot
      pl2 <- if(!is.null(p_aucell)) p_aucell else empty_plot
      pl3 <- if(!is.null(p_antigen)) p_antigen else empty_plot
      p_page2 <- (pl1) / (pl2 | pl3) + plot_layout(heights = c(1.2, 1)) +
          plot_annotation(title="V14 稀有细胞生物标记物表达景观 (§4 Hallmarks)", theme=theme(plot.title=element_text(size=16, face="bold", family="notosans", hjust=0.5, color="black")))
  }

  if(!is.null(p_page2)) print(p_page2)
}
