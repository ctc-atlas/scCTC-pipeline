# =============================================================================
# R/report/pdf/pages/page3_4_phenotype.R — CTC Credentialing Dossier + Phenotype
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 L519-680 build + L801-802 render）。
# 函数体一字未改，逐字节回归由 tests/golden/ 网保证。
# - p_page3 = CTC CNV Landscape（legacy 已 FALSE && 禁用，保持代码以防回滚）
# - p_page4 = Deep Phenotype Profiling（Z-Score violin + Hallmark activation %）
# =============================================================================

# Pages 3-4: CTC Credentialing Dossier
render_page3_4_phenotype <- function(meta, cls, hm, sample_dir) {
  list2env(cls, envir = environment())
  verified_df <- hm$verified_df
  # hallmark_desc 来自 R/report/pdf/shared.R (顶层常量，build.R source 加载)

  get_meta_val <- function(col) {
      if (col %in% colnames(meta)) return(meta[[col]])
      rep(0, nrow(meta))
  }

  epi_score <- get_meta_val("Identity_Epithelial")
  leuko_score <- pmax(get_meta_val("Identity_Myeloid"), get_meta_val("Identity_Lymphoid"), get_meta_val("Identity_Neutrophil"), get_meta_val("Identity_Endothelial"))
  df_facs <- data.frame(Epi=epi_score, Leuko=leuko_score, IsTarget=(!is.na(is_ctc) & is_ctc) | (!is.na(is_chc) & is_chc))
  p_facs <- ggplot(df_facs, aes(x=Leuko, y=Epi)) +
      geom_point(data=subset(df_facs, !IsTarget), color="grey80", size=1, alpha=0.5) +
      geom_point(data=subset(df_facs, IsTarget), color="red3", size=3) +
      theme_minimal(base_family="notosans") + theme(text=element_text(size=12)) +
      labs(title="纯正组织排异散点极化图\n(FACS-Like Scatter)", x="泛造血 / 内皮细胞核心受体群均值\n(CD45+ / CD31+)", y="泛外胚层实体瘤/角蛋白核心群体均值\n(EpCAM+ / KRT+)")

  p_emt <- NULL
  if (!is.null(verified_df) && "Hallmark_emt" %in% colnames(verified_df) && "Hallmark_apoptosis" %in% colnames(verified_df)) {
      rare_list <- rownames(meta)[which(is_ctc | is_chc | is_lp_ctc)]
      df_emt <- verified_df[rownames(verified_df) %in% rare_list, , drop=FALSE]
      if (nrow(df_emt) > 0) {
          p_emt <- ggplot(df_emt, aes(x=Hallmark_emt, y=Hallmark_apoptosis)) +
              geom_point(color="red3", size=3) + geom_smooth(method="lm", se=FALSE, color="black", linetype="dashed", formula = y ~ x) +
              theme_minimal(base_family="notosans") + theme(text=element_text(size=12)) +
              labs(title="干性转移潜力与死亡反抗\n特征分布", x="上皮间质转化得分\n(EMT Score)", y="细胞应激凋亡得分\n(Apoptosis Score)")
      }
  }

  p_cnv <- NULL
  icnv_path <- file.path(sample_dir, "infercnv", "run.final.infercnv_obj")
  infercnv_cache <- new.env(parent = emptyenv())
  load_infercnv_expr <- function() {
      if (is.null(infercnv_cache$expr) && file.exists(icnv_path)) {
          infercnv_cache$expr <- readRDS(icnv_path)@expr.data
      }
      infercnv_cache$expr
  }
  if (FALSE && file.exists(icnv_path) && sum(is_ctc | is_chc | is_lp_ctc) > 0) {
      suppressWarnings({
          expr <- load_infercnv_expr()
          ctc_barcodes <- intersect(rownames(meta)[which(is_ctc | is_chc | is_lp_ctc)], colnames(expr))
          ref_barcodes <- intersect(rownames(meta)[which(grepl("^Ref_", meta$Class))], colnames(expr))
          if (length(ref_barcodes) > 50) { set.seed(42); ref_barcodes <- sample(ref_barcodes, 50) }
          if (length(ctc_barcodes) > 0) {
              mat <- expr[, c(ctc_barcodes, ref_barcodes), drop=FALSE]
              mat[mat < 0.8] <- 0.8; mat[mat > 1.2] <- 1.2
              idx_genes <- unique(round(seq(1, nrow(mat), length.out=800)))
              mat_sub <- mat[idx_genes, , drop=FALSE]
              df_cnv_melt <- reshape2::melt(as.matrix(mat_sub))
              colnames(df_cnv_melt) <- c("Gene", "Cell", "LogRatio")
              lvl_3 <- c(sprintf("%s / %s", dict_vocab$ctc, dict_vocab$chc), sprintf("%s", dict_vocab$wbc))
              df_cnv_melt$Group <- factor(ifelse(df_cnv_melt$Cell %in% ctc_barcodes, lvl_3[1], lvl_3[2]), levels=lvl_3)
              for(g in lvl_3) {
                  n_cells <- length(unique(df_cnv_melt$Cell[df_cnv_melt$Group == g]))
                  if(n_cells > 0 && n_cells < 8) {
                      pad_gene <- unique(df_cnv_melt$Gene)
                      pad_df <- data.frame(Gene = rep(pad_gene, times = 8 - n_cells), Cell = rep(paste0("Pad_", g, "_", 1:(8 - n_cells)), each = length(pad_gene)), LogRatio = 1.0, Group = g)
                      df_cnv_melt <- rbind(df_cnv_melt, pad_df)
                  }
              }
              df_cnv_melt$Group <- factor(df_cnv_melt$Group, levels=lvl_3)
              df_cnv_melt$Gene <- factor(df_cnv_melt$Gene, levels=rownames(mat_sub))
              p_cnv <- ggplot(df_cnv_melt, aes(x=Gene, y=Cell, fill=LogRatio)) +
                  geom_raster() + scale_fill_gradient2(low="darkblue", mid="white", high="darkred", midpoint=1) +
                  facet_grid(Group ~ ., scales="free_y", space="free_y") +
                  theme_classic(base_family="notosans") +
                  theme(strip.text.y = element_text(angle=0, face="bold", hjust=0, size=11), legend.position="bottom",
                      axis.text.x=element_blank(), axis.text.y=element_blank(), axis.ticks=element_blank(),
                      plot.margin = margin(t=30, r=120, b=30, l=120, unit="pt")) +
                  labs(title="靶向克隆全基因组连续变异宽带矩阵\n(Subsampled Focal CNV Landscape)", fill="Relative CNV (vs 1.0)")
          }
      })
  }

  p_hm_depth <- NULL
  if (!is.null(verified_df)) {
      hm_cols <- grep("Hallmark_", colnames(verified_df), value=TRUE)
      if (length(hm_cols) > 0) {
          rare_list <- rownames(meta)[which(is_ctc | is_chc | is_lp_ctc)]
          df_rare_hm <- verified_df[rownames(verified_df) %in% rare_list, hm_cols, drop=FALSE]
          if (nrow(df_rare_hm) > 0) {
              pos_rate <- colSums(df_rare_hm > 0) / nrow(df_rare_hm) * 100
              raw_names <- gsub("Hallmark_", "", names(pos_rate))
              mapped_names <- hallmark_desc[raw_names]
              trans_names <- unname(ifelse(is.na(mapped_names), raw_names, mapped_names))
              df_hm_depth <- data.frame(Hallmark = trans_names, Positivity = pos_rate)
              p_hm_depth <- ggplot(df_hm_depth, aes(x=reorder(Hallmark, Positivity), y=Positivity, fill=Positivity)) +
                  geom_segment(aes(x=reorder(Hallmark, Positivity), xend=reorder(Hallmark, Positivity), y=0, yend=Positivity), color="grey") +
                  geom_point(size=4, shape=21, color="white", aes(fill=Positivity)) + coord_flip() +
                  theme_minimal(base_family="notosans") + theme(text=element_text(size=12)) +
                  scale_fill_gradient(low="pink", high="red") +
                  labs(title="疑似癌细胞 (CTC-family)\n生存通路穿透激活比率", x="", y="高表达激活占比 (%)") + theme(legend.position="none")
          }
      }
  }

  p_zscore <- NULL
  if("CNV_Z_Score" %in% colnames(meta)) {
      df_z <- meta[!is.na(meta$CNV_Z_Score), c("Final_Subtype", "CNV_Z_Score")]
      z_flag <- df_z$CNV_Z_Score > adaptive_z
      df_z$Subtype_Group <- "WBC"
      # V12 §3 CTC umbrella: keep all CTC-family variants (naked / cloaked / mCTC / CTM)
      # together in the violin so they are not silently misattributed to "WBC".
      ctc_subtypes <- c(
        "CTC (Circulating Tumor Cell)",
        "CTC-Cloaked (Platelet-Armored CTC)",
        "mCTC (Mesenchymal CTC)",
        "CTM (Circulating Tumor Microemboli)"
      )
      df_z$Subtype_Group[df_z$Final_Subtype %in% ctc_subtypes] <- "CTC"
      df_z$Subtype_Group[df_z$Final_Subtype %in% c("CHC (Circulating Hybrid Cell)", "TIC (Tumor-Immune Cluster)")] <- "CHC/TIC"
      df_z$Subtype_Group[df_z$Final_Subtype %in% c("CAML (Macrophage-Tumor Syncytium)", "CAML (Phagocytic Macrophage)")] <- "CAML"
      df_z$Subtype_Group[df_z$Final_Subtype == "Tumor-like Unresolved (CNV+)"] <- "Tumor-Unresolved"
      df_z$Subtype_Group[df_z$Final_Subtype == "Tumor-like Unresolved (CNV+, Immune-Imprinted)"] <- "Tumor-Unresolved"
      df_z$Subtype_Group[df_z$Final_Subtype == "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)"] <- "Tumor-Leuko"
      df_z$Subtype_Group[df_z$Final_Subtype == "Tumor-like Unresolved (CNV+, Lineage/QC-Limited)"] <- "Tumor-QC"
      df_z$Subtype_Group[df_z$Final_Subtype == "Inflammatory Monocyte / IFN+ (Non-CTC)"] <- "Inflam-Mono-IFN"
      df_z$Subtype_Group[df_z$Final_Subtype == "Inflammatory Monocyte / Innate+ (Non-CTC)"] <- "Inflam-Mono-Innate"
      df_z$Subtype_Group[df_z$Final_Subtype == "Reference-Confirmed Leukocyte (Numbat Artifact)"] <- "Ref-Leuko"
      df_z$Subtype_Group[df_z$Final_Subtype == "CEC (Circulating Endothelial Cell)"] <- "CEC"
      df_z$Subtype_Group[df_z$Final_Subtype == "TEC (Tumor-derived Endothelial Cell)"] <- "TEC"
      df_z$Subtype_Group[df_z$Final_Subtype == "M-MDSC (Monocytic Suppressor)"] <- "MDSC"
      df_z$Subtype_Group[df_z$Final_Subtype == "PMN-MDSC (Polymorphonuclear Suppressor)"] <- "MDSC"
      df_z$Subtype_Group[df_z$Final_Subtype == "CAF (Cancer Associated Fibroblast)"] <- "CAF"
      t_neu <- meta$Identity_Neutrophil[!is.na(meta$CNV_Z_Score)] > 0.1
      t_art <- meta$Identity_Artifact[!is.na(meta$CNV_Z_Score)] > 0.1
      t_ery <- meta$Identity_Erythroid[!is.na(meta$CNV_Z_Score)] > 0.1 | meta$Identity_Platelet[!is.na(meta$CNV_Z_Score)] > 0.1
      base_mask <- df_z$Subtype_Group == "WBC"
      df_z$Subtype_Group[base_mask & t_ery] <- sprintf("%s\n(RBC/PLT)", dict_vocab$rbc_plt)
      df_z$Subtype_Group[base_mask & t_neu] <- sprintf("%s\n(Neutrophil)", dict_vocab$neutro)
      df_z$Subtype_Group[base_mask & t_art] <- sprintf("%s\n(Skin)", dict_vocab$skin)
      z_discard <- df_z$Subtype_Group == "WBC" & z_flag
      df_z$Subtype_Group[z_discard] <- sprintf("%s\n(Debris)", dict_vocab$debris)
      t_low <- meta$nFeature_RNA[!is.na(meta$CNV_Z_Score)] < 500
      df_z$Subtype_Group[z_discard & t_low] <- sprintf("%s\n(Low-Depth)", dict_vocab$low_depth)
      lvls <- c("CTC", "Tumor-Unresolved", "CHC/TIC", "CAML", "CEC", "TEC", "CAF", "MDSC",
               sprintf("%s\n(Debris)", dict_vocab$debris), sprintf("%s\n(Low-Depth)", dict_vocab$low_depth),
               sprintf("%s\n(Neutrophil)", dict_vocab$neutro), sprintf("%s\n(Skin)", dict_vocab$skin),
               sprintf("%s\n(RBC/PLT)", dict_vocab$rbc_plt), "WBC")
      df_z$Subtype_Group <- factor(df_z$Subtype_Group, levels=lvls)
      clrs_fill <- c("#DC143C", "#800000", "#8B008B", "#DA70D6", "#20B2AA", "#006400", "#FF8C00", "#F08080", "#555555", "#8B7D6B", "#FFD700", "#D3D3D3", "#FF69B4", "#ADD8E6")
      clrs_line <- c("#8B0000", "#4D0000", "#4B0082", "#ba55d3", "#008B8B", "#003300", "#CD853F", "#CD5C5C", "#222222", "#4A4036", "#DAA520", "#555555", "#FF1493", "#4682B4")
      p_zscore <- ggplot(df_z, aes(x=Subtype_Group, y=CNV_Z_Score, fill=Subtype_Group)) +
          geom_violin(alpha=0.85, color="grey20", trim=TRUE, scale="width", linewidth=0.6) +
          geom_boxplot(width=0.15, fill="white", color="black", alpha=0.6, outlier.shape=NA, linewidth=0.5) +
          geom_jitter(aes(color=Subtype_Group), width=0.18, height=0, size=1.5, alpha=0.8, stroke=0) +
          geom_hline(yintercept=0, linetype="solid", color="black", linewidth=0.5) +
          theme_minimal(base_family="notosans") + scale_fill_manual(values=clrs_fill) + scale_color_manual(values=clrs_line) +
          labs(title="高分辨率 CNV Z-score 阵列交叉定性验证", subtitle="(靶向恶性转移克隆实体  vs  全局造血免疫背景限值)", x="", y="全局焦点拷贝数变异 (CNV Z-Score)") +
          theme(axis.text.x = element_text(angle=30, hjust=1, size=10, face="bold", color="#333"), legend.position="none",
                plot.title=element_text(size=14, face="bold", color="black"), plot.subtitle=element_text(size=10, color="#555555"), panel.grid.major.x = element_blank())
      if(!is.null(adaptive_z)) p_zscore <- p_zscore + geom_hline(yintercept=adaptive_z, linetype="dashed", color="red")
  }

  p_page3 <- NULL
  if(!is.null(p_cnv)) {
      p_page3 <- p_cnv + plot_annotation(title="V14 CTC-family 全基因组 CNV 验明档案\n(Credentialing Dossier: CNV Landscape)", theme=theme(plot.title=element_text(size=16, face="bold", family="notosans", hjust=0.5, color="black")))
  }
  p_page4 <- NULL
  if(!is.null(p_zscore) || !is.null(p_hm_depth)) {
      empty_plot <- ggplot() + theme_void() + labs(title="Insufficient Target Data")
      pl4 <- if(!is.null(p_hm_depth)) p_hm_depth else empty_plot
      pl5 <- if(!is.null(p_zscore)) p_zscore else empty_plot
      p_page4 <- (wrap_elements(pl5) / wrap_elements(pl4)) + plot_layout(heights = c(2.5, 1)) +
          plot_annotation(title="V14 CTC-family 深度表型谱\n(Deep Phenotype Profiling: Z-Score & Hallmarks)", theme=theme(plot.title=element_text(size=16, face="bold", family="notosans", hjust=0.5, color="black")))
  }

  # Render in original order (p_page3 currently NULL due to FALSE && guard; kept for parity)
  if(!is.null(p_page3)) print(p_page3)
  if(!is.null(p_page4)) print(p_page4)
}
