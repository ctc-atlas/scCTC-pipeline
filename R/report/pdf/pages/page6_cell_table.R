# =============================================================================
# R/report/pdf/pages/page6_cell_table.R — Per-cell identity & hallmark table
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 L946-1002，c_mask if-block 内的 Page 6 段）。
# 函数体一字未改，逐字节回归由 tests/golden/ 网保证。
# 调用方负责检查 c_mask > 0。
# =============================================================================

# Page 6: Per-cell identity & hallmark table（仅 caller 确认 c_mask>0 时调用）
render_page6_cell_table <- function(meta, is_ctc, is_chc, is_lp_ctc,
                                    target_tumor, config, layer_data, verified_df) {
      c_mask <- is_ctc | is_chc | is_lp_ctc
      c_idx <- which(c_mask); c_bcs <- rownames(meta)[c_idx]
      t_markers <- if (!is.null(target_tumor) && !is.null(config$doublet_rescue$absolute_tumor_markers[[target_tumor]])) config$doublet_rescue$absolute_tumor_markers[[target_tumor]] else c()
      combined_markers <- unique(c(t_markers, c("EPCAM", "CD44", "PROM1", "VIM", "MKI67", "VEGFA")))
      gene_strs <- rep("-", length(c_idx))
      valid_t <- intersect(combined_markers, rownames(layer_data))
      if(length(valid_t) > 0) {
          ctc_expr <- as.matrix(layer_data[valid_t, c_bcs, drop=FALSE])
          gene_strs <- apply(ctc_expr, 2, function(col) paste(valid_t[col > 0], collapse=","))
          gene_strs[gene_strs == ""] <- "-"
      }
      df_id <- meta[c_bcs, c("Identity_Epithelial", "Identity_Stromal_CAF", "Identity_Myeloid", "Identity_Lymphoid", "Identity_Neutrophil", "Identity_Endothelial", "Identity_Erythroid", "Identity_Platelet", "Identity_Artifact"), drop=FALSE]
      colnames(df_id) <- c("Epi", "Str", "Mye", "Lym", "Neu", "End", "Ery", "Plt", "Art")
      df_id <- round(df_id, 2)
      hm_cols_actual <- if (!is.null(verified_df)) intersect(grep("^Hallmark_", colnames(verified_df), value=TRUE), colnames(verified_df)) else character(0)
      if(length(hm_cols_actual) > 0) {
          df_hm <- verified_df[c_bcs, hm_cols_actual, drop=FALSE]
          colnames(df_hm) <- sapply(strsplit(hm_cols_actual, "_"), function(x) paste0(substr(x[2], 1, 4)))
          df_hm <- round(df_hm, 2)
      } else {
          df_hm <- data.frame(matrix(ncol = 0, nrow = length(c_idx)))
      }
      t_type <- ifelse(is_ctc[c_idx], "CTC", ifelse(is_lp_ctc[c_idx], "LP-CTC", "CHC"))
      z_sc <- round(meta$CNV_Z_Score[c_idx], 2)
      df_table <- data.frame(Type=t_type, Z=z_sc, Targets=gene_strs)
      df_table <- cbind(df_table, df_id)
      if(ncol(df_hm) > 0) df_table <- cbind(df_table, df_hm)
      df_table <- df_table[order(-df_table$Z), ]
      if(nrow(df_table) > 25) df_table <- head(df_table, 25)

      bg_matrix <- matrix("#ffffff", nrow=nrow(df_table), ncol=ncol(df_table))
      col_pal <- colorRampPalette(c("#9ecae1", "#ffffff", "#fc9272"))(100)
      for(j in 1:ncol(df_table)) {
          if(is.numeric(df_table[[j]])) {
              vals <- df_table[[j]]
              v_min <- min(vals, na.rm=TRUE); v_max <- max(vals, na.rm=TRUE)
              if(!is.na(v_max) && !is.na(v_min) && v_max > v_min) {
                  norm_vals <- (vals - v_min) / (v_max - v_min)
                  idx <- round(norm_vals * 99) + 1; idx[is.na(idx)] <- 50
                  bg_matrix[, j] <- col_pal[idx]
              }
          }
      }
      tt_theme <- gridExtra::ttheme_minimal(
          base_size = 5.5,
          core = list(fg_params=list(hjust=0.5, x=0.5), bg_params=list(fill=bg_matrix, col="grey90", lwd=0.5)),
          colhead = list(fg_params=list(col="white", fontface="bold", fontsize=6), bg_params=list(fill="#191970"))
      )
      p_table2 <- gridExtra::tableGrob(df_table, theme=tt_theme, rows=NULL)
      caption_txt <- "【表头图例与身份轴释义】\nType：癌细胞克隆分类\nZ：全局染色体拷贝数变异失衡 Z-Score评分\nTargets：命中的靶向抗原基因阵列表型（基于单细胞靶向转录本）\nEpi：上皮性身份评分比重\nStr：基质与癌相关成纤维细胞 (CAF) 身份评分比重\nMye：髓系细胞特异性身份评分比重\nLym：淋巴特异性身份评分比重\nNeu：中性粒细胞特异性身份评分比重\nEnd：内皮成血管性身份评分比重\nEry：红系身份评分比重\nPlt：血小板身份评分比重\nArt：背景杂质与交叉污染概率\n\n【致死通路特异性印记释放】\nHypo：极度微环境缺氧阈限制生存能力\nApop：抗细胞凋亡抵抗潜力\nAngi：诱导肿瘤微血管生成能力\nGlyc：糖酵解异常依赖系数\nEMT：高侵袭上皮间质重塑过渡状态\nProl：异常细胞倍增与分裂增殖强度\nImmE：免疫标记伪装与逃避能力 (Immune Evasion)\nInfl：异常系统性炎症驱动力 (Inflammation)\nSene：逃逸与恶性细胞衰老特征 (Senescence)\nDNA：DNA修复变异活跃度 (DNA Repair)\nStem：肿瘤干细胞全能性维持特性 (Stemness)\nInva：远端定植侵袭与级联物理转移能力 (Invasion)"
      tg <- grid::textGrob(caption_txt, x=grid::unit(5, "mm"), y=1, hjust=0, vjust=1, gp=grid::gpar(fontsize=8, col="grey20", lineheight=1.2, fontfamily="notosans"))
      new_height <- grid::grobHeight(tg) + grid::unit(5, "mm")
      p_table_with_cap <- gtable::gtable_add_rows(p_table2, heights=new_height, pos=-1)
      p_table_with_cap <- gtable::gtable_add_grob(p_table_with_cap, tg, t=nrow(p_table_with_cap), l=1, r=ncol(p_table_with_cap))
      p_page6 <- wrap_elements(p_table_with_cap) + plot_annotation(title="高度疑似癌细胞的谱系与通路得分",
          theme=theme(plot.title=element_text(size=14, face="bold", family="notosans", hjust=0.5, color="black")))
      print(p_page6)
}
