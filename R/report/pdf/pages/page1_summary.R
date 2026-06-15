# =============================================================================
# R/report/pdf/pages/page1_summary.R — Page 1 + Page 1.5 (PDF 第 1+2 页)
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R (原 L57-286 build + L311-405 render)。
# 函数体一字未改：
#   PDF 第 1 页: Risk-priority summary (header + A 风险层 bar + 优先表 + B 复核池表)
#   PDF 第 2 页: Background C (背景细胞 bar + 表 + 可选 Hyper-inflam banner + endo note)
# 共享：cats_cn / cats_abbr / palette_map / wrap_report_text / make_section_title
#       来自 R/report/pdf/shared.R (顶层常量/helper)。
# =============================================================================

render_page1_summary <- function(cls, sample_cfg, sid, nb_summary) {
  list2env(cls, envir = environment())
  # list2env(cls) 把所有 v_naked/v_cloak/v_ctc/v_cec/.../adaptive_z/cec_by_*/.../is_*
  # 等审计计数+布尔 mask 都注入函数作用域，与原 build.R 中行为一致。

  # =========================================================
  # Page 1 (data prep): Summary Bar Chart & Compact Count Table
  # =========================================================
  z_desc2 <- sprintf("%.2f", adaptive_z)
  counts_vec <- c(v_naked, v_cloak, v_ctm, v_mctc,
                  cls$v_lp_ctc %||% 0L,
                  v_unresolved + (cls$v_unresolved_immune_imprinted %||% 0L),
                  cls$v_unresolved_leukocyte_lineage %||% 0L,
                  v_mgk,
                  v_chc+v_tic, v_caml, v_caf, v_cf, v_cec, v_tec,
                  v_pla, v_m_mdsc, v_pmn,
                  cls$v_unresolved_numbat_residual %||% 0L,
                  cls$v_ifn_artifact %||% 0L,           # Option B.3: Inflammatory Monocyte / IFN+
                  cls$v_inflammasome_artifact %||% 0L,  # Option B.5: Inflammatory Monocyte / Innate+
                  cls$v_panleuko_ref_confirmed %||% 0L, # Option B.6: Reference-Confirmed Leukocyte
                  v_dbl+v_art)

  df_global <- data.frame(
      Category = cats_abbr, Label = unname(cats_cn),
      Count = counts_vec, stringsAsFactors = FALSE
  )
  df_global <- df_global[df_global$Count > 0, ]

  clinical_risk_level <- function(cat) {
      ifelse(cat %in% c("CTC-Naked", "CTC-Cloaked", "CTM", "mCTC", "LP-CTC", "CTC-family", "CHC", "TEC"),
             "A 高度疑似恶性 / 优先处理",
      ifelse(cat %in% c("Tumor-Unresolved", "Tumor-Leuko", "Tumor-QC", "CAML", "CAF"),
             "B 肿瘤相关 / 未定复核池",
             "C 较可能非癌 / 背景或技术来源"))
  }
  df_global$Risk_Group <- factor(
      clinical_risk_level(df_global$Category),
      levels = c("A 高度疑似恶性 / 优先处理",
                 "B 肿瘤相关 / 未定复核池",
                 "C 较可能非癌 / 背景或技术来源")
  )

  # --- Horizontal bar chart (risk-stratified; keeps all categories visible) ---
  # 2026-05-16: wrap long Chinese labels every ≤8 codepoints. base::strwrap
  # doesn't help for Chinese (no whitespace breakpoints), so we split codepoints
  # manually. Long single-line labels (e.g. "CNV+谱系/QC受限未定肿瘤相关细胞"
  # at 15 chars) widen the y-axis text area; patchwork `/` then aligns panel
  # left edges across rows, shifting the title + table right. Wrapping squeezes
  # the y-axis area back to a normal width and keeps the page visually centered.
  wrap_cn_codepoints <- function(s, n = 8) {
    vapply(s, function(x) {
      chars <- strsplit(x, "", fixed = FALSE)[[1]]
      if (length(chars) <= n) return(x)
      groups <- split(chars, ceiling(seq_along(chars) / n))
      paste(vapply(groups, paste, character(1), collapse = ""), collapse = "\n")
    }, character(1), USE.NAMES = FALSE)
  }
  df_global$Label <- wrap_cn_codepoints(df_global$Label, 10)
  df_global$Label <- factor(df_global$Label, levels = rev(df_global$Label))
  p_bar <- ggplot(df_global, aes(x = Label, y = Count, fill = Category)) +
      geom_bar(stat = "identity", width = 0.7, show.legend = FALSE) +
      geom_text(aes(label = Count), hjust = -0.25, size = 3.4, family = "notosans") +
      coord_flip() +
      facet_grid(Risk_Group ~ ., scales = "free_y", space = "free_y") +
      scale_fill_manual(values = palette_map) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
      theme_minimal(base_size = 12, base_family = "notosans") +
      labs(title = "稀有细胞检出分布（按临床风险分层）", x = NULL, y = "检出计数") +
      theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
          strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", size = 9, color = "#111827"),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 6.6, lineheight = 0.85)
      )

  make_risk_bar <- function(plot_df, title) {
      if (nrow(plot_df) == 0) {
          return(ggplot() + theme_void() +
              annotate("text", x = 0.5, y = 0.5, label = "本样本未检出该层级细胞",
                       size = 4, family = "notosans", color = "grey40") +
              labs(title = title) +
              theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14, family = "notosans")))
      }
      p_bar %+% plot_df + labs(title = title)
  }
  p_bar_priority <- make_risk_bar(
      df_global[df_global$Risk_Group %in% c("A 高度疑似恶性 / 优先处理", "B 肿瘤相关 / 未定复核池"), , drop = FALSE],
      "临床优先稀有细胞检出分布"
  )
  p_bar_background <- make_risk_bar(
      df_global[df_global$Risk_Group == "C 较可能非癌 / 背景或技术来源", , drop = FALSE],
      "较可能非癌 / 背景 / 技术来源细胞分布"
  )

  # --- Compact summary table (only non-zero, with long notes wrapped) ---
  t_summary <- data.frame(
      `诊断亚群` = df_global$Label,
      `缩写` = df_global$Category,
      `计数` = df_global$Count,
      `备注` = "",
      check.names = FALSE, stringsAsFactors = FALSE
  )
  v_ctc_family <- v_ctc + (cls$v_lp_ctc %||% 0L)
  if (v_ctc_family > 0) {
      n_ctc_subtypes <- sum(c(v_naked, v_cloak, v_ctm, v_mctc, cls$v_lp_ctc %||% 0L) > 0)
      ctc_row <- data.frame(
          `诊断亚群` = "CTC 小计",
          `缩写` = "CTC-family",
          `计数` = v_ctc_family,
          `备注` = sprintf("含%d亚型; CNV Z > %s", n_ctc_subtypes, z_desc2),
          check.names = FALSE, stringsAsFactors = FALSE
      )
      ctc_idx <- max(which(df_global$Category %in% c("CTC-Naked","CTC-Cloaked","CTM","mCTC","LP-CTC","Tumor-Unresolved")))
      t_after <- if (ctc_idx < nrow(t_summary)) t_summary[(ctc_idx+1):nrow(t_summary), , drop=FALSE] else t_summary[0, , drop=FALSE]
      t_summary <- rbind(t_summary[1:ctc_idx, , drop=FALSE], ctc_row, t_after)
  }
  t_summary <- rbind(t_summary, data.frame(`诊断亚群` = "常规白细胞背景", `缩写` = "WBC", `计数` = background, `备注` = "", check.names = FALSE))
  cec_row_idx <- which(t_summary$`缩写` == "CEC")
  if (length(cec_row_idx) == 1 && v_cec > 0) {
      t_summary$`备注`[cec_row_idx] <- sprintf(
          "both:%d / burden:%d / ucell:%d (确认=%d, 推断=%d, 未证=%d)",
          cec_by_both,
          cec_by_burden_only,
          cec_by_ucell_only,
          cec_conf_confirmed,
          cec_conf_presumed,
          cec_conf_unverified
      )
  }
  # CNV 灰区全量注释: 当所有 CEC 均落于 CNV 灰区时追加 Numbat 语境说明。
  # 目的: 防止临床医生将灰区信号误读为近二倍体肿瘤亚克隆——在 Numbat 强分离
  # 的样本中, 真正的肿瘤成员几乎必然呈 z_aneu; 灰区更可能是 ambient 肿瘤 RNA
  # 被良性内皮细胞被动吸收所致。心脏/血管合并症为 CEC 存在提供独立生物学依据。
  if (v_cec > 0 && isTRUE(cec_cnv_grayzone >= v_cec) && length(cec_row_idx) == 1) {
      nb_p_str <- if (!is.null(nb_summary) && isTRUE(!is.na(nb_summary$numbat_mean_p_cnv_tumor)))
                      sprintf("Numbat p=%.2f", nb_summary$numbat_mean_p_cnv_tumor)
                  else "Numbat已运行"
      t_summary$`备注`[cec_row_idx] <- paste(
          t_summary$`备注`[cec_row_idx],
          sprintf(
              "全灰区(%d/%d): %s 单克隆强分离; 灰区信号可能为肿瘤 ambient 脱落",
              cec_cnv_grayzone, v_cec, nb_p_str
          ),
          sep = "; "
      )
  }
  # TEC 行注释: 标明非整倍体 + 内皮双重属性, 区别于良性循环内皮 CEC
  tec_row_idx <- which(t_summary$`缩写` == "TEC")
  if (length(tec_row_idx) == 1 && v_tec > 0) {
      t_summary$`备注`[tec_row_idx] <- "z_aneu确认 + 内皮证据; 抗血管靶向药参考"
  }
  # Option B.3 + B.5 + B.6 row notes. Compact 1-line strings (≤40 cn chars)
  # so multi-row 备注 wraps don't double table height; full clinical detail
  # remains in Page 2 criteria + Hyper_Inflammation banner. The combined banner
  # is rendered separately below the table.
  ifn_row_idx <- which(t_summary$`缩写` == "Inflam-Mono-IFN")
  v_ifn_art <- as.integer(cls$v_ifn_artifact %||% 0L)
  if (length(ifn_row_idx) == 1 && v_ifn_art > 0) {
      t_summary$`备注`[ifn_row_idx] <- "Type-I IFN 驱动伪 CNV; 非 CTC (接种/病毒/自免)"
  }
  innate_row_idx <- which(t_summary$`缩写` == "Inflam-Mono-Innate")
  v_innate_art <- as.integer(cls$v_inflammasome_artifact %||% 0L)
  if (length(innate_row_idx) == 1 && v_innate_art > 0) {
      t_summary$`备注`[innate_row_idx] <- "Inflammasome/TLR 驱动 chr19 伪 CNV; 非 CTC"
  }
  refleuko_row_idx <- which(t_summary$`缩写` == "Ref-Leuko")
  v_refleuko <- as.integer(cls$v_panleuko_ref_confirmed %||% 0L)
  if (length(refleuko_row_idx) == 1 && v_refleuko > 0) {
      t_summary$`备注`[refleuko_row_idx] <- "PanLeuko 确认白细胞; 非 CTC (双证据 multi-seg+CNV_Z≥4 豁免为 LP-CTC 候选)"
  }
  v_inflam_total <- v_ifn_art + v_innate_art
  show_hyper_inflam_banner <- isTRUE(cls$hyper_inflammation_sample_flag) || v_inflam_total >= 10L
  t_summary$`风险层` <- clinical_risk_level(t_summary$`缩写`)
  t_summary$`诊断亚群` <- wrap_report_text(t_summary$`诊断亚群`, 18)
  # 2026-05-17: 加入 Ref-Leuko 后表行数 ≥14, 加上 IFN+/Innate+/Ref-Leuko/CEC 的多行
  # 备注，tableGrob 自然高度溢出 patchwork 5-inch 预算，把 endo 蓝框挤出 Page 1。
  # 修法: (a) base_size 9.5→8 + tight padding 缩 ~25% 高度; (b) 备注 wrap 34→40 让
  # B.3/B.5/B.6 行从 3 行降到 1-2 行; (c) Ref-Leuko/CEC/B.3/B.5 备注文案精简。
  t_summary$`备注` <- wrap_report_text(t_summary$`备注`, 40)

  tt_compact <- ttheme_minimal(
      base_size = 8, base_family = "notosans",
      padding = grid::unit(c(2.4, 1.4), "mm"),
      core = list(
          fg_params = list(hjust = 0, x = 0.04, lineheight = 0.9),
          bg_params = list(col = "grey88", lwd = 0.35)
      ),
      colhead = list(
          fg_params = list(hjust = 0, x = 0.04, fontface = "bold", col = "white"),
          bg_params = list(fill = "#191970")
      )
  )
  summary_cols <- c("诊断亚群", "缩写", "计数", "备注")
  make_summary_table <- function(df, empty_label) {
      if (nrow(df) == 0) {
          df <- data.frame(
              `诊断亚群` = empty_label,
              `缩写` = "-",
              `计数` = 0L,
              `备注` = "本样本未检出该风险层细胞。",
              check.names = FALSE, stringsAsFactors = FALSE
          )
      }
      tableGrob(df[, summary_cols, drop = FALSE], theme = tt_compact, rows = NULL)
  }
  t_priority <- t_summary[t_summary$`风险层` == "A 高度疑似恶性 / 优先处理", , drop = FALSE]
  t_watch    <- t_summary[t_summary$`风险层` == "B 肿瘤相关 / 未定复核池", , drop = FALSE]
  t_bg       <- t_summary[t_summary$`风险层` == "C 较可能非癌 / 背景或技术来源", , drop = FALSE]

  p_priority_table <- make_summary_table(t_priority, "高度疑似恶性细胞群")
  p_watch_table    <- make_summary_table(t_watch,    "肿瘤相关 / 未定复核池")
  p_bg_table       <- make_summary_table(t_bg,       "较可能非癌 / 背景或技术来源")

  # --- Report header (p_text) ---
  matrix_dir <- sample_cfg$matrix_dir %||% "Unknown Directory"
  report_time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  # 统一样本溯源头（样本类型/来源/芯片/平台）——见 R/report/sample_provenance.R
  provenance_text <- provenance_header_text(sid, sample_cfg)
  title_text <- "单细胞临床液态活检全景检验报告"
  subtitle_text <- sprintf("样本编号: %s\n报告生成时间: %s", sid, report_time)
  source_text <- wrap_report_text(sprintf("原始数据源: %s", matrix_dir), 88)
  p_text <- ggplot() +
      annotate("rect", xmin = 0.02, xmax = 0.98, ymin = 0.05, ymax = 0.95,
               fill = "#F8FAFC", color = "#191970", linewidth = 0.6) +
      annotate("text", x = 0.5, y = 0.83, label = title_text, hjust = 0.5, vjust = 0.5, size = 5.2, family = "notosans", fontface = "bold", color="black") +
      annotate("text", x = 0.5, y = 0.61, label = subtitle_text, hjust = 0.5, vjust = 0.5, size = 3.0, family = "notosans", color="#333333", lineheight = 1.05) +
      annotate("text", x = 0.5, y = 0.36, label = provenance_text, hjust = 0.5, vjust = 0.5, size = 2.7, family = "notosans", color="#1a3a5c", lineheight = 1.2) +
      annotate("text", x = 0.5, y = 0.13, label = source_text, hjust = 0.5, vjust = 0.5, size = 2.2, family = "notosans", color="#666666", lineheight = 0.98) +
      theme_void() + xlim(0, 1) + ylim(0, 1)

  # =========================================================
  # Page 1 render: Risk-prioritized rare-cell summary
  # =========================================================
  # High-risk and unresolved/suspicious groups are kept on the opening page;
  # likely non-cancer/background groups move to Page 2 so they do not dilute the
  # clinical signal while preserving the same information content.

  # Option B.3 Hyper_Inflammation banner — rendered on Page 2 next to the
  # non-cancer/background table because it explains false-positive pressure.
  p_hyper_inflam_banner <- if (isTRUE(show_hyper_inflam_banner)) {
      banner_text <- stringr::str_wrap(sprintf(
          "[样本炎症高发警示] %d 个细胞被识别为炎症性单核驱动 Numbat 伪 CNV (其中 IFN+ %d, Innate+ %d), 已重分为 \"炎症性单核 / IFN+ 或 Innate+\" (非 CTC). 剩 Tumor-like Unresolved (CNV+, Immune-Imprinted) 可能仍含残留表达驱动伪信号; 建议临床相关信息 (近期接种 / 病毒感染 / 自身免疫 / 急性炎症 / 细菌感染)。",
          v_inflam_total, v_ifn_art, v_innate_art), width = 78)
      ggplot() +
          annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                   fill = "#FFF7E0", color = "#D97706", linewidth = 0.6) +
          annotate("text", x = 0.02, y = 0.5, label = banner_text,
                   hjust = 0, vjust = 0.5, lineheight = 1.25,
                   size = 3.0, family = "notosans", color = "#7C2D12") +
          theme_void() + xlim(0, 1) + ylim(0, 1)
  } else NULL

  p_endo_note <- NULL
  if (v_cec > 0 && v_tec > 0) {
      endo_note_parts <- c(
          "[内皮双通道解读]",
          stringr::str_wrap(sprintf(
              "CEC (循环内皮, 良性) = %d: z_dip + 内皮证据 — 血管损伤性内皮脱落, 关联心脏/血管合并症。高置信: %d 个 (both=%d / ucell=%d)",
              v_cec, cec_by_both + cec_by_burden_only, cec_by_both, cec_by_ucell_only),
              width = 70),
          stringr::str_wrap(sprintf(
              "TEC (肿瘤衍生内皮) = %d: z_aneu 确认非整倍体 + 内皮证据 — 肿瘤血管生成指标, 抗血管靶向药参考。高置信: %d 个 (both=%d / ucell=%d)",
              v_tec, tec_by_both + tec_by_burden_only, tec_by_both, tec_by_ucell_only),
              width = 70)
      )
      p_endo_note <- ggplot() +
          annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                   fill = "#EBF5FB", color = "#2E86C1", linewidth = 0.5) +
          annotate("text", x = 0.03, y = 0.5,
                   label = paste(endo_note_parts, collapse = "\n"),
                   hjust = 0, vjust = 0.5, lineheight = 1.35,
                   size = 2.9, family = "notosans", color = "#1a5276") +
          theme_void() + xlim(0, 1) + ylim(0, 1)
  }

  print(
      p_text /
      p_bar_priority /
      make_section_title("A. 高度疑似恶性细胞群", "优先查看 CTC-family、LP-CTC、CHC/TIC、TEC；这些是医生最需要先处理的信号。", fill = "#FEF2F2", color = "#7F1D1D") /
      wrap_elements(p_priority_table) /
      make_section_title("B. 肿瘤相关 / 未定复核池", "保留 CNV+ 未定类、CAML、CAF 等可能含真实肿瘤相关信号的细胞；不静默丢弃，也不直接并入 CTC。", fill = "#FFF7ED", color = "#7C2D12") /
      wrap_elements(p_watch_table) +
      plot_layout(heights = unit(c(1.5, 3.0, 0.55, 2.0, 0.55, 2.4), c("in","in","in","in","in","in")))
  )

  # =========================================================
  # Page 1.5 render: Background C panel
  # =========================================================
  p_bg_title <- make_section_title(
      "C. 较可能非癌 / 背景 / 技术来源",
      "这些细胞仍有临床或质量控制价值，但不应与高度疑似恶性细胞放在同一主表中解读。",
      fill = "#F8FAFC", color = "#334155"
  )
  if (!is.null(p_hyper_inflam_banner) && !is.null(p_endo_note)) {
      print(
          p_bg_title /
          p_bar_background /
          wrap_elements(p_bg_table) /
          wrap_elements(p_hyper_inflam_banner) /
          wrap_elements(p_endo_note) /
          plot_spacer() +
          plot_layout(heights = unit(c(0.65, 3.0, 2.2, 1.1, 1.45, 1), c("in","in","in","in","in","null")))
      )
  } else if (!is.null(p_hyper_inflam_banner)) {
      print(
          p_bg_title /
          p_bar_background /
          wrap_elements(p_bg_table) /
          wrap_elements(p_hyper_inflam_banner) /
          plot_spacer() +
          plot_layout(heights = unit(c(0.65, 3.2, 3.0, 1.25, 1), c("in","in","in","in","null")))
      )
  } else if (!is.null(p_endo_note)) {
      print(
          p_bg_title /
          p_bar_background /
          wrap_elements(p_bg_table) /
          wrap_elements(p_endo_note) /
          plot_spacer() +
          plot_layout(heights = unit(c(0.65, 3.2, 3.0, 1.8, 1), c("in","in","in","in","null")))
      )
  } else {
      print(
          p_bg_title /
          p_bar_background /
          wrap_elements(p_bg_table) /
          plot_spacer() +
          plot_layout(heights = unit(c(0.65, 3.2, 3.3, 1), c("in","in","in","null")))
      )
  }

  # Return z_desc2 so caller (Page 2 Criteria) doesn't have to recompute.
  invisible(z_desc2)
}
