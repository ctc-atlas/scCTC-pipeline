# =============================================================================
# R/report/shared_thresholds.R — 文件作用域工具函数
# =============================================================================
# Step 4 机械拆分自 R/08_clinical_report.R
# （malignancy_detector_refactor_design_opencode_v1_20260521.md §9 Step 4 / §3.3）。
# 整体平移，函数体一字未改 —— 逐字节回归由 tests/golden/ 网保证。
# 含：safe_logical / read_numbat_summary / read_numbat_cell_calls / get_dynamic_threshold
# =============================================================================


# NA → FALSE 安全转换; 门控逻辑中任何缺失轴均视为"未达标"
safe_logical <- function(x) replace(x, is.na(x), FALSE)

# Numbat 输出摘要读取器 — 读最后一轮迭代的 clone_post + segs_consensus
# 返回值: 命名 list，13 个指标。Numbat 未运行时计数字段返回 0L（语义正确），
# 聚合字段（均值/Mb 覆盖）返回 NA（无意义的加和不应上报）。
read_numbat_summary <- function(sample_dir) {
  nb_dir <- file.path(sample_dir, "numbat")
  null_result <- list(
    numbat_ran             = FALSE,
    numbat_iterations      = 0L,
    numbat_cells_evaluated = 0L,
    numbat_tumor_cells_n   = 0L,
    numbat_normal_cells_n  = 0L,
    numbat_clone_count     = 0L,
    numbat_mean_p_cnv_tumor = NA_real_,
    numbat_cnv_seg_n       = 0L,
    numbat_loh_seg_n       = 0L,
    numbat_amp_seg_n       = 0L,
    numbat_del_seg_n       = 0L,
    numbat_cnv_mb_total    = NA_real_,
    numbat_cnv_chrom_n     = 0L,
    numbat_segs_df         = NULL   # 非中性 CNV 段明细表，用于 Page 7b 染色体级展示
  )
  if (!dir.exists(nb_dir)) return(null_result)

  clone_files <- sort(list.files(nb_dir, pattern = "^clone_post_\\d+\\.tsv$",   full.names = TRUE))
  seg_files   <- sort(list.files(nb_dir, pattern = "^segs_consensus_\\d+\\.tsv$", full.names = TRUE))
  if (length(clone_files) == 0) return(null_result)

  cp <- tryCatch(read.delim(tail(clone_files, 1), stringsAsFactors = FALSE),
                 error = function(e) NULL)
  if (is.null(cp) || nrow(cp) == 0) return(null_result)

  tumor_rows  <- cp[!is.na(cp$compartment_opt) & cp$compartment_opt == "tumor",  ]
  normal_rows <- cp[!is.na(cp$compartment_opt) & cp$compartment_opt == "normal", ]

  seg_metrics <- list(
    numbat_cnv_seg_n    = 0L,
    numbat_loh_seg_n    = 0L,
    numbat_amp_seg_n    = 0L,
    numbat_del_seg_n    = 0L,
    numbat_cnv_mb_total = NA_real_,
    numbat_cnv_chrom_n  = 0L,
    numbat_segs_df      = NULL
  )
  if (length(seg_files) > 0) {
    sc <- tryCatch(read.delim(tail(seg_files, 1), stringsAsFactors = FALSE),
                   error = function(e) NULL)
    if (!is.null(sc) && nrow(sc) > 0) {
      state_col <- if ("cnv_state_post" %in% names(sc)) "cnv_state_post" else "cnv_state"
      states    <- sc[[state_col]]
      non_neu   <- states != "neu"
      sl        <- if ("seg_length" %in% names(sc)) sc$seg_length
                   else (sc$seg_end - sc$seg_start)
      seg_metrics$numbat_cnv_seg_n    <- sum(non_neu)
      seg_metrics$numbat_loh_seg_n    <- sum(states == "loh")
      seg_metrics$numbat_amp_seg_n    <- sum(states %in% c("amp", "bamp"))
      seg_metrics$numbat_del_seg_n    <- sum(states %in% c("del", "bdel"))
      seg_metrics$numbat_cnv_mb_total <- if (any(non_neu))
        round(sum(sl[non_neu], na.rm = TRUE) / 1e6, 2) else NA_real_
      seg_metrics$numbat_cnv_chrom_n  <- length(unique(sc$CHROM[non_neu]))

      # 保留非中性段明细，供 Page 7b 染色体级 CNV 表使用（零额外 IO）
      if (any(non_neu)) {
        sc_nonneu <- sc[non_neu, , drop = FALSE]
        # 变异类型中文标注
        state_cn_map <- c(amp = "扩增", bamp = "双倍扩增", del = "缺失",
                          bdel = "双倍缺失", loh = "杂合性缺失")
        state_labels <- state_cn_map[sc_nonneu[[state_col]]]
        state_labels[is.na(state_labels)] <- toupper(sc_nonneu[[state_col]][is.na(state_labels)])
        # 主要证据概率（取被调用状态的 p 值）
        p_dominant <- mapply(function(st, pa, pd, pl) {
          switch(st, amp = pa, bamp = pa, del = pd, bdel = pd, loh = pl, NA_real_)
        }, sc_nonneu[[state_col]],
           if ("p_amp"  %in% names(sc_nonneu)) sc_nonneu$p_amp  else rep(NA_real_, nrow(sc_nonneu)),
           if ("p_del"  %in% names(sc_nonneu)) sc_nonneu$p_del  else rep(NA_real_, nrow(sc_nonneu)),
           if ("p_loh"  %in% names(sc_nonneu)) sc_nonneu$p_loh  else rep(NA_real_, nrow(sc_nonneu)),
           SIMPLIFY = TRUE)
        seg_metrics$numbat_segs_df <- data.frame(
          染色体   = paste0("chr", sc_nonneu$CHROM),
          区段     = if ("seg_cons" %in% names(sc_nonneu)) sc_nonneu$seg_cons else sc_nonneu$seg,
          变异类型  = state_labels,
          长度_Mb  = round(sl[non_neu] / 1e6, 1),
          覆盖基因数 = if ("n_genes" %in% names(sc_nonneu)) sc_nonneu$n_genes else NA_integer_,
          证据_LLR  = round(if ("LLR_sample" %in% names(sc_nonneu)) sc_nonneu$LLR_sample
                            else if ("LLR" %in% names(sc_nonneu)) sc_nonneu$LLR
                            else rep(NA_real_, nrow(sc_nonneu)), 1),
          p_调用   = round(p_dominant, 3),
          stringsAsFactors = FALSE
        )
        # 按染色体编号排序（数字优先）
        chrom_order <- order(suppressWarnings(as.integer(sc_nonneu$CHROM)),
                             sc_nonneu$CHROM)
        seg_metrics$numbat_segs_df <- seg_metrics$numbat_segs_df[chrom_order, ]
        rownames(seg_metrics$numbat_segs_df) <- NULL
      }
    }
  }

  c(list(
    numbat_ran             = TRUE,
    numbat_iterations      = length(clone_files),
    numbat_cells_evaluated = nrow(cp),
    numbat_tumor_cells_n   = nrow(tumor_rows),
    numbat_normal_cells_n  = nrow(normal_rows),
    numbat_clone_count     = length(unique(tumor_rows$clone_opt)),
    numbat_mean_p_cnv_tumor = if (nrow(tumor_rows) > 0 && "p_cnv" %in% names(tumor_rows))
      round(mean(tumor_rows$p_cnv, na.rm = TRUE), 4) else NA_real_
  ), seg_metrics)
}

# Read the final per-cell Numbat clone assignment.  This is intentionally
# separate from read_numbat_summary(): summary metrics feed Page 7b, while the
# per-cell calls can rescue Numbat-supported tumor-compartment cells that were
# sampled as references rather than R/06 InferCNV suspects.
read_numbat_cell_calls <- function(sample_dir) {
  nb_dir <- file.path(sample_dir, "numbat")
  if (!dir.exists(nb_dir)) return(NULL)
  clone_files <- sort(list.files(nb_dir, pattern = "^clone_post_\\d+\\.tsv$",
                                 full.names = TRUE))
  if (length(clone_files) == 0) return(NULL)
  cp <- tryCatch(read.delim(tail(clone_files, 1), stringsAsFactors = FALSE),
                 error = function(e) NULL)
  if (is.null(cp) || nrow(cp) == 0 || !"cell" %in% names(cp)) return(NULL)
  if ("p_cnv" %in% names(cp)) cp$p_cnv <- suppressWarnings(as.numeric(cp$p_cnv))
  cp
}

# V12 §1.1 aMAD 动态引擎: dyn_thr = median(anchor) + n_mads × MAD(anchor)
# 所有判定红线随本批次测序深度/炎症背景自动浮动，真正免调参 (Parameter-Free)
get_dynamic_threshold <- function(scores, bg_mask,
                                  n_mads = config$thresholds$amad$default_n_mads %||% 4,
                                  min_floor = config$thresholds$amad$min_floor %||% 0.05) {
    min_anchor <- config$thresholds$amad$min_anchor_cells %||% 5
    k <- config$thresholds$amad$mad_constant %||% 1.4826
    if(sum(bg_mask, na.rm=TRUE) < min_anchor) return(min_floor)
    bg_scores <- scores[bg_mask]
    bg_med <- median(bg_scores, na.rm = TRUE)
    bg_mad <- mad(bg_scores, constant = k, na.rm = TRUE)
    dyn_thr <- bg_med + (n_mads * bg_mad)
    return(max(dyn_thr, min_floor))
}

# 恶性确认置信度分级阈值（ADVISORY，可伪造性阶梯 §0.18 / 案例 §5.10）。
# 消费方：R/report/classify/malignancy_confirmation.R::compute_malignancy_confirmation()。
# spike-in 标定（2026-06-08，RM260402-* 细胞系 + 强 CTC）：Verified_Tumor 中
# Confident_CNV 占比 spike/强 0.24–0.50；faint CTC（faint CTC 样本 RM260518-1）仅 0.02。
# 故 baseline=0.40、faint<0.10、HIGH 需 Confident≥0.30 & SCEVAN≥0.30 & 中性粒逃逸≤0.10。
# 全部可经 config$thresholds$malignancy_confirmation$<key> 覆盖（同 amad 约定）。
malignancy_confirmation_thresholds <- function(config = NULL) {
  ov <- tryCatch(config$thresholds$malignancy_confirmation, error = function(e) NULL)
  g <- function(key, default) {
    v <- if (is.list(ov)) ov[[key]] else NULL
    if (is.null(v)) default else v
  }
  list(
    spikein_confident_baseline = g("spikein_confident_baseline", 0.40),
    high_confident_min         = g("high_confident_min", 0.30),
    high_scevan_min            = g("high_scevan_min", 0.30),
    high_neutro_max            = g("high_neutro_max", 0.10),
    faint_confident_max        = g("faint_confident_max", 0.10),
    suspect_neutro_min         = g("suspect_neutro_min", 0.30),
    min_population             = g("min_population", 10L)
  )
}

# BAF 焦点等位失衡确认阈值（可伪造性阶梯 §0.18 "强"层 / 案例 §5.10 review round2）。
# 消费方：R/report/classify/baf_imbalance.R::compute_baf_imbalance_confirmation()。
#
# 用 Numbat **segs_consensus 终轮**的统计场打"组合拳"（替代旧版手搓 pooled-BAF excess——
# 后者会把证据排错序：低估强 amp、高估弱 LOH）。四道闸门对应单细胞经典陷阱：
#   - LLR_y(等位 LLR)：Numbat 已综合 细胞数×SNP数×偏离 的统计量 → 主闸（防"孤立数字骗人"）
#   - n_snps≥：防"抛硬币"（稀疏等位丢失 ADO 在少 SNP 上凑出假偏离）
#   - seg_length≥：须臂级跨度，防 ASE/印记基因绑架短片段
#   - chr19 排除：已知表达伪影热点
#   样本内正常基线(filter4)已**内含于 LLR_y**（Numbat 对 within-sample 参考室检验）。
# n_cells **不作硬否决**（CTC 稀少，LLR_y 已含细胞数）：仅 <caveat 时标"小群/ADO风险/建议看图"。
# 必须读**终轮**(_最高号) segs/allele（初轮含未收敛伪调用，如某样本 chr11 初轮 del 终轮消失）。
# 全部可经 config$thresholds$baf_imbalance$<key> 覆盖。
baf_imbalance_thresholds <- function(config = NULL) {
  ov <- tryCatch(config$thresholds$baf_imbalance, error = function(e) NULL)
  g <- function(key, default) {
    v <- if (is.list(ov)) ov[[key]] else NULL
    if (is.null(v)) default else v
  }
  list(
    llr_y_strong     = g("llr_y_strong", 20),      # 等位 LLR：强确认(ALLELE_CONFIRMED)
    llr_y_supported  = g("llr_y_supported", 5),    # 等位 LLR：弱支持(ALLELE_SUPPORTED)
    n_snps_min       = g("n_snps_min", 100L),       # 防抛硬币(ADO)
    seg_mb_min       = g("seg_mb_min", 15),          # 防 ASE（须臂级跨度 Mb）
    n_cells_caveat   = g("n_cells_caveat", 50L),     # 软标注阈值（非否决）：低于→"小群/ADO/看图"提示
    artifact_chroms  = g("artifact_chroms", c("19")) # 已知伪影热点，确认时排除
  )
}
