# =============================================================================
# R/report/classify/baf_imbalance.R
# BAF 焦点等位失衡确认（可伪造性阶梯 §0.18 "强"层 / 案例 §5.10 review round2）。
#
# 二倍体细胞（任何激活态中性粒）在杂合 SNP 上等位比恒 ≈0.5；只有真 CNV(amp/del/loh)
# 才让 BAF 偏离 → 这是恶性确认里**不可伪造**的一轴。
#
# round2 重设：裁决改用 Numbat **segs_consensus 终轮**的统计场打"组合拳"，**替代**旧版
# 手搓 pooled-BAF excess（后者会把证据排错序——低估强 amp、高估弱/短 LOH、易中 ASE/抛硬币）：
#   - LLR_y(等位 LLR)：Numbat 已综合 细胞数×SNP数×偏离 + within-sample 正常参考 → 主闸
#   - n_snps≥ : 防抛硬币(ADO)   ·  seg_length≥ : 防 ASE/印记(须臂级跨度)  ·  chr19 排除(伪影)
#   - n_cells : 软标注(CTC 稀少，LLR_y 已含)，仅低于阈值时打"小群"提示，不否决
# 分档：ALLELE_CONFIRMED(强 LLR_y) > ALLELE_SUPPORTED(弱 LLR_y/小群) > CHR19_ONLY > NONE。
# **NONE/WGD 等位静默 ≠ 不恶性**（BAF 物理上看不见平衡倍增）。
#
# 逐段表（report Page 7d 用）：每段 chrom/state/n_snps/跨度/LLR_y/档（纯 Numbat segs_consensus
# 统计场）。**不再**输出 per-cell pooled-BAF（会 washout 真 LOH + 显示全局相位偏移，误导）；
# 可视核查由内嵌 Numbat bulk_clones_final.png 承担。检测本体是 Numbat；本模块只做分档+上报。
# ADVISORY：不改 CNV_Verify_Status / 计数 / CTC 判定。阈值见 shared_thresholds.R。
# =============================================================================

.baf_chrom <- function(seg) {
  m <- regmatches(seg, regexpr("^([0-9]+|X|Y)", seg))
  if (length(m) == 0) seg else m
}

# 读终轮文件（迭代号最大，数字排序，非字典序）。
.numbat_terminal <- function(nb_dir, pattern) {
  fs <- list.files(nb_dir, pattern = pattern, full.names = TRUE)
  if (length(fs) == 0) return(NULL)
  it <- suppressWarnings(as.integer(sub(paste0("^.*_(\\d+)\\.tsv$"), "\\1", basename(fs))))
  fs[which.max(it)]
}

# 逐段表的空骨架（保证 NONE / 无数据 样本也写出 round3 schema，覆盖任何陈旧 CSV）。
.empty_baf_segs <- function() data.frame(
  chrom = character(0), seg = character(0), state = character(0),
  n_snps = integer(0), mb = numeric(0), llr_y = numeric(0), tier = character(0),
  stringsAsFactors = FALSE
)

compute_baf_imbalance_confirmation <- function(meta, sample_dir, config = NULL) {
  th <- baf_imbalance_thresholds(config)
  UNBAL <- c("amp", "del", "loh")
  empty <- list(verdict = "NO_ALLELE_DATA", segs = .empty_baf_segs(), best = NULL,
                n_strong = 0L, n_supported = 0L, n_chr19 = 0L,
                n_vt = 0L, low_cells = FALSE, n_cells_caveat = th$n_cells_caveat)
  if (is.null(sample_dir) || !nzchar(sample_dir)) return(empty)
  nb_dir <- file.path(sample_dir, "numbat")

  # ── 终轮 segs_consensus = 统计闸门 ───────────────────────────────────────────
  scf <- .numbat_terminal(nb_dir, "^segs_consensus_\\d+\\.tsv$")
  if (is.null(scf)) return(empty)
  sc <- tryCatch(utils::read.delim(scf, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(sc) || nrow(sc) == 0) return(empty)
  st_col <- if ("cnv_state_post" %in% names(sc)) "cnv_state_post" else "cnv_state"
  num <- function(col) if (col %in% names(sc)) suppressWarnings(as.numeric(sc[[col]])) else rep(NA_real_, nrow(sc))
  sc$.state <- sc[[st_col]]
  sc$.chrom <- as.character(sc$CHROM)
  sc$.llr_y <- num("LLR_y")
  sc$.nsnp  <- num("n_snps")
  sc$.start <- num("seg_start"); sc$.end <- num("seg_end")
  sc$.mb    <- (sc$.end - sc$.start) / 1e6
  sc$.segid <- as.character(sc$seg)   # Numbat seg 已含染色体号（如 "5b"）
  un <- sc[sc$.state %in% UNBAL, , drop = FALSE]

  # ── 肿瘤 / 正常 细胞集 + n_vt ────────────────────────────────────────────────
  bc <- if ("Barcode" %in% names(meta)) as.character(meta$Barcode) else rownames(meta)
  status <- if ("CNV_Verify_Status" %in% names(meta)) as.character(meta$CNV_Verify_Status) else rep(NA, length(bc))
  evc    <- if ("CNV_Evidence_Class" %in% names(meta)) as.character(meta$CNV_Evidence_Class) else rep(NA, length(bc))
  tum <- bc[which(status == "Verified_Tumor")]
  nor <- bc[which(status == "Refuted_Artifact" & evc == "No_CNV_Evidence")]
  n_vt <- length(tum)
  low_cells <- n_vt > 0 && n_vt < th$n_cells_caveat

  if (nrow(un) == 0) {
    return(list(verdict = "NONE", segs = .empty_baf_segs(), best = NULL, n_strong = 0L,
                n_supported = 0L, n_chr19 = 0L, n_vt = n_vt, low_cells = low_cells,
                n_cells_caveat = th$n_cells_caveat))
  }

  # 注：不再做 per-cell pooled-BAF（终轮 allele_post overlap-join）——该指标对真 LOH 会
  # washout、又会显示全局相位偏移，误导。等位证据直接采信 Numbat segs_consensus 的 LLR_y
  # （已含相位 + within-sample 正常参考，且对全局偏移 robust：平衡段 LLR_y 低）。可视核查
  # 改由内嵌 Numbat bulk_clones_final.png（per-cell 真 BAF 密度图）承担。

  # ── 每段定档（结构闸门：n_snps + 跨度 + 非 chr19；强弱按 LLR_y）──────────────
  is_chr19 <- un$.chrom %in% th$artifact_chroms
  pass_struct <- !is_chr19 & !is.na(un$.nsnp) & un$.nsnp >= th$n_snps_min &
                 !is.na(un$.mb) & un$.mb >= th$seg_mb_min
  un$tier <- ifelse(is_chr19, "chr19",
              ifelse(pass_struct & !is.na(un$.llr_y) & un$.llr_y >= th$llr_y_strong, "strong",
              ifelse(pass_struct & !is.na(un$.llr_y) & un$.llr_y >= th$llr_y_supported, "supported", "fail")))

  n_strong <- sum(un$tier == "strong"); n_supp <- sum(un$tier == "supported")
  n_chr19  <- sum(is_chr19 & !is.na(un$.llr_y) & un$.llr_y >= th$llr_y_supported)

  verdict <- if (n_strong > 0) "ALLELE_CONFIRMED"
             else if (n_supp > 0) "ALLELE_SUPPORTED"
             else if (n_chr19 > 0) "CHR19_ONLY"
             else "NONE"

  # 输出逐段表（按 LLR_y 降序）：Numbat 统计场（chrom/state/n_snps/跨度/LLR_y/档）
  ord <- order(-ifelse(is.na(un$.llr_y), -Inf, un$.llr_y))
  segs <- data.frame(
    chrom = un$.chrom[ord], seg = un$.segid[ord], state = un$.state[ord],
    n_snps = as.integer(un$.nsnp[ord]), mb = round(un$.mb[ord], 1),
    llr_y = round(un$.llr_y[ord], 1),
    tier = un$tier[ord], stringsAsFactors = FALSE
  )
  best_rows <- segs[segs$tier %in% c("strong", "supported"), , drop = FALSE]
  best <- if (nrow(best_rows) > 0) best_rows[1, ] else NULL

  list(verdict = verdict, segs = segs, best = best,
       n_strong = as.integer(n_strong), n_supported = as.integer(n_supp),
       n_chr19 = as.integer(n_chr19), n_vt = n_vt, low_cells = low_cells,
       n_cells_caveat = th$n_cells_caveat)
}

# 落盘 per-segment 表（一眼可核）。返回写出路径。
write_baf_imbalance_table <- function(baf, sample_dir, sid) {
  segs <- if (is.null(baf$segs)) .empty_baf_segs() else baf$segs  # NONE/无数据也写出新 schema，覆盖陈旧 CSV
  proc <- file.path(sample_dir, "processed")
  if (!dir.exists(proc)) dir.create(proc, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(proc, paste0(sid, "_baf_imbalance.csv"))
  utils::write.csv(segs, out, row.names = FALSE)
  out
}
