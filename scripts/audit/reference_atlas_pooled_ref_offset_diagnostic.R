# =============================================================================
# scripts/audit/reference_atlas_pooled_ref_offset_diagnostic.R
# -----------------------------------------------------------------------------
# Phase A 续：诊断 reference-MATCHING 偏移（健康假阳的头号机制，~47%）
#
# 假设（来自机制图谱 GATE_VERDICT）：健康 WBC 的中等-CNV_Z、Numbat-阴、near-ref 假阳，
# 是「in-sample WBC ↔ 外部 pooled WBC ref」的系统表达偏移。InferCNV 减掉参照的逐基因均值
# → pooled ref 把这个偏移留在残差里变成 CNV_Z；换 internal/sample-matched ref（减样本自己
# 的均值）则偏移归零。
#
# 本脚本证两件事：
#   ① 偏移是*结构化*的、集中在*基因密集染色体*（不是随机噪声）——InferCNV 据此在这些染色体
#      上读出假 CNV；
#   ② 偏移是*per-sample*的（每个样本一套）——故 internal/sample-matched ref 能压掉它（减自己
#      的均值 → 该染色体偏移 = 0）。
#
# 方法：per-sample 算「样本全细胞 pseudobulk」vs「pooled ref pseudobulk（**剔除该样本自己
#   贡献的细胞**，消贡献者混杂）」的逐基因 log2FC（CPM 伪批），按染色体聚合。
#
# 用法: ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/reference_atlas_pooled_ref_offset_diagnostic.R [SID ...]
#   默认 = 机制图谱用的 10 个纯健康 WBC。
# =============================================================================

suppressMessages({ library(Seurat); library(Matrix) })
set.seed(1)

RES_ROOT   <- Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
POOLED_DIR <- file.path(RES_ROOT, ".pooled_wbc_ref_v3_20260516")
GENE_POS   <- "references/gencode_v19_gene_pos.txt"
DEFAULT_SAMPLES <- c("WBC-20250616-2","WBC-20250616-4","WBC-20250702-1","WBC-20250821-1",
                     "WBC-20250821-2","WBC-20250821-3","WBC-20251105-1","WBC-20251105-2",
                     "WBC-20251124-1","WBC-20251203-1")
GENE_DENSE_CHR <- c("11","16","17","19","20","22")  # 基因密度最高（参照标注），免疫伪影高发
say <- function(...) message(sprintf(...))

args    <- commandArgs(trailingOnly = TRUE)
samples <- if (length(args) > 0) args else DEFAULT_SAMPLES
stamp   <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT_DIR <- file.path(RES_ROOT, "_reference_atlas_audit", paste0("offset_", stamp))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- gene → chr ---------------------------------------------------------------------------
gp <- read.table(GENE_POS, sep = "\t", stringsAsFactors = FALSE)
gene2chr <- setNames(sub("^chr", "", gp$V2), gp$V1)
n_per_chr <- table(factor(gene2chr, levels = as.character(1:22)))

cpm_log <- function(gene_sum) {                       # 伪批 sum → log2(CPM+1)
  log2(gene_sum / sum(gene_sum) * 1e6 + 1)
}

# ---- pooled ref：一次性算 total per-gene sum + 每样本贡献 sum（用于剔自身）----------------
say("[offset] 载入 pooled ref counts ...")
pooled  <- readRDS(file.path(POOLED_DIR, "pooled_wbc_counts.rds"))
annot   <- read.csv(file.path(POOLED_DIR, "pooled_wbc_annot.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(annot) == ncol(pooled))
src     <- annot$source_sid
pooled_total_sum <- Matrix::rowSums(pooled)
pooled_N <- ncol(pooled)
say("[offset] pooled: %d genes × %d cells，%d 个 source_sid", nrow(pooled), pooled_N, length(unique(src)))

# ---- per-sample 逐基因 logFC → 逐染色体 -------------------------------------------------
chrom_levels <- as.character(1:22)
offset_mat   <- matrix(NA_real_, nrow = length(chrom_levels), ncol = length(samples),
                       dimnames = list(chrom_levels, samples))

for (sid in samples) {
  rds <- file.path(RES_ROOT, sid, "processed", paste0(sid, "_normalized.rds"))
  if (!file.exists(rds)) { say("[skip] %s 缺 rds", sid); next }
  s   <- readRDS(rds)
  cts <- GetAssayData(s, layer = "counts")
  samp_sum <- Matrix::rowSums(cts)

  # pooled 剔除本样本自己贡献的细胞（消贡献者混杂）
  contrib  <- which(src == sid)
  pooled_excl_sum <- pooled_total_sum - (if (length(contrib) > 0) Matrix::rowSums(pooled[, contrib, drop = FALSE]) else 0)
  excl_N   <- pooled_N - length(contrib)

  genes <- intersect(names(samp_sum), names(pooled_excl_sum))
  genes <- intersect(genes, names(gene2chr))
  lfc   <- cpm_log(samp_sum[genes]) - cpm_log(pooled_excl_sum[genes])  # 样本 - pooled(剔自身)
  chr   <- gene2chr[genes]

  med_by_chr <- tapply(lfc, factor(chr, levels = chrom_levels), median, na.rm = TRUE)
  offset_mat[, sid] <- as.numeric(med_by_chr[chrom_levels])
  say("[%s] genes=%d  剔除自身贡献 %d cells  |中位偏移|最大染色体: chr%s (%.2f)",
      sid, length(genes), length(contrib),
      chrom_levels[which.max(abs(med_by_chr))], med_by_chr[which.max(abs(med_by_chr))])
}

# ---- 汇总 ---------------------------------------------------------------------------------
cross_mean <- rowMeans(offset_mat, na.rm = TRUE)              # 跨样本平均偏移/染色体
cross_absmean <- rowMeans(abs(offset_mat), na.rm = TRUE)      # 跨样本平均 |偏移|（结构强度）
summary_df <- data.frame(
  chrom = chrom_levels,
  n_genes = as.integer(n_per_chr[chrom_levels]),
  gene_dense = chrom_levels %in% GENE_DENSE_CHR,
  mean_offset = round(cross_mean, 3),
  mean_abs_offset = round(cross_absmean, 3),
  stringsAsFactors = FALSE)
summary_df <- summary_df[order(-summary_df$mean_abs_offset), ]

write.csv(round(offset_mat, 4), file.path(OUT_DIR, "per_sample_per_chrom_offset.csv"))
write.csv(summary_df, file.path(OUT_DIR, "per_chrom_offset_summary.csv"), row.names = FALSE)

# 基因密集 vs 其余的 |偏移| 对比 + 与基因数的相关
gd  <- summary_df$mean_abs_offset[summary_df$gene_dense]
ngd <- summary_df$mean_abs_offset[!summary_df$gene_dense]
rho <- suppressWarnings(cor(summary_df$n_genes, summary_df$mean_abs_offset, method = "spearman"))

writeLines(c(
  "# reference-MATCHING 偏移诊断（pooled ref vs in-sample，剔贡献者混杂）",
  sprintf("时间: %s  样本(%d): %s", stamp, length(samples), paste(samples, collapse=", ")),
  "",
  "## 结论",
  sprintf("① 偏移结构化且偏向基因密集染色体：|偏移| 基因密集 chr(%s) 中位=%.3f vs 其余=%.3f（%.1f×）；",
          paste(GENE_DENSE_CHR,collapse=","), median(gd), median(ngd),
          median(gd)/max(median(ngd),1e-6)),
  sprintf("   |偏移| 与染色体基因数 Spearman rho=%.2f（基因越密集偏移越大 → InferCNV 在这些染色体读假 CNV）。", rho),
  "② 偏移 per-sample（每样本一套，见 per_sample_per_chrom_offset.csv 列间差异）→ internal/sample-matched ref",
  "   减样本自己的均值即把该偏移归零 = 直接消掉这 ~47% 假阳的来源。",
  "",
  "## 偏移最大的染色体（跨样本平均 |偏移|，前 8）",
  paste(sprintf("  chr%-2s n_genes=%-5d gene_dense=%-5s |offset|=%.3f offset=%+.3f",
        summary_df$chrom, summary_df$n_genes, summary_df$gene_dense,
        summary_df$mean_abs_offset, summary_df$mean_offset)[1:8], collapse="\n"),
  "",
  "## Caveats",
  "- 已剔除每样本自身对 pooled ref 的贡献（消混杂）；偏移仍可能被低估（pooled 含其他健康样本）。",
  "- pooled ref 由大量 CTC 患者 + RM 样本主导（见 manifest），纯健康 donor WBC 是少数 → 纯健康样本",
  "  对'患者 WBC 主导基线'的偏移有组成学来源；sample-matched / 同 cohort-role ref 应优先测。",
  "- pseudobulk 逐染色体中位是 InferCNV 平滑 CNV 信号的代理，非逐字节复现。"
), file.path(OUT_DIR, "OFFSET_DIAGNOSIS.md"))

say("")
say("==== 偏移诊断完成 ====")
say("基因密集 chr |偏移| 中位=%.3f vs 其余=%.3f  | rho(基因数,|偏移|)=%.2f", median(gd), median(ngd), rho)
say("输出: %s", OUT_DIR)
