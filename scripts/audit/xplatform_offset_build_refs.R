# =============================================================================
# scripts/audit/xplatform_offset_build_refs.R
# -----------------------------------------------------------------------------
# 跨平台偏移实验：为 leave-one-donor-out 测样构建 3 个参照（counts.rds + annot.csv），
# 喂给 R/05 的 infercnv.pooled_wbc_ref_path 自定义参照接口。
#   A: same-platform   (microwell 健康，其他 donor)
#   B: cross-platform  (droplet   健康，其他 donor)
#   C: cross-platform-depth-matched (droplet 下采样到测样 microwell 深度)
# 同一批 test 细胞分别对 A/B/C 打分 → 比 CNV+ 假阳，并把 B−C 差归给"深度"、C−A 差归给"平台生物学"。
#
# 用法: ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/xplatform_offset_build_refs.R \
#         <out_root> <target_depth> <mw_donor_sids,comma> <dp_donor_sids,comma>
# =============================================================================
suppressMessages({ library(Seurat); library(Matrix) })
set.seed(42)
CAP <- 200  # 每组每样本细胞上限（同 R/10 max_per_group_per_sample）
say <- function(...) message(sprintf(...))

a <- commandArgs(trailingOnly = TRUE)
OUT_ROOT <- a[[1]]; TARGET_DEPTH <- as.numeric(a[[2]])
MW <- strsplit(a[[3]], ",")[[1]]; DP <- strsplit(a[[4]], ",")[[1]]
dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# 收集某组样本的 Ref_* 细胞 raw counts + annot（barcode 加样本前缀）
collect <- function(sids) {
  cts_list <- list(); ann_list <- list()
  for (sid in sids) {
    s <- readRDS(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_normalized.rds"), sid, sid))
    md <- s@meta.data
    ref <- grepl("^Ref_", md$InferCNV_Reference)
    if (!any(ref)) next
    grp <- md$InferCNV_Reference[ref]; bc <- colnames(s)[ref]
    # 每组 cap
    keep <- unlist(lapply(split(seq_along(bc), grp), function(ix) if (length(ix) > CAP) sample(ix, CAP) else ix))
    bc <- bc[keep]; grp <- grp[keep]
    cm <- GetAssayData(s, layer = "counts")[, bc, drop = FALSE]
    colnames(cm) <- paste0(sid, "::", bc)
    cts_list[[sid]] <- cm
    ann_list[[sid]] <- data.frame(barcode = colnames(cm), group = grp, stringsAsFactors = FALSE)
  }
  genes <- Reduce(intersect, lapply(cts_list, rownames))
  list(counts = do.call(cbind, lapply(cts_list, function(m) m[genes, ])),
       annot = do.call(rbind, ann_list))
}

# 下采样到目标深度（每细胞 UMI 多项式下采样）
downsample <- function(mat, target) {
  tot <- Matrix::colSums(mat)
  keep <- tot > target
  mat <- as.matrix(mat)
  for (j in which(keep)) {
    p <- mat[, j] / tot[j]
    mat[, j] <- rmultinom(1, size = round(target), prob = p)[, 1]
  }
  Matrix::Matrix(mat, sparse = TRUE)
}

write_ref <- function(name, counts, annot) {
  d <- file.path(OUT_ROOT, name); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  saveRDS(counts, file.path(d, "pooled_wbc_counts.rds"))
  write.csv(annot, file.path(d, "pooled_wbc_annot.csv"), row.names = FALSE)
  say("[%s] %d genes × %d cells；组: %s", name, nrow(counts), ncol(counts),
      paste(sprintf("%s=%d", names(table(annot$group)), table(annot$group)), collapse=" "))
}

say("== A: same-platform microwell == (%s)", paste(MW, collapse=","))
A <- collect(MW); write_ref("A_microwell", A$counts, A$annot)

say("== B: cross-platform droplet == (%s)", paste(DP, collapse=","))
B <- collect(DP)
genesAB <- intersect(rownames(A$counts), rownames(B$counts))  # 统一基因集，公平
write_ref("B_droplet", B$counts[genesAB, ], B$annot)
write_ref("A_microwell", A$counts[genesAB, ], A$annot)  # 重写 A 用同基因集

say("== C: cross-platform droplet 下采样到 %.0f == ", TARGET_DEPTH)
Cc <- downsample(B$counts[genesAB, ], TARGET_DEPTH)
write_ref("C_droplet_depthmatched", Cc, B$annot)

say("完成 → %s", OUT_ROOT)
