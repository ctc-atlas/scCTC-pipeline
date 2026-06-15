# =============================================================================
# scripts/audit/confirmed_diploid_evidence.R
# -----------------------------------------------------------------------------
# 地基：confirmed-diploid 证据表（便宜版，advisor 2026-06-05 指导——先建 80%）
# 健康 donor ref 细胞的二倍体资格主要由非循环、廉价信号决定（不碰 df_allele/BAF；
# BAF 是患者 ref 细胞才需要的，defer）：
#   donor-role(健康) + hard-marker 阴(无上皮/瘤标) + QC pass + 谱系置信(Ref_* 标签)
# 产出 per-cell 证据 + per platform×chip×lineage rollup（喂平台匹配 ref 构建）。
# 然后**看**：健康 ref 细胞还有没有 BAF 才能解的残留歧义；若无 → BAF defer。
#
# 用法: ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/confirmed_diploid_evidence.R [SID ...]
# =============================================================================
suppressMessages({ library(Seurat); library(Matrix); source("R/report/sample_provenance.R") })
say <- function(...) message(sprintf(...))

# 上皮/瘤 hard marker（WBC ref 细胞应全阴）
HARD_MARKERS <- c("EPCAM","KRT8","KRT18","KRT19","KRT7","KRT17","CDH1","MUC1","ELF3","KRT5")
# QC 门槛
NFEATURE_MIN <- 200; MITO_MAX <- 15; DOUBLET_MAX <- 0.25
HARDMARK_MIN_GENES <- 2   # 检出 ≥2 个上皮标记 = hard-marker 阳(可疑)

# 默认健康样本集（跨 platform×chip，喂平台匹配 ref）
DEFAULT <- c(
  # droplet×Q115 健康(RM 配对 -1/-3) + microwell×Q115(-2/-4)
  "RM260316-1","RM260316-2","RM260317-1","RM260317-2",
  "RM260318-1","RM260318-2","RM260318-3","RM260318-4",
  "RM260323-1","RM260323-2","RM260323-3","RM260323-4",
  "RM260324-1","RM260324-2","RM260324-3","RM260324-4",
  # microwell 健康 Q6(-1/-4)+Q115(-2/-3)
  "RM260506-1","RM260506-2","RM260506-3","RM260506-4",
  # droplet 其他芯片健康
  "WBC-20250616-2","WBC-20251124-1","WBC-20250821-3")

# 已知健康 donor 覆盖（用户 2026-06-04 确认）：修 resolver 把 microwell 配对版(RM*-2/-4)
# 错标成患者的 bug——它们与 droplet -1/-3 是同一健康 donor。
HEALTHY_OVERRIDE <- grepl("^RM2603(16|17|18|23|24)-[1-4]$|^RM260506-[1-4]$", DEFAULT)
HEALTHY_SIDS <- DEFAULT[HEALTHY_OVERRIDE]
snaps <- sort(Sys.glob("docs/snapshots/scRNA-seq-list-*.csv"), decreasing = TRUE)
prov1 <- function(sid){
  res <- list(platform_cn=NA, chip=NA, source=NA)
  for(v in unique(c(sid, gsub("_","-",sid)))) for(sp in snaps){
    p <- tryCatch(resolve_sample_provenance(v, snapshot_path=sp), error=function(e) NULL)
    if(!is.null(p) && !is.na(p$platform_cn %||% NA)) { res <- p; break } }
  if(sid %in% HEALTHY_SIDS) res$source <- "健康对照"   # 覆盖配对 microwell 误标
  res
}
plat <- function(p) if(is.na(p)) "unknown" else if(grepl("达普",p)) "droplet" else "microwell"
chipn <- function(c) if(is.na(c)||!nzchar(c)) "S5" else if(grepl("Q115",c)) "Q115" else if(grepl("Q6",c)) "Q6" else if(grepl("ficol",c,ignore.case=T)) "ficoll" else "S5"

args <- commandArgs(trailingOnly=TRUE); sids <- if(length(args)>0) args else DEFAULT
OUT <- file.path(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"),"_reference_atlas_audit", paste0("diploid_", format(Sys.time(),"%Y%m%d_%H%M%S")))
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

rows <- list()
for(sid in sids){
  f <- sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_normalized.rds"), sid, sid)
  if(!file.exists(f)){ say("[skip] %s", sid); next }
  p <- prov1(sid); pf <- plat(p$platform_cn); ch <- chipn(p$chip); src <- p$source %||% NA
  s <- readRDS(f); md <- s@meta.data
  is_ref <- grepl("^Ref_", md$InferCNV_Reference)
  if(!any(is_ref)) next
  bc <- colnames(s)[is_ref]
  cm <- GetAssayData(s, layer="counts")
  hg <- intersect(HARD_MARKERS, rownames(cm))
  hard_n <- if(length(hg)>0) Matrix::colSums(cm[hg, bc, drop=FALSE] >= 1) else rep(0, length(bc))
  m <- md[bc, ]
  qc_pass <- m$nFeature_RNA >= NFEATURE_MIN & (is.na(m$pct_counts_mt) | m$pct_counts_mt < MITO_MAX) &
             (is.na(m$Doublet_Score) | m$Doublet_Score < DOUBLET_MAX)
  hard_neg <- hard_n < HARDMARK_MIN_GENES
  eligible <- (src=="健康对照") & hard_neg & qc_pass    # 谱系置信由 Ref_* 标签已满足
  rows[[sid]] <- data.frame(sid=sid, platform=pf, chip=ch, donor_role=src,
    lineage=m$InferCNV_Reference, hard_marker_genes=hard_n, hard_neg=hard_neg,
    nFeature=m$nFeature_RNA, pct_mt=m$pct_counts_mt, doublet=m$Doublet_Score,
    qc_pass=qc_pass, eligible=eligible, stringsAsFactors=FALSE)
  say("[%s] %-9s %-6s %-8s Ref细胞=%d 合格=%d (hard阳=%d QC不过=%d)",
      sid, pf, ch, src, length(bc), sum(eligible), sum(!hard_neg), sum(!qc_pass))
}
d <- do.call(rbind, rows)
write.csv(d, file.path(OUT,"per_cell_diploid_evidence.csv"), row.names=FALSE)

# rollup: platform×chip×lineage(大类) → n_cells / n_eligible / n_donor
d$lin <- ifelse(grepl("Neutrophil",d$lineage),"Neutrophil",d$lineage)
agg <- aggregate(cbind(n_cells=1, n_eligible=as.integer(eligible)) ~ platform+chip+lin, data=transform(d, eligible=d$eligible), FUN=sum)
ndon <- aggregate(sid ~ platform+chip+lin, data=d[d$eligible,], FUN=function(x) length(unique(x)))
names(ndon)[4]<-"n_donor_elig"
roll <- merge(agg, ndon, all.x=TRUE); roll$n_donor_elig[is.na(roll$n_donor_elig)] <- 0
roll <- roll[order(roll$platform, roll$chip, -roll$n_eligible), ]
write.csv(roll, file.path(OUT,"rollup_platform_chip_lineage.csv"), row.names=FALSE)

say("\n=== 合格率 总览 ===")
say("总 Ref 细胞 %d，合格 %d (%.0f%%)；不合格原因：donor非健康 %d / hard阳 %d / QC不过 %d",
    nrow(d), sum(d$eligible), 100*mean(d$eligible),
    sum(d$donor_role!="健康对照",na.rm=T), sum(!d$hard_neg), sum(!d$qc_pass))
say("\n=== rollup（platform×chip×lineage：合格细胞/donor 数，喂平台匹配 ref）===")
print(roll[roll$n_eligible>0, c("platform","chip","lin","n_cells","n_eligible","n_donor_elig")], row.names=FALSE)
say("\n输出 → %s", OUT)
