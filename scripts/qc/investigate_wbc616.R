suppressPackageStartupMessages({library(Seurat); library(Matrix)})
sid <- "WBC-20250616-2"
obj <- readRDS(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_normalized.rds"), sid, sid))
md <- obj@meta.data
vr <- read.csv(sprintf(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/%s/processed/%s_Verified_Rare_Cells_R.csv"), sid, sid), row.names=1)
imm <- vr[grepl("Immune-Imprinted", vr$Final_Subtype), ]

cat("==========================================\n")
cat("(a) Are the 117 clone-2 + 91 clone-3 cells clustered?\n")
cat("==========================================\n")
imm_bc <- intersect(rownames(imm), rownames(md))
imm_md <- md[imm_bc, ]
imm$leiden <- md[imm_bc, "leiden"]
imm$Numbat_Clone <- vr[imm_bc, "Numbat_Clone"]
cat("Leiden cluster × Numbat clone:\n")
print(table(imm$leiden, imm$Numbat_Clone, dnn=c("leiden","clone")))

cat("\nAll cells in sample, leiden cluster sizes:\n")
print(sort(table(md$leiden), decreasing=TRUE))

cat("\n==========================================\n")
cat("(c) Identity_Hema_Imprint distribution: bimodal?\n")
cat("==========================================\n")
hi <- md$Identity_Hema_Imprint
cat(sprintf("All %d cells: median=%.3f, IQR=%.3f-%.3f, max=%.3f\n", nrow(md), median(hi), quantile(hi,0.25), quantile(hi,0.75), max(hi)))
cat(sprintf("Immune-Imprinted CNV+: median=%.3f, IQR=%.3f-%.3f\n",
    median(md[imm_bc, "Identity_Hema_Imprint"]),
    quantile(md[imm_bc, "Identity_Hema_Imprint"], 0.25),
    quantile(md[imm_bc, "Identity_Hema_Imprint"], 0.75)))

brks <- seq(0, 0.7, 0.05)
hbg <- hist(hi, breaks=brks, plot=FALSE)
hcnv <- hist(md[imm_bc, "Identity_Hema_Imprint"], breaks=brks, plot=FALSE)
cat("\nHema_Imprint histogram:\n")
cat("  bin  ");  cat(sprintf("%6.2f", hbg$mids), sep=" "); cat("\n")
cat("  all  ");  cat(sprintf("%6d", hbg$counts), sep=" "); cat("\n")
cat("  imm  ");  cat(sprintf("%6d", hcnv$counts), sep=" "); cat("\n")

cat("\n==========================================\n")
cat("(b/d) Clone 2 vs Clone 3 lineage assignment\n")
cat("==========================================\n")
vr$Barcode <- rownames(vr)
clone2 <- vr$Barcode[vr$Numbat_Clone == "2" & !is.na(vr$Numbat_Clone)]
clone3 <- vr$Barcode[vr$Numbat_Clone == "3" & !is.na(vr$Numbat_Clone)]
cat(sprintf("Clone 2 cells: %d, Clone 3 cells: %d\n", length(clone2), length(clone3)))
cat("\nClone 2 PanLeuko_Class:\n"); print(table(md[clone2, "PanLeuko_Class"]))
cat("\nClone 3 PanLeuko_Class:\n"); print(table(md[clone3, "PanLeuko_Class"]))
cat("\nClone 2 leiden:\n"); print(table(md[clone2, "leiden"]))
cat("\nClone 3 leiden:\n"); print(table(md[clone3, "leiden"]))

cat("\n==========================================\n")
cat("(d) Numbat segment boundaries (what's actually being called CNV+)\n")
cat("==========================================\n")
seg_file <- paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/WBC-20250616-2/numbat/segs_consensus_2.tsv")
if (!file.exists(seg_file)) {
  seg_file <- list.files(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/WBC-20250616-2/numbat/"),
                         pattern="^segs_consensus.*tsv$", full.names=TRUE)[1]
}
if (!is.na(seg_file) && file.exists(seg_file)) {
  cat(sprintf("Reading: %s\n", seg_file))
  segs <- read.table(seg_file, header=TRUE, sep="\t")
  print(segs[segs$cnv_state_post != "neu", ])
} else {
  # Try other format
  bulk <- read.table(gzfile(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/WBC-20250616-2/numbat/bulk_clones_final.tsv.gz")),
                     header=TRUE, sep="\t", quote="")
  non_neu <- bulk[bulk$cnv_state_post != "neu" & !is.na(bulk$cnv_state_post), ]
  if (nrow(non_neu) > 0) {
    segs <- unique(non_neu[, c("sample","CHROM","seg","seg_start","seg_end","cnv_state_post","Z_cnv","LLR","n_genes","n_snps","p_amp","p_del","p_bamp","p_bdel")])
    print(segs)
  }
}
