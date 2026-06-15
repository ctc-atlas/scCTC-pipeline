# R/07_run_aucell.R — V12 §4.3 (downstream AUCell phenotype profiling, R)
# AUCell on Observation cells: deep phenotyping (CEC vs CAML vs epidermal contamination) and,
# within phagocytic macrophage-like cells, tumor subclone signature burden for subtype proportion hints.

suppressPackageStartupMessages({
  library(Seurat)
  library(AUCell)
  library(ggplot2)
})

source("scripts/init_pipeline.R")

build_aucell_gene_sets <- function(v10_log) {
  mono_mac_markers <- config$infercnv_baseline$mono_mac_markers %||% character(0)
  epithelial_exclusion <- config$infercnv_baseline$epithelial_exclusion %||% character(0)
  tumor_subclones <- config$aucell$tumor_subclones %||% list()
  if (length(mono_mac_markers) == 0) {
    v10_log$warning("config$infercnv_baseline$mono_mac_markers is empty; AUCell myeloid modules may be incomplete.")
  }
  if (length(epithelial_exclusion) == 0) {
    v10_log$warning("config$infercnv_baseline$epithelial_exclusion is empty; AUCell epithelial modules may be incomplete.")
  }

  # Curated gene sets + YAML tumor_subclones: ranks are built once, AUC computed per module.
  gene_sets <- list(
    CAML_Base = c(mono_mac_markers, epithelial_exclusion, "PTPRC"), # Co-expression
    Macrophage_Myeloid = mono_mac_markers,
    Epithelial_Core = epithelial_exclusion,
    Endothelial_CEC = c("PECAM1", "VWF", "CD34", "CDH5", "ENG"),
    Epidermal_Contam = c("KRT10", "KRT1", "KRT14", "IVL", "LOR"),
    Leukocyte_PBMC = c("PTPRC", "CD3D", "CD19", "NCAM1")
  )

  # V14 §Epic5 SCLC 四大转录亚型基因集
  # 文献: Rudin et al. Nat Rev Cancer 2019 (四分类系统); Gay et al. Cancer Cell 2021 (SCLC-I/Y 可塑性)
  # AUCell 仅用于表型描述层，不参与身份门控。
  # B1: 移除 GFI1（中性粒细胞主调控因子，外周血大量表达 -> 海量 FP）
  # B2: 移除 VIM/FN1（单核/血小板高表达 -> FP）
  sclc_subtype_sets <- list(
    SCLC_A = c("FOXA2", "NKX2-1", "PROX1", "SEZ6", "ISL1", "RET", "CALCA",
               "INSM1", "CHGA", "SYP"),
    SCLC_N = c("NHLH1", "SEMA6A", "NTNG2", "CHRNA3", "LSAMP", "NTRK2", "MYC",
               "NEUROD2"),
    SCLC_P = c("POU2F3", "AVIL", "CHAT", "SOX9", "ASCL2", "POU2AF2", "DCLK1", "TRPM5"),
    SCLC_Y = c("YAP1", "WWTR1", "CTGF", "CYR61", "CAV1", "REST", "ITGAV", "AXL")
  )

  all_sets <- c(gene_sets, tumor_subclones, sclc_subtype_sets)
  Filter(function(x) length(unlist(x)) > 0, all_sets)
}

run_aucell_profiling <- function(sample_info) {
  sid <- sample_info$id
  env <- init_sample(sid, "M07_AUCell")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  v10_log$info("Executing Massive AUCell Phenotyping...")

  obj_file <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))

  if (!file.exists(obj_file)) {
    v10_log$error("Missing normalized object")
    return()
  }

  sobj <- readRDS(obj_file)

  meta_file <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))
  if (!file.exists(meta_file)) {
    v10_log$error(sprintf("[%s] Missing metadata file: %s; step 04 may have failed.", sid, meta_file))
    return()
  }
  ref_meta <- read.csv(meta_file, row.names = 1)

  obs_cells <- rownames(ref_meta)[ref_meta$Class == "Observation"]
  if (length(obs_cells) == 0) {
    v10_log$warning(sprintf("[%s] No Observation cells; AUCell skipped.", sid))
    return()
  }

  sobj_obs <- subset(sobj, cells = obs_cells)
  counts <- GetAssayData(sobj_obs, assay = "RNA", layer = "counts")

  v10_log$info(sprintf("Building AUCell Rankings for %d Candidate Cells...", ncol(counts)))
  cells_rankings <- AUCell_buildRankings(counts, plotStats = FALSE, verbose = FALSE)

  v10_log$info("Calculating AUC Scores across all Diagnostic & Subclonal Modules...")
  tumor_subclones <- config$aucell$tumor_subclones %||% list()
  all_sets <- build_aucell_gene_sets(v10_log)
  if (length(all_sets) == 0) {
    v10_log$error("No non-empty AUCell gene sets are configured; skipping AUCell profiling.")
    return()
  }
  cells_AUC <- AUCell_calcAUC(all_sets, cells_rankings, aucMaxRank = ceiling(nrow(counts) * 0.05), verbose = FALSE)

  auc_matrix <- getAUC(cells_AUC)

  # Add scores back to subset object
  for (sig in rownames(auc_matrix)) {
    sobj_obs <- AddMetaData(sobj_obs, metadata = auc_matrix[sig, ], col.name = paste0("AUC_", sig))
  }

  # Per-signature adaptive quantiles: separates enriched tails from background on each run.
  v10_log$info("Broad population identification (sample-specific AUC quantile cutoffs):")

  get_auc_safe <- function(sig_name) {
    if (sig_name %in% rownames(auc_matrix)) {
      return(auc_matrix[sig_name, ])
    }
    return(rep(0, ncol(auc_matrix)))
  }

  mac_q <- quantile(get_auc_safe("Macrophage_Myeloid"), 0.90)
  epi_q <- quantile(get_auc_safe("Epithelial_Core"), 0.95)
  cec_q <- quantile(get_auc_safe("Endothelial_CEC"), 0.95)
  epi_contam_q <- quantile(get_auc_safe("Epidermal_Contam"), 0.95)

  is_mac <- get_auc_safe("Macrophage_Myeloid") > max(0.10, mac_q)
  is_epi <- get_auc_safe("Epithelial_Core") > max(0.02, epi_q)

  is_classic_caml <- is_mac & is_epi

  # Check for tumor subclonal expression across all cells
  available_subclones <- intersect(names(tumor_subclones), rownames(auc_matrix))
  if (length(available_subclones) > 0) {
    tumor_burden_max <- apply(auc_matrix[available_subclones, , drop = FALSE], 2, max)
  } else {
    tumor_burden_max <- rep(0, ncol(auc_matrix))
  }

  # KRT-independent CAML: Macrophage lacking epithelial markers but showing oncogenic target burden
  is_krt_indep_caml <- is_mac & !is_epi & (tumor_burden_max > 0.01) # Small burden threshold to filter deep noise

  is_cec <- get_auc_safe("Endothelial_CEC") > max(0, cec_q) & !is_classic_caml & !is_krt_indep_caml
  is_epidermal <- get_auc_safe("Epidermal_Contam") > max(0, epi_contam_q)

  sobj_obs$Final_Identity <- "Background Leukocyte/Unassigned"
  sobj_obs$Final_Identity[is_epidermal] <- "Epidermal Needle Contaminant"
  sobj_obs$Final_Identity[is_cec] <- "Circulating Endothelial Cell (CEC)"
  sobj_obs$Final_Identity[is_krt_indep_caml] <- "KRT-Indep Tumor-Phagocytic Macrophage"
  sobj_obs$Final_Identity[is_classic_caml] <- "Classic CAML (Macrophage+Epithelial)"

  v10_log$info(sprintf("Classic CAMLs (Macrophage + Epithelial) : %d cells", sum(is_classic_caml)))
  v10_log$info(sprintf("KRT-Indep CAMLs (Macrophage + Oncogenes): %d cells", sum(is_krt_indep_caml)))
  v10_log$info(sprintf("CECs (Endothelial enriched)             : %d cells", sum(is_cec)))
  v10_log$info(sprintf("Epidermal Contaminants (KRT1/10+)       : %d cells", sum(is_epidermal)))

  # Argmax subclone AUC among CAMLs: which engulfed program dominates (not absolute purity).
  total_camls <- is_classic_caml | is_krt_indep_caml
  if (sum(total_camls) > 0) {
    v10_log$info("Subclonal Tumor Phagocytosis Profiling WITHIN ALL CAMLs:")
    caml_cells <- colnames(sobj_obs)[total_camls]

    if (length(available_subclones) > 0) {
      caml_aucs <- auc_matrix[available_subclones, caml_cells, drop = FALSE]
      max_subclone <- apply(caml_aucs, 2, function(x) if (any(x > 0.01)) available_subclones[which.max(x)] else "Unclassified_or_EMT")
    } else {
      max_subclone <- rep("Unclassified_or_EMT", length(caml_cells))
    }

    dist <- table(max_subclone)
    for (n in names(dist)) {
      v10_log$info(sprintf("Phagocytosed %-20s Profile: %d CAMLs (%.1f%%)", n, dist[n], 100 * dist[n] / length(caml_cells)))
    }

    df_camls <- data.frame(
      Barcode = caml_cells,
      Type = sobj_obs$Final_Identity[total_camls],
      Predicted_Phagocytosed_Tumor = max_subclone
    )
    write.csv(df_camls, file.path(sample_dir, "processed", paste0(sid, "_CAML_subclones.csv")), row.names = FALSE)
  }

  # Save the full identity mapping for the Observation cells
  df_ident <- data.frame(Barcode = obs_cells, Identity = sobj_obs$Final_Identity)
  write.csv(df_ident, file.path(sample_dir, "processed", paste0(sid, "_aucell_identities.csv")), row.names = FALSE)

  v10_log$info("Dispatched AUCell profiling phenotypes.")
}

for (s in config$samples) {
  run_aucell_profiling(s)
}

cat("\n[07_run_aucell] V12 §4.3 AUCell profiling complete.\n")
