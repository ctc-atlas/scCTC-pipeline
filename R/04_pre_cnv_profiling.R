# R/04_pre_cnv_profiling.R — V12 pre-CNV profiling (observation-cell QC / phenotype priors)
# Contrasts InferCNV reference vs Observation cells: pan-cancer epithelial/endothelial signals and
# configurable therapy-relevant marker footprints, to inform QC and metadata veto before CNV.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

source("scripts/init_pipeline.R")

run_profiling <- function(sample_info) {
  sid <- sample_info$id
  env <- init_sample(sid, "M04_PreCNV")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  v10_log$info("Initiating Pre-CNV Malignancy Profiling...")

  obj_file <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  meta_file <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))

  if (!file.exists(obj_file) || !file.exists(meta_file)) {
    v10_log$error("Required normalized object or reference metadata not found.")
    return()
  }

  sobj <- readRDS(obj_file)
  ref_meta <- read.csv(meta_file, row.names = 1)

  # Align Seurat cells to inferCNV reference sheet (same barcode order as CNV step).
  sobj$InferCNV_Class <- ref_meta[colnames(sobj), "Class"]
  class_dist <- table(sobj$InferCNV_Class)
  obs_count <- unname(class_dist["Observation"])
  if (is.na(obs_count)) obs_count <- 0L

  # Total counts breakdown
  v10_log$info(sprintf("Baseline assigned cells: %d", sum(class_dist) - obs_count))

  # Define markers
  epi_markers <- config$infercnv_baseline$epithelial_exclusion
  endo_markers <- c("PECAM1", "VWF", "CD34", "CDH5")
  cancer_receptor_markers <- unlist(config$doublet_rescue$absolute_tumor_markers, use.names = FALSE)
  cd45_marker <- c("PTPRC")
  krt10_marker <- c("KRT10")

  # Safe intersection with RNA assay features
  DefaultAssay(sobj) <- "RNA"
  epi_genes <- intersect(epi_markers, rownames(sobj))
  endo_genes <- intersect(endo_markers, rownames(sobj))
  rec_genes <- intersect(cancer_receptor_markers, rownames(sobj))
  cd45_genes <- intersect(cd45_marker, rownames(sobj))
  krt10_genes <- intersect(krt10_marker, rownames(sobj))
  layer_data <- GetAssayData(sobj, assay = "RNA", layer = "data")

  # Helper to aggregate log-norm expression
  calc_score <- function(genes) {
    if (length(genes) == 0) {
      return(rep(0, ncol(sobj)))
    }
    if (length(genes) == 1) {
      return(layer_data[genes, ])
    }
    return(colMeans(layer_data[genes, ]))
  }

  sobj$Epithelial_Score <- calc_score(epi_genes)
  sobj$Endothelial_Score <- calc_score(endo_genes)
  sobj$CD45_Score <- calc_score(cd45_genes)
  sobj$KRT10_Score <- calc_score(krt10_genes)

  # Only Observation barcodes are candidate tumor / CTC-like targets; refs excluded from these rates.
  obs_cells <- colnames(sobj)[sobj$InferCNV_Class == "Observation"]
  num_obs <- length(obs_cells)

  v10_log$info(sprintf("Deep Profiling %d 'Observation' Target Candidates.", num_obs))
  if (num_obs == 0) {
    v10_log$warning("No Observation cells; skipping pre-CNV profiling.")
    return()
  }

  # LogNorm scale: permissive cutoff flags weak epithelial programs without hard zeroing.
  is_epi <- sobj$Epithelial_Score[obs_cells] > 0.1
  
  # CEC: strong endothelial genes with leukocyte/platelet/RBC markers absent (reduces false CTC).
  endo_g <- intersect(unlist(config$infercnv_baseline$endothelial_markers), rownames(layer_data))
  if (length(endo_g) == 0) endo_max <- rep(0, length(obs_cells)) else if (length(endo_g) == 1) endo_max <- as.vector(layer_data[endo_g, obs_cells]) else endo_max <- as.vector(apply(as.matrix(layer_data[endo_g, obs_cells, drop=FALSE]), 2, max))
  
  chk_zero <- function(genes) {
      gs <- intersect(genes, rownames(layer_data))
      if(length(gs) == 0) return(rep(TRUE, length(obs_cells)))
      if(length(gs) == 1) return(as.vector(layer_data[gs, obs_cells]) == 0)
      return(as.vector(colMeans(layer_data[gs, obs_cells, drop=FALSE])) == 0)
  }
  
  leuko_zero <- chk_zero(unlist(config$infercnv_baseline$leukocyte_exclusion))
  plat_zero <- chk_zero(unlist(config$infercnv_baseline$platelet_exclusion))
  rbc_zero <- chk_zero(unlist(config$infercnv_baseline$erythrocyte_exclusion))
  
  is_endo <- (endo_max > 0.5) & leuko_zero & plat_zero & rbc_zero
  is_cd45 <- sobj$CD45_Score[obs_cells] > 0.1
  is_krt10 <- sobj$KRT10_Score[obs_cells] > 0.1

  v10_log$info(sprintf("Putative Epithelial (EpCAM/KRT+): %d cells (%.1f%%)", sum(is_epi), 100 * sum(is_epi) / num_obs))
  v10_log$info(sprintf("Putative Endothelial (CD34/VWF+): %d cells (%.1f%%)", sum(is_endo), 100 * sum(is_endo) / num_obs))
  v10_log$info(sprintf("Putative Leukocyte Contaminant (CD45+): %d cells (%.1f%%)", sum(is_cd45), 100 * sum(is_cd45) / num_obs))
  v10_log$info(sprintf("Putative Skin Contaminant (KRT10+): %d cells (%.1f%%) [Overlap with Epithelial: %d]", sum(is_krt10), 100 * sum(is_krt10) / num_obs, sum(is_epi & is_krt10)))

  v10_log$info("Absolute Organ/Tumor Markers in 'Observation' Candidates:")

  has_target <- rep(FALSE, num_obs)

  rec_stats <- list()
  for (gene in rec_genes) {
    expr <- layer_data[gene, obs_cells]
    pos_cells <- sum(expr > 0) # any expression at all
    has_target <- has_target | (expr > 0)

    if (pos_cells > 0) {
      v10_log$info(sprintf("Marker %-8s Positive Cells: %d (%.2f%%)", gene, pos_cells, 100 * pos_cells / num_obs))
    }
    rec_stats[[gene]] <- pos_cells
  }

  v10_log$info(sprintf("Total Observation Cells expressing AT LEAST ONE Specific Tumor Antigen: %d (%.1f%%)", sum(has_target), 100 * sum(has_target) / num_obs))

  # Consolidate stats for disk
  df_stats <- data.frame(
    Sample = sid,
    Total_Cells = ncol(sobj),
    Healthy_Baseline_Cells = sum(class_dist) - obs_count,
    Observation_Cells = num_obs,
    Epithelial_Candidates = sum(is_epi),
    Endothelial_Candidates = sum(is_endo),
    CD45_Positive_Candidates = sum(is_cd45),
    KRT10_Skin_Contaminants = sum(is_krt10),
    Target_Receptor_Positive = sum(has_target)
  )

  write.csv(df_stats, file = file.path(sample_dir, "processed", paste0(sid, "_pre_cnv_stats.csv")), row.names = FALSE)
  
  # Remove barcodes that would poison CNV reference geometry (skin spike-in, high doublet score).
  artifact_mask <- is_krt10
  if("Doublet_Score" %in% colnames(sobj@meta.data)) {
      thr <- config$thresholds %||% list()
      doublet_thr <- thr$doublet_score %||% 0.25
      artifact_mask <- artifact_mask | (sobj$Doublet_Score[obs_cells] > doublet_thr)
  }
  artifact_bcs <- obs_cells[artifact_mask]
  v10_log$warning(sprintf("Eradicating %d absolute artifacts (KRT10+ or Doublet) from downstream arrays.", length(artifact_bcs)))
  
  clean_meta <- ref_meta[!(rownames(ref_meta) %in% artifact_bcs), , drop=FALSE]
  write.csv(clean_meta, file = meta_file, quote=FALSE)
  v10_log$info(sprintf("Saved sterilized InferCNV metadata (%d valid observation targets remain).", sum(clean_meta$Class == "Observation")))

  # Visualization
  plot_dir <- file.path(sample_dir, "plots")

  # Add metadata back into object for plotting
  sobj$Candidate_Type <- "Unclassified / Background"

  # For priority mapping
  sobj$Candidate_Type[obs_cells[is_endo]] <- "Suspicious Endothelial (CEC)"
  sobj$Candidate_Type[obs_cells[is_epi]] <- "Suspicious Epithelial (CTC)"
  sobj$Candidate_Type[obs_cells[has_target]] <- "Suspicious Driver Expressor"

  # Emphasize Driver > Epithelial > Endothelial > Background
  sobj$Candidate_Type <- factor(sobj$Candidate_Type, levels = c(
    "Unclassified / Background", "Suspicious Endothelial (CEC)",
    "Suspicious Epithelial (CTC)", "Suspicious Driver Expressor"
  ))

  if ("umap_rna" %in% names(sobj@reductions)) {
      p1 <- DimPlot(sobj,
        reduction = "umap_rna", group.by = "Candidate_Type",
        cols = c("lightgrey", "green", "orange", "red"), pt.size = 1
      ) +
        ggtitle("Malignant Candidates Landscape")

      ggsave(file.path(plot_dir, "UMAP_Malignant_Candidates.pdf"), p1, width = 8, height = 5)
  }
  v10_log$info("Saved statistics array and visual diagnostic topology.")
}

for (s in config$samples) {
  run_profiling(s)
}

cat("\n[04_pre_cnv_profiling] V12 pre-CNV profiling complete.\n")
