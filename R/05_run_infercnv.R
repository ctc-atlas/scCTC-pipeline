# R/05_run_infercnv.R
# V12 §2「基因组变异深层结构推断」：InferCNV 全基因组 CNV，区分恶性 EpCAM+ / CD34+ 与二倍体反应或污染细胞。
# 详见 docs/rare_cell_strategy_v13.md。

suppressPackageStartupMessages({
  library(Seurat)
  library(infercnv)
  library(dplyr)
  library(parallel)
})

source("scripts/init_pipeline.R")
source("R/cnv_gene_mask.R")

# Check and download standard human gene ordering file if missing
gene_order_file <- "references/gencode_v19_gene_pos.txt"
if (!file.exists(gene_order_file)) {
  cat("\nDownloading standard GENCODE v19 gene ordering file...\n")
  if (!dir.exists("references")) dir.create("references")
  tmp_gene_order <- paste0(gene_order_file, ".tmp")
  ok <- tryCatch(
    {
      download.file("https://data.broadinstitute.org/Trinity/CTAT/cnv/gencode_v19_gene_pos.txt",
        destfile = tmp_gene_order, quiet = FALSE
      )
      TRUE
    },
    error = function(e) {
      message(sprintf("Failed to download gene order file: %s", conditionMessage(e)))
      FALSE
    }
  )
  if (!ok || !file.exists(tmp_gene_order) || file.info(tmp_gene_order)$size < 1000) {
    unlink(tmp_gene_order)
    stop("Failed to obtain a valid GENCODE v19 gene ordering file.")
  }
  if (!file.rename(tmp_gene_order, gene_order_file)) {
    unlink(tmp_gene_order)
    stop("Failed to install downloaded GENCODE v19 gene ordering file.")
  }
}

run_infercnv_pipeline <- function(sample_info) {
  sid <- sample_info$id
  env <- init_sample(sid, "M05_InferCNV")
  sample_dir <- env$sample_dir; v10_log <- env$v10_log
  v10_log$info("Launching InferCNV Pipeline...")

  obj_file <- file.path(sample_dir, "processed", paste0(sid, "_normalized.rds"))
  meta_file <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))

  if (!file.exists(obj_file) || !file.exists(meta_file)) {
    msg <- sprintf("[%s] Missing required dataset or baseline metadata: %s / %s",
                   sid, obj_file, meta_file)
    v10_log$error(msg)
    stop(msg)
  }

  # V12 §2：10x/液滴数据常用 cutoff=0.1（低表达基因噪声），可由 config$thresholds$infercnv$cutoff 覆盖。
  icnv <- config$thresholds$infercnv
  cutoff_val <- icnv$cutoff %||% 0.1
  cnv_out_dir <- file.path(sample_dir, "infercnv")
  if (!dir.exists(cnv_out_dir)) dir.create(cnv_out_dir, recursive = TRUE)

  v10_log$info("Loading raw counts matrix and baseline classifications...")
  sobj <- readRDS(obj_file)
  ref_meta <- read.csv(meta_file, row.names = 1)

  # Prepare raw counts matrix (InferCNV requires unnormalized counts!)
  # Pass raw counts efficiently
  raw_counts <- GetAssayData(sobj, assay = "RNA", layer = "counts")
  full_tot_sample <- Matrix::colSums(raw_counts)   # depth_match：全 UMI 总量(mask 前=决定 dropout 的量)

  # V12 §2 / V14c CNV artifact mitigation: mask physiologic hypervariable,
  # stress, ribosomal, and mitochondrial genes before InferCNV smoothing.
  raw_counts <- mask_cnv_noisy_genes(raw_counts, label = "InferCNV sample counts", logger = v10_log)

  # Prepare annotations dataframe format: barcode \t cell_type (no header)
  annots <- ref_meta[colnames(raw_counts), "Class"]

  # ── Pooled WBC reference injection (replace mode) ───────────────────────────
  # 若配置了 infercnv.pooled_wbc_ref_path，将本样本自身的 Ref_* 细胞全部改为
  # Observation，改用跨样本汇聚的洁净 WBC 作为唯一参照系。
  # pooled_wbc_annot.csv 须与 pooled_wbc_counts.rds 在同一目录。
  #
  # 平台匹配 ref：跨平台偏移实测——droplet-heavy 混池给 microwell 测样多算 ~2.23× 健康假阳
  # （见 reference_reconstruction §2.1）。配置 infercnv.pooled_wbc_ref_by_platform:
  #   {droplet: <droplet 健康 ref path>, microwell: <microwell 健康 ref path>}
  # 时，按本测样平台 sample_info$platform 选同平台健康 ref。未配置则用单一 pooled_wbc_ref_path（旧行为）。
  pooled_ref_path <- icnv$pooled_wbc_ref_path
  by_plat <- icnv$pooled_wbc_ref_by_platform
  if (!is.null(by_plat)) {
    # 归一化平台到 {droplet, microwell}：config 用 droplet / microwell / xingeyuan_v3 等多种写法
    # （xingeyuan/新格元 = microwell）；跨平台偏移是 droplet-vs-microwell 现象，按此二分选 ref。
    praw <- sample_info$platform %||% ""
    plat <- if (grepl("dapu|达普|droplet", praw, ignore.case = TRUE)) "droplet" else
            if (grepl("xingeyuan|新格元|microwell", praw, ignore.case = TRUE)) "microwell" else NA_character_
    matched <- if (!is.na(plat)) by_plat[[plat]] else NULL
    if (!is.null(matched) && nzchar(matched)) {
      if (!file.exists(matched)) {
        # rule #9：平台匹配 ref 被选中但文件缺失 → fail-loud；绝不靠下游 file.exists 静默跳过
        # 注入、把样本悄悄留在内部参照上（路径拼错/未建 ref 时尤其危险）。
        msg <- sprintf("pooled_wbc_ref_by_platform[%s] = %s 不存在（平台匹配 ref 文件缺失）", plat, matched)
        v10_log$error(msg); stop(msg)
      }
      pooled_ref_path <- matched
      v10_log$info(sprintf("Platform-matched ref: platform=%s → %s", plat, matched))
    } else if (!is.null(pooled_ref_path)) {
      # rule #9：不静默降级——显式告警退回混池（混池会把跨平台惩罚加回来）。
      v10_log$warn(sprintf(
        "pooled_wbc_ref_by_platform 无 platform=%s 条目，回退混池 %s（跨平台假阳惩罚未消）",
        plat %||% "NA", pooled_ref_path))
    } else {
      msg <- sprintf("pooled_wbc_ref_by_platform 无 platform=%s 条目，且无 pooled_wbc_ref_path 兜底", plat %||% "NA")
      v10_log$error(msg); stop(msg)
    }
  }
  if (!is.null(pooled_ref_path) && file.exists(pooled_ref_path)) {
    annot_csv <- file.path(dirname(pooled_ref_path), "pooled_wbc_annot.csv")
    if (!file.exists(annot_csv)) {
      v10_log$error(sprintf("pooled_wbc_annot.csv not found at %s", dirname(pooled_ref_path)))
      stop("pooled_wbc_annot.csv required alongside pooled_wbc_counts.rds")
    }
    pooled_cts <- readRDS(pooled_ref_path)
    full_tot_pooled <- Matrix::colSums(pooled_cts)  # depth_match：pooled 全 UMI(mask 前)
    pooled_ann <- read.csv(annot_csv, stringsAsFactors = FALSE)

    n_replaced <- sum(grepl("^Ref_", annots))
    annots[grepl("^Ref_", annots)] <- "Observation"

    pooled_cts <- mask_cnv_noisy_genes(pooled_cts, label = "InferCNV pooled WBC ref counts", logger = v10_log)

    common_genes <- intersect(rownames(raw_counts), rownames(pooled_cts))
    raw_counts   <- cbind(raw_counts[common_genes, ], pooled_cts[common_genes, ])
    annots       <- c(annots, setNames(pooled_ann$group, pooled_ann$barcode))

    v10_log$info(sprintf(
      "Pooled WBC ref (replace): %d in-sample Ref_* → Observation; +%d pooled ref cells; %d shared genes",
      n_replaced, ncol(pooled_cts), length(common_genes)
    ))
  }
  # ── End pooled WBC injection ────────────────────────────────────────────────

  # ── 深度归一化 depth_match（默认 off、仅 pooled ref、test 永不下采样；实装契约见 §2.3a）─────────
  # in-pipeline 稳拿 ~41% 跨平台惩罚；离线 8 对实验把 ~60% 归给深度，那是**调查归因/未解 gap，非产线承诺**。
  # InferCNV 逐细胞总量归一化修不了深度造成的 dropout 差异：深 ref(droplet) vs 浅 test(microwell)
  # 逐基因均值系统性偏移 → 平滑成假 CNV。**只把更深的参照细胞 binomial-thin 下采样到测样深度**，
  # 让 ref 的 dropout 匹配 test。⚠️ **绝不下采样 test 细胞**——实测：下采样 test 会给它加噪、
  # 抵消掉下采样 ref 的收益（2026-06-04 validate：下采样两边 FP 没降；只下采样 ref 才降）。
  # 默认 off；probe 设 infercnv.depth_match: true 开。仅在注入了 pooled ref 时有意义。
  if (isTRUE(icnv$depth_match) && !is.null(pooled_ref_path) && file.exists(pooled_ref_path)) {
    ann      <- ifelse(is.na(annots), "", annots)        # annots 可能含 NA（细胞不在 metadata）
    is_obs   <- ann == "Observation"
    is_ref   <- grepl("^Ref_", ann)                      # 注入的 pooled ref 细胞
    # 用**全 UMI 总量**（mask 前）算深度与 thinning 概率：mask 砍了 ~28% 高表达 reads，masked 总量不代表
    # dropout 深度，故用 full-UMI 做分母。⚠️ in-pipeline 实测稳拿 ~41%（masked/full-UMI 都一样，非 60%）。
    # full_tot 按列名对齐，缺失回退。
    full_tot <- c(full_tot_sample, full_tot_pooled)[colnames(raw_counts)]
    tot      <- if (!anyNA(full_tot)) full_tot else Matrix::colSums(raw_counts)
    med_test <- stats::median(tot[is_obs]); med_ref <- stats::median(tot[is_ref])
    target   <- med_test                                 # 把(更深的)参照下采样到测样全 UMI 深度（按样本自动）
    if (is.numeric(icnv$depth_match_target)) target <- as.numeric(icnv$depth_match_target)
    cols <- which(is_ref & tot > target)                 # **只动比测样深的 ref**，test 一律不碰
    set.seed(config$seed %||% 42L)
    m <- methods::as(raw_counts, "CsparseMatrix"); xx <- m@x; pp <- m@p
    for (j in cols) {
      a <- pp[j] + 1L; b <- pp[j + 1L]
      if (b < a) next
      xx[a:b] <- rbinom(b - a + 1L, xx[a:b], target / tot[j])   # p 由全 UMI 比，apply 到 masked 计数
    }
    m@x <- xx; raw_counts <- Matrix::drop0(m)
    v10_log$info(sprintf(
      "Depth-match ON (full-UMI): target=%.0f (test full median=%.0f, ref full median=%.0f) → downsampled %d ref cells (test untouched).",
      target, med_test, med_ref, length(cols)))
  }

  # V12 §2：参照系来自上游五大免疫 Ref（T/B/NK/Mono/Neutrophil 等 Ref_*）；剔除过小群以免参照协方差病态。
  ref_dist <- table(annots)
  ref_groups <- names(ref_dist)[grepl("^Ref_", names(ref_dist))]
  min_ref_group <- icnv$min_ref_per_group %||% 10
  valid_refs <- ref_groups[ref_dist[ref_groups] >= min_ref_group]
  
  if (length(valid_refs) == 0) {
    msg <- sprintf("[%s] No valid immune reference groups with >= %d cells found. InferCNV cannot proceed.",
                   sid, min_ref_group)
    v10_log$error(msg)
    stop(msg)
  }

  annotations <- data.frame(
    cell_type = annots,
    row.names = colnames(raw_counts)
  )

  ref_group_names <- valid_refs

  total_ref_cells <- sum(ref_dist[valid_refs])
  total_obs_cells <- sum(ref_dist["Observation"])
  
  v10_log$info(sprintf("InferCNV Data Structure: %d Observation vs %d Reference cells.", total_obs_cells, total_ref_cells))
  v10_log$info(paste("Targeting Reference Groups:", paste(ref_group_names, collapse=", ")))

  v10_log$info("Constructing InferCNV object...")
  infercnv_obj <- CreateInfercnvObject(
    raw_counts_matrix = raw_counts,
    annotations_file = annotations,
    delim = "\t",
    gene_order_file = gene_order_file,
    ref_group_names = ref_group_names
  )

  v10_log$info(sprintf("InferCNV Execution Parameters -> cutoff: %.2f | cluster_by_groups: TRUE | denoise: TRUE | HMM: FALSE", cutoff_val))
  v10_log$info("Executing Denoising Subcluster Pipeline (This will take substantial time)...")
  options(scipen = 100)

    infercnv_obj <- tryCatch(
    infercnv::run(
      infercnv_obj,
      cutoff = cutoff_val,
      out_dir = cnv_out_dir,
      cluster_by_groups = TRUE,
      denoise = TRUE,
      HMM = FALSE,
      window_length = icnv$window_length %||% 151,
      num_threads = icnv$num_threads %||% 8,
      no_plot = TRUE,
      plot_steps = FALSE,
      up_to_step = 100
    ),
    error = function(e) {
      v10_log$warning(sprintf("InferCNV run() error (likely plotting): %s", e$message))
      v10_log$info("Attempting to load last checkpoint object...")
      last_obj <- sort(list.files(cnv_out_dir, pattern = "\\.infercnv_obj$", full.names = TRUE), decreasing = TRUE)[1]
      if (!is.na(last_obj) && file.exists(last_obj)) {
        obj <- readRDS(last_obj)
        final_path <- file.path(cnv_out_dir, "run.final.infercnv_obj")
        saveRDS(obj, final_path)
        v10_log$info(sprintf("Saved last checkpoint as run.final.infercnv_obj from %s", basename(last_obj)))
        return(obj)
      }
      stop(e)
    }
  )

  final_path <- file.path(cnv_out_dir, "run.final.infercnv_obj")
  if (!file.exists(final_path)) {
    saveRDS(infercnv_obj, final_path)
  }
  v10_log$info("InferCNV successfully completed!")
}

# Parallelism: config$thresholds$infercnv$mc_cores controls how many samples
# run concurrently; default 4. Each worker further respects num_threads
# (passed into infercnv::run). Lower mc_cores on memory-constrained hosts.
icnv_cfg <- config$thresholds$infercnv %||% list()
mc_cores <- icnv_cfg$mc_cores %||% 4L
mc_cores <- max(1L, min(as.integer(mc_cores), length(config$samples)))
cat(sprintf("Launching InferCNV Pipeline across %d samples utilizing %d parallel workers...\n",
            length(config$samples), mc_cores))
results <- mclapply(config$samples, run_infercnv_pipeline, mc.cores = mc_cores)

# mclapply returns try-error objects for failed workers; surface them so the
# pipeline halts with non-zero exit instead of silently marking infercnv done.
failures <- which(vapply(results, function(r) inherits(r, "try-error"), logical(1)))
if (length(failures) > 0) {
  failed_ids <- vapply(config$samples[failures], function(s) s$id, character(1))
  cat(sprintf("\n[05_run_infercnv] FAILED samples: %s\n", paste(failed_ids, collapse=", ")))
  for (i in failures) cat(sprintf("  [%s] %s\n", config$samples[[i]]$id, attr(results[[i]], "condition")$message))
  quit(status = 1)
}
cat("\n[05_run_infercnv] All CNV pipelines finished!\n")
