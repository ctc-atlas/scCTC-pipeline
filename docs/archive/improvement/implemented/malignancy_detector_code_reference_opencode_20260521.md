# 恶性检测器注册表：实施参考与代码模板（OpenCode，V1.1 2026-05-22）

**前版：** V1.0 2026-05-21
**性质：** 实施参考（非策略变更）。是 [`malignancy_detector_refactor_design_opencode_v1_20260521.md`](./malignancy_detector_refactor_design_opencode_v1_20260521.md) 的配套附录。由 OpenCode（Sisyphus + Oracle + Librarian 三轮讨论）生成。
**范围：** 接口契约代码模板、WBC similarity detector、splice ambient detector（两阶段）、STARsolo Velocyto 配置、benchmark 回归工具、R 包参考。

---

## 0. 关键决策速查（V1.1 更新）

| 决策点 | 结论 |
|---|---|
| scCAD 的角色 | **WBC 相似性辅助**，不是恶性证据来源；`remain_degs_list` 只用于构建 WBC gene set |
| scCAD/WBC similarity kind | `wbc_similarity`（不是 `anomaly`，不是 `expression`） |
| WBC similarity 路由 | 输出 `WBC_Similarity_Score` → **反证层 Anti_Evidence_Score（V14d）**；V14c 只是 shadow column |
| 跨语言 WBC similarity | Python 端 `03b_wbc_similarity.py` 训练+打分 → 写 `adata.obs` → `04_bridge.py` 不变 → R 读 |
| Anti_Evidence_Score 公式 | **V14c 不变**：`0.5*is_dbl + 0.3*has_hema_imprint + 0.5*is_immature_neu`；V14d 才激活新权重 |
| spliced/unspliced 用途 | per-gene per-cell unspliced fraction → 验证可疑 CTC 里 WBC marker 是 ambient 还是内源转录 |
| spliced/unspliced 后端 | **STARsolo**（不是 kb-python，新格元 V3 geometry 无法用 kb-python 处理） |
| 两阶段 ambient 判断 | scCDC（raw counts，gene-level ambient ranking）→ Velocyto（per-cell per-gene spliced/unspliced） |
| per-gene spliced ratio 先例 | **无公开先例**，是新提案；DropletQC 是 cell-level；scCDC 用 entropy 不用 splicing |
| 长表列名 | 用 `detector`（不是 `source`） |

---

## 1. 检测器接口（`R/detectors/contract.R`）

```r
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

make_detector <- function(name, kind, enabled=TRUE, weight=1.0,
                           requires=character(), read=NULL) {
  stopifnot(is.character(name), length(name)==1)
  stopifnot(kind %in% c("cnv_expression","cnv_allele","wbc_similarity","splice","cnv_anomaly"))
  if (is.null(read)) stop("检测器必须提供 read 函数：", name)
  structure(list(name=name, kind=kind, enabled=enabled, weight=weight,
                 requires=requires, read=read),
            class=c("malignancy_detector","list"))
}

# 空行（降级时用）— 列名用 `detector`，不是 `source`
empty_detector_df <- function(cells=character(), name="unknown",
                               kind="cnv_expression", reason="") {
  df <- data.frame(
    cell=as.character(cells), detector=name, kind=kind,
    in_scope=FALSE, call="not_evaluated", score=NA_real_, tier="missing",
    n_segments=NA_integer_, cnv_mb=NA_real_, clone_id=NA_character_,
    status=ifelse(nchar(reason)>0, "missing_artifact", "disabled"),
    source_artifact=NA_character_, params_hash=NA_character_,
    fallback_reason=reason, stringsAsFactors=FALSE
  )
  df$aux <- I(vector("list", nrow(df)))
  df
}

# status 五态：disabled / missing_artifact / failed / no_call / evaluated
# fusion 只消费 status=="evaluated" AND in_scope==TRUE 的行

validate_detector_output <- function(df, name="?") {
  required <- c("cell","detector","kind","in_scope","call","score","tier",
                "status","source_artifact","params_hash","fallback_reason","aux")
  missing_cols <- setdiff(required, colnames(df))
  if (length(missing_cols))
    stop(sprintf("检测器 [%s] 缺少列：%s", name, paste(missing_cols, collapse=", ")))
  valid_call <- c("tumor","normal","uncertain","not_evaluated")
  bad_call <- setdiff(unique(df$call), valid_call)
  if (length(bad_call))
    stop(sprintf("检测器 [%s] call 枚举值非法：%s", name, paste(bad_call, collapse=", ")))
  invisible(df)
}

run_detector_registry <- function(registry, ctx, all_barcodes) {
  results <- lapply(registry, function(det) {
    if (!isTRUE(det$enabled))
      return(empty_detector_df(all_barcodes, det$name, det$kind, "disabled"))
    for (req in det$requires) {
      if (is.null(ctx[[req]])) {
        msg <- paste0("required field missing: ", req)
        warning(sprintf("[detector:%s] %s", det$name, msg))
        return(empty_detector_df(all_barcodes, det$name, det$kind, msg))
      }
    }
    tryCatch({
      df <- det$read(ctx$sample_dir)
      validate_detector_output(df, det$name)
      df
    }, error = function(e) {
      warning(sprintf("[detector:%s] %s", det$name, conditionMessage(e)))
      empty_detector_df(all_barcodes, det$name, det$kind,
                        paste0("runtime error: ", conditionMessage(e)))
    })
  })
  dplyr::bind_rows(results)
}
```

---

## 2. 融合层（`R/detectors/fusion_cnv.R`）

```r
# ──────────────────────────────────────────────────────────────────────────────
# STRATEGY BOUNDARY (V14c): allele axis is Numbat-single-source only.
# Adding a second allele detector requires a V14d strategy proposal + benchmark.
# ──────────────────────────────────────────────────────────────────────────────

weighted_concordance <- function(all_detector_long,
                                 strong_min_detectors=2L,
                                 scevan_absent_fallback="downgrade") {
  df <- all_detector_long[
    isTRUE(all_detector_long$in_scope) &
    all_detector_long$status == "evaluated" &
    all_detector_long$kind %in% c("cnv_expression", "cnv_allele"),
  ]
  if (nrow(df) == 0) return(data.frame(cell=character(), Expression_CNV_Evidence=character(),
                                        BAF_CNV_Evidence=character(), CNV_Evidence_Class=character(),
                                        scevan_absent_single_source=logical(),
                                        stringsAsFactors=FALSE))

  norm_tier <- function(x) {
    x <- tolower(trimws(as.character(x)))
    ifelse(x %in% c("high","strong"),"high",
    ifelse(x %in% c("moderate","medium","supported"),"moderate",
    ifelse(x %in% c("low","weak"),"low",
    ifelse(x %in% c("negative","refuted","none"),"negative","missing"))))
  }
  df$.tier <- norm_tier(df$tier)
  df$.pos  <- tolower(df$call) %in% c("tumor","aneuploid","verified_tumor","cnv","positive") |
              df$.tier %in% c("high","moderate")
  df$.neg  <- tolower(df$call) %in% c("normal","diploid","negative","refuted_artifact") |
              df$.tier == "negative"

  scevan_present   <- "scevan" %in% unique(df$detector[df$status=="evaluated"])
  eff_strong_min   <- if (!scevan_present && scevan_absent_fallback=="downgrade")
                        .Machine$integer.max else strong_min_detectors

  summarize_axis <- function(x, axis_kind) {
    if (nrow(x)==0) return("missing")
    pos <- x[x$.pos,]; neg <- x[x$.neg,]
    if (axis_kind=="expression") {
      n_pos <- length(unique(pos$detector))
      if (n_pos >= eff_strong_min   && any(pos$.tier=="high",   na.rm=TRUE)) return("high")
      if (n_pos >= strong_min_detectors || any(pos$.tier %in% c("high","moderate"), na.rm=TRUE)) return("moderate")
      if (nrow(neg)>0) return("negative")
      return("missing")
    }
    if (axis_kind=="allele") {
      if (any(pos$.tier=="high",     na.rm=TRUE)) return("high")
      if (any(pos$.tier=="moderate", na.rm=TRUE)) return("moderate")
      if (nrow(neg)>0) return("negative")
      return("missing")
    }
    "missing"
  }

  cells <- sort(unique(df$cell))
  out <- lapply(cells, function(cid) {
    x    <- df[df$cell==cid,]
    expr <- summarize_axis(x[x$kind=="cnv_expression",], "expression")
    baf  <- summarize_axis(x[x$kind=="cnv_allele",],     "allele")
    cls  <- if      (expr=="high"     && baf %in% c("high","moderate")) "Confident_CNV"
            else if (expr=="moderate" && baf %in% c("high","moderate")) "Supported_CNV"
            else if (expr %in% c("high","moderate") && baf=="negative") "BAF_Refuted_CNV"
            else if (expr %in% c("high","moderate") && baf=="missing")  "Expression_Only_CNV"
            else if (expr %in% c("negative","missing") && baf %in% c("high","moderate")) "BAF_Only_CNV"
            else if (expr %in% c("negative","missing") && baf %in% c("negative","missing")) "No_CNV_Evidence"
            else "CNV_Not_Evaluable"
    data.frame(cell=cid, Expression_CNV_Evidence=expr, BAF_CNV_Evidence=baf,
               CNV_Evidence_Class=cls, scevan_absent_single_source=!scevan_present,
               stringsAsFactors=FALSE)
  })
  do.call(rbind, out)
}
```

---

## 3. WBC Similarity Detector

### 3.1 Python 端：`python/03b_wbc_similarity.py`

核心设计：31 个健康纯 WBC 样本（不含患者、spike-in）各 fit 一个 IsolationForest，对当前样本所有细胞 score_samples，写入 `adata.obs`，`04_bridge.py` 不变自动携带到 `metadata.csv`，R 侧零改动读入 Seurat meta.data。

```python
import joblib
import numpy as np
import pandas as pd
from sklearn.ensemble import IsolationForest
import scanpy as sc
import yaml, hashlib, os

def compute_wbc_similarity_scores(
    adata,                # 当前样本 AnnData
    ref_manifest_path,    # manifest.yaml：31 个 WBC reference 路径
    gene_set_path,        # gene_set.txt：固定基因集（来自 scCAD remain_degs_list union）
    model_cache_dir,      # 预训练模型存放目录
    layer="counts",
    n_estimators=100,
    random_state=42,
    n_jobs=-1,
):
    with open(gene_set_path) as f:
        gene_set = [g.strip() for g in f if g.strip()]
    gene_set_hash = hashlib.md5(",".join(sorted(gene_set)).encode()).hexdigest()[:8]

    with open(ref_manifest_path) as f:
        manifest = yaml.safe_load(f)
    ref_samples = manifest["samples"]   # [{id, adata_path}, ...]

    shared_genes = [g for g in gene_set if g in adata.var_names]
    if len(shared_genes) < 50:
        raise ValueError(f"共享基因过少（{len(shared_genes)}），检查 gene_set 与当前样本基因空间")

    query_mat = adata[:, shared_genes].layers[layer] \
                if layer in adata.layers else adata[:, shared_genes].X
    if hasattr(query_mat, "toarray"):
        query_mat = query_mat.toarray()

    score_cols = []
    for ref in ref_samples:
        model_path = os.path.join(model_cache_dir, f"{ref['id']}.joblib")
        if os.path.exists(model_path):
            model = joblib.load(model_path)
        else:
            ref_adata = sc.read_h5ad(ref["adata_path"])
            ref_mat = ref_adata[:, shared_genes].layers[layer] \
                      if layer in ref_adata.layers else ref_adata[:, shared_genes].X
            if hasattr(ref_mat, "toarray"):
                ref_mat = ref_mat.toarray()
            model = IsolationForest(n_estimators=n_estimators,
                                    random_state=random_state, n_jobs=n_jobs)
            model.fit(ref_mat)
            os.makedirs(model_cache_dir, exist_ok=True)
            joblib.dump(model, model_path)
        # score_samples：越高越像 inlier（WBC）— 方向写死在 manifest
        scores = model.score_samples(query_mat)
        score_cols.append(pd.Series(scores, index=adata.obs_names,
                                    name=f"wbc_sim_ref_{ref['id']}"))

    score_df = pd.concat(score_cols, axis=1)
    adata.obs["WBC_Similarity_Score"]        = score_df.median(axis=1).values
    adata.obs["WBC_Outlier_Consensus"]       = (score_df < score_df.quantile(0.1).mean()).all(axis=1).astype(int).values
    adata.obs["WBC_Outlier_Model_N"]         = (score_df < score_df.quantile(0.1)).sum(axis=1).values
    adata.obs["WBC_Similarity_Score_Q05"]    = score_df.quantile(0.05, axis=1).values
    adata.obs["WBC_Similarity_Score_Q95"]    = score_df.quantile(0.95, axis=1).values
    adata.obs["WBC_Similarity_GeneSet_Hash"] = gene_set_hash
    adata.obs["WBC_Similarity_Score_Direction"] = "higher_is_more_wbc_like"
    return adata
```

**桥接零改动**：`04_bridge.py` 的 `adata.obs.to_csv()` 自动携带所有 `WBC_Similarity_*` 列进入 `metadata.csv`，`R/01_bridge.R` 的 `read.csv` 自动读入 Seurat meta.data。

### 3.2 R 端：`R/detectors/detector_wbc_similarity.R`

```r
# R 侧只读取 meta 列，不训练、不打分、不用 reticulate

read_wbc_similarity <- function(sample_dir, meta=NULL, config=NULL) {
  required_cols <- c("WBC_Similarity_Score", "WBC_Outlier_Consensus",
                      "WBC_Similarity_GeneSet_Hash")
  if (is.null(meta) || !all(required_cols %in% colnames(meta))) {
    missing <- setdiff(required_cols, if(is.null(meta)) character() else colnames(meta))
    return(empty_detector_df(character(), "wbc_similarity", "wbc_similarity",
                              paste0("missing meta columns: ", paste(missing, collapse=","))))
  }
  df <- empty_detector_df(rownames(meta), "wbc_similarity", "wbc_similarity", "")
  df$in_scope        <- TRUE
  df$score           <- as.numeric(meta$WBC_Similarity_Score)
  # call 语义：高相似性 = 像 WBC（normal 反证），低相似性 = 不像 WBC（不代表 malignant）
  df$call            <- ifelse(!is.na(df$score) & df$score > 0, "normal", "uncertain")
  df$tier            <- ifelse(is.na(df$score), "missing",
                        ifelse(df$score > 0.5,  "high",
                        ifelse(df$score > 0.2,  "moderate", "low")))
  df$status          <- ifelse(is.na(df$score), "failed", "evaluated")
  df$source_artifact <- file.path(sample_dir, "bridge", "metadata.csv")
  df$params_hash     <- as.character(meta$WBC_Similarity_GeneSet_Hash[1])
  df$fallback_reason <- ifelse(is.na(df$score), "score_missing_in_meta", "")
  n <- nrow(meta)
  df$aux <- lapply(seq_len(n), function(i) list(
    q05     = if("WBC_Similarity_Score_Q05" %in% colnames(meta)) meta$WBC_Similarity_Score_Q05[i] else NA,
    q95     = if("WBC_Similarity_Score_Q95" %in% colnames(meta)) meta$WBC_Similarity_Score_Q95[i] else NA,
    model_n = if("WBC_Outlier_Model_N"      %in% colnames(meta)) meta$WBC_Outlier_Model_N[i]      else NA
  ))
  validate_detector_output(df, "wbc_similarity")
  df
}
```

### 3.3 模型产物目录

```
/path/to/scRNA-results/.wbc_similarity_ref/<version_tag>/
  manifest.yaml           # 训练样本 IDs + sklearn版本 + score方向 + gene_set_hash
  gene_set.txt            # 固定基因集（行=基因名）
  gene_set_hash.txt       # MD5（hash 变则需重训所有模型）
  calibration_summary.csv # WBC 样本 sanity check 分布统计
  models/
    WBC-20250616-2.joblib
    WBC-20250702-1.joblib
    ...（31 个文件）
```

**训练样本**：只用 31 个健康纯 WBC 样本（15 个 WBC-* + 16 个 RM26 健康人），不含患者 CTC、spike-in。防止训练集混入肿瘤细胞导致 false positive 降低。

---

## 4. Splice Ambient Detector（两阶段）

### 4.1 阶段 1：scCDC 基因清单（ambient-prone gene ranking）

```r
# scCDC (Wang et al. Genome Biology 2024, doi:10.1186/s13059-024-03284-w)
# ZJU-UoE-CCW-LAB/scCDC @ 75a3b61
#
# scCDC 输出是 per-gene × per-cluster entropy divergence matrix，不是 per-cell。
# 它只能告诉你"CD45 在这个样本里整体 ambient 嫌疑程度"，不能判断单个细胞。
# 在本 detector 里仅作 gene-list generator，不做 per-cell 扣减。
#
# 必须在 CellBender 之前或用 raw unfiltered counts 运行。

run_sccad_ambient_gene_ranking <- function(sobj_raw,      # raw counts Seurat 对象（已 cluster）
                                             wbc_marker_genes,
                                             output_path, config) {
  if (!requireNamespace("scCDC", quietly=TRUE))
    stop("需要安装 scCDC：devtools::install_github('ZJU-UoE-CCW-LAB/scCDC')")

  contamination_df <- scCDC::ContaminationDetection(
    object=sobj_raw, assay="RNA", layer="counts"
  )
  # contamination_df: rows=genes, cols=clusters, values=entropy divergence + mean_distance 列

  wbc_subset  <- contamination_df[rownames(contamination_df) %in% wbc_marker_genes, ]
  ranking_df  <- data.frame(
    gene                = rownames(wbc_subset),
    ambient_entropy_score = as.numeric(wbc_subset[,"mean_distance"]),
    is_ambient_prone    = as.numeric(wbc_subset[,"mean_distance"]) >
                          quantile(contamination_df$mean_distance, 0.75),
    stringsAsFactors    = FALSE
  )
  ranking_df <- ranking_df[order(-ranking_df$ambient_entropy_score), ]
  write.csv(ranking_df, output_path, row.names=FALSE)
  invisible(ranking_df)
}
```

### 4.2 阶段 2：STARsolo Velocyto per-gene spliced ratio

**STARsolo 配置（xingeyuan V3）**：
```bash
--soloFeatures Gene GeneFull_Ex50pAS Velocyto   # 加 Velocyto
--soloAdapterSequence NNNNNNNNNACGATGNNNNNNNNNCATAGT
--soloCBposition 2_0_2_8 2_15_2_23 3_1_3_9
--soloUMIposition 3_10_3_21
```

dapu 需改为 `--soloFeatures Gene GeneFull Velocyto`（现有只有 GeneFull，需加 Gene）。**先完成 4b-0 阻塞验证**（1 个 xingeyuan V3 + 1 个 dapu），BAM 内容不变。

```r
# R/detectors/detector_splice.R

read_velocyto_matrices <- function(velocyto_raw_dir) {
  read_mtx_safe <- function(name) {
    f <- file.path(velocyto_raw_dir, paste0(name, ".mtx"))
    b <- file.path(velocyto_raw_dir, "barcodes.tsv")
    g <- file.path(velocyto_raw_dir, "features.tsv")
    if (!file.exists(f)) return(NULL)
    m <- Matrix::readMM(f)
    rownames(m) <- readLines(g, warn=FALSE)
    colnames(m) <- readLines(b, warn=FALSE)
    m
  }
  list(spliced=read_mtx_safe("spliced"),
       unspliced=read_mtx_safe("unspliced"),
       ambiguous=read_mtx_safe("ambiguous"))
}

compute_wbc_marker_splice_fractions <- function(
    velo,                    # read_velocyto_matrices() 输出
    wbc_marker_genes,        # 要检查的 WBC marker 基因
    ambient_prone_genes,     # scCDC 筛出的嫌疑基因（可为空向量）
    suspect_barcodes,        # 可疑恶性细胞 barcode
    min_splice_total_umi=5   # 配置化，低于此值输出 insufficient_umi
) {
  if (is.null(velo$spliced) || is.null(velo$unspliced))
    return(list(status="velocyto_unavailable"))

  target_genes <- unique(c(
    intersect(ambient_prone_genes, wbc_marker_genes),
    intersect(wbc_marker_genes, rownames(velo$spliced))
  ))
  if (length(target_genes)==0) return(list(status="no_target_genes"))

  target_bc <- intersect(suspect_barcodes, colnames(velo$spliced))
  results <- lapply(target_genes, function(g) {
    spl   <- as.numeric(velo$spliced[g, target_bc])
    uns   <- as.numeric(velo$unspliced[g, target_bc])
    total <- spl + uns
    suf   <- total >= min_splice_total_umi
    uf    <- rep(NA_real_, length(target_bc))
    uf[suf] <- uns[suf] / total[suf]
    data.frame(
      cell               = target_bc,
      gene               = g,
      spliced_umi        = as.integer(spl),
      unspliced_umi      = as.integer(uns),
      unspliced_fraction = uf,
      splice_status      = ifelse(!suf,      "insufficient_umi",
                           ifelse(is.na(uf), "missing",
                           ifelse(uf < 0.1,  "predominantly_spliced",  # ambient 嫌疑高
                           ifelse(uf > 0.3,  "has_unspliced",          # 内源转录迹象
                                             "ambiguous")))),
      stringsAsFactors   = FALSE
    )
  })
  do.call(rbind, results)
}
```

**per-cell per-gene unspliced fraction 解读**（新提案，无先例，需在健康对照上校准阈值）：

| unspliced_fraction | splice_status | 含义 |
|---|---|---|
| NA（总 UMI < min） | `insufficient_umi` | 证据不足，不做判断 |
| < 0.1 | `predominantly_spliced` | WBC marker 几乎全是 spliced 成熟 mRNA → ambient 嫌疑高 |
| 0.1–0.3 | `ambiguous` | 混合信号，需结合其他证据 |
| > 0.3 | `has_unspliced` | 该细胞在主动转录这个基因 → 可能真实 WBC 表达 |

**文献背书**：ambient RNA 以 spliced cytoplasmic mRNA 为主，由 DropletQC (doi:10.1186/s13059-021-02547-0)、DIEM (doi:10.1038/s41598-020-67513-5)、CellBender (doi:10.1038/s41592-023-01943-7) 独立确认。本 detector 将细胞级 nuclear fraction 原理扩展到基因级，是本管线的新提案。

---

## 5. Step 0 前置步骤

### Step 0a：RNG/`<<-` 修复（正确行号）

```r
# 位置 1：L3442–3455（.GlobalEnv RNG 操作）→ 改为局部 with_seed()
with_seed <- function(seed, expr) {
  old_exists <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  old_seed   <- if (old_exists) get(".Random.seed", envir=.GlobalEnv) else NULL
  on.exit({
    if (old_exists) assign(".Random.seed", old_seed, envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE))
      rm(".Random.seed", envir=.GlobalEnv)
  }, add=TRUE)
  set.seed(seed)
  force(expr)
}
# 用法：mat[zero_mask] <- with_seed(config$thresholds$caml_jitter_seed %||% 42L, ...)

# 位置 2：L4638（failed_samples <<- 超赋值）→ 改为 lapply 返回值
sample_results <- lapply(config$samples, function(s) {
  tryCatch({ generate_report(s$id); list(id=s$id, ok=TRUE) },
           error=function(e) { message(...); list(id=s$id, ok=FALSE) })
})
failed_samples <- vapply(Filter(function(x) !x$ok, sample_results),
                         `[[`, character(1), "id")

# 位置 3：L3545（set.seed(42) 硬编码）→ 从 config 读取
# set.seed(config$thresholds$pseudobulk_seed %||% 42L)
```

### Step 0b：Golden 文件（`testthat::expect_snapshot_value`）

```r
# tests/testthat/test-classification-golden.R
library(testthat)

summarize_audit <- function(jsonl_path) {
  lines <- readLines(jsonl_path, warn=FALSE)
  recs  <- lapply(lines[nzchar(trimws(lines))], jsonlite::fromJSON, simplifyVector=FALSE)
  cc    <- Filter(function(x) identical(x$stage, "classification_complete"), recs)
  if (!length(cc)) stop("未找到 classification_complete")
  x      <- cc[[length(cc)]]$details %||% cc[[length(cc)]]
  fields <- names(x)
  cnt_f  <- fields[grepl("_total$|^background_wbc$|^technical_doublet_total$", fields)]
  cnt_f  <- cnt_f[!grepl("^dyn_|^mads_|_eligible$|_flag$", cnt_f)]
  x[cnt_f]
}

for (sid in c("WBC-20250616-1","CTC-20250109","RM260316-1",
              "WBC-20250616-2","RM260325-1","CTC-20250212-1")) {
  local({
    sid_ <- sid
    test_that(paste("audit counts stable:", sid_), {
      p <- file.path(Sys.getenv("SCRNA_RESULTS_DIR","/path/to/scRNA-results"),
                     "_strategy_audit", sid_, "strategy_change_audit.jsonl")
      skip_if(!file.exists(p))
      expect_snapshot_value(summarize_audit(p), style="json2")
    })
  })
}
# 接受新快照：testthat::snapshot_accept()
```

---

## 6. Benchmark Diff 工具（备用脚本）

```r
# scripts/benchmark_refactor_diff.R

`%||%` <- function(x, y) if (is.null(x) || length(x)==0) y else x

read_jsonl <- function(path) {
  lines <- readLines(path, warn=FALSE)
  lapply(lines[nzchar(trimws(lines))], jsonlite::fromJSON, simplifyVector=FALSE)
}

latest_classification_complete <- function(jsonl_path) {
  recs <- read_jsonl(jsonl_path)
  keep <- vapply(recs, function(x) identical(x$stage, "classification_complete"), logical(1))
  recs <- recs[keep]
  if (!length(recs)) stop("未找到 classification_complete：", jsonl_path)
  recs[[length(recs)]]
}

extract_counts <- function(rec) {
  x     <- rec$details %||% rec$payload %||% rec
  fields <- names(x)
  cnt_f  <- fields[grepl("_total$|^background_wbc$|^technical_doublet_total$", fields)]
  cnt_f  <- cnt_f[!grepl("^dyn_|^mads_|_eligible$|_flag$", cnt_f)]
  vals   <- vapply(cnt_f, function(f) {
    v <- x[[f]]; if (is.null(v)||length(v)==0) return(0L)
    as.integer(round(suppressWarnings(as.numeric(v[[1]])), 0))
  }, integer(1))
  data.frame(class=cnt_f, count=vals, stringsAsFactors=FALSE)
}

compare_jsonl_counts <- function(old_path, new_path) {
  old_c <- extract_counts(latest_classification_complete(old_path))
  new_c <- extract_counts(latest_classification_complete(new_path))
  all_cls <- sort(unique(c(old_c$class, new_c$class)))
  ov <- nv <- setNames(rep(0L, length(all_cls)), all_cls)
  ov[old_c$class] <- old_c$count
  nv[new_c$class] <- new_c$count
  diff <- data.frame(
    class=all_cls, old=as.integer(ov), new=as.integer(nv), delta=as.integer(nv-ov),
    status=ifelse(ov==0&nv>0,"added",ifelse(ov>0&nv==0,"disappeared",
           ifelse(ov!=nv,"changed","unchanged"))),
    stringsAsFactors=FALSE
  )
  diff[diff$status!="unchanged",,drop=FALSE]
}

compare_barcode_identity <- function(old_csv, new_csv, barcode_col=NULL, identity_col=NULL) {
  old <- utils::read.csv(old_csv, stringsAsFactors=FALSE, check.names=FALSE)
  new <- utils::read.csv(new_csv, stringsAsFactors=FALSE, check.names=FALSE)
  infer_col <- function(df, cands) {
    h <- intersect(cands, colnames(df))[1]
    if (is.na(h)) stop("找不到列：", paste(cands, collapse=", "))
    h
  }
  bc  <- barcode_col  %||% infer_col(old, c("Barcode","barcode","cell_id","Cell"))
  idc <- identity_col %||% infer_col(old, c("Final_Identity","Identity","final_identity","class"))
  old2 <- old[,c(bc,idc)]; colnames(old2) <- c("cell_id","old_identity")
  new2 <- new[,c(bc,idc)]; colnames(new2) <- c("cell_id","new_identity")
  mrg  <- merge(old2, new2, by="cell_id", all=TRUE)
  mrg$change_type <- ifelse(is.na(mrg$old_identity), "new_cell",
                     ifelse(is.na(mrg$new_identity), "missing_cell",
                     ifelse(mrg$old_identity!=mrg$new_identity, "changed", "unchanged")))
  ot <- as.data.frame(table(old2$old_identity), stringsAsFactors=FALSE)
  nt <- as.data.frame(table(new2$new_identity), stringsAsFactors=FALSE)
  colnames(ot) <- c("class","old_count"); colnames(nt) <- c("class","new_count")
  cd <- merge(ot, nt, by="class", all=TRUE); cd[is.na(cd)] <- 0L
  cd$delta  <- cd$new_count - cd$old_count
  cd$status <- ifelse(cd$old_count==0&cd$new_count>0,"added",
                ifelse(cd$old_count>0&cd$new_count==0,"disappeared",
                ifelse(cd$delta!=0,"changed","unchanged")))
  list(changed_cells=mrg[mrg$change_type!="unchanged",],
       class_diff=cd[cd$status!="unchanged",])
}
```

---

## 7. R 包参考对齐（经 Librarian 验证）

| 参考 | 验证 | 说明 |
|---|---|---|
| **Seurat v5 `IntegrateLayers(method=function)`** | ✅ | method 接受函数/字符串/quosure；`attr(fn,"Seurat.method")<-"integration"` 属性发现 |
| **SCP `RunDoubletCalling(db_method=...)`** | ✅ | 字符串 → `do.call(paste0("db_",method))` dispatch |
| **SingleR `combineRecomputedResults`** | ⚠️ | 需 `test=` 和 `trained=` 必传参数；跨 reference 重算 confidence，非简单拼接 |
| **Numbat `run_numbat(max_iter=...)`** | ✅ | `for(i in 1:max_iter)` 两阶段迭代 |
| **RaggedExperiment** | ✅ | ASCAT CNV segment 的 Bioconductor 容器；variable-length CNV 标准用法 |
| **`colomemaria/benchmark_scrnaseq_cnv_callers::combine_range_objects()`** | ⚠️ | **pairwise + bin-anchor 均值叠加**，不是 N-way list 合并 |
| **scCAD (Nat Commun 2024, doi:10.1038/s41467-024-51891-9)** | ✅ | IsolationForest intra-sample 转导式；跨样本 ensemble 是新颖扩展；`remain_degs_list` 用于 gene set 构建 |
| **scGate `bplapply + Reduce(cbind, preds)`** | ✅ | R 圈 immutable ClassificationState 最近先例 |
| **DropletQC (doi:10.1186/s13059-021-02547-0)** | ✅ | cell-level nuclear fraction；**无 per-gene 输出** |
| **scCDC (doi:10.1186/s13059-024-03284-w)** | ✅ | per-gene × per-cluster entropy divergence；gene-list generator，不做 per-cell decontamination |
| **STARsolo `--soloFeatures Velocyto`** | ✅ | per-cell per-gene spliced/unspliced/ambiguous 三矩阵；STAR 2.7.11b 支持 |
| **sklearn → CSV → R AddMetaData** | ✅ | scrublet → CSV → Seurat 的标准 idiom（≥3 公开仓库确认） |
| **`04_bridge.py` 复用** | ✅ | `adata.obs.to_csv()` 自动携带新增列；`R/01_bridge.R` 零改动读入 |
| **`testthat::expect_snapshot_value(style="json2")`** | ✅ | 推荐替代手写 diff；`waldo` 提供路径级 diff；`style="json2"` 保留 R type 元信息 |

---

## 附：与主设计文档的关系

本文档是 [`malignancy_detector_refactor_design_opencode_v1_20260521.md`](./malignancy_detector_refactor_design_opencode_v1_20260521.md) 的实施参考附录：

- **主设计文档**：架构决策、kind 分类、两层融合、文件布局、实施步骤、风险
- **本文档**：可直接使用的 R/Python 代码模板、WBC similarity 完整实现、splice ambient 两阶段代码、Step 0 前置修复、benchmark 工具、R 包对齐
