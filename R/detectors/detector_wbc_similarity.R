# =============================================================================
# R/detectors/detector_wbc_similarity.R — WBC 相似性反证检测器（kind = wbc_similarity）
# =============================================================================
# 设计文档：malignancy_detector_refactor_design_opencode_v1_20260521.md §2.3 / §3.1 / §6 / §9 Step 6a
#
# §2.3：WBC similarity 是**反证/排除工具** —— 评估可疑恶性细胞与健康 WBC 亚型
# 的转录组相似性。相似性高 → 可能是误捕 WBC，不是恶性。31-WBC IsolationForest
# ensemble 的训练 + 打分在 Python 端 python/03b_wbc_similarity.py 完成，分数经
# adata.obs → 04_bridge → metadata.csv → meta 进入本检测器。
#
# §2.3：「R 端只读取 meta 中已有列，不训练、不打分、不用 reticulate」。本检测器
# 因此只有 read slot：从 ctx$meta 取 Python 写入的 WBC_Similarity_* 列，归一化
# 为 cell_evidence_long 的 wbc_similarity 行，交 fusion_anti.R（Layer 2）聚合成
# shadow 列。
#
# shadow 语义（§12）：V14c 阶段 weight=0 —— 评估行落盘供人工复核，**绝不**进入
# Anti_Evidence_Score 公式、绝不影响 Final_Subtype / z_aneu / 14 门控。V14d 才
# 激活权重。
#
# 优雅降级：Python 03b 尚未跑 → metadata.csv 无 WBC_Similarity_* 列 → meta 无
# 该列 → read() 返回 0 行长表（与 detector_numbat.R 缺工件同样处理）。此时
# fusion_anti 完全 no-op，benchmark golden 逐字节不变 —— Step 6a 的「shadow
# 不改 Final_Subtype；benchmark no-op」回归要求即由此保证。
#
# §4.1：detector 只 read、不 run。依赖 contract.R（由 load_detectors.R 先 source）。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# ctx = list(sample_dir, meta, config, logger)。只用 ctx$meta + ctx$config。
wbc_similarity_read <- function(ctx) {
  cfg <- (ctx$config$malignancy_detectors %||% list())$wbc_similarity %||% list()
  score_col     <- cfg$score_column        %||% "WBC_Similarity_Score"
  consensus_col <- cfg$consensus_column     %||% "WBC_Outlier_Consensus"
  hash_col      <- cfg$gene_set_hash_column %||% "WBC_Similarity_GeneSet_Hash"

  meta <- ctx$meta
  # Python 03b 未跑（或该样本未打分）→ 分数列缺失 → shadow no-op。
  if (is.null(meta) || !is.data.frame(meta) ||
      !score_col %in% colnames(meta) || nrow(meta) == 0L) {
    return(empty_evidence_long())
  }

  cells <- rownames(meta)
  score <- suppressWarnings(as.numeric(meta[[score_col]]))

  # WBC_Outlier_Consensus：多数模型判该细胞相对健康 WBC 离群（= 异常/可疑）。
  consensus <- if (consensus_col %in% colnames(meta)) {
    as.logical(meta[[consensus_col]])
  } else {
    rep(NA, length(cells))
  }
  # gene set MD5（provenance / invalidation），全样本同值 → 入 aux。
  gene_hash <- if (hash_col %in% colnames(meta) && length(meta[[hash_col]]) > 0L) {
    as.character(meta[[hash_col]][[1]])
  } else {
    NA_character_
  }

  # call：离群=TRUE → "tumor"（异常，沿用 EVIDENCE_CALL；与 fusion_anti.R 的
  # .anti_wbc_consensus「call=='tumor' 计共识」约定一致）；FALSE → "normal"；
  # NA → "not_evaluated"。
  call <- ifelse(is.na(consensus), "not_evaluated",
            ifelse(consensus, "tumor", "normal"))
  # status：有分数即 evaluated；分数 NA（该细胞未被打分）→ no_call。
  status   <- ifelse(is.na(score), "no_call", "evaluated")
  in_scope <- !is.na(score)

  make_evidence_rows(
    cell            = cells,
    detector        = "wbc_similarity",
    kind            = "wbc_similarity",
    status          = status,
    in_scope        = in_scope,
    call            = call,
    score           = score,            # [0,1]，越高越像健康 WBC
    tier            = "missing",        # wbc_similarity 无 CNV tier 语义
    source_artifact = cfg$reference_dir %||% NA_character_,
    params_hash     = detector_params_hash(list(
                        score_col = score_col, consensus_col = consensus_col,
                        hash_col = hash_col, gene_set_hash = gene_hash)),
    aux             = list(list(gene_set_hash = gene_hash))
  )
}

register_detector_constructor("wbc_similarity", function(cfg, name) {
  new_detector(
    name     = name,
    kind     = cfg$kind %||% "wbc_similarity",
    read     = wbc_similarity_read,
    enabled  = cfg$enabled %||% TRUE,
    weight   = cfg$weight  %||% 0.0,    # shadow：weight=0，不进反证公式（§12）
    requires = character(0)             # 读 meta 列，无 sample_dir 工件依赖
  )
})
