# =============================================================================
# R/detectors/detector_splice.R — splice ambient 反证检测器（kind = splice）
# =============================================================================
# ── SUNSET 2026-05-24 ─────────────────────────────────────────────────────────
# 本检测器在 fusion_anti 链中 weight=0 + config enabled=false → no-op。
# 4b-2 校准两次 clean fail（v1 + v2b），per-cell panel uf 范式物理不可行 —
# panel uf 由基因体 intron 长度比例决定，soup 与 intrinsic 在相同 UMI 深度下 uf
# 完全一致（详见 configs/splice_calibration/v2b_gate5_20260524.yaml::
# post_hoc_diagnostics.matched_umi_bin_finding）。
# 本文件保留是因为 read() 路径对 RNA velocity / per-intron retention 等独立
# 分析仍是有用基础设施（matrix 解析 + barcode 对齐 + panel 配置驱动）。
# **不要把 enabled 翻 true**：splice ambient 检测已结案；若要救须另起立项
# （per-intron IR / burst statistics / 多特征 ML），不在 panel-uf 范式内。
# ──────────────────────────────────────────────────────────────────────────────
#
# 历史设计文档（保留作上下文）：
#   - malignancy_detector_refactor_design_opencode_v1_20260521.md §2.4 / §7.2 / §9 Step 6b
#   - claude_detector_splice_ambient_design_20260521.md（细化子设计，§3 检测器逻辑）
#
# §2.4：splice 检测器用 spliced / unspliced（成熟 / 新生 mRNA）比值判别：可疑细胞
# 内检出的白细胞标志物，是该细胞自身主动转录（unspliced 含内含子的 pre-mRNA →
# genuine），还是 ambient 污染（spliced 成熟 mRNA → 削弱 hema_imprint）。
#
# 本检测器只有 read slot（§4.1）：读 STARsolo Velocyto 三矩阵（4b-0 已验证后端
# 前提：barcodes/features 与 GeneFull* 逐字节一致 → 零条码工程），对 panel L
# （白细胞基因）做 per-cell 聚合，产 cell_evidence_long 的 splice 行。重计算
# （STARsolo Velocyto feature）在 Phase A 完成，不在此重跑。
#
# ── score 方向（与 fusion_anti.R 实现对齐，非 splice 设计 §4 的 ambient_score）──
# fusion_anti.R 的 compute_anti_evidence_shadow() 把 splice 行的 `score` 当作
# unspliced fraction = Genuine_Hema_Transcription_Score（高 = genuine），
# Ambient = 1 - genuine。splice 设计文档 §4 写的是 ambient_score（高 = ambient），
# 那是 fusion_anti.R 落地前的旧表述。**以实现代码为准**：本检测器
#   score = uf_L = U_L / (U_L + S_L)   —— panel L 的 unspliced fraction，高 = genuine。
#
# ── 行粒度：per-cell，panel 聚合（splice 设计 §3.2/§3.3 规则 10）──
# 每个 meta 细胞产一行，score = panel L 聚合后的 uf_L。**不产 per-gene-cell 行**
# —— 稀有细胞白细胞基因低计数，单基因 unspliced 由抽样噪声主导，禁止单基因判读。
# fusion_anti.R 的 .anti_cell_mean 对 1 行/细胞 取均值即其自身，兼容。
#
# ── call 列：用 EVIDENCE_CALL 通用枚举 ──
# contract.R 的 EVIDENCE_CALL 固定 4 值且严格校验；splice 专属的
# ambient_leuko/intrinsic_leuko 校准枚举无处安放 → 沿用 wbc_similarity 先例：
# call 列用通用值（评估到 = "uncertain"，否则 "not_evaluated"），校准后的
# splice_call 入 aux（Part A 留 NA，4b-2 校准卡点落地后填）。fusion_anti.R 不读
# splice 行的 call，只读 score，故此映射对 shadow 融合无影响。
#
# ── Part A 范围（§7.2）──
# 本步只产「测量值」（uf_L / uf_global / U_L / S_L）+ shadow 长表行，**不消费进
# 任何门控或评分**。per-run 自适应卡点、uf_C 细胞内对照、splice_delta、soup 参照
# 是 4b-2 校准范围（需健康对照 + spike-in），不在 6b Part A。
#
# ── shadow / 优雅降级 ──
# config splice_ambient.enabled 默认 false（4b-1 给生产 run_preprocess.sh 加
# Velocyto feature、各批次滚动重跑 BAM 后才逐样本开启）。enabled=false →
# registry read_detector() 短路返回 0 行，golden 6/6 逐字节不变。Velocyto 矩阵
# 缺失（样本未重跑）→ read() 返回 0 行长表（沿用 wbc_similarity / detector_numbat
# 缺工件先例；比 splice 设计 §2.2「显式 not_evaluated 行」更稳 —— 0 行保证即便
# 误开 enabled 也不污染 cell_evidence_long.csv、不破 golden）。
#
# 平台经验（4b-0 实测）：unspliced fraction 平台差异巨大 —— dapu ~36.6% vs
# xingeyuan_v3 ~7.7%（均健康 WBC）。本检测器只产测量值、不分芯片；4b-2 校准
# 必须按芯片分层定卡点（设计 §6）。
#
# §4.1：detector 只 read、不 run。依赖 contract.R（由 load_detectors.R 先 source）。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# velocyto_dir 模板 → 实际目录。生产 STARsolo 产物在 starsolo_batch/output 下，
# 非 sample_dir 相对（故不登记 REQUIREMENT_PATHS token），用 {sid} 占位替换。
.splice_velocyto_dir <- function(cfg, sid) {
  tmpl <- cfg$velocyto_dir %||%
    paste0(Sys.getenv("STARSOLO_OUT_DIR", "/path/to/starsolo_output"), "/output/{sid}/{sid}.Solo.out/Velocyto/raw")
  gsub("{sid}", sid, tmpl, fixed = TRUE)
}

# panel L 白细胞基因集：config identity_axes 的若干轴 + extra（splice 设计 §5）。
.splice_panel_genes <- function(config, cfg) {
  axes   <- config$identity_axes %||% list()
  groups <- cfg$leuko_panel$genes_from_identity_axes %||%
            c("Myeloid", "Lymphoid", "Neutrophil")
  extra  <- cfg$leuko_panel$extra %||% "PTPRC"
  genes  <- unlist(axes[groups], use.names = FALSE)
  unique(as.character(c(genes, extra)))
}

# meta 细胞 barcode ↔ Velocyto barcodes.tsv 对齐：先精确匹配；命中率低再剥去
# 末尾 -<digits> 后缀重试（splice 设计 §2.1：仅需统一 -1 后缀）。
# 返回 list(meta_idx, velo_idx) —— 命中细胞在 meta / velocyto 中的下标，等长。
.splice_match_barcodes <- function(meta_cells, velo_bc) {
  m <- match(meta_cells, velo_bc)
  if (sum(!is.na(m)) < 0.5 * length(meta_cells)) {
    strip <- function(x) sub("-[0-9]+$", "", x)
    m <- match(strip(meta_cells), strip(velo_bc))
  }
  hit <- which(!is.na(m))
  list(meta_idx = hit, velo_idx = m[hit])
}

# ctx = list(sample_dir, meta, config, logger)。
splice_read <- function(ctx) {
  cfg  <- (ctx$config$malignancy_detectors %||% list())$splice_ambient %||% list()
  meta <- ctx$meta
  if (is.null(meta) || !is.data.frame(meta) || nrow(meta) == 0L) {
    return(empty_evidence_long())
  }
  sid      <- basename(ctx$sample_dir %||% "")
  velo_dir <- .splice_velocyto_dir(cfg, sid)

  sp_f   <- file.path(velo_dir, "spliced.mtx")
  un_f   <- file.path(velo_dir, "unspliced.mtx")
  am_f   <- file.path(velo_dir, "ambiguous.mtx")
  feat_f <- file.path(velo_dir, "features.tsv")
  bc_f   <- file.path(velo_dir, "barcodes.tsv")

  # 优雅降级：Velocyto 矩阵缺失（样本未重跑 BAM）→ 0 行长表 → fusion no-op。
  if (!all(file.exists(c(sp_f, un_f, feat_f, bc_f)))) {
    return(empty_evidence_long())
  }
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    return(empty_evidence_long())
  }

  min_umi   <- as.numeric(cfg$min_leuko_umi %||% 12)
  panel_ver <- cfg$leuko_panel$version %||% "v1_20260521"
  panel     <- .splice_panel_genes(ctx$config, cfg)

  # ── 读 features / barcodes / 三矩阵 ────────────────────────────────────────
  feats     <- utils::read.delim(feat_f, header = FALSE, stringsAsFactors = FALSE,
                                 colClasses = "character")
  gene_sym  <- feats[[min(2L, ncol(feats))]]            # col2 = symbol
  velo_bc   <- readLines(bc_f, warn = FALSE)
  panel_idx <- which(gene_sym %in% panel)
  if (length(panel_idx) == 0L) {                         # panel 一个都没匹配上
    return(empty_evidence_long())
  }

  sp <- Matrix::readMM(sp_f)                             # genes × cells
  un <- Matrix::readMM(un_f)
  am <- if (file.exists(am_f)) tryCatch(Matrix::readMM(am_f),
                                        error = function(e) NULL) else NULL

  cells_all <- rownames(meta)
  mb        <- .splice_match_barcodes(cells_all, velo_bc)
  ci        <- mb$velo_idx                               # velocyto 列下标（命中细胞）

  rows <- list()

  # ── 命中细胞：算 panel uf_L + 全转录组 uf_global ──────────────────────────
  if (length(ci) > 0L) {
    U_L <- as.numeric(Matrix::colSums(un[panel_idx, ci, drop = FALSE]))
    S_L <- as.numeric(Matrix::colSums(sp[panel_idx, ci, drop = FALSE]))
    A_L <- if (!is.null(am)) {
      as.numeric(Matrix::colSums(am[panel_idx, ci, drop = FALSE]))
    } else rep(NA_real_, length(ci))
    U_g <- as.numeric(Matrix::colSums(un[, ci, drop = FALSE]))
    S_g <- as.numeric(Matrix::colSums(sp[, ci, drop = FALSE]))

    tot_L     <- U_L + S_L
    uf_L      <- ifelse(tot_L > 0, U_L / tot_L, NA_real_)
    uf_global <- ifelse((U_g + S_g) > 0, U_g / (U_g + S_g), NA_real_)
    amb_frac  <- ifelse(!is.na(A_L) & (tot_L + A_L) > 0, A_L / (tot_L + A_L), NA_real_)

    in_scope <- tot_L >= min_umi
    # status：panel UMI 充足 → evaluated；无白细胞信号 / UMI 不足 → no_call。
    status   <- ifelse(in_scope, "evaluated", "no_call")
    fb <- ifelse(tot_L == 0, "no_leuko_signal",
            ifelse(!in_scope, "insufficient_leuko_umi", ""))
    call  <- ifelse(in_scope, "uncertain", "not_evaluated")
    score <- ifelse(in_scope, uf_L, NA_real_)
    # tier：仅按 UMI 支持度，不夸大 —— 分离置信度需 4b-2 校准，Part A 不出 "high"。
    tier  <- ifelse(!in_scope, "missing",
              ifelse(tot_L >= 3 * min_umi, "moderate", "low"))

    aux <- lapply(seq_along(ci), function(k) list(
      U_L = U_L[k], S_L = S_L[k], A_L = A_L[k],
      uf_L = uf_L[k], uf_global = uf_global[k], ambiguous_frac = amb_frac[k],
      n_panel_genes = length(panel_idx),
      panel_version = panel_ver,
      splice_call   = NA_character_     # 校准枚举，4b-2 卡点落地后填
    ))

    rows[[length(rows) + 1L]] <- make_evidence_rows(
      cell            = cells_all[mb$meta_idx],
      detector        = "splice", kind = "splice",
      status          = status, in_scope = in_scope,
      call            = call,  score = score, tier = tier,
      source_artifact = velo_dir,
      params_hash     = detector_params_hash(list(
                          panel = sort(panel), min_umi = min_umi,
                          panel_version = panel_ver,
                          velocyto_dir = cfg$velocyto_dir %||% "<default>")),
      fallback_reason = fb,
      aux             = aux
    )
  }

  # ── 未命中细胞：meta 有但 Velocyto barcodes 无 → no_call 行 ─────────────────
  miss <- setdiff(seq_len(nrow(meta)), mb$meta_idx)
  if (length(miss) > 0L) {
    rows[[length(rows) + 1L]] <- make_evidence_rows(
      cell            = cells_all[miss],
      detector        = "splice", kind = "splice",
      status          = "no_call", in_scope = FALSE,
      call            = "not_evaluated", tier = "missing",
      source_artifact = velo_dir,
      fallback_reason = "cell_not_in_velocyto"
    )
  }

  if (length(rows) == 0L) return(empty_evidence_long())
  do.call(rbind, c(rows, list(make.row.names = FALSE)))
}

register_detector_constructor("splice_ambient", function(cfg, name) {
  new_detector(
    name     = name,
    kind     = cfg$kind %||% "splice",
    read     = splice_read,
    enabled  = cfg$enabled %||% FALSE,   # 默认 false：4b-1 重跑 BAM 后逐样本开启
    weight   = cfg$weight  %||% 0.0,     # shadow：weight=0，不进反证公式
    requires = character(0)              # Velocyto 路径 config 驱动，非 sample_dir 相对
  )
})
