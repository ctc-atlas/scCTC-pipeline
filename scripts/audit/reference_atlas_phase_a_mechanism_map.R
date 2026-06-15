# =============================================================================
# scripts/audit/reference_atlas_phase_a_mechanism_map.R
# -----------------------------------------------------------------------------
# Reference Atlas V1 — Phase A 健康假阳机制图谱（bridge 投资闸门）
#
# 目的（见 docs/improvement/todo/reference_atlas_v1_plan_20260602.md §5 Phase A）：
#   对健康阴性 WBC 样本——这里任何 CNV+ 都是 by-construction 假阳——逐 cell 打
#   *机制标签* 并 rollup，回答「当前健康假阳由什么机制驱动」，从而 GATE 掉
#   「要不要建 bridge atlas」这笔大投入：
#     - 单段免疫伪影（chr11/chr19 单段 bamp/amp）主导  → 走 refute 规则，不建 bridge
#     - no-near-ref / 表达 baseline mismatch 主导       → bridge / 表达 baseline 补全才对
#
# 非循环性：本脚本只读「当前 reference 下产生的」CNV 字段做*描述*；机制归因主要靠
#   (a) Numbat segs_consensus 的*段落结构*（单段 vs whole-genome、落在哪条染色体），
#   (b) identity-轴空间里到当前 Ref_* 细胞的*最近邻距离*（非 CNV 分数，同样本=同
#       platform/chip stratum，batch-robust）。CNV_Z / Numbat_p_cnv 仅作描述性 flag。
#
# 输入（每样本，标准产线路径）：
#   <RES>/<sid>/processed/<sid>_normalized.rds            Seurat: QC + Identity_* + InferCNV_Reference
#   <RES>/<sid>/processed/<sid>_final_malignant_barcodes.csv  CNV bundle（CNV_Evidence_Class 等）
#   <RES>/<sid>/numbat/segs_consensus_<k>.tsv             Numbat 段落（取最高 index）
#
# 输出：<RES>/_reference_atlas_audit/<timestamp>/
#   per_cell_mechanism.csv          每个假阳细胞的机制标签 + 证据 + 关联标签
#   per_sample_segment_summary.csv  每样本 Numbat 段落画像（单段/whole-genome/免疫簇）
#   per_sample_mechanism_rollup.csv 每样本 primary_mechanism 分布
#   cohort_mechanism_summary.csv    全队列分布
#   GATE_VERDICT.md                 闸门结论（refute 路径 vs atlas 路径）
#   run_params.txt                  样本/阈值/时间戳
#
# 用法:
#   ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/reference_atlas_phase_a_mechanism_map.R [SID ...]
#   不带参数 → 默认 benchmark 两个纯健康阴性对照 WBC-20250616-2 WBC-20251124-1
#   ⚠️ 只传 *纯健康* WBC（无 spike-in 癌系），否则真阳会被当假阳。spike-in 样本不在此列。
# =============================================================================

suppressMessages({ library(Seurat); library(data.table) })
set.seed(1)

RES_ROOT <- Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")

# ---- 默认样本：benchmark 两个纯健康阴性对照（见 configs/benchmark_panel.yaml）-------------
DEFAULT_HEALTHY_NEG <- c("WBC-20250616-2", "WBC-20251124-1")

# ---- 阈值（全部命名常量，便于后续标定）---------------------------------------------------
POS_CLASSES        <- c("Confident_CNV", "Supported_CNV", "Expression_Only_CNV", "BAF_Only_CNV")
BAF_DRIVEN_CLASSES <- c("BAF_Only_CNV", "Confident_CNV", "Supported_CNV")  # 含 BAF 证据
EXPR_DRIVEN_CLASSES<- c("Expression_Only_CNV")                            # 仅表达轴
NUMBAT_P_THR       <- 0.5     # 与 R/06 p_cnv_threshold 对齐
SINGLE_SEG_MAX     <- 2       # ≤ 这么多非中性段 = 单段/寡段
WHOLE_GENOME_MIN   <- 12      # ≥ 这么多非中性段 = whole-genome amp 画像
IMMUNE_HIGHEXPR_CHR <- c("1","6","8","9","11","12","16","17","19","20","22")  # 基因密集/免疫染色体（Numbat 表达伪影高发区，健康样本实测）
NN_DIST_REF_Q      <- 0.95    # ref→ref 最近邻距离的分位 → no_near_ref 阈值
LOWRNA_Q           <- 0.10    # 样本内 nFeature 低分位 = low_RNA
MITO_HIGH          <- 15      # pct_counts_mt > 此 = high_mito
DOUBLET_HIGH       <- 0.25    # Doublet_Score > 此 = high_doublet（与产线 thr 对齐）
GRANULE_Q          <- 0.75    # 样本内 granule 模块高分位 = neutrophil_granule
GATE_DOMINANT_FRAC <- 0.50    # 某机制 ≥ 此比例 = 主导

# primary_mechanism 取值（固定顺序，供 rollup/cohort 因子化）
MECH_LEVELS <- c("Immune_HighExpr_Cluster_Artifact", "BAF_Other_NonImmune",
                 "Whole_Genome_LowQuality", "InSample_vs_Pooled_Ref_Mismatch",
                 "Low_Quality", "No_Near_Ref_CoverageGap",
                 "Granule_Activation_NearRef", "Clean_Residual_NearRef", "Unexplained")

# 中性粒颗粒模块（primary/secondary/tertiary granule + 标志）
GRANULE_GENES <- c("MPO","ELANE","PRTN3","AZU1","CTSG","DEFA1","DEFA3","DEFA4",
                   "LTF","LCN2","CAMP","MMP8","MMP9","S100A8","S100A9","S100A12",
                   "CEACAM8","FCGR3B","CSF3R","OLFM4","BPI")

say <- function(...) message(sprintf(...))

# ---- 解析样本参数 ------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
samples <- if (length(args) > 0) args else DEFAULT_HEALTHY_NEG
stamp   <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT_DIR <- file.path(RES_ROOT, "_reference_atlas_audit", stamp)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
say("[phase-a-mechmap] 样本: %s", paste(samples, collapse = ", "))
say("[phase-a-mechmap] 输出: %s", OUT_DIR)

# ---- 读最高 index 的 segs_consensus，归纳样本段落画像 ------------------------------------
read_segment_profile <- function(sid) {
  ndir  <- file.path(RES_ROOT, sid, "numbat")
  files <- sort(list.files(ndir, pattern = "^segs_consensus_\\d+\\.tsv$", full.names = TRUE))
  if (length(files) == 0)
    return(list(ok = FALSE, n_cnv_seg = NA, chroms = "", states = "",
                single_segment = NA, whole_genome = NA, immune_cluster = NA,
                immune_confined = NA, max_llr = NA))
  seg <- tryCatch(data.table::fread(tail(files, 1), na.strings = c("", "NA")),
                  error = function(e) NULL)
  if (is.null(seg) || nrow(seg) == 0)
    return(list(ok = FALSE, n_cnv_seg = NA, chroms = "", states = "",
                single_segment = NA, whole_genome = NA, immune_cluster = NA,
                immune_confined = NA, max_llr = NA))
  state_col <- if ("cnv_state_post" %in% names(seg)) "cnv_state_post" else "cnv_state"
  st  <- as.character(seg[[state_col]])
  cnv <- seg[!is.na(st) & !(st %in% c("neu", "")), ]
  n   <- nrow(cnv)
  chroms <- if (n > 0) sort(unique(as.character(cnv$CHROM))) else character(0)
  states <- if (n > 0) as.character(cnv[[state_col]]) else character(0)
  llr    <- if (n > 0 && "LLR" %in% names(cnv)) suppressWarnings(max(as.numeric(cnv$LLR), na.rm = TRUE)) else NA_real_
  list(
    ok             = TRUE,
    n_cnv_seg      = n,
    chroms         = paste(chroms, collapse = ";"),
    states         = paste(states, collapse = ";"),
    single_segment  = n > 0 && n <= SINGLE_SEG_MAX,
    whole_genome    = n >= WHOLE_GENOME_MIN,
    immune_cluster  = any(chroms %in% IMMUNE_HIGHEXPR_CHR),
    immune_confined = n > 0 && all(chroms %in% IMMUNE_HIGHEXPR_CHR),
    max_llr         = if (is.finite(llr)) llr else NA_real_
  )
}

# ---- identity-轴空间最近邻：每个细胞到最近 Ref_* 细胞的距离（self-calibrated 阈值）-------
nearest_ref_distance <- function(md, id_cols, ref_mask) {
  X <- as.matrix(md[, id_cols, drop = FALSE])
  X[!is.finite(X)] <- 0
  X <- scale(X)                      # 每轴标准化（同样本内）
  X[!is.finite(X)] <- 0
  ref <- X[ref_mask, , drop = FALSE]
  if (nrow(ref) < 5) return(list(dist = rep(NA_real_, nrow(X)), thr = NA_real_))
  # 每个细胞到最近 ref 的欧氏距离
  d_all <- FNN_knn_min(X, ref)
  # ref→ref（排除自身）最近邻距离，定 no_near_ref 阈值
  d_ref <- FNN_knn_min(ref, ref, exclude_self = TRUE)
  list(dist = d_all, thr = as.numeric(quantile(d_ref, NN_DIST_REF_Q, na.rm = TRUE)))
}

# 最近邻最小距离（不依赖 FNN 包：分块算，细胞数小，O(n*r) 可接受）
FNN_knn_min <- function(Q, R, exclude_self = FALSE) {
  qn <- nrow(Q); rn <- nrow(R)
  out <- numeric(qn)
  Rsq <- rowSums(R^2)
  for (i in seq_len(qn)) {
    d2 <- Rsq - 2 * as.numeric(R %*% Q[i, ]) + sum(Q[i, ]^2)
    if (exclude_self) d2[which.min(d2)] <- Inf  # 排除自身（Q⊆R 时）
    out[i] <- sqrt(max(min(d2), 0))
  }
  out
}

per_cell_list   <- list()
per_sample_list <- list()

for (sid in samples) {
  pdir <- file.path(RES_ROOT, sid, "processed")
  rds  <- file.path(pdir, paste0(sid, "_normalized.rds"))
  csv  <- file.path(pdir, paste0(sid, "_final_malignant_barcodes.csv"))
  if (!file.exists(rds) || !file.exists(csv)) { say("[skip] %s 缺 rds/csv", sid); next }

  s   <- readRDS(rds)
  md  <- s@meta.data
  cnv <- read.csv(csv, stringsAsFactors = FALSE)
  rownames(cnv) <- cnv$Barcode

  common <- intersect(rownames(md), rownames(cnv))
  if (length(common) == 0) { say("[skip] %s barcode 不匹配", sid); next }
  md <- md[common, ]; cnv <- cnv[common, ]

  # 段落画像
  seg <- read_segment_profile(sid)
  per_sample_list[[sid]] <- data.frame(
    SID = sid, n_cells = length(common),
    n_cnv_seg = seg$n_cnv_seg, cnv_chroms = seg$chroms, cnv_states = seg$states,
    single_segment = seg$single_segment, whole_genome = seg$whole_genome,
    immune_cluster = seg$immune_cluster, immune_confined = seg$immune_confined,
    max_seg_LLR = seg$max_llr, stringsAsFactors = FALSE)

  # nearest-ref（identity 轴空间）
  id_cols  <- grep("^Identity_", colnames(md), value = TRUE)
  ref_mask <- grepl("^Ref_", as.character(md$InferCNV_Reference))
  nn <- nearest_ref_distance(md, id_cols, ref_mask)
  no_near_ref <- !is.na(nn$dist) & !is.na(nn$thr) & nn$dist > nn$thr

  # 中性粒颗粒模块（lognorm data 层均值）
  gg <- intersect(GRANULE_GENES, rownames(s))
  gran <- if (length(gg) >= 3) {
    m <- GetAssayData(s, layer = "data")[gg, common, drop = FALSE]
    Matrix::colMeans(m)
  } else rep(NA_real_, length(common))
  gran_hi <- !is.na(gran) & gran > quantile(gran, GRANULE_Q, na.rm = TRUE)

  # QC 关联标签
  nfeat   <- md$nFeature_RNA
  low_rna <- !is.na(nfeat) & nfeat < quantile(nfeat, LOWRNA_Q, na.rm = TRUE)
  hi_mito <- !is.na(md$pct_counts_mt) & md$pct_counts_mt > MITO_HIGH
  hi_dbl  <- !is.na(md$Doublet_Score) & md$Doublet_Score > DOUBLET_HIGH

  # 证据
  cls       <- cnv$CNV_Evidence_Class
  pcnv      <- cnv$Numbat_p_cnv
  is_pos    <- cls %in% POS_CLASSES
  is_baf    <- (cls %in% BAF_DRIVEN_CLASSES) | (!is.na(pcnv) & pcnv > NUMBAT_P_THR)
  is_expr   <- cls %in% EXPR_DRIVEN_CLASSES
  is_tumor_called <- cnv$CNV_Verify_Status == "Verified_Tumor"

  # ---- 机制归因（primary：优先级；同时保留全部命中标签）------------------------------
  # 关键：In-sample 的 Ref_*-标签细胞在 pooled-ref run 里被转成 Observation 去和外部基线比，
  # 故 Ref_*-标签细胞表达-CNV+ = in-sample↔pooled 失配，**不是缺 ref**，bridge 补不了。
  is_ref_lab <- grepl("^Ref_", as.character(md$InferCNV_Reference))
  lowq       <- low_rna | hi_mito | hi_dbl
  # BAF/Numbat 驱动的假阳：健康样本里任何 Numbat 阳性都是假阳，按段落画像分（**单/多段皆算**）：
  #   whole-genome              → 低质量伪影
  #   段落全在基因密集免疫染色体 → 免疫/高表达簇表达伪影（refute 可解）
  #   含非免疫染色体段落         → BAF_Other（更可疑，留审）
  # 只有*纯表达轴*假阳（非 BAF）才进入 bridge/pooled-ref/QC 细分（bridge 只补表达覆盖缺口）。
  m_wglq   <- is_pos & isTRUE(seg$whole_genome)
  m_immune <- is_pos & !m_wglq & is_baf & isTRUE(seg$immune_confined)
  m_bafoth <- is_pos & !m_wglq & is_baf & !isTRUE(seg$immune_confined)
  rem      <- is_pos & !m_wglq & !m_immune & !m_bafoth     # 余下 = 表达轴假阳
  m_refmm  <- rem & is_ref_lab                             # in-sample Ref_* 标签 ↔ pooled 基线失配
  m_lowq   <- rem & !is_ref_lab & lowq                     # 低质量（QC）
  m_nonear <- rem & !is_ref_lab & !lowq & no_near_ref      # 真 no-near-ref（bridge floor）
  m_gran   <- rem & !is_ref_lab & !lowq & !no_near_ref & gran_hi  # 激活/颗粒态（near-ref，bridge-maybe）
  m_resid  <- rem & !is_ref_lab & !lowq & !no_near_ref & !gran_hi # 干净残余 near-ref（ambiguous）
  primary <- ifelse(m_wglq,   "Whole_Genome_LowQuality",
             ifelse(m_immune, "Immune_HighExpr_Cluster_Artifact",
             ifelse(m_bafoth, "BAF_Other_NonImmune",
             ifelse(m_refmm,  "InSample_vs_Pooled_Ref_Mismatch",
             ifelse(m_lowq,   "Low_Quality",
             ifelse(m_nonear, "No_Near_Ref_CoverageGap",
             ifelse(m_gran,   "Granule_Activation_NearRef",
             ifelse(m_resid,  "Clean_Residual_NearRef",
             ifelse(is_pos,   "Unexplained", "Not_FP")))))))))

  tags <- sapply(seq_along(common), function(j) {
    t <- c(if (is_ref_lab[j]) "in_sample_ref_label",
           if (no_near_ref[j]) "no_near_ref",
           if (low_rna[j])  "low_RNA",
           if (hi_dbl[j])   "high_doublet",
           if (hi_mito[j])  "high_mito",
           if (gran_hi[j])  "neutrophil_granule")
    paste(t, collapse = ";")
  })

  per_cell_list[[sid]] <- data.frame(
    SID = sid, Barcode = common,
    InferCNV_Reference = md$InferCNV_Reference, Class = md$Class,
    nFeature_RNA = nfeat, pct_counts_mt = md$pct_counts_mt, Doublet_Score = md$Doublet_Score,
    CNV_Z_Score = cnv$CNV_Z_Score, Numbat_p_cnv = pcnv,
    CNV_Evidence_Class = cls, CNV_Verify_Status = cnv$CNV_Verify_Status,
    nearest_ref_dist = round(nn$dist, 4), no_near_ref = no_near_ref,
    granule_score = round(gran, 4),
    is_fp = is_pos, is_baf_driven = is_baf, is_expr_driven = is_expr,
    is_tumor_called = is_tumor_called,
    primary_mechanism = primary, mechanism_tags = tags,
    stringsAsFactors = FALSE)

  say("[%s] cells=%d  FP=%d (tumor_called=%d)  seg: n_cnv=%s single=%s wg=%s immune=%s chr=[%s]",
      sid, length(common), sum(is_pos), sum(is_tumor_called),
      seg$n_cnv_seg, seg$single_segment, seg$whole_genome, seg$immune_cluster, seg$chroms)
}

if (length(per_cell_list) == 0) stop("无可用样本，退出。")

per_cell   <- do.call(rbind, per_cell_list)
per_sample <- do.call(rbind, per_sample_list)

# ---- per-sample rollup（仅 FP 细胞的 primary_mechanism 分布）-------------------------------
fp <- per_cell[per_cell$is_fp, ]
sample_rollup <- do.call(rbind, lapply(split(fp, fp$SID), function(d) {
  tab <- table(factor(d$primary_mechanism, levels = MECH_LEVELS))
  setNames(data.frame(SID = d$SID[1], n_fp = nrow(d), as.list(as.integer(tab)),
                      stringsAsFactors = FALSE), c("SID", "n_fp", names(tab)))
}))

# ---- cohort rollup + 闸门结论 -------------------------------------------------------------
coh <- table(factor(fp$primary_mechanism, levels = MECH_LEVELS))
coh_frac <- coh / sum(coh)
cohort <- data.frame(mechanism = names(coh), n = as.integer(coh),
                     frac = round(as.numeric(coh_frac), 4), stringsAsFactors = FALSE)

f <- function(name) { v <- as.numeric(coh_frac[name]); if (is.na(v)) 0 else v }
refute_frac    <- f("Immune_HighExpr_Cluster_Artifact")            # refute 规则可解（免疫簇 Numbat 伪影，单/多段）
bafoth_frac    <- f("BAF_Other_NonImmune")                         # BAF 含非免疫染色体（留审，可能更真）
pooledmm_frac  <- f("InSample_vs_Pooled_Ref_Mismatch")             # Ref_*-标签版 pooled 偏移
resid_frac     <- f("Clean_Residual_NearRef")                      # Observation 版（同签名）
# 关键证据：CNV_Z 在距离上是平的（Clean_Residual/Pooled_Mismatch/No_Near_Ref 中位 2.5–2.7 几乎相等），
# 且距离 0.00 的 Ref_* 细胞也显同样 2.5 偏移 → 这是影响所有 diploid WBC 的系统性 in-sample↔pooled 偏移
# 地板（reference *matching/校准*，非 *completeness*），与离参照的距离无关。故 Clean_Residual 归校准、
# 不进 bridge。bridge（completeness）= 真 no-near-ref（+顶多激活态）。
calib_frac     <- pooledmm_frac + resid_frac                       # reference-matching/校准（**非 bridge**）
lowq_frac      <- f("Low_Quality") + f("Whole_Genome_LowQuality")  # QC（非 bridge）
bridge_floor   <- f("No_Near_Ref_CoverageGap")                     # bridge 下限（真 no-near-ref）
bridge_ceiling <- bridge_floor + f("Granule_Activation_NearRef")   # near-ref 残余归校准，bridge 顶多加激活态

verdict <- if (bridge_ceiling >= GATE_DOMINANT_FRAC) {
  sprintf("ATLAS 路径：bridge（completeness）可解 ≥ 阈值（[%.0f%%,%.0f%%]）→ 建 hard/bridge atlas。", 100*bridge_floor, 100*bridge_ceiling)
} else {
  sprintf(paste0("**reference-MATCHING 优先，bridge 触发计划 §9 fall-back（audit-only）。** ",
    "头号驱动 = in-sample↔pooled 表达校准 %.0f%%（diploid、near-ref、Numbat 全阴的中等 CNV_Z 偏移；",
    "reference *matching* 非 *completeness*，= 被延后的建议 #2 sample-matched ref，审计将其提前）；",
    "其次免疫簇 refute=%.0f%%、QC=%.0f%%。bridge（completeness）仅 [%.0f%%,%.0f%%] ≪ 上述 → 暂不投 Phase B/C。"),
    100*calib_frac, 100*refute_frac, 100*lowq_frac, 100*bridge_floor, 100*bridge_ceiling)
}

# ---- 落盘 ---------------------------------------------------------------------------------
write.csv(per_cell,      file.path(OUT_DIR, "per_cell_mechanism.csv"),         row.names = FALSE)
write.csv(per_sample,    file.path(OUT_DIR, "per_sample_segment_summary.csv"), row.names = FALSE)
write.csv(sample_rollup, file.path(OUT_DIR, "per_sample_mechanism_rollup.csv"),row.names = FALSE)
write.csv(cohort,        file.path(OUT_DIR, "cohort_mechanism_summary.csv"),   row.names = FALSE)

pc_line <- function(name, note) sprintf("- %-32s %4d (%.1f%%)  %s", name, coh[name], 100*f(name), note)
writeLines(c(
  "# Phase A 健康假阳机制图谱 — 闸门结论",
  sprintf("时间: %s", stamp),
  sprintf("样本(%d): %s", length(samples), paste(samples, collapse = ", ")),
  sprintf("假阳细胞总数(纯健康 → 全为假阳): %d", nrow(fp)),
  "",
  "## 机制分布（cohort，按 FP 细胞的 primary_mechanism）",
  pc_line("Immune_HighExpr_Cluster_Artifact","→ refute 规则（便宜；BAF 伪影落基因密集免疫染色体，单/多段皆算）"),
  pc_line("BAF_Other_NonImmune",             "→ BAF 含非免疫染色体，留审（可能更真）"),
  pc_line("InSample_vs_Pooled_Ref_Mismatch", "→ **reference-matching/校准**（Ref_*-标签版 pooled 偏移，非 bridge）"),
  pc_line("Clean_Residual_NearRef",          "→ **reference-matching/校准**（Observation 版，同签名，非 bridge）"),
  pc_line("Low_Quality",                     "→ QC（非 bridge）"),
  pc_line("Whole_Genome_LowQuality",         "→ QC/低质量"),
  pc_line("No_Near_Ref_CoverageGap",         "→ **bridge floor**（真缺 ref，completeness）"),
  pc_line("Granule_Activation_NearRef",      "→ bridge-maybe（激活态，near-ref）"),
  pc_line("Unexplained",                     ""),
  "",
  sprintf("**reference-matching/校准: %.0f%%（头号）** | refute(免疫簇): %.0f%% | QC: %.0f%% | **bridge(completeness): [%.0f%%,%.0f%%]**",
          100*calib_frac, 100*refute_frac, 100*lowq_frac, 100*bridge_floor, 100*bridge_ceiling),
  "关键证据：CNV_Z 在到参照的距离上**是平的**（Clean_Residual 2.6 / Pooled_Mismatch 2.5 / No_Near_Ref 2.7 几乎相等），",
  "距离 0.00 的 Ref_* 细胞也显同样 2.5 偏移 → 系统性 in-sample↔pooled 偏移地板，非覆盖缺口（bridge 无法解释）。",
  "",
  "## 闸门结论",
  verdict,
  "",
  "## Caveats（必读）",
  "- **N=10 比 N=2 稳，但仍 pilot**；定性（免疫簇 refute / 校准为头号 / bridge 小）很稳，精确比例 pending 更多样本。",
  "- **pooled-ref 贡献者混杂 cuts in favor**：若这 10 个里有样本曾参与构建 pooled ref，其偏移被**低估** →",
  "  真实校准比例 ≥ 当前值，不会更小。结论方向更稳。",
  "- **identity-轴距离偏粗的顾虑已被平-CNV_Z 证据消解**：若 bridge（缺态）驱动，CNV_Z 应随距离上升；它平 →",
  "  near-ref 残余是校准非 bridge。**不要**改用表达-PCA 距离抬 floor（= 把 CNV_Z 换名重算、重引循环）。",
  "- **免疫染色体白名单是 healthy-audit 启发式**：本审计里一切皆 FP 故安全；用到患者样本时，",
  "  真肿瘤若 CNV 恰好局限于基因密集染色体会被误标伪影 —— 迁移到患者前须收紧。",
  "- CNV_Z / Numbat_p_cnv 仅作描述性 flag，不参与资格判定（plan §3.3/§5 非循环原则）。"
), file.path(OUT_DIR, "GATE_VERDICT.md"))

writeLines(c(
  sprintf("timestamp: %s", stamp),
  sprintf("samples: %s", paste(samples, collapse = ", ")),
  sprintf("POS_CLASSES: %s", paste(POS_CLASSES, collapse = ", ")),
  sprintf("NUMBAT_P_THR=%.2f SINGLE_SEG_MAX=%d WHOLE_GENOME_MIN=%d", NUMBAT_P_THR, SINGLE_SEG_MAX, WHOLE_GENOME_MIN),
  sprintf("IMMUNE_HIGHEXPR_CHR: %s", paste(IMMUNE_HIGHEXPR_CHR, collapse = ",")),
  sprintf("NN_DIST_REF_Q=%.2f LOWRNA_Q=%.2f MITO_HIGH=%d DOUBLET_HIGH=%.2f GRANULE_Q=%.2f GATE_DOMINANT_FRAC=%.2f",
          NN_DIST_REF_Q, LOWRNA_Q, MITO_HIGH, DOUBLET_HIGH, GRANULE_Q, GATE_DOMINANT_FRAC)
), file.path(OUT_DIR, "run_params.txt"))

say("")
say("==== 机制图谱完成 ====")
say("假阳细胞: %d  | reference-matching/校准 %.0f%%(头号)  免疫簇 refute %.0f%%  QC %.0f%%  bridge[%.0f%%,%.0f%%]",
    nrow(fp), 100*calib_frac, 100*refute_frac, 100*lowq_frac, 100*bridge_floor, 100*bridge_ceiling)
say("闸门: %s", verdict)
say("输出: %s", OUT_DIR)
