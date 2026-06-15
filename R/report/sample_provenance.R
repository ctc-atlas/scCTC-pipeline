# =============================================================================
# R/report/sample_provenance.R — 统一样本溯源解析 + 报告头渲染
# =============================================================================
# 所有报告 PDF（主稀有细胞报告、R/09 整合临床报告 + pan-leuko 技术附录、
# clinical_genomics、R/12 患者联合）开头统一展示四项样本信息：
#   样本类型（外周血 / 胸水）· 样本来源（健康对照 / spike-in / 患者）·
#   芯片（样本处理列原值）· 平台（达普 / 新格元，= 单细胞捕获平台）
#
# 权威主源：docs/snapshots/scRNA-seq-list-*.csv（单细胞送样信息主表）。SID 与
# `保存路径` 列精确格匹配（复用 R/09 get_chip_type 的 read.csv + sid %in% row 逻辑，
# 多行引用字段能被 read.csv 正确合并；行 1 是 banner，行 2 是表头，行 3+ 是数据）。
# snapshot 无命中 / 未来新样本 → 退回 config（platform/disease）兜底，并在 source_note
# 标注「依据 config 推断」（rule #9：不静默兜底）。
#
# 设计：纯 base R，无外部依赖；可被 R/08(build.R)/R/09/R/12/clinical_genomics
# build.R 重复 source（用 if(!exists) 守卫避免重复定义副作用）。
# =============================================================================

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

# --- snapshot 读取（trim 后的矩阵 + 表头），路径兜底 -------------------------
# 返回 list(m, hdr) 或 NULL。供 record 查找 + sibling 继承复用，避免重复读盘。
.provenance_load_matrix <- function(snapshot_path = NULL, snapshot_dir = "docs/snapshots") {
  if (is.null(snapshot_path) || all(is.na(snapshot_path)) || !nzchar(snapshot_path)) {
    # cwd 兜底：优先相对 snapshot_dir，否则 $SCRNA_REPO_ROOT/<snapshot_dir>
    search_dirs <- unique(c(snapshot_dir,
      { rr <- Sys.getenv("SCRNA_REPO_ROOT", "")
        if (nzchar(rr)) file.path(rr, snapshot_dir) else character(0) }))
    cands <- character(0)
    for (d in search_dirs) {
      cands <- sort(Sys.glob(file.path(d, "scRNA-seq-list-*.csv")), decreasing = TRUE)
      if (length(cands) > 0) break
    }
    if (length(cands) == 0) return(NULL)
    snapshot_path <- cands[[1]]
  }
  if (!file.exists(snapshot_path)) return(NULL)
  df <- tryCatch(
    read.csv(snapshot_path, header = FALSE, stringsAsFactors = FALSE,
             check.names = FALSE, colClasses = "character", fill = TRUE),
    error = function(e) NULL)
  if (is.null(df) || nrow(df) < 3) return(NULL)
  m <- as.matrix(df); m[is.na(m)] <- ""; m <- trimws(m)
  list(m = m, hdr = m[2, ])  # 行 2 = 真实表头（行 1 是 "单细胞送样信息" banner）
}

# 返回匹配记录（命名字符向量，names = 表头行），无 snapshot / 无匹配返回 NULL。
.provenance_snapshot_record <- function(sid, snapshot_path = NULL,
                                        snapshot_dir = "docs/snapshots") {
  if (is.null(sid) || is.na(sid) || !nzchar(sid)) return(NULL)
  ld <- .provenance_load_matrix(snapshot_path, snapshot_dir)
  if (is.null(ld)) return(NULL)
  m <- ld$m
  rows <- which(apply(m, 1, function(r) sid %in% r))
  rows <- rows[rows >= 3]  # 仅数据行
  if (length(rows) == 0) return(NULL)
  rec <- m[rows[[1]], ]
  names(rec) <- ld$hdr
  rec
}

# 配对样本继承：snapshot 偶尔只在一个平台行填「样本来源」（如达普行写 "健康人2"，配对的
# 微孔行 RM*-2/-4 留空），导致同一 donor 的微孔版被默认归「患者」。当本样本来源为空时，按
# base 名（去 "-N" 后缀）找同 donor 的兄弟行，若有兄弟派生为 健康对照/spike-in 则继承。
# 仅在本样本来源为空时触发，且只继承非患者来源（继承患者无意义＝默认值），故不会改写已正确标注的样本。
.provenance_sibling_source <- function(sid, snapshot_path = NULL, snapshot_dir = "docs/snapshots") {
  if (is.null(sid) || is.na(sid) || !nzchar(sid)) return(NA_character_)
  base <- sub("-[0-9]+$", "", sid)
  if (identical(base, sid)) return(NA_character_)   # 无 -N 后缀 → 无配对概念
  ld <- .provenance_load_matrix(snapshot_path, snapshot_dir)
  if (is.null(ld)) return(NA_character_)
  m <- ld$m; hdr <- ld$hdr
  name_col   <- which(grepl("样本名称", hdr, fixed = TRUE))[1]
  src_col    <- which(grepl("样本来源", hdr, fixed = TRUE))[1]
  tissue_col <- which(grepl("样本/组织类型", hdr, fixed = TRUE))[1]
  if (is.na(name_col) || is.na(src_col)) return(NA_character_)
  sib_pat <- paste0("^", base, "-[0-9]+$")   # base 是 SID 式（字母数字+连字符），正则安全
  rows <- which(seq_len(nrow(m)) >= 3 & grepl(sib_pat, m[, name_col]) & m[, name_col] != sid)
  if (length(rows) == 0) return(NA_character_)
  found <- NA_character_
  for (r in rows) {
    s <- .derive_source(if (!is.na(tissue_col)) m[r, tissue_col] else "", m[r, src_col])
    if (identical(s, "spike-in")) return("spike-in")          # spike 优先（更具体）
    if (identical(s, "健康对照")) found <- "健康对照"
  }
  found  # 健康对照 或 NA（兄弟全是患者/空 → 不继承）
}

# 按表头列名子串取值（列名含长描述，如「分选方式（如大细胞分选、免疫细胞分选等）」）。
.rec_col <- function(rec, name_substr) {
  if (is.null(rec)) return("")
  idx <- which(grepl(name_substr, names(rec), fixed = TRUE))
  if (length(idx) == 0) return("")
  trimws(as.character(rec[[idx[[1]]]]))
}

# --- 样本来源三分类派生 -------------------------------------------------------
# spike-in 阳性对照：样本/组织类型列出现「WBC + 癌细胞系混样」（如 "WBC 19000 / SW620 1000"）。
# 健康对照：样本来源 == 健康人 且无混样。 其余：患者。
.spike_cell_lines <- c("SW620", "MDA-MB-231", "MDA-MB", "MDAMB", "HeLa", "SK-BR-3",
                       "SKBR3", "SK-BR3", "MCF7", "MCF-7", "A549", "PC9", "PC-9",
                       "H1975", "HCT116", "HT29", "HT-29", "T47D", "BT474")
.derive_source <- function(tissue, src_raw) {
  has_line <- any(vapply(.spike_cell_lines,
                         function(cl) grepl(cl, tissue, ignore.case = TRUE),
                         logical(1)))
  # 兜底混样启发式：WBC + "/" + 含数字计数的非 WBC token（防细胞系清单遗漏新系）
  spike_mix <- grepl("WBC", tissue, ignore.case = TRUE) &&
               grepl("/", tissue, fixed = TRUE) &&
               grepl("[0-9]", tissue)
  if (has_line || (spike_mix && !grepl("健康人?$", trimws(tissue)))) return("spike-in")
  if (grepl("健康", src_raw)) return("健康对照")
  "患者"  # src 为空（如部分 ctc 分选样本）或含癌种描述 → 患者
}

# --- 主解析器 ----------------------------------------------------------------
# 返回 list(sample_type, source, chip, platform_cn, source_note)。
# sample_cfg：config 中该样本的 entry（用于 platform/disease/source 兜底与覆盖）。
resolve_sample_provenance <- function(sid, sample_cfg = NULL, snapshot_path = NULL) {
  rec <- .provenance_snapshot_record(sid, snapshot_path)

  cfg_get <- function(key) tryCatch(as.character(sample_cfg[[key]] %||% ""),
                                    error = function(e) "")
  cfg_platform <- cfg_get("platform")
  platform_map <- c(droplet = "达普", microwell = "新格元")
  platform_cfg_cn <- if (nzchar(cfg_platform) && cfg_platform %in% names(platform_map))
                       platform_map[[cfg_platform]] else NA_character_

  prov <- list(sample_type = NA_character_, source = NA_character_,
               chip = NA_character_, platform_cn = NA_character_,
               source_note = "")

  if (!is.null(rec)) {
    tissue   <- .rec_col(rec, "样本/组织类型")
    src_raw  <- .rec_col(rec, "样本来源")
    chip_raw <- .rec_col(rec, "样本处理")
    seq_raw  <- .rec_col(rec, "测序类型")

    prov$sample_type <- if (grepl("胸水|pleural", paste(src_raw, tissue),
                                  ignore.case = TRUE)) "胸水" else "外周血"
    prov$chip <- if (nzchar(chip_raw)) chip_raw else NA_character_
    prov$platform_cn <-
      if (grepl("达普|dapu", seq_raw, ignore.case = TRUE)) "达普"
      else if (grepl("新格元|xingeyuan|singleron", seq_raw, ignore.case = TRUE)) "新格元"
      else platform_cfg_cn
    prov$source <- .derive_source(tissue, src_raw)
    # 配对继承：本行「样本来源」为空且默认归患者时，从同 donor 兄弟行继承 健康对照/spike-in
    # （修 snapshot 只在单平台行填源、配对微孔行留空 → 同 donor 微孔版被误标患者）。
    if (identical(prov$source, "患者") && !nzchar(src_raw)) {
      sib <- .provenance_sibling_source(sid, snapshot_path)
      if (!is.na(sib)) { prov$source <- sib; prov$source_note <- "来源继承自配对样本" }
    }
    # 并集兜底：snapshot 偶有漏记混样（如 WBC-20250616-2/-4 仅写 "WBC"），但 config
    # disease 标注了 spike → 升级 spike-in，避免把验证阳性对照误判健康对照。
    if (!identical(prov$source, "spike-in")) {
      disease <- cfg_get("disease")
      if (grepl("[Ss]pike|掺入", disease)) prov$source <- "spike-in"
    }
  } else {
    # snapshot 无命中 → config 兜底
    disease <- cfg_get("disease")
    prov$sample_type <- if (grepl("胸水|pleural", disease, ignore.case = TRUE))
                          "胸水" else "外周血"
    prov$platform_cn <- platform_cfg_cn
    prov$chip <- NA_character_
    # spike-in 只从显式信号（disease 含 spike）判定——绝不从 WBC- SID 前缀推断，否则会把
    # config 标 "Healthy Donor (WBC)" 的 snapshot 未命中健康对照误升级为 spike-in
    # （review 001-codex BLOCKING 2）。健康对照需 disease 含 healthy/健康 或 HD_ 前缀；
    # 二者皆无 → 保守归 患者，由 source_note 显式标注兜底来源。
    prov$source <-
      if (grepl("[Ss]pike|掺入", disease)) "spike-in"
      else if (grepl("[Hh]ealthy|健康", disease) || grepl("^HD[-_]", sid)) "健康对照"
      else "患者"
    prov$source_note <- "snapshot未命中,依据config推断"
  }

  # 显式 config source 覆盖（用户偏好：可手填/手改的权威字段）
  cfg_source <- cfg_get("source")
  if (nzchar(cfg_source)) {
    prov$source <- switch(tolower(cfg_source),
      "spike_in"   = "spike-in", "spike-in" = "spike-in", "spike" = "spike-in",
      "healthy"    = "健康对照", "healthy_control" = "健康对照", "健康对照" = "健康对照",
      "patient"    = "患者",     "患者" = "患者",
      cfg_source)
    prov$source_note <- ""  # 显式字段不需兜底标注
  }
  prov
}

# 跨样本（患者级 pool / 联合报告）合并：每字段去重，>1 个值显示「混合 (a; b)」。
resolve_sample_provenance_multi <- function(sids, sample_cfgs = NULL,
                                            snapshot_path = NULL) {
  provs <- lapply(seq_along(sids), function(i)
    resolve_sample_provenance(sids[[i]],
                              if (!is.null(sample_cfgs)) sample_cfgs[[i]] else NULL,
                              snapshot_path))
  merge_field <- function(f) {
    v <- unique(vapply(provs, function(p) {
      x <- f(p); if (is.null(x) || length(x) == 0 || is.na(x)) "" else as.character(x)
    }, character(1)))
    v <- v[nzchar(v)]
    if (length(v) == 0) NA_character_
    else if (length(v) == 1) v[[1]]
    else paste0("混合 (", paste(v, collapse = "; "), ")")
  }
  list(
    sample_type = merge_field(function(p) p$sample_type),
    source      = merge_field(function(p) p$source),
    chip        = merge_field(function(p) p$chip),
    platform_cn = merge_field(function(p) p$platform_cn),
    source_note = ""
  )
}

# --- 报告头渲染 --------------------------------------------------------------
# 返回两行文本（\n 分隔），供各报告头 annotate/cat 拼接。
render_provenance_header_lines <- function(prov) {
  na_disp <- function(x) {
    if (is.null(x) || length(x) == 0 || all(is.na(x)) || !nzchar(as.character(x)[[1]]))
      "未记录" else as.character(x)[[1]]
  }
  src <- na_disp(prov$source)
  src_label <- switch(src,
    "spike-in" = "spike-in 阳性对照",
    "健康对照" = "健康对照",
    "患者"     = "患者",
    src)
  note <- if (!is.null(prov$source_note) && length(prov$source_note) &&
              nzchar(prov$source_note)) sprintf("    [%s]", prov$source_note) else ""
  sprintf("样本类型: %s    样本来源: %s\n芯片: %s    平台: %s%s",
          na_disp(prov$sample_type), src_label,
          na_disp(prov$chip), na_disp(prov$platform_cn), note)
}

# 便捷封装：单样本直接出头部文本（resolve + render）。
provenance_header_text <- function(sid, sample_cfg = NULL, snapshot_path = NULL) {
  render_provenance_header_lines(
    resolve_sample_provenance(sid, sample_cfg, snapshot_path))
}

# 单行紧凑形式，供密集仪表盘页（如 R/09 整合报告）标题下展示。
render_provenance_oneline <- function(prov) {
  na_disp <- function(x) {
    if (is.null(x) || length(x) == 0 || all(is.na(x)) || !nzchar(as.character(x)[[1]]))
      "未记录" else as.character(x)[[1]]
  }
  src <- na_disp(prov$source)
  src_label <- switch(src, "spike-in" = "spike-in 阳性对照", src)
  sprintf("样本: %s | %s | 芯片 %s | 平台 %s",
          na_disp(prov$sample_type), src_label,
          na_disp(prov$chip), na_disp(prov$platform_cn))
}

provenance_oneline_text <- function(sid, sample_cfg = NULL, snapshot_path = NULL) {
  render_provenance_oneline(resolve_sample_provenance(sid, sample_cfg, snapshot_path))
}
