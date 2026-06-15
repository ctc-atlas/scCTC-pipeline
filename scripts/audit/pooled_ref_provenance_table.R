# =============================================================================
# scripts/audit/pooled_ref_provenance_table.R
# -----------------------------------------------------------------------------
# Reference 重构落地第一步：给 pooled WBC ref 补 platform × chip × group provenance 表。
#
# 当前 pooled_wbc_annot.csv 只有 barcode/orig_bc/group/source_sid —— 无 platform/chip。
# 本脚本用权威 resolver R/report/sample_provenance.R（平台←测序类型列；芯片←样本处理列；
# 来源←派生）跨所有 snapshot 解析每个 source_sid，产出：
#   platform × chip × group × n_cells × n_donor（用户 req 的 provenance 表）
#   + per-group 平台分解（量化"达普异常中性粒污染正常基线"）
#   + 未解析样本清单（诚实标注覆盖盖率）
#
# 用法: ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/pooled_ref_provenance_table.R
# =============================================================================

suppressMessages(source("R/report/sample_provenance.R"))

POOLED_DIR <- paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/.pooled_wbc_ref_v3_20260516")
OUT_DIR    <- file.path(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "_reference_atlas_audit",
                        paste0("provenance_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
say <- function(...) message(sprintf(...))

# ---- 所有 snapshot（新→旧），逐个尝试命中 ------------------------------------------------
snaps <- sort(Sys.glob("docs/snapshots/scRNA-seq-list-*.csv"), decreasing = TRUE)
say("[prov] snapshots: %d 张", length(snaps))

# SID 格式归一：annot 用下划线（WBC_20250305_Ficol / CTC_20250307_Liver），snapshot 多用连字符
sid_variants <- function(sid) unique(c(sid, gsub("_", "-", sid), gsub("-", "_", sid)))

resolve_any <- function(sid) {
  for (v in sid_variants(sid)) {
    for (sp in snaps) {
      prov <- tryCatch(resolve_sample_provenance(v, snapshot_path = sp), error = function(e) NULL)
      if (!is.null(prov) && !is.na(prov$platform_cn %||% NA)) {
        return(c(platform = prov$platform_cn, chip = prov$chip %||% NA,
                 source = prov$source %||% NA, hit_sid = v))
      }
    }
  }
  # 平台没解出来，但可能 chip/source 解出来了 → 再扫一遍只要有 record
  for (v in sid_variants(sid)) for (sp in snaps) {
    prov <- tryCatch(resolve_sample_provenance(v, snapshot_path = sp), error = function(e) NULL)
    if (!is.null(prov) && (!is.na(prov$chip %||% NA) || !is.na(prov$source %||% NA))) {
      return(c(platform = prov$platform_cn %||% NA, chip = prov$chip %||% NA,
               source = prov$source %||% NA, hit_sid = v))
    }
  }
  c(platform = NA, chip = NA, source = NA, hit_sid = NA)
}

# 芯片归一。用户 ground-truth (2026-06-04)：snapshot 未记录/非识别芯片(空、"/"、分选备注) → 一律 S5。
chip_norm <- function(raw) {
  if (grepl("Q115", raw %||% "")) return("Q115")
  if (grepl("Q6",   raw %||% "")) return("Q6")
  if (grepl("ficol", raw %||% "", ignore.case = TRUE)) return("ficoll")
  "S5"                                                  # 其余(含空、"/"、S5、分选备注)全归 S5
}
# 平台归一。用户 ground-truth (2026-06-04)：平台未解析 → 一律 新格元(microwell)。
plat_norm <- function(p) {
  if (is.na(p)) return("microwell")                     # 用户：平台 unknown 实为 新格元
  if (grepl("达普", p)) return("droplet")
  if (grepl("新格元", p)) return("microwell")
  "microwell"
}

# ---- 解析每个 source_sid -----------------------------------------------------------------
annot <- read.csv(file.path(POOLED_DIR, "pooled_wbc_annot.csv"), stringsAsFactors = FALSE)
sids  <- sort(unique(annot$source_sid))
say("[prov] 解析 %d 个 source_sid ...", length(sids))
res <- t(vapply(sids, resolve_any, character(4)))
prov_df <- data.frame(source_sid = sids,
                      platform = vapply(res[, "platform"], plat_norm, character(1)),
                      chip     = vapply(res[, "chip"],     chip_norm, character(1)),
                      chip_raw = res[, "chip"],
                      source   = res[, "source"],
                      resolved = !is.na(res[, "platform"]),
                      stringsAsFactors = FALSE)
write.csv(prov_df, file.path(OUT_DIR, "source_sid_provenance.csv"), row.names = FALSE)

# 合回 cell 级
annot$platform <- prov_df$platform[match(annot$source_sid, prov_df$source_sid)]
annot$chip     <- prov_df$chip[match(annot$source_sid, prov_df$source_sid)]
annot$source   <- prov_df$source[match(annot$source_sid, prov_df$source_sid)]

# ---- 主表：platform × chip × group × n_cells × n_donor -----------------------------------
agg <- aggregate(list(n_cells = annot$barcode),
                 by = list(platform = annot$platform, chip = annot$chip, group = annot$group),
                 FUN = length)
ndon <- aggregate(list(n_donor = annot$source_sid),
                  by = list(platform = annot$platform, chip = annot$chip, group = annot$group),
                  FUN = function(x) length(unique(x)))
main <- merge(agg, ndon)
main <- main[order(main$group, -main$n_cells), ]
write.csv(main, file.path(OUT_DIR, "platform_chip_group_table.csv"), row.names = FALSE)

# ---- 覆盖率 + 平台/芯片/来源 边际 --------------------------------------------------------
say("\n=== 解析覆盖率 ===")
say("source_sid: %d 解析出平台 / 共 %d (%.0f%%)", sum(prov_df$resolved), nrow(prov_df), 100*mean(prov_df$resolved))
say("cells: %d 有平台 / 共 %d (%.0f%%)", sum(annot$platform != "unknown"), nrow(annot), 100*mean(annot$platform!="unknown"))
say("\n=== 平台 × 芯片 边际（cell 数）===")
print(addmargins(table(annot$platform, annot$chip)))
say("\n=== 来源 × 平台 边际（cell 数）===")
print(addmargins(table(annot$source, annot$platform)))

# ---- 中性粒污染视图：中性粒组按平台 ------------------------------------------------------
neu <- annot[grepl("Neutrophil", annot$group), ]
say("\n=== 中性粒组 × 平台（验证'达普异常中性粒污染正常基线'）===")
print(addmargins(table(neu$group, neu$platform)))
say("\n  droplet 来源中性粒 = %d (%.0f%% of 中性粒)；按来源：", sum(neu$platform=="droplet"),
    100*mean(neu$platform=="droplet"))
print(table(neu$source[neu$platform=="droplet"]))

# 未解析样本清单
un <- prov_df[!prov_df$resolved, "source_sid"]
writeLines(un, file.path(OUT_DIR, "unresolved_source_sids.txt"))
say("\n未解析平台的样本: %d → %s", length(un), file.path(OUT_DIR, "unresolved_source_sids.txt"))
say("输出: %s", OUT_DIR)
