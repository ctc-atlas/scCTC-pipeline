# =============================================================================
# scripts/audit/pooled_ref_buildability_recipe.R
# -----------------------------------------------------------------------------
# 基于 provenance 表，产出 reference 重建两样东西：
#   (1) microwell 健康基线缺失的量化：per (platform × group) 的 健康/患者/spike-in 占比
#       —— 哪些 reference 组在某平台下是"患者建的"（无/少健康 donor）。
#   (2) 可建 vs 必须池化 配方：双门槛 (>=MIN_CELLS cells & >=MIN_DONOR donors)，
#       三级嵌套 platform×chip×group → platform×group → platform×lineage（绝不跨平台），
#       给出每个 (platform, group) 能独立建的最细层级。
#
# 依赖：先跑 pooled_ref_provenance_table.R 生成 source_sid_provenance.csv。
# 用法: ~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/pooled_ref_buildability_recipe.R [provenance_dir]
# =============================================================================

suppressMessages(library(Matrix))
MIN_CELLS <- 50   # Numbat lambda 稳定下限量级
MIN_DONOR <- 3    # 防 donor-specific
say <- function(...) message(sprintf(...))

POOLED_DIR <- paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/.pooled_wbc_ref_v3_20260516")
.args <- commandArgs(trailingOnly = TRUE)
prov_dir <- if (length(.args) > 0) .args[[1]] else sort(Sys.glob(paste0(Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"), "/_reference_atlas_audit/provenance_*")), decreasing = TRUE)[[1]]
say("[recipe] provenance: %s  (门槛 >=%d cells & >=%d donors)", prov_dir, MIN_CELLS, MIN_DONOR)

annot <- read.csv(file.path(POOLED_DIR, "pooled_wbc_annot.csv"), stringsAsFactors = FALSE)
prov  <- read.csv(file.path(prov_dir, "source_sid_provenance.csv"), stringsAsFactors = FALSE)
annot$platform <- prov$platform[match(annot$source_sid, prov$source_sid)]
annot$chip     <- prov$chip[match(annot$source_sid, prov$source_sid)]
annot$source   <- prov$source[match(annot$source_sid, prov$source_sid)]
# 兜底（同 provenance 脚本的用户 ground-truth 规则，防 NA 残留）
annot$platform[is.na(annot$platform) | annot$platform == "" | annot$platform == "unknown"] <- "microwell"
annot$chip[is.na(annot$chip) | annot$chip == "" | !annot$chip %in% c("Q6","Q115","ficoll")] <- "S5"
annot$source[is.na(annot$source) | annot$source == ""] <- "患者"
# 谱系折叠（中性粒亚型 → Neutrophil）
annot$lineage <- ifelse(grepl("Neutrophil", annot$group), "Neutrophil", annot$group)

cells_don <- function(df, keys) {
  g <- do.call(paste, c(df[keys], sep = "|"))
  data.frame(key = names(tapply(df$barcode, g, length)),
             n_cells = as.integer(tapply(df$barcode, g, length)),
             n_donor = as.integer(tapply(df$source_sid, g, function(x) length(unique(x)))),
             row.names = NULL, stringsAsFactors = FALSE)
}

# ====== (1) microwell 健康基线缺失量化 ===================================================
say("\n========== (1) per (platform × group) 的来源构成 ==========")
comp <- aggregate(annot$barcode,
                  by = list(platform = annot$platform, group = annot$group, source = annot$source),
                  FUN = length)
names(comp)[4] <- "n"
wide <- reshape(comp, idvar = c("platform","group"), timevar = "source", direction = "wide")
wide[is.na(wide)] <- 0
names(wide) <- gsub("^n\\.", "", names(wide))
for (s in c("健康对照","患者","spike-in")) if (!s %in% names(wide)) wide[[s]] <- 0
wide$total <- wide$`健康对照` + wide$`患者` + wide$`spike-in`
wide$healthy_pct <- round(100 * wide$`健康对照` / wide$total)
# donor 数（健康 donor）
hd <- annot[annot$source == "健康对照", ]
hdon <- cells_don(hd, c("platform","group"))
wide$healthy_donors <- hdon$n_donor[match(paste(wide$platform, wide$group, sep="|"), hdon$key)]
wide$healthy_donors[is.na(wide$healthy_donors)] <- 0
wide <- wide[order(wide$platform, -wide$total), c("platform","group","total","健康对照","患者","spike-in","healthy_pct","healthy_donors")]
write.csv(wide, file.path(prov_dir, "source_composition_by_platform_group.csv"), row.names = FALSE)
say("microwell 各组健康占比（healthy_pct）/ 健康 donor 数：")
mw <- wide[wide$platform == "microwell", ]
for (i in seq_len(nrow(mw)))
  say("  %-30s total=%-6d 健康=%-5d (%2d%%) 健康donor=%d  患者=%-6d",
      mw$group[i], mw$total[i], mw$`健康对照`[i], mw$healthy_pct[i], mw$healthy_donors[i], mw$`患者`[i])

# ====== (2) 可建 vs 必须池化 配方 =========================================================
say("\n========== (2) 可建 vs 必须池化（三级嵌套，绝不跨平台）==========")
L1 <- cells_don(annot, c("platform","chip","group"))
L2 <- cells_don(annot, c("platform","group"))
L3 <- cells_don(annot, c("platform","lineage"))
ok <- function(t) t$n_cells >= MIN_CELLS & t$n_donor >= MIN_DONOR
L1$buildable <- ok(L1); L2$buildable <- ok(L2); L3$buildable <- ok(L3)
write.csv(L1, file.path(prov_dir, "recipe_L1_platform_chip_group.csv"), row.names = FALSE)
write.csv(L2, file.path(prov_dir, "recipe_L2_platform_group.csv"), row.names = FALSE)
write.csv(L3, file.path(prov_dir, "recipe_L3_platform_lineage.csv"), row.names = FALSE)

# 每个 (platform, group) 能独立建的最细层级
groups <- unique(annot[c("platform","group")])
groups$lineage <- ifelse(grepl("Neutrophil", groups$group), "Neutrophil", groups$group)
get <- function(tab, key) { i <- match(key, tab$key); list(c=tab$n_cells[i], d=tab$n_donor[i], ok=tab$buildable[i]) }
say("每个 (platform, group) 能独立建的最细层级（L1 chip-specific / L2 pool-chip / L3 pool-subtype+chip / NONE）：")
rec <- data.frame()
for (i in seq_len(nrow(groups))) {
  p <- groups$platform[i]; g <- groups$group[i]; ln <- groups$lineage[i]
  l1 <- get(L1, paste(p, NA, g, sep="|"))  # chip 具体在下面单独看
  # L1 取该 platform×group 下最大的 chip 格是否达标
  l1rows <- L1[grepl(paste0("^", p, "\\|.*\\|", g, "$"), L1$key), ]
  l1ok <- any(l1rows$buildable)
  l2 <- get(L2, paste(p, g, sep="|"))
  l3 <- get(L3, paste(p, ln, sep="|"))
  level <- if (l1ok) "L1 (platform×chip×group)"
           else if (isTRUE(l2$ok)) "L2 (pool chip)"
           else if (isTRUE(l3$ok)) "L3 (pool subtype+chip)"
           else "NONE (需跨平台或弃)"
  rec <- rbind(rec, data.frame(platform=p, group=g,
               L2_cells=l2$c, L2_donor=l2$d, L3_cells=l3$c, L3_donor=l3$d,
               finest_buildable=level, stringsAsFactors=FALSE))
}
rec <- rec[order(rec$platform, rec$finest_buildable), ]
write.csv(rec, file.path(prov_dir, "recipe_finest_buildable_level.csv"), row.names = FALSE)
for (i in seq_len(nrow(rec)))
  say("  %-10s %-30s L2(%d c/%d d) L3(%d c/%d d) → %s",
      rec$platform[i], rec$group[i], rec$L2_cells[i], rec$L2_donor[i], rec$L3_cells[i], rec$L3_donor[i], rec$finest_buildable[i])

say("\n输出 CSV → %s", prov_dir)
