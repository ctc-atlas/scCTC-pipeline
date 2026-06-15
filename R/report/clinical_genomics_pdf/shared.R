# =============================================================================
# R/report/clinical_genomics_pdf/shared.R — clinical genomics 报告共享常量 / helper
# =============================================================================
# 镜像 R/report/pdf/shared.R 的设计：被 ≥2 个 page 引用的常量 / helper 提到顶层，
# 避免每页重复维护，跨页修改一致性。
#
# 本文件提供：
#   - mutation_notes : 突变临床注释 lookup（page1 + page2）
#   - make_ruo_banner : 每页底部 RUO banner（每页）
#   - make_section_title : 页内 section 标题块（多页）
#   - fmt_pval / fmt_pct : 数字格式化（page1 detected list + page2 table）
#   - lookup_note : 突变注释查询（page1 detected list + 潜在未来 page）
#
# 设计约束（advisor 2026-05-25 审核）：
#   - 报告不写具体药物名（crizotinib / osimertinib 等）
#   - 仅写 gene class / pathway / 是否 actionable
#   - 临床决策需 MDT 评估
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(gridExtra)
})

# ── 突变临床解读 lookup（38 + 候选）─────────────────────────────────────
mutation_notes <- list(
  "EGFR L858R"   = list(class = "actionable driver",
                        note = "非小细胞肺癌经典 driver mutation（外显子 21 错义突变）。EGFR 通路异常激活，临床上有靶向治疗适应症。"),
  "EGFR T790M"   = list(class = "resistance",
                        note = "EGFR 治疗后获得性耐药突变（外显子 20，gatekeeper），常见于第一代 TKI 治疗失败的患者。"),
  "EGFR C797S"   = list(class = "resistance",
                        note = "EGFR 三代 TKI 治疗后获得性耐药突变（外显子 20）。"),
  "EGFR G719A"   = list(class = "actionable driver",
                        note = "EGFR 外显子 18 错义突变，非小细胞肺癌少见 driver。"),
  "EGFR G719S"   = list(class = "actionable driver", note = "EGFR 外显子 18 driver mutation。"),
  "EGFR G719C"   = list(class = "actionable driver", note = "EGFR 外显子 18 driver mutation。"),
  "KRAS G12C"    = list(class = "actionable driver",
                        note = "RAS 通路 driver（非小细胞肺癌 / 结直肠癌）。有特异 KRAS G12C 靶向治疗适应症。"),
  "KRAS G12D"    = list(class = "driver",
                        note = "RAS 通路 driver mutation，常见于胰腺癌 / 结直肠癌 / 非小细胞肺癌。"),
  "KRAS G12V"    = list(class = "driver",
                        note = "RAS 通路 driver mutation，常见于结直肠癌 / 胰腺癌 / 非小细胞肺癌。"),
  "KRAS G12R"    = list(class = "driver", note = "RAS 通路 driver mutation。"),
  "KRAS G12A"    = list(class = "driver", note = "RAS 通路 driver mutation。"),
  "KRAS G13D"    = list(class = "driver",
                        note = "RAS 通路 driver mutation，常见于结直肠癌。"),
  "KRAS Q61H"    = list(class = "driver", note = "RAS 通路 driver（密码子 61）。"),
  "KRAS Q61L"    = list(class = "driver", note = "RAS 通路 driver（密码子 61）。"),
  "NRAS Q61R"    = list(class = "driver", note = "RAS 通路 driver，常见于黑色素瘤 / 结直肠癌。"),
  "NRAS Q61K"    = list(class = "driver", note = "RAS 通路 driver，常见于黑色素瘤。"),
  "BRAF V600E"   = list(class = "actionable driver",
                        note = "MAPK 通路 driver mutation，常见于黑色素瘤 / 结直肠癌 / 非小细胞肺癌 / 甲状腺癌。临床上有靶向治疗适应症。"),
  "BRAF V600K"   = list(class = "actionable driver", note = "MAPK 通路 driver mutation（V600 替代型）。"),
  "PIK3CA E545K" = list(class = "actionable driver",
                        note = "PI3K 通路 driver，常见于乳腺癌 / 结直肠癌（外显子 10 helical domain）。"),
  "PIK3CA E542K" = list(class = "actionable driver", note = "PI3K 通路 driver（外显子 10）。"),
  "PIK3CA H1047R"= list(class = "actionable driver",
                        note = "PI3K 通路 driver，常见于乳腺癌（外显子 21 kinase domain）。临床上有靶向治疗适应症。"),
  "PIK3CA H1047L"= list(class = "actionable driver",
                        note = "PI3K 通路 driver（外显子 21）。"),
  "TP53 R175H"   = list(class = "tumor suppressor LoF",
                        note = "TP53 hot-spot loss-of-function，pan-cancer driver。一般无特异靶向治疗。"),
  "TP53 R248Q"   = list(class = "tumor suppressor LoF",
                        note = "TP53 hot-spot loss-of-function（DNA 结合域）。"),
  "TP53 R248W"   = list(class = "tumor suppressor LoF", note = "TP53 hot-spot loss-of-function。"),
  "TP53 R273H"   = list(class = "tumor suppressor LoF",
                        note = "TP53 hot-spot loss-of-function（DNA 结合域）。"),
  "TP53 R273C"   = list(class = "tumor suppressor LoF", note = "TP53 hot-spot loss-of-function。"),
  "TP53 R249S"   = list(class = "tumor suppressor LoF",
                        note = "TP53 hot-spot loss-of-function，与 HCC（黄曲霉毒素暴露）相关。"),
  "TP53 G245S"   = list(class = "tumor suppressor LoF", note = "TP53 hot-spot loss-of-function。"),
  "AKT1 E17K"    = list(class = "driver",
                        note = "AKT 通路 driver，乳腺癌常见。"),
  "ESR1 Y537S"   = list(class = "resistance",
                        note = "ESR1 ligand-binding domain 突变，与乳腺癌内分泌治疗耐药相关。"),
  "ESR1 D538G"   = list(class = "resistance", note = "ESR1 内分泌治疗耐药突变。"),
  "CTNNB1 S33Y"  = list(class = "driver",
                        note = "Wnt 通路 driver，常见于肝细胞癌 / 结直肠癌。"),
  "IDH1 R132H"   = list(class = "actionable driver",
                        note = "IDH 通路 driver，常见于胶质瘤 / AML。临床上有靶向治疗适应症。"),
  "IDH2 R140Q"   = list(class = "actionable driver", note = "IDH 通路 driver，常见于 AML。"),
  "IDH2 R172K"   = list(class = "actionable driver", note = "IDH 通路 driver，常见于 AML / 胆管癌。"),
  "JAK2 V617F"   = list(class = "driver / CHIP",
                        note = "骨髓增殖性肿瘤（MPN）driver。低 MAF 时常见于克隆性造血（CHIP），在化疗 / 老年患者中亦可见，需结合临床判断。"),
  "FLT3 D835Y"   = list(class = "actionable driver",
                        note = "AML driver mutation（TKD）。临床上有靶向治疗适应症。")
)

lookup_note <- function(gene, name) {
  key <- paste(gene, name)
  if (!is.null(mutation_notes[[key]])) return(mutation_notes[[key]])
  list(class = "driver / VUS",
       note = "本位点临床注释未在内置库中；请参考 COSMIC / OncoKB 数据库。")
}

# ── 数字格式化 ──────────────────────────────────────────────────────────
fmt_pval <- function(p) {
  ifelse(is.na(p), "-",
         ifelse(p < 1e-3, sprintf("%.1e", p), sprintf("%.3f", p)))
}
fmt_pct <- function(x) {
  ifelse(is.na(x), "-", sprintf("%.1f%%", x * 100))
}

# ── 通用 RUO banner（每页底部）─────────────────────────────────────────
make_ruo_banner <- function(base_family = "notosans") {
  grob_text <- textGrob(
    "⚠ 仅供研究使用 · 不用于临床诊断 · RESEARCH USE ONLY — NOT FOR DIAGNOSTIC USE",
    gp = gpar(fontfamily = base_family, fontface = "bold",
              col = "darkred", fontsize = 10))
  bg <- rectGrob(gp = gpar(fill = "#fff3cd", col = "darkred", lwd = 1.5))
  grobTree(bg, grob_text)
}

# ── Section 标题（page1 内部分组用，可被未来 page 复用）───────────────
make_section_title <- function(title, subtitle = NULL,
                                fill = "#F8FAFC", color = "#111827",
                                base_family = "notosans") {
  label <- if (is.null(subtitle)) title else paste0(title, "\n", subtitle)
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
             fill = fill, color = "#CBD5E1", linewidth = 0.45) +
    annotate("text", x = 0.02, y = 0.5, label = label,
             hjust = 0, vjust = 0.5, lineheight = 1.12,
             size = 3.5, family = base_family, fontface = "bold", color = color) +
    theme_void() + xlim(0, 1) + ylim(0, 1)
}
