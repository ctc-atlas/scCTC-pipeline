# =============================================================================
# R/report/pdf/shared.R — Step 7 共享常量 / helper
# =============================================================================
# 提到顶层的是被 ≥2 页同时引用的常量映射表（避免每页重复维护）：
#   - hallmark_desc  : 12 hallmark 中英对照（Page 2 Hallmarks + Page 3-4 Phenotype）
#   - cats_cn        : 稀有细胞类别中文标签 + cats_abbr 派生（Page 1 + Page 2 Hallmarks）
#   - palette_map    : 类别配色（Page 1 + 潜在 Page 2 Hallmarks）
# 设计权衡：把这些放 shared.R 而非每页本地副本，便于跨页修改一致性。
# 真正只在单页用的 lookup（如 page2 Hallmarks 内部的 f_to_abbr）保留在该页文件。
# =============================================================================

hallmark_desc <- c(
    "hypoxia" = "Hypoxia (缺氧应激生存)", "apoptosis" = "Apoptosis (抗细胞凋亡诱导)",
    "angiogenesis" = "Angiogenesis (血管生成供血)", "glycolysis" = "Glycolysis (癌性糖酵解代谢)",
    "emt" = "EMT (上皮间质细胞转化)", "proliferation" = "Proliferation (持续性恶性增殖)",
    "immune_evasion" = "Immune Evasion (免疫系统逃逸)", "inflammation" = "Inflammation (促癌炎症微环境)",
    "senescence" = "Senescence (避衰老阻滞规避)", "dna_repair" = "DNA Repair (基因不稳定突变)",
    "stemness" = "Stemness (肿瘤干性维持)", "invasion" = "Invasion (突破与组织侵袭)"
)

palette_map <- c(
    "CTC-Naked" = "#DC143C", "CTC-Cloaked" = "#B22222", "CTM" = "#FF4500",
    "mCTC" = "#FF6347", "LP-CTC" = "#9400D3",
    "Tumor-Unresolved" = "#800000", "Tumor-Leuko" = "#7A4E00",
    "MGK" = "#DAA520",
    "CHC" = "#8B008B", "CAML" = "#DA70D6",
    "CAF" = "#FF8C00", "CF" = "#87CEFA", "CEC" = "#20B2AA", "TEC" = "#006400",
    "PLA" = "#D2B48C", "M-MDSC" = "#F08080", "PMN-MDSC" = "#E9967A",
    "Tumor-QC" = "#4B3621",
    "Inflam-Mono-IFN" = "#0066CC",   # Option B.3: distinct blue — visually separate from tumor reds
    "Inflam-Mono-Innate" = "#00A86B", # Option B.5: distinct green — sister category to IFN+
    "Ref-Leuko" = "#708090",          # Option B.6: slate grey — neutral / "background leukocyte"
    "Discard" = "#A9A9A9"
)

cats_cn <- c(
    "CTC-Naked" = "裸露型CTC", "CTC-Cloaked" = "血小板铠甲CTC",
    "CTM" = "肿瘤微栓子", "mCTC" = "间质化CTC",
    "LP-CTC" = "谱系可塑性CTC",
    "Tumor-Unresolved" = "CNV+未定类肿瘤样细胞",
    "Tumor-Leuko" = "CNV+白细胞谱系未定肿瘤相关细胞",
    "MGK" = "巨核细胞", "CHC" = "循环杂交细胞", "CAML" = "巨噬融合体",
    "CAF" = "肿瘤相关成纤维", "CF" = "循环纤维细胞",
    "CEC" = "循环内皮细胞", "TEC" = "肿瘤衍生内皮",
    "PLA" = "微血栓聚集体", "M-MDSC" = "单核MDSC", "PMN-MDSC" = "多形核MDSC",
    "Tumor-QC" = "CNV+谱系/QC受限未定肿瘤相关细胞",
    "Inflam-Mono-IFN" = "炎症性单核 / IFN+ (非CTC)",
    "Inflam-Mono-Innate" = "炎症性单核 / Innate+ (非CTC)",
    "Ref-Leuko" = "参考确认白细胞 / Numbat伪信号",
    "Discard" = "质控废弃"
)

cats_abbr <- names(cats_cn)

# -----------------------------------------------------------------------------
# 共享 helper
# -----------------------------------------------------------------------------
# 原 build.R L48 wrap_report_text + L295 make_section_title。Step 7 抽页后
# Page 1 + Page 2 Criteria + Page 1.5 Background 都要用。

wrap_report_text <- function(x, width = 36) {
    vapply(x, stringr::str_wrap, character(1), width = width, USE.NAMES = FALSE)
}

make_section_title <- function(title, subtitle = NULL, fill = "#F8FAFC", color = "#111827") {
    label <- if (is.null(subtitle)) title else paste0(title, "
", subtitle)
    ggplot() +
        annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                 fill = fill, color = "#CBD5E1", linewidth = 0.45) +
        annotate("text", x = 0.02, y = 0.5, label = label,
                 hjust = 0, vjust = 0.5, lineheight = 1.12,
                 size = 3.2, family = "notosans", fontface = "bold", color = color) +
        theme_void() + xlim(0, 1) + ylim(0, 1)
}
