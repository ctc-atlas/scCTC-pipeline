# =============================================================================
# R/report/pdf/pages/page2_criteria.R — Classification Criteria Reference table
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 Page 2 Full Classification Criteria
# Reference 块: p_ref_table build + p_ref_title build + print 渲染）。
# 函数体一字未改，wrap_report_text 来自 shared.R。
# =============================================================================

# Page 2 (PDF 第 3 页): 稀有细胞分类判据参考表
render_page2_criteria <- function(z_desc2) {
  all_names <- c(
      "裸露型循环肿瘤细胞 (CTC-Naked)",
      "血小板铠甲型CTC (CTC-Cloaked)",
      "循环肿瘤微栓子 (CTM)",
      "间质化CTC (mCTC)",
      "谱系可塑性CTC (LP-CTC)",
      "CNV+未定类肿瘤样细胞 (Tumor-Unresolved)",
      "巨核细胞 (MGK)",
      sprintf("%s (CHC)", dict_vocab$chc),
      sprintf("%s (CAML)", dict_vocab$caml),
      sprintf("%s (CAF)", dict_vocab$caf),
      "生理性循环纤维细胞 (CF)",
      sprintf("%s (CEC)", dict_vocab$cec),
      sprintf("%s (TEC)", dict_vocab$tec),
      sprintf("%s (PLA)", dict_vocab$pla),
      sprintf("%s (M-MDSC)", dict_vocab$m_mdsc),
      sprintf("%s (PMN-MDSC)", dict_vocab$pmn_mdsc),
      "炎症性单核 / IFN+ (Non-CTC)",
      "炎症性单核 / Innate+ (Non-CTC)",
      "参考确认白细胞 / Numbat 伪信号 (Ref-Leuko)",
      sprintf("%s (Discard)", dict_vocab$discard)
  )
  all_criteria <- c(
      sprintf("非整倍体(Z>%s) + 上皮主导 + 无血小板铠甲", z_desc2),
      sprintf("非整倍体(Z>%s) + 上皮主导 + 血小板包裹(免疫逃逸态)", z_desc2),
      sprintf("非整倍体(Z>%s) + 上皮主导 + 同源双胞体(肿瘤微栓子)", z_desc2),
      sprintf("非整倍体(Z>%s) + 上皮静默 + 免疫静默 + 高形变可塑性", z_desc2),
      sprintf("非整倍体(Z>%s) + 造血印记 + 实体瘤谱系彻底静默 + Numbat克隆同源担保(谱系重编程)", z_desc2),
      sprintf("非整倍体(Z>%s) + 所有谱系静默, 基因组畸变为唯一恶性证据", z_desc2),
      "血小板标记主导 + 转录容量突破白细胞极限(多倍体)",
      sprintf("伴染色体变异(Z>%s) + 实体瘤与白细胞系双重嵌合表达", z_desc2),
      "基因组完好 + 单核巨噬特异高亮 + 包裹外源肿瘤碎片",
      "特异高亮肿瘤间质增生信号 + 排斥免疫内皮串扰",
      "非恶性生理修复干细胞 + 造血印记及泛免疫基底",
      "内皮剥落细胞 + 微血管因子密集点亮 + 非恶性核型",
      sprintf("非整倍体(Z>%s) + 内皮金标阳性 + 血管拟态(抗血管靶向药指标)", z_desc2),
      "纯正二倍体 + 高浓缩血小板与单核免疫机械缠绕",
      "单核系 + 深度HLA-DR免疫呈递靶向抑制",
      "多形核系 + 强效ARG1/S100A8致瘤激增",
      "Numbat amp/bamp 判定 + 个体 Type-I IFN UCell signature 高 + 所在克隆全 amp/bamp (无 LOH/del) + 单核谱系 → 表达驱动伪 CNV (非真 DNA 异常); 不计入 CTC; 临床意义: 近期接种 / 病毒感染 / 自身免疫相关",
      "Numbat chr19 amp/bamp + 个体 inflammasome/TLR UCell signature 高 (NLRP3/TLR4/TREM1/AQP9/S100A) + 单核谱系 → chr19 单核特异基因簇 (IFI30/CEACAM) 表达驱动伪 CNV; 不计入 CTC; 临床意义: innate immunity 激活 (急性炎症 / 细菌感染 / 系统性炎症)",
      "Pan-Leuko (R/03 v5 ip=0.10 winner-takes-all) 确认为参考白细胞 + 未达 LP-CTC 双证据门槛 (Numbat 单染色体克隆 或 CNV_Z<4.0); 双证据 (multi-seg Numbat AND CNV_Z>=4.0) 细胞豁免为 LP-CTC 候选, 保留 Immune-Imprinted; 不计入 CTC",
      "低深度空包/机械多胞囊泡/质控底噪"
  )
  t_ref <- data.frame(
      `诊断亚群` = wrap_report_text(all_names, 24),
      `高维多组学交叉验证判据` = wrap_report_text(all_criteria, 48),
      check.names = FALSE, stringsAsFactors = FALSE
  )
  tt_ref <- ttheme_minimal(
      base_size = 9.5, base_family = "notosans",
      core = list(fg_params = list(hjust = 0, x = 0.02)),
      colhead = list(
          fg_params = list(hjust = 0, x = 0.02, fontface = "bold", col = "white"),
          bg_params = list(fill = "#191970")
      )
  )
  p_ref_table <- tableGrob(t_ref, theme = tt_ref, rows = NULL)

  # Page 2 render: title + centered table
  p_ref_title <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "V14 稀有细胞分类判据参考 (Classification Criteria Reference)",
               hjust = 0.5, vjust = 0.5, size = 5.5, family = "notosans", fontface = "bold") +
      theme_void() + xlim(0, 1) + ylim(0, 1)
  p_ref_centered <- cowplot::plot_grid(p_ref_table, align="v", axis="tb")
  print(p_ref_title / wrap_elements(p_ref_centered) + plot_layout(heights = c(0.5, 8)))
}
