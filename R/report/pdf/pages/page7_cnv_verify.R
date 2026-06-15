# =============================================================================
# R/report/pdf/pages/page7_cnv_verify.R — CNV verification structural review
# =============================================================================
# Step 7 拆分自 R/report/pdf/build.R（原 L1003-1040 整块平移）。
# 函数体一字未改，逐字节回归由 tests/golden/ 网保证。
# =============================================================================

# Page 7: CNV 正交验证 Structural Review
render_page7_cnv_verify <- function(meta, adaptive_z) {
      df_cnv_verify <- meta[meta$CNV_Verify_Status %in% c("Verified_Tumor", "Refuted_Artifact"), ]
      if(nrow(df_cnv_verify) == 0) {
          p_page7 <- ggplot() + theme_void() +
              annotate("text", x=0.5, y=0.5, size=8, color="black", fontface="bold", label="无疑似恶性细胞跨越初筛阈值\n(CNV 正交验证结构复核模块静默挂起)") +
              labs(title="基因组拓扑多维结构复核 (Genomic Verification)") +
              theme(plot.title=element_text(size=16, face="bold", family="notosans", hjust=0.5, color="black"))
          print(p_page7)
      } else {
          df_cnv_verify$Status <- ifelse(df_cnv_verify$CNV_Verify_Status == "Verified_Tumor", "InferCNV 疑似恶性\nCNV 正交验证确认异倍体", "InferCNV 疑似恶性\nCNV 正交验证未确认，归入二倍体背景")
          p7_bar <- ggplot(df_cnv_verify, aes(x=Status, fill=Status)) +
              geom_bar(color="black", width=0.6, alpha=0.9) +
              geom_text(stat='count', aes(label=after_stat(count)), vjust=-0.5, size=6, fontface="bold") +
              scale_fill_manual(values=c("InferCNV 疑似恶性\nCNV 正交验证确认异倍体"="#DC143C", "InferCNV 疑似恶性\nCNV 正交验证未确认，归入二倍体背景"="grey50")) +
              theme_minimal(base_family="notosans", base_size=12) +
              labs(title="CNV 正交验证阵列抽查结果分布", x="", y="复检细胞数量") + theme(legend.position="none", plot.title=element_text(face="bold"))
          p7_jitter <- ggplot(df_cnv_verify, aes(x=Status, y=CNV_Z_Score, fill=Status)) +
              geom_violin(alpha=0.3, color=NA) +
              geom_jitter(shape=21, color="white", size=3, width=0.15, stroke=0.8) +
              geom_hline(yintercept=adaptive_z, color="red", linetype="dashed", linewidth=1.2) +
              scale_fill_manual(values=c("InferCNV 疑似恶性\nCNV 正交验证确认异倍体"="#DC143C", "InferCNV 疑似恶性\nCNV 正交验证未确认，归入二倍体背景"="grey50")) +
              theme_minimal(base_family="notosans", base_size=12) +
              labs(title="InferCNV 初步锁定细胞在\nCNV 正交验证级联验证中的最终归属", x="", y="InferCNV 初筛 Z-Score") +
              theme(legend.position="none", plot.title=element_text(face="bold"))
          override_n <- if ("CNV_Verify_Override" %in% names(df_cnv_verify)) sum(df_cnv_verify$CNV_Verify_Override, na.rm=TRUE) else 0
          unresolved_labels <- c(
              "Tumor-like Unresolved (CNV+)",
              "Tumor-like Unresolved (CNV+, Immune-Imprinted)",
              "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)",
              "Tumor-like Unresolved (CNV+, Lineage/QC-Limited)"
          )
          unresolved_n <- sum(df_cnv_verify$Final_Subtype %in% unresolved_labels, na.rm=TRUE)
          leuko_unresolved_n <- sum(df_cnv_verify$Final_Subtype == "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)", na.rm=TRUE)
          cap_str <- stringr::str_wrap(sprintf("CNV 正交验证综合流水：\n本次共计抽检/回填 %d 颗由 InferCNV 或 Numbat 标记的高变异疑似恶性细胞。经过等位基因 CNV 复核，共排除了 %d 颗初筛假阳性/免疫噪音伪影细胞，确认保留了 %d 颗具有克隆性 CNV 证据的肿瘤样细胞；其中 %d 颗经强制覆盖规则救回，另有 %d 颗在终态分类中保留为“CNV+未定类肿瘤样细胞”，其中 %d 颗带强白细胞谱系信号，单列为白细胞谱系未定肿瘤相关细胞且不计入 CTC。", nrow(df_cnv_verify), sum(df_cnv_verify$CNV_Verify_Status=="Refuted_Artifact"), sum(df_cnv_verify$CNV_Verify_Status=="Verified_Tumor"), override_n, unresolved_n, leuko_unresolved_n), width=80)
          p_page7 <- (p7_bar | p7_jitter) + plot_annotation(title="单细胞克隆组学结构变异复查验证 (Clonal CNV Review)",
              theme=theme(plot.title=element_text(size=16, face="bold", family="notosans", hjust=0.5, color="black")))
          print(p_page7)
      }
}
