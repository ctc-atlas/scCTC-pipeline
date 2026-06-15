# DLD 芯片富集稀有细胞的单细胞转录组学分层识别策略专家报告

针对 DLD 芯片捕获样本的极高异质性，本方案构建了一套基于“延迟决策”与“多谱系校准”的单细胞分析 Pipeline。该版本特别强化了 InferCNV 的参考细胞选择策略，通过构建多谱系独立参考组，彻底解决了由于单一基准偏倚导致的恶性信号判别偏差。

##. 深度分析工作流 (Pipeline Steps)

| 阶段 | 步骤名称 | 技术说明 |
|----|------|------|
| Stage 1: 预处理 |.1 基础 QC 与脱噪 | 使用 CellBender 移除环境 RNA。 |
|  |.2 双胞打分 (Soft Flagging) | 运行 Scrublet，仅记录分数不剔除细胞。保留所有潜在的大细胞杂交实体进入后续多维验证。 |
| Stage 2: 身份扫描 |.1 十轴主身份评分 | 利用 LogNorm 矩阵运行 UCell。计算 Epi, Mes, Mye, Lym, Endo, Platelet, MgK, Neutrophil, Artifact 轴得分。 |
|  |.2 多谱系参考池定位 | 核心更新：从数据集中精准筛选身份明确的健康细胞（CNV-low 且 Doublet-low）。不要将其合并，而是划分为四个独立的 Reference Groups：T 细胞、B> 🚨 **V10 Architectural Decoupling (Identity vs State):**
> 针对早期系统发现的巨量假阳性“ CAF ”现象（由于普通 T 细胞和髓系细胞具有巨量的 `VIM` 及 `ZEB1/2` 背景表达），V10 版本正式将早期的泛化 **Mesenchymal (间质)** 身份轴重构为严格的 **Stromal_CAF (结构基质 / 成纤维)** 核心身份。
> 同时，所有的侵袭与干性转移基因（`VIM`, `SNAI1`, `TWIST1`, `ZEB1`, `CDH2` 等）在计算 “ 细胞属类 ” (Identity) 时被彻底剔除，而下放到了功能增强层 (`Hallmark_EMT`) 进行计算！
> **更严苛的业务锁**：系统目前强制要求：仅对明确的双重证据判定的 **CTC（具备上皮信号 + 恶性CNV）** 单独赋予 EMT 计算权重。完美杜绝了免疫底噪被误捕。 |
| Stage 3: 恶性验证 |.1 多基准 CNV 推断 | 输入 Raw Counts。运行 InferCNV 时指定多参考组策略（num_ref_groups >= 4）。算法将分别计算各谱系的均值基准，自动匹配观察细胞最接近的背景，防止少数派细胞的特定模式被均值淹没。<br/><br/>> 🚨 **V10 Native Expression Defense (Scanpy Scale Artifacts):**<br/>在提取纯净免疫细胞参考系时，绝对禁止直接利用 `fcgr3b > 0` 规则去查询经历过 `sc.pp.scale()` 或 `sc.pp.regress_out()` 洗礼的残差层 (`.X`)。统计模型会将真实的 `0` 表达量强行拟合出极其微弱的正向残差，导致体积庞大的单核细胞被算法视为“正向表达”从而大批量渗透进中性粒或者T细胞本底。V10 已全线强制调用未经统计抹平的物理 Log1p 层 (`.layers['data']`) 进行二元布尔截断！|
|  |.2 恶性得分标准化 | 计算 CNV 偏离 Z-score 及克隆一致性。若细胞表现出整齐的染色体增益/缺失，则给予强恶性支持。 |
| Stage 4: 终审与救赎 |.1 证据集成判定 | 将 Doublet 标签、Identity 得分、CNV 证据代入逻辑矩阵进行最终裁决。 |
|  |.2 双胞救赎算法 (Rescue) | 若 Doublet_score 高但具备一致性 CNV 且符合 CHC/TIC 双轴特征，认定为“生物学杂交”并挽救；否则作为技术伪影剔除。 |
|  |.3 状态层增强 (Hallmark) | 对判定的稀有细胞进行 12 个 Hallmark 状态的功能注释（如 EMT 活性、缺氧应激等）。 |


##. 第 2 层：扩充版主身份判定轴 (Identity Axis)

| 身份轴 (Identity Axis) | 建议正向基因集 (Include List) | 建议排除基因集 (Exclude) |
|---------------------|------------------------|-------------------|
| Epithelial (上皮) | EPCAM, KRT8, KRT18, KRT19, KRT7, TACSTD2, SFN, CLDN4, CLDN7, MUC1, CDH1, LCN2, KRT17, KRT5, DSP, PKP1, CD24, GABRP, AGR2 | CD45, PTPRC |
| Stromal_CAF (基质) | AXL, CAV1, TGM2, FN1, SPARC, COL1A1, COL3A1, PDGFRB, MMP2, POSTN, LUM, FAP, DCN, ACTA2 | EPCAM, KRT8 |
| Myeloid (髓系) | CD14, CD68, ITGAM, CD163, LYZ, CST3, TYROBP, C1QA, C1QB, FCGR3A, FCGR1A, CSF1R, MSR1, MRC1, MARCO, S100A8, S100A9, SPI1 | EPCAM, CD3D, CD19 |
| Lymphoid (淋巴系) | CD3D, CD3E, TRBC1, IL7R, LTB, CD79A, MS4A1, CD74, NKG7, GNLY, CD19, CD2, GZMB, PRF1, KLRD1, TRAC, CD8A, CD4 | EPCAM, CD14 |
| Endothelial (内皮) | VWF, PECAM1, CDH5, ENG, KDR, TEK, MCAM, NOS3, CLDN5, ESAM, PLVAP, ROBO4, SCHIP1, EMCN, CLEC14A, FLT1, PGF | PTPRC, EPCAM |
| Platelet (血小板) | PPBP, PF4, GNG11, ITGA2B, TUBB1, SDPR, GP9, SPARC, CLU, NRGN, TREML1, B2M, SELP, GP1BA, PLEK, ITGB3, MPL | N/A |
| Erythroid/MgK (红/巨) | HBA1, HBB, SLC25A37, ALAS2, GYPA, GATA1, PLEK, ITGA2B, GATA2, ZFPM1, SLC4A1, EPB42, KLF1, ANK1, SNCA | N/A |
| Artifact (采样污染) | KRT1, KRT10, KRT14, KRT5, SBSN, KRT16, IVL, SPRR1B, LOR, FLG, LCE1C, DSG1, DSC1, KRT6A, KRT15, KRT13 | CNV 异常值 |


##. 第 3 层：扩充版生物状态增强层 (State Layer)

| Hallmark 模块 | 生物学意义 | 关键增强点 |
|-------------|-------|-------|
| EMT | 上皮-间质转化 | 评估 CTC 的转移潜能及可塑性。 |
| Hypoxia | 低氧响应 | 识别循环中受到应激适应的 CTC。 |
| Inflammatory | 炎症响应 | 识别 CEC 损伤或髓系激活。 |
| DNA_Repair | DNA 修复 | 评估恶性细胞的放化疗抗性潜能。 |
| G2M_Checkpoint | 细胞增殖 | 区分休眠（Quiescent）与增殖态 CTC。 |
| TNFa_via_NFkB | 髓系极化 | 区分 TAM/CAML 的不同极化活性。 |


##. 决策整合与双胞救赎算法

**高置信度 CTC**: Identity: Epi > threshold AND CNV == Aneuploid AND Doublet_score == Low。

**CHC Candidate (救赎判定)**:

Identity: max(Epi, Mes) > min AND Identity: Myeloid > min

AND CNV == Aneuploid（具有明确非整倍体一致性）

**即使 Doublet_score 高也予以挽救**，判定为真实的细胞融合产物 。

**Tumor-Immune Composite (TIC)**:

Identity: max(Epi, Mes) > min AND Identity: Lymphoid > min

AND CNV == Aneuploid。代表肿瘤-淋巴杂交态。

**CAML / 吞噬型巨噬细胞**:

Identity: Myeloid 占主导 AND (Epi/Mes) > 0

AND CNV == Diploid。**即使 Doublet_score 略高也保留**，认定为仅发生了非靶标吞噬（未发生核融合）的游离细胞。

**MDSC (髓系衍生抑制细胞)**:

Identity: Myeloid/Neutrophil 高能 AND 高表达外排免疫抑制基因 (如 TGFB1, ARG1, IL10) AND CNV == Diploid。代表系统性血液微环境极度恶化的强抑制军团。

**Platelet-Leuko Aggregates (血小板-白细胞微血栓)**:

Identity: Platelet > min AND Identity: (Myeloid | Lymphoid | Neutrophil) > min AND Doublet_score 极高 AND CNV == Diploid。这是提示系统性微血栓风险与炎症爆发的指针。

## 结论

本 V10 方案通过引入**多参考细胞池 (Multi-reference groups)**，显著提升了 InferCNV 的灵敏度与特异性。将 T 细胞、B 细胞和单核细胞作为独立基准，能够有效捕捉到那些被单一全局均值掩盖的细胞类型特异性信号。结合“延迟决策”的救赎机制，该流程为识别 12 类及其衍生复杂循环细胞提供了目前最稳健的技术保障。

