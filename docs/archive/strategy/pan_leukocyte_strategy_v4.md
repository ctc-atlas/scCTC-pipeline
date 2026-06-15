# 循环系统免疫宏环境纵向分层分析架构：基于单细胞转录组的四层功能动力学模型

在肿瘤纵向演变的研究中，外周血白细胞（WBC）不仅是稀有细胞检测的背景，更是反映宿主系统性免疫抗性与治疗响应的“宏环境显示器”。为了深度解析不同癌种在治疗压力下的亚克隆演变与耐药机制，本策略构建了一套独立且自洽的单细胞分层分析架构。该架构通过深度信号脱噪与多谱系参考校准确保数据质量，并核心通过“免疫组成”、“T细胞功能状态”、“免疫抑制生态”及“治疗靶点监控”四个维度，实现对患者免疫状态的实时画像。

自 `2026-04-16` 起，白细胞宏环境模块与稀有细胞模块共用同一套运行时契约：

- 配置先经 `scripts/init_pipeline.R` 规范化，`out_dir` 若落在 Git 工作区内部会被自动改写到仓库外部结果目录。
- `samples:` 缺失时，运行时会从 `configs/sample_manifest.csv` / `configs/sample_manifest_raw.csv` 发现带矩阵路径的样本。
- 每个样本的白细胞分层运行都会在外部目录写入 `"_strategy_audit/<sample_id>/strategy_change_audit.{jsonl,md}"`，记录本次策略摘要、理论收益、测试项和关键分群统计。
- 本文档与 `docs/rare_cell_strategy_v13.md` 一并作为 docs/code 同步契约写入 audit。

> 对 AI agent 而言，本文是 pan-leuko 的 **long-form strategy contract**；默认入口仍是 `.agents/skills/dld-scrna-analysis/SKILL.md`，需要 WBC 宏环境细节时再继续读取 `.agents/skills/dld-pan-leuko-analysis/SKILL.md` 与本文，而不是在普通 rare-cell 任务里无条件全量加载整篇长文。

## 第一阶段：底层基础设施与罕见实体监控

在进入四层分析前，必须执行严格的预处理流程，以确保 WBC 数据的准确性并监控可能漏检的恶性信号。

**环境 RNA 脱噪 (CellBender)**：针对血液样本中常见的粒细胞裂解导致的背景转录溢出，强制运行 CellBender 算法学习背景分布，挽救被背景噪声淹没的功能信号。

**双胞救赎机制 (Soft Flagging)**：运行 Scrublet 但不预先剔除高分液滴。重点标记并进入后续验证阶段，以救赎具有重要预后价值的 **CTC-WBC Clusters（肿瘤-白细胞团簇）**。

**多谱系参考池定位与恶性扫描**：

**身份扫描**：对所有细胞运行九轴身份评分（Epithelial, Stromal_CAF, Myeloid, Lymphoid, Endothelial, Platelet, Erythroid, Artifact, Neutrophil）。

**独立参考池**：筛选健康的 T 细胞、B 细胞、单核细胞（及可选的 NK/中性粒）作为 InferCNV 的独立参考组，自动匹配观察细胞最接近的背景以实现自适应降噪。

> **术语对齐**：本文所称 `num_ref_groups`（参考组数量）并非 InferCNV 的硬编码参数名，而是对"最终进入 `ref_group_names` 列表的独立参考群数量"的描述。代码中由 `R/05_run_infercnv.R` 基于上游身份扫描结果（Ref_T / Ref_B / Ref_Mono / Ref_NK / Ref_Neutro 等 `Ref_*` 标签）动态选出，并用 `configs/*.yaml` 里的 `thresholds.infercnv.min_ref_per_group`（默认 10）剔除样本量过小的群。因此：
> - **建议值**：`>= 3` 个参考组（即至少 T / B / Mono 覆盖）；
> - **实际行为**：少于该阈值的群会被自动剔除；若全部参考群都低于 `min_ref_per_group`，模块会直接跳过该样本并在日志中告警，不会强行运行以免协方差病态。

## 第二阶段：WBC 四层动力学分析模型

本架构的核心是将 30,000 个全白细胞的转录数据拆解为相互关联的四个层级，逐级解析免疫宏环境的演变趋势。

### 第一层：免疫组成层 (Immune Composition Layer)

这一层回答“有哪些细胞，比例如何随时间波动”。

该层级作为分析基石，必须固定输出以下谱系的精细占比及其纵向漂移轨迹：

**淋巴谱系**：CD4+ T, CD8+ T, Other T (DN/γδ), NK, B 细胞。

**髓系谱系**：Classical / Intermediate / Non-classical Monocyte。

**颗粒谱系**：Neutrophil-like 群体（含成熟中性粒细胞与 V14a `Identity_Immature_Neu` 阳性的未成熟中性粒样细胞）。

**调节与抗原呈递**：Treg, Dendritic cells (DC)。

实现说明：CD4/CD8 T 细胞分型使用**竞争打分 + dropout floor** 模型：主要判别条件为 `cd4_score > cd8_score`（或反之），并以固定低阈值（默认 0.01）排除表达缺失的零值液滴。不使用 aMAD 动态上限（`median + n×MAD`）作为 CD4/CD8 分型门，因为该方法在双峰分布（两个等大亚群）下会产生超出表达范围的阈值，导致全部归零。`cd4_thr` / `cd8_thr` 仍以 `adaptive_upper(..., min_floor=0.05)` 计算并写入 audit，用于纵向漂移监控，但不再用作门控条件。

**基因集精简（两条规则）：**
- **CD4 基因集仅含 `CD4`**：移除了 IL7R（IL7R 在 Central Memory CD8+ T 及 γδ T17 细胞上也高表达，会通过 `g_max` 把非 CD4+ 细胞的得分抬高）；移除了 CD3D（CD3D 是泛 T 细胞标志，在 CD4/CD8 两侧得分中均占主导，导致几乎所有 T 细胞的两侧得分相等，经 `>=` 规则全部归入 CD8+）。
- **CD8 基因集仅含 `CD8A`, `CD8B`**：同样移除了 CD3D，原因同上。CD3D 应在 `t_cells` 的上游 lineage 分类阶段使用，不在 CD4/CD8 内部竞争打分中使用。

双阴性细胞（γδ T、NKT、DN T，以及 CD4 mRNA dropout 导致两侧均低于 floor 的真实 CD4+ T 细胞）计入 `Other T Cells (DN/γδ)` 而不被强行分配。在 droplet 平台上，CD4 mRNA 检出率约 30-50%，Other T 占总 T 细胞 40-50% 属正常，不代表真实双阴性细胞占比。其余谱系（Treg、Tex）继续使用 aMAD 动态阈值，因为其场景是在已知亚群中检测少数高表达功能态（离群检测，而非等大亚群竞争分型）。

**单核亚型分型（Classical / Intermediate / Non-classical）**：使用多基因 panel 进行竞争打分，而非 CD14 单基因。CD14 在 microwell 平台的 dropout 率为 70–95%，单独使用会导致 Classical Monocyte 完全塌陷（0%）。Classical Monocyte 使用 `g_max(CD14, S100A8, S100A9, VCAN, CCR2)`（即任何一个基因检出即可计分），Non-classical 使用 `g_max(FCGR3A, CX3CR1, MS4A7, LYPD2)`，两侧竞争归属（多基因得分高者获胜）。Intermediate Monocyte 当前实现不是独立消费 `cfg$intermediate_mono`，而是满足 `classical_score > classical_thr`、`nonclas_score > nonclas_thr`、`hla_score > hla_thr` 后，再从 Classical / Non-classical 已归属细胞中 `setdiff` 得到。CD14 原始评分仅保留用于 DC 排除门（DC 定义为 CD14^low，此逻辑不变）。

**V14a neutrophil-like rescue**：`Ref_Neutrophil` 仍以成熟中性粒 marker（如 `FCGR3B`）作为保守参考标签；但 pan-leuko 组成层不能只依赖成熟 `Ref_Neutrophil`。对 `Identity_Immature_Neu` 动态阳性、且未落入 T/B/NK 强免疫标签、无上皮/基质/内皮/artifact/高双胞信号的细胞，R/09 将其并入 `Neutrophils` 总口径，同时单列 `Immature Neutrophil-like`。若这些细胞原本被 `PanLeuko_Class` 标为 `Ref_Monocyte`，R/09 会从 monocyte 池扣除后再并入 neutrophil-like 层，避免 RM260414-2 类样本因未成熟粒细胞缺少 `FCGR3B` 而出现中性粒细胞假性塌陷。该口径不等价于 PMN-MDSC；PMN-MDSC 仍由 `OLR1/ARG1/IL1R2/CD84` 功能性抑制程序在 neutrophil-like 池内二次识别。

**DLD-Activated Neutrophil-like overlay（审计层，Phase A）**：R/09 在 neutrophil-like 池（`pmn_cells`）内额外计算一个激活状态 overlay，命名为 `DLD-Activated Neutrophil-like`（内部键：`DLD_Activated_Neutrophil_like`；中文：DLD 芯片激活中性粒样细胞）。此 overlay 不参与终末分类，不影响 InferCNV 参照，不影响 CTC/CTM 计数，仅用于审计和纵向追踪。设计依据已归档至 `docs/archive/improvement/DLD_activated_neutrophil_like_cells.md`；触发样本为 `RM260414-4`，其中 790 个旧版 chr19-del 肿瘤候选细胞经 V14a 重分析后有 611/612 被 `CNV_Verify_Status = Refuted_Artifact` 拒绝，且具有强中性粒身份（Identity_Neutrophil > 0.1：765/790）和极低 RNA 复杂度（中位 nCount=566.5 vs 样本全局 1510）。

**门控逻辑（Oracle 建议，4 轴独立打分）**：在 `pmn_cells` 上分别计算四个激活轴的 `g_mean` 分数，每轴独立使用 `adaptive_upper()` 计算样本内 aMAD 阈值，复合规则为"≥2/4 轴超过各自阈值"方可入选：
- 炎症 / NF-κB 轴：`CXCL8, IL1B, NFKBIA, TNFAIP3`（可通过 `cfg$dld_neu_inflam` 覆盖）
- 处理应激 / 即刻早期轴：`FOS, JUN, DUSP1, IER3`（可通过 `cfg$dld_neu_stress` 覆盖）
- 脱颗粒 / 抗菌程序轴：`MMP9, LTF, LCN2, MPO, ELANE`（可通过 `cfg$dld_neu_degranu` 覆盖）
- 黏附 / 芯片接触轴：`ITGAM, ITGB2`（可通过 `cfg$dld_neu_adhesion` 覆盖）

**与 PMN-MDSC 的关系**：两者为非互斥 overlay，均在 `pmn_cells` 池上独立计算，允许一个细胞同时被标记为两者。R/09 额外输出重叠计数 `dld_activated_pmn_mdsc_overlap`，用于区分芯片诱导激活与真实免疫抑制程序的贡献——健康对照中的重叠率为芯片诱导基线，患者样本中超出该基线的部分才具有临床意义。

**不应使用的报告措辞**：不得使用"肿瘤相关中性粒细胞"、"恶性中性粒细胞"、"克隆相关中性粒细胞"（需正交 BAF/DNA 证据），整组不应标注为 PMN-MDSC。推荐措辞："consistent with a DLD-chip activation-compatible neutrophil-like state"、"CNV-refuted neutrophil-like background cells"。

### 第二层：T 细胞功能状态层 (T-cell Functional Layer)

这一层回答“免疫监视实体的战斗力及可再活化潜力”。

通过连续评分模型（Continuous Scoring）刻画 T 细胞的耗竭与分化轴：

**CD8+ T 细胞耗竭谱 (Exhaustion Spectrum)**：

**终末耗竭评分 (Tex-term)**：以 `configs/run_config.yaml::pan_leuko_ana.tex` 为权威基因集; 当前基线为 PDCD1, CTLA4, LAG3, HAVCR2, TIGIT, TOX, CD8A。`CXCL13` 不在当前默认 Tex-term 配置中。

**效应功能检测**：同步计算 GZMB, PRF1, IFNG 评分。若 Tex 评分高而效应分子低，提示监视功能丧失。

**前体耗竭状态 (Texstem / Tpex)**：

重点识别 TCF7 (TCF1), SLAMF6, CXCR5 阳性群体。这类细胞在治疗压力下具备向效应细胞转化的潜力，是评估免疫再活化能力的关键指标。

**CD4+ 辅助与功能障碍层**：

**Helper-like / Activated**：高表达 CD40LG, IL2。

**Dysfunctional / Exhausted-like**：当前 `cd4_dys_cells` 使用 PDCD1, LAG3 的均值分数和 aMAD 上界识别; IFN 响应不参与当前 R/09 门控。

### 第三层：免疫抑制层 (Immunosuppressive Eco-layer)

这一层级回答“循环系统中是否形成了利于肿瘤逃逸的抑制性生态”。

本模块采用与大细胞分析完全一致的髓系模块化分层策略：

**髓系抑制生态 (Myeloid Suppressive Modules)**：

**PMN-MDSC-like (颗粒性)**：以 `configs/run_config.yaml::pan_leuko_ana.pmn_mdsc` 为权威基因集; 当前 R/09 基线为 OLR1, ARG1, IL1R2, CD84 的均值分数 + aMAD 上界。

**M-MDSC-like (单核性)**：当前 R/09 使用 `g_max(config$pan_leuko_ana$m_mdsc)` 高表达 + `g_max(config$pan_leuko_ana$m_mdsc_negative_hla)` 低表达的双门控。基线正向 panel 为 CD14, CD274, PDCD1LG2, IDO1, LGALS9, CD155, VSIR; HLA-low 负向 panel 为 HLA-DRA, HLA-DRB1。

**Suppressive TAM-like (巨噬样)**：两阶段门控。第一阶段（特异性门）：`g_max(CD163, MRC1)` 必须超过自适应阈值（min_floor=0.3）——CD163 和 MRC1 是 M2 极化的特异性标记，APOE 和 C1QA 单独不足以入门，因为两者在正常外周血单核细胞中广泛低量表达。第二阶段（确认门）：4 基因均值 `mean(CD163, MRC1, APOE, C1QA)` 需同时超过自适应阈值（min_floor=0.2）。两阶段同时满足方可被标记为 TAM-like。此外，TAM-like 从 DC 池中排除（setdiff），避免双重计数。

**Antigen-presentation-low (低抗原呈递)**：监控 HLA-DRA, CD74 的显著下调。

**Inflammatory Myeloid (炎症性髓系)**：监测促炎程序的过度激活情况。

**Treg 功能模块 (Regulatory T-cell Module)**：

**核心判定**：以 `configs/run_config.yaml::pan_leuko_ana.treg` 为权威基因集; 当前基线为 FOXP3, IL2RA, CTLA4, TIGIT, TNFRSF18, TNFRSF4。`IKZF2` / `BATF` 不在当前默认配置中。

**活化态分析**：结合 LTB, IL7R 表达下调区分 Activated Treg 与静息态细胞。

### 第四层：免疫治疗相关靶点层 (Therapeutic Target Surveillance)

这一层回答“外周免疫系统上是否存在可解释治疗反应的分子变化”。

对以下分子轴的程序性表达进行纵向追踪，并克制性地提供临床解释：


| 监控维度 | 关键分子/程序 | 生物学与耐药意义 |
|------|---------|----------|
| T 细胞检查点 | PDCD1, CTLA4, LAG3, TIGIT, HAVCR2 | 评估主要监视轴的疲劳程度与耐药相关性。 |
| Treg/抑制性轴 | CTLA4, TIGIT, TNFRSF18 (GITR), TNFRSF4 (OX40), IL2RA | 监控调节性细胞的抑制强度是否随耐药发生而增强。 |
| 髓系调节轴 | CD274 (PD-L1), PDCD1LG2 (PD-L2), IDO1, LGALS9, CD155/PVR, VSIR (VISTA) | 识别由 MDSC-like 或单核/巨噬群体主导的旁路抑制路径。 |


## 第三阶段：标准化输出口径与跨中心一致性规范

为了确保纵向队列在跨医院、跨批次分析时的可比性，本架构规定必须强制输出以下三种统计口径，以排除背景群体波动的干扰：

**全口径占比 (Fraction of total WBC)**：

**定义**：目标亚群占全部过滤后有效 WBC 的百分比。

**用途**：反映系统性免疫景观的总趋势。

**关键指标**：Total Treg / Total WBC, Total PMN-MDSC / Total WBC。

**谱系内占比 (Fraction within Compartment)**：

**定义**：目标亚群占所属淋巴（Lymphoid）或髓系（Myeloid）大类的百分比，或占特定前体细胞的百分比。

**用途**：排除总免疫成分漂移的干扰，精准识别功能转换。

**核心对齐指标**：

Treg / Total CD4+ T：判断是否发生了 CD4 向 Treg 的表型转换。

Tex CD8 / Total CD8+ T：判断 CD8 监视实体的耗竭比例。

PMN-MDSC / Total Neutrophil-like：判断中性粒细胞向抑制性状态的极化程度。

**绝对计数代理指标 (Absolute Count Proxy)**：

**条件**：需结合实验记录的初始血液体积、细胞输入量及测序回收率信息。

**定义**：通过公式 $Count_{abs} = \frac{N_{cluster}}{N_{total}} \times \text{Capture Efficiency} \times \text{Input Concentration}$ 进行估算。

**用途**：在纵向分析中验证细胞是否发生了绝对数量的增减，是评价免疫负荷的最高标准。

### 代码实现落点（与 `R/09_pan_leuko.R` 对齐）

四层模型的代码映射如下。`Population` 主表中的类别进入横截面 PDF 表格（由 Rule 14 筛掉 0 计数）、样本级 `_Pan_Leuko_Metrics_R.csv` 和患者级 `_longitudinal_immune_tracker.csv`；`cd8_effector_cells` 作为功能对照只进入 audit 与 checkpoint surveillance，不进入主 `Population` 表或 longitudinal tracker。第四层 checkpoint 矩阵作为独立 CSV 输出。

**第一层（免疫组成）**：`t_cells` / `cd4_t_cells` / `cd8_t_cells` / `other_t_cells` / `b_cells` / `nk_cells` / `mono_cells` / `pmn_cells` / `mature_neu_cells` / `immature_neu_cells` / `classical_mono_cells` / `intermediate_mono_cells` / `nonclassical_mono_cells` / `dc_cells`。

**第二层（T 细胞功能状态）**：
- CD8 效应对照：`cd8_effector_cells`（GZMB/PRF1/IFNG 显著阳性），用于与 Tex-term 对抗评估"监视功能丧失"; 当前仅写入 audit 与 checkpoint surveillance。
- Texstem/Tpex：`texstem_cells`（TCF7/SLAMF6/CXCR5 任一显著阳性），作为 CD8 耗竭谱的再活化潜力储备。
- CD4 Helper-like：`cd4_helper_cells`（CD40LG/IL2 高表达）。
- CD4 Dysfunctional：`cd4_dys_cells`（PDCD1/LAG3 高表达）。

**第三层（免疫抑制生态层）**：
- PMN-MDSC：`pmn_mdsc_cells`（OLR1/ARG1/IL1R2/CD84 均值分数高表达; 已实现；分母为 mature + immature 的 neutrophil-like 池）。
- M-MDSC：`m_mdsc_cells`（CD14/CD274/PDCD1LG2/IDO1/LGALS9/CD155/VSIR 高表达且 HLA-DRA/HLA-DRB1 低表达; 已实现）。
- TAM-like overlay：`tam_cells`（CD163/MRC1/APOE/C1QA 高表达），作为 monocyte 池上的非互斥标签。
- Antigen-Presentation-Low overlay：`ap_low_cells`（HLA-DRA/CD74 显著下调，通过 `adaptive_down_threshold` 与池内中位数做 1.5×MAD 偏下切割）。
- Inflammatory Myeloid overlay：`inflam_cells`（IL1B/TNF/CXCL8/NFKBIA 高表达）。
- Treg 活化态：`treg_activated_cells` / `treg_resting_cells`（按 LTB/IL7R 下调二分 Treg 池，在 Treg 内部互斥）。

**第四层（免疫治疗靶点监控）**：独立 CSV `{patient_id}_{sample_id}_Checkpoint_Surveillance.csv`。
- 行 = 25 个谱系/overlay 池（使用内部 `Compartment` ID, 如 `CD4_Total`, `CD8_Effector`, `TAM_like`; 含上述所有第二/三层亚群 + 总谱系 + 细分亚型）。
- 列 = `Compartment, N_Cells, <checkpoint_gene>..., Axis_Role`。
- 每个细胞池对每个 checkpoint 基因输出平均 log-norm 表达（missing 基因自动从列中删除并在日志中告警）。
- `Axis_Role` 主分类：`T_Checkpoint_Axis` / `Treg_Suppressive_Axis` / `Myeloid_Regulatory_Axis`，对应上表三行；未匹配 compartment 会落入兜底 `Other`，当前 24 个基线池预期均由前三类覆盖。

### 运行审计字段（`_strategy_audit/<sid>/strategy_change_audit.jsonl` 的 `pan_leuko_metrics` 阶段）

- 第一层：`total_wbc`, `capture_efficiency`, `input_estimated`, `cd4_t`, `cd8_t`, `other_t`, `treg`, `tex`, `classical_mono`, `intermediate_mono`, `nonclassical_mono`, `dc_cells`, `neutrophils`, `mature_neutrophils`, `immature_neutrophil_like`, `m_mdsc`, `pmn_mdsc`。
- 第二/三层新增计数：`cd8_effector`, `texstem`, `cd4_helper`, `cd4_dysfunctional`, `treg_activated`, `treg_resting`, `tam_like`, `ap_low`, `inflammatory_myeloid`。
- **Phase A 审计层（DLD-Activated Neutrophil-like）**：`dld_activated_neutrophil_like`（overlay 计数）, `dld_activated_pmn_mdsc_overlap`（与 PMN-MDSC 重叠计数）。
- aMAD 动态阈值（便于纵向对比漂移）：`cd4_thr`, `cd8_thr`, `treg_thr`, `tex_thr`, `pmn_mdsc_thr`, `im_neu_pan_leuko_thr`, `m_mdsc_pos_thr`, `m_mdsc_neg_thr`, `mono_cd14_thr`（DC 排除门 CD14 阈值）, `mono_classical_thr`（多基因 Classical Mono 阈值）, `mono_nonclas_thr`（多基因 Non-classical 阈值）, `dc_thr`, `cd8_effector_thr`, `texstem_thr`, `cd4_helper_thr`, `cd4_dys_thr`, `tam_spec_thr`（CD163/MRC1 特异性门）, `tam_full_thr`（4 基因均值确认门）, `ap_down_thr`, `inflam_thr`, `treg_activated_thr`, `dld_neu_inflam_thr`, `dld_neu_stress_thr`, `dld_neu_degranu_thr`, `dld_neu_adhesion_thr`, `dld_neu_min_axes`（激活轴最小满足数，默认 2）。
- 第四层矩阵尺寸：`checkpoint_genes_resolved`, `checkpoint_genes_missing`, `checkpoint_compartments`。


## 已知局限性与待解决问题

### Classical Monocyte 分型持续为零（P1，待上游修复）

**现象**：尽管 Fix A 将 Classical Mono 分型从 CD14 单基因改为 `g_max(CD14, S100A8, S100A9, VCAN, CCR2)` 多基因 panel，benchmark 回归（2026-04-28, label: `tam_fix`）显示所有 Dapu 样本中 `classical_mono` 仍为 0，`mono_classical_thr` 实际值在 7.3–8.6 之间（极高）。

**根本原因**：`adaptive_upper(n_mads=3)` 无法在"整体均匀高表达"的池内切出子集。S100A8/S100A9 在 `Ref_Monocyte` 池内广泛高表达（包括被误标为单核的中性粒细胞），导致 `median + 3×MAD` 推到表达值顶端，没有细胞能通过。这是上游 `Ref_Monocyte` 分类的纯度问题，不能在 R/09 内部完全解决。

**影响**：Classical / Intermediate Mono 的绝对计数不可信；Non-classical（依赖 FCGR3A/CX3CR1，也受同样问题影响但轻微）偏低。V14a 起，`Identity_Immature_Neu` 阳性细胞会先从 monocyte 池扣除并并入 neutrophil-like 组成层，因此 RM260414-2 类未成熟粒细胞富集样本的总中性粒口径不再因 `FCGR3B` 缺失而塌陷。TAM-like、PMN-MDSC、DC、AP-Low 等 overlay 指标仍需结合上游参考纯度审阅。

**待办**：  
- 诊断上游 `R/02_lineage_scoring.R` 或 `R/03_fetch_references.R` 中 `Ref_Monocyte` 标签是否把中性粒细胞包含进去  
- 考虑把 Classical Mono 分型改为基于 S100A8/HLA-DRA 的比值（ratio-based）或固定百分位阈值，而非 `adaptive_upper`

## 总结：本策略的科学价值

通过这一全白细胞分层分析策略，本研究实现了从简单的“血液细胞成分表”向“肿瘤-免疫博弈图谱”的跨越。

**定义完全对齐**：髓系分层逻辑（PMN-MDSC, M-MDSC, TAM-like）与大细胞组一致，确保了“种子细胞（CTC）”与“宏环境（WBC）”在同一套生物学语言下进行对话。

**高灵敏度基准**：利用 30k 的 WBC 数据构建多谱系参考池，为大细胞组的 InferCNV 判定提供了最精准的基准校准。

**标准化输出**：通过三种统计口径（全口径、谱系内、绝对计数代理）的强制对齐，彻底解决了批次效应和总背景波动对结果的误导，增强了多中心临床研究的证据强度。
