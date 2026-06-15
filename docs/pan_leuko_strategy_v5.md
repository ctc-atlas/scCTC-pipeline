# DLD Pan-Leuko V5 白细胞分选策略：独立当前合同

> 更新日期：2026-05-25
>
> 本文是当前白细胞分选/分类与免疫宏环境报告策略的独立合同。阅读本文不需要先读 `pan_leukocyte_strategy_v4.md` 或 rare-cell 旧版策略；旧版文档只保留为历史审计材料。
>
> 当前代码口径：V5 的 UCell lineage axes、neutrophil-first、strict/expanded 双口径、CBC 五分类、Immune_Response_Tier、Treatment_Risk_Flags、residual decomposition 和 denominator audit 已进入 `R/09_pan_leuko.R`。R/03 上游同步路径已实证证伪并归档为 SUNSET；当前生产仍使用既有 `PanLeuko_Class` strict reference label。

## 1. 策略边界

Pan-leuko V5 负责循环白细胞和免疫宏环境分选，不负责给细胞打 malignant 标签。它与 rare-cell 模块的边界是：

1. WBC 模块识别 T、B、NK、Mono/Macrophage、Neutrophil、Eosinophil、Basophil、DC/APC、Residual WBC-like、Non-WBC hema 和 Not-WBC。
2. Epithelial-dominant、强 CNV 或 rare-cell 可疑细胞不沉入 WBC 分母；它们必须被显式排除或转送 rare-cell audit。
3. 功能态 overlay 只叠加在已确认主谱系的细胞上，不单独决定谱系。
4. CBC 五分类视图用于与临床血常规语言对齐，但不是临床 CBC 的直接替代。
5. Immune_Response_Tier 和 Treatment_Risk_Flags 是报告排序/提示层，不是诊断结论。

## 2. 当前实现层级

| 层级 | 当前状态 | 主要文件 | 输出 |
|---|---|---|---|
| R/02 lineage scoring | 已上线 | `R/02_lineage_scoring.R` | 13 个 WBC UCell identity axes + non-WBC exclusion axes |
| R/03 reference class | 已上线，V5 上游同步路径 SUNSET | `R/03_fetch_references.R` | 生产仍提供 `PanLeuko_Class` strict reference label；V5 R/03 soft-gate flag 默认关闭 |
| R/09 V5 classifier | 已上线 | `R/09_pan_leuko.R` | `Assigned_Lineage`, `Lineage_Subtype`, `Lineage_Confidence`, CBC metrics |
| Functional overlay | 已上线 | `R/09_pan_leuko.R` | Treg/Tex/MDSC/IFN/CRS/HLA loss/left shift 等 |
| Clinical report bridge | 已上线 | `R/08_clinical_report.R`, `R/09_pan_leuko.R` | immune state summary、PDF immune pages |
| R/03 Phase 4 reference sync | SUNSET / 保留开关 | configs 与 `scripts/ops/run_pan_leuko_v5_phase4_*` | 2026-05-16 实证显示 R/03 改造对 CTC 计数无显著收益；后续只在重建 pooled reference 的单独项目中重评 |

## 3. 核心原则

1. 基因集优先于单基因。微孔板平台和 DLD-chip 背景下单基因 dropout 高，谱系入门以 UCell gene-set axes 为主。
2. 连续分数用于排序和审计，不直接替代多证据分选。
3. Rescue 与 gate 分离。高敏感低特异 marker 可用于 rescue/audit，但不能单独决定身份。
4. Neutrophil 必须优先处理。DLD-chip 富集中性粒和低复杂度颗粒细胞会系统性干扰 mono/DC 分选。
5. WBC 分母必须干净。Erythroid、platelet/MK、epithelial-dominant、artifact 和 Not-WBC 不能进入 CBC 分母。
6. 主报告克制。底层可保留细分和 overlay，主报告只展示医生能稳定理解的主类和必要风险提示。
7. 覆盖率不足时必须降级解释，不能为了完整表格而输出过度确定的比例。

## 4. 输入字段

Pan-leuko V5 使用以下输入：

- `PanLeuko_Class`：R/03 参考标签，提供 strict path。
- `Identity_*`：R/02 生成的 UCell identity axes。
- QC/物理字段：`nCount_RNA`、`nFeature_RNA`、`Doublet_Score`、artifact/stress/mitochondrial fractions。
- rare-cell 交互字段：epithelial/hema/CNV 相关 metadata，用于 Not-WBC 或 Send_To_Rare_Cell_Audit。
- 免疫功能分数：Treg、Tex、cytotoxic、IFN、CRS、HLA loss、MDSC、DLD-activated neutrophil-like 等。

## 5. Identity axes

### 5.1 WBC lineage axes

| Axis | 代表基因 |
|---|---|
| `Identity_T_cell` | CD3D, CD3E, CD3G, TRAC, TRBC1, TRBC2, CD2, CD7 |
| `Identity_B_cell` | CD79A, CD79B, MS4A1, CD19, BANK1, BLNK |
| `Identity_NK_cell` | KLRF1, FGFBP2, GNLY, NKG7, KLRD1 |
| `Identity_Plasma_Cell` | MZB1, JCHAIN, IGHG1, IGHA1, IGKC |
| `Identity_Classical_Mono` | CD14, LYZ, FCN1, S100A8, S100A9, VCAN, CCR2 |
| `Identity_NonClassical_Mono` | FCGR3A, MS4A7, LST1, LYPD2, CDKN1C, HES4 |
| `Identity_DC_cDC1` | CLEC9A, IRF8, XCR1, BATF3 |
| `Identity_DC_cDC2` | CD1C, IRF4, CLEC10A, FCER1A |
| `Identity_DC_pDC` | LAMP3, CLEC4C, IL3RA, TCF4, JCHAIN |
| `Identity_Neutrophil_Mature` | FCGR3B, CSF3R, S100A12, CXCR2, FPR1, CEACAM3, MNDA |
| `Identity_Immature_Neu` | MPO, ELANE, PRTN3, AZU1, CAMP, DEFA4 |
| `Identity_Eosinophil` | IL5RA, SIGLEC8, PRG2, CLC, CCR3, EPX, MBP |
| `Identity_Basophil` | MS4A2, TPSAB1, TPSB2, CPA3, HDC, GATA2 |

### 5.2 Non-WBC exclusion axes

| Axis | 用途 |
|---|---|
| `Identity_Erythroid` | RBC/erythroid contaminant 排除 |
| `Identity_Platelet` | platelet/MK contaminant 排除 |
| epithelial / stromal / endothelial / artifact axes | Not-WBC、rare-cell audit 或安全网排除 |

## 6. 主分选流程

每个细胞生成三层结果：

| 层级 | 字段 | 用途 |
|---|---|---|
| 主谱系 | `Assigned_Lineage` | 报告和 CBC 对齐 |
| 细分和证据 | `Lineage_Subtype`, `Lineage_Confidence`, `Lineage_Assignment_Source`, `Lineage_Top1/Top2/Margin` | 审计和纵向分析 |
| 功能和风险 | `Functional_State_Flags`, `Treatment_Risk_Flags` | 治疗相关解释 |

### 6.1 安全网

先排除不适合进入 WBC 分母的细胞：

```text
Not evaluable if artifact/stromal/endothelial 非 WBC axis 高、hema imprint 不足、epithelial > hema imprint、doublet risk 过高等。
```

安全网失败的细胞标为 `Not_WBC` 或 `Excluded_Pre_Gate`，不进入 CBC 分母。

### 6.2 Non-WBC 显式排除

| 条件 | 输出 |
|---|---|
| erythroid axis 高 | `Non_WBC_Hema` |
| platelet/MK axis 高且低复杂度 | `Non_WBC_Hema` |
| epithelial-dominant | `Not_WBC` + `Send_To_Rare_Cell_Audit=TRUE` |

### 6.3 Neutrophil-first

中性粒优先级在 mono/eos/baso/DC argmax 之前执行。满足以下任一证据时优先进入 neutrophil：

```text
FCGR3B/CXCR2/CEACAM3 > 0          # CSF3R / S100A12 已按 RM260420-2 实证移除（在 Ref_Mono 反向高表达）
OR granular program count(MPO, ELANE, PRTN3, AZU1, CAMP, DEFA4, CTSG, LCN2, LTF) >= 2
```

若 `IL5RA + SIGLEC8 > 0`，优先评估 Eosinophil 以避免误抢。

命中后：

```text
Assigned_Lineage = "Neutrophil"
Lineage_Assignment_Source = "Neutrophil_Hierarchy_Gate"
Lineage_Subtype = argmax(Mature, Immature, Immature_Myeloid_Boundary)
Lineage_Confidence = High unless downstream audit downgrades
```

### 6.4 Strict path

若 `PanLeuko_Class` 已是可靠 reference label：

```text
Ref_T_Cell       -> T_cell
Ref_B_Cell       -> B_cell
Ref_NK_Cell      -> NK_cell
Ref_Monocyte     -> Monocyte_Macrophage
Ref_Neutrophil   -> Neutrophil
```

输出：

```text
Lineage_Assignment_Source = "Ref_Label"
Lineage_Confidence = "High"
```

### 6.5 Expanded path

未被 strict path 覆盖的细胞进入 UCell argmax：

1. 在 T、B、NK、Plasma、Classical Mono、NonClassical Mono、DC/APC、Eosinophil、Basophil axes 中取 top1/top2。
2. 使用对应 reference pool 的低尾分布设置 entry threshold；margin（top1 与 top2 之差，对 reference pool 分位）只用于后续 confidence 定档，不是赋值门。
3. **赋值门只判 entry**：`top1_score >= entry threshold` 即写入 main lineage 和 subtype。margin 不挡赋值，只决定 `Lineage_Confidence` 的 High / Intermediate / Low（过 entry 但 margin 低 → 仍赋该谱系，confidence=Low）。
4. 未通过 entry threshold 者写入 `Residual_Unresolved`，并按 top axis 分解 residual subtype。

输出：

```text
Lineage_Assignment_Source = "GeneSet_Rescue"
Lineage_Confidence = High / Intermediate / Low
```

## 7. 主谱系和子型

### 7.1 主谱系

`Assigned_Lineage` 共 11 类：

1. `T_cell`
2. `B_cell`
3. `NK_cell`
4. `Monocyte_Macrophage`
5. `Neutrophil`
6. `Eosinophil`
7. `Basophil`
8. `DC_APC`
9. `Residual_Unresolved`
10. `Non_WBC_Hema`
11. `Not_WBC`

Plasma cell 不作为主谱系，作为 B cell 子型呈现。DC cDC1/cDC2/pDC 只作 audit subtype，主报告不把 cDC2 解释为强生物结论。

### 7.2 子型

| 主谱系 | 子型 |
|---|---|
| `T_cell` | CD4, CD8, Treg, Other_T |
| `B_cell` | Naive_Memory, Plasma |
| `Monocyte_Macrophage` | Classical, Intermediate, NonClassical, Mono_NOS |
| `DC_APC` | **当前不细分**（`Lineage_Subtype=NA`，见下注）；规划子型 cDC1, cDC2, pDC, DC_NOS |
| `Neutrophil` | Mature, Immature, Immature_Myeloid_Boundary |
| `Residual_Unresolved` | Residual_T_like, B_like, NK_like, Mono_like, Neutrophil_like, DC_APC_like, Granulocyte_like, Hema_NOS |

`Immature_Myeloid_Boundary` 表示颗粒程序与 mono 标记同时存在、且缺乏成熟中性粒 Tier-1 marker 的边界细胞，可作为紧急造血 / GMP-like / M-MDSC 候选审计，但不自动产生 malignant 解释。

**DC_APC 子型现状（未实现）**：代码把 cDC1/cDC2/pDC 三个 identity 轴用 `pmax` collapse 成单一 `DC_APC` 轴再 argmax（`R/09_pan_leuko.R:916/2038`），collapse 丢掉了哪个子轴胜出，故被判为 `DC_APC` 的细胞 `Lineage_Subtype` 恒为 `NA`，不写 cDC1/cDC2/pDC/DC_NOS。根因不只是技术：DC 参考池本身是从单核参照池抠出来的（`R/09:934/2057`，`Ref_Monocyte` 派生），cDC2 与经典单核 marker（CD1C/FCER1A）及转录组高度重合，强行细分有把单核误标成 DC 的风险——与 §14「cDC2 真实性」audit-only 风险一致。启用 DC 子细分须先做 §14 的 cDC2↔单核边界重合率评估，再作为带验证的策略变更引入。

## 8. CBC 五分类视图

| CBC 类别 | 聚合 |
|---|---|
| Neutrophils | `Neutrophil` |
| Lymphocytes | `T_cell + B_cell + NK_cell`，Plasma 作为 B subtype 计入 |
| Monocytes | `Monocyte_Macrophage` |
| Eosinophils | `Eosinophil` |
| Basophils | `Basophil` |
| 不进 CBC 分母 | `DC_APC`, `Residual_Unresolved`, `Non_WBC_Hema`, `Not_WBC` |

双口径：

```text
CBC_X_strict_count   = cells in X with Lineage_Assignment_Source == Ref_Label
CBC_X_expanded_count = all cells in X
CBC_X_strict_pct     = strict_count / CBC_total_strict
CBC_X_expanded_pct   = expanded_count / CBC_total_expanded
```

报告默认显示 expanded，括号或审计字段保留 strict。跨版本纵向比较优先看 strict，临床 CBC 对话优先看 expanded 但必须带覆盖率说明。

### 8.1 芯片类型与 WBC 比例参考有效性（硬约束）

WBC 五分类比例「是否符合预期」的判读**只对 Q6 / 免疫细胞分选芯片有效**。Q115 / 大细胞分选芯片按尺寸富集大细胞，淋巴细胞被分选门滤掉，因此 Q115 样本的淋巴比例（典型 1–5%）是分选假象而非生物学信号，不能与正常参考区间比较。**同理，中性粒成熟度（未成熟/PMN）也只对 Q6 有效**：大细胞分选偏向更大的细胞（未成熟前体偏大）→ 系统性抬高未成熟分数（HD 实测 Q6 median 5.7% ≪ Q115 10.7% ≪ 达普 max 51.7%，见 `docs/improvement/todo/pan_leuko_v5_known_caveats.md` item K），故非 Q6 不评估中性粒成熟度门、报告中标「不适用/未评估」。

- 芯片类型的权威来源是 `docs/snapshots/scRNA-seq-list-*.csv` 的芯片型号列（`Q6*` vs `Q115*`，与「分选方式」方法列不同），由 `get_chip_type()` 解析；解析不到记为 `Unknown`，保守按非 Q6 处理并显式 log（不静默回退）。
- summary CSV 写入 `Chip_Type` 与 `WBC_Differential_Reference_Valid`（`= (Chip_Type == "Q6")`）。
- 报告侧：仅 Q6 样本绘制 CBC 五分类 HD 正常区间绿带；非 Q6 样本不画绿带、标题与表头注明「芯片不分淋巴，无参考区间，比例仅供观测」。
- 详见 memory `project-chip-types` 与 `R/10_build_pooled_wbc_ref.R` 的 `lymph_only_samples`（后者是建参考池用的精选子集，**不是**完整 Q6 名单，不可当芯片来源复用）。

## 9. 覆盖率和完整性告警

| 条件 | 动作 |
|---|---|
| `Residual_Unresolved / Total_WBC_like >= 0.10` | 报告覆盖率告警，CBC 仅供参考 |
| `>= 0.20` | T/B/NK/Mono/Neu 占比标记低覆盖 |
| `>= 0.40` | 禁止直接判断是否正常范围 |
| low-confidence rescue fraction >= 0.30 | 置 `Low_Confidence_Rescue_Dependency_Alert=TRUE` + log，提示主要结论依赖 low-confidence rescue |
| mono strict-expanded gap >= 0.15（即 15 个百分点，`gap_mono` 为 0-100 标度） | 置 `Mono_Rescue_Burden_Alert=TRUE` + log，标记单核救援负担显著 |
| denominator invariant fail | 拒绝输出或标记 metrics integrity failed |
| duplicate metrics CSV | 报告头显式提示 |

## 10. 功能 overlay

功能 overlay 只在主谱系已确认的细胞上解释。

| Overlay | 适用范围 | 含义 |
|---|---|---|
| Treg / Tex / Texstem / Tpex | T cell | 调节、耗竭和再激活潜能 |
| CD8 cytotoxic / NK cytotoxic | CD8/NK | 抗肿瘤效应代理 |
| PMN-MDSC / M-MDSC / TAM-like | myeloid/neutrophil/mono | 免疫抑制生态 |
| Type-I IFN response | all WBC-like | IFN 激活或免疫相关 AE 风险 |
| CRS signature | monocyte/myeloid | CAR-T / 双抗 CRS 风险提示 |
| HLA loss burden | APC/B/mono/DC | 抗原呈递缺陷 |
| DLD-Activated Neutrophil-like | neutrophil | DLD-chip 激活兼容状态 |
| Cycling immune-like | WBC-like | 治疗后免疫重建或骨髓恢复 |
| Stress/apoptotic | WBC-like | 样本处理或治疗应激 |
| Neutrophil maturation stage（promyelo / band / mature）| neutrophil | 粒系成熟分期 / 左移分辨；ambient-robust 颗粒程序共表达（item K 噪声 immature/PMN 的修复）|

`Activated_Myeloid_Neutrophil_like_Candidate` 只进 audit CSV，不进主 PDF，不参与 rare-cell 或 InferCNV 决策。

### 10.1 中性粒成熟分期（granulopoiesis stage）

基于 `Assigned_Lineage=="Neutrophil"`（与 `Left_Shift_Index` 同基底），用**绝对多基因共表达计数**判据分期（抗 dropout / ambient MPO·ELANE 噪声 —— 修复 item K 记录的 early-block `Immature_Neu_Frac_Of_PMN_Pct` 噪声口径根因）：

- `Promyelocyte`：primary/azurophil（MPO/ELANE/PRTN3/AZU1/DEFA4/CTSG）共阳 ≥3
- `Band_Metamyelocyte`：specific/secondary（LTF/LCN2/CAMP/CEACAM8/MMP8）共阳 ≥2 且 primary <3
- `Mature_Segmented`：secretory（FCGR3B/CXCR2/S100A12/SELL/FPR1）共阳 ≥2 且 primary <2
- 其余 `Unclassified`（dropout 致分期证据不足，非生物分期）

**评估门（关键，区别于芯片门）**：仅在 **中性粒数 ≥ `thresholds.neu_maturation_min_cells`（默认 200）且非 droplet 平台** 时评估（`Neutrophil_Maturation_Evaluable`）。droplet 平台即使 Q6 芯片也丢中性粒（每样本个位~数十个），故按平台 + 实际中性粒数门控，**不用 `Chip_Type`**（该字段对 droplet 误标，见 caveats item K）。Q115 大细胞分选不造出 promyelocyte（Q115-HD 实测 0–0.7%），故**检出未成熟存在**有效；但**绝对比例跨分选（Q115 vs Q6）不可横比**，报告口径限 flag + 同平台/同患者纵向；无偏跨平台定量需 Q6+新格元 数据校准。实证验收见 `docs/improvement/todo/neutrophil_maturation_continuum_pilot_20260529.md` 与 `..._production_spec_20260529.md`。

## 11. 患者级 Tier 和风险 flags

### 11.1 Immune_Response_Tier

```text
composite = 0.30 * Activated_Lymphocyte_Frac
          + 0.20 * Cytotoxic_Effector_Frac
          + 0.20 * min(Type_I_IFN_Response_Frac, 0.30)
          - 0.30 * (PMN_MDSC_Frac + M_MDSC_Frac + TAM_Like_Frac)
          - 0.20 * AP_Low_Frac
```

| Tier | 条件 |
|---|---|
| `Strong_Activation` | composite > 0.40 且 CRS_Frac < 0.05 |
| `Moderate_Activation` | composite > 0.20 |
| `Mixed` | -0.10 <= composite <= 0.20 |
| `Suppression_Dominant` | composite < -0.10 |
| 不可评估 | residual coverage 过高或 denominator fail |

### 11.2 Treatment_Risk_Flags

| Flag | 条件 |
|---|---|
| `CRS_alert` | CRS_Signature_Frac > 0.05 |
| `Hyper_IFN_alert` | Type_I_IFN_Response_Frac > 0.25 |
| `BM_suppression_alert` | Mono/WBC < 3% 或 未成熟-neu/PMN > 70%（≡ mature-neu/PMN < 30%）或 T/WBC < 10%；**三项判据均为 WBC 比例派生量，全部仅在 Q6 芯片下评估** → BM 抑制整体仅对 Q6 有效，非 Q6（Q115/达普大细胞分选：富集大细胞/单核、漏掉淋巴、混淆中性粒成熟度，WBC 比例整体不可靠）**不可评估、不触发**（报告标「未评估」）。各门混淆方向见 §8.1 / item K（mono 富集→偏高漏检；未成熟neu 富集→偏高；T 淋巴漏掉→偏低假阳）。维护者 2026-05-29 决定 mono 也门控（选项 a） |
| `HLA_loss_alert` | HLA_Loss_Burden_Frac > 0.30 |
| `Eosinophilia_alert` | `CBC_Eosinophils_Pct > 5`（= Eosinophil_Frac > 0.05），**仅 Q6 芯片评估**：嗜酸比例是 WBC 差值派生量，非 Q6 大细胞分选下淋巴被滤掉→分母偏小→eos% 假性抬高，与 BM/Mono/T/CBC 绿带同口径只在 Q6 有效；非 Q6 不评估、不触发，报告显示「未评估（非 Q6）」而非「未触发」。注：嗜酸无 `Ref_Label` 池（strict eos≈0），eos% 全部 GeneSet_Rescue 派生，门控用报告展示的 expanded 比例 |
| `Left_Shift_alert` | Left_Shift_Index > 0.20 |
| `MDSC_Burden_alert` | MDSC_Total_Burden > 0.10 |

复合 flags：

- `ICI_AE_High_Concern_Flag = Eosinophilia_alert AND Hyper_IFN_alert`（已生效；因 `Eosinophilia_alert` 仅 Q6 评估，本复合 flag 也仅在 Q6 下可能触发）
- `Ambiguous_Inflammation_BM_Co = CRS_alert AND BM_suppression_alert`
- `Emergency_Granulopoiesis_Flag = Left_Shift_alert AND (BM_suppression_alert OR MDSC_Burden_alert)`

报告呈现（数据支撑硬约束）：免疫 summary PDF 的警报表必须为每个 flag 同时显示**触发它的实测值 + 阈值**，不能只显示触发/未触发；复合 flag 显示其构成项。对应支撑分数持久化到 summary CSV（见 §13）。

为保证临床可读性（不能把证据埋进过密的表）：

- 完整 11 项警报「数值/阈值/状态」表放在**独立的「证据明细」页、全宽、可读字号**（≥9），不得挤在第 1 页右半并靠缩小字号容纳；第 1 页只放**活跃警报**精简表 + 抬头指标 + CBC/overlay。
- **BM 抑制必须有专门的三门证据表**（每门一行：`Mono/WBC <3%`、`未成熟中性粒/PMN >70%`、`T/WBC <10%`），列出 数值 / 异常判定范围 / 是否计入 / 状态。中性粒门以**未成熟/PMN（左移代理，>70% 触发）**呈现，而非「成熟/PMN <30%」——后者数值近 100% 且「成熟」会被误读为功能正常（实含 PMN-MDSC/活化）；门控内部逻辑仍是 `mature < 30%`（≡ 未成熟 > 70%），未改判定。**非 Q6 芯片下三门全部标「不适用/未评估」**：`Mono/WBC` 行「不适用（大细胞分选富集单核扭曲比例）」、`未成熟中性粒/PMN` 行「不适用（大细胞分选混淆中性粒成熟度）」、`T/WBC` 行「不适用（淋巴被分选漏掉）」，BM 总判定标「未评估（非 Q6 芯片：WBC 比例不可靠，三门停用）」（三门均仅 Q6 评估，BM 抑制整体仅 Q6 有效）。整合临床报告的高级概览表也带一行 BM 三门实测值（非 Q6 标不评估）。
- 措辞约束（临床可读性）：列名必须用「异常判定范围」而非「阈值」（各门方向不同，逐格内联标 < / >，「阈值」易被误读方向）；未触发状态用「未触发」而非「正常」（本表只判该门是否触发，不等于完整临床正常区间）。证据页须注明：其余「成熟中性粒」池含 PMN-MDSC / 活化中性粒，不代表功能正常（MDSC 负担另见警报表）。

## 12. rare-cell 边界协议

Pan-leuko V5 不对 CNV+ epithelial-like 或 tumor-like 细胞下结论。边界规则：

1. `Epithelial > Hema_Imprint` 且 epithelial 足够高：`Not_WBC`，`Send_To_Rare_Cell_Audit=TRUE`。
2. IFN+/Innate+ inflammatory monocyte artifact 由 rare-cell 模块输出后，Pan-leuko summary 以 “excluded from rare cell” 行呈现。
3. Reference-confirmed leukocyte 可被 rare-cell 模块用于 Numbat artifact 反驳，但 Pan-leuko 自身不把该细胞写成 malignant。
4. MDSC、DLD-activated neutrophil-like 和 emergency granulopoiesis 都是 immune ecology 信号，不是恶性标签。

## 13. 输出文件

关键输出包括：

- `<sid>_Pan_Leuko_Metrics.csv`
- `<sid>_Immune_State_Summary.csv`
- `<sid>_CBC_Alignment_v5.csv`
- `<sid>_Residual_Decomposition_v5.csv`
- v5 audit jsonl / strategy audit blocks
- metadata 字段：`Assigned_Lineage`、`Lineage_Subtype`、`Lineage_Confidence`、`Lineage_Assignment_Source`、`Functional_State_Flags`、CBC fields、`Immune_Response_Tier`、`Treatment_Risk_Flags`

`*_Immune_State_Summary_v5.csv` 在原有字段外新增（供警报数据支撑与芯片判读）：

- `Mono_Frac_Of_WBC_Pct` / `Immature_Neu_Frac_Of_PMN_Pct` / `T_Cell_Frac_Of_WBC_Pct` — BM 抑制三个判定门的展示分数。**注（2026-05-29）**：`Immature_Neu_Frac_Of_PMN_Pct` 展示口径已改为 §10.1 的 ambient-robust 成熟分期（promyelo+band/全中性粒，`Neutrophil_Maturation_Evaluable=FALSE` 时 NA），修复 item K 的 early-block 噪声口径；**BM_Suppression gate 内部仍用未改动的旧 `mature_neu_frac_p3` 变量**（item K 结论 C：该门从不触发，行为零变化）。
- `Neutrophil_Maturation_Evaluable` + `Neu_Promyelocyte_Frac_Of_PMN_Pct` / `Neu_Band_Frac_Of_PMN_Pct` / `Neu_Mature_Frac_Of_PMN_Pct` / `Neu_Unclassified_Frac_Of_PMN_Pct`（四项和=100%）— §10.1 中性粒成熟分期；评估门 = 中性粒数 ≥`neu_maturation_min_cells` 且非 droplet 平台。
- `Chip_Type`（`Q6` / `Q115` / `Unknown`）与 `WBC_Differential_Reference_Valid`（`= Chip_Type == "Q6"`）— WBC 比例参考有效性，门控 CBC 绿带与 **BM 抑制的全部三项判据（Mono/WBC、未成熟中性粒/PMN、T/WBC）→ BM 抑制整体仅 Q6 有效**（非 Q6 不评估、不触发；见 §8.1、§11.2）。注：成熟分期门控用**实际中性粒数 + 平台**（§10.1），与 BM 的 Chip_Type 门控正交。

- `Low_Confidence_Rescue_Dependency_Alert`（`= lowconf_frac_v5 >= 0.30`）/ `Mono_Rescue_Burden_Alert`（`= gap_mono >= 15` 个百分点）— §9 救援负担两档告警的阈值标记；底层分数仍持久化于 audit 的 `low_confidence_dependency_fraction` / `strict_to_expanded_gap_mono`，触发时同时 `v10_log$warning`。

phase-3 strategy audit block 同步记录 `chip_type`、`wbc_differential_reference_valid`、三个 BM 门分数与 `bm_t_criterion_applied`。

## 14. 当前未完成事项

| 项目 | 当前状态 | 下一步 |
|---|---|---|
| R/03 reference synchronization | 已 SUNSET | 记录见 `docs/archive/improvement/sunset/pan_leuko_v5_phase4_falsification.md`；生产不启用 v5 R/03 soft-gates |
| WBC similarity 与 Pan-leuko reference 联动 | shadow/间接使用 | 先完成 WBC similarity calibration，再决定是否进入反证权重 |
| DC cDC2 真实性 | audit-only 风险 | 汇总 cDC2 与 mono 边界重合率，避免主报告过度解释 |
| Immune_Response_Tier 临床阈值 | 初始工程阈值 | 需要纵向已知应答/无应答样本校准 |
| full RM acceptance 数值归档 | 待整理 | 把 residual、mono subtype failure、HD rescue、denominator invariant 写入归档 |

## 15. 验收要求

1. 改 `R/09_pan_leuko.R` 或相关 config 必须跑对应 pan-leuko panel；若影响 rare-cell 或 report，还需六样本 benchmark。
2. `metrics_denominator_invariant_pass` 必须为 TRUE，否则不能作为 release 输出。
3. HD/healthy controls 中 activated/CRS/Hyper_IFN 不应系统性假阳。
4. RM acceptance 应关注 residual unresolved、mono over-calling、neutrophil recovery、strict-expanded gap 和 CBC alignment。
5. 报告变更必须检查 PDF 页数和关键 immune pages 是否生成。

## 16. 代码地图

| 功能 | 文件 |
|---|---|
| lineage axes | `R/02_lineage_scoring.R` |
| reference label | `R/03_fetch_references.R` |
| pan-leuko classifier and metrics | `R/09_pan_leuko.R` |
| rare-cell/report coordination | `R/08_clinical_report.R`, `R/report/load.R`, `R/report/classify/vetoes.R` |
| configs | `configs/run_config.yaml`, `configs/pan_leuko_v5_phase1_benchmark.yaml`, `configs/pan_leuko_v5_full_rm_acceptance.yaml` |
| ops validation | `scripts/ops/run_pan_leuko_v5_*`, `scripts/ops/check_pan_leuko_v5_*` |
| TODO ledger | `docs/improvement/todo/todo_20260525.md` |
