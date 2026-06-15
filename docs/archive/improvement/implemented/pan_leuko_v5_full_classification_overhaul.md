# Pan-Leuko v5：基因集驱动的全白细胞分层与治疗价值审计层

> Status: improvement proposal — 待评审 / 未实施
> Date: 2026-05-13
> Scope: [docs/pan_leuko_strategy_v5.md](../../../pan_leuko_strategy_v5.md), [R/02_lineage_scoring.R](../../../../R/02_lineage_scoring.R), [R/03_fetch_references.R](../../../../R/03_fetch_references.R), [R/09_pan_leuko.R](../../../../R/09_pan_leuko.R)
> Triggers: 39 个 RM 样本 pan-leuko 报告中 `Unresolved WBC-like / Total WBC` 中位数 29.7%（11.1% – 53.5%）
> 方法论依据：复用 [docs/rare_cell_strategy_v15.md](../../../rare_cell_strategy_v15.md) 的核心范式（基因集 + UCell 连续打分 + Tier 审计 + Phase 化推进 + rescue/门控分离）
> 相关并行提案：[pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md)（低置信 Candidate 标签角度；本文与之非冲突，可作互补）

## 0. 核心原则（继承自 v14c 的方法论）

WBC 模块与稀有细胞模块共用同一套方法论底座，但**职责互补、互不越界**。本提案明确以下六条原则：

1. **基因集优先于单基因**（v14c 一以贯之的核心思想）。微孔板平台的单基因 dropout 率高，单基因门会让 CD14-dropout 单核、CD3D-dropout T、FCGR3B-dropout 中性粒等真实白细胞被打成 `Observation`。所有谱系判读改为 UCell-scored gene-set axes（沿用 [R/02_lineage_scoring.R](../../../../R/02_lineage_scoring.R) 现有基础设施），单基因仅作为 audit / rescue 标记，不作为入门硬门。
2. **连续分数是观测工具，不是分类硬门**（v14c §0 原则 6）。新增 Identity / overlay axes 在 Phase 1 仅写入 metadata 作 audit，不改 `PanLeuko_Class`；Phase 2 才用 argmax 替换分类。
3. **rescue 与门控分离**（v14c §1.3 / 原则 7）。高敏感低特异基因（如 `ENO2`、`NCAM1`、`IL3RA`、`PRG2`）可用于"先把细胞保留到下游分析"的目的，但**不进入 Identity 门控**，避免假阳性污染谱系判读。
4. **跨样本汇聚参照系是上游纯度的杠杆**（v14c §12）。pooled_wbc_ref 让 InferCNV / Numbat 的二倍体基线稳定，间接让 `PanLeuko_Class` 的上游标签更可信；WBC v5 不重复造轮子，直接利用现有 pooled ref。
5. **WBC 模块不评估恶性，但 flag 可疑细胞转送 rare-cell 审计**（与 v14c 的边界协议）。WBC v5 的职责是谱系 + 治疗相关通路分类；任何 Epi-dominant 或高 CNV 信号细胞必须被显式排除出 WBC 分母并标记送 rare-cell 模块——而不是隐性沉入 unresolved。
6. **每个新类别必须有治疗价值**（本提案对 v14c 框架的延伸）。WBC 模块面向的是癌症患者及其治疗决策。新增的谱系 / 通路类别必须能回答以下问题中至少一个：(a) 治疗应答指征；(b) 治疗副作用风险；(c) 免疫抑制环境特征；(d) 免疫再激活潜能；(e) 化疗骨髓抑制状态。
7. **功能态不替代谱系（cell type ≠ functional state）**。所有功能 overlay（exhaustion、cytotoxicity、IFN response、CRS、MDSC 等）只在已确认的谱系池内 overlay 计算，**不能**单独决定一个细胞的谱系归属。例如 IFN-high 或 CXCL8-high 不能单独把一个细胞定义为 T、monocyte 或 neutrophil；overlay 是叠加层，不是分类驱动。
8. **主报告分类克制**。每多一个主分类行（main row），就给医生多一份阅读负担；每多一个 LowConf_* 假分类，就多一次过度解读风险。本提案保留 13 个底层 UCell Identity axes 用于分类引擎，但**主报告呈现层**只展示 8 个 main rows（含 5 个 CBC 五分类必备 + 3 个补充层），其余复杂度全部进 `Lineage_Confidence` / `Lineage_Assignment_Source` / `Functional_State` 等审计字段。这一条复用 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §3 的克制原则。

## 1. 问题陈述

39 个 RM 样本的 pan-leuko 报告中，`Unresolved WBC-like` 占比中位数 29.7%（最低 11.1%、最高 53.5%；≥30% 的样本 23/39、≥40% 的样本 10/39）。`Pan_Leuko_Metrics_R.csv` 的 `Fraction_of_WBC` 列把未定计入分母，导致 T/B/NK/Mono/Neu 占比被系统性低估，无法与临床 CBC 五分类正常参考区间对齐，也无法稳健驱动治疗决策（如 CAR-T 前淋巴细胞绝对值、化疗后 BM 抑制评估、免疫治疗后 Treg/Teff 平衡）。

## 2. 实证根因（4 个高未定样本的未定池分解）

[R/03_fetch_references.R](../../../../R/03_fetch_references.R) 的入门门是 `Identity_<lineage> > ip & <cardinal_gene_count> > 0`，cardinal_gene 是**单基因**（CD3D / CD79A / NKG7 / CD14 / FCGR3B）。这违反 v14c 原则 1（基因集优先于单基因）。

### 2.1 未定池按主导 Identity 轴分解

| 样本 | 未定总数 | Myeloid-dom | Neutrophil-dom | Lymphoid-dom | Epi-dom | 其他 |
|---|---:|---:|---:|---:|---:|---:|
| RM260325-2 | 13,813 | 11,135 (81%) | 784 | 193 | 1,699 | 2 |
| RM260414-2 | 12,076 | 9,780 (81%) | 2,025 | 168 | 0 | 103 |
| RM260402-2 | 8,524 | 6,263 (73%) | 1,869 | 20 | 369 | 3 |
| RM260424-2 | 2,262 | 582 (26%) | 1,505 (67%) | 172 | 0 | 3 |

### 2.2 CD14 单基因门是单核细胞最大损失通道

| 样本 | Myeloid-dom 未定 | 任一 mono panel 标记阳性 (CD14/LYZ/FCN1/S100A8/S100A9/VCAN) | 其中 CD14=0（被现门挡掉） |
|---|---:|---:|---:|
| RM260325-2 | 11,135 | 7,039 (63%) | **5,115** |
| RM260414-2 | 9,780  | 9,715 (99%) | **5,826** |
| RM260402-2 | 6,263  | 4,515 (72%) | **1,963** |
| RM260424-2 | 582    | 536 (92%)   | 140 |

同样的逻辑适用于 CD3D-dropout T（RM260414-2 Lymphoid-dom 168 个中 84 个 CD3D=0 但 CD3E/TRAC/TRBC1/2 任一阳性）、FCGR3B-dropout 中性粒（RM260424-2 1,505 个 Neutrophil-dom 未定，多数缺成熟标记 FCGR3B 但 MPO/ELANE 等颗粒基因阳性）。

### 2.3 未定池里还混有 v4 未建模的真实 WBC 亚群与非 WBC 细胞

| 类别 | 实证计数（未定池内）| 治疗价值 |
|---|---|---|
| 浆细胞（MZB1+ / JCHAIN+） | RM260325-2: 817 / RM260424-2: 608 / RM260414-2: 373 | 浆细胞瘤监测；CAR-T 后 B 细胞耗竭与浆细胞重建评估 |
| 嗜酸性粒细胞 | RM260423-2: 242 / RM260424-2: 58 strict | 免疫治疗 AE（嗜酸性肺炎 / 心肌炎）预警；Th2 反应特征 |
| 嗜碱性粒细胞 / 肥大细胞 | RM260423-2: 75 / RM260424-2: 31 strict | 过敏 / 类过敏型 AE；某些骨髓增殖性疾病随访 |
| 增殖性 leukocyte（MKI67+/TOP2A+ in wbc_cells） | RM260325-2: 2,988 / RM260402-2: 946 | 治疗后免疫重建活跃度；T 细胞克隆扩增信号 |
| 红系污染（HBA1/HBB/GYPA+） | RM260424-2: 1,010 / RM260414-2: 460 | 不归 WBC，但单列以监控样本污染负担 |
| 血小板/巨核 | RM260414-2: 1,288 / RM260325-2: 726 | 不归 WBC，但单列以评估制片质量 |
| Epi-主导细胞 | RM260325-2: 1,699 | **转送 rare-cell 模块作 CTC-WBC cluster 候选审计**（v14c §3 边界协议） |

> CD34+ HSPC 在 4 个样本中 ≤11/样本（噪声水平），不设独立类别。

### 2.4 全 39 RM 样本验证（2026-05-13 实证）

#### 2.4.1 v4 strict 标签下的 CBC 对齐 — **当前状态灾难性偏离**

```
v4 strict (PanLeuko_Class ∈ Ref_*) 标签的 CBC 对齐（39 样本中位）：
  Lymph %:  7.3   (CBC 正常 20-40%)  →   7/39 在正常区间
  Mono  %: 66.3   (CBC 正常  5-10%)  →   0/39 在正常区间 ⚠️
  Neu   %:  9.9   (CBC 正常 40-70%)  →   4/39 在正常区间
```

**关键发现**：Mono % 中位 66.3%、零样本在正常区间——v4 `Ref_Monocyte` 标签**严重过收**，把大量非 Mono 细胞（很可能是 FCGR3B-dropout 中性粒、immature 粒系前体）扫进了 Mono 池。这是 v5 设计必须正面处理的核心问题（见 §3.2.4 Neutrophil-first 优先级规则）。

#### 2.4.1.bis 根因诊断：HD vs PT 对比证实**门控失败而非治疗状态**

```
unresolved % 按 patient 类型分组（39 样本，按 patient_id 前缀 HD/PT 切分）：
  HD samples (n=22):  median = 32.6%  (q25=28.4, q75=38.8)
  PT samples (n=17):  median = 26.1%  (q25=21.3, q75=36.2)
```

**HD（健康对照）反而比 PT（患者）有更高的 unresolved %**。这条数据明确**否定**了"高 unresolved 是癌症治疗状态导致"的可能解释——根因是上游 R/03 单基因门 + 微孔板平台 dropout，对 HD / PT 一视同仁。这一发现强化 §0 原则 1（基因集优先于单基因）与 §3.2.4（Neutrophil-first 优先级）作为正确的修复路径。

**HD 同时作为 rescue specificity 控制**：因为 HD 不应有大量真实病理状态（CRS、Hyper IFN、BM 抑制等），其 GeneSet_Rescue 救援率应保持在低位（§7.3 验收目标 < 15%）；如果 HD 上 rescue 救援大量提升 Mono / Neu 数字，需排查是否过度放宽门控。

#### 2.4.2.bis 单核子型分型失败 19/39 — **Phase 2 必须解决的硬指标**

```
v4 现状："Monocytes & Macrophages" 总数 ≥ 100，但 Classical + Intermediate + Non-classical 之和 = 0
  失败样本：19/39  (HD 9/22, PT 10/17)
```

这是 v4 §"Classical Monocyte 分型持续为零" 问题的**全队列规模量化**。19/39（49%）样本完全无法做单核亚型分析，**HD 与 PT 各占约半**——再次确认这是分类算法层面的失败，不是样本病理状态。

v5 §3.2.4 Neutrophil-first 优先级 + §3.1 UCell-scored `Identity_Classical_Mono` panel 是核心修复路径。Phase 2 验收必须把 `mono_subtype_coverage_failure_rate` 从 19/39 降到 ≤ 5/39（≤ 12.8%）——若达不到则需进一步引入 ratio-based 判别（如 `mean(MPO,ELANE) / mean(FCN1,CTSS)`）。

#### 2.4.2 v5 新类别在 39 样本上的实证规模

| 新类别 | 中位 / q75 / 最大 | 样本数（达到 floor）|
|---|---|---|
| Plasma cell strict（MZB1/JCHAIN + IGH+）| 77 / 214 / 1,331 | **30/39 ≥ 20 个** |
| Eosinophil strict（≥2 of 6 markers）| 97 / 147 / 1,074 | 38/39 ≥ 10 个（**但需 §3.1 Tier 1/2 收紧**）|
| Basophil strict（≥2 of 5 markers）| 0 / 1 / 90 | 5/39 ≥ 10 个 → §4.7 折叠规则坐实 |
| Cycling（MKI67+/TOP2A+ in WBC pool）| 170 / 410 / 3,128 | 25/39 ≥ 100 个 |
| 红系（HBA1/HBB/GYPA+）| 41 / — / 14,701 | 14/39 ≥ 100 个 |
| 血小板/巨核（PPBP/PF4/ITGA2B+）| 193 / — / 2,095 | 29/39 ≥ 100 个 |

#### 2.4.3 §3.2 WBC-like 入门门 Phase 1 dry-run 结果（**核心架构验证**）

| 指标 | v4 现状（中位）| v5 入门门后（中位）| 改善 |
|---|---:|---:|---:|
| `residual_unresolved_fraction` | 40.2% | **6.9%** | **-33.3 pp** |
| 样本 residual < 10% | 0/39 | **24/39** | +24 |
| 样本 residual < 20% | 3/39 | 33/39 | +30 |

入门门规则：`Identity_Hema_Imprint > sample_hema_floor AND Identity_Artifact < 0.1 AND Identity_Epithelial < Identity_Hema_Imprint`。Phase 2 验收目标 (`residual ≤ 10% 中位`) 在 Phase 1 dry-run 即可达到。

#### 2.4.4 DC 子型 cDC2 panel 假阳性警示

cDC1 中位 98（合理）；**cDC2 中位 1,951、最高 11,541**（远超合理 DC 总数，因 CD1C 在部分 monocyte 也表达）。坐实 §4.7：**DC 主行不拆 cDC1/cDC2/pDC**，子型只作 `Lineage_Subtype` audit 字段。

#### 2.4.5 §4.4.3 阈值在 v4 现状的触发分布

```
unresolved %:  <10%: 0    10-20%: 3    20-30%: 6    30-40%: 10    >40%: 20  (共 39)
```

v4 现状 **100% 样本会触发 §4.4.3 第 1 档（≥10%）告警**，51% 样本触发第 4 档（≥40% 红线）。Phase 2 后预期中位降至 6.9%，届时阈值合理。Phase 1 audit 阶段需在报告中显式说明 "v4 现状本身即在告警状态，v5 Phase 2 上线后预期收敛"。

## 3. 方法论：基因集驱动的全白细胞分层

### 3.0 三层输出架构（概念分层）

> 借鉴 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §3。把"主报告呈现"、"细胞元数据"、"审计 CSV"之间的关系明确分层，避免主报告膨胀、避免低置信结论被伪装成确定分类。

每个细胞产出**三层**输出，对应三类不同的消费者：

| 层级 | 字段 / 内容 | 面向对象 | 用途 |
|---|---|---|---|
| **第 1 层：主谱系（Main Lineage）** | `Assigned_Lineage` ∈ {T_cell, B_cell, NK_cell, Monocyte_Macrophage, Neutrophil, Eosinophil, Basophil, DC_APC, Residual_Unresolved, Non_WBC_Hema, Not_WBC} 共 11 类 | 医生 / 患者 / 临床报告 PDF | 保持主报告可读，每个细胞**只属于一个** main lineage；CBC 五分类视图直接由此聚合 |
| **第 2 层：细分亚型 + 证据轴（Subtype + Identity Axes）** | `Lineage_Subtype`、13 个 `Identity_*` UCell 分数、`Lineage_Confidence`、`Lineage_Assignment_Source`、`Lineage_Top1/Top2/Margin` | 审计员 / 算法工程师 / 纵向分析 | 回答"这个细胞为什么归到 Mono"、"CD4/CD8 怎么分的"、"Plasma 占 B 多少"；CBC 五分类对齐与纵向漂移分析的基础数据 |
| **第 3 层：功能 overlay + 治疗风险旗（Functional State + Risk Flags）** | Treg / Tex / Texstem / Activated_Lymphocyte / Type_I_IFN / CRS / Cycling / Stress_Apoptotic 等 overlay；`Treatment_Risk_Flags` 5 项 | 治疗解释 / 医生临床判读 | 回答"这个 mono 池有多少 CRS-like 信号"、"该样本有无 ICI-AE 风险"；overlay 允许非互斥，可同一细胞带多标签 |

**关键架构约束**：
- 第 1 层用第 2 层的 argmax 得到，但 main lineage 总数受 §0 原则 8 约束（保持 ≤ 11 类）
- 第 3 层 overlay 只能在**已确认 main lineage 的细胞**上叠加（§0 原则 7：功能态不替代谱系）
- 第 1 层进 main PDF，第 2 层进样本 CSV，第 3 层进 audit CSV 与 longitudinal tracker
- `LowConf_*` 不允许出现在第 1 层；low-confidence 细胞计入对应 main lineage 的 expanded 计数，但 `Lineage_Confidence = Low` 标记由第 2 层承载

### 3.1 谱系 Identity 轴（替换 v4 的"Identity_lineage + 单 cardinal_gene"二重门）

每个谱系定义为一个 **UCell-scored gene-set axis**，沿用 [R/02_lineage_scoring.R](../../../../R/02_lineage_scoring.R) 的 UCell + `Identity_*` 写入机制。单基因不再用于入门门控；它们只作为 audit / rescue 标记或 overlay 内部判读。

| Identity axis | UCell gene set | v4 状态 |
|---|---|---|
| `Identity_T_cell` | CD3D, CD3E, CD3G, TRAC, TRBC1, TRBC2, CD2, CD7 | 现 `Identity_Lymphoid` 包含 T+B+NK，**需拆分** |
| `Identity_B_cell` | CD79A, CD79B, MS4A1, CD19, BANK1, BLNK | 同上 |
| `Identity_NK_cell` | NKG7, GNLY, KLRD1, KLRF1, KLRC1, FCGR3A (high) | 同上 |
| `Identity_Plasma_cell` | MZB1, JCHAIN, XBP1, IGHG1, IGHA1, IGHM, CD38 (high) | **新增** |
| `Identity_Classical_Mono` | CD14, LYZ, FCN1, S100A8, S100A9, VCAN, CCR2 | **新增**（替代 v4 单基因 CD14 门）|
| `Identity_NonClassical_Mono` | FCGR3A, CX3CR1, MS4A7, LYPD2, RHOC | **新增** |
| `Identity_DC_cDC1` | CLEC9A, IRF8, XCR1, BATF3 | **新增**（仅 audit，不作主行子型 — §2.4.4 实证 CD1C/CLEC10A 在 mono 假阳）|
| `Identity_DC_cDC2` | CD1C, IRF4, CLEC10A, FCER1A | **新增**（同上仅 audit）|
| `Identity_DC_pDC` | LAMP3, CLEC4C, IL3RA, TCF4, JCHAIN | **新增**（同上仅 audit）|
| `Identity_Neutrophil_Mature` | FCGR3B, CSF3R, S100A12, CXCR2, FPR1, CEACAM3, MNDA | **新增**（替代 v4 单基因 FCGR3B 门；MNDA 是 mono/neu 间相对偏 neu 的辅助标记）|
| `Identity_Neutrophil_Immature` | MPO, ELANE, PRTN3, AZU1, CAMP, DEFA4, CTSG | 等价于 v4 `Identity_Immature_Neu` + CTSG |
| `Identity_Eosinophil` | **Tier 1（特异性）**：IL5RA, SIGLEC8；**Tier 2（通用）**：PRG2, CLC, CCR3, EPX, MBP | **新增** + Tier 收紧（§3.2.4 入门规则要求 Tier 1 ≥1 个）|
| `Identity_Basophil` | MS4A2, TPSAB1, TPSB2, CPA3, HDC, GATA2 | **新增**（注意：IL3RA 移出 Baso panel 避免 pDC 交叉；§3.2.4 规则要求 ≥2 markers）|
| `Identity_Erythroid` | HBA1, HBB, HBA2, GYPA, ALAS2, AHSP | **新增**（用于排除非 WBC）|
| `Identity_Platelet_MK` | PPBP, PF4, ITGA2B, GP1BA, TUBB1, GP9 | **新增**（用于排除非 WBC）|

> **rescue/门控分离原则的体现**：`IL3RA` 同时出现在 pDC 和 Basophil 上，单基因无法分。但 UCell 在 panel 内的相对秩会给两轴不同的分数（pDC 由 LAMP3/CLEC4C/TCF4 加权；Basophil 由 MS4A2/TPSAB1 加权），通过 argmax 自然消歧。

### 3.2 谱系分配：argmax + strict-ref 锚定阈值 + 双字段审计

> v4 阈值是 magic number（如 `min_floor=0.05, 0.1, 0.3`），跨样本可比性差，也不能反映本样本内 strict reference 细胞的实际分布。v5 借鉴 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §5 Step 1 的思想：**所有救援阈值锚定到同样本内 strict Ref_* 细胞的低尾分布**，让阈值自适应每个样本的真实数据分布。

#### 3.2.1 strict 与 expanded 两条赋值路径

```text
对每个细胞 c：

  # ============ 安全网（cell-quality + competing-axis 反证据）============
  pass_safety_net :=
    Identity_Artifact      < ip
    Identity_Stromal_CAF   < ip
    Identity_Endothelial   < ip
    Identity_Hema_Imprint  > sample_hema_floor   # = median(hema|strict_ref) - 2*MAD
    Identity_Epithelial    < Identity_Hema_Imprint   # 避免 CTC-WBC cluster 误归
    Doublet_Score          < dbl_thr

  if not pass_safety_net:
    Assigned_Lineage             = "Not_WBC"  → §3.3 非 WBC 路径
    Lineage_Assignment_Source    = "Excluded_Pre_Gate"
    Lineage_Confidence           = "Not_Evaluable"

  elif Identity_Erythroid > erythroid_floor  or  Identity_Platelet_MK > platelet_floor:
    Assigned_Lineage             = "Non_WBC_Hema"  → §3.3 单列
    Lineage_Assignment_Source    = "NonWBC_Hema"
    Lineage_Confidence           = "High"   # 高置信非 WBC

  # ============ Strict path（已有 PanLeuko_Class Ref_* 标签的细胞）============
  elif PanLeuko_Class ∈ {Ref_T_Cell, Ref_B_Cell, Ref_NK_Cell, Ref_Monocyte, Ref_Neutrophil}:
    Assigned_Lineage             = map(PanLeuko_Class)   # 即 v4 的现有归属
    Lineage_Assignment_Source    = "Ref_Label"
    Lineage_Confidence           = "High"

  # ============ Expanded path（基因集 argmax 救援）============
  else:
    lineage_axes = top-2 of {Identity_T_cell, Identity_B_cell, Identity_NK_cell,
                             Identity_Plasma_cell,
                             Identity_Classical_Mono, Identity_NonClassical_Mono,
                             Identity_DC_APC,            # cDC1/cDC2/pDC 子型合并（§4.7）
                             Identity_Neutrophil_Mature, Identity_Neutrophil_Immature,
                             Identity_Eosinophil, Identity_Basophil}
    top1_axis, top1_score, top2_score = ...
    margin = top1_score - top2_score

    # strict-ref 低尾锚定：top1_axis 在同样本 strict Ref_<top1_axis> 池上的分布
    ref_pool = cells with PanLeuko_Class == map_back(top1_axis)
    if length(ref_pool) >= min_ref_n_for_anchor (默认 30):
      entry_thr = quantile(Identity_<top1_axis>(ref_pool), 0.10)   # 低尾 10%
      margin_thr = quantile(top1_score - top2_score over ref_pool, 0.10)
    else:
      # strict ref 不足，退回保守 magic floor
      entry_thr  = 0.10
      margin_thr = 0.05

    if top1_score < entry_thr:
      Assigned_Lineage          = "Residual_Unresolved"
      Lineage_Assignment_Source = "Not_Evaluable"
      Lineage_Confidence        = "Not_Evaluable"
    else:
      Assigned_Lineage          = map_back(top1_axis)
      Lineage_Assignment_Source = "GeneSet_Rescue"
      Lineage_Confidence =
        "High"         if top1_score >= quantile(ref_pool, 0.50) and margin >= margin_thr
        "Intermediate" if top1_score >= quantile(ref_pool, 0.25) and margin >= margin_thr
        "Low"          otherwise  # 进入 expanded 口径但报告侧标低置信
```

#### 3.2.2 输出的每细胞审计字段（写入 Seurat metadata）

| 字段 | 值域 | 含义 | 三层归属（§3.0）|
|---|---|---|---|
| `Assigned_Lineage` | T_cell / B_cell / NK_cell / Monocyte_Macrophage / Neutrophil / Eosinophil / Basophil / DC_APC / Residual_Unresolved / Non_WBC_Hema / Not_WBC（11 类）| 主谱系归属（注意：Plasma 不在 main lineage 列表中，作为 B 子型由 `Lineage_Subtype` 承载）| **第 1 层** |
| `Lineage_Subtype` | T: {CD4, CD8, Treg, Other_T} / B: {Naive_Memory, Plasma} / Mono: {Classical, Intermediate, NonClassical} / DC: {cDC1, cDC2, pDC} / Neu: {Mature, Immature} / 其他 main lineage: `NA` | 细分亚型——独立字段（**不只是报告 sub-row 显示**），便于 group_by 与纵向分析直接消费 | **第 2 层** |
| `Lineage_Assignment_Source` | `Ref_Label` / `GeneSet_Rescue` / `NonWBC_Hema` / `Excluded_Pre_Gate` / `Not_Evaluable` | 这个细胞是怎么被归类的——回答 "Mono 池里有多少是靠 CD14 单基因门进来的、多少是靠基因集救援" | **第 2 层** |
| `Lineage_Confidence` | `High` / `Intermediate` / `Low` / `Not_Evaluable` | 报告侧解读权重；低置信细胞**计入谱系**但标低置信，不创造新主分类 | **第 2 层** |
| `Lineage_Top1_Score` / `Lineage_Top2_Score` / `Lineage_Margin` | float | 连续打分，便于纵向漂移监控与跨样本比较 | **第 2 层** |
| `Send_To_Rare_Cell_Audit` | bool | 当 `Identity_Epithelial > Identity_Hema_Imprint AND > 0.2` 时为 TRUE，转送 rare-cell 模块（§5 边界协议）| **第 2 层** |
| `Functional_State_Flags` | comma-separated 列表，如 `"Tex_like, Type_I_IFN_High, HLA_Low"` | 该细胞带有的所有功能 overlay 标签（非互斥）| **第 3 层** |

#### 3.2.3 `Lineage_Subtype` 的赋值逻辑

`Lineage_Subtype` 由所属 main lineage 池内的二次 argmax 得到（沿用 v4 现有 CD4/CD8 竞争 + dropout floor + adaptive_upper 逻辑，扩展到其他池）：

| Main Lineage | Subtype 内部竞争 | 复用 v4 逻辑 |
|---|---|---|
| `T_cell` | `{CD4, CD8, Treg, Other_T}` — CD4 vs CD8 用现有 `g_max(cfg$cd4_t) > g_max(cfg$cd8_t)` + dropout floor 0.01；Treg 在 CD4 内由 `cfg$treg` g_mean + adaptive_upper 切分 | 完全复用 v4 R/09 |
| `B_cell` | `{Naive_Memory, Plasma}` — Plasma 入门 `(MZB1 + JCHAIN) > 0 或 (IGHG1 + IGHA1 + IGHM) > 0`；其余归 Naive_Memory | v5 新增 Plasma 分支 |
| `Monocyte_Macrophage` | `{Classical, Intermediate, NonClassical}` — UCell argmax 于 `Identity_Classical_Mono / Identity_NonClassical_Mono`；Intermediate 由 Classical/NonClassical 同时为高且 HLA 高 setdiff 得到 | 完全复用 v4 R/09 + 软门修正 |
| `DC_APC` | `{cDC1, cDC2, pDC}` — UCell argmax 于 `Identity_DC_cDC1 / cDC2 / pDC` | v5 新增 |
| `Neutrophil` | `{Mature, Immature}` — `Identity_Neutrophil_Immature > adaptive_upper` 入 Immature；其余入 Mature | v4 V14a 救援逻辑等价 |
| 其他 | `NA` | NK / Eos / Baso / Residual / Non-WBC 不再细分 |

> **关键设计点**：Low-confidence 细胞**进入对应谱系的 expanded 计数**，不创造 `LowConf_T_like` 等伪主分类。但是报告侧通过 `Lineage_Confidence_Distribution` 字段告诉医生 "这个 Mono 数字里有 30% 是 Low-confidence 救援的"。这是并行 §3.1 的核心思想，避免主报告膨胀。

### 3.2.4 Neutrophil-first 优先级规则（**§2.4.1 实证驱动的关键修正**）

**问题**：v4 数据显示 39 个 RM 样本的 Mono % 中位 66.3%（CBC 正常 5-10%），强烈暗示 v4 `Ref_Monocyte` 标签把大量 **FCGR3B-dropout 中性粒** 错收为 Mono。如果 v5 §3.2.1 的 argmax 直接在 12 个 axes 上做，`Identity_Classical_Mono` panel 的 `LYZ + FCN1 + S100A8 + S100A9` 会**继续**把这些细胞拉到 Mono 池——因为 S100A8/S100A9 也是中性粒颗粒蛋白，FCN1/LYZ 在 immature neutrophil 也有表达。

**解决方案**：在 §3.2.1 expanded path 的 argmax 之前，**先做 Neutrophil 抢先决策**——任何细胞只要满足以下任一硬证据，**立刻锁定为 Neutrophil 候选**，不参与 Mono/Eos/Baso/DC 的 argmax：

```text
neutrophil_specific_hard_evidence (cell c) :=
  # Tier-1 中性粒特异基因（在 mono/eos/baso 中表达极低）
  has(FCGR3B) > 0  OR  has(CSF3R) > 0  OR  has(CXCR2) > 0  OR
  has(S100A12) > 0  OR  has(CEACAM3) > 0  OR
  # 中性粒颗粒程序（多基因 sum，避免单基因夸大）
  ( count_sum(MPO + ELANE + PRTN3 + AZU1 + CAMP + DEFA4 + CTSG + LCN2 + LTF) >= 2 )

if pass_safety_net AND not (Erythroid > 0.3 or Platelet > 0.3) AND not Ref_Label path:

  if neutrophil_specific_hard_evidence(c):
    # 进 Neutrophil 池，再做 Mature vs Immature 的子内 argmax
    Assigned_Lineage = "Neutrophil"
    Lineage_Subtype = "Mature" if Identity_Neutrophil_Mature > Identity_Neutrophil_Immature
                    else "Immature"
    Lineage_Assignment_Source = "Neutrophil_Hierarchy_Gate"
    Lineage_Confidence = High / Intermediate / Low 由 strict-ref 锚定阈值得出
  else:
    # 不通过 Neutrophil 优先级 → 原 §3.2.1 argmax 路径
    ... (§3.2.1 expanded path 的 argmax 不再包含 Identity_Neutrophil_Mature/Immature)
```

#### 设计依据

- **Tier-1 特异基因**：FCGR3B / CSF3R / CXCR2 / S100A12 / CEACAM3 在 monocyte / eosinophil / basophil 中表达极低（参考人外周血 scRNA atlases），单基因阳性即足以锁定中性粒身份；不会假阳到 mono / eos / baso。
- **颗粒程序 sum ≥2**：MPO / ELANE / PRTN3 等在 myeloid progenitor / immature monocyte / mast 中也可低表达，单基因不足。要求 ≥2 个基因 raw count > 0 作为 Tier-2 fallback，覆盖 FCGR3B-dropout 但颗粒蛋白阳性的 immature neutrophil。
- **不竞争 Mono / Eos / Baso**：一旦命中此规则，**直接定为 Neutrophil**，不进 argmax。理由是 Neutrophil 特异基因在其他髓系细胞中是 "near-zero baseline"，不存在 "Eos 比 Neu 更可能" 的场景。
- **与 §3.1 Identity_Eosinophil Tier 1 配合**：Eosinophil panel 现要求 Tier 1（IL5RA / SIGLEC8）≥ 1 个；如果一个细胞同时有 IL5RA 阳性 AND 颗粒程序 sum ≥ 2 → 这种细胞应归 Eosinophil（IL5RA 比中性粒颗粒更特异）。**例外规则**：if `IL5RA + SIGLEC8 > 0` → Neutrophil-first 让位给 Eosinophil。

#### 验收指标（新增到 §7）

- **Phase 2 后 Mono % 中位**：从 v4 的 66.3% 应降至 CBC 正常上沿附近（**目标 5-20%**），健康对照 5-10%
- **Phase 2 后 Neu % 中位**：从 v4 的 9.9% 应升至 CBC 正常区间（**目标 40-70%**），健康对照 40-70%
- **Lineage_Assignment_Source 中 `Neutrophil_Hierarchy_Gate` 的占比**：在 DLD 富集样本应显著（≥ 30% of Neutrophil 池）；非富集样本应较少（≤ 10%）

### 3.2.5 Residual 分解（按主导 Identity 轴）

> 借鉴竞争提案：仅一个 `Residual_Unresolved` 桶丢失了诊断信息。当 `top1_score < entry_thr` 但 top1 轴仍可识别时，按主导轴拆分 residual，让审计层一眼看出"这个样本的残余主要是弱 Mono 信号 / 弱 T 信号 / 完全无谱系信号"。

#### 3.2.5.1 子类别定义

```text
对 Assigned_Lineage == "Residual_Unresolved" 的细胞，按 lineage_top1_axis 进一步标 Lineage_Subtype：

  Lineage_Subtype = "Residual_T_like"           if top1_axis ∈ {Identity_T_cell}
                  = "Residual_B_like"           if top1_axis ∈ {Identity_B_cell, Identity_Plasma_cell}
                  = "Residual_NK_like"          if top1_axis ∈ {Identity_NK_cell}
                  = "Residual_Mono_like"        if top1_axis ∈ {Identity_Classical_Mono, Identity_NonClassical_Mono}
                  = "Residual_Neutrophil_like"  if top1_axis ∈ {Identity_Neutrophil_Mature, Identity_Neutrophil_Immature}
                  = "Residual_DC_APC_like"      if top1_axis ∈ {Identity_DC_cDC1, Identity_DC_cDC2, Identity_DC_pDC}
                  = "Residual_Granulocyte_like" if top1_axis ∈ {Identity_Eosinophil, Identity_Basophil}
                  = "Residual_Hema_NOS"         if 无任何 Identity_* > 0.05
```

#### 3.2.5.2 主报告呈现

主表 `Residual Unresolved WBC-like` 行下展开为 7 个子行（Residual_T_like / B_like / NK_like / Mono_like / Neutrophil_like / DC_APC_like / Granulocyte_like / Hema_NOS），每行带 strict / expanded 双计数。当该子类 count < 5 时折叠（同 §4.7 Eos/Baso 折叠规则）。

#### 3.2.5.3 用途

- **审计层**：`Residual_Mono_like` 中位高 → 提示 §3.1 `Identity_Classical_Mono` panel 不够灵敏，需补 mono-specific 基因；`Residual_Hema_NOS` 高 → 提示样本 QC 问题或基因集体系不完整
- **跨样本诊断**：如果某样本 `Residual_Neutrophil_like` 突然变高，可能反映该样本特殊的 immature granulocyte 状态（化疗后骨髓恢复期等），与 §4.5 §4.2 `BM_Suppression_Pattern` 互证
- **算法迭代靶向**：每次基因集 panel 升级前，先看 residual 子类分布，挑选最大的子类作为优化方向

### 3.3 非 WBC 显式排除（互补于 §3.2 安全网）

不进入 `Total WBC` 分母，但在报告 "Non-WBC compartments" 块单列：

| 类别 | 入门条件 | 治疗价值 |
|---|---|---|
| Erythroid contaminant | `Identity_Erythroid > 0.3` 且 `Identity_Hema_Imprint < 0.3` | 监控样本制片污染；某些骨髓抑制后残余有核红细胞信号 |
| Platelet / Megakaryocyte | `Identity_Platelet_MK > 0.3` 且 `nFeature_RNA < 500` | 评估血小板减少时大颗粒残留 |
| Epi-dominant (→ rare-cell) | `Identity_Epithelial > Identity_Hema_Imprint` 且 `Identity_Epithelial > 0.2` | **转送 rare-cell 模块**，与 v14c §3 候选宇宙对接，作为 CTC-WBC cluster 候选审计 |

## 4. 治疗价值通路 overlay（基因集驱动）

> 区别于 v14c：稀有细胞 overlay 服务于"判断恶性"（Tumor_Identity_Score 等）；WBC overlay 服务于"判断患者免疫状态对治疗的反应、副作用风险、免疫抑制程度"。所有 overlay 都是 UCell-scored gene sets + adaptive 阈值，与 v14c §3 子分计算口径一致。

### 4.1 已存在 overlay（v4 现状，保留）

Treg / Tex / Texstem / Tpex / CD8 Effector / CD4 Helper / CD4 Dysfunctional / PMN-MDSC / M-MDSC / TAM-like / Antigen-Presentation-Low / Inflammatory Myeloid / DLD-Activated Neutrophil-like / Checkpoint matrix (PD-1/CTLA-4/TIGIT/LAG-3/TIM-3 在 25 个 compartment 上的平均表达)。

### 4.2 新增治疗价值 overlay（与 v14c §3.7 Phase 2 `Activated_Lymphocyte_Score` 同源）

| Overlay axis | 适用谱系 | UCell 基因集 | 治疗意义 |
|---|---|---|---|
| `Activated_Lymphocyte_Score` | T + NK | GZMK, GZMB, GZMA, PRF1, IFNG, TNF, NKG7, GNLY, CD69, MKI67 | 免疫激活程度；免疫治疗后再激活潜能；CAR-T 后扩增评估（v14c §3.7 同名 Phase 2 score 复用基因集，保持口径一致）|
| `Type_I_IFN_Response_Score` | 所有谱系 | ISG15, IFI6, IFIT1, IFIT3, MX1, OAS1, RSAD2, IFI44L, USP18 | 免疫治疗（PD-1/PD-L1, IFN-α）应答指征；持续高位提示治疗应答或 IFN 介导自身免疫 AE |
| `CRS_Signature_Score` | Monocyte 池 | IL6, IL1B, TNF, S100A8, S100A9, CXCL8, NFKBIA, IFNG (overlay 借用) | 细胞因子释放综合征（CAR-T / 双抗治疗 AE 风险）；与 v4 `Inflammatory_Myeloid` 区别：CRS 要求 IL6 + 内源炎症 panel 同时阳性 |
| `Hyper_IFN_Alert_Score` | 所有谱系 | `Type_I_IFN_Response_Score` 极端高（> aMAD_upper × 1.5）+ Activated_Lymphocyte 同时高 | 免疫治疗 AE 风险（甲状腺炎 / 心肌炎 / 肺炎）预警 |
| `Cytotoxic_Effector_Score` | NK + CD8 | GZMB, PRF1, NKG7, GNLY, KLRD1, FCGR3A | 抗肿瘤监视能力的直接代理；用于评估免疫治疗目标轴可用性 |
| `Exhaustion_Reactivation_Index` | CD8 T（per-sample 标量）| Texstem_count / (Tex_count + 1) | 评价免疫治疗后再激活潜能（已有子计数复用，无需新基因集）|
| `BM_Suppression_Pattern` | per-sample 标量 | `Identity_Neutrophil_Immature` 池 / `Identity_Neutrophil_Mature` 池 ratio + 绝对计数代理（capture × input） | 化疗骨髓抑制状态；监控中性粒减少 + 未成熟比例上升的"左移"模式 |
| `HLA_Loss_Burden` | Mono + DC + B + Plasma | `1 - g_mean(HLA-A, HLA-B, HLA-C, HLA-DRA, HLA-DRB1)`；fraction of cells with score > adaptive upper | 抗原呈递缺陷；免疫治疗抗性风险 |
| `Cycling_Immune_like` | wbc_cells 内（per-cell overlay）| MKI67, TOP2A, MCM2, MCM5, PCNA, UBE2C, BIRC5 | 治疗后免疫重建、T 细胞克隆扩增、骨髓恢复期髓系增生（实证：RM260325-2 未定池有 2,988 个 MKI67+/TOP2A+ 细胞）|
| `Stress_Apoptotic_Score` | wbc_cells 内（per-cell overlay）| HSPA1A, HSPA1B, DNAJB1, FOS, JUN, JUNB, DDIT3, BAX, BCL2L11；high score 同时配合 Doublet_Score < dbl_thr 才入选 | 样本处理损伤 / 治疗应激 / 低质量细胞解读层；用于 audit 而非临床决策 |

> 所有 overlay 沿用 v14c §3 的范式：UCell（或 g_mean / g_max）→ `adaptive_upper` → fraction → 写入 metadata + audit + tracker。不动 `Final_Subtype`、不改谱系分配。

### 4.2.bis 双层中性粒 / 髓系激活 overlay（strict + candidate）

> 借鉴 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §9，回应 [RM2604142_pan_leuko_unresolved_wbc.md §4](./RM2604142_pan_leuko_unresolved_wbc.md) 的核心观察：RM260414-2 严格 DLD-激活中性粒只有 331 个，但未定池里还有 ~6,911 个细胞携带 DLD-激活兼容信号。v5 必须有一层把这些低置信激活细胞**显式承载**，而不是隐性沉到 unresolved 或假阳促升到 strict。

#### 4.2.bis.1 两个 overlay 的边界

| Overlay | 候选宇宙 | 入门门 | 用途 |
|---|---|---|---|
| `DLD_Activated_Neutrophil_like` (strict) | `Assigned_Lineage == "Neutrophil"` 且 `Lineage_Confidence ∈ {High, Intermediate}` | v4 现有 4 轴打分 ≥ 2/4 axes 超 aMAD（炎症 / 应激 / 脱颗粒 / 黏附）| 严格 DLD-chip 激活计数 |
| `Activated_Myeloid_Neutrophil_like_Candidate` (低置信 candidate) | `Assigned_Lineage ∈ {Neutrophil, Monocyte_Macrophage}` 且 `Lineage_Confidence == "Low"`<br>**外加** `Assigned_Lineage == "Residual_Unresolved"` 且 `Identity_Myeloid > Identity_Lymphoid` 且 `Identity_Hema_Imprint > floor` 的细胞 | 同一 4 轴打分逻辑，但阈值降至 ≥ 1/4 axes 超阈 | 承载 unresolved + low-conf 池里的 DLD-激活兼容信号，作为审计候选层 |

#### 4.2.bis.2 报告与解释规则

- **严格层** `DLD_Activated_Neutrophil_like`：可参与 longitudinal tracker，可生成纵向漂移图，措辞用 "DLD chip-induced activation in neutrophil-like compartment"。
- **候选层** `Activated_Myeloid_Neutrophil_like_Candidate`：**只进 audit CSV 不进主 PDF**，措辞强制使用 "consistent with DLD-activation-compatible signal" 或 "candidate"，**禁止**写成 "DLD-激活中性粒"、"肿瘤相关中性粒"、"克隆相关中性粒"、"PMN-MDSC"。
- **不参与 InferCNV reference / CTC / rare-cell 决策**：候选层只观察、不消费。

#### 4.2.bis.3 与 PMN-MDSC overlay 的关系

候选层与 PMN-MDSC overlay 在同一组细胞上可重叠。R/09 输出 `dld_candidate_pmn_mdsc_overlap` 计数字段，用于区分芯片诱导激活与真实免疫抑制程序的贡献——健康对照中的重叠率为芯片诱导基线，患者样本超出该基线才具有临床意义。

### 4.3 患者级 composite Tier（仿 v14c §3.4 综合分）

对每个样本（不是每个细胞）输出两个 Tier，写入 `clinical_metrics/<sid>_Immune_State_Summary.csv` 与纵向 tracker：

```text
Immune_Response_Tier (per-sample):
  composite = 0.30 * Activated_Lymphocyte_Frac
            + 0.20 * Cytotoxic_Effector_Frac
            + 0.20 * pmin(Type_I_IFN_Response_Frac, 0.30)   # 饱和到 30%，防止 IFN 风暴假阳
            - 0.30 * (PMN_MDSC_Frac + M_MDSC_Frac + TAM_Like_Frac)
            - 0.20 * AP_Low_Frac
  Tier = "Strong_Activation"     if composite > 0.40 AND CRS_Signature_Frac < 0.05
       = "Moderate_Activation"   if composite > 0.20
       = "Mixed"                 if -0.10 ≤ composite ≤ 0.20
       = "Suppression_Dominant"  if composite < -0.10

Treatment_Risk_Flags (per-sample, 各旗独立):
  CRS_alert:           CRS_Signature_Frac > 0.05  (CAR-T / 双抗 AE)
  Hyper_IFN_alert:     Type_I_IFN_Response_Frac > 0.50  (自身免疫 AE)
  BM_suppression_alert: Mono_Frac < 3% OR Neu_Mature_Frac < 30% OR Lymph_Frac < 10%
  HLA_loss_alert:      HLA_Loss_Burden_Frac > 0.30
  Eosinophilia_alert:  Eosinophil_Frac > 0.05  (免疫治疗 AE / 类过敏 / 寄生虫鉴别)
```

复用 v14c §3.4 的逻辑：composite 只用于排序与 Tier 标签，不直接驱动任何临床决策；alert flags 由阈值产出，但需要医生结合临床场景判读。

### 4.4 CBC 五分类对齐视图（治疗决策必备，strict / expanded 双口径）

借鉴 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §8 双口径思想：每个 CBC 类别同时输出 **strict**（仅 `Lineage_Assignment_Source == "Ref_Label"`）与 **expanded**（含 `GeneSet_Rescue`）两个数字，让审计员一眼看出"有多少结论依赖低置信救援"。

| CBC 类别 | v5 内部聚合（按 `Assigned_Lineage`） |
|---|---|
| Neutrophils | `Neutrophil` 池（含 mature + immature 子型）|
| Lymphocytes | `T_cell + B_cell + NK_cell + Plasma_cell` |
| Monocytes | `Monocyte_Macrophage` 池（含 Classical / Intermediate / NonClassical 子型）|
| Eosinophils | `Eosinophil` 池 |
| Basophils | `Basophil` 池 |
| (不进 CBC 分母) | `DC_APC`、`Residual_Unresolved`、`Non_WBC_Hema`、`Not_WBC` |

#### 4.4.1 双口径数字

对每个 CBC 类别 X 输出 4 个数字：

```text
CBC_X_strict_count    = #{cells | Assigned_Lineage ∈ X  AND  Lineage_Assignment_Source == "Ref_Label"}
CBC_X_expanded_count  = #{cells | Assigned_Lineage ∈ X}   # 含 Ref_Label + GeneSet_Rescue
CBC_X_strict_pct      = CBC_X_strict_count   / CBC_total_strict
CBC_X_expanded_pct    = CBC_X_expanded_count / CBC_total_expanded

其中：
  CBC_total_strict   = sum over X of CBC_X_strict_count
  CBC_total_expanded = sum over X of CBC_X_expanded_count
```

#### 4.4.2 比对临床 CBC 的口径选择

| 场景 | 推荐口径 | 理由 |
|---|---|---|
| 与临床血常规 CBC 五分类直接对比 | **expanded** | 救援回来的真实 WBC 应该计入，否则系统性低估 |
| 保守纵向比较（多时间点漂移）| **strict** | 救援逻辑可能随版本演化，strict 保证口径稳定 |
| 报告 PDF 默认显示 | expanded（粗体）+ strict（括号内灰字） | 让医生看主数字，同时看到证据强度 |

#### 4.4.3 覆盖率告警与 strict-expanded 差值告警

```text
residual_unresolved_fraction =
  #{cells | Assigned_Lineage == "Residual_Unresolved"} / Total_WBC_like

low_confidence_dependency_fraction =
  #{cells | Lineage_Assignment_Source == "GeneSet_Rescue" AND Lineage_Confidence == "Low"}
  / CBC_total_expanded

strict_to_expanded_gap (per CBC category) =
  CBC_X_expanded_pct - CBC_X_strict_pct

告警规则：
  residual_unresolved_fraction        ≥ 0.10  → 报告头 "覆盖率告警，CBC 比对仅供参考"
  residual_unresolved_fraction        ≥ 0.20  → 报告头 "T/B/NK/Mono/Neu 占比标为低覆盖"
  residual_unresolved_fraction        ≥ 0.40  → 报告头 "不应直接判断是否在正常范围"
  low_confidence_dependency_fraction  ≥ 0.30  → 报告头 "主要结论依赖 low-confidence 救援"
  strict_to_expanded_gap (Mono)       ≥ 0.15  → 单核救援负担显著，标记审计
```

其中 `Total_WBC_like = CBC_total_expanded + DC_APC_count + Residual_Unresolved_count`（不含 Non_WBC_Hema / Not_WBC）。

> 这些告警是 §4.6 解释守则的数值前提，必须与守则一起阅读。

### 4.5 癌症患者状态覆盖矩阵（设计覆盖率自检）

借鉴 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §7：pan-leuko 必须预期癌症患者会出现以下非健康背景，每个新 overlay 必须**至少服务一个情景**，否则不纳入。下表是设计覆盖率自检矩阵，用于回归与评审：

| 癌症患者治疗相关情景 | 表现 | v5 主要覆盖来源 |
|---|---|---|
| **化疗 / 放疗后淋巴细胞减少** | T/B/NK 绝对数低、CD4/CD8/Treg/Tex 比例不稳 | §4.4 strict 口径绝对计数代理 + §4.6 守则（T < 100 时 CD4/CD8 标低置信）|
| **G-CSF / 骨髓恢复期粒系左移** | 未成熟中性粒上升 + promyelocyte/myelocyte-like 程序激活；**不可**简单视为 PMN-MDSC 或污染 | §3.1 `Identity_Neutrophil_Immature` + §4.2 `BM_Suppression_Pattern`（Immature/Mature ratio） |
| **免疫治疗后 T/NK 激活与耗竭并存** | cytotoxic + IFN-response + checkpoint-high 同时存在 | §4.2 `Activated_Lymphocyte_Score` + `Cytotoxic_Effector_Score` + `Type_I_IFN_Response_Score` + 现有 Tex/Texstem |
| **感染 / 炎症或肿瘤负荷相关髓系激活** | CXCL8/IL1B/NFKBIA/TNFAIP3/S100A8/9/LCN2 升高；**需区分** DLD-chip 激活、感染、真实免疫抑制 | v4 `Inflammatory Myeloid` + `DLD-Activated Neutrophil-like` + §4.2 `CRS_Signature_Score`（IL6 入门是 CRS 与 chip 激活的区分点）|
| **糖皮质激素 / 重症状态** | 淋巴细胞抑制 + 单核 HLA-DR 下降 + 粒细胞比例升高 | §4.2 `HLA_Loss_Burden` + 现有 `Antigen-Presentation-Low` + §4.4 expanded CBC 五分类 |
| **抗原呈递下降（免疫治疗抵抗 / 麻痹）** | HLA-DRA / CD74 低表达 | §4.2 `HLA_Loss_Burden`（Mono + DC + B + Plasma）|
| **治疗相关贫血 / 血小板 / 红系背景** | HBA1/HBB+ 细胞或 PPBP+/PF4+ 颗粒残留 | §3.3 Non-WBC 显式排除（不污染 WBC 分母）|
| **CAR-T / 双抗 CRS 风险** | IL6 + IL1B + TNF + S100A8/9 + CXCL8 + NFKBIA 在 Mono 池同时阳性 | §4.2 `CRS_Signature_Score` + §4.3 `CRS_alert` |
| **免疫治疗 AE 预警**（自身免疫 / 嗜酸性肺炎 / 心肌炎）| IFN signaling 持续高位 + Activated_Lymphocyte 同时高；嗜酸性粒细胞 > 5% | §4.2 `Hyper_IFN_Alert_Score` + §4.3 `Hyper_IFN_alert` + §3.1 `Identity_Eosinophil` + §4.3 `Eosinophilia_alert` |
| **CAR-T 后 B 细胞耗竭与浆细胞重建** | B 细胞数极低、Plasma 细胞独立检出 | §3.1 `Identity_Plasma_cell`（Plasma 是独立 CBC Lymphocyte 子项）|

> Phase 1 audit 必须报告每个情景在 6 样本 benchmark + 39 个 RM 样本上的发生频率与对应 overlay 的响应分布，作为校准依据。

### 4.6 解释守则（硬护栏，防过度解读）

借鉴 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §11：临床报告必须有 "什么时候要闭嘴" 的硬规则。下面是 v5 必须实施的解释守则，由 R/09 或 R/08 在生成报告时强制检查：

| 触发条件 | 报告侧动作 |
|---|---|
| `residual_unresolved_fraction > 0.20` | T/B/NK/Mono/Neu 占比加上 "(低覆盖)" 后缀，灰色显示 |
| `residual_unresolved_fraction > 0.40` | **禁止**直接判断 "该患者某亚群处于正常范围"；只能报告 "已解释部分占比"，并在 PDF 头部红字提示 |
| `low_confidence_dependency_fraction > 0.30` | 报告头加："主要结论依赖 low-confidence 基因集救援，需结合临床" |
| `T_cell_count_strict < 100` | CD4/CD8、Treg/Tex/Texstem、CD4 Helper/Dysfunctional 等子项加 "(低置信)" 后缀 |
| `B_cell_count_strict < 50` | Plasma cell 子项加 "(低置信)" 后缀 |
| Mono 池非空但 Classical+Intermediate+NonClassical 都为 0 | 单核亚型行显示 "subtype coverage failure"，不输出比例 |
| `Immune_Response_Tier` 在 `residual_unresolved_fraction > 0.30` 时 | **抑制输出**，写 "Immune_Response_Tier 不可评估（覆盖率不足）" |
| `CRS_alert` 与 `BM_suppression_alert` 同时为真 | 降级为 `Ambiguous_Inflammation_BM_Co_Alert`，提示需鉴别 sepsis / 化疗后 / CRS |
| `Eosinophilia_alert` 与 `Hyper_IFN_alert` 同时为真 | 触发 `ICI_AE_High_Concern_Flag`，建议医生关注嗜酸性肺炎 / 心肌炎 |
| 功能 overlay（IFN_high、CXCL8_high 等）在缺少谱系归属的细胞上 | **不输出**该 overlay 的计数，只在 audit 中保留 |
| `NK_cell_count_strict < 50` | NK 占比、NK_Cytotoxic_Effector 标 "(低置信)" 后缀（**§2.4 实证 1/39 罕见但需护栏**）|
| `Neutrophil_count_strict < 200` | PMN-MDSC / DLD-Activated / Mature vs Immature 比例标 "(低置信)" 后缀（**§2.4 实证 17/39 常见，必须护栏**）|
| `mono_subtype_coverage_failure == TRUE`（Mono ≥ 100 但 Classical + Intermediate + NonClassical = 0）| 单核亚型行强制显示 "subtype coverage failure"，不输出比例；纵向 tracker 跳过该样本的 Classical_Mono 漂移分析（**§2.4 实证 19/39 当前失败，Phase 2 必须降到 ≤ 5/39**）|
| `metrics_denominator_invariant_pass == FALSE`（sum of main rows ≠ Total WBC）| **拒绝输出报告**，标 "metrics integrity failed"，强制人工排查（这是数据完整性硬底线）|
| `duplicate_pan_leuko_metrics_flag == TRUE`（同样本目录下有多份 Pan_Leuko_Metrics_R.csv）| 报告头红字 "样本目录存在多份 metrics CSV（可能含历史版本）"，列出文件名让用户选用（**实证 RM260414-2-paired 有 2 个 CSV：0% vs 53% 极差**）|

> 守则的设计原则：**功能 overlay 不能单独替代谱系结论**（§0 原则 7 的运营化）；**低置信扩展数字必须有显式标记**，不能伪装成确定性临床分类。

### 4.7 主报告呈现层 — 8 主行 + 多子行结构

借鉴 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) §3 / §4 的主分类克制原则。底层 13 个 UCell Identity axes 不变（§3.1），但主报告 PDF 的 Population 表只展示 8 个**主行（main row）**，复杂度通过**子行（sub-row, 缩进显示）**与 **overlay 行**呈现，避免医生面对长达 30+ 行的扁平表：

```
Population (8 main rows + sub-rows + overlay rows)
================================================
Total WBC (expanded)                                ← 主分母
Total WBC (strict)                                  ← 双口径对照
─────────────────────────────────────────────────
T Cells [main]                                      ← CBC: Lymphocytes
  ├ CD4+ T (sub) — Helper-like / Dysfunctional [overlay]
  ├ CD8+ T (sub) — Tex / Texstem / Cytotoxic_Effector [overlay]
  ├ Other T (DN/γδ) (sub)
  └ Treg (sub) — Activated / Resting (sub-sub)
B Cells [main]                                      ← CBC: Lymphocytes
  └ Plasma Cell (sub)                               ← 计入 Lymphocytes，但单列显示
NK Cells [main]                                     ← CBC: Lymphocytes
Monocytes & Macrophages [main]                      ← CBC: Monocytes
  ├ Classical (sub) / Intermediate (sub) / Non-classical (sub)
  └ overlays: TAM-like / M-MDSC / AP-Low / Inflammatory / CRS_Signature / HLA_Loss
Neutrophils [main]                                  ← CBC: Neutrophils
  ├ Mature Neutrophil (sub)
  ├ Immature Neutrophil-like (sub)
  └ overlays: PMN-MDSC / DLD-Activated (strict) / Activated_Myeloid_Neutrophil_Candidate (Low-conf)
Eosinophils [main]                                  ← CBC: Eosinophils（≥ floor 时显示）
Basophils [main]                                    ← CBC: Basophils（≥ floor 时显示）
─────────────────────────────────────────────────
DC / APC-like [main, 不进 CBC 分母]                  ← cDC1/cDC2/pDC 三子型合并为一主行
  └ subtype audit columns: cDC1_count / cDC2_count / pDC_count（只在 audit 字段, 主表不显示）
Residual Unresolved WBC-like [main, 不进 CBC 分母]   ← argmax 失败的残余
─────────────────────────────────────────────────
Non-WBC compartments [块, 完全不进任何 WBC 分母]
  ├ Erythroid contaminant
  ├ Platelet / Megakaryocyte
  └ Epi-dominant (→ Send_To_Rare_Cell_Audit = TRUE)
```

#### 4.7.1 关键设计决策

- **DC 子型合并**：v4 现行已是单一 "Dendritic Cells (DC)" 主行。v5 保持这一克制，cDC1 / cDC2 / pDC 子型只在 `Lineage_Subtype` audit 字段输出，不进主表。**§2.4.4 实证强化**：cDC2 panel（CD1C / CLEC10A）在 mono 中假阳性严重（中位 1,951、最高 11,541），单独拆 cDC1/cDC2/pDC 主行会让 DC 总数虚高 10 倍以上。Phase 1 audit 阶段在 6 样本 benchmark + 39 个 RM 样本上观察 cDC2 假阳率，若 Phase 2 上线时 cDC2 中位仍 > 真实合理值，**则连 `Lineage_Subtype.cDC2` audit 字段都要标 "experimental"，下游分析不消费**。
- **Eos / Baso 行的显示门控**：当 strict_count + expanded_count < 5 时主表行折叠为 "Eosinophils: < 5 (低于检测下限)"，避免噪声计数被解读为临床信号。
- **Plasma 作为 B 池子行**：报告 PDF 在 B 行下缩进显示 Plasma，但 CBC 五分类视图中 Plasma 计入 Lymphocytes 总数（§4.4）。
- **Overlay 行用 `overlay:` 前缀或缩进+灰色**：与 main row / sub-row 视觉区分，强调"这是叠加描述，不是独立细胞类型"（§0 原则 7 的视觉落地）。
- **每行右侧固定 4 列**：`Count_strict` / `Count_expanded` / `Fraction_of_WBC_expanded` / `Fraction_in_Lineage`；多余字段（`Lineage_Confidence_breakdown` / `Assignment_Source_breakdown` 等）下沉到样本 CSV，不挤主 PDF。

## 5. 与 rare-cell 模块的边界协议

| 维度 | WBC 模块 (v5) | rare-cell 模块 (v14c) |
|---|---|---|
| 候选宇宙 | 全部 cells | CNV_Evidence_Class ∈ {Confident, Supported, BAF_Only, Expression_Only} (v14c §3.2) |
| 主输出 | 谱系（13 类）+ 治疗通路 overlay + CBC 对齐 + Immune_Response_Tier + Treatment_Risk_Flags | Final_Subtype + Cell_Level_Malignancy_Score + Malignancy_Evidence_Tier |
| 共享底座 | UCell-scored Identity_*、pooled_wbc_ref、adaptive_upper、Tier 标签范式 | 同左 |
| **不做**  | 不打 malignant 标签；不计 CNV/Tumor 子分 | 不计 CBC 五分类；不计 Treg/Tex/MDSC overlay；不写 Immune_Response_Tier |
| 跨界路由 | Epi-dominant (`Identity_Epithelial > Identity_Hema_Imprint`) → 写 `Send_To_Rare_Cell = TRUE` 标记，交由 rare-cell 模块在候选宇宙中评估 | High-tier malignant 候选细胞若处于 unresolved 池 → 经 `unresolved_high_malignancy_score_total` audit 字段反映，WBC 模块不二次分类 |

## 6. 分期实施

仿 v14c Phase 1 → Phase 2 → Phase 3 的渐进推进策略。**Phase 顺序按风险-临床价值排序**：先低风险高临床价值（治疗 dashboard），最后才是高风险的上游 reference 同步。

| Phase | 范围 | 风险 | 验收 |
|---|---|---|---|
| **Phase 1 — Audit only** | [R/02_lineage_scoring.R](../../../../R/02_lineage_scoring.R) 增加 §3.1 所有新 Identity axes（UCell）；[R/09_pan_leuko.R](../../../../R/09_pan_leuko.R) 增加 §4.2 / §4.2.bis 新 overlay 计算并写入 metadata；只 audit，**不改 `PanLeuko_Class`，不改报告显示**；输出新增 audit 字段进入 `_strategy_change_audit.jsonl` 与 benchmark | 极低 — 仅新增 metadata 列，不影响下游任何分类 | benchmark 6 样本 + Healthy control (Xingeyuan HD) 上新 axes 分布合理（HD 上 Activated_Lymphocyte/CRS/Hyper_IFN 均接近 0）|
| **Phase 2 — 替换 R/09 分类** | [R/09_pan_leuko.R](../../../../R/09_pan_leuko.R) 把谱系分配改为 §3.2 argmax + Tier；写入 §3.2.2 三层字段（含 `Lineage_Subtype`）；新增 Eos / Baso main lineage + Plasma 作 B 子型；显式排除红系 / 血小板 / Epi；增加 §4.4 CBC 五分类视图与覆盖率告警；启用 §4.2.bis 候选层 overlay。**不动 [R/03_fetch_references.R](../../../../R/03_fetch_references.R)，InferCNV reference 池保持原状** | 低 — 不影响 InferCNV reference 与 rare-cell 计数；只改 R/09 输出 | 39 个 RM 样本 `Unresolved_Hema_NOS / Total_WBC_like` 中位数 ≤ 10%；CD14-dropout 单核救援 ≥ §2.2 列出的 60% |
| **Phase 3 — 治疗价值 dashboard 落地** | [R/08_clinical_report.R](../../../../R/08_clinical_report.R) 或 [R/09_pan_leuko.R](../../../../R/09_pan_leuko.R) 计算 §4.3 Immune_Response_Tier 与 Treatment_Risk_Flags；写入 `clinical_metrics/<sid>_Immune_State_Summary.csv` 与纵向 tracker；患者级 PDF 报告加一页 Immune State Summary；先 audit-only 灰度，再进 PDF | 低 — 全部基于 Phase 1-2 产物；不动任何分类或上游 | 现有 HD + 患者样本无报错；HD 不触发任何 alert；纵向 tracker 出现合理的 Tier 漂移；spike-in 样本能触发至少一项 alert |
| **Phase 4 — 上游 R/03 同步**（最高风险，最后）| [R/03_fetch_references.R](../../../../R/03_fetch_references.R) 用同一套 UCell argmax 选择 InferCNV reference cells；可能需要调高 `infercnv_baseline.max_cells_per_type`（v4 默认 300，建议 benchmark 300/500/1000 三档）；**需要重建 [pooled_wbc_ref](../../../rare_cell_strategy_v15.md)**（v14c §12.5 已文档化）| 中-高 — 影响 InferCNV 参照池与可能的稀有细胞判定 | benchmark 6 样本无新假阳性；稀有细胞计数变化 ≤ 5%；DLD chip control 不出现新 Eos/Baso 假阳性；pooled_wbc_ref 重建后 InferCNV / Numbat 输出与历史漂移 ≤ 5% |

> **顺序理由**：Phase 1-3 可在 1-2 周内连续落地，已能完全满足用户诉求（CBC 五分类对齐 + 治疗 dashboard）。Phase 4 是上下游标签一致性收尾，但它会改 InferCNV reference 与 rare-cell 下游，**必须独立 benchmark**，不应作为 Phase 2/3 的前置条件。把 Phase 4 放最后，让临床价值的兑现不被高风险变更阻塞。

### 6.5 样本级 audit 字段命名清单（benchmark 与 longitudinal tracker 接入用）

每个样本写入 `_strategy_change_audit.jsonl` 的 `pan_leuko_v5` 阶段，并视情况进入 [benchmark_summarize.py](../../../../scripts/benchmark_summarize.py) 的 `_TRACKED_FIELDS` 与 [configs/benchmark_panel.yaml](../../../../configs/benchmark_panel.yaml) 的 warn bounds：

**A. 候选宇宙与分母（§3.0 / §4.4）**

```text
total_analyzed_cells                  # 全 Seurat 细胞数
strict_ref_wbc_total                  # PanLeuko_Class ∈ Ref_* 的细胞数
expanded_wbc_like_total               # strict + GeneSet_Rescue 后的 WBC-like 总数
cbc_like_total_strict                 # CBC 五分类聚合（strict 口径）
cbc_like_total_expanded               # CBC 五分类聚合（expanded 口径）
total_wbc_like                        # cbc_like_total_expanded + dc_apc_total + residual_unresolved_total
residual_unresolved_total
residual_unresolved_fraction          # residual / total_wbc_like
```

**B. CBC 五分类 strict / expanded 双口径（§4.4）**

```text
cbc_neutrophils_strict_count / _expanded_count / _strict_pct / _expanded_pct
cbc_lymphocytes_strict_count / _expanded_count / _strict_pct / _expanded_pct
cbc_monocytes_strict_count   / _expanded_count / _strict_pct / _expanded_pct
cbc_eosinophils_strict_count / _expanded_count / _strict_pct / _expanded_pct
cbc_basophils_strict_count   / _expanded_count / _strict_pct / _expanded_pct
strict_to_expanded_gap_mono           # expanded_pct - strict_pct (Mono 类)
strict_to_expanded_gap_neutrophils    # 同上
strict_to_expanded_gap_lymphocytes    # 同上
cbc_like_coverage_warning             # 0/1/2/3 四档（与 §4.4.3 告警阈值对应）
```

**C. Lineage_Confidence 与 Assignment_Source 分布（§3.2.2）**

```text
lineage_high_confidence_total
lineage_intermediate_confidence_total
lineage_low_confidence_total
lineage_not_evaluable_total
lineage_assignment_source_ref_label_total
lineage_assignment_source_geneset_rescue_total
lineage_assignment_source_nonwbc_hema_total
lineage_assignment_source_excluded_pre_gate_total
low_confidence_dependency_fraction    # geneset_rescue Low / cbc_like_total_expanded
```

**D. 主谱系与子型分布（§3.2.3）**

```text
lineage_t_cell_total          # 含 expanded
lineage_b_cell_total          # 含 Plasma 子型计数 lineage_subtype_plasma_total
lineage_nk_cell_total
lineage_monocyte_macrophage_total
lineage_neutrophil_total
lineage_eosinophil_total
lineage_basophil_total
lineage_dc_apc_total
lineage_residual_unresolved_total
lineage_subtype_cd4_total / cd8_total / treg_total / other_t_total
lineage_subtype_plasma_total
lineage_subtype_classical_mono_total / intermediate_mono_total / nonclassical_mono_total
lineage_subtype_cdc1_total / cdc2_total / pdc_total
lineage_subtype_mature_neu_total / immature_neu_total
```

**E. 非 WBC 排除（§3.3）**

```text
erythroid_contaminant_total
platelet_mk_contaminant_total
epi_dominant_send_to_rare_cell_total
non_wbc_total
```

**F. 功能 overlay（§4.1 / §4.2 / §4.2.bis）**

```text
treg_total / treg_activated / treg_resting
tex_total / texstem_total / cd8_effector_total
cd4_helper_total / cd4_dysfunctional_total
pmn_mdsc_total / m_mdsc_total / tam_like_total
ap_low_total / inflammatory_myeloid_total
dld_activated_neutrophil_like_strict_total
activated_myeloid_neutrophil_candidate_total              # §4.2.bis 新增候选层
dld_candidate_pmn_mdsc_overlap_total                      # §4.2.bis.3
activated_lymphocyte_score_fraction
type_i_ifn_response_score_fraction
crs_signature_score_fraction
hyper_ifn_alert_score_fraction
cytotoxic_effector_score_fraction
hla_loss_burden_fraction
cycling_immune_like_fraction                              # §4.2 新增
stress_apoptotic_score_fraction                           # §4.2 新增
exhaustion_reactivation_index                             # 标量
bm_suppression_pattern_immature_mature_ratio              # 标量
```

**G. 患者级 Tier 与 Treatment Risk Flags（§4.3）**

```text
immune_response_composite                # 连续值
immune_response_tier                     # Strong_Activation / Moderate_Activation / Mixed / Suppression_Dominant / Not_Evaluable
crs_alert                                # bool
hyper_ifn_alert                          # bool
bm_suppression_alert                     # bool
hla_loss_alert                           # bool
eosinophilia_alert                       # bool
ici_ae_high_concern_flag                 # §4.6 守则触发（Eosinophilia + Hyper_IFN 同真）
ambiguous_inflammation_bm_co_alert       # §4.6 守则触发（CRS + BM 同真）
```

**H. 解释守则触发计数（§4.6）**

```text
guard_residual_above_20_triggered        # bool
guard_residual_above_40_triggered        # bool
guard_lowconf_dependency_above_30_triggered
guard_t_cell_below_100_triggered
guard_b_cell_below_50_triggered
guard_nk_cell_below_50_triggered                 # 新增（§4.6 扩展）
guard_neu_below_200_triggered                    # 新增（§4.6 扩展）
guard_mono_subtype_coverage_failed
guard_immune_response_tier_suppressed    # bool（residual > 30% 时 Tier 抑制）
```

**I. Operational / data integrity 字段（§4.6 防御层 + §3.2.5 residual 分解）**

```text
mono_subtype_coverage_failure                    # bool: Mono>=100 但 Cla+Int+Non=0; 全队列硬验收指标
mono_subtype_coverage_failure_rate               # per-cohort: failed_samples / total_samples
dc_to_mono_ratio                                 # 连续: DC_count / Mono_count；告警阈值 > 0.3（实证 34/39 触发）
metrics_denominator_invariant_pass               # bool: sum(main_rows) == Total WBC ± 1
metrics_denominator_residual                     # 连续: |sum - total|，0 即完美自洽
duplicate_pan_leuko_metrics_flag                 # bool: 该样本目录下 *_Pan_Leuko_Metrics_R.csv 数量 > 1
duplicate_pan_leuko_csv_paths                    # 列表: 所有重复 CSV 的相对路径
residual_t_like_total                            # §3.2.5 子类计数
residual_b_like_total
residual_nk_like_total
residual_mono_like_total
residual_neutrophil_like_total
residual_dc_apc_like_total
residual_granulocyte_like_total
residual_hema_nos_total
hd_cohort_geneset_rescue_fraction                # 仅在 HD samples 上计算；> 15% 触发 "rescue specificity 警告"
```

> 字段命名约定：`*_total` = 整数计数；`*_fraction` 或 `*_pct` = `[0, 1]` 或 `[0, 100]` 百分比；`*_alert` / `*_triggered` = bool；`*_score` 或 `*_composite` = 连续浮点。所有字段需在 Phase 1 上线时同步写入 `_strategy_change_audit.jsonl`，benchmark warn bounds 在 Phase 1 首轮观测后按健康对照分布设定。

## 7. 验证清单

### 7.1 谱系覆盖率（核心指标）

1. **未定残余目标**：Phase 2 后 39 个 RM 样本 `residual_unresolved_fraction` 中位数 ≤ 10%，最大 ≤ 20%（与 §4.4.3 告警阈值一致）。
2. **CD14 救援具体量**：Phase 2 后 mono 池的 `expanded_count - strict_count` 在 §2.2 列出的 4 个样本上达到预估救援量的 ≥ 60%（RM260414-2 ≥ 3,500 救援；RM260325-2 ≥ 3,000）。
3. **strict-to-expanded 差值合理性**：HD 样本任一 CBC 类别 `strict_to_expanded_gap` ≤ 5%（救援不应大幅改变健康对照分布）；RM 样本 Mono 类别 `strict_to_expanded_gap` 可达 10-40%（符合 §2.2 实证）。

### 7.2 CBC 五分类临床合理性

4. **HD CBC 三分类合理性**：Healthy control（Xingeyuan HD）expanded 口径满足 Lymph 20-40%、Mono 5-10%、Neu 40-70%；Eos < 5%、Baso < 1%（CBC 正常区间）。
5. **DLD chip control 特异性**：Eos / Baso strict_count < 1% of WBC；`Activated_Lymphocyte_Frac < 0.10`、`CRS_Signature_Frac < 0.02`、`Hyper_IFN_alert == FALSE`。

### 7.3 审计字段一致性

6. **Lineage_Assignment_Source 分布**：HD 样本的 `GeneSet_Rescue` 占比应远低于 RM 样本（HD 应 < 15%，RM 中位数预期 30-50%）。这是上游 R/03 单基因门 dropout 损失的直接指标。
7. **Lineage_Confidence 分布**：报告应输出每个 CBC 类别下 High / Intermediate / Low 三档占比；HD 应 High > 80%，RM 高未定样本 High 可能 < 50%。

### 7.4 守则触发合理性

8. **解释守则触发率**：§4.6 列出的硬护栏在 39 个 RM 样本上的触发次数有汇总报告；任一告警在 HD 上触发 → 视为回归。
9. **`Immune_Response_Tier` 抑制率**：在 `residual_unresolved_fraction > 0.30` 的样本上 Tier 必须显示为 "不可评估"，不输出数值。

### 7.5 上下游边界

10. **Phase 2 不动 InferCNV**：`processed/<sid>_infercnv_metadata.csv` 的 `Class` 列在 Phase 1→2 切换后逐行一致（diff 为空，仅 `PanLeuko_Class` 改变）。
11. **rare-cell 边界**：Phase 2 后 `Send_To_Rare_Cell_Audit` 转送量在 39 个样本上有报告；rare-cell 模块的 `unresolved_high_malignancy_score_total` 不应因 WBC 边界变化而上升。
12. **TAM / M-MDSC / PMN-MDSC overlay 漂移**：Phase 2 前后 PMN_MDSC / pmn_cells 比值变化 ≤ 5%；TAM_Like / mono_cells 比值的变化应反映上游纯度提升后的真实下降（向下调整不算回归）。

### 7.6 治疗价值情景覆盖（§4.5 矩阵驱动）

13. **每个情景至少 1 个样本**：Phase 1 audit 报告应在 6 样本 benchmark + 39 个 RM 样本上，按 §4.5 表格列出每个情景的触发样本与触发 overlay。无法触发的情景应在 §8 列为"待补样本"。
14. **Phase 4 临床合理性**：spike-in 阳性样本应出现 `Suppression_Dominant` Tier 或至少一项 Treatment_Risk_Flag；HD 不应出现任一 Tier 警示。

### 7.7 Phase 2 硬验收指标（**实证驱动，§2.4 数据校准**）

下列 4 条是 Phase 2 上线的**硬验收门**，任一未达成 → Phase 2 不能进入临床报告：

15. **Mono 子型分型失败率**：`mono_subtype_coverage_failure_rate` 从 v4 的 **19/39 (49%)** 必须降到 **≤ 5/39 (≤ 12.8%)**。验收方法：39 个 RM 样本上跑 Phase 2，统计 Mono ≥ 100 但 Classical+Intermediate+NonClassical = 0 的样本数。
16. **HD rescue specificity**：HD 队列（22 个样本）的 `geneset_rescue_fraction` < 15%。即 HD 上不应有大量细胞通过 GeneSet_Rescue 路径被"扩增"——HD 应主要走 `Ref_Label` strict path。若 HD GeneSet_Rescue 占比 > 15%，意味着 v5 软门过于宽松，需收紧 strict-ref 低尾锚定的 quantile（从 0.10 提升到 0.15-0.20）。
17. **Denominator invariant 强制 100% 通过**：所有样本的 `metrics_denominator_invariant_pass == TRUE`。即 sum(main rows) == Total WBC ± 1。当前 v4 实证 39/39 通过，**v5 不能让这个不变量被破坏**——这是数据完整性硬底线。
18. **Duplicate CSV 处理策略**：Phase 2 上线时同时引入 `duplicate_pan_leuko_metrics_flag` 检测，对存量目录（如 RM260414-2-paired 现存 2 个 CSV，0% vs 53%）**强制人工归档历史版本**，使 Phase 2 后每个样本目录最多 1 个 active Pan_Leuko_Metrics CSV。
19. **DC/Mono 比例回到合理范围**：`dc_to_mono_ratio` 中位从 v4 的 **0.38** 降到 **≤ 0.15**（DC 生理上应占 mono 池 5-15%）。若 Phase 2 后仍 > 0.20，则 §3.1 cDC2 panel 需要进一步收紧（要求 CD1C+ AND IRF4+ AND no CD14，或彻底放弃 cDC2 子类只保留 cDC1/pDC）。
20. **Residual 分解可解释性**：`residual_hema_nos_total / residual_total` < 30% 的样本数 ≥ 30/39。即大多数样本的 residual 应能被分解为可识别的 axis-dominant 子类（T_like/Mono_like/...）而非完全无谱系信号的 Hema_NOS。Hema_NOS 高 → 提示样本 QC 问题或基因集体系不完整。

## 8. 待解决问题

1. **基因集冲突**：`IL3RA` 同时在 pDC 与 Basophil panel 中，`FCGR3A` 同时在 NK 与 NonClassical_Mono 中。Phase 1 benchmark 必须监控 pDC / Basophil 与 NK / NonClassical_Mono 的边界细胞分布，必要时在 §3.1 加 panel-specific 偏置基因（如 pDC 加入 TCF4 排除 Basophil 高分）。
2. **UCell 基因集大小**：v4 现有 `Identity_*` axes 的基因数（5-15 个）下 UCell 稳健。新加的 13 个谱系 axes 应遵循同样区间；过小（< 4 基因）易受 dropout 影响，过大（> 20）易掺入 off-target 信号。
3. **`Activated_Lymphocyte_Score` 与 v14c §3.7 Phase 2 同名条目的关系**：v14c 计划把该 score 加入恶性证据栈 anti-evidence 通道。本提案在 WBC 侧也使用同一基因集；R/02 应一次性写入两个模块共享，避免重复计算。
4. **Immune_Response_Tier 阈值的临床校准**：composite 0.40 / 0.20 / -0.10 是合理直觉初值，但需要在已知治疗应答 vs 无应答的患者纵向数据上校准。Phase 4 上线前需配 ≥3 个已知应答 / 无应答样本对作 sanity check。
5. **CRS / Hyper_IFN flag 的临床覆盖**：CAR-T / 双抗治疗样本目前队列内可能缺失，无法验证 CRS_alert 在真阳性条件下行为；建议 Phase 4 上线为"灰度只读 audit"，由医生反馈调整阈值。
6. **与 v4 §"Classical Monocyte = 0" 的关系**：**已从"待解决问题"升级为 §7.7 #15 Phase 2 硬验收指标**。实证 §2.4.2.bis 显示当前 19/39 样本（49%）出现 Mono 子型分型失败（HD 与 PT 各占约半），证实这是分类算法层面的失败而非样本病理状态。Phase 2 验收必须把失败率降到 ≤ 5/39（≤ 12.8%）。修复路径：(a) UCell-scored `Identity_Classical_Mono` 在 panel 内秩归一替换 `adaptive_upper`；(b) Neutrophil-first 优先级（§3.2.4）把 FCGR3B-dropout neu 从 Mono 池剥离；(c) 若 (a)+(b) 仍不达标，回退到 ratio-based 方案（S100A8 / HLA-DRA 或 mean(MPO,ELANE) / mean(FCN1,CTSS)）。
7. **跨样本汇聚 WBC 参照系的复用**：v14c §12 的 pooled_wbc_ref 是基于 v4 `Class` 标签构建的。Phase 4 改 R/03 后需要重建 pooled ref 以保持标签一致——这是 Phase 4 的额外验收项（已在 v14c §12.5 文档化）。
8. **v4 Mono 标签的根本性过收（§2.4.1 实证）**：39 个 RM 样本 Mono % 中位 66.3%、零样本在 CBC 正常区间。v5 §3.2.4 Neutrophil-first 优先级规则是核心修复路径，但必须在 Phase 1 audit 阶段验证以下三件事：(a) Tier-1 中性粒特异基因（FCGR3B/CSF3R/CXCR2/S100A12/CEACAM3）在 HD vs RM 上的阳性率差异；(b) 颗粒程序 sum ≥ 2 规则在 immature mono 与 immature neu 边界细胞的分类一致性；(c) Phase 2 后 Mono % 中位是否能从 66% 降到 5-20% 区间。如不能达成，需要进一步引入 ratio-based 判别（如 `mean(MPO,ELANE) / mean(FCN1,CTSS) > thr` 作为 Neu vs Mono 直接切分）。
9. **DC 子型 cDC2 的真实存在性**：§2.4.4 实证 cDC2 (CD1C+ OR CLEC10A+) 中位 1,951、最高 11,541，远超合理生理量。Phase 1 audit 上线时必须报告：(a) cDC2 与 Classical_Mono 的边界细胞重合率；(b) 是否存在更严苛的 cDC2 panel（如要求 CD1C+ AND IRF4+ AND no CD14）能把数量降到合理量级。Phase 2 上线前若 cDC2 仍虚高，则 `Lineage_Subtype.cDC2` 字段标 "experimental" 并下游分析不消费。
10. **Eosinophil panel Tier 1 收紧的代价**：§3.1 要求 IL5RA / SIGLEC8 ≥ 1。IL5RA 表达较低，可能让真实 Eosinophil 召回下降。Phase 1 audit 必须报告 Tier 1 收紧前后 Eos 计数差值；若真实 Eos 召回 < 30%，考虑增加 Tier 1 备选基因（如 EPX 作为 eosinophil peroxidase 特异标志）。

## 9. 与 v4 既有文档的关系

- 本提案**不替换** v4，待评审通过后再决定是否升级为 v5 主文档。
- 与 v4 的兼容性：v4 §第二阶段 Tier 2/3/4 功能层（T 细胞功能、免疫抑制生态、checkpoint）、§第三阶段 三种统计口径、纵向 tracker schema **完全保留**；本提案只动 §第一层（免疫组成）的分类边界、§第三层的部分 overlay 扩展（§4.2 新增）与新增 §第五层（治疗价值 Tier，§4.3）。
- 与并行提案 [pan_leuko_unresolved_wbc_reduction_plan_20260513.md](./pan_leuko_unresolved_wbc_reduction_plan_20260513.md) 的关系：**已在本次修订中互鉴合并**。本提案的 §0 原则 7/8、§3.2 双字段（`Lineage_Assignment_Source` + `Lineage_Confidence`）、§3.2 strict-ref 低尾锚定阈值、§4.4 strict/expanded 双口径、§4.5 癌症患者状态覆盖矩阵、§4.6 解释守则、§4.7 8 主行报告结构均来自并行提案的核心思想。本提案在此基础上保留了 v14c 风格的 Phase 化推进、CBC 五分类对齐、Patient Tier 与 Treatment Risk Flags、rare-cell 边界协议、实证根因数据。两份提案现可视为"同一架构的不同详细度切面"：本提案是完整 v5 主提案，并行提案是更早期、更克制的策略草案，仍可作为审计字段命名约定的参考。
- 与 [docs/rare_cell_strategy_v15.md](../../../rare_cell_strategy_v15.md) 的关系：方法论完全继承（基因集 + UCell + Tier + Phase）；边界互补（§5）；共享底座（UCell axes + pooled_wbc_ref + adaptive_upper），不重复造轮子。
