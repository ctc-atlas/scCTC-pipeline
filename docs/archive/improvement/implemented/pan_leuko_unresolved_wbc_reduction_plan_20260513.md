# Pan-Leuko Unresolved WBC Reduction Plan

**日期：** 2026-05-13
**状态：** improvement proposal / not yet implemented / revised after comparing v5 overhaul proposal
**范围：** `R/02_lineage_scoring.R`, `R/09_pan_leuko.R`, `docs/pan_leuko_strategy_v5.md`, pan-leuko metrics, audit fields
**触发问题：** RM 样本中 `Unresolved WBC-like` 过高，影响白细胞亚群正常范围判断
**设计来源：** 复用 `docs/rare_cell_strategy_v15.md` 的核心思想：dropout 和背景污染是默认条件，分类应依赖多基因集、多证据族、反证据和置信分层，而不是单基因或单一 reference label。本文已吸收 `docs/archive/improvement/implemented/pan_leuko_v5_full_classification_overhaul.md` 中更完整的 UCell identity axes、CBC 五分类视图、治疗风险 flags 和 Phase 化实施思路，但保留"报告主分类少、细分证据丰富"的呈现原则。

## 1. 背景

2026-05 RM 批量复核显示，当前 R/09 虽已把 `Unresolved WBC-like` 纳入 `Total WBC`，避免了早期 pan-leuko denominator 被低估的问题，但仍有大量 WBC-like 细胞没有进入可解释亚群。

在 39 个有 pan-leuko 输出的 RM 样本中：

- 33 个样本的 `Unresolved WBC-like / Total WBC` 超过 20%
- 7 个样本超过 40%
- 最高样本包括 `RM260325-2`、`RM260414-2` / `RM260414-2-paired`、`RM260402-2`、`RM260421-1`

这说明问题已经从"是否计入 WBC"转变为"是否能解释到合理白细胞大类"。如果半数 WBC-like 细胞停留在 unresolved，pan-leuko report 就不能稳健判断患者各白细胞亚群是否处于正常范围。

更重要的是，pan-leuko report 对癌症患者和医生的价值不只是"白细胞分型表"，而是回答治疗相关问题：免疫监视是否受损、髓系抑制是否增强、治疗后是否出现粒系左移或骨髓恢复、是否存在感染/炎症背景、checkpoint therapy 相关激活/耗竭是否可见。

### 1.1 RM pan-leuko 输出复核对方案的约束

对 `/path/to/scRNA-results/RM*/clinical_metrics/*Pan_Leuko_Metrics_R.csv` 的复核显示，当前问题有几个稳定特征，直接约束本方案的优先级：

| 观察 | RM 输出中的表现 | 对方案的要求 |
|---|---|---|
| Unresolved 不是个别患者异常 | 40 个 RM pan-leuko CSV 中，`Unresolved WBC-like / Total WBC` 中位数约 29.4%；33 个文件 >20%，7 个 >40%。HD RM 也很高：HD 中位数约 32.6%，PT 中位数约 24.9%。 | 不能只把问题解释为癌症患者治疗状态；必须把单基因门、dropout 和 reference/lineage rescue 作为主修复目标。 |
| 高 unresolved 样本有共同结构 | 最高样本包括 `RM260325-2` 53.5%、`RM260414-2` 52.8%、`RM260402-2` 46.3%、`RM260421-1` 41.4%、`RM260324-4` 40.5%。这些样本常同时有大 monocyte/DC 池和很弱的 mono subtype。 | Phase 2 的核心验收不只是 unresolved 下降，还要看 mono/DC/neutrophil identity axis 是否把未定池合理拆解。 |
| 单核亚型失败很普遍 | 20 个文件存在 `Monocytes & Macrophages >= 100` 但 classical/intermediate/non-classical 合计为 0。典型如 `RM260414-2`：mono 6834，但三个单核亚型全 0；`RM260324-2`：mono 10131，亚型全 0。 | `Identity_Classical_Mono` / `Identity_NonClassical_Mono` / intermediate-like subtyping 必须是 Phase 2 硬验收项，不能只是可选 overlay。 |
| T/B/NK 子分析经常样本量不足 | 40 个文件中 `T Cells < 100` 有 22 个，`B Cells < 50` 有 11 个，`NK Cells < 50` 有 1 个。 | CD4/CD8、Treg、Tex/Tpex、Plasma 等子结论必须有 denominator guard；不能只看百分比。 |
| 粒系左移/未成熟中性粒需要单独解释 | `RM260414-2` neutrophil 1182，其中 immature 1008，占 85.3%；`RM260414-2-paired` 86.4%；部分 HD 低 neutrophil 样本 immature 比例也很高。 | `Mature_Neutrophil` / `Immature_Neutrophil` 应进入 `Lineage_Subtype`，并以 BM recovery / G-CSF / stress / assay context 解释，不能自动等同 PMN-MDSC。 |
| 当前 `Unresolved Myeloid-like` 行几乎没有发挥作用 | 现有 metrics 中该行多数为 0，说明当前 unresolved 池没有被有效分解。 | 必须新增 residual decomposition：按 top identity axis 输出 `Residual_T_like`, `Residual_B_like`, `Residual_NK_like`, `Residual_Mono_like`, `Residual_Neutrophil_like`, `Residual_DC_APC_like`, `Residual_NonWBC_like`。 |
| 有 metrics 自洽风险 | `RM260414-2-paired` 目录中同时存在两个相关 CSV，其中一个 `RM260414-2` 文件显示 `Total WBC=9943` 且 unresolved 为 0，容易与 `Total WBC=21140 / unresolved=11197` 的 paired 文件混淆。 | 报告生成前需要 metrics invariant check 和 duplicate output check，避免旧 denominator 口径或重复文件污染复核。 |

因此，本方案的合理性得到 RM 数据支持：核心矛盾确实是 "大量 WBC-like 细胞没有进入可解释大类/亚型"，而不是单纯需要更多功能 overlay。需要优先实现的是 identity gene-set rescue、mono/DC/neutrophil subtype、strict/expanded 双口径、coverage warning 和 denominator guard。

## 2. 从 V14c 复用到 Pan-Leuko 的原则

rare-cell V14c 面向恶性细胞，pan-leuko 面向全白细胞。两者的目标不同，但底层技术问题相同：scRNA-seq 有 dropout、背景 RNA、低复杂度液滴、DLD-chip 富集偏好和治疗状态混杂。因此 pan-leuko 应复用 V14c 的证据组织方式，但把"恶性证据栈"替换为"免疫谱系与治疗相关功能证据栈"。

### 2.1 基因集优先，而不是单基因优先

所有谱系和通路判断应尽量使用 gene set / pathway program：

- 单基因阳性只可作为辅助线索，不能单独决定谱系。
- dropout 高的谱系标志应使用多基因 panel 分散风险，例如 monocyte 不应只靠 `CD14`，T cell 不应只靠 `CD3D`，neutrophil 不应只靠 `FCGR3B`。
- 背景污染风险高的基因必须配合反证据和 competing-lineage exclusion，例如 `S100A8/S100A9/LCN2/MPO/ELANE` 可来自粒系背景，不能单独把细胞定为成熟中性粒或 PMN-MDSC。
- 治疗相关 marker 应区分"保留/观察工具"和"分类消费工具"。类似 V14c 的 SCLC QC rescue panel，某些敏感但低特异的 marker 可以帮助保留或提示，但不能直接驱动终末分类。

### 2.2 分层证据族，而不是单一路径

Pan-leuko 可把每个细胞的解释拆成四类证据：

| 证据族 | 作用 | 示例 |
|---|---|---|
| Lineage Program Score | 判断细胞属于哪个大谱系 | T, B, NK, monocyte, neutrophil, DC/APC, erythroid/platelet/artifact |
| Functional / Therapy State Score | 判断治疗相关免疫状态 | exhaustion, cytotoxicity, Treg suppression, MDSC-like, antigen-presentation-low, interferon response, inflammatory myeloid, neutrophil activation, proliferation |
| Physical / QC Context | 判断可靠性和偏差来源 | nFeature/nCount, MT, doublet score, CellBender fallback, capture efficiency, DLD-chip neutrophil enrichment |
| Anti-Evidence Score | 防止错误归类 | competing lineage, epithelial/stromal/endothelial/erythroid/platelet/artifact signal, ambient granulocyte program, high doublet |

输出应给出 `Confidence_Tier`，例如 `High`, `Intermediate`, `Low`, `Not_Evaluable`。关键点是：低置信细胞应尽量归入已有大谱系并标记置信度，而不是在主报告中制造大量新的 `LowConf_*` 终末分类。这样既能减少 `Unresolved WBC-like`，又不会把低置信证据包装成确定性临床结论。

### 2.3 Pan-Leuko 不研究恶性细胞

全白细胞分析和 rare-cell 分析的主要区别：

- 不需要判断细胞是否恶性。
- 不需要消费 CNV / Numbat 作为白细胞分类依据。
- 不应因为肿瘤相关 marker 或 CNV-like 噪声改变 WBC 分类。
- 只需根据谱系和通路特征，将细胞分到对癌症治疗解释有价值的免疫类别。

因此，pan-leuko 的核心问题不是"这个细胞是不是肿瘤"，而是：

- 它属于哪个免疫谱系或候选谱系？
- 它携带什么治疗相关功能状态？
- 这个判断有多可靠？
- 这个状态在健康对照、治疗后、感染/炎症或 DLD-chip 背景下是否常见？

## 3. 修正后的设计原则：分类主干少，证据和状态丰富

前一版提案把 `LowConf_T_like`、`LowConf_Monocyte_like` 等写得像新增主分类。重新思考后，这不是最佳设计。更稳妥的 pan-leuko 结构应是：

| 维度 | 作用 | 示例 |
|---|---|---|
| `Lineage` | 细胞最可能属于哪个白细胞大谱系 | `T`, `B`, `NK`, `Monocyte_Macrophage`, `Neutrophil`, `DC_APC`, `Residual_Unresolved_WBC`, `Non_WBC_or_Artifact_Risk` |
| `Lineage_Subtype` | 细分谱系或 CBC 映射所需的内部亚型 | `Plasma`, `Classical_Mono`, `NonClassical_Mono`, `cDC1`, `cDC2`, `pDC`, `Mature_Neutrophil`, `Immature_Neutrophil`, `Eosinophil`, `Basophil` |
| `Lineage_Confidence` | 谱系判断有多可靠 | `High`, `Intermediate`, `Low`, `Not_Evaluable` |
| `Functional_State` | 治疗相关功能状态，可多选 | `Tex_like`, `PMN_MDSC_like`, `AP_Low`, `IFN_Response_High`, `Cycling_Immune_like` |

也就是说，`LowConf_*` 不应成为主报告分类。它们更适合作为内部审计来源：如果某个非 `Ref_*` 细胞由 gene set rescue 归入 `Neutrophil`，它在主表中仍计入 `Neutrophil-like`，同时标记 `Lineage_Confidence = Low` 和 `Lineage_Assignment_Source = GeneSet_Rescue`。

这样做有三个好处：

1. 报告主分类保持清楚，不会出现一长串低置信伪类别。
2. `Unresolved WBC-like` 可以下降，因为有证据的细胞被放回已有大谱系。
3. 医学解释更克制：低置信归类会降低解释权重，而不是伪装成确定分类。

与 v5 overhaul 方案融合后，本提案采用"三层输出"：

| 层级 | 面向对象 | 用途 |
|---|---|---|
| 主报告 `Lineage` | 医生和患者 | 保持可读，避免一页报告被过多低频类别淹没 |
| `Lineage_Subtype` / identity axes | 审计、CBC 对齐、后续纵向分析 | 吸收 v5 的 Plasma/Eos/Baso/DC/mono/neutrophil subtype 细分 |
| `Functional_State` / risk flags | 治疗解释 | 保留 T/NK 激活、耗竭、MDSC、IFN、CRS-like、HLA loss、骨髓抑制等治疗相关状态 |

因此，本方案不是简单减少类别，也不是把所有细胞强行细分；目标是让分类主干稳定，同时让被救援细胞的证据来源和治疗意义可审计。

## 4. 建议主分类

主 `Population` / `Lineage` 建议只保留少数大类：

| 主分类 | 含义 |
|---|---|
| `T Cells` | T 细胞总池；CD4/CD8/Other T 为子层 |
| `B Cells` | B 细胞总池 |
| `NK Cells` | NK 细胞总池 |
| `Monocytes & Macrophages` | 单核/巨噬样总池；classical/intermediate/non-classical 和 TAM-like 等为子层或 overlay |
| `Neutrophils` | 成熟 + 未成熟中性粒样总池 |
| `Dendritic Cells / APC-like` | DC/APC 样抗原呈递池 |
| `Eosinophils` | 嗜酸性粒细胞；默认进入 CBC-like 五分类，但在主 composition 图中可按低频策略显示 |
| `Basophils / Mast-like` | 嗜碱/肥大样细胞；默认进入 CBC-like 五分类，但需要严格 panel 反证据 |
| `Residual Unresolved WBC-like` | WBC-like entry 通过，但 major lineage gene sets 仍不足或冲突 |
| `Non-WBC / Artifact-risk` | 上皮、基质、内皮、红系、血小板、artifact 或高 doublet 风险占优，不进入 WBC 解释分母 |

`Eosinophils` 和 `Basophils / Mast-like` 是这次融合 v5 后真正建议新增的可报告谱系。原因是二者属于临床 CBC 五分类的一部分，并且在癌症治疗中有明确价值：免疫治疗相关不良反应、过敏/类过敏反应、Th2 背景、寄生虫或骨髓增殖性疾病鉴别。`Plasma cell` 则建议作为 `B Cells` 下的 `Lineage_Subtype`，在 CBC-like 视图中归入 lymphocytes，而不是默认成为主报告大类。

新增的核心不是大量主分类，而是每个主分类都要有：

- `Lineage_Confidence`
- `Lineage_Assignment_Source`
- `Competing_Lineage_Score`
- `Lineage_Subtype`
- `Functional_State`
- `Interpretation_Weight`

## 5. 谱系归类：用 gene set rescue 放回已有大类

### Step 0：全细胞审计宇宙

起点应为 `processed/<sid>_normalized.rds` 中所有细胞。`processed/<sid>_infercnv_metadata.csv` 提供 `Ref_*` 高置信标签，但不能作为 pan-leuko 可见细胞的唯一 universe。

建议输出：

- `total_analyzed_cells`
- `strict_ref_wbc`
- `expanded_wbc_like`
- `strict_interpretable_wbc`
- `expanded_interpretable_wbc`
- `residual_unresolved_wbc_like`
- `non_wbc_or_artifact_risk`
- `composition_confidence_flag`

### Step 1：WBC-like entry gate

非 `Ref_*` 细胞进入 WBC-like 审计层需满足至少一类白细胞证据，并排除强竞争谱系：

- `Identity_Hema_Imprint` 高于同样本 strict WBC 的低尾阈值，建议 `median - 2*MAD`，并保留最小 floor
- 或 `PTPRC` / pan-immune gene set 支持
- 或 T/B/NK/myeloid/neutrophil/DC/APC gene set 有多基因支持
- 且 `Identity_Epithelial`、`Identity_Stromal_CAF`、`Identity_Endothelial`、`Identity_Erythroid`、`Identity_Platelet`、`Identity_Artifact` 和 `Doublet_Score` 不超过配置阈值

### Step 2：major-lineage gene set competition

对进入 WBC-like 但没有 strict `Ref_*` 标签的细胞，按 major lineage gene set 做竞争。若某一谱系明显胜出，则归入该已有主分类，并标记低置信或中等置信；若多个谱系打平或证据不足，则保留为 `Residual Unresolved WBC-like`。

| 目标 Lineage | 建议 gene set / program | 主要反证据 |
|---|---|---|
| `T Cells` | `TRAC, CD3D, CD3E, CD2, LCK, IL7R, CCR7, CD8A, CD8B` | B/NK/myeloid/neutrophil dominant, high doublet |
| `B Cells` | `MS4A1, CD79A, CD79B, CD74, HLA-DRA, BANK1, CD19` | myeloid/APC-only HLA signal without B markers |
| `NK Cells` | `NKG7, GNLY, PRF1, GZMB, KLRD1, KLRF1, FCGR3A` | TCR-high or myeloid-high competing signal |
| `Monocytes & Macrophages` | `LYZ, LST1, FCN1, VCAN, CCR2, MS4A7, FCGR3A, CX3CR1, CTSS` | neutrophil granule program dominant |
| `Neutrophils` | `CSF3R, CXCR2, FCGR3B, MNDA, S100A8, S100A9, MPO, ELANE, PRTN3, AZU1, LTF, MMP8, MMP9, LCN2` | T/B/NK strong signal; epithelial/stromal/endothelial/artifact |
| `Dendritic Cells / APC-like` | `HLA-DRA, HLA-DRB1, CD74, FCER1A, CD1C, CLEC10A, CLEC9A, IRF8, LAMP3, IL3RA` | monocyte-only signal without DC/APC enrichment |
| `Eosinophils` | `PRG2, CLC, CCR3, EPX, MBP, IL5RA, SIGLEC8` | neutrophil granule program, low RNA ambient granule contamination |
| `Basophils / Mast-like` | `MS4A2, TPSAB1, TPSB2, CPA3, HDC, GATA2, IL3RA` | pDC-like `IL3RA` without mast/baso panel, platelet/ambient signal |

建议在 `R/02_lineage_scoring.R` 增加更细的 UCell identity axes，用于 `Lineage_Subtype` 和审计，而不是全部作为主报告分类：

| Subtype axis | 汇总到主 Lineage | 用途 |
|---|---|---|
| `Identity_T_cell` | `T Cells` | 替代 CD3D 单基因门 |
| `Identity_B_cell` | `B Cells` | 替代 CD79A 单基因门 |
| `Identity_Plasma_cell` | `B Cells` / CBC lymphocytes | 识别浆细胞重建、浆细胞瘤相关背景、CAR-T 后 B cell axis 变化 |
| `Identity_NK_cell` | `NK Cells` | 区分 NK 与 CD8 cytotoxic T |
| `Identity_Classical_Mono` | `Monocytes & Macrophages` | 解决 CD14 dropout 导致 classical mono 丢失 |
| `Identity_NonClassical_Mono` | `Monocytes & Macrophages` | 区分 FCGR3A+ mono 与 NK |
| `Identity_DC_cDC1`, `Identity_DC_cDC2`, `Identity_DC_pDC` | `Dendritic Cells / APC-like` | 提高 APC 层解释力，监控 pDC/basophil 边界 |
| `Identity_Neutrophil_Mature`, `Identity_Neutrophil_Immature` | `Neutrophils` | CBC-like neutrophil 与治疗后左移解释 |
| `Identity_Eosinophil` | `Eosinophils` | CBC 五分类与免疫治疗 AE 线索 |
| `Identity_Basophil` | `Basophils / Mast-like` | CBC 五分类与过敏/类过敏 AE 线索 |
| `Identity_Erythroid`, `Identity_Platelet_MK` | `Non-WBC / Artifact-risk` | 显式排除非 WBC，避免污染 WBC 分母 |

阈值应锚定到同样本 strict reference 的低尾或百分位，而不是在 unresolved 池内寻找高离群。竞争 v5 方案在这里比本方案更具体，值得吸收：每个 top1 lineage 的 rescue 阈值应优先来自同样本 strict `Ref_*` 细胞在该 identity axis 上的低尾分布；只有 reference pool 太小才退回保守 floor。

细胞级分配建议采用 v5 的 argmax + tier 思想，但报告呈现更保守：

```text
如果 safety net 不通过：
  Lineage = Non_WBC_or_Artifact_Risk

否则对所有 WBC identity axes 取 top1/top2：
  若 top1 对应的 strict ref pool >= min_ref_n_for_anchor:
    entry_thr = quantile(top1_identity_score in strict ref pool, 0.10)
    margin_thr = quantile(top1_score - top2_score in strict ref pool, 0.10)
  否则:
    entry_thr = conservative_floor
    margin_thr = conservative_margin_floor

  top1_score < entry_thr:
    Lineage = Residual_Unresolved_WBC_like
    Lineage_Confidence = Not_Evaluable
  top1 高且 top1-top2 margin 足够:
    Lineage_Confidence = High
  top1 中等:
    Lineage_Confidence = Intermediate
  top1 弱但超过 identity_positive:
    Lineage_Confidence = Low
  否则:
    Lineage = Residual_Unresolved_WBC_like

Low tier 细胞可以计入对应 Lineage 的 expanded 口径，
但必须在报告中降低解释权重，并进入 Lineage_Tier_Distribution 审计。
```

建议最少写入以下每细胞 metadata，避免后续报告只能看到最终标签、看不到证据链：

| 字段 | 用途 |
|---|---|
| `Assigned_Lineage` | 主谱系归属；用于 expanded composition |
| `Lineage_Subtype` | Plasma、classical/nonclassical mono、mature/immature neutrophil、cDC/pDC、eos/baso 等细分 |
| `Lineage_Assignment_Source` | `Ref_Label`, `GeneSet_Rescue`, `NonWBC_Hema`, `Excluded_Pre_Gate`, `Not_Evaluable` |
| `Lineage_Confidence` | `High`, `Intermediate`, `Low`, `Not_Evaluable` |
| `Lineage_Top1_Score`, `Lineage_Top2_Score`, `Lineage_Margin` | 解释 argmax 和竞争谱系风险 |
| `Lineage_Anchor_Mode` | `StrictRef_Anchored` 或 `Fallback_Floor`，标明阈值来源 |
| `Send_To_Rare_Cell_Audit` | Epi-dominant 或 rare-cell 边界风险细胞转送 rare-cell 审计 |

此外，需要把 residual pool 主动拆开，而不是只留下一个大 `Unresolved WBC-like`：

| Residual audit 字段 | 用途 |
|---|---|
| `Residual_T_like`, `Residual_B_like`, `Residual_NK_like` | 判断 unresolved 是否来自 lymphoid dropout |
| `Residual_Mono_like`, `Residual_Neutrophil_like`, `Residual_DC_APC_like` | 判断 unresolved 是否主要是 myeloid / granulocyte / APC 边界问题 |
| `Residual_Eos_like`, `Residual_Baso_like` | 捕捉 v4 未建模的 CBC 低频粒细胞 |
| `Residual_NonWBC_like` | 判断 unresolved 是否包含 erythroid/platelet/epithelial/stromal/endothelial/artifact 风险 |
| `Residual_Ambiguous_MultiLineage` | top1-top2 margin 太小，提示 doublet 或 ambient 混合 |

RM 复核中当前 `Unresolved Myeloid-like` 几乎没有提供信息，因此 residual decomposition 应作为 Phase 1 audit-only 的必交输出。

## 6. 功能状态 overlay：新增应主要发生在这里

谱系归类之后，再叠加治疗相关功能状态。功能状态不应替代谱系归类，也不应单独定义细胞类型。

| 功能层 | 建议输出 | 治疗解释价值 |
|---|---|---|
| CD8 cytotoxicity | `CD8_Cytotoxic_like` / cytotoxic score | 免疫监视能力、ICI 反应潜力 |
| T exhaustion / dysfunction | `Tex_like`, `Tpex_like`, CD4 dysfunctional | 免疫耗竭、可再激活储备 |
| Treg suppression | `Treg`, `Activated_Treg` | 抑制性 T 细胞负担 |
| NK cytotoxicity | `NK_Cytotoxic_like`, `NK_Dysfunctional_like` | 先天免疫监视能力 |
| Monocyte/macrophage suppression | `M_MDSC_like`, `TAM_like`, `AP_Low` | 髓系抑制、抗原呈递下降 |
| Neutrophil suppression | `PMN_MDSC_like` | 粒系免疫抑制负担 |
| DLD / inflammatory activation | `DLD_Activated_Neutrophil_like`, `Activated_Myeloid_Neutrophil_like_Candidate` | 区分芯片诱导、炎症、治疗后粒系激活 |
| Interferon response | `IFN_Response_High` | ICI/病毒/炎症背景，治疗反应或副反应线索 |
| CRS-like inflammation | `CRS_Signature_High` | CAR-T / 双抗 / 免疫激活相关细胞因子风险候选 |
| HLA / antigen-presentation loss | `HLA_Loss_Burden`, `AP_Low` | 免疫逃逸、免疫麻痹或治疗抵抗线索 |
| Proliferation / marrow recovery | `Cycling_Immune_like` | 治疗后骨髓恢复、G-CSF 或免疫再生 |
| Stress / apoptosis | `Stress_High`, `Apoptotic_like` | 样本处理、治疗损伤、低质量解释 |

这些 overlays 应允许非互斥；主表需要清楚区分 "cell type" 与 "functional state"。

建议新增患者级 `Treatment_Risk_Flags`，只作为审计和报告提示，不自动生成临床结论：

| Flag | 触发逻辑初稿 | 用途 |
|---|---|---|
| `CRS_alert` | `CRS_Signature_High` 在 monocyte/myeloid 池中升高 | CAR-T / 双抗 / 强免疫激活背景提示 |
| `Hyper_IFN_alert` | `IFN_Response_High` 在多谱系广泛升高 | ICI 应答或自身免疫 AE 风险候选 |
| `BM_suppression_alert` | lymphocyte/monocyte/neutrophil CBC-like fraction 异常低或 immature neutrophil ratio 异常 | 化疗后骨髓抑制或恢复期解释 |
| `HLA_loss_alert` | mono/DC/B/plasma 的 HLA / antigen-presentation-low fraction 升高 | 抗原呈递下降、免疫麻痹或治疗抵抗线索 |
| `Eosinophilia_alert` | eosinophil fraction 升高 | 免疫治疗 AE、Th2 背景、过敏或寄生虫鉴别 |

这些 flags 的阈值应先以 audit-only 方式落地，再用健康对照、治疗前后纵向样本和医生反馈校准。

## 7. 癌症患者和治疗后特殊情况

Pan-leuko 的分类策略必须预期癌症患者可能出现以下非健康背景：

- **化疗/放疗后淋巴细胞减少**：T/B/NK 总数很低，CD4/CD8 和 Treg/Tex 比例容易不稳定。
- **G-CSF 或骨髓恢复期粒系左移**：未成熟中性粒、band-like、promyelocyte/myelocyte-like 程序上升，不能简单视为污染或 PMN-MDSC。
- **免疫治疗后 T/NK 激活与耗竭并存**：cytotoxic、IFN-response、checkpoint-high 可以同时存在，需要通路层解释。
- **感染/炎症或肿瘤负荷相关髓系激活**：`CXCL8/IL1B/NFKBIA/TNFAIP3/S100A8/S100A9/LCN2` 等可升高，但需区分 DLD-chip 激活、感染背景和真正免疫抑制程序。
- **糖皮质激素或重症状态**：可能出现淋巴细胞抑制、单核 HLA-DR 下降、粒细胞比例升高。
- **抗原呈递下降**：HLA-DRA/CD74 低表达在治疗抵抗或免疫麻痹中有解释价值，但也受样本质量和单核/DC 组成影响。
- **治疗相关贫血/血小板或红系背景**：红系/血小板程序需要作为反证据或非 WBC 风险层，避免污染 WBC 分母。

这些状态不应被当作异常输入排除，而应作为 pan-leuko 的主要解释对象。

## 8. 分母双口径

每个 major lineage 建议输出两个并列口径，但二者都映射到同一组主分类：

- `strict_*`：仅 strict `Ref_*` + 高置信规则纳入，适合保守纵向比较。
- `expanded_*`：strict + gene set rescue，适合解释真实 WBC composition 覆盖率。

主 PDF 和 longitudinal tracker 可默认展示 expanded composition，同时在 coverage block 中列出 strict/expanded 差值。若一个结论依赖低置信 rescue，报告措辞必须使用 "consistent with"、"suggestive of" 或 "candidate"，不能写成确定性临床分类。

## 8.1 CBC-like 五分类视图

吸收 v5 方案后，建议新增一个独立于主 composition 图的 CBC-like view，用于和临床血常规五分类沟通。这个视图不取代 scRNA 的免疫状态分析，只提供更接近医生日常语言的比例层。

| CBC-like 类别 | 内部聚合 |
|---|---|
| Neutrophils | `Mature_Neutrophil` + `Immature_Neutrophil` |
| Lymphocytes | `T Cells` + `B Cells` + `Plasma` + `NK Cells` |
| Monocytes | `Classical_Mono` + `Intermediate_Mono` + `NonClassical_Mono` |
| Eosinophils | `Eosinophils` |
| Basophils | `Basophils / Mast-like` |
| 不进入 CBC 五分类分母 | `Dendritic Cells / APC-like`, `Residual_Unresolved_WBC-like`, `Non-WBC / Artifact-risk` |

建议同时输出两个分母：

- `CBC_like_total = Neutrophils + Lymphocytes + Monocytes + Eosinophils + Basophils`
- `Total_WBC_like = CBC_like_total + DC_APC + Residual_Unresolved_WBC_like`

每个 CBC-like 类别应同时输出 strict 和 expanded 两个数字：

- `strict`：仅 `Lineage_Assignment_Source == Ref_Label` 或同等高置信来源。
- `expanded`：strict + `GeneSet_Rescue`，按 `Lineage_Confidence` 分层。
- `strict_to_expanded_gap`：expanded_pct - strict_pct，用于判断某个结论有多少依赖 rescue。

报告 PDF 可默认显示 expanded，占比后用较弱样式显示 strict；CSV 和 tracker 必须保留两者。这样医生看到的是更完整的 composition，同时审计员能判断 mono/neutrophil 等关键类别是否主要靠 low-confidence rescue 支撑。

当 `Residual_Unresolved_WBC_like / Total_WBC_like >= 10%` 时，CBC-like normal range comparison 应显示 coverage warning；当超过 20% 时，常规正常范围判断只能作为低覆盖参考；当超过 40% 时，不应给出确定性的"正常/异常"结论。若任一 CBC 类别 `strict_to_expanded_gap >= 15%`，该类别应显示 rescue-dependency warning，尤其是 monocyte 和 neutrophil。

## 8.2 主报告呈现：少主行，多子行

竞争 v5 方案新增的 8 主行结构比本方案原先的文字描述更可落地，建议吸收为报告呈现原则。底层 identity axes 可以很多，但主 PDF 的 `Population` 表不应扁平展示 13 个以上主类。

建议主报告使用：

- `T Cells`：子行显示 CD4、CD8、Other T、Treg；overlay 显示 Tex/Tpex/cytotoxic/dysfunctional。
- `B Cells`：子行显示 Plasma cell；CBC-like 视图中 Plasma 计入 lymphocytes。
- `NK Cells`：overlay 显示 cytotoxic/dysfunctional。
- `Monocytes & Macrophages`：子行显示 classical/intermediate/non-classical；overlay 显示 M-MDSC、TAM-like、AP-low、CRS/HLA loss。
- `Neutrophils`：子行显示 mature/immature；overlay 显示 PMN-MDSC、DLD-activated、activated myeloid/neutrophil candidate。
- `Eosinophils`：低于检测下限时折叠显示，而不是强行解释。
- `Basophils / Mast-like`：低于检测下限时折叠显示，并保留 pDC/basophil 冲突审计。
- `Dendritic Cells / APC-like`：cDC1/cDC2/pDC 默认只进 audit 或 methods appendix，不挤主表。
- `Residual Unresolved WBC-like`：单独显示 coverage risk。
- `Non-WBC compartments`：作为独立块，不进入任何 WBC 或 CBC-like 分母。

每个主行右侧建议固定显示 `Count_strict`, `Count_expanded`, `Fraction_of_WBC_expanded`, `Fraction_in_Lineage`。`Lineage_Confidence_breakdown` 和 `Assignment_Source_breakdown` 下沉到 CSV/audit，避免 PDF 过载。

## 9. DLD 激活候选层

对 `Lineage %in% {Neutrophils, Monocytes & Macrophages}` 且 `Lineage_Confidence` 为 `Intermediate` 或 `Low` 的细胞，以及一小部分满足 myeloid/neutrophil entry 的 `Residual Unresolved WBC-like` 细胞，可额外计算 `Activated Myeloid/Neutrophil-like candidate`。

该类别用于解释 `RM260414-2` 类样本中大量 DLD activation-compatible 背景；它不能并入严格 `DLD-Activated Neutrophil-like`，也不能作为 PMN-MDSC 或肿瘤相关中性粒证据。

建议报告中同时给出：

- `DLD-Activated Neutrophil-like`：strict neutrophil-like 池内 overlay
- `Activated Myeloid/Neutrophil-like candidate`：低置信髓系/中性粒背景上的功能候选 overlay

## 10. 建议新增审计字段

- `total_analyzed_cells`
- `strict_ref_wbc`
- `expanded_wbc_like`
- `strict_interpretable_wbc`
- `expanded_interpretable_wbc`
- `residual_unresolved_wbc_like`
- `residual_unresolved_fraction`
- `lineage_high_confidence_total`
- `lineage_intermediate_confidence_total`
- `lineage_low_confidence_total`
- `lineage_not_evaluable_total`
- `lineage_assignment_source_counts`
- `lineage_gene_set_winner_counts`
- `lineage_margin_summary`
- `lineage_subtype_counts`
- `lineage_tier_distribution_by_lineage`
- `residual_top_identity_axis_counts`
- `residual_ambiguous_multilineage_total`
- `cbc_like_total`
- `cbc_like_fraction_neutrophils`
- `cbc_like_fraction_lymphocytes`
- `cbc_like_fraction_monocytes`
- `cbc_like_fraction_eosinophils`
- `cbc_like_fraction_basophils`
- `cbc_like_coverage_warning`
- `activated_myeloid_neutrophil_candidate`
- `non_wbc_or_artifact_risk`
- `erythroid_contaminant_total`
- `platelet_mk_contaminant_total`
- `epi_dominant_send_to_rare_cell_total`
- `composition_confidence_flag`
- `therapy_state_summary`
- `treatment_risk_flags`
- `low_confidence_dependency_fraction`
- `mono_subtype_coverage_failure`
- `dc_to_mono_ratio`
- `metrics_denominator_invariant_pass`
- `duplicate_pan_leuko_metrics_flag`

`LowConf_*` 可以作为内部临时变量或 audit 细项，但不应作为主 `Population` 行默认进入临床报告。

## 11. 解释规则

- `residual_unresolved_fraction > 20%`：T/B/NK/mono/neutrophil 百分比标为低覆盖解释。
- `residual_unresolved_fraction > 40%`：不应直接判定患者某个白细胞亚群是否在常规正常范围内；只能报告"已解释部分"和"低置信扩展口径"。
- `low_confidence_dependency_fraction > 30%`：说明主要结论依赖 low-confidence rescue，需要在报告中显式提示。
- 任一 CBC 类别 `strict_to_expanded_gap > 15%`：该类别标记为 rescue-dependent，不直接和正常范围做确定性比较。
- `T Cells (Total) < 100`：CD4/CD8、Treg、Tex/Tpex 等细分比例标为低置信。
- `B Cells (strict) < 50`：Plasma cell 子项标为低置信，不做浆细胞重建强结论。
- `NK Cells < 100`：NK cytotoxic/dysfunctional 子状态标为低置信，避免用少量 NK 推断先天免疫监视能力。
- 单核池很大但 classical/intermediate/non-classical 均为 0：单核亚型结论应暂停或标记为 subtype coverage failure。
- `dc_to_mono_ratio` 异常高或 DC/APC 占 monocyte-macrophage/APC 总池过高：提示 DC/APC 与 HLA-high monocyte 边界不稳定，AP-low、TAM-like、M-MDSC 解释需要降权。
- `Neutrophils < 100`：immature fraction、PMN-MDSC、DLD-activated neutrophil overlay 均标为低计数解释。
- 功能 overlay 不能单独替代谱系；例如 IFN-high 或 CXCL8-high 不能单独定义 T、monocyte 或 neutrophil。
- 若 `residual_unresolved_fraction > 30%`，`Immune_Response_Tier` 应抑制输出或显示为不可评估，避免在 coverage 不足时给出患者级免疫状态总结。
- 若 `CRS_alert` 与 `BM_suppression_alert` 同时为真，应降级为 ambiguous inflammation / marrow-suppression co-alert，提示需要结合感染、化疗后状态和 CRS 风险鉴别。
- 若 `Eosinophilia_alert` 与 `Hyper_IFN_alert` 同时为真，可触发 ICI-related AE concern flag，但必须写成候选风险而不是诊断。
- 未完成谱系归属的细胞不输出功能 overlay 计数；overlay 分数可保留在 audit 中。

## 12. 验证建议

这属于 pan-leuko classification strategy change。若进入实现，需要同步更新 `R/02_lineage_scoring.R`、`R/09_pan_leuko.R`、`docs/pan_leuko_strategy_v5.md`、audit 字段和 benchmark expectations。

除六样本 benchmark 外，建议增加 targeted validation：

- 高 unresolved 样本：`RM260414-2`, `RM260325-2`, `RM260402-2`, `RM260421-1`
- 低 unresolved 稳定性对照：`RM260424-2`, `RM260423-3`
- 治疗后/粒系左移样本：优先选择 immature-neutrophil-like 或 PMN-MDSC-like 高的 RM 样本
- 淋巴细胞极低样本：用于验证 CD4/CD8 和 Treg/Tex low-confidence flags

验收目标：

- high-unresolved 样本的 `Residual_Unresolved_WBC_like` 明显下降
- Phase 2 后 39 个 RM 样本 `residual_unresolved_fraction` 中位数目标 ≤ 10%，最大目标 ≤ 20%
- 关键 CD14-dropout 样本中 mono expanded - strict 应体现实际救援；例如 RM260414-2 和 RM260325-2 应优先检查单核救援量
- RM 样本中 `mono_subtype_coverage_failure` 应从当前约 20/40 文件显著下降；高 mono 样本不能继续出现 classical/intermediate/non-classical 全 0 的主报告
- residual decomposition 必须解释当前大 `Unresolved WBC-like` 的主要来源；`Residual_Mono_like` / `Residual_Neutrophil_like` / `Residual_DC_APC_like` 应成为 RM high-unresolved 样本的优先复核指标
- strict 与 expanded 口径同时保留
- 健康对照中任一 CBC 类别 `strict_to_expanded_gap` 应较低，避免 rescue 在健康背景制造假阳性偏移
- HD RM unresolved 同样偏高，因此健康 RM 不能只作为"正常范围参考"，还必须作为 rescue specificity 和 false-promotion control
- 健康/低 unresolved 对照不出现大规模错误 low-confidence promotion
- Eosinophil / basophil 在健康和 DLD chip control 中必须保持低假阳性，尤其要监控 pDC/basophil、NK/nonclassical mono 的边界混淆
- metrics 生成必须通过 denominator invariant：`Total_WBC_like` 应与 strict/expanded lineage、DC/APC、residual、non-WBC 排除口径一致；同一样本/目录不应存在互相矛盾的 pan-leuko CSV
- 功能 overlay 不改变谱系主分类，只增加治疗相关解释层
- 所有解释守则触发次数应被汇总；健康对照触发 coverage、CRS、Hyper IFN、eosinophilia 等强告警应视为回归信号
- rare-cell / CTC / InferCNV reference 计数不因 candidate overlay 被改变

## 12.1 待解决问题

在实现前还需要明确以下风险点：

- `IL3RA` 同时支持 pDC 与 basophil；需要 panel-level disambiguation，不能把 `IL3RA` 单独作为 basophil 证据。
- `FCGR3A` 同时支持 NK 与 non-classical monocyte；需要 TCR/NK cytotoxic/myeloid panel 联合判断。
- Eosinophil / basophil 是新增可报告谱系，但低频类别最容易被 ambient granule genes 或低 RNA 噪声误导，必须设置检测下限和 specificity validation。
- `Activated_Lymphocyte_Score` 若 rare-cell v14c 也复用，应在 `R/02_lineage_scoring.R` 一次计算，避免 WBC 与 rare-cell 模块使用不同口径。
- `Immune_Response_Tier` 的 composite 权重只能先作为 audit 初值，不能直接作为临床决策结论；需要纵向治疗样本校准。
- Phase 4 若修改 `R/03_fetch_references.R`，必须重新评估 pooled WBC reference 和 InferCNV reference 稳定性。

## 13. 分期实施建议

吸收 v5 的优点后，建议按 Phase 推进，避免一次性改动 reference、rare-cell 和 report 全链路：

| Phase | 范围 | 风险 | 验收重点 |
|---|---|---|---|
| Phase 1: audit-only identity axes | 在 `R/02_lineage_scoring.R` 增加 T/B/NK/plasma/mono/DC/neutrophil/eos/baso/erythroid/platelet UCell axes；`R/09` 只写 metadata 和审计，不改 `PanLeuko_Class` | 低 | 新 axes 在健康对照和 RM 高 unresolved 样本上分布合理；不改变已有报告分类 |
| Phase 2: R/09 expanded lineage assignment | 在 `R/09_pan_leuko.R` 用 argmax + tier + safety net 做 expanded lineage；新增 `Lineage_Subtype`、CBC-like view、coverage warning、非 WBC 显式排除 | 中低 | 39 个 RM 样本 residual unresolved 明显下降；healthy/control 不出现大规模 eos/baso 假阳性；rare-cell/inferCNV 输出不变 |
| Phase 3: treatment overlay and risk flags | 增加 CRS-like、Hyper IFN、BM suppression、HLA loss、eosinophilia 等 patient-level flags | 低到中 | flags 在健康对照低，患者样本能解释治疗相关状态；先 audit-only，再进 PDF |
| Phase 4: 考虑上游 reference 同步 | 评估是否需要让 `R/03_fetch_references.R` 使用同一套 UCell argmax，统一 reference labels | 中高 | 必须单独做 benchmark 和 rare-cell 回归；确认 InferCNV reference、CTC/rare-cell 计数没有不可解释漂移 |

Phase 2 已经能解决用户最关心的问题：`Unresolved WBC-like` 过高导致各白细胞亚群无法判断。Phase 4 不应作为 Phase 2 的前置条件，因为它会影响 InferCNV reference 和 rare-cell 下游，风险更高。

## 14. 与 v5 overhaul 方案的取舍

本方案采纳 v5 的关键优点：

- 用 UCell gene-set identity axes 替代单基因 cardinal gate。
- 新增 plasma/eosinophil/basophil、mono/DC/neutrophil subtype、erythroid/platelet non-WBC 排除层。
- 增加 CBC-like 五分类视图，服务医生常规血象沟通。
- 增加治疗相关 risk flags，尤其 IFN、CRS-like、骨髓抑制、HLA loss、eosinophilia。
- 采用 Phase 1 audit-only 到 Phase 2 分类替换的渐进策略。

本方案保留自己的限制：

- 不把 v5 的全部 13 个 identity axes 直接变成主报告 `Population` 行。
- `LowConf_*` 不作为主分类，只作为 `Lineage_Confidence = Low` 和审计字段。
- `Plasma cell` 默认作为 B/lymphocyte subtype，而不是主 composition 大类。
- `Eosinophils` 和 `Basophils / Mast-like` 因为属于 CBC 五分类且有治疗价值，可以成为主 Lineage，但应受到更严格的 specificity validation。
- `R/03_fetch_references.R` 同步属于后续高风险 Phase，不和第一轮 unresolved reduction 绑定。

这样的混合方案更适合当前问题：它足够积极地减少 unresolved WBC，也足够克制地避免把低置信 rescue 伪装成过细的临床确定分类。
