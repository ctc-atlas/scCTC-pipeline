# DLD V15 稀有细胞分选策略：独立当前合同

> 更新日期：2026-05-25
>
> 本文是当前稀有细胞分选/分类策略的独立合同。阅读本文不需要先读 V12、V13、V14、V14a、V14b 或 V14c；这些旧版文档只保留为历史审计材料。
>
> 当前代码口径：V15 已吸收 detector registry、CNV evidence long table、R/report 拆分、`ClassificationState` 构造器、WBC similarity shadow detector、cell-level malignancy audit layer、IFN/innate artifact reclassification、pooled WBC CNV reference、noisy-gene mask。V15 的反证权重激活仍未进入生产。

## 1. 策略边界

本策略用于 DLD-chip scRNA-seq 中稀有非典型细胞的分选、分类和报告，包括 CTC family、肿瘤-免疫混合细胞、间质/内皮样循环细胞、髓系抑制细胞、技术性双胞、炎症性 CNV artifact 和未定类 CNV+ 细胞。

本策略不做以下事情：

1. 不把单个 epithelial marker 或少量污染易感基因当作恶性证据。
2. 不把 CNV 信号单独解释为 CTC 身份；CNV 是恶性支持层，不替代身份层。
3. 不把 WBC similarity 低分当作恶性正证据。
4. 不把 splice panel-level unspliced fraction 作为生产反证；该方向已经 SUNSET，`splice_ambient.enabled=false`。
5. 不把 cellsnp-lite hotspot、TRUST4 per-cell、Sierra/APA、Virome、scTE 等 BAM-layer 探索作为当前生产 detector。

任何会改变 `Final_Subtype`、`Cell_Level_Malignancy_Score`、CNV consumption、阈值或 gate 逻辑的变更，都必须同步更新本文、`configs/benchmark_panel.yaml` 中相关 expectation，并跑六样本 benchmark。

## 2. 当前实现层级

| 层级 | 当前状态 | 主要文件 | 对分类结果的影响 |
|---|---|---|---|
| Phase 0 preprocessing | 已上线 | `python/00_main.py`, `python/01_*`, `python/04_bridge.py` | 提供 QC、CellBender/ambient、doublet、metadata、bridge 输入 |
| Identity axes | 已上线 | `R/02_lineage_scoring.R` | 提供 epithelial、blood、stromal、NE、SCLC-P 等分数 |
| CNV detector/fusion | 已上线 | `R/05_run_infercnv.R`, `R/06_infercnv_scoring.R`, `R/detectors/*` | 形成 `CNV_Evidence_Class` 和 z_aneu 家族 |
| Rare-cell classification | 已上线，仍有局部历史函数名 | `R/report/classify/engine.R`, `R/report/classify/gates/*`, `R/report/classify/subtype_assign.R` | 生成 `Final_Subtype`、audit 字段和报告输入 |
| Cell-level malignancy score | 已上线，audit-only | `R/report/classify/engine.R` | 写连续分数和 tier，不直接改 `Final_Subtype` |
| WBC similarity | shadow 已上线 | `python/03b_wbc_similarity.py`, `R/detectors/detector_wbc_similarity.R`, `R/detectors/fusion_anti.R` | `weight=0`，不改分类 |
| Splice ambient | 读取层保留，生产关闭 | `R/detectors/detector_splice.R`, `configs/run_config.yaml` | 不改分类；panel-uf 已 SUNSET |
| Pure-gate refactor | 部分上线 | `R/classification_state.R`, `R/report/classify/*` | 构造器和部分 gates 已拆出；完整纯函数化仍是 TODO |

## 3. 输入证据

### 3.1 细胞基础字段

每个细胞至少需要以下元数据：

- 质量与物理字段：`nCount_RNA`、`nFeature_RNA`、mitochondrial / ribosomal / stress / artifact fractions、`Doublet_Score`。
- 身份轴：epithelial、myeloid、lymphoid、neutrophil、hema imprint、stromal/CAF、endothelial、platelet、artifact、NE、SCLC-P、plasticity 等 UCell 或 module score。
- CNV 字段：`CNV_Z_Score`、`Expression_CNV_Evidence`、`BAF_CNV_Evidence`、`Numbat_p_cnv`、`CNV_Evidence_Class`、`CNV_Verify_Status`。
- Pan-leuko reference 字段：`PanLeuko_Class`，用于识别 reference-confirmed leukocyte artifact。
- 可选 shadow 字段：`WBC_Similarity_Score`、`WBC_Outlier_Consensus`、`WBC_Similarity_GeneSet_Hash`、splice shadow columns。

### 3.2 动态阈值

分类阈值以样本内健康/白细胞 anchor 背景为主：

1. aMAD 动态阈值用于 Identity axis 的 positive / weak / strict 判定。
2. `identity_positive` 默认作为基础阳性门，但最终门控不允许只靠一个单基因或一个污染易感 marker。
3. CAF、stromal、artifact、doublet 等高假阳性风险门控必须有额外物理 burden 或动态背景天花板。
4. DLD-chip 诱导中性粒和炎症单核细胞要作为默认 artifact 风险处理，而不是事后解释。

## 4. CNV 证据模型

### 4.1 detector 长表

`R/detectors/` 把 InferCNV、SCEVAN、Numbat 等 detector 统一成 `cell_evidence_long`，每行记录 detector、kind、status、cell、score、call、artifact 状态和 evidence source。R/06 写出 `<sid>_cell_evidence_long.csv`，R/report 读取后 writeback 到 `meta`。

### 4.2 CNV_Evidence_Class

| 类别 | 含义 | 当前消费方式 |
|---|---|---|
| `Confident_CNV` | 表达 CNV 与 BAF/Numbat 同向支持 | 可进入 classic CTC 和 unresolved 两条路径 |
| `Supported_CNV` | CNV 支持充分但强度低于 confident | 可进入 classic CTC 和 unresolved 两条路径 |
| `BAF_Only_CNV` | Numbat/BAF 支持，表达层弱或缺失 | 默认可进入 classic CTC；需要审计 |
| `Expression_Only_CNV` | 只有表达层 CNV，无 BAF 支持 | 默认不进入 classic CTC strong label，只进入 unresolved/audit 路径 |
| `BAF_Refuted_CNV` | BAF 反驳表达层 CNV | 不作为恶性证据消费 |
| `No_CNV_Evidence` | 未见 CNV 支持 | 不作为恶性证据 |
| `CNV_Not_Evaluable` | 输入不足或 detector 不可评估 | 不作为恶性证据 |

`derive_z_aneu()` 当前规则：

```text
z_aneu_for_classic_ctc = CNV_Evidence_Class in {Confident_CNV, Supported_CNV, BAF_Only_CNV}
                         OR optional(Expression_Only_CNV + high expression evidence)

z_aneu_for_unresolved  = CNV_Evidence_Class in {Confident_CNV, Supported_CNV, BAF_Only_CNV, Expression_Only_CNV}
```

`allow_expr_only_concordant_strong_labels` 默认关闭。Expression-only 信号必须可见但降级，避免 chr19 / ribosomal / mitochondrial / immune-expression CNV artifact 被直接升格。

### 4.3 CNV noisy-gene mask

CNV 输入必须屏蔽或降权以下系统性伪信号来源：IG/TR、HLA、S100A、ribosomal `RP[SL]`、mitochondrial `MT-`、以及已知高表达免疫/炎症簇。InferCNV 和 pooled WBC reference 构建必须复用 `R/cnv_gene_mask.R`。

## 5. 主分类流程

### 5.1 初始状态

每个细胞初始为：

```text
Final_Subtype = "Observation / Diploid Baseline"
```

随后按证据层计算 gate 掩码，最后由 `assign_final_subtype()` 按 last-wins 优先级写入 `Final_Subtype`。赋值顺序本身是策略合同，不得随意重排。

### 5.2 关键派生量

1. `z_aneu_for_classic_ctc`：classic CTC family 使用的恶性核型证据。
2. `z_aneu_for_unresolved`：未定类 CNV+ 池使用的宽松核型证据。
3. `z_dip`：确认或推定二倍体背景。
4. `is_dbl`：doublet soft flag；不是自动丢弃，只有在缺少生物学混合证据时才进入 technical doublet。
5. `any_leuko` / `has_hema_imprint`：白细胞身份和血源 imprint，用于反证或 hybrid 识别。
6. `i_epi`、`i_ne`、`i_sclc_p`、`i_mye`、`i_neu`、`i_lym`、`i_caf`、`i_endo` 等：身份轴阳性向量。

### 5.3 门控顺序

当前分类引擎依次计算以下大类：

1. MDSC：`PMN-MDSC`、`M-MDSC`。
2. 物理聚集/融合：`PLA`、`CAML`、`TIC`、`CHC`。
3. 间质/内皮/巨核：`CAF`、`CF`、`CEC`、`TEC`、`MGK`。
4. CTC family：`mCTC`、`CTM`、`CTC-Cloaked`、`CTC`、`LP-CTC`。
5. CNV+ 未定类：plain unresolved、immune-imprinted unresolved、leukocyte-lineage unresolved、lineage/QC-limited unresolved。
6. 技术/污染：technical doublet、skin/squamous contaminant。
7. 炎症性非 CTC artifact：IFN+ monocyte、innate/inflammasome+ monocyte。
8. Reference-confirmed leukocyte：由 PanLeuko reference 支持的 Numbat/CNV artifact。

### 5.4 赋值优先级

`Final_Subtype` 当前 last-wins 顺序如下，后面的标签可以覆盖前面的标签：

1. `PMN-MDSC (Polymorphonuclear Suppressor)`
2. `M-MDSC (Monocytic Suppressor)`
3. `PLA (Platelet-Leuko Aggregate)`
4. `CAML (Phagocytic Macrophage)`
5. `TIC (Tumor-Immune Cluster)`
6. `CHC (Circulating Hybrid Cell)`
7. `CAF (Cancer Associated Fibroblast)`
8. `CF (Circulating Fibrocyte)`
9. `CEC (Circulating Endothelial Cell)`
10. `TEC (Tumor-derived Endothelial Cell)`
11. `MGK (Megakaryocyte)`
12. `mCTC (Mesenchymal CTC)`
13. `CTM (Circulating Tumor Microemboli)`
14. `CTC-Cloaked (Platelet-Armored CTC)`
15. `CTC (Circulating Tumor Cell)`
16. `LP-CTC (Lineage-Plasticity)`
17. `Tumor-like Unresolved (CNV+)`
18. `Tumor-like Unresolved (CNV+, Immune-Imprinted)`
19. `Tumor-like Unresolved (CNV+, Leukocyte-Lineage)`
20. `Technical Doublet (Discard)`
21. `Skin/Squamous Contaminant (Discard)`
22. `Tumor-like Unresolved (CNV+, Lineage/QC-Limited)`
23. `Inflammatory Monocyte / IFN+ (Non-CTC)`
24. `Inflammatory Monocyte / Innate+ (Non-CTC)`
25. `Reference-Confirmed Leukocyte (Numbat Artifact)`

## 6. CTC family 规则

### 6.1 Classic CTC

Classic CTC 必须同时具备：

1. classic CTC 可消费的 CNV 证据，即 `z_aneu_for_classic_ctc`；
2. epithelial 或 neuroendocrine / SCLC-P 相关身份证据；
3. 不被强白细胞、技术双胞、artifact、canonical neutrophil hard-negative 或 reference leukocyte 规则覆盖；
4. 通过样本内动态阈值，而不是固定 marker 计数。

当前代码中 hard-anchor/panel-coverage 的进一步收紧仍列为 P0 TODO，见 `docs/improvement/todo/todo_20260525.md`。在实现前，本文不把该收紧写成已上线规则。

### 6.2 LP-CTC

LP-CTC 用于保留谱系可塑性或弱 epithelial/NE 身份但有 CNV 支持的候选。LP-CTC 不等价于所有低 epithelial CNV+ 细胞：必须有双证据链，且不能被 reference leukocyte / inflammatory artifact 规则反驳。

### 6.3 mCTC / CTM / CTC-Cloaked

- `mCTC`：以 stromal/plasticity 程序作为肿瘤身份替代轴，但仍需要 CNV 或相当恶性支持。
- `CTM`：描述多细胞肿瘤微团或强 doublet/aggregate 语境中的 tumor compartment，不是单纯 doublet。
- `CTC-Cloaked`：血小板包裹/遮蔽相关 CTC 候选，需要 tumor evidence 与 platelet cloak evidence 同时存在。

## 7. Hybrid、myeloid 和 benign rare 类别

### 7.1 CHC / TIC

CHC/TIC 描述肿瘤-免疫混合状态。它们可以来自双胞/共包裹，也可以来自单体 post-fusion 模式。单体分支要求 CNV 支持、非 doublet、上皮或 NE 弱身份、hema imprint 和 strict leukocyte evidence 的组合。SCLC-Y 不作为单体 hybrid 身份轴。

### 7.2 CAML / PLA

- `CAML`：吞噬性巨噬/肿瘤相关巨噬样候选，必须有 macrophage/myeloid 与 tumor/epithelial 相关证据的组合。
- `PLA`：血小板-白细胞聚集，不计入 malignant CTC。

### 7.3 CAF / CF / CEC / TEC / MGK

这些类别保留为稀有非典型循环细胞类别。CAF/CF 必须有 stromal/CAF imprint 和物理 burden，避免泛 VIM/ACTA2/TAGLN 或 ambient collagen 误召。CEC/TEC 需要 endothelial evidence；TEC 需要额外 tumor/CNV 支持。

### 7.4 MDSC

MDSC 是免疫抑制生态类别，不是恶性类别。`PMN-MDSC` 和 `M-MDSC` 主要供 pan-leuko 与报告解释层消费。

## 8. 炎症性 artifact 和 reference leukocyte 反驳

### 8.1 IFN+ / Innate+ inflammatory monocyte

当 CNV-like signal 主要由 Type-I IFN、inflammasome、TLR 或 innate-immunity 程序驱动，且细胞身份更符合单核/炎症白细胞时，分类为：

- `Inflammatory Monocyte / IFN+ (Non-CTC)`
- `Inflammatory Monocyte / Innate+ (Non-CTC)`

这些细胞从 CTC 和 tumor-like count 中排除，但保留为临床相关炎症信号。

### 8.2 Reference-confirmed leukocyte

若 `PanLeuko_Class` 给出 reference leukocyte 支持，且该细胞不满足 LP-CTC 双证据条，Numbat/CNV 信号被解释为 reference leukocyte artifact，最终标签为：

```text
Reference-Confirmed Leukocyte (Numbat Artifact)
```

多 segment Numbat clone 且 CNV_Z 足够高的细胞可豁免，继续保留为 LP-CTC 候选。

## 9. 细胞级恶性审计分数

该层是 audit-only，不改变 `Final_Subtype`。

```text
CNV_Evidence_Score = adaptive weighted mean(CNV_Z_Score, Numbat_p_cnv, CNV_Evidence_Class weight)
Tumor_Identity_Score = sigmoid(max(epithelial, NE, SCLC-P)); mCTC 用 stromal/plasticity 替代
Blood_Distance_Score = 1 - max(myeloid, lymphoid, neutrophil, immature_neutrophil)
Anti_Evidence_Score = min(0.5*is_dbl + 0.3*has_hema_imprint + 0.5*is_immature_neu, 1)
Cell_Level_Malignancy_Score = clamp(0.35*CNV + 0.30*TumorIdentity + 0.20*BloodDistance - 0.50*AntiEvidence, 0, 1)
```

Tier 规则：

| Tier | 条件 |
|---|---|
| `High` | score >= 0.45，且不被反证压低 |
| `Intermediate` | score >= 0.30 |
| `Low` | score >= 0.10 |
| `Minimal` | score < 0.10 |
| `Blood_Lineage_Favored` | `Anti_Evidence_Score > 0.5` |
| `Not_Evaluable` | 在 scoring universe 内（`z_aneu_for_unresolved` 为真）但 primary evidence 缺失（CNV_Z 与 tumor identity 输入均为空/0） |
| `NA`（不赋 tier） | 不在 scoring universe（`z_aneu_for_unresolved` 为假）；该子集不进入 tier 评估，写出 `NA` 而非 `Not_Evaluable` |

## 10. 反证 detector 当前口径

### 10.1 WBC similarity

WBC similarity 使用健康 WBC IsolationForest ensemble，对可疑细胞生成 `WBC_Similarity_Score`。当前规则：

1. score 越高越像健康 WBC，方向必须由健康 WBC 与 spike-in sanity check 确认。
2. 当前 `weight=0`，只输出 shadow/audit，不进入 `Anti_Evidence_Score`。
3. 低 similarity 不是恶性正证据；最多表示 WBC 反证弱。
4. 若未来激活权重，必须单独形成 V15.x 或 V16 策略变更并跑 benchmark。

### 10.2 Splice ambient

STARsolo Velocyto 和 `detector_splice.R` 的读取层可保留，但 panel-level unspliced fraction 已经 SUNSET。生产配置必须保持：

```yaml
malignancy_detectors:
  splice_ambient:
    enabled: false
```

不得直接把旧 panel-uf 逻辑重新打开作为 CTC 反证。

## 11. 输出文件和 audit

关键输出包括：

- `CNV_Verify_Final_Label_Audit.csv`
- `final_malignant_barcodes.csv`
- `<sid>_cell_evidence_long.csv`
- `strategy_change_audit.jsonl`
- report PDF 中 rare-cell summary、CNV verification、cell-level malignancy audit、pseudobulk diagnostic pages
- metadata 中的 `Final_Subtype`、`Classification_Audit`、`CNV_Evidence_Class`、`CNV_Evidence_Score`、`Tumor_Identity_Score`、`Blood_Distance_Score`、`Anti_Evidence_Score`、`Cell_Level_Malignancy_Score`、`Malignancy_Evidence_Tier`

报告措辞必须克制，使用“consistent with / suggestive of / supported by / not sufficient to conclude”口径，不把 suspicious 或 unresolved 直接写成确诊恶性。

## 12. 当前未完成或未进入生产的事项

| 项目 | 当前状态 | 处理方式 |
|---|---|---|
| epithelial hard anchor、CNV-only 不能单独升格 CTC、小 panel coverage gate | 未完整实现，P0 | 见 `docs/improvement/todo/todo_20260525.md`；必须作为正式策略变更 benchmark |
| `ClassificationState` 全门控纯函数化 | 部分实现 | 构造器已落地，`run_v12_classification()` 仍保留历史整体平移逻辑 |
| `Anti_Evidence_Score` 激活 WBC similarity | 未进入生产 | 需要健康/spike-in 校准和六样本 benchmark |
| splice panel-uf | SUNSET | 不进入生产；只保留 Velocyto 基础设施 |
| PDF/golden 扩展 | 未完成 | 需要增加中间分数和 PDF 页数/大小检查 |

## 13. 验收要求

1. 文档或代码改变任何分类行为前，必须先声明受影响字段和预期方向。
2. 必须跑 `bash scripts/run_benchmark.sh --label <tag>`，至少检查 Status matrix、Deltas-vs-previous 和健康阴性样本。
3. 对 intentionally changed expectations，必须同改 `configs/benchmark_panel.yaml`，不得事后放宽。
4. 对报告结构变更，除 CSV golden 外，还要检查 PDF 页数、文件大小和关键页面是否生成。
5. 对 shadow detector，必须证明 `Final_Subtype` 和 benchmark 关键计数逐字节中性。

## 14. 代码地图

| 功能 | 文件 |
|---|---|
| CNV evidence class 生成 | `R/06_infercnv_scoring.R`, `R/detectors/fusion_cnv.R` |
| detector registry | `R/detectors/contract.R`, `R/detectors/registry.R`, `R/detectors/load_detectors.R` |
| writeback | `R/detectors/writeback.R`, `R/report/load.R` |
| z_aneu 派生与 ClassificationState | `R/classification_state.R`, `R/report/classify/cnv_consumption.R` |
| rare-cell classification engine | `R/report/classify/engine.R` |
| gates | `R/report/classify/gates/*` |
| final subtype assignment | `R/report/classify/subtype_assign.R` |
| inflammatory / reference leukocyte veto | `R/report/classify/vetoes.R`, `R/report/load.R` |
| report PDF | `R/report/pdf/*` |
| benchmark | `docs/benchmark_panel.md`, `configs/benchmark_panel.yaml`, `scripts/run_benchmark.sh` |
