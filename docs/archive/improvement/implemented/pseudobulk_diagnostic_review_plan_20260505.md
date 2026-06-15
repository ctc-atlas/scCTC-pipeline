# Pseudobulk 诊断复核页实施计划

**日期：** 2026-05-05  
**范围：** `R/08_clinical_report.R` 报告层新增审计页；不改变 `Final_Subtype`、`Malignancy_Status` 或任何分类门控  
**目标：** 对疑似 CTC、CNV+ 未解析群体及其他癌症相关稀有群体计算 pseudobulk 画像，并与已筛选出的健康 WBC 参考群进行同页对照，辅助判断 CNV+ 细胞更接近肿瘤、血系伪影、混合态还是未解析状态。

**实施状态说明：** 本版吸收 `pseudobulk_diagnostic_review_plan_v2.md` 中的可实现性修正：局部布尔变量需导出为 audit-only metadata、`Final_Subtype` 必须使用实际完整字符串匹配、pseudobulk 必须优先读取 `RNA/counts`，并将 immature-neutrophil CNV 模式表述为**待验证风险**而非既定分类缺陷。

---

## 1. 背景与动机

V14c 已新增细胞级恶性证据栈，但其设计定位是纯审计层：连续分数和 tier 只用于排序和人工复核，不直接改变终末分类。近期对疑似 immature-neutrophil CNV 假阳性的讨论提示，单细胞层面的 `CNV_Z_Score` 或局部表达 CNV 信号可能受髓系颗粒基因、炎症基因和低复杂度背景影响。

因此，本计划新增一页 **pseudobulk diagnostic review**：

- 把疑似 CTC-family、CNV+ unresolved、CHC/TIC/CAML、CEC/TEC、CAF/CF、MDSC 等癌症相关或癌症邻近群体聚合成组级表达画像。
- 使用现有 pipeline 千辛万苦筛出的健康 WBC 参考群作为背景坐标系，而不是临时从当前样本中粗略抽取“普通 WBC”。
- 在同一页展示肿瘤身份轴、血系/髓系伪影轴、SCLC 表型轴、Hallmark/功能通路轴和 CNV/恶性证据摘要。
- 明确标注为 **audit-only**，用于人工判断和后续策略设计，不用于本轮自动重分类。

---

## 2. 设计原则

1. **报告页只读，不改分类。**  
   新增 PDF/CSV 输出不能改写 `Final_Subtype`、`is_ctc`、`is_lp_ctc`、`z_aneu`、`CNV_Evidence_Class` 等分类结果。允许在 `classify_cells()` 内新增 audit-only metadata 列，把已计算的局部布尔变量导出给报告层使用；这些列不得参与任何门控逻辑。

2. **健康 WBC 参考群作为背景对照。**  
   背景行优先使用 `R/03_fetch_references.R` 已生成的参考群：
   - `Ref_T_Cell`
   - `Ref_B_Cell`
   - `Ref_NK_Cell`
   - `Ref_Monocyte`
   - `Ref_Neutrophil`
   - `Ref_Neutrophil_Resting`
   - `Ref_Neutrophil_DLD_Activated`
   - `Ref_Neutrophil_Immature`

   这些标签来自 `InferCNV_Reference` / `Class`；当使用 pan-leukocyte 总口径时可用 `PanLeuko_Class` 作为补充。若某个参考群细胞数不足，应显式显示 `n_cells` 过低，而不是静默合并或删除。

3. **候选群和背景群分开解释。**  
   候选群用于观察可疑细胞的组级画像；健康 WBC 参考群用于解释背景表达范围。报告文字不得把 pseudobulk 相似性直接等同于细胞来源或恶性结论。

4. **保留小样本不确定性。**  
   稀有群体经常只有 1-5 个细胞。每个 pseudobulk 行必须显示 `n_cells` 和 `total_UMI`，小于建议阈值的行用视觉标记或注释提示“低细胞数，仅供定性参考”。

5. **使用当前样本内可复现数据源。**  
   首版只依赖当前样本已存在的 Seurat object、metadata、AUCell/Hallmark 列、CNV/Numbat 字段和健康 WBC reference labels。跨样本健康 atlas 可作为后续增强，不作为首版依赖。

6. **实现时避免 proxy 口径漂移。**  
   `Immature_Neu_CNV_Suspect` 应优先使用真实导出的 `Is_Immature_Neu_Bool` 与 `Z_Aneu_For_Unresolved_Bool`。不建议用 `Anti_Evidence_Score` 代理 `is_immature_neu`，也不建议手写不完整的 `CNV_Evidence_Class` proxy；若不得不用 proxy，必须与 V14b 的 `z_aneu_for_unresolved` 口径一致：`Confident_CNV`, `Supported_CNV`, `BAF_Only_CNV`, `Expression_Only_CNV`，不得包含 `BAF_Refuted_CNV`。

---

## 3. 分组定义

### 3.1 癌症相关候选群

首版建议生成以下候选 pseudobulk 行。只保留实际有细胞的行，顺序固定，避免按 count 重新排序。

| 组名 | 定义 | 目的 |
|---|---|---|
| `CTC_Family` | `"CTC (Circulating Tumor Cell)"`, `"CTC-Cloaked (Platelet-Armored CTC)"`, `"CTM (Circulating Tumor Microemboli)"`, `"mCTC (Mesenchymal CTC)"`, `"LP-CTC (Lineage-Plasticity)"` | 作为明确肿瘤相关强标签集合 |
| `Classic_CTC` | `"CTC (Circulating Tumor Cell)"`, `"CTC-Cloaked (Platelet-Armored CTC)"` | 观察典型上皮/NE/SCLC 身份 |
| `Plastic_CTC` | `"CTM (Circulating Tumor Microemboli)"`, `"mCTC (Mesenchymal CTC)"`, `"LP-CTC (Lineage-Plasticity)"` | 观察塑性、双胞、血系印记相关 CTC-family |
| `CHC_TIC_CAML` | `"CHC (Circulating Hybrid Cell)"`, `"TIC (Tumor-Immune Cluster)"`, `"CAML (Phagocytic Macrophage)"` | 观察肿瘤-免疫混合/吞噬相关候选 |
| `Tumor_Unresolved_CNV` | `Tumor-like Unresolved (CNV+)` | 观察无明确谱系但 CNV+ 的候选 |
| `Tumor_Unresolved_Immune_Imprinted` | `Tumor-like Unresolved (CNV+, Immune-Imprinted)` | 观察低强度血系印记的 CNV+ 候选 |
| `Tumor_Unresolved_Leukocyte_Lineage` | `Tumor-like Unresolved (CNV+, Leukocyte-Lineage)` | 观察严格白细胞身份但 CNV+ 的候选 |
| `Tumor_Unresolved_QC_Limited` | `Tumor-like Unresolved (CNV+, Lineage/QC-Limited)` | 观察 Numbat tumor-compartment 或 QC 限制候选 |
| `Immature_Neu_CNV_Suspect` | `Z_Aneu_For_Unresolved_Bool` 且 `Is_Immature_Neu_Bool`，不要求已进入 named rare subtype | 专门观察 immature-neutrophil CNV 假阳风险 |
| `MDSC` | `"PMN-MDSC (Polymorphonuclear Suppressor)"`, `"M-MDSC (Monocytic Suppressor)"` | 区分功能性抑制髓系与未成熟粒细胞伪影 |
| `CEC_TEC` | `"CEC (Circulating Endothelial Cell)"`, `"TEC (Tumor-derived Endothelial Cell)"` | 观察内皮轴与血系背景 |
| `CAF_CF` | `"CAF (Cancer Associated Fibroblast)"`, `"CF (Circulating Fibrocyte)"` | 观察基质/纤维细胞轴与血系背景 |

实现时可同时输出更细粒度的子行，但 PDF 首页只放主要行，避免页面过载。

### 3.2 `Final_Subtype` 匹配要求

实现时必须用 `R/08_clinical_report.R` 实际写入 `meta$Final_Subtype` 的完整字符串做 `%in%` 匹配，不使用简写或前缀正则作为主逻辑。原因是同一族群存在多个相近标签，前缀匹配容易在未来新增标签时静默误归组。

实际字符串至少包括：

```text
CTC (Circulating Tumor Cell)
CTC-Cloaked (Platelet-Armored CTC)
CTM (Circulating Tumor Microemboli)
mCTC (Mesenchymal CTC)
LP-CTC (Lineage-Plasticity)
CHC (Circulating Hybrid Cell)
TIC (Tumor-Immune Cluster)
CAML (Phagocytic Macrophage)
PMN-MDSC (Polymorphonuclear Suppressor)
M-MDSC (Monocytic Suppressor)
CAF (Cancer Associated Fibroblast)
CF (Circulating Fibrocyte)
CEC (Circulating Endothelial Cell)
TEC (Tumor-derived Endothelial Cell)
Tumor-like Unresolved (CNV+)
Tumor-like Unresolved (CNV+, Immune-Imprinted)
Tumor-like Unresolved (CNV+, Leukocyte-Lineage)
Tumor-like Unresolved (CNV+, Lineage/QC-Limited)
```

### 3.3 健康 WBC 背景参考群

背景对照行优先取 `Class` / `InferCNV_Reference` 的 `Ref_*` 标签：

| 背景行 | 首选定义 | 备用定义 |
|---|---|---|
| `Healthy_Ref_T` | `Class == Ref_T_Cell` | `PanLeuko_Class == Ref_T_Cell` |
| `Healthy_Ref_B` | `Class == Ref_B_Cell` | `PanLeuko_Class == Ref_B_Cell` |
| `Healthy_Ref_NK` | `Class == Ref_NK_Cell` | `PanLeuko_Class == Ref_NK_Cell` |
| `Healthy_Ref_Monocyte` | `Class == Ref_Monocyte` | `PanLeuko_Class == Ref_Monocyte` |
| `Healthy_Ref_Neutrophil_Resting` | `Class == Ref_Neutrophil_Resting` | `Class == Ref_Neutrophil` |
| `Healthy_Ref_Neutrophil_DLD_Activated` | `Class == Ref_Neutrophil_DLD_Activated` | none |
| `Healthy_Ref_Neutrophil_Immature` | `Class == Ref_Neutrophil_Immature` | `Identity_Immature_Neu` positive within WBC reference cells |

若某样本未启用中性粒三分群，允许退化到单一 `Healthy_Ref_Neutrophil`，并在页面注释中写明“neutrophil split unavailable; using pooled Ref_Neutrophil”。

---

## 4. Pseudobulk 计算方法

### 4.1 输入矩阵

首版使用 `RNA` assay 的 raw counts：

```r
counts <- GetAssayData(sobj, assay = "RNA", layer = "counts")
```

只在当前样本内计算，不读取大型外部 atlas，不复制大矩阵到 Git worktree。注意 `R/08_clinical_report.R` 中现有 `layer_data <- GetAssayData(..., layer = "data")` 是 log-normalized data，不是 raw counts，不能直接作为 pseudobulk counts 输入。

若 `counts` layer 在旧对象中不可用，允许退化到 log-normalized data，但必须：

- 在日志中记录 `counts unavailable; using log-normalized expression for pseudobulk review`。
- 在 PDF 注释中标明该页使用退化表达层。
- 跳过 logCPM 转换，避免对 log-normalized 值重复归一化。

### 4.2 组级表达聚合

对每个 group：

1. 取该组 cell barcodes 与 counts 的交集。
2. raw counts 按基因求和，得到 `gene x group` pseudobulk counts。
3. 计算 `total_UMI`、`n_cells`、`median_nCount_RNA`、`median_nFeature_RNA`。
4. 转换为 logCPM：

```r
group_cpm <- 1e6 * group_counts / pmax(sum(group_counts), 1)
group_logcpm <- log1p(group_cpm)
```

### 4.3 signature scoring

为避免对小 pseudobulk 过度建模，首版使用透明的 gene-set summary，而不是重新训练模型：

```r
score_set <- mean(group_logcpm[present_genes], na.rm = TRUE)
```

每个 signature 同时记录：

- `n_genes_total`
- `n_genes_present`
- `score_logcpm_mean`
- `coverage = n_genes_present / n_genes_total`

当 `coverage < 0.25` 或 `n_genes_present < 2` 时，该 signature 在热图中标记为低可信或置为 `NA`。

### 4.4 背景归一化

为了让候选群和健康 WBC 行可比较，建议输出两套值：

1. **Raw logCPM mean**：保留原始组级表达强度。
2. **Healthy-WBC centered z-like score**：以健康 WBC 参考行作为背景，计算 robust 标准化：

```r
bg_med <- median(scores[healthy_ref_groups], na.rm = TRUE)
bg_mad <- mad(scores[healthy_ref_groups], constant = 1.4826, na.rm = TRUE)
score_bg_z <- (score - bg_med) / pmax(bg_mad, 0.05)
```

PDF 热图优先显示 `score_bg_z`，颜色截断在 `[-3, 3]`；CSV 同时保存 raw 和 centered 两套值。

### 4.5 证据摘要表可直接消费的 metadata

当前 `cls$meta` 中已有以下列，可直接用于 Page 7c 证据摘要表：

| 摘要字段 | metadata 列 |
|---|---|
| CNV 证据类别 | `CNV_Evidence_Class` |
| CNV Z-score | `CNV_Z_Score` |
| 反证据评分 | `Anti_Evidence_Score` |
| 细胞级恶性评分 | `Cell_Level_Malignancy_Score` |
| 恶性证据层级 | `Malignancy_Evidence_Tier` |
| 终末分类 | `Final_Subtype` |
| 参考群标签 | `Class` / `InferCNV_Reference` / `PanLeuko_Class` |

另需新增两个 audit-only 布尔列：

```r
meta$Is_Immature_Neu_Bool       <- is_immature_neu
meta$Z_Aneu_For_Unresolved_Bool <- z_aneu_for_unresolved
```

这两列只服务 Page 7c 的分组与 CSV 输出，不进入任何分类门控、计数口径或 benchmark expectation。

---

## 5. 评分轴与通路集合

### 5.1 身份轴

直接复用 `configs/run_config.yaml::identity_axes` 中的基因集，至少包括：

- `Epithelial`
- `Stromal_CAF`
- `Myeloid`
- `Lymphoid`
- `Neutrophil`
- `Immature_Neu`
- `Hema_Imprint`
- `Endothelial`
- `Platelet`
- `Erythroid`
- `Artifact`
- `SCLC_P`
- `CAF_Imprint`

这些轴用于回答：候选 pseudobulk 是否在组级层面更接近实体瘤身份、血系身份、未成熟粒细胞、内皮或基质。

### 5.2 SCLC / 肿瘤表型轴

复用 `R/07_run_aucell.R::build_aucell_gene_sets()` 中的 SCLC subtype gene sets：

- `SCLC_A`
- `SCLC_N`
- `SCLC_P`
- `SCLC_Y`

注意：`SCLC_Y` 在健康 WBC 中背景较高，仍只能作为表型观察层，不得作为身份门控依据。

### 5.3 Hallmark / 功能通路轴

复用 `R/08_clinical_report.R::profile_hallmarks()` 中的 Hallmark 定义。首版 PDF 不必展示全部列，可优先展示：

- EMT / plasticity
- proliferation
- apoptosis
- hypoxia
- angiogenesis
- inflammation
- immune evasion / antigen presentation
- suppressive myeloid programs

完整矩阵写入 CSV，PDF 只展示高解释价值列。

### 5.4 髓系颗粒与 CNV 伪影诊断轴

新增报告层 signature，不参与分类：

```text
Myeloid_Granule_Burst:
  ELANE, PRTN3, AZU1, MPO, CAMP, DEFA1, DEFA3, DEFA4, LCN2

Inflammatory_S100:
  S100A8, S100A9, LYZ, LST1, CXCL8, IL1B
```

这两组用于解释 expression-CNV 假阳风险。报告措辞应为“consistent with immature-neutrophil / activated-myeloid expression background”，不能直接称为恶性中性粒细胞或 MDSC。

---

## 6. PDF 页面设计

### 6.1 新增页面位置

建议插入到现有 Page 7 / Page 8 之间，命名为：

```text
Page 7c: Pseudobulk diagnostic review against healthy WBC references
```

原因：

- Page 7 / 7b 已处理 CNV 正交验证和 Numbat 摘要。
- 新页承接 CNV 证据后，提供表达身份和背景对照。
- 不干扰 Page 1-4 的核心报告阅读路径。

### 6.2 页面布局

建议 A4/letter 纵向 PDF 页面，三块内容：

1. **主热图：候选群 + 健康 WBC 参考群 x signature score**
   - 行：候选群在上，健康 WBC 背景在下，中间加分隔线。
   - 列分四区：`Identity Axes`、`SCLC Phenotype`、`Hallmark Pathways`、`Artifact Risk`。
   - 填色：healthy-WBC centered score，截断 `[-3, 3]`。

2. **证据摘要表**
   - `group`
   - `n_cells`
   - `total_UMI`
   - `median_CNV_Z`
   - `top_CNV_Evidence_Class`
   - `mean_Anti_Evidence_Score`
   - `mean_Cell_Level_Malignancy_Score`
   - `dominant_Final_Subtype`

3. **解释注释**
   - “Pseudobulk scores are audit-only and do not alter final classification.”
   - “Healthy WBC reference rows are derived from existing `Ref_*` labels selected upstream.”
   - “Small groups should be interpreted cautiously.”

### 6.3 CSV 输出

在样本外部输出目录写入：

```text
{sample_dir}/reports/{sid}_pseudobulk_diagnostic_scores_<timestamp>.csv
{sample_dir}/reports/{sid}_pseudobulk_diagnostic_groups_<timestamp>.csv
```

其中：

- `scores` 文件保存每组每个 signature 的 raw logCPM mean、healthy-WBC centered score、coverage。
- `groups` 文件保存每组细胞数、barcode 列表摘要、CNV/恶性证据摘要。

报告文件必须带 timestamp，避免覆盖旧结果。

---

## 7. 实现步骤

### Phase A：辅助函数

在 `R/08_clinical_report.R` 中新增小型纯函数：

0. **导出 audit-only 布尔列**
   - 在 `classify_cells()` 内、V14c score 写入 metadata 的附近新增：
     ```r
     meta$Is_Immature_Neu_Bool       <- is_immature_neu
     meta$Z_Aneu_For_Unresolved_Bool <- z_aneu_for_unresolved
     ```
   - 这两列不得改变任何已有分类变量。

1. `build_pseudobulk_review_groups(meta)`
   - 输入 metadata 和分类布尔向量。
   - 输出 named list，元素为 group -> barcodes。
   - 同时区分 candidate groups 与 healthy reference groups。
   - 使用完整 `Final_Subtype` 字符串匹配。
   - `Immature_Neu_CNV_Suspect` 使用 `Is_Immature_Neu_Bool & Z_Aneu_For_Unresolved_Bool`。

2. `compute_pseudobulk_counts(sobj, groups)`
   - 从 `RNA/counts` 聚合 pseudobulk counts。
   - 返回 group counts matrix 和 group QC summary。
   - 若 counts layer 不存在，显式退化并标注。

3. `build_pseudobulk_signature_sets(config)`
   - 合并 identity axes、SCLC subtype sets、Hallmark sets、髓系伪影诊断 sets。
   - 对重复 signature 名做显式前缀，例如 `Identity_`, `SCLC_`, `Hallmark_`, `ArtifactRisk_`。

4. `score_pseudobulk_signatures(pb_logcpm, signature_sets, healthy_ref_group_names)`
   - 计算 raw score、coverage 和 healthy-WBC centered score。

5. `plot_pseudobulk_diagnostic_page(scores, group_summary)`
   - 生成 patchwork / ggplot 页面对象。

所有函数必须在组为空、signature genes 不存在、健康参考行不足时显式返回空结果或 warning，不得报错中断整个报告。

### Phase B：接入 PDF

在 `build_report_pdf()` 中：

1. 在 `meta`、`verified_df`、`cls` 已可用后调用 pseudobulk 函数。
2. 如果至少存在一个 candidate group 且至少两个 healthy WBC reference groups，则生成 Page 7c。
3. 如果参考群不足，则输出一个轻量提示页或在日志中记录跳过原因。
4. `pdf()` 写页时把 Page 7c 插入 Page 7b 之后、Page 8 之前。

### Phase C：审计字段与日志

首版不必增加 `classification_complete` benchmark 字段，避免把报告诊断页变成 release gate。应在日志中记录：

- 生成了多少 candidate groups。
- 生成了多少 healthy reference groups。
- 哪些 groups 因 `n_cells == 0` 被跳过。
- 哪些 signature 因 coverage 过低被标记为低可信。
- `Is_Immature_Neu_Bool` / `Z_Aneu_For_Unresolved_Bool` 是否可用；若不可用，跳过 `Immature_Neu_CNV_Suspect` 并记录 warning。

若后续发现该页稳定揭示 FP/FN 模式，再考虑把少数 summary 指标纳入 benchmark。

---

## 8. 验证计划

### 8.1 语法和单样本 report-only 验证

修改 `R/08_clinical_report.R` 后先运行：

```bash
${HOME}/miniconda3/envs/sc_env/bin/Rscript -e 'parse(file="R/08_clinical_report.R")'
```

然后选一个含 immature-neutrophil CNV suspect 的样本，从 report 步骤重跑：

```bash
bash run_samples.sh --samples <sid> --only report
```

检查：

- PDF 新增 Page 7c。
- CSV 写到 `{sample_dir}/reports/`，文件名含 timestamp。
- 页面中出现健康 WBC 参考行，而不是只出现当前候选群。
- 小细胞数组有 `n_cells` 提示。

### 8.2 目标样本人工检查

对疑似 11 个 immature-neutrophil CNV 细胞，重点看：

- `Immature_Neu`、`Myeloid_Granule_Burst`、`Inflammatory_S100` 是否高于健康参考中性粒背景。
- `Epithelial`、`NE`、`SCLC_P`、SCLC subtype 表型是否弱或缺失。
- `mean_Anti_Evidence_Score` 是否高。
- `median_CNV_Z` 是否高但表达身份明显偏血系。

若该组表现为强髓系颗粒/防御素/S100 背景、弱肿瘤身份，则支持后续做 InferCNV-only gene exclusion 消融实验，但仍不直接自动改标签。

同时检查该组是否确实由 `Is_Immature_Neu_Bool & Z_Aneu_For_Unresolved_Bool` 定义，而不是由 `Anti_Evidence_Score` 或 doublet proxy 间接推断。

### 8.3 六样本 benchmark

新增报告页本身不改变分类，因此首轮可从 report 步骤跑 benchmark，验证不破坏 PDF/CSV 生成：

```bash
bash scripts/run_benchmark.sh --from report --label pseudobulk_review_page_round1
```

通过标准：

- `classification_complete` 原有核心计数字段不应改变。
- 六样本报告均能生成或明确跳过该页。
- 健康阴性样本中健康 WBC 参考行完整，候选肿瘤行应为空或极少。
- spike-in 样本中 spike/tumor candidate 行应在 epithelial / tumor axes 上高于健康 WBC 背景。

若后续把 pseudobulk 结果用于改变门控、CNV 消费或 expectation bounds，则必须升级为正式分类策略变更，并按 `docs/benchmark_panel.md` 从相应上游步骤重跑。

### 8.4 待验证风险，不作为本计划内补丁

Page 7c 可能揭示以下风险模式：

- classic CTC 通道中存在 `Is_Immature_Neu_Bool == TRUE` 且 pseudobulk 强髓系颗粒背景的细胞。
- `Tumor-like Unresolved (CNV+, Immune-Imprinted)` 中存在强 `Immature_Neu` / `Myeloid_Granule_Burst` / `Inflammatory_S100` 的细胞。

这些应记录为**待验证风险**。是否在未来 V14d 中给 `is_ctc_base` 或 unresolved immune-imprinted gate 增加 `!is_immature_neu`，必须另起策略变更、更新 strategy doc，并通过六样本 benchmark 证明不会误伤真实 CTC-family 或 spike-in recovery。

---

## 9. 风险与缓解

| 风险 | 说明 | 缓解 |
|---|---|---|
| 小群体 pseudobulk 不稳定 | 1-2 个细胞的表达和 dropout 随机性高 | 显示 `n_cells` / `total_UMI`，低细胞数只作定性参考 |
| 健康参考群不足 | 某些样本缺少 NK 或中性粒拆分子群 | 显式显示缺失；允许 pooled `Ref_Neutrophil` 备用 |
| signature coverage 低 | 部分基因不在矩阵或 dropout 严重 | 输出 coverage，低 coverage 不上色或加低可信标记 |
| 报告页被误读为自动分类 | 热图相似性可能被过度解释 | 标题和注释写明 audit-only，不改 `Final_Subtype` |
| 运行时间增加 | 直接对全矩阵重复计算可能慢 | 只聚合少量 groups；复用 counts；避免重复读大对象 |
| 与 AUCell 分数语义混淆 | pseudobulk logCPM mean 与单细胞 AUCell 不同 | 页面和 CSV 字段命名使用 `Pseudobulk_` 前缀 |
| 局部变量不可见 | `is_immature_neu` / `z_aneu_for_unresolved` 原本不在 `cls$meta` 中 | 导出 audit-only 布尔列，不用不完整 proxy |
| proxy 口径错误 | 手写 `CNV_Evidence_Class` proxy 可能误含 `BAF_Refuted_CNV` 或漏掉 `Confident_CNV` | 优先使用真实布尔列；如需 proxy，严格对齐 V14b unresolved 口径 |
| 把待验证风险写成既定缺陷 | 过早把 classic CTC 或 unresolved gate 改成硬排除会增加 FN 风险 | 本计划只观测，不改门控；V14d 另行验证 |

---

## 10. 首版完成标准

1. `R/08_clinical_report.R` parse 通过。
2. 单样本 report-only 能生成含 Page 7c 的 PDF。
3. Page 7c 至少包含候选群、健康 WBC 参考群、signature heatmap 和 group evidence summary。
4. 输出 timestamped CSV，不覆盖旧报告。
5. `scripts/run_benchmark.sh --from report --label pseudobulk_review_page_round1` 能跑完；分类计数字段无非预期变化。
6. `classify_cells()` 导出 `Is_Immature_Neu_Bool` 与 `Z_Aneu_For_Unresolved_Bool`，且二者不参与任何分类门控。
7. 目标样本重跑 report 后，`Immature_Neu_CNV_Suspect` 组在 Page 7c 中可见，且其定义来自真实 audit-only 布尔列。
8. 文档和代码同步更新；若后续让 pseudobulk 影响门控，必须另起 V14d 策略文档并跑完整分类策略 benchmark。
