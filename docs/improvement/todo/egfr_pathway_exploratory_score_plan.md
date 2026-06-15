# EGFR Pathway Exploratory Score Plan

本文档定义一个用于 DLD-chip scRNA-seq 患者样本的 **EGFR 通路探索性评分表**。目标是从已完成的单样本分析结果中提取 EGFR/ERBB 轴及其下游转录反应线索，用于报告中的“间接通路状态”描述。

本文档不改变稀有细胞分类策略，不改变 CTC / LP-CTC / CNV+ tumor-like 的判定逻辑，也不作为 EGFR 突变阳性或阴性的分子检测结论。

## 1. 适用范围

适用场景：

- 已有 `*_normalized.rds`、`*_Verified_Rare_Cells_R.csv`、`*_final_malignant_barcodes.csv` 的患者样本。
- 需要在 CTC、LP-CTC、CNV+ tumor-like、CAF/CEC/TEC 和 WBC 参照之间比较 EGFR 通路表达状态。
- 需要为报告生成一个可复查的 CSV/Markdown 表，而不是修改 pipeline 分类规则。

不适用场景：

- 直接判断 EGFR L858R、exon 19 deletion、T790M、G719X、L861Q 等突变状态。
- 替代临床 DNA NGS、ctDNA 或胸水细胞块/组织靶向 panel。
- 作为治疗用药依据。

## 2. 核心原则

1. **只做探索性表达层分析**：输出使用 `observed / suggestive / not sufficient to conclude` 等克制表述。
2. **保留单样本边界**：每个样本独立计算，再在患者层面汇总；不把样本混成一个背景池。
3. **按细胞类别分层**：classic CTC、LP-CTC、CNV+ tumor-like、CAF/CF、CEC/TEC、WBC reference 分开输出。
4. **以 WBC 和非肿瘤稀有群体作背景参照**：FOS/JUN/DUSP 等即时早期基因受炎症、应激和 DLD-chip 处理影响，必须和 WBC/CEC/CAF 背景对照解读。
5. **不从通路活化反推突变**：EGFR 通路活化可由配体、自分泌、拷贝数、炎症、间皮/基质环境或应激引起。

## 3. 输入文件

每个样本需要：

| 文件 | 用途 |
|---|---|
| `{sample_dir}/processed/{sid}_normalized.rds` | Seurat 对象，读取 RNA `data` 层表达 |
| `{sample_dir}/processed/{sid}_Verified_Rare_Cells_R.csv` | 稀有细胞类别、CNV 验证状态、Numbat 信息 |
| `{sample_dir}/processed/{sid}_final_malignant_barcodes.csv` | CNV evidence class、表达 CNV/BAF CNV 状态 |
| `{sample_dir}/numbat/clone_post_*.tsv` | 可选；标注 Numbat tumor/normal 和 clone |
| `{sample_dir}/numbat/segs_consensus_*.tsv` | 可选；记录 EGFR 所在 chr7 是否存在 CNV 线索 |

推荐通过命令行传入：

```bash
Rscript scripts/ops/score_egfr_pathway_exploratory.R \
  --samples RM260417-1,RM260417-2,RM260417-3,RM260417-4 \
  --base_dir /path/to/scRNA-results \
  --out_dir /path/to/scRNA-results/_review_tables \
  --patient_id PT_RM260417
```

## 4. 细胞分组

建议固定以下分组和顺序。输出表、图和 Markdown 说明都应使用同一顺序，零细胞分组可省略。

| 分组 | 来源 |
|---|---|
| `Classic_CTC` | `Final_Subtype == "CTC (Circulating Tumor Cell)"` 且 `CNV_Verify_Status == "Verified_Tumor"` |
| `LP_CTC` | `Final_Subtype` 包含 `LP-CTC` 且 `CNV_Verify_Status == "Verified_Tumor"` |
| `mCTC` | `Final_Subtype` 包含 `mCTC` 且 `CNV_Verify_Status == "Verified_Tumor"` |
| `Tumor_Unresolved_CNV` | `Final_Subtype` 包含 `Tumor-like Unresolved` 且 `CNV_Verify_Status == "Verified_Tumor"` |
| `TEC` | `Final_Subtype` 包含 `TEC` |
| `CAF_CF` | `Final_Subtype` 包含 `CAF` 或 `CF` |
| `CEC` | `Final_Subtype` 包含 `CEC`，用于背景/血管内皮对照 |
| `CAML_CHC_TIC` | CAML、CHC、TIC 等混合/吞噬相关稀有群体 |
| `WBC_Reference` | `PanLeuko_Class` 或 `Class` 中的 clean Ref_* 白细胞 |

患者层面另设两个聚合分组：

- `CTC_Family = Classic_CTC + LP_CTC + mCTC`
- `Tumorish_All = CTC_Family + Tumor_Unresolved_CNV + TEC`

聚合分组只用于汇总，不替代原始分组。

## 5. Signature 设计

### 5.1 EGFR/ERBB 受体和配体轴

目的：判断肿瘤细胞是否表达 EGFR/ERBB 受体，以及是否伴随配体环境。

```text
EGFR, ERBB2, ERBB3, ERBB4,
AREG, EREG, HBEGF, TGFA, BTC, NRG1
```

解释要点：

- `EGFR`、`ERBB2/3` 在 CTC 中可见，提示该轴有表达基础。
- `AREG/EREG/HBEGF` 在 WBC、CEC、CAF 中也可能较高，不能单独解释为肿瘤内在 EGFR 激活。

### 5.2 MAPK/ERK feedback 轴

目的：捕捉 EGFR 下游 MAPK/ERK 反应，但需高度注意应激背景。

```text
DUSP4, DUSP5, DUSP6,
SPRY1, SPRY2, SPRY4,
ETV4, ETV5,
EGR1, FOS, FOSB, JUN, JUNB, MYC
```

解释要点：

- `DUSP6/SPRY2/ETV4/ETV5` 比 `FOS/JUN` 更接近 MAPK feedback 解释。
- `FOS/JUN/EGR1` 是即时早期/应激基因，必须与 WBC 和 CEC/CAF 背景比较。
- 若 CTC 中 MAPK feedback 高于 WBC、CEC、CAF，才可写为“提示 EGFR/MAPK 轴活化线索”。

### 5.3 PI3K-AKT-mTOR 轴

目的：记录 EGFR 另一主要下游轴的转录层线索。

```text
PIK3CA, PIK3CB, PIK3R1,
AKT1, AKT2,
MTOR, RPS6KB1, EIF4EBP1,
SGK1, FOXO3, GSK3B
```

解释要点：

- 该轴许多基因是基础表达基因，动态范围可能小。
- 单独升高不足以提示 EGFR 突变。

### 5.4 肺腺癌/上皮响应轴

目的：辅助区分 EGFR 通路信号是否出现在真正上皮/肺腺癌样 CTC 中，而不是间皮/基质背景。

```text
EPCAM, KRT8, KRT18, KRT19, KRT7,
MUC1, CLDN3, CLDN4, CLDN7,
CEACAM6, NKX2-1, NAPSA
```

解释要点：

- 该轴高且 EGFR/MAPK 线索同步出现在 `Classic_CTC` 时，才更支持“肿瘤细胞内 EGFR 轴表达”。
- CAF/间皮样细胞中 EGFR 高不能等价为肿瘤驱动通路。

### 5.5 应激/炎症干扰轴

目的：标记可能污染 EGFR/MAPK 解释的应激和炎症背景。

```text
FOS, JUN, JUNB, EGR1, ATF3, IER2, KLF6, NFKBIA,
IL1B, CXCL8, S100A8, S100A9
```

解释要点：

- 若应激/炎症轴在 WBC、CEC/TEC 或 CAF/CF 中同样高，EGFR/MAPK 评分需降级解释。
- DLD-chip 样本常见中性粒和炎症背景，不能忽略。

## 6. 评分方法

### 6.1 单细胞 signature score

推荐先使用简单、可复查的 log-normalized mean score：

```r
score_cell = mean(log_normalized_expression[genes_present, cell])
```

同时记录：

- `genes_total`
- `genes_present`
- `genes_detected_in_group`
- `coverage = genes_present / genes_total`
- `pct_cells_any_gene`

后续可选增加 UCell/AUCell score，但第一版表格建议用 mean score，便于复查。

### 6.2 组水平汇总

每个 `sample_id × group × signature` 输出：

- `n_cells`
- `mean_score`
- `median_score`
- `q75_score`
- `pct_cells_score_gt0`
- `coverage`
- `wbc_centered_delta = mean_score(group) - mean_score(WBC_Reference)`
- `wbc_centered_z = (mean_score(group) - mean_score(WBC_Reference)) / MAD(WBC single-cell score)`

若 WBC reference 太少或 MAD 为 0：

- `wbc_centered_z = NA`
- `interpretation_flag` 加 `insufficient_wbc_background`

### 6.3 背景扣除层级

每个样本内优先使用：

1. `WBC_Reference`
2. `CEC` 和 `CAF_CF` 作为非 CTC 稀有细胞背景
3. 患者层面 pooled background 仅作为辅助，不替代单样本背景

患者层面汇总时，使用样本内 delta 后再求中位数：

```text
patient_delta_median = median(sample_level_wbc_centered_delta)
```

不要先把所有细胞混起来再算一个全局 delta。

## 7. EGFR 通路线索分级

分级只用于报告解释，不进入分类策略。

| 等级 | 条件 | 推荐表述 |
|---|---|---|
| `not_evaluable` | CTC-family < 3 个细胞或 signature coverage < 0.3 | 当前样本不适合评估 |
| `no_clear_activation` | EGFR/ERBB 与 MAPK/ERK 均不高于 WBC/非肿瘤稀有背景 | 未见明确 EGFR 通路活化转录线索 |
| `receptor_expression_only` | EGFR/ERBB 受体表达高，但 MAPK/ERK feedback 不高 | 可见 EGFR/ERBB 表达基础，但未见一致下游活化 |
| `possible_downstream_activation` | EGFR/ERBB 或配体轴高，MAPK/ERK feedback 高于 WBC，且应激轴不显著同步升高 | 可见 EGFR/MAPK 轴活化线索，仍不能反推 EGFR 突变 |
| `confounded_by_stress_or_microenvironment` | MAPK/ERK 高，但 WBC/CEC/CAF 的 Stress_IEG 或炎症轴同样高 | 通路信号受应激/炎症/微环境背景影响，需谨慎 |

严禁输出：

- `EGFR mutated`
- `EGFR mutation positive`
- `EGFR wild-type`
- `EGFR mutation negative`

除非有独立 DNA/RNA variant 证据支持。

## 8. 输出文件

输出目录建议：

```text
/path/to/scRNA-results/_review_tables/
```

文件命名：

```text
{patient_id}_EGFR_pathway_exploratory_scores_{timestamp}.csv
{patient_id}_EGFR_pathway_group_gene_summary_{timestamp}.csv
{patient_id}_EGFR_pathway_interpretation_{timestamp}.md
```

### 8.1 主评分表

`EGFR_pathway_exploratory_scores.csv`

| 列 | 含义 |
|---|---|
| `patient_id` | 患者 ID |
| `sample_id` | 样本 ID |
| `group` | 细胞分组 |
| `n_cells` | 该组细胞数 |
| `signature` | signature 名称 |
| `genes_total` | signature 原始基因数 |
| `genes_present` | 数据中存在的基因数 |
| `coverage` | `genes_present / genes_total` |
| `mean_score` | 组内平均 signature score |
| `median_score` | 组内中位数 |
| `q75_score` | 组内 75 分位数 |
| `pct_cells_score_gt0` | 任一 signature gene 表达的细胞比例 |
| `wbc_mean_score` | 同样本 WBC reference 平均 score |
| `wbc_centered_delta` | 相对 WBC 差值 |
| `wbc_centered_z` | 相对 WBC robust z |
| `stress_confounded` | 是否受应激/炎症背景干扰 |
| `interpretation_class` | 第 7 节分级 |

### 8.2 基因级摘要表

`EGFR_pathway_group_gene_summary.csv`

| 列 | 含义 |
|---|---|
| `patient_id` | 患者 ID |
| `sample_id` | 样本 ID |
| `group` | 细胞分组 |
| `gene` | 基因名 |
| `mean_log_expr` | 组内平均 log 表达 |
| `pct_expr` | 表达该基因的细胞比例 |
| `wbc_mean_log_expr` | WBC reference 平均 log 表达 |
| `delta_vs_wbc` | 相对 WBC 差值 |

重点基因：

```text
EGFR, ERBB2, ERBB3, AREG, EREG, HBEGF,
DUSP6, SPRY2, ETV4, ETV5, FOS, JUN, MYC,
EPCAM, KRT19, CLDN4, CEACAM6, NKX2-1, NAPSA
```

### 8.3 Markdown 解读

`EGFR_pathway_interpretation.md` 至少包含：

1. 样本和细胞数概览
2. CTC-family EGFR/ERBB 表达情况
3. MAPK/ERK feedback 是否高于 WBC 和非肿瘤稀有背景
4. Stress/IEG 或炎症背景是否干扰解释
5. EGFR 通路线索分级
6. 限制和建议的正交验证

## 9. RM260417 四样本的预期解读模板

针对 `PT_RM260417` 这类四样本胸水患者分析，建议采用以下模板：

```text
四个样本中，classic CTC 可见不同程度 EGFR/ERBB 轴表达，其中 RM260417-1 的 classic CTC 中 EGFR 表达较明显。MAPK/ERK feedback 轴未呈现跨样本一致、明确高于 WBC/非肿瘤稀有背景的模式；FOS/JUN/DUSP6 等基因在 WBC、CEC/TEC 或 CAF/CF 中亦可见，提示该层信号可能受炎症、应激或胸水微环境影响。整体可表述为存在 EGFR/ERBB 表达基础，但当前 scRNA 表达层证据不足以支持 EGFR 突变状态判断。
```

若正式评分表支持更强信号，可改为：

```text
在 CTC-family 中观察到 EGFR/ERBB 表达及 MAPK/ERK feedback 线索，且高于同样本 WBC 背景；该结果提示 EGFR/MAPK 轴活化可能性，但不能反推 EGFR 突变，仍需 DNA NGS、ctDNA 或靶向 RNA/DNA 变异检测确认。
```

## 10. 质量控制和解释限制

必须在 Markdown 解读中列出：

- scRNA 3' 数据对 EGFR hotspot SNV/indel 覆盖不足。
- EGFR pathway score 是转录状态，不是变异调用。
- FOS/JUN/EGR/DUSP 等基因受应激、炎症、样本处理和 DLD-chip 富集背景影响。
- CAF/间皮样细胞中 EGFR 高表达可能反映胸水微环境，不代表肿瘤细胞 EGFR driver。
- CNV/Numbat 支持肿瘤细胞身份，但不能识别 EGFR SNV/indel。
- 阴性表达结果不能排除 EGFR 突变。

## 11. 推荐实现步骤

1. 新建 `scripts/ops/score_egfr_pathway_exploratory.R`。
2. 支持 `--samples`、`--base_dir`、`--out_dir`、`--patient_id`、`--timestamp` 参数。
3. 对每个样本读取 Seurat 对象和 rare-cell 表。
4. 构建第 4 节分组，跳过零细胞分组。
5. 对每个 signature 计算单细胞 score 和组水平统计。
6. 计算 WBC-centered delta/z。
7. 输出主评分表、基因级摘要表和 Markdown 解读。
8. 可选增加 PDF/PNG 图：
   - CTC-family vs WBC 的 EGFR/MAPK dotplot
   - 每样本 CTC-family 的 EGFR/MAPK/Stress 三轴条形图
   - EGFR、DUSP6、SPRY2、FOS/JUN 的 group-level dotplot

## 12. 验证检查

实现后至少运行：

```bash
${HOME}/miniconda3/envs/sc_env/bin/Rscript -e 'parse(file="scripts/ops/score_egfr_pathway_exploratory.R")'
```

对 `PT_RM260417` 运行后检查：

- 每个样本的 `Classic_CTC` 数量与 `*_Verified_Rare_Cells_R.csv` 一致。
- `WBC_Reference` 细胞数非零。
- `coverage` 低于 0.3 的 signature 不参与强解释。
- 输出 Markdown 中没有 EGFR 突变阳性/阴性表述。
- 输出文件带时间戳，不覆盖旧结果。

## 13. 与现有策略的关系

该评分表属于报告辅助层，不属于以下内容：

- rare-cell 分类 gate
- CNV verification
- benchmark expectation
- EGFR mutation caller
- 治疗推荐模块

因此添加该表本身不要求修改 `docs/rare_cell_strategy_v15.md` 或运行六样本分类 benchmark。若未来把 EGFR pathway score 纳入 CTC/分型/治疗相关判定，则必须同步更新策略文档、代码和 benchmark 期望。
