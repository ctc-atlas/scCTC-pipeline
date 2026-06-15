# R/08 临床报告输出简化建议 — 2026-05-17

**范围**: `R/08_clinical_report.R` 的报告输出层、技术附录层和机器可读审计出口。  
**状态**: 建议稿。本文不改变任何 rare-cell 分类门控、阈值、benchmark expectation 或 audit 字段语义。  
**依据**: 对 `/path/to/scRNA-results/*/reports/` 中每个样本目录最新 PDF 的实际抽查，以及对应 `_strategy_audit/<sid>/strategy_change_audit.jsonl` 和 `*_pseudobulk_diagnostic_*.csv` 的对照检查。

---

## 1. 背景

`R/08_clinical_report.R` 目前已经同时承担以下责任:

1. 读取样本对象和 CNV / Numbat 结果。
2. 执行 rare-cell 终末分类。
3. 写入 `classification_complete` benchmark audit。
4. 计算 hallmark、cell-level malignancy evidence 和 pseudobulk diagnostic review。
5. 输出临床 PDF。
6. 在同一 PDF 中渲染 CNV、Numbat、pseudobulk、完整门控解释和多种技术审计页。

这导致当前 PDF 更接近一个 development/debug bundle，而不是面向医生、PI 或项目负责人第一眼阅读的临床式摘要报告。报告内容本身有价值，但读者层级混在一起，造成主报告变长、重点被稀释、对照样本也显得像复杂病例报告。

---

## 2. 实际输出观察

### 2.1 最新 PDF 的页数分布

按每个样本目录只保留最新 `reports/report_*.pdf`，并只统计 2026-05-17 当天这一轮主报告:

| 页数 | 样本数 |
|---:|---:|
| 6 | 21 |
| 11 | 6 |
| 12 | 41 |
| **合计** | **68** |

即 68 个最新主报告中，47 个为 11-12 页，只有 21 个为 6 页。主报告变长不是偶发现象，而是只要触发 CNV / Numbat / pseudobulk 等附加层，就稳定膨胀到 11-12 页。

### 2.2 典型样本

| 样本 | 最新 PDF | 页数 | 大小 | 触发信号 |
|---|---|---:|---:|---|
| `RM260414-4` | `report_Patient_Xingeyuan_PT_RM260414_20260517_153130.pdf` | 12 | 25M | Numbat 已运行、CNV segment 明细、pseudobulk diagnostic、多个 unresolved / artifact bucket |
| `CTC-20260101-1` | `report_Patient_Dapu_NSCLC_Dapu_20260101-1_20260517_150518.pdf` | 12 | 15M | 大量 CTC family、LP-CTC、Tumor_Unresolved、pseudobulk diagnostic |
| `WBC-20250724-1` | `report_Control_Xingeyuan_HD_Xingeyuan_20250724-1_20260517_151811.pdf` | 12 | 27M | spike-in / CNV / pseudobulk 信息量很大，控制样本也进入长报告形态 |
| `CTC_20260103_1_xingeyuan` | `report_Patient_Xingeyuan_BC_Xingeyuan_20260103-1_20260517_151758.pdf` | 6 | 5.2M | Numbat 未运行，技术附加页较少 |

### 2.3 具体膨胀来源

当前 11-12 页版本通常包含:

1. 主标题页、稀有细胞总览和计数表。
2. 完整分类 criteria reference table。
3. Hallmark / antigen / marker expression panels。
4. CTC-family CNV heatmap。
5. Z-score 和 hallmark activation page。
6. cell-level malignancy evidence audit page。
7. 单细胞级 identity / pathway table。
8. CNV orthogonal verification page。
9. Numbat clone summary page。
10. Numbat segment details page。
11. final CNV heatmap page。
12. pseudobulk diagnostic review page。

这些页面并非都应该消失，但不应该全部默认进入同一份主 PDF。

---

## 3. 核心判断

当前 report 失控的根因不是 rare-cell 类别太多，而是三类输出混在同一个文件:

| 输出类型 | 目标读者 | 当前位置 | 问题 |
|---|---|---|---|
| 临床式摘要 | 医生、PI、项目负责人 | 主 PDF | 被技术审计页稀释 |
| 技术复核材料 | 算法开发、人工复核、疑难样本 review | 主 PDF 后半部分 | 信息很有用，但默认出现导致报告过长 |
| 机器可读审计 | benchmark、策略回归、纵向比较 | JSONL / CSV，部分又被渲染进 PDF | PDF 和 audit 职责重复 |

尤其是 pseudobulk diagnostic、Numbat segment details 和完整 criteria table，它们更像技术附录或审计证据，不适合作为每个样本主报告的默认正文。

---

## 4. 推荐输出形态

### 4.1 固定短版主报告

新增或重构为:

```text
<sample_id>_clinical_report_<timestamp>.pdf
```

建议固定 4-6 页，不随技术复核内容无限增长。

推荐页面:

| 页 | 内容 | 保留理由 |
|---:|---|---|
| 1 | 样本信息、QC 摘要、稀有细胞总览、关键 flags | 第一眼判断样本状态 |
| 2 | rare-cell findings：CTC family、LP-CTC、unresolved、CEC/TEC、CAML/CHC/TIC 等非零类别 | 主生物结论 |
| 3 | malignancy evidence summary：CNV 证据层级、肿瘤身份证据、血系反证据、Numbat 是否支持 | 证据链摘要，而不是完整技术细节 |
| 4 | immune / inflammation / artifact context：DLD-activated neutrophil-like、IFN/innate/ref-leuko 等 | 避免误读 CNV artifact 和 inflammatory background |
| 5 | 关键图: 只放 1-2 张最有解释力的图，例如 rare-cell count + CNV evidence tier summary | 控制图量 |
| 6 | limitations / caveats / follow-up notes | 医学式解释和不确定性 |

主报告页数应由模板固定，而不是由所有可用技术模块自动追加。

### 4.2 技术附录 PDF

新增:

```text
<sample_id>_technical_appendix_<timestamp>.pdf
```

进入附录的内容:

1. 完整 classification criteria reference table。
2. Numbat clone summary。
3. Numbat chromosome segment details。
4. CNV orthogonal verification bar / jitter / heatmap。
5. pseudobulk diagnostic heatmap。
6. cell-level identity and pathway table。
7. full hallmark / antigen panels。

这些页面仍然可以保留原有信息密度，但从主报告中移出。

### 4.3 机器可读报告包

新增或规范化:

```text
<sample_id>_report_summary_<timestamp>.json
<sample_id>_report_summary_<timestamp>.csv
```

建议从现有 `classification_complete` audit 和 report-time derived summaries 中生成一个轻量 report model，至少包括:

1. `sample_info`
2. `qc_summary`
3. `category_counts`
4. `rare_cell_findings`
5. `cnv_evidence_summary`
6. `numbat_summary`
7. `pseudobulk_review_summary`
8. `warnings`
9. `appendix_artifacts`

PDF renderer 只消费这个 model，不再在渲染过程中反复读取 InferCNV、Numbat、pseudobulk 文件并现场决定报告结构。

---

## 5. 页面分流建议

| 当前内容 | 建议归属 | 说明 |
|---|---|---|
| 稀有细胞总览 bar chart + compact count table | 主报告 | 但压缩成一个 reader-facing summary |
| 完整分类判据 reference table | 技术附录 | 主报告只保留关键类别的短证据解释 |
| Hallmark heatmap / antigen profile | 技术附录，主报告只保留异常摘要 | 全量 panel 对主读者过密 |
| CTC-family CNV heatmap | 条件进入主报告；默认进附录 | 仅当 CTC/LP-CTC/CTM 明确存在且为核心结论时进主报告 |
| cell-level malignancy evidence audit page | 技术附录 + JSON/CSV | 主报告只展示 tier 计数和解释 |
| 单细胞级 identity/pathway table | 技术附录或 CSV | 不应默认进入主报告正文 |
| CNV orthogonal verification summary | 主报告放一行/小表；完整图进附录 | 保留结论，减少技术图负担 |
| Numbat clone summary | 主报告放状态摘要；完整 clone/segment 进附录 | `numbat_ran`, tumor cells, clone count, segment count 足够主读者第一眼判断 |
| Numbat segment details | 技术附录 | 典型人工复核材料 |
| final CNV heatmap | 技术附录；疑难病例可提升到主报告 | 默认不应让控制样本报告膨胀 |
| pseudobulk diagnostic review | 技术附录 + CSV | 本质是 audit-only diagnostic view，不改变 final classification |

---

## 6. 样本类型模板

### 6.1 患者 / CTC 样本

主报告重点:

1. 是否有 CTC family / LP-CTC / CTM / mCTC。
2. 是否有 CNV-backed unresolved tumor-like pool。
3. 是否有混杂来源: inflammatory monocyte, ref-leuko, immature-neutrophil clone context, DLD-activated neutrophil-like background。
4. 证据强度分层，而不是只展示最终类别数。

### 6.2 健康对照 / WBC 样本

主报告重点应不同:

1. 是否有 unexpected suspicious rare-cell calls。
2. 是否主要为 CNV artifact / inflammatory / ref-leuko background。
3. 是否需要人工复核或仅作为 benchmark / control context。

健康对照不应默认生成与患者样本相同的 12 页病例式主报告。对照样本更适合 3-4 页主报告 + 技术附录。

### 6.3 Spike-in 样本

主报告重点:

1. spike-in recovery。
2. false-negative 风险。
3. cell line identity 是否与预期一致。
4. 与 HD 背景的差异。

Spike-in 可保留更多技术页，但仍建议放入技术附录，而不是主报告正文。

---

## 7. 推荐实现顺序

### Phase 1: 不改变结果，只分流输出

1. 保留现有 `classification_complete` audit 字段不变。
2. 在 `build_report_pdf()` 前构造 `report_model`。
3. 将现有 PDF 输出拆成:
   - `clinical_report`
   - `technical_appendix`
4. 暂时复用现有图表代码，只改变默认归属。

验证标准:

1. 每个样本仍有完整技术信息可追溯。
2. 主报告固定 4-6 页。
3. `classification_complete` audit 与 benchmark summarizer 不受影响。
4. 同一批 68 样本重新生成报告后，主 PDF 页数分布不再随 Numbat / pseudobulk 自动扩张。

### Phase 2: 抽出 category registry

将类别 key、中文名、英文名、缩写、颜色、排序、是否主报告显示、是否 appendix-only 集中定义。避免目前在 `build_report_pdf()` 内部分散维护:

```r
category_registry <- data.frame(
  key = ...,
  final_subtype = ...,
  label_cn = ...,
  label_en = ...,
  color = ...,
  canonical_order = ...,
  show_in_clinical = ...,
  show_in_appendix = ...
)
```

这样可以同时服务:

1. Page 1 count table。
2. 所有 figure legend。
3. audit summary。
4. CSV / JSON report model。
5. future HTML / Quarto renderer。

### Phase 3: 抽出 renderer

建议最终拆分为:

```text
R/08_clinical_report.R              # orchestrator + classification_complete audit
R/report_model.R                    # build_report_model()
R/report_render_clinical_pdf.R      # render_clinical_report_pdf()
R/report_render_technical_pdf.R     # render_technical_appendix_pdf()
R/report_categories.R               # category registry
R/report_pseudobulk_appendix.R      # pseudobulk diagnostic outputs
```

若暂时不想新增太多文件，也可以先在 `R/08_clinical_report.R` 内部按函数拆分，等行为稳定后再搬文件。

---

## 8. 报告语言调整

主报告建议统一使用 restrained medical language:

| 当前倾向 | 建议替换 |
|---|---|
| 高致死度 CTC | CNV-supported CTC-family cells / CNV 支持的 CTC-family 细胞 |
| 强效致瘤激增 | elevated suppressive / inflammatory program |
| 精准驱逐 | classified as likely artifact / excluded from CTC count |
| Credentialing Dossier | CNV evidence review |
| 全解剖 CNV 热图 | genome-wide CNV heatmap |
| 静默挂起 / 静默退出 | not generated because input criteria were not met |

技术附录可以保留更详细的方法解释，但同样应避免过强、戏剧化或法律/裁判式措辞。

---

## 9. 与 benchmark / docs-code contract 的关系

本文建议优先做报告层重构，不改变分类门控时:

1. 不应改变 `Final_Subtype`。
2. 不应改变 `classification_complete` 字段值。
3. 不应改变 `configs/benchmark_panel.yaml::benchmark_expectations`。
4. 仍建议至少跑一次 `scripts/run_benchmark.sh --from report --label report_split_smoke`，确认报告拆分没有影响 audit 抽取。

如果后续为了报告简化而删除、重命名、合并任何 `classification_complete` 字段，或改变 `R/08` 分类逻辑，则必须按 `docs/benchmark_panel.md` 走完整 benchmark 合同。

---

## 10. 推荐验收标准

1. 主报告页数:
   - patient / CTC: 4-6 页
   - HD / WBC control: 3-5 页
   - spike-in: 4-6 页
2. 技术附录允许较长，但文件名明确带 `technical_appendix`。
3. 每个主报告第一页能回答:
   - 样本类型是什么。
   - 总细胞数 / retained cells 规模。
   - 是否有 CTC-family / LP-CTC / unresolved tumor-like。
   - CNV / Numbat 支持状态。
   - 是否存在主要 artifact / inflammation caveat。
4. 每个主报告不再默认包含完整门控 reference table、Numbat segment 明细和 pseudobulk heatmap。
5. 所有图表和表格继续遵守 canonical category ordering，并删除零计数类别。
6. 所有旧的技术信息仍可在 appendix / CSV / JSON 中找到。

---

## 11. 建议优先级

**P0**: 输出分流，固定短版主报告 + 技术附录。  
**P1**: 建立 `report_model`，让 PDF renderer 只负责渲染。  
**P2**: 建立 category registry，统一类别顺序、颜色、标签和主报告可见性。  
**P3**: 文案降噪，统一为克制医学语言。  
**P4**: 后续考虑 HTML / Quarto 报告，但不应先引入新渲染框架来解决当前结构问题。

核心目标: 保留现在积累出来的技术证据能力，但把它从主报告正文中移出来，让主报告重新成为可快速阅读、可解释、可交付的临床式摘要。

---

## 12. 2026-05-17 首轮落地: 三报告整合外层

本轮先落地低风险的外层整合，不改变 rare-cell / pan-leuko / immune 的分类阈值和计数字段语义。实现位置为 `R/09_pan_leuko.R`，原因是 R/09 在 R/08 之后运行，可以同时读取 R/08 的 `classification_complete` audit 和本轮 pan-leuko immune summary。

已实现输出:

1. 新增主报告: `integrated_clinical_report_<patient_id>_<sample_id>_<timestamp>.pdf`。
   - 2 页导航式主报告。
   - Page 1 汇总 rare-cell counts、immune tier、coverage warning、关键 immune flags。
   - Page 2 给出解释层和附录路径。
2. 新增机器可读模型: `integrated_clinical_report_model_<patient_id>_<sample_id>_<timestamp>.json`。
   - 汇总 R/08 `classification_complete` 的 rare-cell 摘要。
   - 汇总 R/09 `Immune_State_Summary_v5` 的 immune state。
   - 记录 rare-cell appendix、pan-leuko appendix、immune summary PDF 路径。
3. 将 pan-leuko strata PDF 从主报告命名空间移出:
   - 旧风格: `report_*_Strata.pdf`
   - 新风格: `pan_leuko_technical_appendix_*_<timestamp>.pdf`
4. 在 `pan_leuko_v5_phase3_summary` audit block 中记录:
   - `pan_leuko_technical_appendix_pdf_path`
   - `integrated_clinical_report_pdf_path`
   - `integrated_clinical_report_model_path`

当前尚未拆分 `R/08_clinical_report.R` 内部的 11-12 页 rare-cell PDF。它在本轮被语义上视作 rare-cell technical appendix，后续 Phase 1 仍应继续把 R/08 拆成真正的短版 rare-cell summary + technical appendix。

验证状态:

1. `R/09_pan_leuko.R` 已通过 `Rscript -e "parse(file='R/09_pan_leuko.R')"` 语法检查。
2. 本轮未运行完整 benchmark；因为本次目标是报告输出层整合，理论上不应改变 `classification_complete` 和 pan-leuko 计数逻辑。建议后续用一两个样本跑 report-only smoke，再跑 `scripts/run_benchmark.sh --from report --label integrated_report_smoke` 确认 audit 抽取和报告产物路径稳定。


---

## 13. 2026-05-18 v2 修订: 稀有恶性风险优先的中文整合报告

用户反馈首版 integrated report 仍然太像 immune report, 且英文痕迹较重。v2 因此把报告定位从「三份报告导航页」改为「临床摘要主报告」: 第一优先级是医生快速判断最高风险恶性细胞, 第二优先级是患者能读懂当前结果, 第三优先级是明确列出哪些候选池可能造成漏检或误判。

本轮仍不改变 `R/08` rare-cell 分类门控、不改变 pan-leuko 计数逻辑, 只改变 `R/09_pan_leuko.R` 中 integrated report 的模型组织和 PDF 渲染。

已实现的 v2 输出结构:

1. `schema_version = integrated_clinical_report_v2` 的 JSON 模型。
   - 新增 `clinical_assessment` 层: `risk_level`, `doctor_summary`, `patient_summary`, `named_malignant_total`, `unresolved_total`, `likely_non_malignant_total`, `false_negative_watch_total`, `false_positive_pressure_total`。
   - 新增 `false_negative_watch` 层: LP-CTC 候选缺克隆锚定、纯度门限制、未成熟中性粒背景拦截、仅表达型 CNV 高信号、Numbat 缺失等。
   - 保留 `rare_cell`, `evidence`, `immune_state`, `artifacts` 四类结构, 便于程序读取。
2. 4 页中文 PDF 主报告。
   - Page 1: 综合临床摘要。顶部风险分层, 左侧医生/患者摘要, 右侧关键数字, 底部三条必须复核事项。
   - Page 2: 恶性风险分层。先列最高风险 CTC-family / LP-CTC / CHC / TIC, 再列 tumor-associated 和 unresolved 复核池, 最后分开列较可能非癌或背景相关的稀有细胞。
   - Page 3: 漏检与误判风险。把保守排除后可能造成假阴性或低估的细胞池, 与可能造成假阳性或高估的炎症/白细胞/技术来源分开展示。
   - Page 4: 免疫背景与附录索引。只作为 rare-cell 判读背景和复核入口, 不再抢主报告焦点。
3. Pan-leuko full strata PDF 继续作为 `pan_leuko_technical_appendix_*` 技术附录存在。

最终 6-sample smoke 运行:

- 命令: `bash scripts/run_benchmark.sh --from pan_leuko --label integrated_report_v2_final_layout`
- 日志: `/tmp/integrated_report_v2_final_layout_20260518.log`
- Benchmark run dir: `/path/to/scRNA-results/benchmark/benchmark_runs/20260518T012958Z`
- 结果: 报告生成完成; benchmark summary 仍为 `FAIL` (`WBC-20250616-2`) 和 `WARN` (`CTC_20260103_1_xingeyuan`)。这不是 v2 报告排版新增的分类变化, 但后续如果要把 integrated report 作为正式交付格式, 仍应解释或修复 benchmark expectation 与 audit 源之间的差异。

最终生成的 v2 PDF:

- `/path/to/scRNA-results/CTC-20260101-1/reports/integrated_clinical_report_PT_Dapu_20260101-1_CTC-20260101-1_20260518_092934.pdf`
- `/path/to/scRNA-results/CTC_20260103_1_xingeyuan/reports/integrated_clinical_report_PT_Xingeyuan_20260103-1_CTC_20260103_1_xingeyuan_20260518_092941.pdf`
- `/path/to/scRNA-results/WBC-20250725-1/reports/integrated_clinical_report_HD_Dapu_20250725-1_WBC-20250725-1_20260518_092945.pdf`
- `/path/to/scRNA-results/WBC-20251014-1/reports/integrated_clinical_report_HD_Dapu_20251014-1_WBC-20251014-1_20260518_092948.pdf`
- `/path/to/scRNA-results/WBC-20250616-2/reports/integrated_clinical_report_HD_Dapu_20250616-2_WBC-20250616-2_20260518_092952.pdf`
- `/path/to/scRNA-results/WBC-20251124-1/reports/integrated_clinical_report_HD_Dapu_20251124-1_WBC-20251124-1_20260518_092957.pdf`

抽检结果:

1. `R/09_pan_leuko.R` 通过 `Rscript -e 'parse(file="R/09_pan_leuko.R")'`。
2. `CTC-20260101-1` 最终 PDF 为 4 页, 首页已渲染为中文摘要式布局, 文件非空。
3. `WBC-20250616-2` JSON 抽检显示 `schema_version = integrated_clinical_report_v2`, 风险分层为 `可疑信号，需优先排除混杂`, `false_negative_watch_total = 212`, 能明确暴露低估/漏检哨兵。

下一步建议:

1. 将 Page 2-4 从 tableGrob 垂直居中版式进一步改为固定坐标布局, 减少大面积留白。
2. 把 integrated report renderer 从 `R/09_pan_leuko.R` 拆入独立 `R/report_render_integrated.R`, 让 `R/09` 只负责调用。
3. 调整 benchmark summarizer 的 audit 源定位, 避免 report-only / pan-leuko-only 运行时读取到旧的 benchmark `_strategy_audit` 记录。


---

## 14. 2026-05-18 追加修订: Pan-leuko 作为高级血常规保留在主报告

进一步反馈指出 pan-leuko 分析不应只作为 rare-cell 的背景或技术附录。它对医生和患者的价值类似升级版血常规: 不只看传统白细胞总数和五分类, 还可以看到异常髓系、左移/紧急造血、MDSC、IFN/炎症、HLA 低表达、活化淋巴等细胞状态。

本轮修订因此把 pan-leuko 在 integrated report 中的定位调整为:

1. Page 1 的「必须复核的三件事」中加入 `高级血常规`。
   - 摘要展示 expanded 五分类: neutrophils / lymphocytes / monocytes。
   - 同时展示 left-shift index、MDSC、IFN、HLA 低表达等核心异常轴。
2. Page 4 从 `免疫背景与附录索引` 改为 `高级血常规 / Pan-leuko 异常概览`。
   - 第一张表展示五分类: 中性粒、淋巴、单核、嗜酸、嗜碱。
   - 第二张表展示异常轴: 总体免疫等级、覆盖率、左移/紧急造血、MDSC 免疫抑制、IFN/炎症、活化淋巴、HLA 低表达、炎症性单核重分类。
   - 附录索引保留在页底, 用于复核细胞级和 checkpoint 细节, 但不再是这一页的主角。
3. Pan-leuko 技术附录仍继续输出完整 strata / suppressive arrays / checkpoint 表, 供医生或分析人员深入追踪。

验证运行:

- 命令: `bash scripts/run_benchmark.sh --from pan_leuko --label integrated_report_v2_panleuko_cbc`
- 日志: `/tmp/integrated_report_v2_panleuko_cbc_20260518.log`
- Benchmark run dir: `/path/to/scRNA-results/benchmark/benchmark_runs/20260518T013613Z`
- 结果: integrated report 六样本生成完成。benchmark summary 仍沿用既有 FAIL/WARN 口径: `WBC-20250616-2` FAIL, `CTC_20260103_1_xingeyuan` WARN。

本轮最终生成的 PDF:

- `/path/to/scRNA-results/CTC-20260101-1/reports/integrated_clinical_report_PT_Dapu_20260101-1_CTC-20260101-1_20260518_093549.pdf`
- `/path/to/scRNA-results/CTC_20260103_1_xingeyuan/reports/integrated_clinical_report_PT_Xingeyuan_20260103-1_CTC_20260103_1_xingeyuan_20260518_093556.pdf`
- `/path/to/scRNA-results/WBC-20250725-1/reports/integrated_clinical_report_HD_Dapu_20250725-1_WBC-20250725-1_20260518_093600.pdf`
- `/path/to/scRNA-results/WBC-20251014-1/reports/integrated_clinical_report_HD_Dapu_20251014-1_WBC-20251014-1_20260518_093603.pdf`
- `/path/to/scRNA-results/WBC-20250616-2/reports/integrated_clinical_report_HD_Dapu_20250616-2_WBC-20250616-2_20260518_093607.pdf`
- `/path/to/scRNA-results/WBC-20251124-1/reports/integrated_clinical_report_HD_Dapu_20251124-1_WBC-20251124-1_20260518_093612.pdf`

---

## 15. 2026-05-18 Clinical Report 布局优化落地

本轮先不改变 rare-cell 分类门控、阈值、benchmark expectation 或 audit 字段语义，只优化 `R/08_clinical_report.R` 的主 PDF 展示顺序和信息分层。

新版主报告首页按临床优先级拆成三层：

| 风险层 | 展示位置 | 代表类别 | 阅读目的 |
|---|---|---|---|
| A 高度疑似恶性 / 优先处理 | Page 1 | CTC-family、CTM、mCTC、LP-CTC、CHC/TIC、TEC | 让医生第一眼看到最高风险恶性信号和数量级 |
| B 肿瘤相关 / 未定复核池 | Page 1 | Tumor-Unresolved、Tumor-Leuko、Tumor-QC、CAML、CAF | 保留可能代表真实肿瘤相关或假阴性来源的细胞，不直接并入 CTC，也不隐藏 |
| C 较可能非癌 / 背景或技术来源 | Page 2 | CEC、MDSC、Ref-Leuko、Inflam-Mono、Discard、WBC 等 | 展示高级血常规式背景、炎症压力、伪 CNV 或技术来源，避免与恶性主信号混读 |

这次不是删减 rare-cell 信息，而是改变默认阅读路径：Page 1 只放 A/B 风险层，让高度疑似恶性细胞和未定复核池成为主视觉焦点；Page 2 专门放 C 风险层，保留背景细胞、炎症提示、内皮信号和技术/质量控制来源。

旧版主 PDF 中的 whole-genome CNV heatmap 信息密度低、占页大，而且经常让读者误以为它比 Z-score、Numbat 和 orthogonal verification 更可解释。本轮将这些 legacy CNV heatmap 从主报告正文移除；CNV Z-score、CNV orthogonal verification review、Numbat clone/segment summary、pseudobulk diagnostic review 和原始 InferCNV/Numbat artifacts 继续保留。

六样本报告重跑记录：

```bash
setsid bash scripts/run_benchmark.sh --from report --label clinical_report_layout_split_final
```

最新输出位于 `/path/to/scRNA-results/*/reports/report_*_20260518_09*.pdf`；benchmark run 为 `/path/to/scRNA-results/benchmark/benchmark_runs/20260518T015039Z`。本轮 benchmark summary 仍显示既有 expectation/audit 层面的 `FAIL/WARN`（`WBC-20250616-2` FAIL，`CTC_20260103_1_xingeyuan` WARN），不代表本次布局优化引入新的分类漂移。
