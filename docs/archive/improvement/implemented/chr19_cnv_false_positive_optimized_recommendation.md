# chr19 系统性 CNV 假阳性的优化处置建议

> Status: optimized implementation recommendation
> Date: 2026-05-06
> Source review: `docs/archive/improvement/implemented/chr19_systematic_cnv_false_positive.md`
> Scope: InferCNV / Numbat 输入过滤、pooled WBC reference、chr19 artifact 验证合同

## 1. 结论摘要

原始提案对 chr19 系统性假阳性的判断是合理的：健康 WBC 样本中也出现 chr19 non-neutral Numbat segment，且部分样本同时存在表达通道和 BAF 通道支持，说明问题不能只按普通表达噪音处理。

建议采用分层修复，但需要对原方案做三点收紧：

1. **基因级过滤应扩展现有 mask，而不是替换现有 mask。** 当前 `R/05_run_infercnv.R` 已屏蔽 `IGH/IGK/IGL/JCHAIN/TR/HLA/S100A`。新增 `RP[SL]` 和 `MT-` 时必须保留既有 IG/TR/HLA/S100A 屏蔽，避免回归。
2. **Numbat 修复必须同时评估表达通道和 BAF 通道。** 过滤 `count_mat` 可以降低 `LLR_x`，但不一定降低 `df_allele` 中由 ASE、mapping 或浅测序造成的 `LLR_y`。若 `LLR_y` 仍高，不能宣布修复完成。
3. **新增髓系中间态 reference 应作为第二层、并使用动态规则。** 不建议用固定 `S100A9 >= 2`、`Identity_Myeloid > 0.25` 这类硬阈值直接改 reference label；应改为 per-sample rank/aMAD 或配置化 UCell axis，并先进入审计。

`diploid_chroms: [19]` 仍应作为最后手段，只能在前两层失败且明确接受 chr19 真 CNV 漏检风险后启用。

## 2. 推荐实施顺序

### Phase 1: 统一 CNV noisy-gene mask

新增一个共享 helper，供 InferCNV、Numbat 和 pooled WBC reference 构建共同调用。

推荐 mask pattern：

```r
cnv_noisy_gene_pattern <- paste(
  "^IGH",
  "^IGK",
  "^IGL",
  "^JCHAIN",
  "^TR[ABDG][VJC]",
  "^HLA-",
  "^S100A",
  "^RP[SL]",
  "^MT-",
  sep = "|"
)
```

注意事项：

- 保留 `IGK/IGL/JCHAIN/TR`，不要退化为只屏蔽 `IGH`。
- `RP[SL]` 和 `MT-` 是新增项，用于降低 chr19 高基因密度、核糖体蛋白和线粒体高表达对 CNV 模型的污染。
- 第一版建议继续使用“归零”而不是删除基因，以保持 downstream gene order / matrix shape 兼容；若 Numbat 对零行表现不稳定，再改为交集删除并记录 gene universe。

需要同步的代码触点：

| 文件 | 建议 |
|---|---|
| `R/05_run_infercnv.R` | 用共享 helper 替换本地 `grep(...)`，对样本 counts 和 pooled ref counts 使用同一 mask |
| `R/06_infercnv_scoring.R` | 对传入 `numbat::run_numbat()` 的 `count_mat` 和内部 `ref_count_mat` 使用同一 mask |
| `R/10_build_pooled_wbc_ref.R` | 构建 `lambdas_ref_pooled_wbc.rds` 和 `pooled_wbc_counts.rds` 前应用同一 mask，避免 pooled ref 与样本输入不一致 |
| `docs/rare_cell_strategy_v15.md` | 记录 noisy-gene mask 扩展及其验证结果 |

### Phase 2: targeted rerun 验证

先不要直接全队列推广。建议选三个样本做 targeted rerun：

| 样本 | 用途 |
|---|---|
| `WBC-20250702-1` | 健康 WBC chr19 bamp 高表达假阳 |
| `RM260317-1` | 健康 WBC chr19 loh，`LLR_y` 极高，用于检验 BAF 残留 |
| `RM260414-3` | SCLC 患者，clone 2 粒/单核 chr19 amp artifact |

建议从 `infercnv` 或更早的可复用入口重跑，确保 `R/05` 和 `R/06` 都吃到新的 mask。若只改 `R/06`，不足以验证 InferCNV 表达层变化。

最小验收指标：

| 指标 | 期望 |
|---|---|
| chr19 non-neutral segment 数 | 明显下降；健康 WBC 中应消失或降为不进入 tumor clone 的弱信号 |
| `LLR_x` | 明显下降，尤其 chr19 amp/bamp 样本 |
| `LLR_y` | 必须单独记录；若仍高，说明 allele 通道仍需处理 |
| Numbat tumor clone 数 | 健康 WBC 不应由 chr19 单一事件形成 tumor clone |
| `CNV_Evidence_Class` | 健康 WBC 中 `BAF_Only_CNV` / `Supported_CNV` 应下降 |
| final rare-cell counts | 健康阴性 `unresolved_*` 和 CTC family 不得新增异常 |

### Phase 3: 若 BAF 残留，追加 allele-level 处理

若 Phase 1 后 `LLR_x` 下降但 `LLR_y` 仍支持 chr19 假阳，说明问题主要在 allele pileup 或 ASE。此时不应继续只调表达 reference。

可选方向按优先级：

1. 在 Numbat 前对 `df_allele` 做基因注释过滤，移除落在 `RP[SL]`、`MT-`、HLA、IG/TR/S100A 等 noisy gene 区域的 SNP。
2. 对 chr19 单染色体、单事件、lineage 明确为 WBC 的 Numbat tumor clone 增加审计字段，而不是直接作为强 CNV 证据消费。
3. 对 chr19 设染色体特异 `min_LLR_y` 或 segment-level downgrade，但必须先在健康 WBC 和 spike-in 上验证，避免压掉真实 chr19p LOH。

不建议优先做全染色体屏蔽，因为肺癌相关 chr19p 事件可能有临床解释价值。

### Phase 4: 髓系中间态 reference，仅在必要时启用

如果 noisy-gene mask 和 allele-level 处理后仍有髓系相关 chr19 artifact，可新增 `Ref_Myeloid_Intermediate`，但应遵守以下约束：

- 使用转录组信息定义，不使用 Numbat clone 或 chr19 CNV 结果反向定义 reference。
- 使用动态阈值或 rank-based 规则，不使用固定原始 counts 阈值作为主规则。
- 先写入审计字段和 reference composition summary，再用于 pooled WBC ref。
- 重建 pooled WBC ref 后必须跑 six-sample benchmark。

建议候选逻辑表达为：

```r
is_mye_intermediate <- myeloid_identity_high &
  s100a8a9_program_high &
  cd14_program_low_or_dim &
  low_doublet_risk &
  infercnv_reference %in% c("Ref_Neutrophil", "Ref_Monocyte",
                            "Ref_Neutrophil_DLD_Activated",
                            "Ref_Neutrophil_Immature",
                            "Ref_Neutrophil_Resting")
```

其中 `*_high` / `*_dim` 应由 per-sample aMAD、rank 或配置化 UCell threshold 计算。

## 3. 不推荐作为早期修复的方案

### 3.1 直接 `diploid_chroms: [19]`

只适合作为核选项。启用前必须满足：

- Phase 1 和 Phase 3 均失败；
- 健康 WBC chr19 artifact 仍造成 release-blocking 假阳性；
- 明确记录 chr19 真 CNV 漏检风险，尤其 STK11 / KEAP1 所在 chr19p 区域；
- 在策略文档和 benchmark summary 中说明该风险已被接受。

### 3.2 两遍迭代 reference

继续否决。用 Numbat 第一次输出的疑似假阳性来定义正常 reference 会产生循环论证，并可能把真实肿瘤细胞错误吸收到正常背景。

### 3.3 只提高全局 `min_LLR`

不建议作为主方案。全局提高 `min_LLR` 会同时降低真实低幅度 CNV / LOH 的灵敏度。若需要，应使用 chr19-specific 或 segment-context-specific 规则，并通过 benchmark 验证。

## 4. Benchmark 与文档合同

这属于 CNV 证据层和分类策略相关变更，必须同步：

1. 修改代码和策略文档同批完成。
2. targeted rerun 通过后，跑 six-sample benchmark panel。
3. 若新增 audit 字段，更新：
   - `R/08_clinical_report.R::classification_complete`
   - `scripts/benchmark_summarize.py::_TRACKED_FIELDS`
   - `configs/benchmark_panel.yaml::benchmark_expectations` 或 warn bounds
   - `docs/benchmark_panel.md`

建议新增的观测字段：

| 字段 | 语义 |
|---|---|
| `numbat_chr19_non_neutral_seg_n` | Numbat 非中性 chr19 segment 数 |
| `numbat_chr19_only_tumor_clone_n` | 仅由 chr19 non-neutral 支撑的 tumor clone 数 |
| `numbat_chr19_llr_x_max` | chr19 segment 最大表达 LLR |
| `numbat_chr19_llr_y_max` | chr19 segment 最大 BAF LLR |
| `numbat_chr19_artifact_flagged_cells` | 满足 WBC lineage + chr19-only CNV artifact 规则的细胞数 |

这些字段第一阶段可以作为 warn-only，不直接改变 `Final_Subtype`。

## 5. 推荐落地判定

可以推进，但建议按以下门槛判断是否完成：

- 健康 WBC targeted 样本不再出现 chr19-only Numbat tumor clone；
- RM260414-3 clone 2 不再以 chr19-only amp 支撑 `Verified_Tumor`；
- spike-in 样本的已知肿瘤细胞 CNV 证据不出现明显灵敏度下降；
- six-sample benchmark 无新增 FAIL；
- 若 `LLR_y` 残留，必须明确标为未完成，进入 allele-level 修复，而不是继续调表达 reference。

因此，最推荐的第一步不是 `diploid_chroms`，也不是新增髓系中间态 reference，而是建立共享 CNV noisy-gene mask，并用 targeted rerun 证明它同时改善 InferCNV 表达层和 Numbat 表达输入；随后再决定是否需要处理 `df_allele`。
