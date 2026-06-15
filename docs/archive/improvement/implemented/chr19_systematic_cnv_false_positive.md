# chr19 全队列系统性 CNV 假阳性：发现、证据与解决方案

> Status: investigation note / improvement proposal  
> Date: 2026-05-06  
> Scope: Numbat CNV 正交验证 (`R/06_infercnv_scoring.R`)、chr19 染色体特异性 GC/基因密度偏误  
> Trigger: RM260414-3 SCLC 患者样本 chr19 amp 假阳性诊断  
> Related: `docs/numbat_integration_design.md`, `docs/rare_cell_strategy_v15.md`

## 1. 背景

在对 RM260414-3（SCLC 患者，dapu droplet 平台）的 Numbat CNV 结果进行逐细胞级审查时发现：

- Numbat 产出了 2 个克隆，其中 clone 2 (n=206) 被标注为 tumor compartment
- Clone 2 的唯一非中性 CNV 段是 **chr19 全染色体 amp** (58.4 Mb, 710 genes, 966 SNPs, LLR=13.2)
- Clone 2 细胞的 87 个达到 `Verified_Tumor` 状态（Supported_CNV + BAF_Only_CNV）

但进一步分析揭示 clone 2 实际上是 **高转录活性的粒/单核细胞**，chr19 amp 是假阳性。更关键的是，这不是孤立现象——**chr19 在全队列 29 个有 Numbat tumor clone 的样本中，24 个 (83%) 系统性出现 non-neutral 调用**。

## 2. 证据

### 2.1 全队列 chr19 non-neutral 调用统计

| 统计项 | 值 |
|---|---|
| 有 Numbat tumor clone 的样本总数 | 29 |
| **chr19 出现 non-neutral 段的样本数** | **24 (83%)** |
| chr19 non-neutral 总段数 | 66 |
| 段类型分布 | amp: 17, bamp: 5, loh: 41, del: 6 |

例外样本（有 tumor clone 但 chr19 无异常）：

| 样本 | tumor cells | 备注 |
|---|---|---|
| CTC-20250117-1 | 335 | CRC 患者 |
| CTC-20250212-1 | 113 | CRC 患者 |
| CTC_20250227_R_COP | 548 | CRC 患者 |
| WBC-20250724-1 | 2,066 | HeLa spike-in, xingeyuan |
| WBC-20250821-3 | 206 | 纯健康 WBC, ficoll |

### 2.2 纯健康 WBC 样本也触发 chr19 异常

| 样本 (纯健康 WBC) | chr19 状态 | LLR_x (表达) | LLR_y (等位频率) |
|---|---|---|---|
| WBC-20251124-1 | bamp | 116.4 | 1.8 |
| WBC-20250821-1 | amp | 156.7 | 4.4 |
| WBC-20250821-2 | bamp | 156.8 | 5.0 |
| WBC-20251105-1 | bamp | 103.8 | 1.6 |
| WBC-20250702-1 | bamp | 197.5 | 1.8 |
| RM260317-1 | loh | 4.4 | **250.3** |
| RM260323-3 | amp | 149.8 | 3.4 |
| RM260324-3 | amp | 185.8 | 3.8 |

**结论**：7 个纯健康 WBC 样本出现 chr19 non-neutral 调用，其中 RM260317-1 的 BAF 证据高达 250.3。这在生物学上不可能——健康 WBC 不应有全染色体级 CNV。

### 2.3 表达和等位频率双通道同时偏误

以 RM260414-3 的 chr19 amp 段为例：

| 证据类型 | LLR | 说明 |
|---|---|---|
| 表达通道 (LLR_x) | 76.5 | chr19 上核糖体蛋白基因浓度极高，在活跃转录的髓系细胞中全局高表达→被 Numbat 表达模型判为 amp |
| 等位频率通道 (LLR_y) | 6.42 | 超过 Numbat min_LLR 阈值 (2.0)，说明 **BAF 数据也在支持这个假阳性** |
| 组合 LLR | 13.20 | 双通道同时命中 |

重要的是：`LLR_y=6.42` 表明这个假阳性 **不只是表达层面的产物**。即使换用更好的 lambdas_ref（pooled WBC ref 含 DLD_Activated / Resting / Immature 中性粒各数千细胞），chr19 假阳性依然存在。此前已通过增加未成熟中性粒 ref 修复了 chr19 del 假阳性，但 chr19 amp/loh 问题需要不同的解法。

### 2.4 RM260414-3 Clone 2 细胞的真实身份

Clone 2 (Numbat: "tumor") vs Clone 1 (Numbat: "normal") 的基因表达对比：

| 信号 | Clone 2 | Clone 1 | 差异 |
|---|---|---|---|
| S100A9 (中性粒/单核 alarmin) | 24.5 | 2.5 | 9.9× |
| S100A8 (中性粒/单核 alarmin) | 4.2 | 0.4 | 9.9× |
| LYZ (溶菌酶) | 3.0 | 0.4 | 7.5× |
| CD14 (单核) | 0.7 | 0.1 | 5.8× |
| PF4 (巨核) | 0.1 | 1.1 | 0.1× |
| HBB (红系) | 0.0 | 4.6 | 0.0× |
| SCLC NE (CHGA, SYP, ASCL1…) | 全零 | — | — |
| Identity_Epithelial > 0.1 | 0/87 (0%) | — | — |
| Identity_Myeloid > 0.1 | 85/87 (98%) | — | — |
| Identity_Neutrophil > 0.1 | 79/87 (91%) | — | — |

Clone 2 是 Clone 1 内部的**粒/单核细胞亚群**。Clone 1 是杂合的（红系 + 巨核 + 髓系混合），Clone 2 是其中偏髓系谱系、转录活性更高的一群。两者之间没有独立的 CNV 事件——只有谱系分化导致的全转录组差异。

## 3. 原因分析

### 3.1 chr19 的生物信息学特殊性

chr19 在整个人类基因组中的极端特征：

| 特征 | 值 | 排名 (全部染色体) |
|---|---|---|
| GC 含量 | ~48% | **第 1 位** |
| 基因密度 | ~2,300 genes / 59 Mb | **第 1 位** |
| 核糖体蛋白基因 | >30 个 | 最高富集 |
| 节段重复 | 密集 | 第 1 位 |
| Alu 元件密度 | 极高 | — |

### 3.2 如何导致 Numbat 双通道假阳性

**表达通道 (LLR_x)**：
- 粒/单核细胞转录活性高 → 核糖体需求大 → chr19 上的几十个 RP 基因全局上调
- Numbat 的表达 HMM（on smoothed expression rolling windows）看到 chr19 全长均匀偏高
- 即使 lambdas_ref 有各种中性粒参照，个体细胞的转录活性差异（batch 内个别细胞偏离 ref 均值）仍可触发

**等位频率通道 (LLR_y)**：
- **Allele-Specific Expression (ASE)**：在浅测深下 (~50K reads/cell)，SNP 覆盖极度稀疏且高度偏向表达量最高的基因。chr19 上高表达的核糖体蛋白基因在转录爆发 (bursty transcription) 时，等位基因之一被优先转录 → BAF 偏离 0.5 → Numbat 将其误读为 LOH/amp。这是 chr19 BAF 假阳的主因——不只是 GC bias 和 mapping artifacts
- 高 GC 含量 → PCR 扩增偏向 → chr19 区域测序覆盖高于预期
- 节段重复 + Alu 元件密集 → reads 的多重比对 (multi-mapping) → SNP 位点的 allele count 不服从 expected binomial distribution → 加剧 ASE 效应
- pileup 数据深度不足 (cellsnp-lite + Eagle2 phasing 在 scRNA-seq 浅测序下的局限性) 使 BAF 噪声更容易被 HMM 拟合为结构性变异

### 3.3 之前修复 chr19 del 的局限

之前通过增加未成熟中性粒 ref group 修复了 chr19 del 假阳性。该方法有效的机制是：

- chr19 del：主要是因为某些粒系细胞 chr19 RP 基因表达偏低（相对于 ref pool 里的熟中性粒）→ 表达模型把"低表达"误判为"缺失"
- 增加未成熟粒 ref → Numbat 学会了"这个谱系的低表达是正常的"

但对于 chr19 amp/loh：
- 表达模型：chr19 基因在高转录髓系中偏高，ref 里有对应组能部分缓解，但因为是个别细胞的转录状态（而非群体均值），仍可触发
- **BAF 模型：这是 GC 偏误+ mapping 问题，不是表达参照能解决的**

## 4. 解决方案

以下方案按推荐优先级排列（第一层 → 第三层）。

### 4.1 第一层：基因级过滤（最优先）⭐

核糖体蛋白基因 (`^RP[SL]`)、线粒体基因 (`^MT-`)、HLA 基因 (`^HLA-`) 是 CNV calling 中的已知噪声源。chr19 之所以特别吵，主因就是 RP 基因密度最高。在送入 InferCNV 和 Numbat 的 count matrix 之前排除这些基因家族，往往能自动消除 chr19 假阳性，无需屏蔽整条染色体。

当前 pipeline 的 `R/05_run_infercnv.R` 已有部分基因屏蔽（IGH/HLA/S100A），但未系统排除 RP 和 MT 基因：

```r
# 现有屏蔽（行 ~50-65）:
gene_mask <- !grepl("^IGH|^HLA-|^S100A", rownames(counts))

# 建议扩展为：
gene_mask <- !grepl("^IGH|^HLA-|^S100A|^RP[SL]|^MT-", rownames(counts))
```

同样需要在 Numbat 的 count_mat 输入前做相同的基因排除。`R/06_infercnv_scoring.R` 中传给 `numbat::run_numbat()` 的 `count_mat` 也应经过同一过滤。

**优点**：一行正则，无盲区风险（不屏蔽任何染色体），计算零开销。

### 4.2 第二层：转录组标注中间态髓系 + 回灌 Pooled WBC Ref ⭐

如果基因级过滤后 chr19 仍有残留假阳，在 `R/02_lineage_scoring.R` 中用**转录组特征**（非 CNV 结果）标注这群中间态髓系细胞：

```r
# S100A8/A9 高表达 + CD14 dim + 髓系身份 — 即 Numbat chr19 amp 的源细胞
ref_mye_intermediate <- 
  meta$Identity_Myeloid > 0.25 &
  counts["S100A9", ] >= 2 &
  counts["CD14", ] >= 0 &
  meta$Doublet_Score < 0.15 &
  meta$InferCNV_Reference %in% c("Ref_Neutrophil", "Ref_Monocyte")

meta$InferCNV_Reference[ref_mye_intermediate] <- "Ref_Myeloid_Intermediate"
```

然后重建 Pooled WBC Reference (`R/10_build_pooled_wbc_ref.R`)。这个新 ref 会被 InferCNV 的 `pooled_wbc_ref_path` 和 Numbat 的 `lambdas_ref_path` 自动使用，全局覆盖所有样本。

**优点**：用生物学而非 bootstrapping，无数据泄露风险，一次性解决全队列。

### 4.3 第三层：`diploid_chroms: [19]`（核选项）

前两层都失败后的最终手段。直接在 Numbat 配置中屏蔽 chr19：

```yaml
thresholds:
  numbat:
    diploid_chroms: [19]
```

**优点**：一行配置，彻底阻断。  
**缺点**：丧失 chr19 上真 CNV 的检测能力。若队列中包含肺癌样本，STK11 (chr19p13.3) / KEAP1 (chr19p13.2) LOH 是重要的临床标志，屏蔽 chr19 将漏检这些真事件。

### 4.4 其他方案（参考用）

**方案 B (提高 chr19 min_LLR)**：在 `R/06` 中对 chr19 段做额外 LLR 检查。不如 4.2 优雅。

**方案 C (GC 归一化前处理)**：在 pileup 阶段做 GC-bias 校正，工程量大。

**方案 D (Pooled WBC Ref 排除 chr19)**：变异方案 A，更复杂但效果类似。

### ~~方案 E 变体：两遍迭代法~~ — 已否决 ❌

经外部审查，此方案存在**数据泄露反模式**：用 Numbat 的假阳性产物来定义"正常"参照，是统计循环论证。若真肿瘤细胞恰好具有类似的转录组特征，将被错误地标定为"正常"。且 Numbat 双跑使计算成本翻倍。

## 5. 实施建议

按优先级分层推进，每层验证通过后可停止，无需全部执行。

### 5.1 第一层：基因级过滤

1. 检查 `R/05_run_infercnv.R` 和 `R/06_infercnv_scoring.R` 中当前已屏蔽的基因模式
2. 扩展屏蔽为 `^IGH|^HLA-|^S100A|^RP[SL]|^MT-`
3. 对 chr19 假阳最严重的样本（如 WBC-20250702-1、RM260317-1、RM260414-3）重跑 `--from infercnv`，确认 chr19 non-neutral 段是否消失

### 5.2 第二层：转录组标注 + Pooled WBC Ref

1. 在 `R/02_lineage_scoring.R` 中增加 `Ref_Myeloid_Intermediate` 标注逻辑
2. 重建 Pooled WBC Reference (`R/10_build_pooled_wbc_ref.R`)
3. 6-sample benchmark panel 验证：chr19 non-neutral 段 + 分类计数对比

### 5.3 第三层：`diploid_chroms`

1. 修改 `configs/run_config.yaml` 的 `thresholds.numbat` 块
2. 全量跑验证
3. 建立文档记录：chr19 真 CNV 漏检的风险已评估并接受

## 6. 外部审查

> 2026-05-06 · Librarian agent review  
> 关键结论：
> - chr19 GC/基因密度假说 + BAF 的 ASE 解释确认准确
> - 两遍迭代法（E 变体）因数据泄露反模式被否决
> - 推荐优先使用基因级过滤（RP/MT/HLA 排除）作为第一防线
> - `diploid_chroms` 仅在前两层失败 + chr19 盲区风险可接受时启用
>
> 审查记录已纳入本方案，优先级已按推荐顺序重排。

## 7. 影响评估

### 7.1 预计修复的假阳性

24/29 (83%) 个有 tumor clone 的样本中 chr19 non-neutral 调用将被清理。对于纯健康 WBC 样本，有望将 Numbat tumor clone 数从"少量假阳性"降到"零"。

### 7.2 对分类策略的影响

chr19 假阳性的消除将减少以下分类计数：
- 健康人中的 `unresolved_tumor_total` / `unresolved_immune_imprinted_total` 等未定类
- spike-in 和患者中部分因 chr19 误判产生的弱证据 VT 细胞
- 对强证据 CTC（如 CTC-20260101-1 肺癌胸水）影响有限，因为这些样本的 CNV 证据通常覆盖多染色体而非仅 chr19

