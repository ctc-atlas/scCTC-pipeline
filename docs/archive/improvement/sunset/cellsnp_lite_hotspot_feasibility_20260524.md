# cellsnp-lite + Cancer-Type Hot-Spot Panel 可行性审计（2026-05-24）

> **结论**：**NO-GO**。本项目 3' chemistry × 单细胞 read 深度的组合让所有临床相关驱动突变位点 per-cell 命中率 ≈ 0。
>
> **背景**：TRUST4 SUNSET 后（见 [§5.2 lessons_learned](../../../lessons_learned.md)），用户提议在没有患者原发灶 VCF 的情况下，用癌种 hot-spot panel + cellsnp-lite 做 BAM 层 SNV 打靶。本文档为该路径的 coverage feasibility audit。
>
> **戒律**：执行了 §0.5 ROI 估算戒律 —— 在动手装 cellsnp-lite 前先做覆盖率审计。结果验证了路径不可行，节省了下游工程量。

---

## 1. Panel 设计

按 4 大癌种（项目队列主要类型）curate 25 个高频驱动突变热点：

| 癌种 | 基因 | Hot-spots |
|---|---|---|
| SCLC | TP53 | R175H, R248Q/W, R273H, R282W, G245S, Y220C |
| NSCLC | EGFR | L858R, T790M, exon 19 del E746 |
| NSCLC | KRAS | G12D, G12C, G12V |
| NSCLC | BRAF | V600E |
| NSCLC | ALK | L1196M |
| BC | PIK3CA | H1047R, E545K, E542K |
| BC | ESR1 | Y537S, D538G |
| HCC | TP53 | R249S |
| HCC | CTNNB1 | S37F, S45F, T41A, S33Y |

完整 panel：[`/path/to/scRNA-results/_cellsnp_audit/hotspot_panel.tsv`](../../). 

## 2. mRNA distance to polyA（GENCODE v32 canonical transcript）

工具：`/path/to/scRNA-results/_cellsnp_audit/compute_polyA_distance.py`
方法：累积外显子距离（不是基因组距离）；canonical transcript = MANE_Select > appris_principal_N > 最长 CDS

**结果**：

| Cancer | Gene | Mutation | mRNA 距 polyA | 评级 |
|---|---|---|---|---|
| SCLC | TP53 | R175H | 1865 bp | ⚠️ MARGINAL |
| SCLC | TP53 | R248Q | 1646 bp | ⚠️ MARGINAL |
| SCLC | TP53 | R248W | 1647 bp | ⚠️ MARGINAL |
| SCLC | TP53 | R273H | 1572 bp | ⚠️ MARGINAL |
| SCLC | TP53 | R282W | 1545 bp | ⚠️ MARGINAL |
| SCLC | TP53 | G245S | 1656 bp | ⚠️ MARGINAL |
| SCLC | TP53 | Y220C | 1730 bp | ⚠️ MARGINAL |
| HCC | TP53 | R249S | 1642 bp | ⚠️ MARGINAL |
| NSCLC | ALK | L1196M | 1727 bp | ⚠️ MARGINAL |
| NSCLC | EGFR | L858R | **7071 bp** | ❌ BAD |
| NSCLC | EGFR | T790M | 7275 bp | ❌ BAD |
| NSCLC | EGFR | exon 19 del | 7404 bp | ❌ BAD |
| NSCLC | KRAS | G12D | 5205 bp | ❌ BAD |
| NSCLC | KRAS | G12C | 5206 bp | ❌ BAD |
| NSCLC | KRAS | G12V | 5205 bp | ❌ BAD |
| NSCLC | BRAF | V600E | 4434 bp | ❌ BAD |
| BC | PIK3CA | H1047R | 5796 bp | ❌ BAD |
| BC | PIK3CA | E545K | 7303 bp | ❌ BAD |
| BC | PIK3CA | E542K | 7312 bp | ❌ BAD |
| HCC | CTNNB1 | S37F | 3335 bp | ❌ BAD |
| HCC | CTNNB1 | S45F | 3313 bp | ❌ BAD |
| HCC | CTNNB1 | T41A | 3325 bp | ❌ BAD |
| HCC | CTNNB1 | S33Y | 3348 bp | ❌ BAD |
| BC | ESR1 | Y537S | NA | ⚠️ position 在 GTF 中找不到 |
| BC | ESR1 | D538G | NA | ⚠️ position 在 GTF 中找不到 |

**等级标准（基于 3' chemistry 典型 capture distribution）**：
- ≤500 bp = EXCELLENT（80-90% reads 落在此区）
- ≤1500 bp = OK（合理可达）
- ≤3000 bp = MARGINAL（尾部稀疏可达）
- >3000 bp = BAD（基本不可见）

**关键发现 vs 我的 a priori 估算（全错了）**：

| Mutation | 我之前的猜 | 实际 mRNA 距离 | 差距 |
|---|---|---|---|
| EGFR L858R | "~600 bp，应该可达" | 7071 bp | **11.8×** 远 |
| KRAS G12D | "~3 kb，难" | 5205 bp | 1.7× 远 |
| PIK3CA H1047R | "靠近 3' 端" | 5796 bp | 完全错 |
| TP53 hot-spots | "应该 OK" | 1545-1865 bp | 大致符合（MARGINAL） |

**Lesson**：基因 exon 编号靠后 ≠ mRNA 距 polyA 近。EGFR exon 21 在 28 exons 的尾部，但 EGFR 3' UTR 极长（~3 kb），加上中间 exons 长度，L858R 实际 mRNA 距离 polyA 有 7 kb。绝对必须用 GTF 精确计算。

## 3. 实测 BAM 覆盖率（3 样本 × 5 关键位点）

工具：`samtools depth` 在全 BAM 上扫描指定位点

| Sample | Platform | total cells | TP53 R273H | TP53 R282W | ALK L1196M | EGFR L858R | KRAS G12D |
|---|---|---|---|---|---|---|---|
| RM260424-2 | xingeyuan_v3 | 16,444 | 135 | 142 | 47 | 65 | 530 |
| RM260414-3 | dapu | 4,524 | 85 | 102 | **0** | **0** | 27 |
| WBC-20250821-3 | dapu | 24,115 | 29 | 34 | **0** | **0** | 53 |

**核心发现**：
- 即使是全 BAM（无 barcode 过滤），EGFR L858R 和 ALK L1196M 在 dapu 样本上**完全没有 read**（0 depth），与 mRNA 距 polyA > 4 kb 的预测吻合
- TP53 hot-spots（MARGINAL 区）有 ~30-140 reads/位点/样本，看起来"还行"，但要 **per-cell 除一下** —— 平均 0.001-0.009 reads/cell/位点
- KRAS G12D 在 RM260424-2 上有 530 reads，但分布在 16444 个 cell 上 = 0.032 reads/cell

## 4. Per-cell Confident_CNV 覆盖率 — 决定性测试

**协议**：用 RM260424-2 已有的 pool BAM (500 T + 500 Mono + 18 ConfCNV)，按 cell-class 拆分位点覆盖

**结果**（双位点验证）：

| Hot-spot | Total cells with any read | T_Cell | Monocyte | **Confident_CNV (of 18)** |
|---|---|---|---|---|
| KRAS G12D (chr12:25245350) | 18 | 8 | 10 | **0 / 18** |
| TP53 R282W (chr17:7673776) | 14 | 6 | 8 | **0 / 18** |

**18 个 Confident_CNV candidate 在最 favored 的两个位点上都 0 命中**。

**期望计算**：
- ConfCNV cells 平均 ~31k reads/cell（vs T 318k、Mono 93k —— ConfCNV reads 数最少）
- 即使按 RM260424-2 整体平均覆盖率（0.03 reads/cell at KRAS G12D），18 cells = 0.55 reads expected
- Plus dropout：候选细胞 KRAS 表达量未必高
- 观测 0 / 18 与期望 < 1 一致

**Per-cell mutation calling 物理不可行的确凿证据。**

## 5. 救场可能性评估

| 路径 | 可行性 | 备注 |
|---|---|---|
| 仅用 TP53 hot-spots (MARGINAL 但有覆盖) | ❌ 0/18 ConfCNV 命中 | 即使是"最好"的位点也 0 |
| Pool 18 ConfCNV 合并做 bulk mutation call | ❌ 期望 < 1 read | 失去 per-cell resolution 且仍 underpowered |
| 仅在 SCLC 大 ConfCNV 样本（如 WBC-20250724-1 138 CNV）跑 | ⚠️ 期望 138 × 0.03 = 4 reads at TP53 | 这是 healthy donor + HeLa spike，不是真患者；样本里没有真 SCLC + 138 CNV 的组合 |
| 5' chemistry 重测 | ❌ 项目外 | 三平台全 3' chemistry |
| 等待项目获取患者原发灶 VCF | ❌ 短期不可控 | 用户已确认没有 NGS 数据 |

## 6. 总验收结论（2026-05-24 二次更新）

### 6.1 第一轮 verdict（待修正）
~~Cellsnp-lite + 癌种 hot-spot panel ⇒ NO-GO 在本项目 3' chemistry 数据上。~~

### 6.2 二次扩展（用户要求测全部 SCLC + NSCLC 胸水）后
扩到 11 个 SCLC + 2 个 NSCLC 胸水后，发现 **NSCLC 胸水 CTC-20260101-1 是 outlier**：735 Confident_CNV，hot-spots 覆盖率 1.5-7.9%。重新跑 mpileup 看实际 base composition：

| 位置 | depth (ConfCNV-only) | mutant reads | 解读 |
|---|---|---|---|
| EGFR L858R | 19 | **0** | WT-only |
| EGFR T790M | 6 | 0 | WT-only |
| 全 BAM (16,444 cells) L858R | 51 | **0** | 仍 WT-only |

**全 BAM 51 reads 0 mutant，binomial P(0 | MAF=50%) = 5 × 10⁻¹⁶** — 不可能是 allele dropout。

**患者组织 NGS 是 EGFR L858R+，但 PE 里的循环 tumor 不携带 L858R**。

### 6.3 最终 verdict — 三类用途分类

**Cellsnp-lite for "confirm CTC identity via driver mutation" ⇒ NO-GO**：
- SCLC: 0/35 命中（覆盖率不够）
- NSCLC 胸水: 51 reads, 0 mutant（覆盖率够但 mutation 不在）

**Cellsnp-lite for "tissue NGS vs CTC clonal divergence detection" ⇒ UNCONFIRMED HYPOTHESIS（2026-05-24 同日 spike-in validation 失败后降级）**：
- N=1 anecdotal: CTC-20260101-1 显示 CTC clone ≠ tissue clone
- Spike-in validation 失败：KRAS G12 codon 100% intron skip (3 个 cell lines)，TP53 R175H sample-dependent，没有 L858R+ spike-in available
- 详见独立文档 [`tissue_ctc_clonal_divergence_finding_20260524.md`](./tissue_ctc_clonal_divergence_finding_20260524.md) 和 [§5.4 lessons_learned](../../../lessons_learned.md#54-spike-in-cellsnp-validation-failure--divergence-finding-unconfirmed-2026-05-24)
- **不进入 production assay**，仅作研究方向存档

**Cellsnp-lite for "veto immune-cell false positives" ⇒ NO-GO**：
- 同 TRUST4 SUNSET 理由（ambient + 不分 subclone）

**核心物理证据（保持有效）**：
1. EGFR / KRAS / BRAF / PIK3CA / CTNNB1 临床主要驱动突变 mRNA 距 polyA 均 > 3000 bp，3' chemistry 物理上 capture 稀疏
2. 唯一覆盖率非零的 TP53 hot-spots（1500-1900 bp）在 SCLC 18 个 Confident_CNV cell 上 **0 / 18 命中**
3. 即使 NSCLC PE 高 ConfCNV（735）+ 充分 coverage（51 reads at L858R），实际 mutation 0 → 驱动突变可能根本不在 PE clone 里

**Lessons learned**：
- 加 §0.5 ROI 戒律应用：本审计 30 分钟，避免了下游 cellsnp-lite 安装 + 配置 + 跑测试 + 调试的 3-5 小时投资
- 加 §0.4 反例觉察戒律：a priori 距离估算大多严重错误，必须用 GTF + 实测 BAM 双向验证

## 7. 下一步：§7 优先级再确认

cellsnp-lite NO-GO → §7 五大方向中可剩余有意义的只有：

| 方向 | 状态 | 备注 |
|---|---|---|
| **#4 Sierra (APA)** | 🥇 **唯一可行 BAM 层正向证据** | APA 信号 = 3' UTR 比例，3' chemistry 天然适配 |
| #2 scTE (TE/ERV) | 备选 | 不依赖 specific 位点，但 ambient 污染敏感度未知 |
| #3 Virome | 队列依赖 | 看患者是否含病毒驱动型；SCLC/NSCLC 主流不是 |

**强烈建议**：直接跳到 Sierra demo，并在跑之前再做一次 ROI 估算 —— 问 "Sierra 给出 'APA 截短分数' 后，对现有 CNV / WBC similarity 体系增量多少 anti-evidence 或 pro-evidence？" 如果增量不明显，Sierra 也 NO-GO，全 BAM 层 SUNSET。

**Footnote (2026-05-24 同日更新)**：原 "Tissue-CTC clonal divergence detection" 路径在 spike-in validation 失败后**也降级为 UNCONFIRMED HYPOTHESIS**。Cellsnp-lite 整体 SUNSET，不进入任何 production 工作流。详见 [§5.4 lessons_learned](../../../lessons_learned.md#54-spike-in-cellsnp-validation-failure--divergence-finding-unconfirmed-2026-05-24)。下一步进 Sierra (APA)。

## 8. 工作目录

- `/path/to/scRNA-results/_cellsnp_audit/hotspot_panel.tsv` — 25 hot-spots curated panel
- `/path/to/scRNA-results/_cellsnp_audit/compute_polyA_distance.py` — GTF parser
- `/path/to/scRNA-results/_cellsnp_audit/hotspot_polyA_distance.tsv` — full result table

GTF reference: `/path/to/raw-matrices/GRCh38-2020-A/genes.gtf` (GENCODE v32, hg38)

---

**文档结案** 2026-05-24. 待 §7 重新审视后决定是否进入 Sierra demo。
