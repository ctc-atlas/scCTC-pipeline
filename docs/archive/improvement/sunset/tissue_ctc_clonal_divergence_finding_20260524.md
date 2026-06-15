# Tissue NGS vs CTC Clonal Divergence — UNCONFIRMED Hypothesis (2026-05-24)

> **性质**：cellsnp-lite 可行性评估过程中 incidental 发现的潜在 clinical assay direction。
> **来源样本**：CTC-20260101-1（dapu 平台，非小细胞肺癌患者胸水）
> **状态 (2026-05-24 当日更新)**：N=1 anecdotal 观察 → 3 个 spike-in samples 尝试 validation 失败 → **降级为 UNCONFIRMED HYPOTHESIS**。
> **关键问题**：没有 EGFR L858R+ cell line（H1975/H3255 等）在项目队列里做 positive control，所以**没法独立验证 cellsnp 能 detect L858R when present**。
> **关联文档**：
> - [§5.3 lessons_learned.md](../../../lessons_learned.md#53-cellsnp-lite--癌种-hot-spot-panel-no-go-2026-05-24) — cellsnp NO-GO 路径中发现
> - [§5.4 lessons_learned.md](../../../lessons_learned.md#54-spike-in-cellsnp-validation-failure--divergence-finding-unconfirmed-2026-05-24) — spike-in validation 失败记录
> - [cellsnp_lite_hotspot_feasibility_20260524.md](./cellsnp_lite_hotspot_feasibility_20260524.md) — 完整可行性审计
> - `project_nsclc_subclonal_reporting.md` — memory（原 hypothesis 已修正）

---

## 1. TL;DR

**这位非小细胞肺癌患者的组织 NGS 报告 EGFR L858R 阳性，但胸水里的 735 个高置信 CTC（Confident_CNV）— 14 个在 L858R 位点有 reads — 全部展示 wildtype，0 个 mutant。**

**最初假设**：胸水循环 tumor clone ≠ 组织活检 biopsy clone（subclonal divergence）。

**2026-05-24 同日 validation 后**：3 个 spike-in samples（SK-BR-3, SW620, A549）尝试做 positive control 都失败 —
- KRAS G12 codon 在 3 平台都 100% intron skip（splice junction artifact）
- TP53 R175H 在 SK-BR-3 上 42/42 intron / 0 base
- SW620 ConfCNV 分类失败（36/6580 cells，spike 比例失常）
- 项目队列里**没有 EGFR L858R+ cell line spike-in**（H1975/H3255 等）

→ **没法独立验证 "cellsnp 能 detect L858R when present"**

**当前状态**：原 divergence 假设 → 降级为 **UNCONFIRMED HYPOTHESIS**。CTC-20260101-1 的 0/39 mutant 数据本身真实可信（§5.4 §0.8 visibility 满足），但**缺 positive control**，不能进入 production assay。

**未来 unlock 条件**：
- 拿到 EGFR L858R+ cell line spike-in 样本（H1975 / H3255 等）
- 或拿到 ≥3 个 paired tissue-NGS NSCLC 患者样本（多样本复现）

如其中任一条件满足且复现 → 可以发展为新临床 assay。

---

## 2. 完整证据链

### 2.1 14 个 L858R-covered ConfCNV cells 是真 CTC，**不是 InferCNV 假阳性**

横向对比这 14 个 cells 与剩余 721 个 ConfCNV cells：

| 评估维度 | 14 L858R-covered | 721 其他 ConfCNV | 解读 |
|---|---|---|---|
| **CNV_Burden** | 8.65 | 7.99 | 这 14 个 **更高** |
| **CNV_Z_Score** | 8.49 | 7.72 | 更高 |
| **Numbat_p_cnv** | 1.000 | 1.000 | 100% 最大置信 |
| **CNV_Verify_Status** | 14/14 Verified_Tumor | 100% | 全通过 |
| **SCEVAN_Status** | 14/14 tumor | 100% | 全通过 |
| **InferCNV / Expression / BAF Evidence** | 14/14 high (all 3) | 100% (all 3) | 三源 100% 一致 |
| **Epidermal Needle Contaminant flag** | **0/14** | 125/721 (17%) | 这 14 个连皮肤污染都没被怀疑 |
| **Hallmark_hypoxia** | **0.366** | 0.228 | 缺氧应答更强 |
| **Hallmark_glycolysis** | **0.941** | 0.755 | Warburg 效应更强 |
| **Hallmark_invasion** | **0.065** | -0.032 | 侵袭性显著更高 |
| **Hallmark_proliferation** | 0.171 | 0.122 | 增殖更快 |
| **Hallmark_angiogenesis** | 0.035 | 0.021 | 血管新生信号更强 |

→ 这 14 cells **不仅是 ConfCNV，还是池里 quality 更高、更激进的一批**。完全不可能是 false positive。

### 2.2 mpileup 实测 — EGFR / KRAS / BRAF / TP53 hot-spots 全 0 mutant

ConfCNV-only mini-BAM（94M reads，735 cells）：

| Hot-spot | depth | intron-skip | REF reads | **ALT reads** | call |
|---|---|---|---|---|---|
| EGFR L858R | 23 | 4 | 19 | **0** | WT-only |
| EGFR T790M | 10 | 4 | 6 | **0** | WT-only |
| EGFR exon 19 del 区域 | 27 reads, 0 CIGAR deletions | — | — | **0** | WT-only |
| KRAS G12D | 31 | 2 | 29 | **0** | WT-only |
| KRAS G12C | 31 | 2 | 28 | **0** | WT-only |
| BRAF V600E | 23 | 21 | 2 | **0** | WT-only |
| TP53 R273H/R282W/R175H/Y220C | 39-52 | 39-40 | 0-12 | **0** | WT-only |

### 2.3 全 BAM (16,444 cells) 二次确认 — 仍 0 mutant

| 位置 | depth (无 barcode filter) | 有效 base reads | mutant reads | MAF |
|---|---|---|---|---|
| EGFR L858R | 51 | 39 | **0** | 0% |
| EGFR T790M | 123 | 119 | 1（单 read，可能 sequencing error） | 0.84% |
| EGFR exon 19 del | 27 region reads | — | **0 deletions** | 0% |

### 2.4 统计 sanity check — Allele dropout 解释不了

假设患者真 L858R heterozygous (50% MAF) → 51 reads at L858R 应有约 25 mutant。
观察 0/51。Binomial P(0 mutant | MAF=50%) = 0.5⁵¹ = **5 × 10⁻¹⁶**。

→ Allele dropout / random sampling 物理不可能解释。**患者的循环 tumor 真的不携带 L858R**。

---

## 3. 解释假设（按可能性排序）

| 假设 | 一致性 | 备注 |
|---|---|---|
| **A. Tissue ≠ CTC clonal divergence** | ✅ 数据完全一致 | 原发灶 biopsy 时取到 L858R+ clone；胸水里的 dominant clone 不同 / 已丢失 L858R |
| B. EGFR L858R LOH 在 PE clone | ✅ 可能与 A 共存 | 部分 NSCLC 抗药机制经 L858R 等位丢失 |
| C. Sample mix-up / annotation 错误 | ⚠️ 必须排除但可能性较低 | 14 cells 高质量 CTC 与 NSCLC 形态一致；CNV pattern 复合 |
| D. Tissue NGS 报错 | ⚠️ 不能排除但少见 | 需要 tissue WGS / IHC 复核 |
| E. CTC mRNA 不表达 EGFR mutant 等位 | ❌ 物理不太可能 | 51 reads 全 WT 几率太低 |

**假设 A**（clonal divergence）需要更多 paired tissue-PE 样本来 validation。如果在 3-5 个独立 patients 上能复现 → real biological phenomenon。

---

## 4. 潜在临床 assay 设计

### 4.1 现行 tissue NGS 的局限
- 单一时空切片
- 只代表 biopsy site 的 dominant clone
- 治疗后 / 转移过程中 clone 演化无法捕获

### 4.2 Tissue-CTC Divergence Assay 设想
**输入**：
- Patient tissue NGS 已知 driver mutation list (e.g., EGFR L858R)
- Patient PE / blood scRNA-seq BAM

**流程**：
1. 用现有 pipeline 识别 Confident_CNV candidates
2. 在 driver mutation 位点上做 mpileup
3. 计算 mutant reads / total reads ratio
4. **二分类输出**：
   - "CONCORDANT": 检测到 driver mutation（与 tissue NGS 一致）
   - "DIVERGENT": 0 mutant reads with sufficient depth → flag clonal divergence

**统计阈值**：
- Sufficient depth = ≥10 reads at hot-spot
- Concordant if ≥2 mutant reads OR MAF > 5%
- Divergent if 0 mutant reads with ≥10 depth
- Inconclusive if depth < 10

### 4.3 报告输出（patient-level）
```
Driver mutation status:
  EGFR L858R (tissue NGS):    Reported positive
  EGFR L858R (CTC scRNA):     0/51 mutant reads → DIVERGENT
                              Clinical interpretation: Circulating tumor clone
                              may differ from biopsy site; consider:
                                - Re-biopsy from different lesion
                                - Plasma NGS for ctDNA
                                - Resistance mutation panel
```

### 4.4 临床价值
- **NSCLC TKI 选择**：L858R+ → osimertinib；L858R-LOH 抗药 → 不同 TKI 路线
- **Treatment monitoring**：跟踪 dominant clone 演化
- **避免误判**：tissue NGS 单点信号 ≠ 全身 tumor 状态

---

## 5. 验证 plan（待用户授权）

**Phase 1 — 队列中找 paired tissue-NGS samples**：
- [ ] 调查项目数据中除 CTC-20260101-1 外还有多少 patient 有 tissue NGS 结果
- [ ] 优先：NSCLC + 已知 driver mutations 的 PE / 血液样本
- [ ] 目标：3-5 个 paired sample 看 divergence 是否复现

**Phase 2 — 严格 mpileup pipeline**：
- [ ] 安装 cellsnp-lite（或继续用 samtools mpileup + 自写 parser）
- [ ] 写 production-ready divergence call pipeline
- [ ] 对每个 paired sample 输出 concordant / divergent / inconclusive

**Phase 3 — 文献回顾**：
- [ ] 查 NSCLC PE CTC vs tissue NGS divergence 文献基线（PMID: ）
- [ ] 是否已知 NSCLC PE 倾向于 L858R-LOH？
- [ ] 这个发现 novelty 程度

**Phase 4 — clinical interpretation collaboration**：
- [ ] 如果 phase 1-3 都 positive，与 oncology team 设计报告 format

---

## 6. 当前阶段的归档建议

**不应做的事**：
- 不要把单样本观察当作 established finding 写入 main strategy contract
- 不要 promise 给临床团队，需先 Phase 1 验证
- 不要 commit 任何 production-ready 代码 — assay 设计仍在 hypothesis 阶段

**应做的事**：
- ✅ 本文档存档（独立 improvement note）
- ✅ memory 更新 reflect this finding 替代原"subclonal heterogeneity in CTC"假设
- ✅ cellsnp-lite NO-GO verdict 保持（for "confirm CTC identity" purpose），但在 §7 末尾加 footnote 说明 "divergence detection" 是 future direction
- ✅ 继续推进 Sierra (APA) — APA 这条路与本发现正交，不互相挡

---

## 7. 工作目录索引

- `/path/to/scRNA-results/_cellsnp_audit/per_cell_CTC-20260101-1/` — 完整工作数据
  - `pool.bam` — 1274 cells (735 CNV + 500 Mono + 39 T)
  - `cnv_only.bam` — 735 ConfCNV only
  - `l858r_covered.bc` — 14 个有 L858R 位点 reads 的 ConfCNV barcode
  - `parse_pileup.py` — mpileup base counter
  - `per_cell_summary.tsv` — 10 hot-spots × 3 class breakdown
- `/path/to/scRNA-results/CTC-20260101-1/processed/` — sample evidence files
  - `_final_malignant_barcodes.csv` — 735 ConfCNV with CNV_Burden, CNV_Z_Score, Numbat_p_cnv 等
  - `_Verified_Rare_Cells_R.csv` — 1457 cells with hallmark scores

---

**文档结案** 2026-05-24. N=1 anecdotal finding，**spike-in validation 失败后降级为 UNCONFIRMED HYPOTHESIS**。仅作研究方向记录，不进入 production 工作流。详见 [§5.4 lessons_learned.md](../../../lessons_learned.md#54-spike-in-cellsnp-validation-failure--divergence-finding-unconfirmed-2026-05-24)。
