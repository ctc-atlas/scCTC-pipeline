# BAM 层"暗物质"特征 5 方向 — Revisit 评估提案（2026-05-26） [SUNSET 2026-05-26]

> **STATUS — 2026-05-26 SUNSET 全 5 方向**：cheap audit 已执行，详细结果 + 意外发现 + follow-up 列表见
> [`bam_dark_matter_5_treasures_audit_results_20260526.md`](./bam_dark_matter_5_treasures_audit_results_20260526.md)（同目录 companion 文档）。
> 数据盘 cache 副本：`/path/to/scRNA-results/_bam_dark_matter_audit_20260526/AUDIT_RESULTS.md`。
> mtDNA（per-cell chrM depth 1.6-18.2x << 200x mgatk 要求）、ecDNA back-splice（A549 spike KRAS-only 细胞系"检出" ERBB2+CDK4+MDM2 多 driver 假阳性 + per-sample noise 800× 跨度）、
> XCI（HeLa monoclonal 阳性对照上 metric 无法检出 + chrX 1000G panel 在 3' UTR 上覆盖稀疏）三个 P1+P2 方向直接 SUNSET；
> scTE per-family + A-to-I editing 因 gate logic（P1+P2 GO 才解锁）连带 SUNSET。
> §5.6 BAM 层整体关闭的 meta-pattern 再次得到确认。本文档保留供方法论参考。
> 详见 `docs/lessons_learned.md` §5.9 + §0.14-0.16 候选戒律。

---

> **性质**：本文档不是 SUNSET 翻案。§5.6 "BAM 层 forensic mining 整体关闭" 的结论针对的是已测的 5 个方向（splice_ambient / TRUST4 / cellsnp hot-spot panel / Sierra APA / scTE-as-multi-mapper-fraction / Virome）。本文评估**未测或测过相似但不同维度**的 5 个方向是否值得有限度重启 cheap feasibility check。
>
> **来源**：2026-05-26 外部生信专家提交的"3' chemistry 完美契合的 5 个暗物质宝藏"方向梳理。本文档先做戒律对照 + ROI 框架审查，advisor 反复评估后再决定是否走 §0.5 cheap audit。
>
> **决策门**：本提案的产物只能是 (a) 一个或多个 cheap audit 脚本 + 30-90 分钟 feasibility 实测，**不直接进入 production**；(b) 任何方向继续走，必须先过 §0.5 + §0.9 + §0.1。

---

## 0. 与既有 SUNSET 的边界

| 既有 SUNSET 方向 | 已封盖的范围 | 本文方向是否同源 | 区分 |
|---|---|---|---|
| §5.1 splice_ambient | per-cell uf signal-to-noise 太低 | 不同 | 与 mtDNA / XCI / A-to-I / scTE expression / chimeric back-splice 无关 |
| §5.2 TRUST4 | per-cell V(D)J 被 ambient B-BCR 污染主导 | 不同 | 5 个方向都不依赖 V(D)J 拼装 |
| §5.3 + §5.4 cellsnp hot-spot panel | 癌种 hot-spot 在 3' chemistry 上多 splice-junction 不可测 | **部分同源**：A-to-I 编辑也是 base-mismatch；XCI 复用 cellsnp 的 1000G phasing panel pileup | A-to-I 不依赖癌种 hot-spot，依赖**全局编辑率**统计；XCI 仅看 X 染色体 het SNP balance，不做 mutation calling |
| §5.5 Sierra (APA) | APA 与现有 12 hallmark redundant，AUC 增量 0% | 不同 | 5 方向无 APA |
| §5.5 scTE 测试范围 | **仅测了 NH:i>1 multi-mapper fraction（标量）**，给 AUC=0.973，与 glycolysis 组合仅 +0.007 增益 | **相似但不同**：专家提的是 per-TE-family expression（LINE-1 / Alu / ERV 分开），是高维特征空间，不是标量 | 需要明确 §5.5 NH:i fraction 与 scTE per-family quantification 在 ConfCNV vs Mono 分离上是否同源 |
| §5.5 Virome | 队列内 0 HBV+ 候选 cell，结构性不可测 | 不同 | 5 方向无 viral detection |
| Phase 2 fusion caller (commit 67c9108) | EXPERIMENTAL：基于 STAR Chimeric.out.junction + clustered breakpoint ≥3 reads + §0.11 healthy WBC blacklist；CTC-20260101-1 CD74-ROS1 唯一已验证 case (N=1) | **部分同源**：方向 5 第一项（fusion）已在 production 路径；**新增**第二项（ecDNA back-splicing）目前未实施 | 仅 ecDNA back-splicing 是新方向 |

**结论**：5 个方向里
- 方向 1 (mtDNA)、方向 3 (XCI)、方向 4 (A-to-I) **完全没测过**，值得评估。
- 方向 2 (scTE per-family) 与 §5.5 测的 NH:i fraction 是**相似但不同维度**，值得 30 分钟正交性测试再判断。
- 方向 5 拆开：fusion 不重做（已 Phase 2 EXPERIMENTAL）；**ecDNA back-splicing detection** 是 fusion caller 的新增能力，值得评估是否能直接复用 `Chimeric.out.junction` 文件。

---

## 1. 五个方向 — 戒律预审

### 1.0 两条评估轨道（advisor 反馈关键修订）

**核心认识**：5 个方向不是同质的 "ConfCNV vs Mono discriminator"。它们分两类，必须用不同的成功标准评估，否则会用错的 gate (§0.9 marginal AUC) 把真正有突破性的方向（mtDNA / XCI / ecDNA）误 SUNSET。

| Track | 方向 | 信号性质 | 成功标准 | 失败标准 |
|---|---|---|---|---|
| **Track A — Discrimination** | scTE per-family, A-to-I editing | "肿瘤 vs 非肿瘤" 二分类 expression-based feature | Marginal AUC gain ≥1% over best hallmark linear classifier (per §0.9) | Marginal gain <0.5% |
| **Track B — Lineage / SV readout** | mtDNA Heteroplasmy, XCI Skewing, ecDNA back-splicing | 回答矩阵层**根本无法回答**的问题（克隆来源 / 染色体外结构） | 见下面各方向 Track B-specific 准则 | 信号不可读或队列结构性不足 |

**Track B 各方向的 specific 成功标准**：

- **mtDNA**：≥X% (建议 ≥30%) 的 ConfCNV cells 共享 ≥3 个 chrM heteroplasmic SNV，**且** <1% 的 Ref_Mono cells 携带相同 SNV 组合
- **XCI**：女性患者 CTC 群体在 X 染色体 het SNP 上 AF 分布 entropy 显著低于同样本 Ref_Mono（CTC → bimodal at 0/1，Mono → centered at 0.5）
- **ecDNA back-splicing**：在 NSCLC 患者样本的 EGFR / MYC 区域，候选 cell 的 same-gene back-splice reads count 显著高于 healthy WBC 同位点 baseline（且过 §0.11 blacklist）

**为什么 Track B 不用 §0.9 AUC gate**：mtDNA / XCI / ecDNA 的 value 不是"比 hallmark glycolysis 更好地区分 tumor vs WBC"，而是 **answer a question matrix layer cannot**：
- "这 735 个 ConfCNV 是否来自同一祖先克隆？" — 矩阵层无 lineage tracing
- "这群 CTC 是否单克隆？" — 矩阵层无 allele-specific readout
- "EGFR 是否在染色体外环上？" — 矩阵层无 DNA structural readout

如果它们工作，应该在 §5.6 "矩阵层结构性空白" 的论证下直接 production-grade，**而不是再去和 hallmark 比 AUC**。

### 1.1 戒律框架（两轨共用的硬性 gate）

每个方向必须先过以下硬性 gate（任何一条不过直接 NO-GO，无论 Track A or B）：

| Gate | 来源 | 评估方式 |
|---|---|---|
| G1: §0.6 距 polyA 距离 | 3' chemistry 物理 | 用 GTF cumulative exonic distance 算 |
| G2: §0.8 position visibility | mpileup base/intron 比例 > 70% | 在至少 2 个样本上 spot-check |
| G3: §0.1 多样本可得 | 不能单样本下 GO/NO-GO | 需明确多样本 + 跨平台测试方案 |
| G4: §0.2 必带 Ref_Monocyte 对照 | per-cell ambient 量化 | 测试设计必须包含 Mono baseline |

**Track A 专属 gate**：

| Gate | 来源 | 评估方式 |
|---|---|---|
| G5-A: §0.9 矩阵层 baseline marginal gain | ConfCNV vs Mono AUC 增量 ≥1% | 需算 baseline AUC + new feature AUC |
| G6-A: §0.5 ROI / 增量信息 | vs 现有 stack 的 orthogonality | hallmark / CNV / WBC similarity 相关性 |

**Track B 专属 gate**：

| Gate | 来源 | 评估方式 |
|---|---|---|
| G5-B: 矩阵层结构性空白 | §5.6 meta-pattern | 必须明确 articulate 矩阵层为何完全无法 produce 该信号 |
| G6-B: Lineage/SV 信号 specificity | 直接 measurement | per-direction success criterion (见 §1.0 表) |

---

### 1.2 方向 1：mtDNA Heteroplasmy（mgatk）

**核心 claim**：CTC 是单克隆群体，会在 chrM 的若干位点共享 heteroplasmic SNV（同祖先钢印）。正常 WBC 是多克隆，heteroplasmy pattern 杂乱。

**Track**：B (Lineage readout) — **不**应用 §0.9 AUC gate

**戒律对照**：
- **G1 polyA 距离**：✅ **比核基因组 hot-spot 显著更友好**，但**不是均匀**。chrM 13 条 polyadenylated mt-mRNA 各有自己的 3' end，3' chemistry reads 会**集中在这 13 个 3' end 附近**，而不是 uniform across 16.5 kb。无内含子的好处仍成立（免疫 §0.8 splice artifact），但 per-position coverage 分布**必须实测验证**，不能 a priori 假设。
- **G2 position visibility**：✅ 无 splice junction，base reads / 总 depth ≈ 100% 在有 reads 的位点上成立；但**没有 reads 的位点 ≠ visible**。
- **G3 多样本**：⚠️ 需明确测试方案 — 至少 3 样本 × 2 平台。
- **G4 Mono 对照**：⚠️ 关键 — Mono 在 chrM 上也有自然 heteroplasmy（年龄相关 CHIP-like），必须量化"WBC 多克隆杂乱 vs CTC 单克隆共享" 的实际可分性。
- **G5-B 矩阵层结构性空白**：✅ 矩阵层无任何 lineage tracing 能力。即使所有 ConfCNV 都有相同的 hallmark glycolysis 高分，仍无法回答"它们是同祖先 vs 独立起源"。
- **G6-B Lineage signal specificity**：见 §1.0 表 — ≥30% ConfCNV 共享 ≥3 chrM SNV + Mono <1% carry rate。

**已知风险 / 必须 cheap audit 验证的假设**：

1. **3' UMI 在 chrM SNV 上的有效深度且 reads 集中在 13 个 mt-mRNA 3' end** — mgatk 文档要求 **≥200x per position per cell** 才能可靠 call heteroplasmy。**实际 per-position depth 不均匀**：reads 集中在 ND1/ND2/COX1/COX2/ATP6/ATP8/COX3/ND3/ND4L/ND4/ND5/ND6/CYTB 这 13 条 mRNA 的 3' end ±200bp，其他位置 coverage 可能极低。可信 SNV calling 区域可能只有 ~2-3kb 而非 16.5kb。
2. **mgatk pipeline 在 droplet/microwell DLD-chip 数据上是否能跑通** — mgatk 是 10x 标准设计，DLD-chip 的 microwell 平台 (xingeyuan_v3) 可能需要 chemistry-specific 调整。
3. **Heteroplasmy SNV 的单克隆共享强度** — 这是核心实验问题：CTC 群体（如 CTC-20260101-1 的 735 ConfCNV）是否在某个 chrM 位点上 ALL 共享一个稀有 heteroplasmy？或者是否每个 CTC 自己独立？
4. **跨样本 / 跨患者 reproducibility** — 同患者多 sample（如 PT_RM260417 4 样本）的 CTC 是否共享同一 mtDNA SNV？这是 lineage tracing 的 ground truth 验证。
5. **Clonal T-cell confounder (advisor 2nd-round 指出)** — T cells 在癌症患者中可能有 expanded clonal populations（TCR 同源克隆），它们也会自然共享 mtDNA heteroplasmy。如果只对比 CTC vs Mono，clonal T expansion 也会通过 "≥30% shared SNV" 测试。**必须同时测 Ref_T_Cell**：若 Ref_T_Cell 也 ≥30% 共享 SNV（且 carry rate >5%），metric 在 detect "general clonality" 而非 CTC-specific lineage tracing → 该 metric 失效。

**Cheap audit 提案**（**realistic 估算 1-1.5 小时**，含 mgatk install 时间）：
- 选 CTC-20260101-1（735 ConfCNV + 充分 Ref_Monocyte + Ref_T_Cell — T barcode 提取脚本已在 §5.2 TRUST4 工作中现成）
- Phase A (15 min)：`samtools depth -r chrM` 看 ConfCNV vs Mono **vs Ref_T_Cell** 的 per-cell-per-position chrM coverage 分布，特别关注**13 条 mRNA 3' end 区域 vs 中间 region** 的差异
- Phase A 决策：
  - 如果 13 个 3' end 区域 P50 cell coverage < 50x → **结构性不可测，NO-GO**
  - 如果 ≥ 100x in 3' end 区域 → 进入 Phase B
- Phase B (45-60 min)：装 mgatk + 跑该样本（所有三类 cell 一起跑），看能 detect ≥3 个 ConfCNV-shared heteroplasmy SNV 否，**同时检查这些 SNV 在 Ref_T_Cell 的 carry rate**
- Phase B 决策：
  - 满足 §4.1 mtDNA 起始阈值（包括 T cell carry rate <5%）→ conditional GO 走 §0.1 多样本扩展
  - 满足 ConfCNV-shared 但 T cell carry rate ≥5% → metric 检测 general clonality 不是 CTC-specific lineage → 降级 / SUNSET

**预期 verdict 分布**：
- 70% 概率：droplet 平台 chrM per-cell coverage 不足 → NO-GO
- 20% 概率：droplet 不足但 microwell (xingeyuan_v3) 可以 → conditional GO，仅 microwell 平台
- 10% 概率：跨平台都可 → 强 GO，最有突破性的方向

---

### 1.3 方向 2：scTE per-TE-family expression（与 §5.5 已测维度的差异化）

**核心 claim**：实体瘤 global hypomethylation 解除 LINE-1 / Alu / ERV 等远古转座子的 silencing，导致 CTC 在这些重复元件上 expression 显著高于正常 WBC（viral mimicry）。

**与 §5.5 测过的范围对比**：

| 维度 | §5.5 已测 | 本方向新增 |
|---|---|---|
| 测量对象 | per-cell NH:i>1 multi-mapper fraction（标量） | per-TE-family expression matrix（多维向量：LINE-1 / Alu / SINE / LTR / DNA transposon 5+ 大类） |
| 信息维度 | 1 维 | ≥5 维 |
| Hallmark redundancy | 已测 r=0.4-0.6 with glycolysis | **未测** — per-family expression 可能与 EMT / IFN response 强 redundant，也可能正交 |
| AUC gain over glycolysis | +0.007 | **未测** |

**Track**：A (Discrimination) — 应用 §0.9 AUC gate

**戒律对照**：
- **G1 polyA 距离**：⚠️ TE 元件有自己的 polyA 信号且广泛分布在 3' UTR，**部分免疫**。但 LINE-1 内部转录起始位点 (5' UTR ORF1/ORF2) 距 polyA 较远，仅 5' UTR 的 polyA-proximal 部分能被 3' chemistry 捕获。
- **G2 position visibility**：N/A — 不做 SNV calling，只统计 read count overlapping TE annotation。
- **G3 多样本**：✅ scTE 在多样本上跑 cheap，repeatmasker.gtf + featureCounts 即可。
- **G4 Mono 对照**：✅ 必带，且关键 — WBC 也有低水平 LINE-1 expression（年龄相关 + ambient）。
- **G5-A 矩阵层 marginal gain**：⚠️ **核心未知**。如果 LINE-1 expression 高度 correlate with EMT / IFN hallmark，则 redundant。
- **G6-A ROI**：⚠️ 如果 ConfCNV vs Mono AUC gain over best hallmark stack < 1% → 直接关闭。

**已知风险（必须 articulate specific 差异化 hypothesis 否则 demote 为 explicit re-SUNSET test）**：

§5.5 测的 NH:i>1 multi-mapper fraction 是**所有 TE family + 所有 ribosomal/segmental dup multi-mapper 的总和**，给 AUC=0.973、对 glycolysis 仅 +0.007 增益。逻辑上，per-family 是该总和的**子集 / 分量**，子集 AUC 通常 ≤ 总和 AUC。

**唯一合理的差异化 hypothesis**：multi-mapper 总和被 **ribosomal 假基因 / segmental duplication** dilute（这些与肿瘤生物学无关），导致 LINE-1 specific 信号被稀释。如果该 hypothesis 成立，LINE-1-only 在 ConfCNV vs Mono 上应给比 NH:i 总和**更高** AUC（不仅是 marginal 不同）。

如果 cheap audit 显示 LINE-1-only AUC ≤ NH:i 总和 AUC，**直接判定该方向是 §5.5 同源 → re-SUNSET**，不再 follow-up。

**坦诚预期**：~85% 概率 re-SUNSET，~15% 概率 LINE-1 specific 信号确实被稀释逻辑成立。优先级降为 P3 即反映这一点。

**Cheap audit 提案**（30-45 分钟）：
- 在 WBC-20250821-3（86 ConfCNV + 219 Mono in VRC）上跑 featureCounts with `dfam_repeats_hg38.gtf` 或 repeatmasker GTF
- 输出 per-cell × per-TE-family count matrix
- 算 ConfCNV vs Mono 的 per-family AUC + combined linear classifier AUC
- 对比 §5.5 已存的 hallmark stack AUC (0.989-0.994) **以及** NH:i 总和 AUC (0.973)
- **决策准则**：
  - LINE-1-only AUC ≤ NH:i 总和 AUC → SUNSET (§5.5 同源)
  - Marginal AUC gain over best hallmark < 0.5% → SUNSET
  - ≥ 2% → 进入 §0.1 多样本扩展测试

**注意 — 与方向 4 (A-to-I) 的生物学耦合**：TE de-repression 产生大量 dsRNA → ADAR enzyme 的天然底物 → A-to-I editing 升高。所以方向 2 和方向 4 **不是独立信号**，是同一 hypomethylation cascade 的两个不同 readout。如果方向 2 SUNSET，方向 4 不应被自动 SUNSET（enzyme activity readout 仍可能正交），但若两者都 GO，**必须**在 G6-A 矩阵层 redundancy check 时把两者**作为 combined feature** 测，避免 double-counting。

---

### 1.4 方向 3：X 染色体失活倾斜（XCI Skewing）

**核心 claim**：女性正常 WBC 在杂合 X SNP 上表现 50:50 双亲表达；CTC 单克隆 → 100% 单向 X 失活（极度倾斜）。复用现有 cellsnp（1000G phasing panel pileup）输出，零额外算力。

**Track**：B (Lineage readout) — **不**应用 §0.9 AUC gate

**戒律对照**：
- **G1 polyA 距离**：⚠️ X 染色体极长（~155 Mb），但 1000G phasing panel SNP **不是按 3' UTR 选的**。需要先 filter 出 X 染色体上落在 3' UTR / 距 polyA <2kb 的 SNP，再看 het 比例。
- **G2 position visibility**：⚠️ 需要在 X 染色体 het SNP 子集上重新算 base/intron 比例。phasing SNP 大多落在 intergenic / intron 区域，3' chemistry 上 base reads 比例可能很低。
- **G3 多样本**：⚠️ **限于女性样本数**。当前队列女性比例未知 — **必须先 audit metadata**。
- **G4 Mono 对照**：✅ Ref_Mono 应表现 ~50:50 expected biology baseline。
- **G5-B 矩阵层结构性空白**：✅ 完全空白 — 矩阵层无 allele-specific expression 能力，无法回答 monoclonal 问题。
- **G6-B Lineage signal specificity**：见 §1.0 表 — CTC AF 分布 entropy 显著低于 Mono baseline。

**已知风险**：
1. **队列性别 metadata 缺失** — 当前 `disease` 字段无 sex 信息，无法直接 audit。需要从 chrY 表达 / XIST 表达推断 sex（这本身是 §0 戒律 #10 警告的"用单基因推断身份"，但 XIST/chrY 是合法的多基因 sex inference）。
2. **CTC 必然 100% 单向 XCI 的假设需验证** — 转移瘤可能有多克隆起源（DCIS-like 重新激活），并非所有 CTC 群体都来自同一克隆。
3. **cellsnp SNP panel 在 3' chemistry 上的有效 het ratio reads / cell** — 即使 X 上有 100 个 SNP，每个 cell 平均落到的 het reads 可能只有 1-5 个，统计 power 不足。

**Cheap audit 提案**（**最 cheap，建议优先做**）：
- Step 1：在所有 93 sample 上批量算 chrY 总 expression + XIST expression，推断 sex（10 分钟）
- Step 2：识别女性患者 sample 子集（预计 10-30 个）
- Step 3：在 1 个女性 CTC sample（比如 CTC_20260102_1_dapu 乳腺癌患者）上：
  - 从 cellsnp 输出取 X 染色体 het SNP（DP ≥ 5, 0.2 < AF < 0.8）
  - 算 ConfCNV vs Mono 的 AF 分布 entropy / skewness
  - ConfCNV 应 → bimodal at 0 / 1；Mono 应 → centered at 0.5

**预期 verdict 分布**：
- 40% 概率：队列女性 + ConfCNV-rich sample 太少（<3 个） → 结构性不足，NO-GO
- 30% 概率：女性样本足够但 X 上 cellsnp 输出的 het SNP coverage 太低 → NO-GO
- 30% 概率：数据足够 → 进入正式 multi-sample 测试

---

### 1.5 方向 4：A-to-I RNA 编辑风暴（RNA Editome）

**核心 claim**：实体瘤过表达 ADAR1，导致 RNA 全局 A→G 编辑率显著高于正常 WBC。Alu 重复密集分布在 3' UTR，与 3' chemistry 完美重叠。

**Track**：A (Discrimination) — 应用 §0.9 AUC gate

**与方向 2 (scTE) 的生物学耦合**：TE de-repression → dsRNA → ADAR substrate。两个方向不是独立信号，是同一 hypomethylation cascade 的两个 readout。详见方向 2 末尾说明。在 cheap audit 阶段两个方向独立测；任一进入正式集成时，必须 combined 测 redundancy。

**戒律对照**：
- **G1 polyA 距离**：✅ 3' UTR Alu 与 3' chemistry 几乎完美重叠。
- **G2 position visibility**：⚠️ 单个 editing site 的 base reads 比例需要逐位点查。**但本方向的 metric 是"全局编辑率"，可对 N 万个 A→G 位点求和，单位点 base coverage 不足可被 sample size 弥补**。
- **G3 多样本**：✅ Cheap，但需要 ConfCNV-rich + Mono-rich 样本对。
- **G4 Mono 对照**：✅ 关键 — WBC 也有正常 ADAR1 表达，需要量化基线编辑率。
- **G5-A 矩阵层 marginal gain**：⚠️ ADAR1 mRNA 表达本身已经在 hallmark IFN response signature 中（ADAR 是 ISG）。**本方向的关键差异化是：A→G 错配率是 ADAR enzyme activity 的 direct readout，而 ADAR mRNA 表达可能 post-transcriptional regulated**。需要测 enzyme activity readout 是否提供 incremental info over IFN signature。
- **G6-A ROI**：⚠️ 与 IFN hallmark 同源的风险高，但 enzyme readout vs mRNA expression 有可能正交。

**已知风险**：
1. **背景 sequencing error (≈0.1%) 会 dominant single-cell 上的 A→G mismatch 信号** — global editing rate 在 5-20% 之间（Alu 上），需要的样本 sum 是 ≥10000 A 位点 / cell 才能可靠分离 editing 与 seq error。
2. **REDItools / similar pipeline 在 single-cell 数据上的 throughput** — 全队列跑可能 24+ 小时，cheap audit 必须先在 1 sample × 1 chromosome 上 spot-check。
3. **§5.4 spike-in cellsnp 失败的 lesson** — A→G mismatch detection 本质和 SNV calling 同源，需要避免 splice junction artifact 污染。但本方向用 Alu 注释 filter，可绕开大部分 splice site。

**Cheap audit 提案**（**realistic 估算 1.5-2 小时**，含 REDItools setup + 单染色体 mismatch profiling）：
- 在 WBC-20250821-3 上：
  - Extract Alu intervals on chr1 from RepeatMasker（5 分钟）
  - per-cell 在 Alu 区域算 A→G mismatch count / total A base count（45-60 分钟，single-chromosome）
  - ConfCNV vs Mono 的 global editing rate 分布
  - 算 AUC vs IFN hallmark (ISG15 / IFI6 / OAS1 etc.)

**预期 verdict**：~50% 概率 redundant with IFN hallmark；~50% 概率提供 enzyme activity 独立 readout。

---

### 1.6 方向 5：Chimeric 文件深度挖掘（ecDNA back-splicing）

**Track**：B (SV readout) — **不**应用 §0.9 AUC gate

**与已实施 Phase 2 fusion caller 的差异（已 grep 验证 2026-05-26）**：

`R/13_clinical_genomics/fusion_caller.R` + `scripts/clinical_genomics/chimeric_scan_panel.py` 当前实现：以 `configs/clinical_panels/pan_cancer_panel.yaml` 的 partner_A / partner_B 区域 pair 为输入（EML4-ALK / CD74-ROS1 / RET 系列 / NTRK 系列等已知 fusion），只扫"两个区域之间的 chimeric junction"。**没有 same-gene back-splice 扫描逻辑** — verified by grep。

| 维度 | Phase 2 fusion (commit 67c9108) | 本方向新增 |
|---|---|---|
| 输入 | STAR Chimeric.out.junction | **同源** |
| Detection logic | 按 panel 内 partner_A × partner_B 区域 pair scan + clustered breakpoint ≥3 reads / 10bp bin + §0.11 healthy blacklist | **新增**：扫描同一基因内、左 read 起点 > 右 read 起点的反向 junction（back-splice） |
| 目标信号 | 跨基因 (inter-gene) 已知 fusion | **同一基因内**异常环状拼接 → ecDNA / 高 amplification 标志 |
| ecDNA biology | 未覆盖 | EGFR / MYC ecDNA 在 NSCLC / GBM 是关键 driver |

**戒律对照**：
- **G1 polyA 距离**：N/A — back-splice junction 不依赖 polyA proximity。
- **G2 position visibility**：N/A — chimeric junction 直接来自 STAR aligner 的 SA tag。
- **G3 多样本**：✅ Cheap — 93 样本的 Chimeric.out.junction 已全部生成（Phase 2 已铺）。
- **G4 Mono 对照**：✅ 必带。健康 WBC 也会有少量 circRNA 来源的 back-splice reads（已知 circRNA bg）。
- **G5-B 矩阵层结构性空白**：✅ **完全空白**。ecDNA 是 DNA-level 结构变异 readout，矩阵层无任何代理。
- **G6-B SV signal specificity**：见 §1.0 表 — EGFR/MYC 候选 sample 的 back-splice reads 显著高于 healthy WBC blacklist + circRNA bg。

**已知风险**：
1. **circRNA 是 normal 现象** — 约 10000+ 已知 human circRNA，正常 WBC 也表达。需要先建立 healthy back-splice blacklist。
2. **ecDNA 的 RNA-level signature 不一定唯一** — 高 amplification 也可以产生大量 back-splice reads，但 linear chromosomal amplification 也可能产生类似 reads。Definitive ecDNA call 需要 DNA-level evidence（Circle-seq），RNA-level 只能给 "ecDNA-like signature"。
3. **EGFR / MYC ecDNA biology 在 DLD-chip 队列中的 prior** — 当前 NSCLC 队列 ecDNA 阳性率未知。

**Cheap audit 提案**：
- Step 1：扫描所有 93 样本的 `Chimeric.out.junction`，提取同一基因内的 back-splice events（左 read 起点 > 右 read 起点 in 同一 strand）（30 分钟，纯 awk）
- Step 2：构建 healthy WBC back-splice blacklist（4+ healthy samples 共享的 back-splice junctions）
- Step 3：在 CTC-20260101-1 NSCLC + ConfCNV cells 上，filter 过 blacklist 后看 EGFR 区域 back-splice reads 是否富集
- 决策准则：
  - 0 candidate samples with EGFR back-splice reads > healthy bg → NO-GO（队列 prior 不足）
  - ≥1 candidate sample with 显著 enrichment → 进入正式 multi-sample 测试

**预期 verdict**：~60% 概率队列 ecDNA prior 不足；~40% 概率 NSCLC 患者样本能 detect EGFR ecDNA-like signature。

---

## 2. 优先级排序

按"突破性 × cheap audit 成本 × G1-G4 通过率 × Track B 结构性空白"综合：

| 优先级 | 方向 | Track | 理由 |
|---|---|---|---|
| **P1** | XCI Skewing | B | 最 cheap（复用 cellsnp + sex audit）；矩阵层结构性空白；30-60 分钟 |
| **P1** | ecDNA back-splicing | B | 复用 Phase 2 fusion 同一输入；矩阵层结构性空白；60-90 分钟 audit |
| **P2** | mtDNA Heteroplasmy | B | 最有突破性但实测风险最高（per-position chrM coverage 不均匀）；先 cheap depth audit (15 min Phase A) 再决定装 mgatk |
| **P3** | A-to-I editing | A | 与 IFN hallmark 同源风险高，且与方向 2 生物学耦合；1.5-2h |
| **P4** | scTE per-family | A | §5.5 NH:i 总和已测；本方向是 explicit re-SUNSET test，预期 85% 概率 fail；30-45 min |

**全部 P1+P2 cheap audit 总投入预算**：≤ 4 小时（不是 6 小时，更现实）
**P3+P4 总投入预算**：≤ 2.5 小时，且必须 P1+P2 至少一个 GO 才解锁

---

## 3. 强制 audit 输出格式

每个方向的 cheap audit **必须**输出（按 Track 拆开）：

**所有方向共通**：
1. **G1-G4 + Track-specific gate pass/fail 表**（pass=✅ / marginal=⚠️ / fail=❌）
2. **§0.1 多样本扩展可行性**：跨平台、跨患者类型 sample 数估算
3. **决策**：SUNSET / CONDITIONAL GO (specify conditions) / GO

**Track A (scTE, A-to-I) 额外**：
- ConfCNV vs Mono AUC vs 现有 hallmark stack baseline AUC
- Marginal AUC gain over best hallmark linear classifier
- 与方向 2/4 互相 redundancy 测试（若两个都进 P-test）

**Track B (mtDNA, XCI, ecDNA) 额外**：
- direction-specific lineage/SV signal 量化（mtDNA: shared SNV count + Mono carry rate；XCI: AF entropy ratio；ecDNA: back-splice reads count vs healthy baseline）
- 矩阵层结构性空白论证（**为什么矩阵层无法 produce 该信号**，必须 spell out 不能默认）

输出路径建议：`/path/to/scRNA-results/_bam_dark_matter_audit_20260526/`

---

## 4. 决策门 — 何时进入 production

**Track A 和 Track B 共通必须经过的 gate**：

1. ✅ 至少 **3 样本 × 2 平台**（§0.1）validation
2. ✅ Spike-in 样本（WBC + SK-BR-3 / SW620 / MDA-MB-231 / HeLa / A549）的 positive control 测试（§5.7 教训）
3. ✅ Healthy WBC blacklist build 完成（§0.11，特别是 fusion / chimeric / TE 等位点型 caller）
4. ✅ Benchmark panel 6-sample regression（§0 戒律 #23）summary.md FAIL = 0

**Track A (scTE, A-to-I) 专属 production gate**：

5A. ✅ Marginal AUC gain ≥ **2%** over 现有矩阵层 stack（§0.9）
6A. ✅ 与同 cascade 内其他 Track A direction combined AUC test，避免 double-counting

**Track B (mtDNA, XCI, ecDNA) 专属 production gate** — **不**用 §0.9 AUC gate：

5B. ✅ 信号在 ≥3 样本上 reproducibly 满足 §1.0 表中 direction-specific specificity 准则（见下 §4.1 具体数值）
6B. ✅ 跨平台一致性（droplet + microwell 至少一个 GO，且若两平台都可测则一致性应 ≥80%）
7B. ✅ Direction-specific negative control 通过：
   - mtDNA: Ref_T_Cell sanity check（见 §1.2 risk #5）
   - XCI: 男性患者样本（XY）作为 negative control，应 not detect skewing
   - ecDNA back-splice: 同 chromosome region 在 healthy WBC pool 的 back-splice baseline 必须 <候选 sample 信号的 1/3

### 4.1 Track B 具体起始数值阈值

这些是 cheap audit 进 production gate 的 starting numbers，可基于 audit 实测数据 calibrate，**但不允许 audit 阶段 punt**：

| 方向 | 起始阈值 |
|---|---|
| **mtDNA** | ≥30% 的 ConfCNV cells 共享 ≥3 chrM heteroplasmy SNV (VAF ≥10%)；同 SNV 组合在 Ref_Mono 中 carry rate <1%；**Ref_T_Cell 中 carry rate 也 <5%**（如 Ref_T_Cell 也 ≥30% 共享，metric 在 detect "general clonality" 而非 CTC-specific lineage，**降级或 SUNSET**） |
| **XCI** | 女性 ConfCNV cells 在 X-chr het SNP 上 AF 分布 entropy / 同样本 Ref_Mono entropy 比值 **< 0.5**（即 CTC entropy 至少比 Mono 低一半）；男性 ConfCNV 必须 ratio ≈ 1.0 (negative control) |
| **ecDNA back-splice** | 候选 sample 的 EGFR/MYC 区域 back-splice reads **≥ 5 reads (绝对值) 且 ≥ 3× max healthy WBC same-region baseline**（healthy 至少 4 sample pool）；候选 cell 内 back-splice/total-junction ratio ≥ Mono baseline 的 2× |

阈值可在 audit 完成后基于实测数据 update（如果数据指向更严格 / 更宽松，但**必须有数据支撑**，不能"感觉应该是 X"）。

---

## 5. 风险与已知失败模式

### 5.1 重蹈 §5.6 BAM 层关闭覆辙的风险

**Meta-pattern 警告**：§5.6 指出 "现有矩阵层 stack 已经把 single-cell scRNA 信息榨干"。本提案的 5 个方向必须直面这条 meta-pattern：

| 信号类型 | 是否在矩阵层已被覆盖？ | Track |
|---|---|---|
| Monoclonal lineage proof | **否** — 矩阵层无 lineage tracing 能力 → mtDNA / XCI 有独立空间 | B |
| Hypomethylation / TE expression | **部分** — IFN response / EMT hallmark 已间接覆盖；§5.5 NH:i 总和已测 | A |
| A-to-I editing activity | **部分** — ADAR1 mRNA 表达已在 IFN hallmark；与 TE 同 cascade | A |
| Structural variant (ecDNA / 同基因 back-splice) | **否** — 矩阵层无任何 DNA-level structural readout；Phase 2 fusion 只覆盖跨基因 | B |

**结论**：5 方向中 **mtDNA / XCI / ecDNA 是矩阵层结构性空白 (Track B)**，这是它们 worth re-evaluation 的真实原因，用 lineage/SV-specific 成功标准评估。scTE / A-to-I 与 hallmark 同源风险高 (Track A)，必须用 §0.9 marginal gain 严格筛，且互相 redundancy 测。

### 5.2 投资风险控制

- 总预算硬上限：**P1+P2 共 6 小时**。超过则 STOP 并 advisor 评估
- 任何方向 cheap audit 给出 marginal gain < 0.5% → 立即 SUNSET，不再 follow-up
- 任何方向 cheap audit FAIL G1 or G2 hard gate → 立即 SUNSET
- 任何方向走到 production 前 **必须** 跑 benchmark panel + spike-in control

---

## 6. 与现有 todo 的对接

| 现有 todo | 影响 |
|---|---|
| `todo/egfr_pathway_exploratory_score_plan.md` | 不冲突 — EGFR pathway score 是 matrix-layer 探索；本提案是 BAM-layer 暗物质 |
| `todo/RM260420_paired_platform_false_ctc.md` | 互补 — false CTC 调查指向矩阵层 false positive；mtDNA 单克隆钢印 / XCI 倾斜可作为该案例的独立 falsification（如 false CTC 不共享 mtDNA SNV → 强支持"非肿瘤起源"判定） |
| Phase 2 fusion caller | 仅 ecDNA back-splicing 部分扩展 — 不动 fusion 现有逻辑 |

---

## 7. 下一步

1. ✅ **本提案过 advisor 两轮**（2026-05-26）— 已 land 评估框架双轨、scTE specific hypothesis、mtDNA softening + T-cell sanity check、Phase 2 fusion scope grep verification、A-to-I↔scTE 耦合、Track A/B 分离 production gate、Track B 数值起始阈值
2. **进 P1 audit 前 5-10 分钟 lit check**（advisor non-blocking 提醒）：
   - XCI skewing on 3' droplet pileup 数据的已发表 precedent — cellsnp/numbat 1000G phasing panel SNP 在 X 上的 effective coverage 是否曾被用于 XCI 分析？如无 precedent，audit 风险更高，可能需把 starting threshold 调宽并增加 sanity check
   - ecDNA-from-RNA-back-splice 的 published precedent vs ecDNA-from-DNA — 知道这是相对未成熟的 RNA-level proxy，audit 报告必须明确"this is RNA-level signature for DNA-level event"
3. 落 P1 audit 脚本到 `scripts/audit/bam_dark_matter/`：
   - `01_sex_inference.py` — XIST + chrY expression based sex inference across 93 samples（XCI 方向 prerequisite）
   - `02_xci_skewing_pilot.R` — XCI cheap audit on 1 female sample
   - `03_ecdna_backsplice_pilot.py` — same-gene back-splice scan reusing `Chimeric.out.junction`
   - `04_mtdna_depth_audit.sh` — Phase A chrM coverage profiling（in ConfCNV / Mono / **T cell**）
4. P1 实测后 → 文档追加 §8 Audit Results；任一 GO 才解锁 P2 mtDNA Phase B
5. P2 GO 才考虑 P3 (A-to-I) 投资；P4 (scTE) 仅 audit，预期 re-SUNSET
6. 任一方向走到 production → 走 §0 戒律 #23 benchmark panel + 同步更新 `docs/lessons_learned.md` §5

---

## 附录 A — 名词与文件对照

| 概念 | 现有输出位置 | 复用度 |
|---|---|---|
| chrM reads | 每个 sample 的 STARsolo BAM | 完全复用 |
| Chimeric.out.junction | 每个 sample STARsolo 输出 | 完全复用（Phase 2 已用） |
| cellsnp pileup VCF | `{sid}/cellsnp/cellSNP.base.vcf.gz` + AD/DP matrix | 完全复用（XCI 方向） |
| RepeatMasker GTF | 仓库无；需 download UCSC | 一次性 setup |
| ADAR / Alu BED | 需 fetch from ANNOVAR or REDIportal | 一次性 setup |

## 附录 B — 与 §0 戒律候选条目的关系

- 若 mtDNA / ecDNA back-splicing 任一进入 production，须新增 **§0.14 候选**："Lineage tracing / structural variant readout 是矩阵层结构性空白，应优先于 expression-redundant detector"
- 若全 5 方向均 NO-GO，应固化 §5.6 meta-pattern 为 **§0.9 的强化版本**：BAM 层任何新方向必须先证明 "矩阵层结构性空白"，否则即使技术可行也属 redundant
