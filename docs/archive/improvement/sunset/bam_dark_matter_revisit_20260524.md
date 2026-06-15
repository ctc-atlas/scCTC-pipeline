# BAM 暗物质再勘察 — 3 个新提案 vs §0 戒律
> **日期**：2026-05-24
> **性质**：第二轮 BAM 层挖掘评估。5/5 BAM 路径已 SUNSET 后（见 `project_ctc_bam_mining_evaluation.md` + [lessons_learned §5](../../../lessons_learned.md#54-spike-in-cellsnp-validation-failure--divergence-finding-unconfirmed-2026-05-24)），用户收到外部提议 3 个"刻意绕开 §0 物理审查"的新方向。本文档按 §0 戒律逐条审视，给出 GO/NO-GO/INCONCLUSIVE 判定。
> **戒律 reference**：详见 [`docs/lessons_learned.md`](../../../lessons_learned.md) §0.1-§0.10

---

## 提案概要（原文转述）

外部提议指出：5/5 SUNSET 后还剩 3 类被"Cell Ranger / STARsolo 核心算法为生成标准化定量矩阵而刻意大屠杀"的暗物质：

1. **APA（可变多聚腺苷酸化）**：reads 在 3' UTR 上的几何峰位置 — 矩阵塌缩为 count，物理位置被丢
2. **线粒体单克隆印记 (mtDNA Heteroplasmy)**：chrM 16.5kb 无内含子、高拷贝、深覆盖；矩阵只剩 count，碱基序列被丢
3. **3' 偏好型基因融合 (3' biased Gene Fusions)**：STARsolo `Chimeric.out.junction` 默认丢的跨染色体嵌合 reads；ALK/ROS1/RET kinase fusion 断点在 3' 端可达

---

## 1. APA / Sierra — ❌ 重复结论（已 SUNSET）

### 1.1 技术声明审视

| §0 戒律检查 | 评判 |
|---|---|
| §0.6 mRNA 距 polyA 距离 | ✅ APA 信号 = polyA 位点本身，距离恒为 0 |
| §0.8 base/intron 比例 | ✅ 3' UTR 通常是连续大 exon，无 splice junction artifact |
| §0.2 Ref_Mono 对照可量化 | ✅ APA 是连续分数，可正常做 ConfCNV vs Mono 对比 |
| §0.9 矩阵层冗余度 | ❌ **已实测，AUC=0.994 baseline 让 Sierra 增量 < 1%** |

### 1.2 原始评估（无需重做）

**详见 [ctc_bam_forensic_mining_plan_20260524.md §7.bis.1](./ctc_bam_forensic_mining_plan_20260524.md)**：

- WBC-20250821-3 (219 Mono + 86 ConfCNV in VRC) 跑现有 hallmark 已给：
  - Hallmark_glycolysis 单指标 AUC = **0.989**
  - Top-5 hallmark linear classifier AUC = **0.994**
  - 90% sensitivity 时 FPR = 0%
- §0.9 戒律阈值：marginal gain < 0.5% → 直接 SUNSET

**提议者忽略了**：项目已用 §0.5 + §0.9 戒律 audit 过 Sierra。物理上确实通关，但 ROI 上已被 hallmark redundant 完整证伪。

### 1.3 verdict

**❌ NO-GO（已 SUNSET）**。物理 OK，但 matrix-层 hallmark stack 已 cover。提议没读到 §7.bis.1 结论。**无需重测**。

---

## 2. mtDNA Heteroplasmy / mgatk — ⚠️ INCONCLUSIVE（值得 30min coverage audit）

### 2.1 技术声明审视

| §0 戒律检查 | 评判 |
|---|---|
| §0.1 多样本基础 | ✅ chrM 覆盖跨平台一致（每细胞 ~50-500x 文献值；本项目实测 84,097x 全 BAM）|
| §0.6 mRNA 距 polyA 距离 | ✅ chrM 是 polycistronic transcripts，整条 chrM 都被读到 |
| §0.7 mutation 与 biology | ✅ mtDNA 突变是真生物学，不是工具失败 |
| §0.8 base/intron 比例 | ✅ chrM intronless |
| §0.9 矩阵层冗余度 | ⚠️ **待评估** — Numbat 已 detect 5 clones (CTC-20260101-1)，mtDNA 能否给 orthogonal 信号？|

### 2.2 实测验证（2026-05-24 本文档）

**CTC-20260101-1 (NSCLC PE) 实测 chrM 覆盖**：
- chrM 长度 16,569 bp
- 全 BAM chrM reads: **10,312,494**（10.3M）
- chrM mean depth: **84,097×**（远超 cellsnp 在 hot-spot 上的 ~50x）
- 每细胞平均：10.3M / 16,444 cells ≈ **627 reads/cell on chrM**

**对比 KRAS G12 codon（已 SUNSET 的位点）**：
- 530 reads 在 chr12:25245350 全 BAM × 16,444 cells = 0.032 reads/cell

→ mtDNA 单细胞 reads 多 ~**20,000×**。物理上完全可做。

### 2.3 真问题 — §0.9 redundancy 待审视

但本项目已有 **Numbat 等位基因 CNV 克隆识别**（Page 7b 显示 CTC-20260101-1 检测到 **5 个恶性克隆**, 22 个 CNV 段, mean p_cnv 0.9979）。

mgatk 加进来要回答的真问题：
1. mtDNA heteroplasmy 是否能 distinguish 那些 Numbat 已经合并的克隆？
2. 是否能解决"doublet vs real CTC"问题（同一 mtDNA fingerprint = single cell；不同 = doublet）？
3. 对 Numbat 信号弱的样本（patient with low CNV burden）是否能给独立 evidence？

**未答的 §0.5 ROI 问题**：上述 1-3 是否有 marginal value > matrix-stack ceiling AUC=0.994？

**必须做的 sanity check（动手前）**：
- 30 分钟：在 CTC-20260101-1 上用 `samtools mpileup` 取 chrM mt.3243 (mtDNA 经典 hotspot) 看 ConfCNV vs Mono cells 的 heteroplasmy 分布
- 决定准则：若 ConfCNV 共享明显异质性 mutation peak（>10% MAF）且 Mono pool 不共享 → GO
- 若两侧都呈背景多克隆分布 → NO-GO（与 Numbat 冗余）

### 2.4 verdict

**⚠️ INCONCLUSIVE → 建议做 30min coverage + heteroplasmy audit**。技术物理可行（chrM 84,097× depth），但与 Numbat 5-clone 调用的 redundancy 未定。**唯一通过 §0 物理审查且未被 matrix 层完整 cover 的方向**。

工程量（如果 audit 后 GO）：
- mgatk 安装 + 跑：~3-4h 单样本
- per-sample mt-genotype call + 跨样本聚合：~5-8h
- 集成到 R 端 detector：~2-3h
- 总: ~10-15h，比 cellsnp + Sierra 都重

---

## 3. 3' Gene Fusions via Chimeric.out.junction — ❌ STARsolo 没配，零成本破产

### 3.1 技术声明审视

| §0 戒律检查 | 评判 |
|---|---|
| §0.6 距 polyA 距离 | ⚠️ 部分 OK — kinase domain fusion (ALK/ROS1/RET) 断点在 mRNA 中段而非 polyA，距 polyA ~1-2 kb 是 marginal |
| §0.5 ROI / 零成本声明 | ❌ **完全破产** — 见 §3.2 实测 |

### 3.2 实测验证（2026-05-24 本文档）

**提议核心 selling point**："STARsolo 跑完后默认会生成一个隐藏文件：Chimeric.out.junction"，"无需安装任何新软件"

**实测**：
```bash
$ find /path/to/starsolo_output/output/ -name 'Chimeric*'
(empty — 没有任何文件)

$ samtools view -c -f 2048 CTC-20260101-1.Aligned.sortedByCoord.out.bam
0  (supplementary alignment 标记的 chimeric reads 数 = 0)

$ ls /path/to/starsolo_output/output/CTC-20260101-1/
CTC-20260101-1.Aligned.sortedByCoord.out.bam
CTC-20260101-1.Log.final.out
CTC-20260101-1.SJ.out.tab
CTC-20260101-1.Solo.out
(无 Chimeric.out.junction)
```

→ **项目的 STARsolo 没配 `--chimOutType Junctions` + `--chimSegmentMin > 0`**，chimeric 检测整体被禁用。

### 3.3 真实成本

要拿到 chimeric junction，需要：
- 重跑全部 84 个 BAM（每个 17-65 GB × 84 ≈ **2-3 TB 重新写盘**）
- 单样本 STARsolo 跑 ~3-6h，84 样本批量 ~15+ hours wall time（即使并行 4 路）
- 占用 /data2 ~3 TB 临时空间（之前 4b-1 已经因 /data2 满出过事故 — 必须扩三道闸防御）
- BAM 替换需要 §4b-1 一样的"BAM 不能删只能移"安全协议

→ "零成本"声明完全错误，真实成本 ~30-50h 工程 + 3TB 磁盘 + 写盘风险。

### 3.4 即使重跑成本可接受，技术上的二级问题

- ALK 融合断点：EML4-ALK 主要断点在 ALK intron 19（chr2:29,447,000），距 polyA ~250kb（genomic）；mRNA 上则在 kinase domain ~1.5-2 kb 5' of polyA
- 3' chemistry reads 富集在 polyA 末端 → 跨融合 junction 的 reads 数量稀少（典型 3' 测序里 ALK kinase domain reads / 细胞 < 10）
- 即使捕获到 chimeric reads，per-cell yield 仍受 §0.8 sparseness 制约
- 项目队列 NSCLC 中 ALK+ / ROS1+ / RET+ patient 比例本来就 < 10%（vs EGFR+ ~50%）

### 3.5 verdict

**❌ NO-GO**。"零成本"基础失实（STARsolo 不出 chimeric），重跑成本 ~30-50h + 3TB，融合断点距 polyA 1.5-2 kb 是 §0.6 marginal 区，队列里 ALK/ROS1/RET+ patient 又少。**ROI 完全不划算**。

---

## 4. 整体判定

| # | 提案 | §0 物理审查 | §0.9 矩阵层冗余 | §0.5 真实成本 | Verdict |
|---|---|---|---|---|---|
| 1 | APA / Sierra | ✅ Pass | ❌ Redundant (hallmark AUC 0.994) | 6-10h | **❌ NO-GO**（已 SUNSET）|
| 2 | mtDNA / mgatk | ✅ Pass | ⚠️ vs Numbat 5-clone 待评估 | 10-15h | **⚠️ INCONCLUSIVE**（30min audit 决定）|
| 3 | 3' Gene Fusions | ⚠️ Marginal | ⚠️ 部分独立 | **30-50h + 3TB 重跑** | **❌ NO-GO**（成本太高）|

### 4.1 唯一值得继续 audit 的 — mtDNA Heteroplasmy

**推荐动作**：30 分钟 sanity check
1. `samtools mpileup -f genome.fa -r chrM CTC-20260101-1.bam` on ConfCNV-only mini-BAM 拼出 chrM 全长 mutation profile
2. 同样 Mono pool 拼一份
3. 看是否有 ≥1 位点 ConfCNV pool MAF > 10% AND Mono pool MAF < 5% AND |delta MAF| > 0.2

如果有 → GO（mgatk 真接入，预期 ~10-15h）
如果没有 → NO-GO（与 Numbat 完整冗余，全 BAM 层路径正式 SUNSET）

### 4.2 §0.5 + §0.9 整体启示

外部提议者技术上很聪明（避开 splice + 3' chemistry 物理坑），但**没读项目已有的 §7.bis 工作**：
- APA 路径已 audit 过 redundancy
- 真正 surviving 的方向仅 mtDNA，且与 Numbat clonal calls 的关系未定

**对项目策略的影响**：
- 如果 mtDNA audit GO → BAM 层 reopen 一个 niche detector
- 如果 mtDNA audit NO-GO → BAM 层 forensic mining 100% closed，回矩阵层精细化是确定方向

---

## 5. 工作目录索引（如做 mtDNA audit 会写入）

- 候选目录：`/path/to/scRNA-results/_mtdna_audit/`
- 不在 git，仅审计产物（mt-pileup CSV + heteroplasmy ROC + ConfCNV vs Mono 对比 PDF）

---

**文档结案** 2026-05-24. **待用户决策是否启动 mtDNA 30min audit**。
