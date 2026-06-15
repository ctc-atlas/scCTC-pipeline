# BAM Dark Matter 5-Direction Audit — Results & Findings (2026-05-26)

> **Companion doc**：是 [`bam_dark_matter_5_treasures_revisit_20260526.md`](./bam_dark_matter_5_treasures_revisit_20260526.md) 提案的实测产物 + 详细复盘。
>
> **Lessons-learned summary**：见 `docs/lessons_learned.md` §5.9（精简 case study + §0.14-§0.16 候选戒律）。本文件是更详细的过程记录与意外发现 + actionable follow-up 列表。
>
> **数据盘 cache 副本**：`/path/to/scRNA-results/_bam_dark_matter_audit_20260526/AUDIT_RESULTS.md`（与本文件结构相同，仅作 audit 输出归集；如有差异以 in-repo 版本为准）。
>
> **Scripts**：`scripts/audit/bam_dark_matter/{01_sex_inference.py, 02_xci_skewing_pilot.py, 03_ecdna_backsplice_pilot.py, 04_mtdna_depth_audit.sh}`。

---

## 0. TL;DR

- 提案 5 个方向（mtDNA / scTE per-family / XCI / A-to-I / ecDNA back-splice）走 advisor 两轮迭代成双轨评估框架（Track A 判别 / Track B lineage·SV）后，跑 cheap audit ~3.5 小时（预算 6 小时，under）。
- **3 个 P1+P2 方向直接 SUNSET**（mtDNA / ecDNA back-splice / XCI），2 个 Track A 方向（scTE per-family / A-to-I）由 gate logic（P1+P2 至少一个 GO 才解锁）连带 SUNSET。
- **`docs/lessons_learned.md` §5.6 BAM 层 forensic mining 整体关闭的 meta-pattern 再次得到确认**。
- 产出 3 个候选戒律（§0.14 Track B substrate sufficiency / §0.15 spike-in cell line 选择 / §0.16 per-sample noise 分布）。
- **意外正向 by-product**：93 样本 sex inference（50 confirmed female）已 cache，可立刻接入 QC metadata 层。

---

## 1. 测了什么 — 与提案文档章节的对照

| 提案章节 | 测试内容 | 实际跑的脚本 | 状态 |
|---|---|---|---|
| §1.4 XCI Skewing | XCI prereq + pilot | `01_sex_inference.py` + `02_xci_skewing_pilot.py` | ✅ |
| §1.6 ecDNA back-splice | 同基因 back-splice 全 cohort 扫描 | `03_ecdna_backsplice_pilot.py` | ✅ |
| §1.2 mtDNA Heteroplasmy Phase A | chrM per-cell-per-position depth profiling | `04_mtdna_depth_audit.sh` | ✅ |
| §1.3 scTE per-family | per-cell × per-TE-family expression | — | **未直接跑**（gate logic） |
| §1.5 A-to-I editing | 3' UTR Alu 全局编辑率 | — | **未直接跑**（gate logic） |

**未走的 §0 戒律审查**：
- §1.1 G1-G6 戒律框架（这是文档框架，不是数据测试）
- §3 强制 audit 输出格式（已按格式产出）
- §4.1 起始数值阈值（已按这些阈值评估）

---

## 2. 各方向具体发现

### 2.1 mtDNA Heteroplasmy (Track B) — SUNSET

**测试设计**：3 个跨平台样本 per §0.1，每个样本从 BAM 提取 chrM mini-BAM（分 Verified_Tumor / Ref_Monocyte / Ref_T_Cell 三类），算 13 个 mt-mRNA 3' end 区域 (±200bp) 的 per-cell mean depth。

**3 平台一致失败**：

| 样本 | 平台 | n_VerTumor | Verified_Tumor 3' end per-cell 中位深度 |
|---|---|---|---|
| WBC-20250724-1 | xingeyuan microwell (HeLa spike) | 2013 | **2.88x** |
| CTC-20260101-1 | dapu droplet (NSCLC PE) | 1407 | **18.21x** |
| RM260417-1 | xingeyuan_v3 (NSCLC PE) | 165 | **1.64x** |

mgatk 需要 ≥200x per-position per-cell，最好的平台（droplet）也差 **11×**。跨平台一致满足 §0.1 直接 SUNSET。

**Per-gene 3' end 内部差异（13 个 mt-mRNA 不均匀）**：
- WBC-20250724-1 Tumor top 5：`MT-CO3=8.02, MT-CO2=4.94, MT-ND4=4.67, MT-CO1=3.75, MT-ATP6=3.29`
- WBC-20250724-1 Tumor bottom 3：`MT-ND6=0.19, MT-ND5=0.27, MT-ATP8=0.36`

→ chrM coverage 集中在 13 个 mRNA 3' end 附近（advisor 第一轮就警告过 "13 polyadenylated mt-mRNAs"），不是 uniform across 16.5kb。即便升级测序深度，MT-ND6（minus strand）这种位置仍会偏低。

### 2.2 ecDNA back-splice (Track B) — SUNSET

**测试设计**：扫全 93 样本的 STAR `Chimeric.out.junction`，提取 same-chr + same-strand + 反向连接（donor>acceptor on +strand）的 back-splice 候选，按 10bp bin 聚类。Healthy blacklist 先 9 个样本，再扩到 30 个 strict-healthy（只含 "Healthy Donor" + "健康人" 无 spike 无体外培养癌细胞）。15 个 oncogene amplification target 区域 annotation。

**5 条独立证据共指 artifact 主导**（已按 advisor 修订后的强度排序）：

1. **A549 spike (WBC-20251014-1, KRAS-only) 检出 ERBB2 + CDK4 + MDM2 + KRAS 四个 driver** — A549 已知 driver 只有 KRAS G12S + CDKN2A loss + STK11 loss，**ERBB2/CDK4/MDM2 都不可能 amp**。最干净的 conclusive 假阳性（leading evidence）。
2. **SCLC RM260423-3 同时检出 BRAF + CDK4 + ERBB2 + KRAS + MDM2 + PIK3CA 六个 driver** — 单患者跨 4 个染色体 6 个独立 driver 同时 amp 生物学不合理。
3. **Per-sample back-splice noise 跨 800×**（230 → 187k clusters/sample）— 高噪样本会在任何位点都"中"，绝对 read threshold 失效。
4. **BRAF chr7:140.7-140.9M 区域** 在 30+ 样本（HCC、健康 WBC、SCLC、spike-in）都"中"，且 29/30 "Other tumor types" 候选都是 BRAF — 典型 gene-region multi-mapping artifact（BRAF 205kb 含 Alu / paralog content）。
5. **HeLa spike 检出 BRAF**（弱证据 — HeLa HPV+ 病毒整合 + 染色体复杂，可能不是纯方法 artifact，**降级为 corroborating only**）。

**额外细节**：CTC-20260101-1 的 **MET 4 个 cluster 集中在 chr7:116,699-116,800 (100kb 内)** 看起来像真信号。检查了 breakpoint ±20bp 序列 — **没有 polyA/polyT/G/C homopolymer**，§0.11 polyA filter 抓不到。机制是 gene-internal multi-mapping + circRNA 背景，比 §0.11 原本描述的更广义。**即使真信号，也无法在没有 DNA-level Circle-seq 确认下断定 ecDNA**（advisor lit-check 警告：ecDNA-from-RNA back-splice 在 3' single-cell 上没有 published precedent）。

### 2.3 XCI Skewing (Track B) — SUNSET

**测试设计**：复用现有 cellsnp pileup 输出（1000G phasing panel，253k chrX SNPs × cells），算 per-cell XCI Skew Index `XSI = |n_ref - n_alt| / (n_ref + n_alt)` 在 het chrX SNP (DP≥1) 上。2 个 female (HeLa spike, BC CTC) + 2 个 male negative control。

**两个独立失败 — advisor 修订后的解读**：

| 样本 | Sex | CTC mean XSI | Mono mean XSI | 生物学期望 | 观察解读 |
|---|---|---|---|---|---|
| WBC-20250724-1 | F | **0.337** | 0.453 | HeLa 单克隆细胞系 → XSI 应 ≈ 1.0 | metric 在 ground-truth 阳性对照上 **完全失效** |
| WBC-20250821-3 | M | 1.000 | 0.565 | XY hemizygous → XSI 应 ≈ 1.0 | CTC=1.0 符合期望；Mono=0.565 是 ambient mRNA + 测序错误把 XSI **从 1.0 拉下来** |

修订后的解读比"substrate sparse + tumor 低 RNA 假性 skewing"更严重：HeLa 是已研究 60 年的 monoclonal X-inactivation 标本，应该和男性 XY 一样给 XSI≈1.0，但 metric 输出 0.337（比 Mono noise floor 0.453 还低）—— **metric 在已知 ground-truth 阳性上 fail**。

**Substrate 失败也严重**：
- WBC-20250724-1：253k chrX SNPs 里只有 **124 个**有 pop_DP≥100 且 het AF (0.2-0.8)
- per-cell 中位：tumor **1 个** SNP，mono 4 个 — 远低于 ≥5 SNPs/cell 的 XSI 最小要求
- CTC-20260101-1：het SNPs 不到 50，连 INSUFFICIENT_HET_SNPS 都触发

**根因**：cellsnp 用的 1000G phasing panel 是为 **Numbat BAF/CNV 推断**设计的，common variant 多落在 intergenic / intron，3' chemistry 命中率极低。复用为 XCI 是错配。复活路径明确（自建 X-chr 3' UTR 专用 panel），但成本是 Phase 2-level 投入（1-2 天）—— 不是 cheap audit。

### 2.4 scTE per-family + A-to-I editing (Track A) — SUNSET by gate logic

提案 §2 优先级明示："P3+P4 总投入预算 ≤ 2.5 小时，且必须 P1+P2 至少一个 GO 才解锁"。P1+P2 全部 NO-GO，gate logic 直接关闭这两个方向。

辅助论证：
- **scTE per-family**：提案 §1.3 已预判 85% re-SUNSET 概率（per-family 是 §5.5 NH:i 总和的子集；子集 AUC 一般 ≤ 总和 AUC）
- **A-to-I editing**：与 scTE 共享 hypomethylation cascade（TE de-repression → dsRNA → ADAR substrate）；且 ADAR1 mRNA 已在 IFN hallmark 中，与矩阵层 hallmark stack redundant 风险高

---

## 3. 意外发现 / 非预期收获

### 3.1 T cells 的 chrM depth 是 Verified_Tumor 的 5-10×

WBC-20250724-1 上：
- T cell：per-cell mean = 17.47x，3'-end top: MT-CO3 = **129.72x**, MT-CO1 = 93.14x
- Verified_Tumor (HeLa spike)：per-cell mean = 1.58x，3'-end top: MT-CO3 = 8.02x
- 比率 ~10×

**机制假设**：肿瘤细胞快速分裂 MT 稀释 + xingeyuan microwell 处理对 cell-line spike 进一步损耗 MT 含量 + T 细胞代谢活跃 RNA 周转高。

**意义**：即便升级测序深度让 mtDNA 可测，**T cell 会主导 "shared heteroplasmy" 信号**（advisor 提案审查时加的 §1.2 risk #5 clonal T expansion confounder check 被实测数据进一步强化）。这是 mtDNA 方向 SUNSET 之外的额外坏消息。

### 3.2 我把 male XCI 生物学搞反了 — advisor 第二轮抓到

**meta-lesson**：写 audit 报告时也要让 advisor 检查**生物学解读**，不只是检查**框架**。

第一版报告写："male CTC XSI=1.0 是 tumor 低 RNA → AF 极端化 → 假阳性信号"。advisor 指出**完全错了**：男性 hemizygous（一个 X 等位基因）本来就该 XSI=1.0；noise 在女性 Mono 上是把 XSI 从生理 0.5 **抬高**到 0.565，在男性 Mono 上是把 XSI 从生理 1.0 **降低**到 0.565。

修正后：HeLa monoclonal **应该**和男性 XY 同款 XSI≈1.0，但观察到 0.337（比 Mono noise floor 还低）→ metric 在 ground-truth 阳性上彻底 fail。这是比"substrate sparse"更强的 SUNSET 论据。

**如果这个错误归档了未被修正**，未来读者会以为 XCI 的失败机制是"tumor 低 RNA confounder"（virtual problem），而真实失败机制是"metric 在 monoclonal positive control 上无法检出 skewing"（real problem）。两种解读对应不同的复活路径。

→ 提取为隐式 lessons-learned：**任何复杂生物学 readout 的 audit 报告，advisor 复盘必须包括"我的生物学解读对吗"维度**。

### 3.3 Per-sample chimeric noise 跨 800×

cohort-level dump 第一次看到这么偏斜的 per-sample noise 分布：
- 最噪样本：WBC_20250305_Ficol 186,842 clusters、WBC-20250821-3 180,503、CTC_20250307_Liver 171,298
- 最静样本：RM260318-2 17,439、RM260422-2 230

**这超出 §0.11 healthy blacklist 能解决的范围**：§0.11 抓 specific position-level artifact（polyT 等），不抓 sample-level technical noise。

→ 提取为 **§0.16 候选戒律**（cross-sample 比较 caller 必须先看 per-sample noise 分布）。

**Immediately applies to Phase 2 fusion caller** — 已 open `todo/phase2_fusion_per_sample_noise_check.md`。Phase 2 fusion 现在是 EXPERIMENTAL（N=1 validated case），推 GA 前应该跑这个验证。

### 3.4 Sex inference inventory 是免费的 durable artifact

跑 XCI prereq 时顺手把全 93 样本 sex inference 跑了：

| Inferred sex | Count |
|---|---|
| F | 48 |
| F_weak | 2 |
| M_strong | 35 |
| M | 5 |
| M_weak | 1 |
| ambiguous | 1 |
| NO_DATA | 1 |

PT_RM260417 4 个样本全部 confirmed female — 与 memory 里 L858R F>M skew + 该患者 NSCLC PE cross-platform L858R 6× power finding 一致。

advisor 第二轮提示**这远比"optional follow-up"更有价值**：
- L858R / EGFR pathway 解读 context（女性 NSCLC L858R 高频）
- Sex-stratified pan-leuko 分析（chrX/Y 表达的 reference baseline）
- 患者临床 metadata 缺 sex 时的 sanity check
- Sex-biased chrX 表达归一化

→ 提升为 §4 P1 follow-up（不再标记为 optional）。

### 3.5 Phase 2 fusion caller 完全没扫同基因 back-splice — 框架验证 OK

提案时我推断 Phase 2 fusion 不覆盖 same-gene back-splice，advisor 第一轮要求 grep 验证。验证下来：`R/13_clinical_genomics/fusion_caller.R` + `scripts/clinical_genomics/chimeric_scan_panel.py` 只扫预定义 partner_A × partner_B 区域对（EML4-ALK / CD74-ROS1 / RET 系列 / NTRK 系列），**没有 same-gene back-splice 扫描**。

→ 即便 ecDNA 方向最终 SUNSET，**提案审查框架本身（advisor 强调"verify Phase 2 fusion scope before claiming gap"）是对的**。如果没 grep 验证就直接 audit，可能在搞错的前提下浪费时间或在文档里留错信息。

### 3.6 14 个样本完全没 Chimeric.out.junction — cohort 完整性缺口比初步预期大 7 倍

**初版报告写错了**："2 个早期 dapu 样本缺 chimeric"。实际是 **14 个样本**（79 OK + 14 NO_CHIMERIC = 93 cohort），且其中**含 7 个患者 CTC 样本**，不只是健康对照。

**全部 14 个 NO_CHIMERIC 样本**（来自
`/path/to/scRNA-results/_bam_dark_matter_audit_20260526/03_ecdna_backsplice/01_per_sample_summary.tsv`
status=NO_CHIMERIC 行）：

| 类别 | 样本 | 影响 |
|---|---|---|
| **健康 WBC（3）** | WBC-20250616-1, WBC-20250616-2, WBC-20250616-4 | healthy blacklist 强度不受影响（已有 30 个 healthy） |
| **CTC 患者（7）** | CTC-20250109-1, CTC-20250116-1, CTC-20250117-1, CTC-20250210-1, CTC-20251202-1, CTC-20251220-1, CTC-20251225-1 | **未来任何 fusion / chimeric / back-splice 分析都覆盖不到这些患者样本** |
| **RM 患者（4）** | RM260420-4, RM260422-1, RM260514-1, RM260514-2 | 同上 — 注意 RM260420-4 / RM260422-1 / RM260514-* 都是 2026-05-25 新批次（xingeyuan_v3），近期患者样本 |

根因：早期 dapu 样本（WBC-20250616-*）和近期 xingeyuan_v3 样本（RM2604* / RM2605*）的
STARsolo 调用可能没有 `--chimOutType Junctions`，或者 chimeric 文件被清理过。需查证。

**比初版更严重的影响**：
- 初版只 surface 了 3 个健康对照样本中的 2 个，**漏报 7 个患者 CTC 样本 + 4 个 RM 患者样本**
- 任何未来要在这 11 个患者样本上做 fusion / chimeric / back-splice 工作都会撞墙
- §4 P2 follow-up (c) 必须扩展到全部 14 个，不能只补 2 个

→ Follow-up P2 (c) 已扩展（见 §4）。原 follow-up 描述（"都是健康对照，对患者级 finding 影响小"）**错了**，已修正。

→ 由 reviewer agent (2026-05-26 PR review) 抓出。元教训：**writeup 提到的"cohort 覆盖范围"必须用真实 status 字段统计，不能凭印象写**。

---

## 4. 后续可以做什么 — Priority-ordered follow-ups

### P1 — 立即可做 / 高 ROI

#### (a) Sex inference 写进 per-sample QC metadata 层 — ~30 min ✅ 推荐立即做

- 把 `_bam_dark_matter_audit_20260526/01_sex_inference.tsv` 的逻辑提取成 `python/00_sex_inference.py` 或 `R/00_sex_inference.R`
- 接入 `run_samples.sh` 作为 Phase 0 后置 QC 一步
- 每样本输出 `{sid}_sex_inference.csv` 写到 `processed/`
- 报告层（R/08 / R/12）可读 sex 字段做 sex-stratified 输出
- **ROI 极高**：免费 + durable + 多下游受益
- **不需要新决策**

#### (b) Phase 2 fusion caller per-sample noise 验证 — ~30 min

- 用我已写的 `03_ecdna_backsplice_pilot.py` 的可复用部分（per-sample 总 chimeric reads + per-sample panel region reads）
- 跑全 93 样本，dump per-sample fusion candidate count 分布
- 如果跨度 >10×，按 §0.16 候选戒律设计 sample-normalized 阈值
- **必要性**：Phase 2 fusion 目前 EXPERIMENTAL（N=1 validated CD74-ROS1）；推 GA 前必须做
- TODO 已 open：`docs/improvement/todo/phase2_fusion_per_sample_noise_check.md`

### P2 — 中期，需要决策

#### (c) 补跑 14 个 NO_CHIMERIC 样本的 STARsolo + chimeric — 优先级上调

**初版写错了**（"只 2 个 dapu 健康对照"）。实际 14 个样本缺 Chimeric.out.junction，
**含 7 个患者 CTC 样本 + 4 个 RM 患者样本**。详见 §3.6。

- **健康对照（3 个，低优先级）**：WBC-20250616-1/2/4。仅影响 healthy blacklist 强度，
  当前 30 个 healthy 已足够。
- **患者 CTC + RM 样本（11 个，高优先级）**：
  CTC-20250109-1, CTC-20250116-1, CTC-20250117-1, CTC-20250210-1, CTC-20251202-1,
  CTC-20251220-1, CTC-20251225-1, RM260420-4, RM260422-1, RM260514-1, RM260514-2。
  任何未来 fusion / chimeric / back-splice 工作都覆盖不到这些样本。
  **如果 Phase 2 fusion caller 推 GA 前需要 cohort 完整覆盖，此项变 P1 阻塞**。

- 补跑方法：在 STARsolo 调用中加 `--chimOutType Junctions WithinBAM` (或单独的
  `Chimeric.out.junction` 模式)；输出到
  `/path/to/scRNA-results/_chimeric_audit/<SID>/<SID>.Chimeric.out.junction`

#### (d) §5.6 meta-pattern 的"pivot 到矩阵层精细化"具体化

`docs/lessons_learned.md` §5.6 + §5.9 都指向"矩阵层 stack 是当前数据天花板"，但**矩阵层精细化具体要做什么没有 actionable 列表**。候选方向：

- **Grey-zone CTC re-classification**：borderline ConfCNV 的细分判定（CTC vs LP-CTC vs Tumor-like Unresolved 的边界规则）
- **Cross-patient cohort-level pattern**：共享 hallmark 模式 / 共有 CNV bins / 跨患者 EMT axis
- **Patient-level joint analysis 扩展**：已有 R/11 Numbat joint + R/12 patient addendum，可扩到更多 multi-sample patient
- **Pan-leuko V6 改进**：`todo/pan_leuko_v5_known_caveats.md` 里的 backlog

→ 这是一个**新的提案文档**级别的工作，应该单独立项 + 走 advisor 审查。

### P3 — 探索性 / 低紧迫

#### (e) §0.14 / §0.15 / §0.16 候选戒律 promotion 到正式戒律

- 三个候选戒律目前只有 1 个 case（本次 §5.9）
- 按 §0 维护规则："跨多个项目能复现的戒律才进 §0"
- 等下一个新 detector / feasibility audit 触发后再 promote

#### (f) Custom X-chr 3' UTR SNP panel（XCI 方向复活路径）

- XCI SUNSET 根因是 panel 错配，不是信号不存在
- 复活路径明确：
  1. GENCODE GTF 提取 chrX 3' UTR 区间
  2. GnomAD 取这些区间内 common SNP (AF 0.2-0.8)
  3. 设计 ~5000-20000 SNP custom panel
  4. 重跑 cellsnp 93 样本
- **不建议现在做**：§5.6 + §5.9 meta-pattern 已指明"未来研究方向应进一步 pivot 到矩阵层"，不应再启动新 BAM 层 detector

---

## 5. 推荐的下一个动作

**(a) Sex inference 写进 pipeline QC 层**：最 cheap + 最 durable + 多下游受益。

如果选 (b) Phase 2 fusion noise check，可以紧接着做（用本次 audit 脚本的可复用部分，~30 min）。

如果要 pivot 到 (d) 矩阵层精细化，则应先和你讨论方向选择 + 走一轮 advisor 审查后再写新提案文档。
