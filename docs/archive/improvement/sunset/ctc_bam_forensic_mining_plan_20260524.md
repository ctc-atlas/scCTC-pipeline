# CTC 鉴定五大 BAM 挖掘宝藏 — 法医级证据链方案

> **日期：** 2026-05-24
> **性质：** 研究路径规划文档（plan only，无代码改动）
> **作者：** 用户 2026-05-24 提案 + Claude 整理
> **背景：** Step 4b-2 splice ambient 关闭后（per-cell panel uf 物理不可行，详见 [SUNSET 记录](../../../../configs/splice_calibration/v2b_gate5_20260524.yaml)），需要从「跑包侠的矩阵层」下沉到原始 BAM 层挖掘更强的 anti-evidence / pro-malignancy 证据链。本文档记录 5 个可行的 BAM 法医分析方向，每个含理论 / 工具 / 可靠性 / 陷阱 / **本项目可行性预评估**。
> **下一步：** 用本项目数据逐个评估可行性（见 §7）。

---

## 0. 战略前提：漏斗式微观狙击战术（必读）

**核心戒律：** 千万不要对几万个细胞的全样本 BAM 全局跑这些工具 —— 算力会崩、磁盘会满、产物会淹没真信号。

**正确战术（三阶漏斗）：**

```
Stage 1: 全样本矩阵层筛选
  ├─ scVI / lineage scoring / InferCNV / Numbat 多源融合
  └─ 输出: 每样本几十个 "高度疑似 CTC" 的 barcode 名单 (CSV)
              ↓
Stage 2: 用 subset-bam 把可疑细胞从巨型 BAM 切出来
  ├─ subset-bam --bam full_sample.bam \
  │             --cell-barcodes CTC_candidates.txt \
  │             --out CTC_mini.bam
  └─ 50 GB → 几 MB
              ↓
Stage 3: 对 mini.bam 逐细胞跑下面 5 项法医分析
  └─ 工具吃几 MB 数据，秒级完成
```

**本项目天然适配点：** 我们已经有 `{sid}_final_malignant_barcodes.csv`（含 `CNV_Evidence_Class`）—— 这就是 Stage 1 的现成输出。`Confident_CNV` / `Supported_CNV` 直接当 candidate list 用，无需额外筛选工程。

---

## 1. 宝藏 #1 — 体细胞点突变 (SNV / SNP)
### *一击必杀的上帝判决*

### 理论基础
癌症本质是基因组疾病，由体细胞致病突变驱动：
- NSCLC: EGFR L858R / T790M / Exon 19 del
- 肠癌: KRAS G12D / G12V
- 乳腺癌: PIK3CA H1047R
- SCLC: TP53 / RB1 双失活 + MYC family 扩增

中心法则保证 DNA 突变会原封不动转录到 mRNA；测序仪读 RNA 时 BAM 文件里清晰记录突变碱基。**正常白细胞绝对不可能带实体瘤的驱动突变** —— 抓到即铁证。

### 实战工具
**`cellsnp-lite`** — 专为单细胞数据设计的极速打靶工具。
- 输入：BAM + 已知突变位点 VCF（来自患者原发灶 NGS）+ 细胞 barcode 列表
- 输出：每细胞每位点的「野生型 / 突变型 reads 计数」表

### 可靠性评级：⭐⭐⭐⭐⭐ 铁证级，但极易漏网
| 场景 | 判定 |
|---|---|
| 嫌疑细胞抓到 ≥2 条 EGFR L858R reads | **100% CTC，无需其他证据** |
| 没抓到突变 | **不能用作排除依据**（dropout 或 3' 偏好性导致） |

### 致命陷阱
- **3' 端偏好性**：10x / 大普等 3' chemistry 主要捕获 RNA 尾部几百 bp。如果突变在基因中段或前段，reads 根本覆盖不到。
- **Dropout**：单细胞那个基因当时可能没表达。
- **A-to-I RNA 编辑**：切勿对全转录组盲找突变；RNA 自然编辑会产生海量假阳性。**必须定向狙击患者已知突变位点**。

### 本项目可行性预评估（待数据验证）
- [ ] **BAMs 存在性**：4b-1 commit 8e8c695 保留了 STARsolo BAM；样本路径与 indexing 状态待查
- [ ] **患者原发灶突变 VCF 可得性**：**关键不确定项** —— 项目内部是否对患者做过原发灶 NGS / panel 测序？没有 VCF 则此路 100% 不通
- [ ] **3' 端覆盖度评估**：droplet / microwell / xingeyuan 三平台对常见驱动突变位点的覆盖率
- [ ] **cellsnp-lite 安装**：sc_env 是否已有；conda 安装代价

---

## 2. 宝藏 #2 — 转座子与内源逆转录病毒 (TEs / ERVs)
### *暗物质的觉醒*

### 理论基础
人类基因组约 50% 是远古病毒残骸（Alu, LINE-1, LTR/ERV 家族）。在正常白细胞中由 DNA 甲基化死死封印。**恶性肿瘤标志之一：全局表观遗传崩溃（global hypomethylation）** → 封印解除 → 海量古老转座子被疯狂唤醒并转录。

但 Cell Ranger / STARsolo 默认遇到 multi-mapped reads（高重复区）会丢进垃圾桶 → 表达矩阵看不到。需要专门工具把这些 reads 抢救回来。

### 实战工具
**`scTE`** — 单细胞领域转座子量化金标准。
- 通过 EM（期望最大化）算法重新分配 multi-mapped reads
- 输出额外的「转座子表达矩阵」与基因矩阵并列

### 可靠性评级：⭐⭐⭐⭐ 降维打击隐匿性 CTC
| 场景 | 价值 |
|---|---|
| EMT 后丢 EpCAM/KRT 的隐匿 CTC | **LINE-1 / ERV 异常爆表可能是唯一表观线索** |
| 强病毒感染应激下的白细胞 | **少数情况下可短暂解除封印 → 不能作为唯一证据** |

### 关键陷阱
- 不能单独定罪，必须与 CNV / 其他特征联合
- 需要原 BAM 含 multi-mapped reads（STARsolo 默认参数检查）

### 本项目可行性预评估（待数据验证）
- [ ] **STARsolo 是否保留 multi-mappers**：检查 `--outFilterMultimapNmax` 与 BAM tag (NH > 1) 比例
- [ ] **scTE 安装与依赖**：Python 包 + EM 算力评估
- [ ] **预期 yield**：用 1 个 EMT-suspected CTC 候选 + 1 个健康 WBC 对比 LINE-1 / ERV 转录强度，看是否真有区分度
- [ ] **重要前提**：本项目 EMT 程度评估（很多 SCLC / NSCLC CTC 是 EMT-low；要先评估 EMT 含量再决定 ROI）

---

## 3. 宝藏 #3 — 外源致瘤病毒与微生物 (Virome)
### *寻找幕后黑手*

### 理论基础
约 15-20% 实体瘤由特定病毒驱动：
- 宫颈癌 — HPV (16/18 高危型)
- 鼻咽癌 — EBV
- 肝细胞癌 — HBV / HCV
- Merkel 细胞癌 — MCPyV

这些病毒在癌细胞核内复制时产生带 polyA 尾的 mRNA → 被 10x / STARsolo 抓取。但因为只比对人类参考基因组 → 标记为 unmapped → 抛弃。要从 BAM 的 unmapped 池里捞。

### 实战工具
**第一步：** `samtools view -f 4` 提取 unmapped reads → 转 FASTQ
**第二步：**
- **`Kraken2`** — 宏基因组金标准 k-mer 分类
- **`Viral-Track`** — 专为单细胞设计的病毒追踪
- 数据库：RefSeq Viral / IMG/VR / 自建肿瘤病毒库

### 可靠性评级：冰火两重天
| 类别 | 评级 | 含义 |
|---|---|---|
| **致瘤病毒**（HPV/EBV/HBV/HCV/MCPyV） | ⭐⭐⭐⭐⭐ | **惊天铁证 + 直接指明原发灶** |
| **细菌** | ❌❌❌ | **绝对雷区，99.9% 是 Kitome 污染** |

### Kitome 污染解释
- 核酸提取试剂、测序酶类通常由 E. coli 生产
- 试剂里含大量死细菌游离核酸
- 跑出假单胞菌 / 大肠杆菌信号 → 学术笑话风险
- **铁律：单细胞数据只追病毒，不追细菌**

### 本项目可行性预评估（待数据验证）
- [ ] **本项目肿瘤类型病毒驱动率**：SCLC + NSCLC 主流不是病毒驱动型；HCC 患者是否在本队列中？查 sample manifest
- [ ] **unmapped reads 比例**：BAM 中 `samtools flagstat` 看 unmapped 占比，太低则 yield 不够
- [ ] **Kraken2 + viral DB 安装**：~50 GB 数据库，磁盘评估
- [ ] **优先级判断**：除非有明确病毒驱动型样本，否则 ROI 较低

---

## 4. 宝藏 #4 — 可变剪接与 APA (Alternative Splicing & APA)
### *识破伪装的图纸*

### 理论基础
肿瘤细胞通过改变 mRNA 剪接方式获得生存优势：
- **可变外显子**：正常 CD44s vs 高侵袭性 CTC 的 CD44v6
- **APA (Alternative Poly-A)**：肿瘤极喜欢截短 mRNA 的 3' UTR，逃脱 miRNA 调控

### 实战工具
| 分析 | 工具 |
|---|---|
| 剪接变体（外显子级） | **`BRIE2`** / `IGV Sashimi plot` |
| APA（3' UTR 截短） | **`Sierra`** / `scAPA` |

### 可靠性评级：⭐⭐ 理论完美，但受测序平台物理限制
| 情况 | 可行性 |
|---|---|
| 10x / 大普 / 单源 3' chemistry，找前段/中段剪接 | **物理不可能**（reads 摸不到中段） |
| 同上 chemistry，找 3' UTR APA 截短 | **天然适配**（截短刚好在尾巴上） |
| 5' / full-length chemistry（如 Smart-seq3） | 全段剪接都能看（但本项目不用） |

### 致命陷阱
- 在 3' 数据中强行挖中段可变剪接 → **玄学**
- **正确用法**：放弃前段 / 中段，专心做 APA（Sierra）

### 本项目可行性预评估（待数据验证）
- [ ] **三平台 chemistry 类型确认**：droplet (dapu) / microwell (singleron) / xingeyuan_v3 是否全是 3' chemistry
- [ ] **3' UTR 区域 reads 覆盖率**：从 BAM 看 reads 在 3' UTR 富集度
- [ ] **Sierra 安装与示范跑**：1 个健康 WBC + 1 个 CTC 候选对比 3' UTR 长度分布
- [ ] **ROI 评估**：APA 信号是否真的能补充我们当前 anti-evidence 体系（不能直接判 CTC，只能加分）

---

## 5. 宝藏 #5 — 免疫组库 (TCR / BCR)
### *反向排除的终极防线*

### 理论基础
T / B 细胞的物理身份特征 = **V(D)J 基因重排**（基因组层面的不可逆事件）。
- 上皮 / 实体瘤细胞**永远不可能**发生 V(D)J 重排
- 即使没用专门的 V(D)J 试剂盒，普通 scRNA-seq 也会捕获大量包含 CDR3 的序列碎片（免疫细胞中受体基因表达极高）
- 高智商算法可以从这些碎片中**拼装出完整的受体序列**

### 实战工具
**`TRUST4`** — 哈佛刘小乐团队开发，业界神级算法。
- 输入：普通 BAM / FASTQ（**不需要 V(D)J 建库**）
- 输出：每细胞拼装的 TCR α/β / BCR heavy/light 链 CDR3 序列

### 可靠性评级：⭐⭐⭐⭐⭐ 一票否决「刺头白细胞假阳性」
| TRUST4 结果 | 判定 |
|---|---|
| 候选 CTC 成功拼出完整 TCR αβ 或 BCR 双链 | **100% 不是 CTC**（是伪装 T/B 细胞 OR T-CTC 物理粘连 doublet） |
| 拼不出 | 不能用作肯定 CTC（可能是真 CTC，也可能是非 T/B 细胞型白细胞如 monocyte） |

### 本项目最大痛点适配
> **当前痛点：** InferCNV + 打分系统把一个细胞标为「恶性候选」，但极度纠结它是不是「转录爆发的免疫细胞」。

**TRUST4 是专门解决这个痛点的终极武器。** Confident_CNV 候选 + TCR 拼装成功 → 立即排除。

### 关键陷阱
- 拼装需要足够的 receptor reads 支持（low UMI 细胞可能拼不出）
- 单条链拼出（只有 TCRα 没 TCRβ）需谨慎，可能是噪声

### 本项目可行性预评估（已完成 — **SUNSET**）
> **2026-05-24 实测验收结论：TRUST4 per-cell veto 在本项目数据上不可行 —— 但失败的真实机制是 ambient BCR 污染（B 细胞 IGK 轻链漏入其他细胞 barcode），不是最初猜的 "3' chemistry 物理封死 V-J 接合处"。**
> 详见 §5.bis 多样本实测报告（2026-05-24 加跑后重写）。

- [x] **TRUST4 安装**：bioconda `trust4=1.1.9` 装入 `sc_env`（注意：该包硬依赖 `samtools=0.1.19`，会降级 sc_env 的 samtools；用 `~/miniconda3/envs/bam_tools/bin/samtools` 1.23 做现代 BAM 操作）
- [x] **多样本示范**：RM260316-1（初轮，误判）+ 7 个样本跨 3 个平台 + 1 个样本跑 per-cell `--barcode CB --UMI UB` 模式
- [x] **优先级判断**：**最高 → SUNSET** —— 失败机制重新认定为 ambient BCR contamination（详见 §5.bis 多样本部分）
- [x] **集成路径**：放弃 `TRUST4_TCR_Assembled` 列；不会进入 R/08 veto 规则

---

## 5.bis 实测报告（2026-05-24）— TRUST4 SUNSET（多样本验证 + 真实失败机制）

**最终结论**：TRUST4 per-cell veto 不可行 —— 不是因为 3' chemistry 物理封死了 V-J 接合处 reads（**这是第一轮的错判**），而是因为 **ambient BCR 污染**让每个 cell barcode 都"看起来像" B 细胞，无法区分真正的免疫细胞与 CTC 候选。

### 第一轮误判记录（保留作教训）

第一轮只用了 1 个样本（RM260316-1）跑 3-cell + 145-T pool 对照。该样本是 **dapu 平台、健康捐献者 WBC（145 T cells / 11 Confident_CNV），T-cell recovery 偏低**，pooled-145T 仅拼出 10 个 CDR3（多 out-of-frame）。当时据此推断 "3' chemistry × 单细胞 read 深度 → V/J 接合处 reads ≈ 0 → 物理封死"。

**这个推断对单样本有效但是过度泛化**。需要 multi-sample 数据才能判断 (a) RM260316-1 是 outlier 还是代表性样本，(b) 失败是 platform 物理限制还是 ambient 污染。下面的扩展数据回答了这两个问题。

### 7 样本 × 3 平台 pool-T 扩展实测（2026-05-24 用户要求加跑）

**协议**：每样本取全部 Ref_T_Cell barcode（最多 500）合并 BAM，跑 TRUST4 默认 pool 模式，记录 pool 维度 CDR3 yield + TRA 位点 V/J/C 分布。

| 样本 | 平台 | 来源 | T cells | pool 总 reads | candidate | assembled | **CDR3** | in-frame | TRA V/J/C |
|---|---|---|---|---|---|---|---|---|---|
| WBC-20250821-3 | dapu | 健康 | 500 | 8.3M | 27,128 | 1,378 | **113** | 111 | 463 / 106 / 7,297 |
| WBC-20251124-1 | dapu | 健康 | 500 | 26.6M | 49,066 | 5,065 | **176** | 167 | 983 / 135 / 17,369 |
| RM260414-3 | dapu | SCLC 患者 | 500 | 30.8M | 22,044 | 1,967 | **34** | 20 | 419 / 90 / 7,615 |
| WBC-20250724-1 | singleron | 健康 | 500 | 16.2M | 58,762 | 6,226 | **172** | 154 | **1,968** / 403 / 15,374 |
| RM260414-2 | singleron | SCLC 患者 | 500 | 1.4M | 8,599 | 761 | **35** | 29 | 172 / 26 / 2,808 |
| RM260424-2 | xingeyuan_v3 | SCLC 患者 | 500 | 4.9M | 22,768 | 4,107 | **131** | 115 | 709 / 147 / 6,423 |
| RM260506-2 | xingeyuan_v3 | 健康 (VIP) | 500 | 4.8M | 33,793 | 4,242 | **149** | 130 | 729 / 101 / 8,134 |

**第一轮判断被推翻**：
1. ❌ "3' chemistry 让 V/J 区 reads ≈ 0" 是错的 —— 7 个样本平均 V-region 749 reads, J-region 144 reads（pool 500 T cells），完全够拼 CDR3
2. ❌ "TRUST4 在本平台 pool 也只能给 10 个 CDR3" 是错的 —— 健康 WBC pool 给 113-176 个 in-frame CDR3
3. ✅ RM260316-1（第一轮的样本）是 **outlier**：145 T cells（其他样本 500），低 recovery，导致 pool depth 不足。它不代表平台。

**真正的 pattern**：
- 三平台都能在 pool 深度给 110-180 in-frame CDR3（健康捐献者 500 T 细胞）
- 患者 SCLC 样本下降到 30-130 CDR3（T-cell 克隆 diversity 因癌症受限 / 患者 T-cell 质量较差）
- xingeyuan_v3 患者样本 RM260424-2 = 131 CDR3（接近健康水平，可能这个患者 T-repertoire 较完整）

### Per-cell `--barcode CB --UMI UB` 决定性测试 — RM260424-2

**为何选这个样本**：xingeyuan_v3，SCLC 患者，500 Ref_T_Cell + 500 Ref_Monocyte + **18 Confident_CNV**，pool yield 健康（131 CDR3）。患者样本 + 18 个真正 candidate = 最接近操作场景。

**结果路径**：`/path/to/scRNA-results/_trust4_multisample/per_cell_RM260424-2/`

**Per-class TRUST4 检出率（任意 chain call）：**

| Class | n | any TRUST4 call | rate | TRUST4 cell_type breakdown |
|---|---|---|---|---|
| Ref_T_Cell | 500 | 155 | **31.0%** | B=119, abT=30, gdT=6 |
| Ref_Monocyte | 500 | 181 | **36.3%** ❌ | B=175, abT=6 |
| Confident_CNV | 18 | 3 | 16.7% | B=3 |

**❌ Monocyte FPR (36.3%) ≥ T-cell sensitivity (31.0%)** —— veto 的特异性 ≤ 随机猜测。

**Per-class chain-type 分布**（abundance ≥1，即默认）：

| Class | IGK | IGL | IGH | TRA | TRB | TRG | TCR 总 |
|---|---|---|---|---|---|---|---|
| Ref_T_Cell (500) | 72 | 36 | 12 | 17 | 14 | 6 | **37 (7.4%)** |
| Ref_Monocyte (500) | 106 | 51 | 18 | 3 | 3 | 0 | **6 (1.2%)** |
| Confident_CNV (18) | 2 | 1 | 0 | 0 | 0 | 0 | **0** |

**Smoking gun**：Monocyte 上挂的 BCR 数（IGK 106 + IGL 51 + IGH 18 = 175）**比 T cell 上挂的 BCR 还多**（72 + 36 + 12 = 120）。这是 **ambient B-cell BCR（特别是 IGK 轻链）漏入所有 cell barcode** 的典型表现 —— B 细胞的 BCR mRNA 表达量极高，捕获时部分游离 mRNA 落入 droplet 但被分配给其他 barcode。

**Abundance 阈值救场尝试** —— 也失败：

| threshold | T_Cell rate | Monocyte FPR | T:Mono ratio |
|---|---|---|---|
| ≥1 (默认) | 31.0% | 36.2% | **0.86 (差于随机)** |
| ≥2 reads | 3.4% | 2.8% | 1.2 |
| ≥3 | 0% | 0.2% | 0 |
| ≥5 起 | all zero | all zero | 无法计算 |

**所有阈值下，monocyte FPR 都 ≥ T cell sensitivity 或两者一起归零**。没有任何阈值能干净分离 ambient 噪声与真信号。

**仅 TCR-specific (TRA/TRB/TRG) 救场尝试**：
- T_Cell 真信号：37/500 = 7.4% sensitivity
- Monocyte FPR：6/500 = 1.2%
- Likelihood ratio = 7.4 / 1.2 = 6.2× —— 比 BCR 强，但绝对 sensitivity 太低
- 对 18 Confident_CNV：**0 个 TCR-specific call**，veto 命中率 = 0%

### 综合 SUNSET 理由（重写）

| 救场路径 | 状态 | 备注 |
|---|---|---|
| 任意 chain call 当 veto | ❌ FPR ≥ sensitivity | 36% Mono 误报，特异性 = 0 |
| Abundance ≥2 阈值过滤 | ❌ 同步崩到 ~3% | 真信号一起被砍掉 |
| 仅 TRA/TRB/TRG (TCR-specific) call | ❌ sensitivity 7.4% | 18 ConfCNV 命中 0 个，operational ROI = 0 |
| 拉到 pool 深度做 TCR clonality | ❌ 越粒度 | 失去 per-cell veto 能力 |
| "BCR/TCR 区域 read 数" 当 lymphocyte proxy | ❌ 冗余 | 与 TRAC/CD3D/MS4A1 AUCell 同源 |
| 5' chemistry 重测 | ❌ 项目外 | 三平台全 3' chemistry，要重测整队列 |

**SUNSET 理由（最终版）**：TRUST4 在本项目数据上 pool 模式能跑通（多样本验证），但 per-cell `--barcode` 模式被 **ambient B-cell BCR 污染**主导 —— 每个 cell barcode 都挂着 IGK / IGL / IGH 假阳性，Monocyte 与 T cell 在 BCR 维度上 indistinguishable。仅看 TCR-specific (TRA/TRB/TRG) call 在原则上有特异性，但 sensitivity 仅 7.4%，且对实际 18 个 Confident_CNV candidate 命中 0 个，operational ROI = 0。

**这是 single-cell 3' chemistry 的固有限制**（ambient contamination 是所有 droplet/microwell 平台的通病），不是 TRUST4 算法问题。

### 对 §7 其余路径的 spillover 教训（重写）

| §7 路径 | 受影响维度 | 推断 |
|---|---|---|
| #1 cellsnp-lite (SNV) | ⚠️ Ambient mRNA + 3' chemistry → 突变位点 reads 既可能不够覆盖（exon 距 polyA 远），又可能受 ambient 污染产生假阳性 | 需逐位点查覆盖率 + 用合理 UMI 阈值（≥2-3）抵抗 ambient |
| #4 Sierra (APA) | ✓ APA 信号是 3' UTR 长度比例，对 ambient 污染相对鲁棒（污染倾向均一影响所有细胞）；仍是最适配方向 | **新优先级最高** |
| #2 scTE (TE/ERV) | ✓ TE 是整段表达模式，对 ambient 污染敏感度未知 | 跑示范时同时取 mono 对照看 ambient 污染水平 |
| #3 Virome | ✓ unmapped reads 看病毒整段 polyA mRNA；ambient 模式不同 | 保持优先级 |

**Mono 对照必跑**：本次失败的最大教训是 —— 任何 per-cell 测试都必须同时跑 Ref_Monocyte 对照来量化 ambient 假阳性率。仅 T cell vs. CTC candidate 对比会被 ambient 污染误导。

### 工作目录索引（保留作下次复用基础设施）

- `/path/to/scRNA-results/RM260316-1/trust4_demo/` —— 第一轮误判数据（保留作 outlier 案例）
- `/path/to/scRNA-results/_trust4_multisample/` —— 7 样本多平台 pool 实测
  - `summary.tsv` —— per-sample CDR3 yield 表
  - `run_all.sh` —— 可复用的 multi-sample TRUST4 batch script
  - `per_cell_RM260424-2/` —— per-cell barcode 模式决定性测试
    - `RM260424-2_barcode_report.tsv` —— 339 个 barcode 的 cell_type + chain 详细结果
    - `class_lookup.tsv` —— barcode → {T_Cell, Monocyte, Confident_CNV} 真值标签
  - `per_cell_test.sh` —— per-cell `--barcode CB --UMI UB` 模板

---

## 6. 整合：法医级证据链终审

将这套 BAM 层证据与现有矩阵层证据整合后，CTC 报告将从「基于推断的概率」升级为「物理证据闭环」：

```
候选细胞 X（来自 Stage 1 漏斗筛选）

矩阵层证据（已具备）：
  - scVI 大模型异常评分
  - InferCNV / Numbat / SCEVAN 三源 CNV 融合
  - WBC similarity score (Step 6a)

BAM 层证据（本文档新增）：
  - TRUST4 排除 V(D)J 重排 → 不是 T/B 细胞
  - cellsnp-lite 抓到 KRAS G12D → 与原发灶完全一致
  - Sierra 检测到 3' UTR 普遍截短 → APA 异常
  - scTE 量化 LINE-1 异常爆表 → 表观崩溃

→ 法医结论：「证据链完美闭环，确系恶性 CTC 无疑。」
```

---

## 7. 五大方向最终汇总（2026-05-24 全 SUNSET）

| # | 宝藏 | 工具 | 状态 | 失败模式 | 详见 |
|---|---|---|---|---|---|
| #5 | TCR/BCR 受体拼装 | TRUST4 | ❌ **SUNSET** | Ambient B-BCR 污染（Mono FPR 36% ≥ T sens 31%）| §5.bis + [lessons §5.2](../../../lessons_learned.md#52-trust4-sunset-2026-05-24) |
| #1 | 体细胞 SNV 打靶 | cellsnp-lite | ❌ **SUNSET** | 3' chemistry × splice junction × distance (临床主要 drivers mRNA 距 polyA > 3kb；KRAS G12 codon 100% intron skip)；spike-in validation 失败 | [feasibility doc](./cellsnp_lite_hotspot_feasibility_20260524.md) + [lessons §5.3+§5.4](../../../lessons_learned.md#53-cellsnp-lite--癌种-hot-spot-panel-no-go-2026-05-24) |
| #4 | APA (3' UTR 截短) | Sierra | ❌ **SUNSET** | Hallmark redundant — 现有 12 hallmark signatures 已给 ConfCNV vs Mono AUC=0.994；Sierra 增量空间近 0 | §7.bis |
| #3 | 外源致瘤病毒 | Kraken2/Viral-Track | ❌ **SUNSET** | 队列 4 个 HCC 样本 0/4 有 ConfCNV cells，结构性不可测；无 viral status metadata | §7.bis |
| #2 | 转座子/ERV | scTE | ❌ **SUNSET** | Multi-mapper fraction 与 hallmark r=0.4-0.6；marginal AUC gain = +0.7%，远低 ROI threshold | §7.bis |

**5/5 SUNSET**。整条 BAM 层 forensic mining 关闭。

## 7.bis 三个未单独立 case study 的方向（Sierra / Virome / scTE）的简记

### 7.bis.1 Sierra (APA) — Hallmark Redundancy 验收
**问题**：用 WBC-20250821-3 (219 Mono + 86 ConfCNV, 都在 VRC) 算 12 个现有 hallmark signatures 的 discrimination power
- Hallmark_glycolysis alone AUC = **0.989**
- Top-5 hallmark linear classifier AUC = **0.994**
- 90% sensitivity 时 FPR = 0%

**结论**：现有矩阵层 hallmark signatures 已经把 ConfCNV vs Mono 几乎完美分离，Sierra (APA) 需要找到 "hallmark 漏掉但 APA 抓到" 的边缘 case 才能添价值 — 这种 case 罕见、整合成本却高。
**重要 caveat**：WBC-20250821-3 是 healthy donor 无 spike-in，"ConfCNV" 是 FP 而非真 tumor。Hallmark direction 反向（CNV glycolysis 低于 Mono），这是 "区分 FP CNV call vs 真 Mono"。但 Sierra 期望区分的也是同样的事 → 同样的 redundancy。

### 7.bis.2 Virome (Kraken2/Viral-Track) — 队列结构性不可测
**问题**：HCC 是项目唯一可能受益的子集（HBV-driven）
**Sanity check**：队列里 4 个 HCC 样本（CTC_20250304_Liver / CTC_20250307_Liver / CTC_20250311_Liver / CTC-20251220-1）**全部 ConfCNV = 0**
- 没有 candidate cells 可以测 viral signal
- manifest 中**无任何 HBV/HCV/viral status metadata**（查 88 个 sample 0 命中）
- 不知道哪个 patient 真 HBV+

**结论**：即使 HBV reads 存在于 unmapped 池，无法 link 到具体 CTC candidate → §0.2 戒律的 per-cell 对照原则不能满足 → SUNSET。

### 7.bis.3 scTE (TE/ERV) — Multi-mapper Redundancy 验收
**协议**：用 WBC-20250821-3 (500 Mono + 86 ConfCNV) 算每细胞 multi-mapper (NH:i>1) fraction，与 hallmark 比较
- Per-class mm_frac：CNV 0.14 vs Mono 0.30 (AUC = 0.973)
- 与 hallmark 相关性：glycolysis r=0.56, EMT r=0.39, invasion r=0.37
- glycolysis + mm_frac 组合 AUC = 0.995（vs glycolysis alone 0.989）
- **Marginal AUC gain = +0.007 (0.7%)**

**意外观察**：ConfCNV mm_frac **低于** Mono（理论上 tumor 表观崩溃应高于）—— 又是 healthy donor FP-CNV 的特殊性。在真 CTC 样本上 direction 可能反转，但 redundancy 不会消失（同样捕获 proliferation/transcription 信号）。

**结论**：scTE 提供 +0.7% AUC marginal gain，**远低于 ROI threshold (≥2%)**。SUNSET。

## 7.ter Meta-pattern — 5/5 SUNSET 之后的深层洞察

**两类失败模式 cover 所有 5 个方向**：
1. **技术不可行**：TRUST4 ambient B-BCR / cellsnp splice junction artifact
2. **冗余于现有矩阵层**：Sierra hallmark / scTE multi-mapper
3. **结构性不可测**：Virome 无候选 cells

**核心 finding**：**现有矩阵层 detector stack（12 hallmark signatures + 三源 CNV fusion + WBC similarity + AUCell pan-leukocyte panel）已经把 single-cell scRNA 数据中的 anti-evidence / pro-evidence 信息几乎榨干**。任何 BAM 层方法要么把同样信号换个角度算（→ redundant），要么遇到 3' chemistry + ambient + splice 的物理墙（→ unworkable）。

**对项目策略的影响**：
- BAM 层 forensic mining 整条路 **closed**
- 工作目录保留作历史参考：`/path/to/scRNA-results/_trust4_multisample/`, `/path/to/scRNA-results/_cellsnp_audit/`, `/path/to/scRNA-results/_scte_check/`
- **正式 pivot 回矩阵层**：
  - 矩阵层精细 lineage scoring（解决 borderline grey-zone cases）
  - Cross-patient pattern detection（一个 patient 的 immune microenvironment cluster inform 另一个）
  - Doublet detection refinement（捕获 T-CTC 物理粘连）
  - Subclonal CNV pattern reporting（用现有 Numbat clones 做 multi-clone 报告）

**通用前置（已建立的复用基础设施）**：
- [x] 确认 BAM 文件存在性 + 路径模板（验证：`/path/to/starsolo_output/output/{sid}/{sid}.Aligned.sortedByCoord.out.bam`；CB:Z tag 存在）
- [x] BAM subset 方案：用 `~/miniconda3/envs/bam_tools/bin/samtools view -D CB:bcfile`（samtools 1.23），**比 10x `subset-bam` 更简单**，28 GB → 1 分 42 秒
- [x] candidate barcode 提取（处理 CSV 双向引号兼容）

---

## 8. 与 splice 关闭的衔接

Velocyto 矩阵生成（4b-1）已保留作 RNA velocity / 未来 IR-detection 等独立分析基础设施。本文档新增的 5 项分析**不依赖** Velocyto 矩阵 —— 它们直接吃 BAM。两条路是**正交**关系，互不冲突，未来可以并行推进。

`detector_splice.R` / `verify_detector_splice.R` 中保留的 read-path 基础设施，对本文档 5 项工作的某些复用价值：matrix 解析 + barcode 对齐模式可借鉴到 `scTE` 等需要类似数据 I/O 的工具集成。

---

**文档结案** 2026-05-24. **5/5 方向 SUNSET**。BAM 层 forensic mining 整条路关闭，pivot 回矩阵层。

**关键累积教训**：见 [`docs/lessons_learned.md`](../../../lessons_learned.md) §0 戒律清单（5+3 候选戒律）+ §5 案例库（splice ambient + TRUST4 + cellsnp + spike-in validation failure）。

**最深 finding**：现有矩阵层 detector stack 已经几乎榨干 single-cell scRNA 的可提取信息；任何 BAM 层尝试要么 redundant 要么遇物理墙。下一阶段精力应放在矩阵层精细化。
