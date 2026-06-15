# RM260420-1 / RM260420-2 配对样本：CTC / Tumor-like 调用集体假阳性复核

> Status: investigation note
> Date: 2026-05-11
> Scope: 同一乳腺癌病人（PT_RM260420）外周血样本，分别在大普（droplet）与新格元 v3 平台测序后跨平台一致性核查
> Trigger: 用户提问 "两个样本里找到的疑似癌细胞到底是不是癌细胞？Numbat 的 CNV 异常到底是真实的还是未成熟中性粒细胞导致的？"
> Related: `docs/improvement/todo/potential_gating_bug.md`（RM260421-2 Identity_Epithelial 漏判）、`docs/archive/improvement/implemented/chr19_systematic_cnv_false_positive.md`、`docs/archive/improvement/implemented/RM2604142_pan_leuko_unresolved_wbc.md`

## 1. 样本背景

| 字段 | RM260420-1 | RM260420-2 |
|---|---|---|
| 平台 | Dapu / droplet | Xingeyuan v3 |
| 化学 | 3' 标准 | 3' V3 |
| 病人 | PT_RM260420（乳腺癌患者） | 同 |
| 处理日期 | 2026-05-10 | 同日 |
| 报告 | `report_Patient_Dapu_PT_RM260420_20260510_181417.pdf` | `report_Patient_Xingeyuan_PT_RM260420_20260510_182648.pdf` |
| Numbat 参照 | external `lambdas_ref`（log 显示 "loaded from external path"；base config 自 2026-05-10 默认为 pooled WBC ref，时间窗一致，推断使用 pooled WBC） | 同 |
| 总细胞数（normalized） | 2,856 | 17,582 |
| Numbat-evaluated | 638 | 1,249 |
| Numbat tumor compartment | 190 | 265 |

两次采血 / 两套平台跑出来的 R/07 终末分类如下。

| Final_Subtype | RM260420-1 | RM260420-2 |
|---|---:|---:|
| CTC (Circulating Tumor Cell) | 1 | 6 |
| mCTC (Mesenchymal CTC) | 1 | 0 |
| Tumor-like Unresolved (CNV+, Immune-Imprinted) | 153 | 238 |
| Tumor-like Unresolved (CNV+, Leukocyte-Lineage) | 5 | 4 |
| Tumor-like Unresolved (CNV+, Lineage/QC-Limited) | 0 | 1 |
| Tumor-like Unresolved (CNV+) | 29 | 16 |
| CEC (Circulating Endothelial Cell) | 4 | 21 |
| TEC (Tumor-derived Endothelial Cell) | 1 | 0 |
| PLA (Platelet-Leuko Aggregate) | 0 | 1 |
| CAML (Phagocytic Macrophage) | 0 | 1 |
| **合计候选** | **194** | **288** |

第一感观容易把它解读为"两个平台都在同一个病人血里看到了恶性 + 内皮 + 髓系来源稀有细胞 → 真实病灶"。下面的 raw UMI / 单细胞 Numbat 复核**全面推翻**了这个直觉。

## 2. 关键负面证据（Raw UMI 层）

### 2.1 经典上皮分子身份证：双样本全员零

对所有 R/07 分类为 CTC / mCTC / Tumor-Unresolved / CEC / TEC / PLA / CAML 的细胞做 RNA `counts` 层 raw UMI 复核：

| 上皮 marker | RM260420-1 行存在 | RM260420-1 阳性细胞数 / 193† | RM260420-2 行存在 | RM260420-2 阳性细胞数 / 288 |
|---|---|---:|---|---:|
| EPCAM | × | — | ✓ | 0 |
| KRT8 | ✓ | 0 | ✓ | 0 |
| KRT18 | × | — | ✓ | 0 |
| KRT19 | × | — | × | — |
| KRT7 | ✓ | 0 | ✓ | 0 |
| CDH1 | ✓ | 0 | ✓ | 0 |
| MUC1 | ✓ | 1（1 UMI） | ✓ | 0 |

†RM260420-1：194 个候选中 1 个无法在 Seurat 中匹配到，下表统计 193 个匹配到的细胞 + 总分子身份证仅 1 个 MUC1=1 UMI。

**Epithelial Hard Anchor pass rate**（要求 EPCAM / KRT8 / 18 / 19 / 7 / CDH1 / MUC1 任一 ≥ 1 UMI）：

- RM260420-1：**1 / 193 = 0.5%**
- RM260420-2：**0 / 288 = 0.0%**

→ 两个平台的"疑似肿瘤池"在最基本的上皮分子身份层**全员零** / 近零。这与 RM260421-2 案例完全同型（参见 `potential_gating_bug.md`）。

### 2.2 乳腺癌特异性 marker 也是零

ESR1 / PGR / ERBB2 / FOXA1 / GATA3 / MLPH / AR 在两个样本的候选细胞中**全部** 0–2 UMI 级别。XBP1 在 -1 的候选池有 16.6% 检出（40 UMI 散布在 187 个细胞），在 -2 仅 2.7%。XBP1 是 unfolded protein response 通用基因，浆细胞 / 应激态髓系也高表达，**不能反推乳腺癌身份**。

→ 即便放宽到任何乳腺癌相关谱系 marker，**两个样本里都没有可识别的乳腺癌分子身份**。

### 2.3 候选细胞的真实身份指标全部指向中性粒 / 髓系

| 指标 | RM260420-1 Tumor-Unresolved (n=187) | RM260420-2 Tumor-Unresolved (n=259) |
|---|---|---|
| nCount_RNA 中位 | 2,231（IQR 516–8,426） | **525**（IQR 402–775） |
| nFeature_RNA 中位 | 1,397 | **339** |
| S100A8 / S100A9 检出率 | 70–75% | 93–94% |
| LYZ 检出率 | 87.7% | 17.4% |
| FCGR3B 检出率 | 0.5% | 73.0% |
| CXCR2 检出率 | 3.2% | 53.7% |
| LYST（不成熟 / 颗粒生成程序） | 77.5% | 56.0% |
| DEFA3 / DEFA4 / MPO / ELANE / AZU1 / BPI | 0–1.1% | 0.4–1.5%（合计 ~250 UMI） |
| Identity_Neutrophil UCell 中位 | 0.317 | **0.850** |
| Identity_Myeloid UCell 中位 | 0.400 | 0.280 |
| Identity_Epithelial UCell 中位 | 0.000 | 0.000 |
| PanLeuko_Class 主要标签 | Ref_Monocyte 81 + Observation 102 + 其他 4 | Ref_Neutrophil 191 + Ref_Monocyte 16 + Observation 49 |

**RM260420-1** 的候选池 PanLeuko 多数是 Ref_Monocyte（81/187），LYZ 高表达（87.7%）但 FCGR3B/CXCR2 偏低，对应 **单核 / 髓系单核细胞 + 部分激活态中性粒** 的混合。
**RM260420-2** 的候选池 PanLeuko 多数是 Ref_Neutrophil（191/259），CXCR2/FCGR3B 高表达，对应 **低复杂度成熟 + 少量未成熟中性粒** 的混合（nCount 中位 525，与 RM260421-2 的"13 个 CTC"低复杂度水平完全一致）。

CEC（4 / 21）做同样复核：上皮 marker 全 0、S100A8/9 80–100%、Identity_Neutrophil 0.87 中位。**与 Tumor-Unresolved 同源**——是被误标为 CEC 的同一类低复杂度髓系 / 中性粒细胞，不是真实循环内皮细胞。

## 3. Numbat 信号是"shadow clone"，不是单细胞肿瘤承载者

### 3.1 候选池 ≡ Numbat tumor compartment（同义群体，复核任一即代表整体）

| 样本 | Numbat tumor cells | 全部落在 R/07 rare-cell 标签内？ |
|---|---:|---|
| RM260420-1 | 190 | **100%**（187 → Tumor_Unresolved + 1 CTC + 1 ENDO + 1 OTHER） |
| RM260420-2 | 265 | **100%**（259 → Tumor_Unresolved + 6 CTC/OTHER） |

注：R/07 候选池本身就是从 Numbat / InferCNV 阳性细胞里挑出来的，二者 100% 重叠是 pipeline 内部一致性 / 同义反复，**不能独立作为"真实肿瘤"证据**。此处列出只是说明：复核候选池的分子身份 = 复核 Numbat tumor compartment 的分子身份，二者不存在"还有别处的真 CTC 没被 R/07 标"的可能。

### 3.2 共识 CNV 段：广宽全染色体事件，跨平台一致性弱

RM260420-1：14 段，**总 CNV 长度 1,795 Mb**；RM260420-2：8 段，**总 CNV 长度 1,344 Mb**。绝大多数段是 ≥ 75 Mb 的整臂 / 整染色体级 amp/loh。

| Chrom | RM260420-1 | RM260420-2 | 一致？ |
|---|---|---|---|
| 1 | bamp (104 Mb) + loh (96 Mb) | — | 不一致（仅 -1 有） |
| 2 | **loh** (242 Mb) | **amp** (241 Mb) | **方向相反** |
| 3 | amp (195 Mb) | amp (195 Mb) | ✓ |
| 4 | bamp (181 Mb) | amp (190 Mb) | 方向一致 |
| 5 | amp (181 Mb) | — | 不一致 |
| 6 | amp (170 Mb) | amp (170 Mb) | ✓ |
| 7 | loh (158 Mb) | — | 不一致 |
| 8 | — | amp (144 Mb) | 不一致 |
| 9 | — | loh (138 Mb) | 不一致 |
| 10 | — | amp (133 Mb) | 不一致 |
| 11 | del (6 Mb, **LLR 41.6**) | — | 不一致（见 3.3） |
| 12 | loh (133 Mb) | loh (133 Mb) | ✓ |
| 13 | amp (95 Mb) | — | 不一致 |
| 14 | loh (75 Mb) | — | 不一致 |
| 15 | loh (79 Mb) | — | 不一致 |
| 18 | amp (80 Mb) | — | 不一致 |

跨平台一致性 ~ 4/17 chromosomes（chr3、chr4、chr6、chr12，chr2 方向相反不计），且：

1. **一致的 4 条全部是几乎整条染色体 / 整臂级 amp/loh**（170–241 Mb）。真实乳腺癌 CTC 的 CNV 通常是局灶 + 偶有整臂事件（典型 1q gain、8q gain、16q loss、17p loss），不会出现 6 / 12 / 4 同时整染色体 amp/loh。
2. **chr2 一个 loh 一个 amp**——同一肿瘤基因组**不可能在两次外周血采样中表现为反向 CNV**。这是参照投影偏移的典型征。
3. **承载这些 CNV 信号的细胞**：100% 是 EPCAM / KRT / CDH1 / MUC1 全零的低复杂度髓系 / 中性粒细胞。
4. 与基础 WBC reference 的关系：两个样本都使用 `pooled_wbc_ref`（68 样本汇聚）作为 Numbat lambdas_ref。但 pooled WBC 中**低复杂度未成熟 / 激活态中性粒亚群**的染色体表达偏移仍会被 Numbat 投射成 amp/loh 信号——即"shadow clone" 形式。

**结论：跨平台共识不等于"同一肿瘤基因组遗传"，而等于"同一病人外周血中相似的中性粒 / 单核细胞亚群在两个平台都被 pooled WBC ref 投影成同向偏移"。**

### 3.3 chr11 11b 6 Mb focal del（LLR 41.6）的甄别 — 是细胞组成差，不是真删除

| 11q12-q13 区域基因 | tumor 检出率 | normal 检出率 | tumor 总 UMI | normal 总 UMI | 来源细胞类型 |
|---|---:|---:|---:|---:|---|
| **MS4A1 (CD20)** | 0.5% | 1.1% | **1** | **35** | **B 细胞特异 marker** |
| **MS4A4A** | 1.6% | 7.6% | **3** | **51** | 单核 / B / mast |
| MS4A6A | 51.6% | 67.2% | 290 | 966 | 髓系普遍 |
| FADD | 3.2% | 5.1% | 7 | 24 | 普遍 |
| KAT5 | 10.5% | 12.1% | 27 | 60 | 普遍 |
| RSF1 | 41.6% | 51.8% | 160 | 443 | 普遍 |
| CCND1 | 0.0% | 0.0% | 0 | 0 | 普遍（本样本未检出） |

最强证据：**MS4A1 (CD20) tumor / normal = 1 / 35 UMI；MS4A4A = 3 / 51 UMI**。CD20 是 **B 细胞特异 marker**。RM260420-1 normal compartment 含 5 个 Ref_B_Cell + Ref_NK + Ref_Monocyte 混合，tumor compartment 几乎全是 Ref_Monocyte（PanLeuko）+ Observation——B 细胞标志基因在 tumor 区"缺失"是**两区室细胞组成差冒充的**，而不是 11q12-q13 真实拷贝缺失。MS4A6A / RSF1 / KAT5 的下调更弱（约 1.2–1.3×），同样反映组成差。LLR 41.6 的"高置信"来自 Numbat 把这部分系统性细胞类型差异沿染色体平滑后投影成强假删除。

## 4. 综合判断

| 问题 | 结论 |
|---|---|
| 两个样本中的"疑似癌细胞" 是不是真的癌细胞？ | **不是**。两平台合计 482 个候选肿瘤细胞中，0–0.5% 通过最低限度上皮分子身份证 (EPCAM/KRT/CDH1/MUC1)，乳腺癌特异 marker (ESR1/PGR/ERBB2/FOXA1/GATA3/AR) 全员零。绝大多数细胞同时携带 S100A8/9 / LYZ / FCGR3B / CXCR2 / LYST 等中性粒-单核线性程序，并且 PanLeuko 自身就把它们标为 Ref_Neutrophil / Ref_Monocyte。 |
| Numbat 算出来的 CNV 异常是不是真实的？ | **不是单细胞肿瘤 CNV**，而是 shadow clone 群体投影。Numbat 在群体 / pseudobulk 层确实检测到 chr2 / 3 / 4 / 6 / 12 等染色体的 allelic / 表达偏移信号，但承载这些信号的细胞全部是 EPCAM/KRT 全零的低复杂度髓系 / 中性粒；跨平台只有 4 条染色体方向一致（且都是整臂 amp/loh），chr2 一个 loh 一个 amp 直接反向，11b 的"focal del" 来自细胞组成差（B 细胞 vs 单核）。这与文档化的 chr19 系统性 / RM260421-2 chr4 shadow clone 模式同型，本样本叠加了 **激活态 / 未成熟中性粒颗粒程序**（LYST 56–77%，DEFA*/MPO/ELANE/AZU1 散点检出）这一额外触发因素。 |
| 跨平台一致性能否反过来支持"真实肿瘤"？ | **不能**。一致的 4 条染色体全部是整臂 / 整染色体级 amp/loh，没有 focal driver；一致的方向更可能反映"同一病人外周血髓系亚群在两个平台被同一个 pooled WBC ref 投影成同向偏移"。这是 cohort-level reference 偏置带来的假一致性。 |
| 这是不是未成熟中性粒细胞导致？ | **是主因之一，但完整画像是"未成熟 / 激活态中性粒 + 单核 + 低复杂度细胞 + pooled WBC ref 投影偏移"叠加**。LYST、DEFA3/4、MPO、ELANE、AZU1、BPI、CAMP 在 RM260420-2 的候选池里有 100–280 UMI 量级的散点检出，命中 immature granule program；同时 nCount 中位 525 / nFeature 339 的低复杂度直接拖低 Numbat allelic 估计的稳定性。所以"未成熟中性粒"是触发因素之一，"低复杂度 + 髓系活化"是更广义的根本原因。 |

## 5. 临床报告措辞建议

两个样本的 PDF 报告均应措辞为：

> **"本样本未检出可确认的循环肿瘤细胞。"**
> Numbat 在群体层报告了多条染色体的拷贝数变异信号（RM260420-1: chr1/2/3/4/5/6/7/11/12/13/14/15/18，共 ~1,795 Mb；RM260420-2: chr2/3/4/6/8/9/10/12，共 ~1,344 Mb），但承载这些信号的细胞全员未通过上皮分子身份证（EPCAM / KRT8/18/19/7 / CDH1 / MUC1 全部 0–1 UMI），乳腺癌特异 marker（ESR1 / PGR / ERBB2 / FOXA1 / GATA3 / AR）零检出，转录组特征整体符合外周血低复杂度髓系 / 中性粒亚群（S100A8/9 70–94%、CXCR2 / FCGR3B 显著、未成熟颗粒程序 LYST 56–77%、DEFA3/4 / MPO / ELANE / AZU1 散点检出）。该信号最可能源于 pooled WBC reference 与样本髓系亚群表达分布的失配（"shadow clone"），不计入肿瘤负荷。
> 跨平台（Dapu / Xingeyuan）一致染色体只有 4 条（chr3 / 4 / 6 / 12），且全部为 ≥ 170 Mb 整臂 amp / loh，chr2 在两个平台方向相反，进一步支持非肿瘤遗传来源解释。

## 6. 应对方案（与已有提案对齐）

本案对应的修复方案与 `potential_gating_bug.md` 完全相同，**不需要新建独立提案**：

- **S1 (优先)**：在 R/07 / R/06 Epithelial gate 追加 raw UMI 硬锚点（EPCAM / KRT8 / 18 / 19 / 7 / CDH1 / MUC1 任一 ≥ 1 UMI）。两个样本的 482 个候选全部会被这道门拦下，降级为 Tumor-like Unresolved (Soft-Epi-Anchor-Only)；CEC / TEC 同步要求至少 1 个内皮硬锚点 (PECAM1 / VWF / CDH5 任一 ≥ 1 UMI)。
- **S2**：从 `identity_axes.Epithelial` 列表里降权 / 移除 LCN2 + CD24，避免它们驱动 UCell 评分。
- **S4 样本级哨兵**：当样本 `n_cells with EPCAM ≥ 1` + `n_cells with KRT8/18/19 ≥ 1` 占比 < 0.5%（本样本 RM260420-2 EPCAM=0 cells，KRT8/7=0 cells，detectability ≈ 0.02%），整体禁用 CTC 终末标签，全部降级到 Tumor-like Unresolved。
- **S5 nCount 下限**：Numbat 进入前对候选细胞加 nCount ≥ 800 / nFeature ≥ 500 阈值。RM260420-2 候选池 nCount 中位 525，绝大多数会被排除在"广播池"外。

补充：
- **B1（Numbat ref 计算门控）**：对承载 CNV 的 tumor compartment 细胞，在 Numbat 后置层检查 raw EPCAM/KRT total UMI = 0 时强制降级为 Artifact，并在 audit 字段加 `Numbat_Tumor_Carrier_Epi_UMI_Sum`。
- **B2**：考虑在 pooled WBC ref 中**按 DLD-chip 激活态分层**重建（成熟 vs 未成熟 vs 激活态中性粒），避免在低复杂度激活态群体上系统性产生 shadow clone。

## 7. 复现资料

- 复核脚本：
  - `scripts/ops/analyze_rm260420.R`（上皮 / 中性粒 marker raw UMI 复核）
  - `scripts/ops/analyze_rm260420_part2.R`（Numbat tumor / normal compartment 细胞分布、chr11 focal del 甄别）
- 原始审计输出：`/tmp/rm260420_audit.txt`、`/tmp/rm260420_audit_p2.txt`
- 引用样本结果：
  - `/path/to/scRNA-results/RM260420-1/`
  - `/path/to/scRNA-results/RM260420-2/`

## 8. 重要负面发现归档

1. **RM260420-1（Dapu）与 RM260420-2（Xingeyuan）在分子证据上均没有可确认的 CTC**。R/07 报告的 2 + 6 个 CTC / mCTC 都是 EPCAM / KRT / CDH1 / MUC1 全零的低复杂度髓系 / 中性粒细胞；与同样本的 187 + 259 个 Tumor-like Unresolved (CNV+) 同源。
2. Numbat 在群体层报告的 chr1–18 多染色体 amp / loh 信号在**单细胞层缺乏任何上皮承载者**——最一致的解释是 pooled WBC ref 与样本激活态 / 未成熟中性粒 / 单核亚群表达分布失配 + 低复杂度细胞引发的 allelic 估计不稳。
3. **跨平台 4 条染色体方向一致并不能作为真实肿瘤的旁证**：一致染色体全部是整臂 / 整染色体级事件，chr2 方向反向，且 carrier 细胞分子身份全员非上皮。
4. 病人 PT_RM260420 的临床报告（两份 PDF）应改为"未检出可确认 CTC；Numbat 群体 CNV 信号最一致解释为 pooled WBC reference 失配 / 髓系背景偏移，不计入肿瘤负荷"。
