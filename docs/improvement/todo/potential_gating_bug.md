# Identity_Epithelial / Identity_SCLC_P UCell 漏判：辅助基因驱动的伪 CTC 案例

> Status: investigation note / improvement proposal
> Date: 2026-05-12（更新：新增 RM260424-2 案例 —— SCLC 患者，单基因 AVIL 驱动 Identity_SCLC_P z=8.89,暴露第三条逃逸路径"小 panel 单基因升格"）
> Scope: R/07 rare-cell calling、`Identity_Epithelial` / `Identity_SCLC_P` UCell 模块、CTC / mCTC / CTC-Cloaked 分类 gate、CNV verification 升格路径、AUCell panel coverage 控制
> Trigger:
>   1. RM260421-2（PT_RM260421，疑似 SCLC 患者）chr4 broad amp Numbat 调用复核
>   2. RM260420-2（PT_RM260420,乳腺癌患者）跨平台（Dapu / Xingeyuan）6 CTC 上皮表达溯源
>   3. RM260424-2（PT_RM260424,SCLC 患者）pipeline 报告 16 CTC + 1 CTC-Cloaked + 1 CHC + 1 TIC,逐细胞复核发现 SCLC 神经内分泌 / 上皮硬锚点全失,Identity_SCLC_P z=8.89 单基因 AVIL 驱动
> Related: `docs/rare_cell_strategy_v15.md`、`docs/archive/improvement/implemented/chr19_systematic_cnv_false_positive.md`、`docs/improvement/todo/RM260420_paired_platform_false_ctc.md`

## 1. 背景

RM260421-2 是病人 PT_RM260421（姊妹样本 RM260421-1 / -3 登记瘤型为"肺癌-小细胞腺癌"/"小细胞肺癌"）的 CTC 分选 + WBC 分选血液样本，新格元 3' V3 化学，pooled WBC ref 已启用。

R/06 Numbat 结果：

- 唯一 consensus 段：**chr4 broad amp**（53.3–189.9 Mb，≈190 Mb，theta_mle 0.093，phi_mle 1.52，LLR 148.4，470 SNPs，364 genes）
- 1,261 Numbat-evaluated cells 中 303 落入 tumor compartment（clone 2），mean p_cnv 0.80
- R/07 终末分类把 303 cells 拆成：
  - CTC 11、CTC-Cloaked 1、mCTC 1（合计 **13 个被标记为"真 CTC 家族"**）
  - Tumor-like Unresolved (CNV+) 11
  - Immune-Imprinted 77
  - Leukocyte-Lineage 4
  - Lineage/QC-Limited 198

第一轮复核曾把这 13 个 CTC-family 细胞作为该样本"分子证据上真实的肿瘤细胞"。**第二轮 raw UMI 复核推翻了这一结论**——这 13 个细胞实际是低复杂度中性粒细胞，被 `Identity_Epithelial` UCell rank 通过两个非特异辅助基因漏过 gate，再叠加 Numbat chr4 假阳性，被误推入 CTC 类。

## 2. 现象：13 个 CTC-family 细胞的 raw UMI 复核

### 2.1 经典上皮 marker 全为零

`Identity_Epithelial` 模块基因列表（`configs/run_config.yaml::identity_axes.Epithelial`）19 个；13 个 CTC 的 RNA assay `counts` layer 总 UMI：

| 基因 | 13 CTC 总 UMI | 检出率（cells > 0） | 备注 |
|---|---|---|---|
| **EPCAM** | **0** | 0/13 | 全样本仅 5 cells 阳性 |
| **KRT8** | **0** | 0/13 | 全样本仅 15 cells 阳性 |
| **KRT18** | **0** | 0/13 | 全样本仅 34 cells 阳性 |
| **KRT7** | **0** | 0/13 | 全样本 59 cells 阳性 |
| **CDH1** | **0** | 0/13 | 全样本 18 cells 阳性 |
| **MUC1** | 0 | 0/13 | 全样本 44 cells 阳性 |
| KRT19 / KRT15 / KRT17 | — | — | **全样本零检出**，被 STARsolo `min_cells` 过滤掉，行不存在 |
| TACSTD2 / SFN / CLDN4 / CLDN7 / DSP / PKP1 / GABRP / AGR2 | 0–1 | ≤1/13 | 全样本检出率均 < 0.4% |
| **LCN2** | 18 | **7/13 (54%)** | ← 驱动 Identity_Epithelial |
| **CD24** | 16 | **6/13 (46%)** | ← 驱动 Identity_Epithelial |

→ 13 个 CTC 中**没有任何细胞表达 EPCAM / KRT 全家族 / CDH1 / MUC1 任一**；`Identity_Epithelial` UCell 得分（per-cell 0.05–0.14）**完全由 LCN2 + CD24 这两个非特异辅助基因驱动**。

### 2.2 这 13 个 CTC 的真实身份指标

| 模块 / 基因 | 13 CTC 检出率 / 得分 | 解读 |
|---|---|---|
| S100A8 | 100% | 强中性粒钙卫蛋白 |
| S100A9 | 100% | 同上 |
| MNDA | 92% | 髓系核抗原 |
| CAMP | 38% | 中性粒抗菌肽 |
| DEFA3 / DEFA4 | 38% / 15% | 中性粒颗粒 defensin |
| PTPRC (CD45) | 54% | 全 hematopoietic |
| ITGAM (CD11b) | 46% | 髓系/中性粒 |
| FCGR3B | 23% | 成熟中性粒 marker |
| Identity_Neutrophil (per-cell UCell) | 0.25–0.96，中位 0.46 | 高 |
| Identity_Myeloid (per-cell UCell) | 0.12–0.40 | 中-高 |
| Identity_Hema_Imprint (per-cell UCell) | 0–0.38 | 中等 |
| nCount_RNA | 251–1,467 | **低复杂度** |
| nFeature_RNA | 213–880 | **低复杂度** |

→ 转录组特征整体符合**低复杂度成熟 / 部分未成熟中性粒细胞**，与同样本的 198 个 "Lineage/QC-Limited" 细胞同源。

### 2.3 全样本级上皮 marker 阳性细胞与 CTC 集合不重叠

全样本 16,835 细胞中表达任一经典上皮 marker 的细胞极少（EPCAM 5 / KRT8 15 / KRT18 34 / KRT7 59 / CDH1 18 / MUC1 44 cells，互相高度不重叠但合计 < 200 cells），且这些细胞**没有一个被 R/07 分类到 CTC 家族**。也就是说：

> **样本中真正表达上皮 marker 的细胞集合**（≤200 cells）与 **R/07 输出的 CTC-family 集合**（13 cells）是两个互不重叠的群。

### 2.4 pseudobulk SCLC z>0 也是统计假象

pseudobulk diagnostic（`R/08_clinical_report.R`）输出 CTC_Family 行：

| signature | wbc_centered_z | raw_logcpm_mean |
|---|---|---|
| Identity_Epithelial | +4.58 | 1.41 |
| SCLC_A | +1.91 | 0.59 |
| SCLC_N | +2.18 | 0.67 |
| Identity_SCLC_P | +2.63 | 2.03 |
| SCLC_P | -1.28 | 1.52 |
| SCLC_Y | -7.33 | 0.94 |
| **Identity_Artifact**（皮肤鳞状） | **0.00** | **0.00** |
| **ArtifactRisk_Myeloid_Granule_Burst** | **+16.44** | **5.06** |
| ArtifactRisk_Inflammatory_S100 | -0.44 | 7.08 |
| Hallmark_emt | -29.96 | 2.92 |

数值上 SCLC_A / SCLC_N / Identity_SCLC_P 都是正 z。但追到 raw UMI：

- **ASCL1 / INSM1 / CHGA / NEUROD1 / POU2F3 / FOXA2 / NKX2-1**：全样本零检出（行不存在）
- **SYP**：13 个 CTC 合计 0 UMI（全样本仅 20 UMI / 19 cells）
- **NCAM1**：13 CTC 合计 1 UMI
- **PROX1 / SEZ6 / RET**：13 CTC 全 0
- **AVIL**：13 CTC 中 4 个有 1–2 UMI

经典 SCLC-A 神经内分泌 TF 在该样本**全局缺失**。pseudobulk 正 z 来自 logCPM 计算的统计放大：CTC pseudobulk 总 UMI 仅 8,950（远低于任何 WBC reference 的 5M–60M 量级），WBC reference 中这些近零基因的 cross-group SD 极小，z 分母极小 → 微小噪音被放大为 z ≈ +2。**不能解读为 SCLC 谱系证据**。

### 2.5 Artifact 得分要拆成两类

用户复核时关注到这 13 个 CTC 的 "artifact 得分不低"——需要拆分：

1. **`Identity_Artifact`（皮肤/鳞状/角化轴）**：基因列表 = KRT1 / KRT10 / KRT14 / KRT5 / SBSN / KRT16 / IVL / SPRR1B / LOR / FLG / LCE1C / DSG1 / DSC1 / KRT6A / KRT15 / KRT13。**13 个 CTC 全部为 0**。**不是皮肤 needle contamination**。

2. **`ArtifactRisk_Myeloid_Granule_Burst`（pseudobulk-only）**：基因列表 = ELANE / PRTN3 / AZU1 / MPO / CAMP / DEFA1 / DEFA3 / DEFA4 / LCN2。`z = +16.44`，由 CAMP（38%）、DEFA3（38%）、LCN2（54%）、DEFA4（15%）撑起来。这**不是 artifact**——是这群细胞**本身的中性粒颗粒蛋白程序**。模块命名为 "ArtifactRisk" 是因为它**出现在"上皮 candidate"身上**就意味着 candidate 多半是伪装成上皮的中性粒。本案完全对上。

## 2bis. 案例 2：RM260420-2（乳腺癌，跨平台配对）— 同型，并暴露 CNV-only 升格路径

RM260420-2 是病人 PT_RM260420（乳腺癌患者）的外周血样本，新格元 3' V3 化学，pooled WBC ref 已启用。同病人 Dapu 平台样本 RM260420-1 配对存在。R/07 在 -2 上报告 **6 个 CTC (Circulating Tumor Cell)**。完整跨平台档案见 `docs/improvement/todo/RM260420_paired_platform_false_ctc.md`。

### 2bis.1 6 个 CTC 的 raw UMI 复核（Identity_Epithelial panel 全展开）

| # | barcode 简写 | nCount | nFeature | PanLeuko | Identity_Epi | Numbat p_cnv | CNV_Verify_Status | epi-panel 阳性基因 |
|---|---|---:|---:|---|---:|---:|---|---|
| 1 | CGAGATAGT… | 2,075 | 905 | Observation | **0.105** | 0.988 | Verified_Tumor | **LCN2 = 27**, **CD24 = 7** |
| 2 | CGTTAGCGT… | 1,838 | 1,088 | Observation | **0.000** | 0.999 | Verified_Tumor | **（无）** |
| 3 | CCTTGAATC… | 1,346 | 774 | Observation | **0.121** | 0.759 | Verified_Tumor | TACSTD2=1, LCN2=1, CD24=2 |
| 4 | AGGAGCAAT… | 1,071 | 665 | Ref_Neutrophil | 0.052 | 0.997 | Verified_Tumor | CD24=5 |
| 5 | GCGAGTAAC… | 673 | 466 | Ref_Neutrophil | **0.000** | 0.980 | Verified_Tumor | **（无）** |
| 6 | GAGGATTGA… | 447 | 246 | Ref_Neutrophil | **0.000** | 0.864 | Verified_Tumor | **（无）** |

经典上皮硬锚点逐基因检测：EPCAM / KRT8 / KRT18 / KRT7 / CDH1 / MUC1 / SFN / CLDN7 / DSP 在所有 6 个细胞里**全部 0 UMI**；KRT19 / CLDN4 / KRT17 / KRT5 / PKP1 / GABRP / AGR2 在整个 17,582 细胞样本里都没检出。**没有任何一个经典上皮硬锚点亮起来过。**

6 个细胞合计的"上皮信号"只有 42 UMI：**LCN2 = 28 UMI (2 cells) + CD24 = 14 UMI (3 cells) + TACSTD2 = 1 UMI (1 cell)**。

### 2bis.2 关键新现象：3/6 细胞的 Identity_Epithelial = 0，是 CNV 路径单独升格的

与 RM260421-2 不同（那里 13 个 CTC 都至少在 Identity_Epithelial 上拿到 0.05–0.14 分），**RM260420-2 这 6 个 CTC 里有 3 个 (cells #2, #5, #6) 的 Identity_Epithelial UCell 分数 = 0**——它们的上皮 panel 19 个基因里**没有任何一个 ≥ 1 UMI**。R/07 audit 字段显示这 6 个细胞**全部** `CNV_Verify_Status = Verified_Tumor`、`CNV_Verify_Source = R06_CNV_bundle`、`Classification_Audit = "CNV-verified tumor-like cell retained for final lineage resolution"`。

→ **CNV 路径绕过了 Identity_Epithelial gate 直接升格 CTC**。这暴露了 R/07 / R/06 升格逻辑里的一条**独立逃逸路径**——当 `Numbat p_cnv ≥ 阈值 AND compartment == tumor` 时，即便上皮门完全没过也会被标记为 CTC。

### 2bis.3 LCN2 / CD24 与 Numbat CNV 区染色体位置直接共定位

RM260420-2 Numbat 共识 CNV 段（仅列与本案相关的）：

- **chr6 amp**（350 kb – 170.6 Mb，LLR = 8.5，253 SNPs，338 genes）
- **chr9 loh**（14 kb – 137.6 Mb，LLR = 5.8，70 SNPs，319 genes）

承载"上皮信号"的两个基因正好坐在这两个 CNV 区里：

- **LCN2 在 chr9q34.11**（约 130 Mb） → 落在 Numbat chr9 loh 区内
- **CD24 在 chr6q21**（约 107 Mb） → 落在 Numbat chr6 amp 区内
- TACSTD2 在 chr1p32.1，本样本 chr1 无 CNV 调用（仅作对照）

这就是 `docs/archive/improvement/implemented/chr19_systematic_cnv_false_positive.md` 与 `docs/archive/improvement/sunset/remove_immature_neu.txt` 警告的"基因簇转录爆发被 InferCNV / Numbat 平滑算法误判为 CNV"模式的**外推确认**：之前发现这个模式发生在 chr19p13.3（ELANE/PRTN3/AZU1 簇）、chr1q21（S100A8/9）、chr8p23（DEFA*）等"经典中性粒颗粒簇"上，**本案显示它同样发生在 chr9q34（LCN2）和 chr6q21（CD24）**——任何在中性粒 / 髓系活化态下高表达的基因都会触发这个循环。

闭环放大链：

1. 激活态髓系 / 中性粒细胞高表达 LCN2（chr9q34）+ CD24（chr6q21）
2. InferCNV / Numbat 把局部高表达读成 chr6 amp / chr9 loh
3. 该细胞被 R/06 标记为 Numbat tumor compartment，`p_cnv > 0.5`
4. 同一对基因（LCN2 + CD24）也是 `Identity_Epithelial` 列表成员 → UCell 给出非零得分（在 3/6 细胞上）或 0（在 3/6 细胞上）
5. 即便 UCell = 0，R/07 / R/06 的 **CNV verification 路径**也会以 `Verified_Tumor` 标签直接升格 CTC
6. 最终 PDF 报告把它写成"乳腺癌患者外周血中检出 6 个 CTC"

### 2bis.4 同病人配对样本 RM260420-1（Dapu）旁证：一致的中性粒 / 髓系背景

跨平台对比（详见 `RM260420_paired_platform_false_ctc.md`）：

- RM260420-1 也报告 1 CTC + 1 mCTC + 187 Tumor-like Unresolved，**上皮硬锚点通过率 = 1/193 = 0.5%**（仅 1 个 MUC1 = 1 UMI）。该样本 PanLeuko 主导是 Ref_Monocyte（81/187 候选）。
- 跨平台 Numbat 仅 chr3 / chr4 / chr6 / chr12 4 条染色体方向一致（全部为整臂 amp / loh），chr2 一个 loh 一个 amp 直接方向反向。
- 两个平台的 Tumor-like Unresolved 池都有 LYST（56–77%）、DEFA3/4 / MPO / ELANE / AZU1 / BPI 散点检出，命中 immature granule 程序。

→ RM260420-2 的"伪 CTC 来源"与 RM260421-2 完全同型（LCN2 / CD24 驱动 + 中性粒 / 髓系背景 + Numbat 群体投影 CNV）；RM260420-1 是同病人同型背景下的旁证（Dapu 平台也产生相同性质的假阳性，只是 R/07 多数没升格到 CTC 标签层）。

## 2tris. 案例 3:RM260424-2(SCLC 患者)— 单基因 AVIL 撑起 Identity_SCLC_P,暴露第三条逃逸路径

RM260424-2 是病人 PT_RM260424(确诊小细胞肺癌)的 CTC 分选 + WBC 分选血样,新格元 3' V3 化学,pooled WBC ref 已启用,与 RM260423-1/-2 / RM260421-1 / RM260417-1 同批(`configs/batch/run_config_0509_oss_extra.yaml`)。R/07 在该样本上**报告 16 个 CTC + 1 个 CTC-Cloaked + 1 个 CHC + 1 个 TIC**(共 19 个肿瘤家族标签),Numbat 给出 5 个克隆(clone 2/3/4/5 全染色体广 amp,clone 1 = 655 cells diploid 基线)。

### 2tris.1 16 个 CTC 的 raw UMI 全 panel 复核

对 `Identity_Epithelial`(19 基因,矩阵存留 13)、`Identity_SCLC_P`(6 基因,矩阵存留 2)、`Identity_Neuroendocrine`(5 基因,矩阵存留 1)、`Identity_Artifact`(16 基因,矩阵存留 4)、中性粒 marker 全部展开:

**上皮硬锚点(Identity_Epithelial,EPCAM / KRT8/18/19/7 / TACSTD2 / SFN / CLDN7 / MUC1 / CDH1 / LCN2 / DSP / CD24,13 个在矩阵):**
- 16 个 CTC 里 panel 命中数:**mean = 0.12,median = 0,max = 2,只有 1 个细胞有任何上皮 panel 基因表达**
- 具体逐细胞:`EPCAM / KRT8 / KRT18 / KRT19 / KRT7 / MUC1 / CDH1 / CLDN7 / SFN / LCN2` 全部 **0/16**;`TACSTD2 = 1/16`、`CD24 = 1/16`(同一个细胞 c14)

**SCLC 神经内分泌轴(Identity_Neuroendocrine + SCLC_A 在矩阵的部分):**
- `SYP = 1/16`(细胞 c13 唯一 +)、`NCAM1 / ENO2 / RET / SEZ6 / CHGA / CHGB / INSM1 / DLL3` 全 0
- **`CHGA / INSM1 / ASCL1 / NEUROD1 / POU2F3` 都不在矩阵中**(全样本未通过 STARsolo `min_cells` 阈被滤掉,行不存在)

**Identity_SCLC_P (POU2F3 / AVIL / CHAT / POU2AF2 / DCLK1 / TRPM5,矩阵只存活 AVIL + DCLK1):**

| 基因 | 矩阵存在? | 16 CTC 检出率 | 16 CTC 均值 logCPM |
|---|---|---|---|
| **AVIL** | ✓ | **87.5% (14/16)** | **2.40** |
| DCLK1 | ✓ | 0% | 0 |
| POU2F3 | ✗(被过滤) | — | — |
| CHAT | ✗ | — | — |
| POU2AF2 | ✗ | — | — |
| TRPM5 | ✗ | — | — |

→ **Identity_SCLC_P z=8.89 完全来自单基因 AVIL**(panel coverage = 2/6 = 0.333,但仅 AVIL 有信号)。POU2F3(SCLC-P 的真正核心 TF,Rudin 2019 分型主导基因)**根本没有任何表达证据可被评估**。

**中性粒 / 髓系 panel(16 个 CTC):**

| 基因 | 检出率 | 解读 |
|---|---|---|
| **MNDA** | **100% (16/16)** | 骨髓核分化抗原,髓系特异 |
| **CSF3R** | **100% (16/16)** | G-CSF 受体,粒细胞系 |
| IFITM2 | 94% | 干扰素诱导,广 |
| S100A8 | 94% | 中性粒钙卫蛋白 |
| S100A9 | 94% | 中性粒钙卫蛋白 |
| PTPRC (CD45) | 81% | 全 hematopoietic |
| FCGR3B | 75% | 成熟中性粒(CD16B) |
| CXCR2 | 75% | 中性粒趋化因子受体 |
| ITGAM (CD11b) | 12% | 髓系 |
| G0S2 | 25% | 中性粒 |
| ELANE / DEFA3 | 6% / 6% | 未成熟粒细胞颗粒(1 cell 同时 +) |

→ 16/16 同时阳 MNDA + CSF3R + S100A8 + S100A9,**这是中性粒细胞的标准表型**。

### 2tris.2 16 个 CTC 与 370 个 Immune-Imprinted 假阳性细胞除 AVIL 外完全无差异

R/07 把 RM260424-2 的 11,338 CNV+ 候选拆为:CTC = 16;`Tumor-like Unresolved (CNV+, Immune-Imprinted)` = 370;Lineage/QC-Limited = 235;Leukocyte-Lineage = 37;CNV+ unresolved = 15;Diploid Baseline = 10,732。把 CTC(16)与最大同源类 Immune-Imprinted(370)对齐:

| 维度 | CTC (16) | Immune-Imprinted (370) | Background WBC (n=500) |
|---|---|---|---|
| CNV_Z_Score 均值 / 中位 | 3.40 / 3.76 | 3.30 / 3.44 | — |
| CNV_Z_Score 范围 | 0.16 – 4.37 | -1.11 – 8.25 | — |
| Numbat clone 分布 | 2:3, 3:1, 4:2, 5:10 | 2:80, 3:56, 4:70, 5:161 | — |
| PTPRC 阳率 / 均值 | 81% / 3.02 | 97% / 3.61 | 95% / 3.47 |
| S100A8 阳率 / 均值 | 94% / 4.41 | 94% / 4.45 | 97% / 4.78 |
| S100A9 阳率 / 均值 | 94% / 4.83 | 97% / 4.91 | 96% / 5.22 |
| CXCR2 阳率 / 均值 | 75% / 2.39 | 64% / 2.04 | 72% / 2.21 |
| MNDA 阳率 / 均值 | 100% / 4.53 | 97% / 4.19 | 96% / 4.27 |
| CSF3R 阳率 / 均值 | 100% / 3.75 | 91% / 3.31 | 92% / 3.27 |
| EPCAM / KRT8 / KRT18 阳率 | 0% / 0% / 0% | 0% / 0% / 0% | 0% / 0% / 0% |
| **AVIL 阳率 / 均值** | **87.5% / 2.40** | **0.3% / 0.00** | 4.8% / 0.12 |

→ 两组在 CNV 强度、Numbat 克隆分布、所有中性粒标志、所有上皮硬锚点上**统计无差异**;唯一让 R/07 把这 16 个细胞从"Immune-Imprinted contamination"提升到"CTC"的因素就是 AVIL 表达。Pipeline 把 370 个同型细胞拦住了,但 14 个 AVIL+ 漏过。

### 2tris.3 SCLC 染色体经典特征在 inferCNV 平滑信号上完全缺失

pooled WBC ref 对照下,16 个 CTC 各染色体平均平滑信号(>1 = gain, <1 = loss):

| chr | SCLC 期望事件 | 观察 CTC – Ref diff |
|---|---|---|
| 3 | **3p loss** | **+0.016**(方向相反) |
| 13 | **13q loss (RB1)** | -0.010(噪声级,RB1 杂合缺失应远强于此) |
| 17 | **17p loss (TP53)** | -0.005(几乎平) |
| 5 | **5p gain** | +0.005(极弱) |
| 8 | **8q gain (MYC)** | +0.006(极弱) |
| 19 | 非经典 SCLC 位点 | -0.027(最大幅度,但无生物学预期) |
| 2 / 4 | 非经典 | +0.016 / +0.016(均与 Numbat "全染色体 amp" 一致) |

Numbat clone 共识 CNV(自 `numbat/bulk_clones_final.tsv.gz`)在 clone 5(占 285 cells,16 CTC 中 10 个属之)显示**chr1-18 几乎条条 amp、无 del 调用**——这是中性粒 RNA 基因簇广泛"高表达爆发"被 BAF + logFC 联合统计读作 CN gain 的已知模式(`chr19_systematic_cnv_false_positive.md` 同型),**不是 WGD**(真正的 WGD 应叠加局部 loss,尤其 3p/13q/17p)。

### 2tris.4 Pipeline 自己的 pseudobulk 评分已经暗示有 artifact 风险

`reports/RM260424-2_pseudobulk_diagnostic_scores_*.csv` 中 Classic_CTC 行:

| signature | wbc_centered_z | coverage |
|---|---|---|
| **Identity_SCLC_P** | **+8.89** | **0.333 (2/6)** |
| Identity_Epithelial | +2.22 | 0.684 (13/19) |
| SCLC_A | +3.60 | 0.286 |
| SCLC_N | +2.39 | 0.700 |
| SCLC_P (AUCell raw,8 基因) | +1.82 | 0.375 (3/8) |
| SCLC_Y | -7.40 | 0.750 |
| Identity_Hema_Imprint | **-10.04** | 1.000 |
| Identity_Myeloid | -3.89 | 1.000 |
| Identity_Lymphoid | -3.05 | 1.000 |
| Identity_Neutrophil | +0.85 | 1.000 |
| **ArtifactRisk_Myeloid_Granule_Burst** | **+6.37** | 0.889 |
| Hallmark_emt | -29.44 | 0.75 |
| Hallmark_proliferation | -1.16 | 1.000 |

对照 `Immature_Neu_CNV_Suspect`(pipeline 自带的中性粒 CNV 嫌疑 pseudobulk 标签):

| signature | Immature_Neu z | Classic_CTC z | 差 |
|---|---|---|---|
| Identity_Epithelial | **+3.53** | +2.22 | Immature_Neu **更上皮** |
| **ArtifactRisk_Myeloid_Granule_Burst** | **+16.91** | +6.37 | 同向,Immature_Neu 更强 |
| Identity_SCLC_P | +2.32 | +8.89 | CTC 显著高(单基因 AVIL 差) |
| Identity_Neutrophil | +0.86 | +0.85 | **几乎相等** |

→ **CTC 与 Immature_Neu_CNV_Suspect 在所有中性粒/髓系/artifact 通道上同向**;CTC 仅在 Identity_SCLC_P 单维度上分得开,而那一维就是单基因 AVIL。"Identity_Epithelial z=2.22 + ArtifactRisk_Granule_Burst z=6.37" 的组合本身已经是 pipeline 在 self-flag,只是没有自动降级。

### 2tris.5 报告头 patient metadata 漏传(独立 bug)

`reports/report_Patient_Unknown_PT_RM260424_*.pdf`——配置里写明 `target_tumor_type: small_cell_lung_cancer`,但报告 header 落回 `Patient_Unknown`。说明 R/08 临床报告生成阶段 patient_id / disease_type metadata 没有正确从 sample yaml 透传到报告。**不改变本案 CTC 判定**(无论是否走 SCLC-targeted gate,中性粒标志 + 缺乏上皮/NE/SCLC 染色体特征都不应该被打成 CTC),但属于独立的 Phase B 元数据 propagation bug,需要在 R/08 单独修复。

### 2tris.6 与前两个案例的对比

| 维度 | RM260421-2 | RM260420-2 | **RM260424-2** |
|---|---|---|---|
| 病人 | PT_RM260421(疑似 SCLC) | PT_RM260420(乳腺癌) | **PT_RM260424(SCLC)** |
| Pipeline 报告 CTC 数 | 13 | 6 | **16 + 1 Cloaked + 1 CHC + 1 TIC = 19** |
| 漏判 panel | Identity_Epithelial | Identity_Epithelial | **Identity_SCLC_P** |
| 驱动基因 | LCN2 + CD24(2 个辅助) | LCN2 + CD24 + TACSTD2 | **AVIL(单基因)** |
| Panel 总基因数 / 矩阵存活 | 19 / 13 | 19 / 13 | **6 / 2** |
| Panel 实际驱动基因数 | 2 | 2-3 | **1** |
| 经典硬锚点(EPCAM/KRT/CDH1/MUC1) | 全 0 | 全 0 | **全 0** |
| 经典 NE TF(POU2F3/ASCL1/NEUROD1/INSM1/CHGA) | 全 0 | n/a | **不在矩阵(被过滤)** |
| Numbat CNV 调用类型 | chr4 broad amp | chr6 amp + chr9 loh | **几乎全染色体 amp(clone 5)** |
| CNV 假阳性根源 | DLD-chip 中性粒 chr4 信号偏置 | LCN2(9q34)+CD24(6q21)与调用区共定位 | **中性粒 RNA 爆发被读为全基因组 amp** |
| 第二/第三条逃逸路径 | (单路) | **CNV-only 路径**(3/6 上皮 UCell=0) | **小 panel 单基因路径**(Identity_SCLC_P 2/6 coverage 不拦) |
| 临床医学判定 | 0 confirmed CTC | 0 confirmed CTC | **0 confirmed CTC** |

三案共同特征(已可标记为"系统性 DLD-chip 外周血样本伪 CTC 模式"):
1. 经典上皮硬锚点(EPCAM/KRT8/18/19/7/CDH1/MUC1)全 0 或近 0
2. 经典疾病特异 marker(乳腺 ESR1/PGR/ERBB2 或 SCLC POU2F3/ASCL1 等)零检出或全样本缺失
3. 中性粒/髓系 marker(MNDA/CSF3R/S100A8/9/PTPRC)在"CTC"细胞上高阳率
4. Pipeline 把这些细胞与同型 Immune-Imprinted contamination 切开,所依赖的只是 1-3 个非特异辅助基因
5. Numbat / inferCNV 群体 CNV 信号叠加进一步增强"看似真"的故事,但 SCLC/乳腺癌的染色体经典事件全部缺席

## 3. 假设的机制（gating bug）

`R/07_run_aucell.R` / `R/06_infercnv_scoring.R` 中 epithelial gate 使用：

```r
i_epi <- (safe_extract("Identity_Epithelial") > ip) | (safe_extract("Epithelial_Score") > ip)
```

`Identity_Epithelial` UCell rank 在 19 个基因中**有 2 个 hit 即可被推到通过阈值（ip 动态切点）以上**。当：

1. 样本经典上皮 marker（EPCAM / KRT8 / 18 / 19 / 17 / 15 / 7 / CDH1 / MUC1）全局零或近零表达
2. 细胞 nCount 极低（200–1500）→ UCell rank denominator 也小
3. 细胞同时表达 LCN2 + CD24（中性粒/活化髓系常态）
4. 由于 LCN2 + CD24 在 19 基因里占据较高 rank → UCell 得分非零、过软阈

→ **gate 漏判**。一个低复杂度中性粒细胞被错误标为 "epithelial candidate"。

后续放大链：

5. 该细胞 CNV_Z_Score 边缘偏高（CNV 区域 ambient + 参照失配）
6. Numbat 单细胞后验 `p_cnv > 0.5`（群体 CNV 信号广播到候选池）
7. R/07 把 epithelial gate 通过 + CNV+ 的细胞分类为 **CTC**（或 mCTC / CTC-Cloaked）

### 3.0 RM260420-2 暴露的第二条逃逸路径：CNV-only 升格

RM260420-2 案例显示**漏判路径不止一条**。3/6 个 CTC 在 Identity_Epithelial UCell = 0（panel 19 基因里没有任何 ≥ 1 UMI）的条件下仍被升格为 CTC，这条路径绕过了上皮 gate：

- 当 `CNV_Verify_Status == "Verified_Tumor"`（来源 `R06_CNV_bundle`，即 Numbat 单细胞 `p_cnv > 阈值` 且 compartment == tumor）
- 在 R/07 / R/06 的合并逻辑里，CNV verification 标签可以**单独**把一个细胞推上 "CTC" 终末类别
- 此时上皮证据缺失被 `Classification_Audit = "CNV-verified tumor-like cell retained for final lineage resolution"` 这一句话掩盖过去

→ 即便 §5.1 的"上皮 raw UMI 硬锚点"提案被实施，CNV-only 路径仍是另一道单独的升格门。需要在 §5 解决方案里追加一个"**CNV-verified 不等于 CTC 终末标签**"的硬约束（见 §5.6 新增 S6）。

### 3.0bis RM260424-2 暴露的第三条逃逸路径:小 panel 单基因升格

RM260424-2 显示漏判路径**不止两条**。当 `Identity_SCLC_P` 这种 6 基因 panel 在样本上的实际矩阵存活率只有 2/6(POU2F3/CHAT/POU2AF2/TRPM5 被 STARsolo `min_cells` 过滤掉)时,UCell 评分 denominator 也按 2 基因计算,**单个基因(AVIL)亮起来就能拿到全 panel 的 z 分**——本案 z = 8.89 实质是 AVIL 阳率 87.5%、log-norm mean 2.40 在 WBC 背景(4.8%, mean 0.12)上的对比。

机制要点:
1. SCLC-P / 乳腺 / NE 这一类小 panel(6-10 基因)对**样本级基因丢失的容错性极差**;EPCAM panel(19 基因)即便丢一半还有 9-10 个硬锚做交叉验证,SCLC-P panel 丢 4 个就只剩 2 个,丢的还偏偏是最特异的核心 TF
2. AUCell / UCell 不区分"panel 覆盖率"和"信号强度";高 z 既可能来自"多基因协同表达"也可能来自"单基因强表达 / 其他基因数据缺失"
3. Pipeline 现在的 `coverage` 字段记录了 2/6 = 0.333,但 R/07 / R/08 的下游门控**未使用 coverage**——z 高就过门,与 coverage 多低无关
4. 在 DLD-chip 外周血场景下,AVIL 在中性粒 / 单核 / 树突状细胞亚群存在低频表达(本案 WBC 背景 4.8%),"一个外周血样本里碰到 87% AVIL+ 的中性粒亚群"在分子上并不罕见

这条路径独立于 §3 的"软上皮通过"(LCN2+CD24 案)和 §3.0 的"CNV-only 升格"(RM260420-2 案),需要在 §5 追加 S7 处理。

### 3.1 LCN2 + CD24 为什么是高风险驱动

| 基因 | 染色体位置 | 上皮表达 | 非上皮场景 |
|---|---|---|---|
| LCN2 (Lipocalin-2 / NGAL) | **chr9q34.11** | 部分胃肠 / 乳腺 / 肺上皮 | **中性粒次级颗粒蛋白核心成员**（同时进入 ArtifactRisk_Myeloid_Granule_Burst），急性应激态肝细胞，激活态髓系 |
| CD24 | **chr6q21** | 上皮 / 神经元 / B 前体 | **中性粒细胞表面表达**，未成熟粒细胞，部分 T 亚群 |

两者都**不是上皮特异**。在外周血 DLD-chip 样本里，它们的"上皮信号"几乎一定来自髓系/中性粒系背景，而不是真实 CTC。

**额外的染色体共定位风险**（RM260420-2 揭示）：LCN2 与 CD24 不仅是非特异上皮 marker，它们**自身所在的染色体区段**（chr9q34、chr6q21）会被自己的高表达推到 Numbat / InferCNV 的 CNV 区里。这把"基因伪上皮表达"和"基因伪 CNV 信号"绑在同一组基因上，制造出 §3.0 的双向闭环：
- 表达异常 → CNV 假阳性 → CNV-verified → 升格 CTC（即便上皮 UCell = 0）
- 表达异常 → Identity_Epithelial 非零 → 弱上皮门通过（如果非零）→ + CNV 双重佐证 → 升格 CTC

因此 LCN2 / CD24 不只是"上皮门的高风险驱动"，更是"上皮门 × CNV 门同时被自己污染的复合风险驱动"。

## 4. 与已知问题的关系

- 与 `chr19_systematic_cnv_false_positive.md` 类似：那个案例是 **Numbat 通道**（chr19p13.3 ELANE/PRTN3/AZU1 簇转录爆发被读成 chr19 amp 的 CNV 假阳性）；本案是 **R/07 lineage 通道**（Epithelial gate 漏判 + CNV-only 升格双路径）。两者在 RM260421-2 上**叠加放大**：Numbat 把 chr4 amp 广播到候选池形成 "影子克隆"，R/07 通过 LCN2+CD24 让这部分低复杂度中性粒进入 CTC 类，最终伪造出 "13 个 CTC + chr4 amp" 的看似一致的故事。
- RM260420-2 把 chr19_systematic 的范围**外推**到 chr9q34（LCN2）和 chr6q21（CD24）：任何在中性粒 / 髓系活化态下高表达且同时坐落于"被 Numbat 调用的 CNV 区"的基因，都会触发同型的循环放大；这意味着 InferCNV 的 "myeloid-burst 黑名单"（`docs/archive/improvement/sunset/remove_immature_neu.txt` 提议）**应该包含 LCN2、CD24**，而不仅是 ELANE / PRTN3 / AZU1 / MPO / S100A8/9 / DEFA*。
- 与 `RM2604142_pan_leuko_unresolved_wbc.md` 的中性粒未成熟态富集观察一致：DLD-chip 上 LCN2 / CAMP / DEFA* 颗粒蛋白程序在未成熟/激活态中性粒里普遍偏高，是反复出现的混淆源。
- 与 `docs/improvement/todo/RM260420_paired_platform_false_ctc.md` 一致：同病人 RM260420-1 (Dapu) 平台同样产生伪 CTC + 群体 CNV 信号，跨平台 4 条染色体方向一致（chr3/4/6/12，全部整臂级 amp/loh），chr2 方向反向。**跨平台 CNV 一致性不能作为真肿瘤旁证**——共享的是"同一病人外周血髓系背景被同一 pooled WBC ref 同向投影"。

## 5. 可能的解决方案

提案按破坏性从低到高排序。**任何 gate 收紧都必须先在 benchmark 六样本上确认不破坏 spike-in 真 CTC 的召回率**。

### 5.1 (S1) 在 Epithelial gate 加 raw UMI 硬门控（推荐先做）

在 `R/06_infercnv_scoring.R` 和 `R/07_run_aucell.R` 调用 `Identity_Epithelial` 通过判定的地方，**追加一道 raw counts 硬门控**：

```r
# pseudo-code, on RNA counts layer
has_epi_hard_anchor <- (counts["EPCAM", ] >= 1) |
                       (counts["KRT8",  ] >= 1) |
                       (counts["KRT18", ] >= 1) |
                       (counts["KRT19", ] >= 1) |
                       (counts["KRT7",  ] >= 1) |
                       (counts["CDH1",  ] >= 1)
# 处理样本级缺失基因：行不存在时视为 FALSE
i_epi <- i_epi & has_epi_hard_anchor
```

理由：

- EPCAM / KRT8 / KRT18 / KRT19 / KRT7 / CDH1 是**最低限度的上皮分子身份证**；要求至少 1 UMI 不影响真实 CTC（任一真 CTC 一般会在这 6 个基因中检出 ≥1 个），但能立即过滤掉本案这种 "只靠 LCN2+CD24" 的伪 CTC
- 全样本零表达这些基因的样本（如本案）会被这一道门 100% 拦截 → 等价于 "在 EPCAM/KRT 谱系信号完全缺失的样本里禁止报 CTC"，符合医学保守原则
- 不影响 Numbat chr4 信号本身（仍可在 Tumor_Unresolved_CNV 类中保留可见）

边界考虑：

- **mCTC**（间质化 CTC）可能丢失部分 KRT 表达。建议 mCTC 走单独 gate：要求 `EPCAM OR KRT_any OR (VIM ≥ 1 AND SNAI* / ZEB* / TWIST* ≥ 1)`。本案中 1 个 mCTC 实际 raw UMI 也是 EPCAM/KRT 全 0、Identity_Stromal_CAF = 0，所以本道门也会拦掉它——这是想要的行为。
- **CTC-Cloaked**（血小板包裹 CTC）不应放宽。本案 1 个 Cloaked-CTC 的 Identity_Platelet = 0，KRT/EPCAM = 0，PanLeuko = Ref_Neutrophil → 确认是同种伪 CTC。

### 5.2 (S2) 把 LCN2 / CD24 从 Epithelial 轴里降权或移除

`configs/run_config.yaml::identity_axes.Epithelial` 当前列了 LCN2 和 CD24。两个选项：

- **移除**：把 LCN2、CD24 从 Identity_Epithelial 列表里删掉。代价：在 LCN2/CD24 仍有辅助价值的真 CTC（部分胃肠/乳腺 CTC）上轻微降召回。
- **降权（更稳妥）**：保留基因但增加白名单门：只有当 EPCAM 或 KRT8/18/19/7 任一 raw UMI ≥ 1 时，LCN2/CD24 才计入 UCell rank 评分。

这条与 S1 重叠，但更深入；建议作为 S1 之后的二期。

### 5.3 (S3) 添加显式 "epi-without-anchor" 审计标签

不删 cell，但在 audit CSV 加一列 `Epi_Anchor_Status`：

| 取值 | 条件 |
|---|---|
| `Hard_Anchor` | EPCAM / KRT8 / 18 / 19 / 7 / CDH1 任一 raw UMI ≥ 1 |
| `Soft_Only` | UCell Identity_Epithelial 通过但所有硬锚点为 0 |
| `Below_Threshold` | UCell Identity_Epithelial 未通过 |

R/07 把 `Soft_Only` 的细胞强制改为 `Tumor-like Unresolved (Soft-Epi-Anchor-Only)` 而不是 CTC。审计层完全保留可见，方便回溯。

### 5.4 (S4) 样本级 "epithelial-detectability" 哨兵

进入 R/07 的 CTC gate 之前，先在样本级算一个指标：

```text
sample_epi_detectability =
  (n_cells with EPCAM ≥ 1) + (n_cells with KRT8/18/19 ≥ 1)  / total_cells
```

当 detectability 低于阈值（例如 < 0.5%，本样本是 ~0.4%），整体禁用 CTC 终末标签（全部降级到 Tumor-like Unresolved），并在报告里写明 "样本上皮 detectability 不足以支持 CTC 调用"。

### 5.5 (S5) Numbat 候选池 nCount 下限

与本 bug 互补：在 R/06 进入 Numbat 之前，对候选细胞加最低 nCount / nFeature 阈值（如 nCount ≥ 800 或 nFeature ≥ 500），把低复杂度细胞排除在 chr4-amp "广播池" 之外。这道门在已知 chr19 系统性假阳性问题之外也有独立价值。

### 5.6 (S6) CNV-verified 不能单独成为 CTC 终末标签【新增，针对 RM260420-2 第二条路径】

RM260420-2 案例显示：即便 S1 落地，仍有 50%（3/6）的伪 CTC 走的是 **CNV-only 路径** —— Identity_Epithelial UCell = 0 + `CNV_Verify_Status = Verified_Tumor` 直接获颁 CTC 标签。

对应修复（在 R/07 / R/06 合并逻辑里）：

```r
# pseudo-code
# 当 cell 没有任何上皮硬锚点（EPCAM / KRT8/18/19/7 / CDH1 / MUC1 全 0）时，
# 无论 CNV_Verify_Status 多强，都不能升格到 CTC / mCTC / CTC-Cloaked / LP-CTC
is_pure_cnv_no_epi <- (CNV_Verify_Status == "Verified_Tumor") &
                      !has_epi_hard_anchor
Final_Subtype <- dplyr::case_when(
  is_pure_cnv_no_epi ~ "Tumor-like Unresolved (CNV+, No-Epi-Anchor)",
  # ... 其他原有规则
)
```

理由：

- CNV 假阳性（"shadow clone"）已经被 `chr19_systematic_cnv_false_positive.md` / RM260420-1/2 / RM260421-2 反复证实，**CNV verification 单独不足以支持 "CTC" 这一医学定义明确的终末标签**
- 改成新增 "Tumor-like Unresolved (CNV+, No-Epi-Anchor)" 类别仍保留 cell 可见性，但**禁止它进入临床报告"CTC 计数"**
- 与 S3 互补：S3 处理"软上皮通过但无硬锚点"；S6 处理"上皮完全 0 + CNV 单独升格"——这是两条独立逃逸路径

边界考虑：

- 真正的间质化 CTC（mCTC）可能 EPCAM / KRT 全失，但应保留 VIM ≥ 1 + SNAI/ZEB/TWIST ≥ 1 的 EMT 硬锚点；不要把 mCTC gate 和本 S6 绑死
- 罕见癌种（如肝细胞癌、未分化癌）可能用 AFP / HEP-PAR / S100 等替代锚点；建议在 config 里把"hard_anchor_gene_sets"做成可配置 + 按 cancer_type 路由

### 5.7 (S7) AUCell panel 覆盖率 gate【新增,针对 RM260424-2 第三条路径】

RM260424-2 案例显示:当一个 identity panel 在样本上的实际可评估基因比例(coverage)低于阈值时,任何 z 分都不应作为身份判定依据,因为 z 实质是单基因或极少数基因的差异放大。

对应修复(在 R/07 / R/08 调用 `safe_extract("Identity_*")` 的地方):

```r
# pseudo-code
# 每个 identity_axes 通过 z 时同时检查 panel coverage
.gm_with_coverage <- function(panel_name, min_coverage = 0.5, min_detected_genes = 3) {
  z   <- safe_extract(panel_name)
  cov <- safe_extract_coverage(panel_name)   # 来源 diagnostic_scores$coverage 同字段
  panel_len <- length(config$identity_axes[[sub("Identity_", "", panel_name)]])
  n_detected <- cov * panel_len
  
  # coverage 不足时,z 强制清零 / 标记为不可用,不参与 i_epi / i_sclc_p / etc.
  invalid <- (cov < min_coverage) | (n_detected < min_detected_genes)
  z[invalid] <- 0
  attr(z, "coverage_failed") <- invalid
  z
}
```

阈值建议(可在 yaml 调):

| panel 大小 | min_coverage | min_detected_genes | 含义 |
|---|---|---|---|
| ≥ 15 基因(Epithelial 19、Myeloid 24) | 0.50 | 5 | 中型 panel,半数可用 + 至少 5 个 hits |
| 8-14 基因(SCLC_A 10、Neutrophil 8) | 0.50 | 3 | |
| ≤ 7 基因(Identity_SCLC_P 6、Neuroendocrine 5、Plasma_Cell 5) | **0.66** | **3** | **小 panel 严格门**:必须至少 4/6、3/5、4/7 才算可用 |

理由:

- 小 panel 在样本级基因丢失下"以噪音放大单基因信号"是结构性问题,与 S1 的"上皮硬锚点"互补:S1 处理 Epithelial 这种大 panel 的辅助基因驱动(LCN2+CD24);S7 处理小 panel 整体覆盖率不足(SCLC_P 只剩 2/6)
- RM260424-2 在 S7 阈值下,Identity_SCLC_P 因 coverage 0.333 < 0.50 + n_detected 1 < 3,**z 强制清零**,16 个 CTC 全部失去唯一升格依据 → 归入 Tumor-like Unresolved
- 配 audit 字段 `Panel_Coverage_Audit`,值为 `Sufficient / Below_Coverage / Single_Gene_Driven`,后两者细胞禁止进 CTC 终末类别
- 不影响多基因协同表达的真实信号(coverage 高 + n_detected 足时 z 照常生效)

边界考虑:

- 现有 R/07 / R/08 已经在 `diagnostic_scores` CSV 输出 `coverage` 列,数据流已经存在,只是下游 gate 没读 → 实施成本低
- 需要把 `safe_extract_coverage` 接到 R/07 per-cell 层(目前 coverage 只在 pseudobulk 层有,per-cell UCell rank 计算时也有等价信息可暴露)
- 配 §5.6 (S6) 一起施工:S7 解决"identity panel 单基因升格",S6 解决"identity panel = 0 但 CNV 单独升格";两者覆盖 RM260424-2 / RM260420-2 / RM260421-2 三案的完整逃逸面

## 6. Benchmark 与验证清单

提案合并前必须确认：

- [ ] benchmark 六样本：spike-in (HeLa / A549) 阳性样本的真 CTC 召回率不下降
- [ ] benchmark 六样本：纯健康 WBC 对照样本的 CTC 计数仍为 0
- [ ] benchmark 六样本：CRC / SCLC 患者样本的 CTC 计数变化与 `configs/benchmark_panel.yaml::benchmark_expectations` 一致；若超出，需在 PR 中同时更新 expectations 区间并标注 "因 epi hard anchor 引入"
- [ ] 同步更新 `docs/rare_cell_strategy_v15.md`（rare-cell gate 部分）
- [ ] 在 `R/06_infercnv_scoring.R` / `R/07_run_aucell.R` 实施处加注释指向本 doc

## 7. 重要负面发现归档

无论提案是否合并，以下事实需要进入 strategy 记录：

### 7.1 RM260421-2（疑似 SCLC 患者）

1. **RM260421-2 在分子证据上没有可确认的 CTC**。原 R/07 输出的 13 个 CTC / mCTC / CTC-Cloaked 都是 EPCAM/KRT/CDH1/MUC1 全零的低复杂度中性粒细胞；与同样本的 198 个 Lineage/QC-Limited 同源。
2. Numbat 报告的 chr4 broad amp（LLR 148，470 SNPs）在**群体层是真实 allele 信号**，但**单细胞层缺乏任何可对应的肿瘤承载者**——最一致的解释是样本整体存在 chr4 系统性等位/表达偏移（参照失配 + DLD-chip 激活态中性粒的染色体偏置），被 Numbat 投影到候选池形成 "chr4 影子克隆"。
3. 该样本临床上下文（病人姊妹样本 SCLC）也**不支持** chr4 broad gain：SCLC 主导 CNV 为 3p / 5q / 13q / 17p del，chr4 gain 不典型。
4. 因此本样本的临床报告应措辞为 **"未发现可确认 CTC；Numbat chr4 broad gain 群体信号存在但无单细胞肿瘤承载者，最可能为参照失配 / ambient 来源"**，不计入肿瘤负荷。

### 7.2 RM260420-1 / RM260420-2（乳腺癌患者，跨平台配对）

5. **RM260420-2 在分子证据上没有可确认的 CTC**。R/07 输出的 6 个 CTC 中，3 个的 Identity_Epithelial UCell = 0（panel 19 基因全 0），3 个仅靠 LCN2 (28 UMI) + CD24 (14 UMI) + TACSTD2 (1 UMI) 合计 42 UMI 的非特异辅助基因撑起弱上皮分数。EPCAM / KRT8 / KRT18 / KRT7 / CDH1 / MUC1 在 6 个细胞里全 0 UMI；乳腺癌特异 marker（ESR1 / PGR / ERBB2 / FOXA1 / GATA3 / AR）零检出。
6. **RM260420-1 (Dapu 平台同病人) 在分子证据上同样没有可确认的 CTC**。R/07 输出 1 CTC + 1 mCTC + 187 Tumor-like Unresolved 中，上皮硬锚点通过率 1/193 = 0.5%（唯一 1 个 MUC1 = 1 UMI），PanLeuko 主导 Ref_Monocyte（81/187）。
7. **跨平台 Numbat 一致性不能作为真肿瘤证据**：4 条染色体方向一致（chr3 / 4 / 6 / 12，全部 ≥ 170 Mb 整臂级 amp / loh），chr2 一个 loh 一个 amp 直接方向反向。一致的来源是"同一病人外周血髓系背景被同一 pooled WBC reference 同向投影"，不是同一肿瘤基因组遗传。
8. **RM260420-2 暴露了第二条逃逸路径：CNV-only 升格**——3/6 CTC 在上皮 UCell = 0 的情况下，仅靠 `CNV_Verify_Status = Verified_Tumor`（来源 R06_CNV_bundle）就被直接标记为 CTC。这条路径独立于 §3 的上皮 gate 漏判，对应 §5.6 新增 S6。
9. **LCN2 (chr9q34) + CD24 (chr6q21) 与 Numbat 调用的 chr9 loh / chr6 amp 区域直接共定位**，验证了"基因簇转录爆发 → 假 CNV → CNV-verified → 升格"的循环放大可以发生在 chr19p13.3 / chr1q21 / chr8p23 之外的任意染色体区域，只要驱动基因同时是 `Identity_Epithelial` panel 成员。
10. 两个样本（PT_RM260420 病人）的临床报告应改为 **"未检出可确认 CTC；Numbat 群体 CNV 信号最一致解释为 pooled WBC reference 与样本髓系亚群表达分布失配（shadow clone），不计入肿瘤负荷"**。完整跨平台档案：`docs/improvement/todo/RM260420_paired_platform_false_ctc.md`。

### 7.3 RM260424-2(SCLC 患者)

11. **RM260424-2 在分子证据上没有可确认的 CTC**。R/07 输出的 16 个 CTC + 1 个 CTC-Cloaked + 1 个 CHC + 1 个 TIC(共 19 个肿瘤家族标签)实质是 AVIL+ 中性粒细胞亚群:每个细胞 100% 阳 MNDA + CSF3R,94% 阳 S100A8/9,81% 阳 PTPRC(CD45),75% 阳 CXCR2 与 FCGR3B(成熟中性粒);经典上皮硬锚点(EPCAM / KRT8 / 18 / 19 / 7 / CDH1 / MUC1)在 16 个细胞**全部 0 UMI**;SCLC 神经内分泌核心 TF(POU2F3 / ASCL1 / NEUROD1 / INSM1 / CHGA)**在全样本矩阵里都不存在**(被 STARsolo `min_cells` 过滤)。
12. **Identity_SCLC_P z=8.89 是单基因 AVIL 升格的产物**——panel 6 基因里矩阵只存活 AVIL + DCLK1,其中 DCLK1 在 16 个 CTC 中 0% 表达,信号完全由 AVIL(87.5% 阳率)撑起。这是与 RM260421-2 / RM260420-2 不同的第三条逃逸路径:**小 panel 整体可用基因不足时,单基因强表达就能在 wbc_centered_z 上拿到极高分**。
13. **16 个 CTC 与同样本 370 个 Immune-Imprinted CNV+ 假阳性细胞在所有维度(CNV_Z, Numbat 克隆分布, 中性粒 marker, 上皮硬锚点)统计无差异**,唯一让 R/07 把它们分开的就是 AVIL。Pipeline 已经把 96.5% 的同类细胞(clone 5 共 285 个,275 个归入 Immune-Imprinted / Lineage-QC-Limited / Leukocyte-Lineage)正确拦截,但 14 个 AVIL+ 漏过到 CTC 类。
14. **SCLC 染色体经典事件全部缺失**:pooled WBC ref 平滑信号上 chr3 = +0.016(应是 3p loss)、chr13 = -0.010(噪声级,RB1 杂合缺失应远强)、chr17 = -0.005(平,无 TP53 loss)、chr5 = +0.005(弱,无 5p gain)、chr8 = +0.006(弱,无 8q MYC gain)。Numbat 在 clone 5 上调用的"几乎全染色体 amp、无 del"模式是 `chr19_systematic_cnv_false_positive.md` 描述的中性粒 RNA 簇爆发外推,**不是 WGD**(WGD 必伴局部 loss)。
15. **Pipeline 自带的 `ArtifactRisk_Myeloid_Granule_Burst` z=6.37 已经在 Classic_CTC pseudobulk 上是显著正**(对照 Immature_Neu_CNV_Suspect 同维度 z=16.91),pipeline 内部已经标记了"这群细胞有相当成分的中性粒颗粒程序",只是没有自动降级 → §5.7 (S7) 的 panel coverage gate + §5.1 (S1) 的上皮硬锚点应该共同把这条路径关掉。
16. **报告头独立 bug**:`reports/report_Patient_Unknown_PT_RM260424_*.pdf` 显示 R/08 临床报告生成阶段 patient_id / disease_type 元数据没正确从 sample yaml 透传(yaml 写明 `target_tumor_type: small_cell_lung_cancer`,但报告 header 是 `Patient_Unknown`)。不影响 CTC 判定(中性粒标志 + 缺乏上皮/NE/SCLC 染色体事件无论走哪种 disease-targeted gate 都不应升格),但需要在 R/08 单独修。
17. RM260424-2 临床报告应改为 **"未检出可确认 SCLC CTC;Identity_SCLC_P z=8.89 实为单基因 AVIL 驱动,经典 SCLC 神经内分泌 TF(POU2F3/ASCL1/NEUROD1/INSM1/CHGA)在样本中全失,所有 16 个候选细胞同时表达中性粒细胞核心标志(MNDA/CSF3R/S100A8/9),最一致解释为 AVIL+ 中性粒亚群被小 panel 单基因升格 + Numbat 群体 CNV 假阳性叠加导致的伪 CTC"**,不计入肿瘤负荷。
18. **同批 0509_oss_extra 的其他 4 个样本(RM260417-1 / RM260421-1 / RM260423-1 / RM260423-2)应该用相同方法复核**:如果它们的 CTC 也是 AVIL 单基因驱动,问题是系统性的,§5.7 (S7) 必须实施;如果它们有 POU2F3 或 EPCAM/KRT 共表达,RM260424-2 就是 sample-specific 的细胞群组成问题。这一步是 v14b benchmark 的硬前置条件。
