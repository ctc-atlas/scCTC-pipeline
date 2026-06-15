# 健康人样本 CTC 误报探索 — 2026-05-17

**结论**: 经过 4 个方向的实证验证, 41 个 HD CTC FP 在当前 cell-level / clone-level 特征空间内**无法进一步缩减**而不损害真实癌细胞检测灵敏度。建议接受残留, 转向 informational flag 路线。

完整方法、数据、失败原因、未来思路全部记录于此。

---

## §1. 问题陈述

用户提出: "现在 68 个样本里面, 健康人的样本还有多少疑似癌细胞? 我想类似 B.3/B.5/B.6 那样找出共同的规律来。"

### 背景

68-sample cohort (`configs/run_config_all_samples_20260505.yaml`) 包含:
- 17 CTC 病人样本 (NSCLC / HCC / etc.)
- 25 RM 长程病人样本 (longitudinal NSCLC)
- 26 WBC 样本 — 进一步分为:
  - **15 纯 HD** (Healthy Donor, 无 cell line spike)
  - **11 HD + cell line spike-in** (阳性对照: HeLa / A549 / MDA-MB-231 / SK-BR-3 / SW620)

在已上线的 B.3 (IFN veto, `08a2f26`) + B.5 (Inflammasome veto, `a7622ac`) + B.6 (PanLeuko Ref-Confirmed veto, `261c455`+`42332b3`) 之后, 纯 HD 15 样本残留:

| Bucket | Count |
|---|---:|
| CTC variants (严格 CTC family: CTC/mCTC/CTM/CHC/TIC/CAML/Cloaked) | **41** |
| Tumor-like Unresolved (CNV+) pure | 213 |
| Tumor-like Unresolved (CNV+, Immune-Imprinted) residual | 227 |
| Tumor-like Unresolved (CNV+, Leukocyte-Lineage) | 451 |
| Tumor-like Unresolved (CNV+, Lineage/QC-Limited) | 244 |
| **总疑似癌细胞** | **1176** |

41 个 CTC variants 是临床优先关注的真正 FP (其他 1135 个已经被合理标为 "ambiguous tumor-like")。

## §2. Phase 1: 跨 1176 cells 共同特征扫描

### 2.1 跨 5 个 bucket 共同模式

| 特征 | 占比 (1176) | 临床含义 |
|---|---:|---|
| Identity_Myeloid > 0.20 + Identity_Epithelial < 0.05 | 71% | 髓系激活无上皮信号 |
| chr19 家族 Numbat 克隆 (`19:`, `11:bamp,19:bamp`, `8:bamp,9:amp,19:bamp`...) | 56% | 染色体表达伪信号 |
| PanLeuko_Class ∈ Ref_* | 54% | R/03 已确认白细胞 |
| Identity_Epithelial < 0.05 AND Identity_Stromal < 0.05 | 97% | 无实体瘤谱系信号 |
| 多染色体 HD artifact signatures (`11+19`, `16+19+22`, `1+11+17`, `8+9+19`) | 36% | 协同表达驱动多染色体伪 CNV |

### 2.2 染色体级 HD-artifact signature 频率

跨 15 纯 HD 样本所有 Numbat 非中性 segments (n=24 segments 跨 15 sids):

| Chromosome | Occurrences | State |
|---|---:|---|
| **chr19** | 7 | 5 bamp + 1 amp + 1 loh |
| chr11 | 3 | 1 amp + 1 bamp + 1 bdel |
| chr9 | 2 | amp x2 |
| chr16 | 2 | amp x2 |
| chr22 | 2 | amp + bamp |
| chr1, 2, 3, 4, 8, 10, 17, 21 | 1 each | 各种 |

→ chr19 是 HD 主导 artifact 染色体 (29% of all non-neu segments)。

### 2.3 反复出现的多染色体 HD artifact signatures (跨样本聚类)

| Signature | Cells |
|---|---:|
| `11:bamp, 19:bamp` | 272 |
| `16:amp, 19:amp, 22:amp` | 130 |
| `1:amp, 11:amp, 17:amp` | 54 |
| `8:bamp, 9:amp, 19:bamp` | 44 |
| `19:bamp` (single segment) | 306 |

这些 signature 在 ≥2 个独立 HD 样本反复出现, 暗示**协同表达激活** (例如系统性炎症 + 髓系分化) 在多个染色体同时产生表达 bump, 被 Numbat 误读为多段 CNV。

## §3. Advisor 重构: 41 个 CTC FP 是**三个独立 bug**, 不是一个共同模式

用户最初希望找一个"B.7" rule。Advisor 重新分析后指出 41 个 FP 分解为三个机制截然不同的 cluster:

### Cluster A (16 cells, ~39%): PanLeuko Ref_* 上游漏检

- `PanLeuko_Class ∈ Ref_*` 但仍进入 CTC bucket
- 8 Ref_Monocyte + 6 Ref_T_Cell + 1 Ref_B_Cell + 1 Ref_NK_Cell
- 上游 `any_leuko` 只用 UCell strict-aMAD, 没看 R/03 PanLeuko_Class 全转录组证据
- 根因: `any_leuko` 定义缺少 PanLeuko 信号

### Cluster B (14 cells, ~34%): 单样本 strict-aMAD 阈值无下限保护 (WBC-20251203-1)

- 全 14 cells 都在 WBC-20251203-1, all leiden=0, Identity_Epithelial 0.08–0.19
- 该样本的 Identity_Epithelial strict-aMAD 阈值刚好 ~0.08 (异常低)
- 任何 CNV+ 细胞只要 Identity_Epithelial > 0.08 就过了 CTC 门
- 根因: `dyn_thr_epi` 没有 `min_floor` 下限 (内皮金标已有 `min_floor=0.10`、基质 burden 已有 `min_floor=0.50` 的成熟 pattern)

### Cluster C (~11 cells, ~27%): mCTC + 髓系重的 CTC, PanLeuko=Observation

- 8 mCTC + 3 myeloid-heavy CTC, PanLeuko=Observation
- 特征 (Identity_Myeloid > 0.20 + Identity_Epithelial < 0.05) **正好是 LP-CTC 的画像** — 在病人样本上无法用 cell-level 规则区分

## §4. 四个 fix 实证全部失败

### 4.1 Fix 1: any_leuko ∪ PanLeuko Ref (targeting Cluster A)

**实施**: `any_leuko <- i_mye | i_lym | i_neu | i_plasma | ref_panleuko` 其中 `ref_panleuko = PanLeuko_Class %in% c("Ref_T_Cell","Ref_NK_Cell","Ref_B_Cell","Ref_Monocyte","Ref_Neutrophil")`

**68-sample cohort 实测**:
- HD CTC FP 减少: 41 → 28 (−13)
- **真癌细胞损失: −1033 cells across 38 samples**
- 最严重: RM260325-2 −178, RM260402-3 −115, RM260402-2 −106, CTC-20260101-1 −70
- WBC-20251215-H1-2 (MDA-MB-231 spike-in) LP-CTC: 27 → 0 (全军覆没)

**失败根因**: cytokine 通路 / EMT / 谱系可塑性的**真癌细胞 PanLeuko 常被误标 Ref_***。Cell line spike-ins (HeLa / A549 / MDA-MB-231 / SK-BR-3) + 真 LP-CTC 患者 CTC 都在受灾区。PanLeuko_Class = Ref_* 不是"是白细胞"的可靠指标, 它是"与某个白细胞参考的转录共享度高"。

**已回退 (commit `20016b9`), 源码加 cautionary 注释 (R/08 line ~1121-1130)。**

### 4.2 Fix 2: dyn_thr_epi min_floor=0.10 (targeting Cluster B)

**实施**: `dyn_thr_epi <- get_dynamic_threshold(v$epi, anchor_mask, n_mads = strict, min_floor = 0.10)`

**68-sample cohort 实测**:
- HD CTC FP 减少: 41 → ~30 (−11, 主要 WBC-20251203-1 cluster 0)
- **真癌细胞损失: −1040 cells** (比 Fix 1 还狠)
- 最严重: WBC-20250724-1 (HeLa spike) −294, RM260325-2 −237, RM260402-2 −150, RM260402-4 −125

**失败根因**:
- HeLa (鳞癌, 低 keratin), MDA-MB-231 (TNBC, mesenchymal-leaning), SK-BR-3 (HER2+) 这些 cell line 的 Identity_Epithelial 自然 < 0.10
- 真 patient CTC (e.g., NSCLC 患者) 也常 epi 信号弱 — 这些都是真癌细胞
- 真 CTC 的 Identity_Epithelial 并不"远 >> 0.10", 实际从 0.05 到 0.30 都有
- min_floor=0.10 直接屏蔽这些 cells, 同时影响所有用到 `dyn_thr_epi` 的下游门 (i_epi, tumor_identity_break, mCTC ceiling, etc.)

**已回退 (commit `20016b9`), 源码加 cautionary 注释 (R/08 line ~904-910)。**

### 4.3 Fix 3: B.7 clone-level frac_panleuko_ref ≥ 0.50

**思路**: 对每个 Numbat 克隆计算 `frac_ref = Ref_*/total_clone_cells`, 高 frac_ref clone 视为"伪 tumor clone", 降级该 clone 内所有 CTC labels。

**102 clones 跨 68 samples 实测分布**:
- HD_Pure: median frac_ref **0.82** (15/16 clones >= 0.50)
- HD_Spike: median 0.00 (但 13/49 >= 0.50)
- Patient_CTC: median 0.35 (6/13 >= 0.50)
- **Patient_RM**: median **0.97** (18/24 >= 0.50)

**失败根因**: Patient_RM 真 tumor clones 的 frac_ref 接近 1.0 — 炎症环境下真癌细胞和单核 PanLeuko 同源识别问题。规则会损失 ≥134 Patient_RM 真 CTC + 6 HD_Spike (HeLa) 真癌细胞。

### 4.4 Fix 4: B.7 clone-level frac_ctc < 0.05

**思路**: frac_ctc 低 → 克隆里大多数 cells 不是 CTC → 整个克隆是 artifact。

**Threshold sweep 实测** (`frac_ctc < 0.05 AND n_clone >= 20`):
- HD_Pure: 13 clones, 27 CTC FP (good)
- HD_Spike: 9 clones, **6 真癌细胞 lost** (MDA-MB-231 spike 没全部表达 tumor markers)
- Patient_CTC: 9 clones, **16 真 CTC lost**
- Patient_RM: 15 clones, **25 真 CTC lost**

总损失: 47 patient/spike 真癌细胞 vs HD 27 FP 捕获 — 净 nat negative。

### 4.5 Fix 5: 禁用 Expression_Only_high → CTC (targeting Cluster B WBC-20251203-1)

**思路**: WBC-20251203-1 是 68 samples 里唯一**总 BAF-supported CNV = 0** 的 HD 样本。设 `allow_expr_concordant = FALSE` 屏蔽 InferCNV 单证据 CTC 通道。

**全样本扫描发现 ≥27 个 BAF=0 样本**, 包括:
- CTC_20260103_1_xingeyuan (breast cancer, 0 BAF, 14 真 CTC variants)
- RM260414-2 (lung cancer, 0 BAF, 33 真 CTC variants)
- CTC-20250109-1 / -20250210-1 / -20251220-1 等多个真患者

**失败根因**: Numbat phasing 失败 ≠ 没有真癌细胞。这些样本里 InferCNV-only CTC 信号常是真实的 (Numbat 没 phase 不代表无 CNV, 只代表无 BAF 数据)。盲目禁用会损失 ≥45 真癌细胞。

## §5. 核心物理障碍 — 为什么没有简单 fix

**HD CTC FP 与真实癌细胞特征高度共享**:

| 特征 | HD CTC FP (41) | 真癌细胞 (HeLa/MDA/真 CTC) |
|---|---|---|
| Identity_Epithelial | 0-0.19 | 0-0.30 (mesenchymal-leaning) |
| Identity_Myeloid | 0.20-0.50 | 可能 > 0.20 (LP-CTC) |
| PanLeuko_Class = Ref_* | 16/41 | 真癌细胞 cytokine 通路常被误标 |
| Numbat 多染色体克隆 | 36% (HD artifact signatures) | 真 tumor clones |
| Numbat BAF support | 部分 0 BAF | 部分 0 BAF (Numbat 失败) |
| CNV_Z_Score >= 4.0 | 46% | 普遍 (强 InferCNV 信号) |
| Hallmark_glycolysis 高 | 0.33 median | 类似 (代谢激活) |

**没有任何单一 cell-level 或 clone-level 特征能干净二分 41 个 FP 与真癌细胞**。每个紧化规则要么:
(a) 覆盖太窄 (只抓少数 FP), 或
(b) 误伤更多真癌细胞

## §6. 接受 41 个 HD CTC FP 作为残留 (推荐)

**Cost-benefit**:
- 41 FP / 40,000+ HD cells = 0.1% FP rate
- 任何进一步紧化规则的代价 (5-15% 真癌细胞损失) 远大于收益
- 已有兜底:
  - Page 2-4 Hallmark profiling 显示 HD FP 的 hallmark profile 与真 CTC 显著不同
  - Audit jsonl 字段 `expression_cnv_high_n` 已标记 InferCNV-only 高表达细胞数 (clinical 可参考)
  - 41 FP 跨 11 个 HD 样本分散, 单样本最多 9 个 (WBC-20251203-1), 临床读者可识别"小数量 + 无 BAF 支持"模式

## §7. 唯一推荐的"informational flag"路线 (未实施, 待定)

**CTC_Without_BAF_Support_Warning** (sample-level, audit only, **不动 classification**):

触发: sample 满足 (a) Confident+Supported+BAF_Only = 0 AND (b) >0 CTC-family labels

实施位置:
- R/08 audit jsonl 新增 bool 字段 `ctc_without_baf_support_flag`
- R/09 Immune_State_Summary 新增列 + Page 1 banner 提示

临床读法: "此样本所有 CTC 仅 InferCNV 表达证据支持, Numbat 无 BAF 独立验证, 建议复核 / 与临床指征结合判读"

风险: 零 — 不改 classification, 仅添加 metadata 字段供临床/审计使用。

## §8. 失败教训 — 给未来开发者的警告

### 8.1 不要尝试

- **`any_leuko` 加 PanLeuko_Class = Ref_***: 已实证 −1033 真癌细胞损失。源码 line ~1121-1130 有 cautionary 注释。
- **`dyn_thr_epi` min_floor >= 0.08**: 已实证 −1040 真癌细胞损失。源码 line ~904-910 有 cautionary 注释。
- **Clone-level frac_ref 或 frac_ctc 阈值**: Patient_RM 真 tumor clones 与 HD artifact clones 在 frac_ref 维度高度重叠 (median 0.97 vs 0.82)。
- **全局禁用 `allow_expr_concordant`**: 损失 BAF-failed 真患者 CTC (xingeyuan + RM260414-2 等)。

### 8.2 可以重新评估的方向

如果未来出现新数据或方法, 这些方向值得**重新调研** (非简单实施):

- **BAF + Expression 双方法 cross-validation 在 cell level**: 当前 CNV_Evidence_Class 是 sample-aggregated, cell-level 双方法一致性可能给出更强信号
- **Numbat clone 的 LLR 阈值 + segment count 联合判定**: 单段高 LLR 是表达 artifact 标志
- **机器学习分类器**: 训练 HD FP vs spike-in 真癌细胞二分类, 但需要够大的训练集 (当前 41 vs 几千个 spike-in 不平衡严重)
- **跨样本协同 CNV signature 库**: 如果某染色体组合在 N+ HD 样本反复出现 (e.g., `11+19` 在 272 cells), 把它登记为"已知 HD-artifact signature"。这是真正的 dictionary-based 后处理路线, 需要持续积累

### 8.3 接受 trade-off 的设计原则

液体活检 pipeline 的**核心 trade-off**: **HD specificity vs Patient sensitivity**。每个紧化规则都在这条线上滑动:
- 当前选择: 偏 Patient sensitivity (接受 0.1% HD FP rate)
- 替代选择: 偏 HD specificity (会损失 5-15% Patient CTC 灵敏度)

液体活检的临床场景里, 患者 CTC 漏检比 HD 误报严重得多 (漏诊 vs 错评)。所以保持当前 trade-off 是合理的。

## §9. 改动记录

- `261c455` feat: Option B.6 — Pan-Leuko Ref-Confirmed Numbat artifact veto (作用于 Immune-Imprinted bucket, 安全)
- `7716938` fix: page 1 layout — keep endo box on-page after B.6 row added
- `42332b3` feat: Option B.6 — add LP-CTC double-evidence exemption (避免 multi-seg + CNV_Z>=4 真 LP-CTC 候选被 B.6 误伤)
- `20016b9` docs: document failed Fix 1+2 attempts (any_leuko + PanLeuko Ref; epi min_floor=0.10)

## §10. 相关文档

- [Option B.6 设计文档](./option_b6_panleuko_ref_confirmed_design.md)
- [Pan-Leuko v5 已知坑](../../../improvement/todo/pan_leuko_v5_known_caveats.md) — §6.6 (B.3 IFN), §6.8 (Option C Hyper_Inflammation), §6.9 (B.5 Inflammasome), §6.10 (B.6 PanLeuko Ref-Confirmed), §I (B.7 backlog clone-level expression artifact)
