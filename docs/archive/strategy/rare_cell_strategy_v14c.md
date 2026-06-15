# DLD V14c: 稀有细胞分层识别策略（分层 CNV 证据 + 细胞级恶性证据栈审计层 + SCLC QC rescue 扩展）

> **本文地位**：V14c 是在 V14b 完成态基础上的增量策略说明。V14a 和 V14b 的全部内容保持不变；V14c 首先新增一个**纯审计层**——细胞级恶性证据栈（Phase 1）。2026-05-09 追加 SCLC QC rescue 扩展，用于降低 Phase 0 对易碎 SCLC CTC 的假阴性风险。
>
> - 读 `docs/rare_cell_strategy_v14a.md` 了解 LP-CTC 修复、SCLC-P 身份轴。
> - 读 `docs/rare_cell_strategy_v14b.md` 了解分层 CNV 证据模型（InferCNV + SCEVAN + Numbat）。
> - 本文 `§1` 描述 SCLC QC rescue 扩展，`§3` 描述 V14c 新增的细胞级恶性证据栈。
> - 来源改进提案已归档至：`docs/archive/improvement/cell_level_malignancy_evidence_stacking.md`。
> - 本文是 V14c Phase 1 的当前策略合同。`v14c_round1`
>   benchmark 已完成首轮观测；Phase 1 分数阈值保持不变，benchmark
>   监控边界以 `configs/benchmark_panel.yaml` 中的 warn bounds 为准。
>
> **V14c 核心变更摘要**：
>
> | 变更 | 性质 | 文件 |
> |---|---|---|
> | Phase 1 细胞级恶性证据栈（4 子分 + 综合分 + tier 标签） | 纯审计，不改 Final_Subtype | `R/08_clinical_report.R` |
> | 7 个新 audit 字段进入 classification_complete | Benchmark 监控 | `R/08_clinical_report.R` |
> | 7 个新 _TRACKED_FIELDS | Benchmark 摘要 | `scripts/benchmark_summarize.py` |
> | V14c 首轮 benchmark warn bounds | 阴性/阳性监控 | `configs/benchmark_panel.yaml` |
> | SCLC QC rescue panel 扩展 | Phase 0 保留高 MT 易碎 SCLC-like 细胞，不改身份门控 | `configs/run_config*.yaml` |
> | SCLC QC-delay rescue cap 放宽 | rescue 通道允许 `MT<=35%`、`nFeature>=150`，标准 QC 不变 | `configs/run_config*.yaml` |
> | **Option B.3 IFN-driven CNV artifact veto** (2026-05-16) | **改 Final_Subtype**: 把 `Tumor-like Unresolved (CNV+, Immune-Imprinted)` 中匹配 IFN 指纹的细胞重分类为 `Inflammatory Monocyte / IFN+ (Non-CTC)`，从 CTC/unresolved_tumor 排除 | `R/08_clinical_report.R::compute_ifn_artifact_mask` |
> | InferCNV noisy-gene mask + Expression-only 隔离 (2026-05-18) | **改 CNV 证据层消费**: `RP[SL]`/`MT-` 加入 CNV 输入 mask；`Expression_Only_CNV` 保留为可见审计/未定池证据，但默认不进入 classic strong CNV 标签 | `R/cnv_gene_mask.R`, `R/05_run_infercnv.R`, `R/06_infercnv_scoring.R`, `R/08_clinical_report.R`, `R/10_build_pooled_wbc_ref.R` |

**Option B.3 IFN 伪 CNV veto** (新增 Final_Subtype 子型，详见 [docs/improvement/todo/pan_leuko_v5_known_caveats.md §6.6](../../improvement/todo/pan_leuko_v5_known_caveats.md))：

- **机制**: Type-I IFN 激活 100+ ISG 表达 → 某些 ISG 在染色体上 cluster (chr19q13 IFI16/IFI30, chr1q21 S100A, chr12q24 OAS) → Numbat 表达路径误读为 amp/bamp；BAF 路径无法救援 (bamp 真假 MAF 均 ≈ 0.5)。
- **四条件 narrow veto**: (1) cell ∈ Immune-Imprinted CNV+ (2) cell IFN UCell > sample-adaptive 阈值 (median+1.5*MAD, floor 0.05) (3) cell 所在 Numbat clone consensus segs 全是 amp/bamp 无 LOH/del (4) cell looks monocytic (Identity_Myeloid > 0.20 且 > Identity_Neutrophil)。
- **保护真 CTC**: 只在 `is_unresolved_immune_imprinted` 内 veto；R/08 显式 lineage 门 (is_ctc, is_mctc, is_lp_ctc, is_chc, is_caml...) 已捕获的细胞不受影响。EMT-CTC / LP-CTC / CTC-Cloaked 通常不有 cell-level IFN response → 条件 (2) 保护。
- **新字段**: `ifn_imprinted_artifact_total` 进 classification_complete audit。Final_Subtype 子型 `Inflammatory Monocyte / IFN+ (Non-CTC)` 在 Verified_Rare_Cells_R.csv 出现。

---

## 0. V14c 总体原则（在 V14b 原则之上）

V14c 完全继承 V14a/V14b 的五条底线。新增第六条：

**6. 连续分数是观测工具，不是分类依据。** Phase 1 的 `Cell_Level_Malignancy_Score` 和 `Malignancy_Evidence_Tier` 是对已有分类结果的事后注解和可疑候选的排序工具，不能单独驱动任何 `Final_Subtype` 的改变。Phase 2（benchmark 校准）和 Phase 3（受控消费）在单独的策略变更中处理。

**7. QC rescue 是保留工具，不是恶性证据消费工具。** SCLC QC rescue panel 可以包含高敏感、低特异或血系背景风险较高的基因（如 `ENO2`, `NCAM1`, proliferation markers），但这些基因只用于防止高 MT / 低质量 SCLC-like 细胞在 Phase 0 被删除。V14c QC-delay 试验把 rescue 范围放宽到 `rescue_max_mt: 35`、`rescue_min_nfeature: 150`；下游 `Identity_Neuroendocrine` 和 `Final_Subtype` 仍按 V14a/V14b 的严格证据栈执行。

---

## 1. Phase 0 SCLC QC Rescue 扩展（2026-05-09）

### 1.1 设计动机

SCLC CTC 常出现低 RNA、凋亡或高 MT 状态，且部分细胞可能存在经典上皮标志物弱化、NE 转录因子 dropout、或只有临床高丰度靶标残留表达。若 Phase 0 只用 `SYP/CHGA/INSM1` 触发 NE-CTC rescue，可能漏掉 `DLL3` 高、`ENO2/UCHL1` 高、`NKX2-1` 阳性、KRT 残留或强增殖但 NE 核心 marker dropout 的细胞。

### 1.2 当前 rescue panel

`configs/run_config*.yaml::qc_thresholds.rescue.ne_ctc_markers` 扩展为:

```yaml
ne_ctc_markers:
  - SYP
  - CHGA
  - CHGB
  - INSM1
  - DLL3
  - ASCL1
  - NKX2-1
  - UCHL1
  - ENO2
  - NCAM1
  - KRT8
  - KRT18
  - KRT19
  - EPCAM
  - MKI67
  - TOP2A
  - PCNA
  - MCM2
```

这些基因覆盖四类 rescue 线索:

| 线索 | 基因 |
|---|---|
| SCLC/NE 核心和治疗靶点 | `SYP`, `CHGA`, `CHGB`, `INSM1`, `DLL3`, `ASCL1` |
| 病理/临床高价值标志 | `NKX2-1`, `UCHL1`, `ENO2`, `NCAM1` |
| 泛上皮残留 | `KRT8`, `KRT18`, `KRT19`, `EPCAM` |
| 高增殖恶性状态线索 | `MKI67`, `TOP2A`, `PCNA`, `MCM2` |

### 1.3 消费边界

- 该 panel 只影响 `python/01_qc_ambient.py` 的高 MT CTC rescue：`keep = standard_pass | ctc_rescue | neu_rescue`。
- 标准 QC 门仍由当前样本的动态 `nFeature` 和 MT 分布决定；V14c QC-delay 只放宽 rescue 通道，当前参数为 `rescue_max_mt: 35` 和 `rescue_min_nfeature: 150`。
- 该 panel 不进入 `identity_axes.Neuroendocrine`。`ENO2` 和 `NCAM1` 仍不得作为 pan-NE 身份门控基因。
- 被 rescue 的细胞仍需通过 R 端 CNV、肿瘤身份、血系排除、LP-CTC clone context 或 unresolved evidence stack 才能获得恶性相关分类。
- 该改动是 QC 策略变更，release 前必须从 Phase 0 或能刷新 QC 结果的步骤重跑 benchmark，并重点检查健康阴性样本 rescued-cell 负担、CTC/CHC/TIC/CAML 假阳性变化、以及 SCLC-like rescued candidates 的下游归属。若健康阴性样本出现新增高分或新增恶性相关分类，应优先回退到 `rescue_max_mt: 25` / `rescue_min_nfeature: 200` 或改为样本类型限定。

## 3. 细胞级恶性证据栈（V14c 新增）

### 3.1 设计动机

V14a 的 LP-CTC 使用 Numbat clone anchor 恢复谱系可塑性肿瘤细胞，但在极稀有场景（1–2 个细胞）下，Numbat 可能因 pileup 不足或 clone 结构不稳定而无法给出有效结果。

V14c 引入一套基于现有字段的**多维连续评分**，解决以下场景的可观测性问题：
- no-clone LP-like 候选（有血系印记 + z_aneu，但无 Numbat clone）
- 高 CNV 但谱系模糊的 unresolved 细胞
- 强肿瘤身份但 CNV 缺失的候选

Phase 1 目标是**打分、排序、可见**，不改变任何类别。

### 3.2 候选宇宙

```r
scoring_universe <- safe_logical(z_aneu_for_unresolved)
```

即 `CNV_Evidence_Class ∈ {Confident_CNV, Supported_CNV, BAF_Only_CNV, Expression_Only_CNV}` 的细胞。背景 WBC（无 CNV 证据）不参与打分。

### 3.3 四个证据族与子分

#### A. CNV_Evidence_Score（0–1）

融合 InferCNV、Numbat BAF 和 CNV_Evidence_Class 三层证据：

```r
cnv_evidence_score = (0.40·Z_norm + 0.30·p_cnv + 0.30·class_w) / active_weight_sum
```

- `Z_norm = pmin(CNV_Z_Score, 10) / 10`
- `p_cnv`：Numbat p_cnv，NA → 0 且权重归零
- `class_w` 映射：Confident=1.0, Supported=0.8, BAF_Only=0.5, Expression_Only=0.4, No_CNV=0
- **Numbat-absent 惩罚**：当样本无 pileup/BAM 时，整体 × 0.7（避免 Expression_Only 细胞因分母缩小而得分虚高）

#### B. Tumor_Identity_Score（0–1）

```r
tumor_identity_score = sigmoid_ucell(max(v$epi, v$ne, v$sclc_p))
sigmoid_ucell(x) = 1 / (1 + exp(-10 * (x - 0.2)))
```

sigmoid 将 UCell 的有效区间 [0.1, 0.5] 映射到 [0.12, 0.88]，避免上皮/NE 轴天花板低导致 composite 系统性偏低。

**mCTC 特殊路径**：mCTC 定义要求上皮和 NE 均不显著，因此用 `v$str`（间质/塑性标记）替代作为 Tumor_Identity 输入。

#### C. Blood_Distance_Score（0–1，高值 = 远离血系）

```r
blood_distance_score = 1 - max(v$mye, v$lym, v$neu, v$im_neu)
```

#### D. Anti_Evidence_Score（0–1，高值 = 更可能是 WBC 假阳）

```r
anti_evidence_score = clamp(0.5·is_dbl + 0.3·has_hema_imprint + 0.5·is_immature_neu, 0, 1)
```

### 3.4 综合分与 Tier 标签

```r
Cell_Level_Malignancy_Score =
  clamp(0.35·CNV + 0.30·Tumor + 0.20·Blood − 0.50·Anti, 0, 1)
```

**Tier 标签**（优先级顺序）：

| Tier | 条件 | 含义 |
|---|---|---|
| `Not_Evaluable` | CNV_Z_Score 和 Tumor_Identity 均缺失/0 | 证据不足，无法评分 |
| `Blood_Lineage_Favored` | Anti_Evidence_Score > 0.5 | 血系反证据主导，优先考虑 WBC 假阳 |
| `High` | score ≥ 0.45 | 多维证据较强，值得优先人工审查 |
| `Intermediate` | score ≥ 0.30 | 中等证据支持 |
| `Low` | score ≥ 0.10 | 弱证据 |
| `Minimal` | score < 0.10 | 证据极弱 |

> **注意**：High 阈值 0.45 基于 Phase 1 首次 benchmark 结果可能调整。UCell score 经 sigmoid 归一化后典型 CTC 的 composite 约 0.46–0.65。

### 3.5 输出字段（写入 Seurat metadata）

```text
CNV_Evidence_Score          # per-cell，连续值 [0,1]，非候选宇宙 = NA
Tumor_Identity_Score        # per-cell，连续值 [0,1]
Blood_Distance_Score        # per-cell，连续值 [0,1]
Anti_Evidence_Score         # per-cell，连续值 [0,1]
Cell_Level_Malignancy_Score # per-cell，综合分 [0,1]
Malignancy_Evidence_Tier    # per-cell，序数标签
```

### 3.6 审计字段（写入 classification_complete + benchmark）

```text
malignancy_score_evaluable_total       # 候选宇宙内可评分细胞数
malignancy_score_high_total            # Tier == "High"
malignancy_score_intermediate_total    # Tier == "Intermediate"
malignancy_score_low_total             # Tier == "Low"
malignancy_score_minimal_total         # Tier == "Minimal"
malignancy_score_blood_favored_total   # Tier == "Blood_Lineage_Favored"
unresolved_high_malignancy_score_total # Tier == "High" 且细胞在 unresolved 池
```

### 3.7 Phase 1 限制

Phase 1 的分数和 tier **不影响 Final_Subtype**。下列特性推迟到后续 Phase：
- `mtDNA_Blood_Lineage_Distance`（当前 pipeline 无线粒体变异调用）
- `Activated_Lymphocyte_Score`（Librarian 调研了 UCell 15 基因实现方案，Phase 2 加入）
- Phase 3 受控消费（`High-evidence tumor-like unresolved` 类别）
- Phase 4 LP-CTC 灵敏度扩展

---

## 10. Audit 字段（V14c 新增，在 V14b §10 基础上追加）

V14c 在 V14b 字段基础上新增 §3.6 列出的 7 个恶性证据栈字段。

**健康阴性对照监控要点**：

| 字段 | 期望 | 含义 |
|---|---|---|
| `malignancy_score_high_total` | 接近 0 | 健康 WBC 不应有强肿瘤证据 |
| `malignancy_score_blood_favored_total` | 可有若干 | 血系反证据主导的噪声细胞被正确标识 |
| `unresolved_high_malignancy_score_total` | 0 | unresolved 池不应有高分候选 |

---

## 11. Benchmark 合同（V14c）

V14c Phase 1 是**非标签改变**的纯审计层，不需要独立 benchmark 通过作为 release 条件。

但需要在 6 样本 benchmark 上观察：
1. 健康阴性对照 `malignancy_score_high_total` 是否接近 0
2. Spike-in 样本已知肿瘤细胞的 score 分布（期望 High 或 Intermediate tier）
3. `unresolved_high_malignancy_score_total` 在健康对照上是否为 0

首轮 `v14c_round1` benchmark 后已根据实测值在
`configs/benchmark_panel.yaml` 中加入 warn bounds：
- spike-in 阳性样本：`malignancy_score_high_total >= 1`
- 健康阴性样本：`malignancy_score_high_total == 0`
- 健康阴性样本：`unresolved_high_malignancy_score_total == 0`
- 健康阴性样本：`malignancy_score_blood_favored_total <= 10`

**Rerun 起点**：V14c 只改 `R/08_clinical_report.R`（report 步骤），可从 `--only report` 开始：

```bash
bash scripts/run_benchmark.sh --from report --label v14c_round1
```

---

## 12. 跨样本汇聚 WBC 参照系（Pooled WBC Reference）

### 12.1 背景与动机

InferCNV 和 Numbat 均依赖健康 WBC 细胞作为二倍体基准。单样本内可用参照细胞数量不稳定——CTC 患者样本往往只有 16–22 个中性粒细胞，DLD 芯片分选最关键的 `Ref_Neutrophil_DLD_Activated` 和 `Ref_Neutrophil_Immature` 亚型尤为稀缺，导致 CNV 基线噪音偏高、Numbat 正常表达谱拟合不准。

### 12.2 构建方式

脚本 `R/10_build_pooled_wbc_ref.R` 遍历全部 68 个样本，按以下标准提取洁净 WBC 细胞后汇聚：

| 细胞类型 | 筛选条件 |
|---|---|
| T/B/NK/单核（非中性粒） | CNV_Z_Score < 0.5 AND Doublet_Score < 0.25 |
| 中性粒细胞所有亚型 | 同上，且 Numbat p_cnv < 0.1 AND compartment == "normal" |

筛选标准与 `scripts/ops/build_clean_wbc_lambdas_ref.R` 的单样本逻辑完全一致。每样本每非中性粒细胞类型上限 200 个（防止大 WBC 样本主导），中性粒细胞亚型不限制（数量越多越好）。

中性粒细胞**保留 Phase C 分裂后的亚型标签**（`Ref_Neutrophil_DLD_Activated` / `Ref_Neutrophil_Resting` / `Ref_Neutrophil_Immature`），未执行 Phase C 分裂的样本保留泛型 `Ref_Neutrophil` 作为 catch-all 列。

### 12.3 产出文件

产出目录：`/path/to/scRNA-results/.pooled_wbc_ref/`

| 文件 | 用途 |
|---|---|
| `lambdas_ref_pooled_wbc.rds` | Numbat 用，`numbat::aggregate_counts()` 比例矩阵 |
| `pooled_wbc_counts.rds` | InferCNV 用，稀疏计数矩阵（barcode 带 `{sid}::` 前缀） |
| `pooled_wbc_annot.csv` | 与 pooled_wbc_counts.rds 配套的 barcode→Class 注释 |
| `ref_group_counts.csv` | 各细胞类型总数和覆盖样本数 |
| `manifest.csv` | 逐样本贡献统计 |
| `build_params.yaml` | 构建参数快照 |

截至 2026-05-05 的规模（全 68 样本）：

| 细胞类型 | 细胞数 | 覆盖样本数 |
|---|---|---|
| Ref_Monocyte | 13,489 | 68 |
| Ref_NK_Cell | 8,825 | 68 |
| Ref_Neutrophil_DLD_Activated | 6,961 | 35 |
| Ref_Neutrophil_Resting | 6,123 | 35 |
| Ref_T_Cell | 5,401 | 66 |
| Ref_B_Cell | 5,277 | 67 |
| Ref_Neutrophil_Immature | 3,464 | 34 |
| Ref_Neutrophil | 224 | 30 |

### 12.4 集成方式

**InferCNV（replace 模式）**：在 YAML 的 `thresholds.infercnv` 节配置 `pooled_wbc_ref_path`。`R/05_run_infercnv.R` 会将样本自身的 `Ref_*` 细胞全部改标为 `Observation`，把 pooled ref 的计数矩阵 cbind 进去作为唯一参照系。相同的基因 masking（IGH/HLA 等）同样施加于 pooled ref 细胞。

```yaml
thresholds:
  infercnv:
    pooled_wbc_ref_path: /path/to/scRNA-results/.pooled_wbc_ref/pooled_wbc_counts.rds
```

**Numbat**：在 YAML 的 `thresholds.numbat` 节配置 `lambdas_ref_path`。`R/06_infercnv_scoring.R` 已支持此字段（优先级高于内部构建和 ref_hca fallback）。

```yaml
thresholds:
  numbat:
    lambdas_ref_path: /path/to/scRNA-results/.pooled_wbc_ref/lambdas_ref_pooled_wbc.rds
```

### 12.5 运维

**构建命令**：
```bash
bash scripts/ops/run_build_pooled_wbc_ref.sh
bash scripts/ops/check_build_pooled_wbc_ref.sh
```

**需要重建的时机**：
- 新增样本（尤其是 WBC 样本）加入主 config
- 修改筛选阈值（`configs/run_config_all_samples_*.yaml` 的 `pooled_wbc_ref:` 节）
- 发现现有样本的 lineage scoring 结果有误（影响 Class 标签）

重建完成后 `.pooled_wbc_ref/` 目录直接被覆盖。无需修改任何使用该路径的 YAML，路径固定。

---

## 13. InferCNV 健康样本假阳诊断与输入层修复（2026-05-18）

68 样本诊断输出位于 `/path/to/scRNA-results/_diagnostics/infercnv_artifacts_20260518T040653Z/`。基线显示纯健康 WBC 样本仍有明显表达 CNV 噪声：

| 指标 | 纯健康 WBC |
|---|---:|
| 样本数 | 15 |
| `InferCNV_Evidence == high` | 1,913 |
| `InferCNV_Evidence == moderate` | 15,498 |
| `Expression_Only_CNV` | 14,872 |
| `SCEVAN_Status == tumor` | 2,102 |
| `Ref_*` 样细胞携带表达 CNV 证据 | 2,419 |

其中 11/15 个纯健康 WBC 样本的 top residual chromosome 为 chr19，符合 `docs/archive/improvement/implemented/chr19_systematic_cnv_false_positive.md` 中描述的 chr19 / 核糖体蛋白 / 高 GC / ASE 假阳模式。该结果支持优先修复 CNV 输入层，而不是继续放宽下游分类门控。

### 13.1 统一 CNV noisy-gene mask

新增共享 helper `R/cnv_gene_mask.R`，供 InferCNV、Numbat 表达输入和 pooled WBC reference 构建共同使用。当前 mask pattern 为：

```r
^IGH|^IGK|^IGL|^JCHAIN|^TR[ABDG][VJC]|^HLA-|^S100A|^RP[SL]|^MT-
```

`RP[SL]` 与 `MT-` 是本轮新增项；既有 IG/TR/HLA/S100A 屏蔽保留，避免回归。

### 13.2 `Expression_Only_CNV` 消费边界

`Expression_Only_CNV` 在健康 WBC 中高发，因此默认不再进入 classic strong CNV 标签。它仍保留在 `z_aneu_for_unresolved` 和细胞级审计层中，用于可见候选池、质量控制图和人工复核。若未来某个癌种或 spike-in 场景需要恢复 Expression-only 强标签，必须通过配置显式打开 `thresholds.cnv_evidence.allow_expr_only_concordant_strong_labels`，并完成六样本 benchmark。

---

## 与 V14b 的关系

V14c 不修改 V14b 的以下内容：
- 分层 CNV 证据模型（R/06）
- SCEVAN 受限运行逻辑
- z_aneu 分级定义
- LP-CTC clone-context gate
- 所有 V14a 的身份轴和门控逻辑
- Python Phase 0 算法；仅扩展配置化 `qc_thresholds.rescue.ne_ctc_markers`

V14c 新增：
- `configs/run_config*.yaml`：SCLC QC rescue panel 扩展，且 rescue cap 试验性放宽到 `MT<=35%`、`nFeature>=150`
- `R/08_clinical_report.R`：~158 行（评分计算块 + return + audit + sobj 写入）
- `scripts/benchmark_summarize.py`：8 行（_TRACKED_FIELDS 追加）
- `configs/benchmark_panel.yaml`：首轮 benchmark 后追加 Phase 1 warn bounds
- `R/cnv_gene_mask.R` + CNV 输入调用点：统一屏蔽 IG/TR/HLA/S100A/RP/MT noisy genes
- `configs/run_config.yaml::thresholds.cnv_evidence.allow_expr_only_concordant_strong_labels=false`：Expression-only CNV 默认仅进入可见/审计层，不进入 classic strong CNV 标签
