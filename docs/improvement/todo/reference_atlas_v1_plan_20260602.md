# Reference Atlas V1 计划：CNV-first 恶性细胞识别与非恶性参照重构

> 用户原话：
>
> “这个仓库和这个分选策略在迭代多次之后变得很臃肿，我感觉已经有问题了。我有几个核心的想法：1. 我们最重要的是找出恶性细胞，也就是CNV+的细胞；2. 我们找CNV+的细胞是通过InferCNV/Numbat这些来找，而这些工具需要reference cell groups，我们做的核心工作是通过谱系通路等等方法robust地找出非恶性细胞来构造reference cell groups；3. 这些ref必须有足够的代表性和广泛性，这样才能让InferCNV/Numbat先找到类似的细胞群，然后再去分析是否有CNV异常；4. 找到这些恶性细胞再通过谱系和通路等等来对他们进行分类。我感觉我们现在的ref不够好，不够广泛，少了很多难以区分谱系的细胞。这引出我另一个观察：我们试图把细胞分类分得很清晰，可是我们却很清楚地知道不同谱系细胞的典型基因集是有重叠的，这本身逻辑就有问题。也许我们应该扩展一下，看看能不能分成谱系清晰的细胞ref群，和谱系交叉部分的细胞ref群。请认真调研和思考。”

> 状态：active design / not implemented
>
> 日期：2026-06-02
>
> 范围：`R/02_lineage_scoring.R`, `R/03_fetch_references.R`, `R/05_run_infercnv.R`,
> `R/06_infercnv_scoring.R`, `R/10_build_pooled_wbc_ref.R`,
> `docs/rare_cell_strategy_v15.md`, `docs/pan_leuko_strategy_v5.md`,
> `configs/run_config.yaml`, `configs/benchmark_panel.yaml`
>
> 相关现有 TODO：`potential_gating_bug.md`,
> `pan_leuko_v5_known_caveats.md`,
> `numbat_reference_hca_harmony_stratified_ref_20260520.md`

> 2026-06-03 审查修订（与 reviewer 对话后并入）：
>
> - Phase A 资格判定改为「donor-level ground truth 为唯一非循环锚点」；当前 reference 下算出的
>   `CNV_Z` / `Numbat_p_cnv` / `Numbat_Compartment` 降级为描述性 flag，**禁作 bridge 排除门**
>   （见 §2.4、§5 Phase A，blocking）。
> - allele-only 等位证据从「reference-light 锚点」降级为「需先验证功效、覆盖门控的可选补充」，
>   仅用于患者来源 reference cell 这一窄场景（见 §5 Phase A）。
> - 三臂 probe 增加 audit_dir 新鲜度校验（见 §5 Phase C，blocking）。
> - 澄清 Numbat 同样高度依赖 reference；bridge 的收益面预期在 InferCNV / `Expression_Only_CNV`
>   一侧，对 BAF-anchored call 影响小（见 §2.4、§5 Phase D）。
>
> 2026-06-03 第二轮审查并入（消除残留矛盾）：
>
> - §3.3 / §4.3：把 `CNV_Z` / Numbat `p_cnv` / compartment 从「进入 / 排除 reference 的门」
>   统一改为只作 audit 风险分层；低 CNV_Z 只有在 atlas 用**新 reference** 重算后才可作 purity check。
> - §4.3：excluded states 拆为「非循环排除」与「当前-reference 风险 flag」两类。
> - Phase A：spike-in donor **不**满足「无肿瘤」，仅用其 WBC compartment 且显式排除 spike-in 癌系。
> - Phase C：新增 **cache invalidation blocker**（InferCNV resume_mode 复用 `*.infercnv_obj`；
>   Numbat cache 不看 `lambdas_ref`；SCEVAN cache key 不含 reference）—— 每臂独立 out_dir。
> - Phase D：`Expression_Only_CNV` 等 CNV class 分项须先在 `classification_complete` audit 中被追踪，
>   promotion 不靠单一字段。
>
> 2026-06-03 第二批审查建议（7-10 条）并入：
>
> - Phase A 新增**健康假阳机制图谱 + bridge 投资闸门**：单段免疫伪影主导 → 走 refute、不建 bridge；
>   no-near-ref / baseline-mismatch 主导 → 才建 atlas（诊断优先，见 §5 Phase A、§9）。
> - Phase D 新增 **spike-in 按系 delta 压力测试 + panel 盲区 caveat**（无血液系/NE-SCLC 系，
>   最危险的 bridge-免疫重叠测不到；SW620 现行回收已差）。
> - Phase E 新增**报告层 tiered-output 迁移纪律**（old→new 映射 + 双轨 + 无损下沉 + 临床审 + golden 重生成）。
> - §9 改为**诊断优先**排序，并标注全 10 条收敛到四个原语（nearest-ref 机器 / 机制 taxonomy /
>   spike-in 压力测试 / CNV-first 架构），实现时当组件做。

## 1. 核心判断

当前策略的主要结构性问题不是某一个 CTC gate、某一个 UCell panel 或某一个
Numbat 参数单独错误，而是两个任务被长期耦合：

1. 构造非恶性 reference baseline，供 InferCNV / Numbat 判断染色体尺度异常。
2. 对 CNV+ 或可疑细胞做终末生物学命名、报告和临床解释。

这两个任务应该拆开。Reference 的第一目标不是把细胞分得漂亮，而是提供足够
贴近、足够非恶性、足够覆盖 DLD-chip 正常状态空间的表达和等位基因背景。
终末 rare-cell taxonomy 应该在 CNV 证据产生以后再消费，而不是反向主导
reference 构造。

因此，Reference Atlas V1 的目标是：

```text
先建立非恶性 reference atlas -> 再做 CNV-first malignant discovery
-> 再对 CNV+ 细胞做 phenotype annotation
```

## 2. 现状问题

### 2.1 R/03 reference 入口过窄

当前 `R/03_fetch_references.R` 的 in-sample reference 主要产生：

- `Ref_T_Cell`
- `Ref_B_Cell`
- `Ref_NK_Cell`
- `Ref_Monocyte`
- `Ref_Neutrophil`
- `Ref_Neutrophil_Resting`
- `Ref_Neutrophil_DLD_Activated`
- `Ref_Neutrophil_Immature`

而且 `pan_leuko_v5_r03_soft_gates_enabled` 默认关闭，R/03 默认仍走更保守的
v4 cardinal gates。这个设计避免了 v5 R/03 试验中已经观察到的 NK / mono
崩塌问题，但代价是 reference 空间仍然偏窄，尤其缺少稳定承接谱系交叉和
激活状态的 reference groups。

### 2.2 Pooled WBC ref 更丰富，但仍不是系统性 reference atlas

`R/10_build_pooled_wbc_ref.R` 已经比 R/03 更进一步：

- plasma 从 B cell 中拆出；
- DC 从 monocyte 中拆出；
- MDSC-like cells 被排除；
- neutrophil resting / activated / immature 被保留；
- lymph-only samples 用于避免 Q115 大细胞分选污染淋巴 reference。

这说明仓库已经局部意识到“reference baseline 需要分层”。但当前实现仍主要
服务于“洁净 WBC baseline”，不是完整的非恶性 reference atlas，也没有把
谱系交叉群体作为一等公民来建模。

### 2.3 终末分类复杂度掩盖了上游 reference 问题

`docs/improvement/todo/potential_gating_bug.md` 已记录多个假 CTC 案例：

- 髓系 / 中性粒高表达基因驱动 epithelial-like 或 SCLC-like UCell signal；
- 同一批高表达基因或相邻染色体区域又推动 InferCNV / Numbat CNV-like signal；
- CNV verification 路径再把这类细胞升格为 CTC-family；
- 最后分类器在尾端尝试用更多 gate 和 artifact rules 修补。

这不是单纯的终末命名问题。它暴露的是 reference / CNV / identity 三者之间
形成了闭环放大：正常但未充分建模的 DLD-chip WBC 状态被工具读成异常。

### 2.4 Numbat 与 InferCNV 同样依赖 reference（事实澄清，避免误判收益面）

不能假设「Numbat 用 BAF 所以对 reference 不敏感」。实测换 `lambdas_ref` 会让 Numbat
结果大幅变化，机制有三处叠加（`R/06_infercnv_scoring.R` 可核）：

1. `lambdas_ref` 是 `run_numbat()` 的直接入参，构成联合模型的**表达 baseline**；
   `Numbat_p_cnv` 是表达 LLR + 等位 LLR 的**联合后验**，表达项整建立在 reference 上。
2. 喂给 Numbat 的细胞集本身 reference 派生：`base_cand`（二倍体地基）来自 InferCNV
   参照组并按 `CNV_Z < z_dip_max` 过滤，suspect 按 `CNV_Z > adaptive_z` 选；而 `CNV_Z`
   是相对 InferCNV reference 算出的。
3. 联合 HMM 的分割与克隆归属由表达 + 等位共同驱动；表达项一动，segment 边界和等位证据
   的克隆归属随之重排。即使某段有真实等位失衡，联合 `p_cnv` 也会随 reference 漂移。

附带澄清：`R/06` 里的 `BAF_CNV_Evidence` 只是对联合 `Numbat_p_cnv` 阈值化的重贴标签
（`compute_baf_cnv`），**不是**独立于 reference 的等位失衡统计量。当前产出里没有任何
reference-light 字段。numbat 底层确有 `analyze_bulk(allele_only=TRUE)` / `calc_allele_lik`
可做 reference-light 计算，但 `run_numbat()` 顶层未暴露，且其作为 reference 资格证据的
地位已在 §5 Phase A 中降级（见那里的 veto-vs-rescue 讨论）。

推论：reference atlas 对 Numbat 同样重要（不只服务 InferCNV）；但 bridge 的**收益面**
主要落在表达驱动的假阳（InferCNV / `Expression_Only_CNV`）一侧，对纯等位 / BAF-anchored
的 call 影响小 —— 这是可证伪的方向性预测（见 §5 Phase D），不要把 BAF-anchored 上的零
效应误读为「bridge 失败」。

## 3. 设计原则

### 3.1 CNV-first，而不是 label-first

生产目标按优先级排序：

1. 找出有可信 CNV / aneuploid evidence 的细胞。
2. 区分真实 CNV 与 reference mismatch、低质量、ambient、activation、
   neutrophil granule burst、platelet aggregate、doublet 和 Numbat artifact。
3. 对保留下来的 CNV+ 细胞做谱系和通路解释。
4. 仅在证据链充分时使用 CTC / CTM / mCTC / TEC 等强标签。

### 3.2 Reference group 不是终末 cell type

Reference group 可以是：

- 清晰谱系；
- 正常谱系交叉区；
- 正常激活状态；
- 平台 / 芯片 / enrichment 特异的技术-生物状态。

它不需要等同于报告里的终末 cell type。只要一个状态在 donor WBC 中重复出现、
非 doublet、非低质量，并在新 atlas 重算后通过 CNV purity check，就可以成为
reference candidate（不要用旧 reference 的 CNV 分数当门，见 §3.3）。

### 3.3 模糊不等于不能做 reference

“谱系交叉”不是天然 artifact。T/NK cytotoxic continuum、NK /
non-classical monocyte overlap、mono/DC boundary、B/plasma transition、
activated / immature myeloid boundary 都可能是真实非恶性状态。

但进入 reference 必须有证据授权：

- 在健康对照或 spike-in donor WBC 中可重复（**主锚点**，见 §5 Phase A 非循环判定）；
- doublet / platelet / low-quality 风险低；
- 不依赖单个污染易感基因；
- 不由患者样本首次发现后直接升格为 reference。

注意：`CNV_Z_Score` / Numbat `p_cnv` / compartment **不作为进入 reference 的资格门**。
当它们来自当前（待替换）reference 时，只能在 audit 里做**风险分层**（描述性 flag）。
只有在 atlas 构建完成、用**新 reference** 重算之后，低 `CNV_Z` / 低 `p_cnv` 才可作为
**purity check**（验证 atlas 本身不含残余非整倍体），而不是反过来用旧分数筛候选。

### 3.4 原始 counts 不能被 batch correction 改写

Harmony / scVI / reference mapping 可以帮助选择 reference cells 或识别
outlier cells，但不能把 corrected expression 作为 InferCNV 或 Numbat
`lambdas_ref` 的数值来源。CNV 工具需要保留染色体尺度表达剂量关系。

## 4. Reference Atlas V1 taxonomy

每个细胞先获得 reference-facing fields：

```text
Reference_Eligibility = hard_ref | bridge_ref | excluded_ref | observation
Reference_Group       = <group name>
Reference_Confidence  = high | intermediate | low | not_eligible
Reference_Rationale   = semicolon-separated evidence string
Reference_Risk_Flags  = semicolon-separated risk flags
```

### 4.1 Hard reference groups

Hard reference 是谱系清晰、低风险、适合作为 baseline backbone 的细胞：

| Group | 来源逻辑 |
|---|---|
| `Ref_T_Cell_Hard` | T cell UCell / TCR-associated genes 清晰，NK / mono anti-evidence 低 |
| `Ref_B_Cell_Hard` | B cell program 清晰，plasma / epithelial / ambient Ig risk 低 |
| `Ref_NK_Cell_Hard` | NK cytotoxic program 清晰，T / ncMono overlap 风险低 |
| `Ref_Monocyte_Classical_Hard` | CD14 / FCN1 / LYZ / VCAN axis 清晰，DC / neutrophil overlap 低 |
| `Ref_Monocyte_NonClassical_Hard` | FCGR3A / CX3CR1 / MS4A7 axis 清晰，NK / T overlap 已处理 |
| `Ref_Neutrophil_Mature_Hard` | FCGR3B / CXCR2 / CEACAM3 / mature granule evidence |
| `Ref_Neutrophil_Activated_Hard` | DLD-chip activated neutrophil-like, atlas 重算后 CNV purity 合格, 不并入 generic mono |
| `Ref_Neutrophil_Immature_Hard` | immature granule program, atlas 重算后 CNV purity 合格, 足量时独立 |

### 4.2 Bridge reference groups

Bridge reference 是本计划的关键新增层。它们不是“分类失败”，而是正常状态空间
中谱系交叉或连续谱的显式 baseline：

| Group | 目的 | 初始候选逻辑 |
|---|---|---|
| `Ref_T_NK_Cytotoxic_Bridge` | 覆盖 CD8 effector / NK-like T / NK continuum | T and NK axes both visible, mono/DC low, healthy-recurrent |
| `Ref_NK_NonClassicalMono_Bridge` | 覆盖 FCGR3A 共享空间，减少 NK/ncMono mismatch | NK and ncMono axes both visible, T hard evidence insufficient |
| `Ref_Mono_DC_APC_Bridge` | 覆盖 mono/DC/APC 连续谱和 cDC2 假阳风险 | mono + DC/APC axes visible, epithelial/stromal low |
| `Ref_IFN_Activated_Mono` | 覆盖 IFN / innate inflammatory monocyte CNV-like false signal | IFN/innate high, monocyte lineage supported, healthy-control 复现 + atlas 重算后 purity 合格 |
| `Ref_B_Plasma_Bridge` | 覆盖 B to plasma transition，避免 B ref 被 Ig/UPR 状态扭曲 | B + plasma axes visible, epithelial risk low |
| `Ref_Immature_Myeloid_Bridge` | 覆盖 immature myeloid / neutrophil boundary | immature granule + myeloid axes, no malignant support |
| `Ref_LowRNA_Neutrophil_Bridge` | 覆盖低转录中性粒，防止低复杂度正常粒细胞变 observation outlier | neutrophil evidence strong despite low genes; QC rescue-compatible |

Bridge groups 的 promotion 条件比 hard groups 更严格：必须先在健康 / spike-in donor
样本中建立稳定性，不能从患者样本直接学习。

此外设 **atlas 层准入下限**：某 bridge group 至少需 ≥N cells、且跨 ≥K 个独立健康 /
spike-in donor 复现，才允许进入 atlas（N/K 在 Phase A 用覆盖审计标定）。注意这与
`R/05` 的 per-run `min_ref_per_group`（默认 10，单次样本内丢弃过小参照组）是两个不同
层级的门槛，不可混用。

### 4.3 Excluded reference states

这些细胞可以保留在 observation 或 rare-cell audit 中，但不进入 reference。分两类：

**A. 非循环排除（可直接排除，不依赖当前 reference 的 CNV 分数）：**

- epithelial / stromal / endothelial dominant；
- hard-anchor tumor marker positive cells；
- spike-in cancer-cell-line cells；
- MDSC-like HLA loss + suppressor ligand combination；
- platelet-MK aggregate 或高 platelet burden；
- technical doublet high；
- low-quality（whole-genome Numbat artifact pattern 同属低质量征兆）；
- skin/squamous contaminant；
- patient-only unknown state。

**B. 当前-reference 风险 flag（只标注、不直接排除）：**

- `CNV_Z high`；
- Numbat `p_cnv high`；
- Numbat compartment tumor。

B 类来自待替换的旧 reference，是混淆变量：一个真正正常的谱系交叉细胞会**因为** reference
缺失而显高 `CNV_Z`。因此 B 类只进 audit 风险分层，**不**作为 bridge / hard 排除门；
是否真为非整倍体，留待 atlas 重算后的 purity check 判定（见 §3.3、§5 Phase A）。

## 5. 实施路线

### Phase A：现状审计，不改生产逻辑

新增一个 audit-only 脚本，建议路径：

```text
scripts/audit/reference_atlas_audit.R
```

输入：

- Seurat RDS：`<out_dir>/<sid>/processed/<sid>_normalized.rds`
- InferCNV metadata：`<sid>_infercnv_metadata.csv`
- final CNV bundle：`<sid>_final_malignant_barcodes.csv`
- Numbat clone / segment outputs if available
- config identity axes

输出到外部结果目录：

```text
<out_dir>/_reference_atlas_audit/<timestamp>/
  per_sample_reference_coverage.csv
  per_cell_reference_candidates.parquet_or_csv
  group_risk_summary.csv
  cnv_false_positive_signature_review.csv
  README.md
```

最低审计字段：

| 字段 | 含义 |
|---|---|
| `SID` | 样本 |
| `Current_InferCNV_Reference` | 当前 R/03/R/10 reference label |
| `Candidate_Reference_Group` | 新 taxonomy 候选组 |
| `Candidate_Eligibility` | hard / bridge / excluded / observation |
| `Lineage_Top1/Top2/Margin` | 谱系清晰度 |
| `Cross_Lineage_Score` | 多谱系共阳强度 |
| `CNV_Z_Score` | expression CNV score（描述性 flag，禁作 bridge 排除门 — 见下方非循环资格判定）|
| `Numbat_p_cnv` | Numbat 联合（表达+等位）CNV 后验，**非纯 BAF**（描述性 flag，同上禁作排除门）|
| `Numbat_Compartment` | normal / tumor（在当前 reference 下产生，描述性 flag）|
| `Doublet_Score` | doublet risk |
| `nCount_RNA/nFeature_RNA` | QC context |
| `Chip_Type` | Q6 / Q115 / unknown |
| `Platform` | droplet / microwell / xingeyuan_v3 |
| `Reference_Risk_Flags` | low-quality, platelet, IFN, granule burst 等 |

#### Phase A 资格判定必须非循环（blocking）

bridge / hard 资格**不能**用「当前 reference 下算出的 `CNV_Z` / `Numbat_p_cnv` /
`Numbat_Compartment` 低」当排除门。原因：一个真正正常的谱系交叉细胞，恰恰**因为**当前
reference 没建模它，才会显示高 `CNV_Z` —— 这正是 bridge 要 rescue 的细胞。用受同一套
有缺陷 reference 污染的分数去筛 bridge 候选，会系统性地拒掉计划最想要的细胞，于是
Phase A 会「发现」bridge 没用 —— 一个被污染的 null。

**唯一的非循环锚点是 donor-level ground truth**：候选状态须在 donor WBC 中跨样本可重复
出现，再加 QC / doublet / platelet 风险低。当前 reference 下的 CNV 分数只进 audit 当
**描述性 flag**，不参与资格判定。但 donor 来源要分清——「按构造无肿瘤」只对纯健康样本成立：

- **纯健康 donor 样本**：整样本无肿瘤，bridge 发现**优先**用这类。
- **spike-in 样本**：样本里**确实含癌细胞系**（SW620 / MDA-MB-231 / HeLa / SK-BR-3 等，
  见 spike-in inventory），「无肿瘤」不成立。只能使用其 **donor WBC compartment**，且
  **必须显式排除 known spike-in cell-line cells**，否则会把 spike-in 真阳性误收进 reference。

##### veto 还是 rescue：为什么等位证据不能当主锚点

破循环需要的是 **rescue**（把在缺陷 reference 下显高 `CNV_Z` 的细胞留作候选），而等位
（allele）证据当 rescue 恰恰最危险：scRNA 等位极稀疏，「没测到失衡」往往等于「根本没能力
测到」。

- 当 **veto**（有失衡就踢）：覆盖低 → 漏踢 → 个别非整倍体混入。尚可容忍。
- 当 **rescue**（无失衡就收）：覆盖低 → 假 rescue → 把检测不到的非整倍体当正常收进
  reference。这是真正的有害失败模式，而循环性**逼**着用 rescue 框架。

因此 allele 证据**降级为可选补充，不是锚点**，且若使用必须满足：

1. **先过功效前测**（见下）；数据里没功效就整条 drop。
2. **coverage-gated**：只有 het-SNP 深度足够、「本来能测出失衡」时，「无失衡」才许 rescue；
   覆盖不足则等位证据沉默，退回 donor-recurrence。
3. **窄用途**：主要用于患者来源、想复用为 reference 的 WBC（donor 来源不保证正常），
   donor-recurrence 在这里失效，才需要正交等位证据补位。

##### 等位功效前测（动手搭任何 HMM 之前先做）

直接拿 `df_allele.tsv.gz`，按染色体臂聚合 phased major/minor 读数，对 0.5 做
beta-binomial 检验，跑两组：(a) 一个已知 spike-in 癌系细胞组，(b) 一个已知正常 WBC 组。

- 若已知非整倍体在臂级显不出高于 WBC 基线的失衡 → 数据里 allele-only 无功效，**drop**。
- 若干净分开 → 值得作覆盖门控的补充。

无论哪种结果，**不要**为这个筛查去搭 `numbat::analyze_bulk(allele_only=TRUE)` 那套并行
HMM —— 廉价的 pseudobulk beta-binomial 足够，且脆弱性远低。

#### 健康假阳机制图谱 + bridge 投资闸门（决定要不要建 atlas，blocking）

Phase A 不止要回答「缺哪些正常态」，还要回答「**当前健康假阳由什么机制驱动**」——这决定
bridge atlas 这笔大投入值不值。对每个健康阴性样本的 CNV+ / suspect 细胞逐 cell 打**机制
标签**并 rollup：

- `Single_Segment_Immune_Gene_Cluster`：段落落在 chr11/chr19 等免疫/高表达基因簇、单段 clone
  （`project_numbat_refute_investigation` 已知的主力伪影）；
- `Whole_Genome_LowQuality_Artifact`：whole-genome amp + 低质量（RM260506 型）；
- `Reference_Coverage_Limited` / `Expression_Baseline_Mismatch`：来自 no-near-ref 区域 / 最近
  reference 距离过大（需 nearest-ref 机器，见下）；
- 关联标签：low-RNA / high-ambient / neutrophil granule / doublet。

机制标签拆成两轴、别塞一个扁平 enum：**evidence-concordance class（已有 Confident/Supported/
Expr-only/BAF-only）× mechanism tag（可多值）**。单段免疫 / whole-genome 两类只是**形式化现有
refute 逻辑**，可立即算；no-near-ref / baseline-mismatch 依赖 nearest-ref 机器。

**nearest-ref 机器（建议 1/3/6/8 共用一个组件）**：每个 observation 到 hard/bridge ref 的距离、
top-k、margin。距离在**同 stratum 内或 batch-corrected embedding** 里算（platform/depth 会支配
原始距离，否则跨平台 trivially 全「远」），且该 embedding **只用于 audit/selection，绝不进
CNV counts**（守 §3.4）。

**闸门（gate 掉 Phase B/C 的投入）**：

- 机制图谱显示**单段免疫伪影占主导** → bridge atlas **不是**对的杠杆；改去**形式化/加强 refute
  规则**（`subtype_assign.R`），省下 Phase B/C 的大投入。
- 显示 **no-near-ref / baseline-mismatch 是主力驱动** → bridge / 表达 baseline 补全才对，继续 Phase B/C。
- 先诊断、后大改：**不在机制图谱确认前 commit bridge atlas**。

Phase A 验收：

- 不改变任何报告和分类结果；
- 能解释当前 `Ref_*` 漏掉哪些健康-recurrent WBC states；
- 能列出每个样本 hard / bridge / excluded 的候选数量；
- 能复核 RM260420-2、RM260421-2、RM260424-2 这类已知假阳案例是否落入
  excluded 或 bridge-not-promoted，而不是 hard ref；
- **产出健康假阳机制图谱 + bridge 投资闸门结论**（单段免疫主导 → 走 refute；no-near-ref 主导 → 建 atlas）。

**Phase A 已落地 + N=10 纯健康定论（2026-06-03）**：脚本 `scripts/audit/reference_atlas_phase_a_mechanism_map.R`
（机制归因用 Numbat `segs_consensus` 段落 + identity-轴 nearest-ref 距离，非循环）。在 **10 个纯健康 WBC、
10179 假阳**上的机制分布：

> ⚠️ **2026-06-03 重大更正（撤回"reference-matching 头条"）**：下表初版把 ~47% 的桶解读为
> "in-sample↔pooled 批次校准、解法=sample-matched ref"。这个解读已被 `pan_leuko_v5_known_caveats.md`
> §6.3–6.10 的**已有实证推翻**——见 §10 全账 H8。**正确结论：那 ~47% 与免疫簇 24% 同属一个家族
> ——确认二倍体白细胞被 Numbat/InferCNV 表达路径 sweep up 成 CNV+（IFN / inflammasome / 弥散多通路）；
> 仓库已建 B.3/B.5/B.6 refute 抓住其中 ~88–90%。杠杆是 refute，不是 reference engineering。**
> reference 角度仓库已测 null（§6.8：pool-MAD vs sample-MAD，多抓 0 cells）。

> ⚠️ **2026-06-03 第二处更正（撤回"bridge ~2%/completeness 已解决"）**：见 §10 H9。R/10 用确信单谱系
> `Ref_*` 标签选 ref → **pooled ref 按构造排除跨谱系细胞，completeness 对跨谱系态并未解决**（用户指出，已核）。
> 我原来的"no-near-ref ~2%"是 identity-距离量出的，而**跨谱系细胞居中、identity-距离本就看不见**，所以
> **bridge 是 UNMEASURED，不是 small**。更根本：**本审计无法裁决 bridge**——所有假阳都是对着"已含这些态"的
> pooled ref 算的，"ref 缺跨谱系→假阳"只能靠"换含/不含跨谱系组的 ref 重打分再 diff"的**实验**（=原计划 Phase B/C）。

| 机制 | % | 杠杆 / 状态 |
|---|---|---|
| 表达驱动 Numbat 伪影 / 确认白细胞被 sweep up（24% Numbat-阳 免疫簇 + 部分 Numbat-阴残余）| 大头 | **refute（B.3/B.5/B.6 已部分建，抓 88–90%）** |
| Low_Quality | 18% | QC |
| 跨谱系 / bridge completeness | **UNMEASURED** | 本审计测不了，需 Phase B/C 重打分实验 |

闸门结论（修正后）：**refute 是一个已证的真杠杆（扩展已有 B.3/B.5/B.6）；但 bridge-completeness 既没被证伪、
也没被量化——Phase A 这个观察性审计结构上无法裁决它。** 原计划的 Phase B/C（含/不含跨谱系组的 ref 三臂重打分）
才是唯一能给 bridge 定量的手段。所以审计的真实裁决是"**Phase A settle 不了 bridge，需要 Phase B/C**"，不是"bridge 已死"。

什么仍站得住：① 头号可解杠杆是 refute（表达驱动 Numbat 伪影，仓库已部分建）；② N=2"单段 chr11/19"是小样本假象。
什么被撤回：①"reference-matching/校准是头号、解法=sample-matched ref"（§6.8 实证 null）；②"internal-ref 重跑是
决定性检验"（文档化失败模式，**不要跑**）；③**"bridge 已解决/只 2%/非杠杆"——bridge 是 UNMEASURED，本审计无法裁决**。
详见 §10 H5/H7/H8/H9。

### Phase B：构建 Reference Atlas V1 candidate

新增候选构建脚本，建议路径：

```text
R/10b_build_reference_atlas_v1.R
```

它不替代当前 `R/10_build_pooled_wbc_ref.R`，而是先生成平行产物：

```text
/path/to/scRNA-results/.reference_atlas_v1/
  hard_ref_counts.rds
  hard_ref_annot.csv
  hard_bridge_ref_counts.rds
  hard_bridge_ref_annot.csv
  hard_lambdas_ref.rds
  hard_bridge_lambdas_ref.rds
  group_counts.csv
  source_sample_manifest.csv
  build_params.yaml
  exclusion_summary.csv
```

两个 reference arms：

1. `hard_ref`：只含 hard reference groups。
2. `hard_bridge_ref`：hard reference + validated bridge groups。

构建规则：

- counts 必须来自原始 RNA counts，不用 corrected expression；
- **健康纯 WBC 优先**建候选；spike-in 样本**仅使用 donor WBC compartment**（显式排除 known spike-in 癌系），不得整样本入候选；
- 患者样本只贡献已经由严格 normal evidence 支持的 WBC reference，不贡献新 bridge
  group 定义；
- 按 platform / chip type / cohort role 保留 provenance；
- 每组每样本设 cap，避免单个大样本主导；
- low-depth outlier、high-depth outlier、doublet high、CNV-positive old-run cells 排除；
- neutrophil subtype 不可合并回 monocyte；
- Q115 不贡献 lymph reference，除非 chip-aware 规则明确允许。

### Phase C：三臂 CNV probe

在不改变 production default 的前提下，设计三臂比较：

| Arm | InferCNV ref | Numbat lambdas_ref | 目的 |
|---|---|---|---|
| `current` | 当前 `.pooled_wbc_ref` | 当前 `lambdas_ref_pooled_wbc.rds` | baseline |
| `hard_ref` | Reference Atlas V1 hard | hard lambdas | 测试窄而高纯 baseline |
| `hard_bridge_ref` | Reference Atlas V1 hard+bridge | hard+bridge lambdas | 测试谱系交叉 baseline 是否降假阳 |

建议新增 probe config：

```text
configs/probe_reference_atlas_v1_current.yaml
configs/probe_reference_atlas_v1_hard.yaml
configs/probe_reference_atlas_v1_hard_bridge.yaml
```

每个 config 只覆盖：

- `thresholds.infercnv.pooled_wbc_ref_path`
- `thresholds.numbat.lambdas_ref_path`
- `description`
- `out_dir`（**强烈建议每臂独立**，见下方 cache invalidation）/ run label

不要在同一 probe 中同时改 CTC gate、identity axes、QC 或 Numbat HMM 参数。
否则无法归因 reference 的贡献。

三臂 probe 的有效前提（blocking）：`current` / `hard` / `hard+bridge` 各自必须落到
**独立且新鲜**的 audit_dir。需显式校验每臂的 audit 是本次 run 产生、且晚于对应 pipeline
输出 —— 否则三臂会静默比对同一份陈旧 audit，所有 delta 变成噪声。此前已有
`output.audit_dir` 被忽略、summarizer 读到一个月前陈旧 audit 的事故，这里必须加
freshness assertion，不能默认 audit_dir 已正确刷新。

Cache invalidation（blocking，比 audit 新鲜度更隐蔽）：换 reference arm 后必须强制重算
InferCNV / Numbat，否则三臂会**静默复用旧 reference 算出的结果**，delta 失真：

- **InferCNV**：`infercnv::run()` 默认 resume_mode，会复用 `cnv_out_dir/*.infercnv_obj`
  step 文件。每臂必须用**独立 out_dir**，或先清空对应样本的 `infercnv/*.infercnv_obj`。
- **Numbat**：R/06 的 cache 只比 `clone_post_*.tsv` 与 `df_allele.tsv.gz` 的 mtime，
  **不看 `lambdas_ref` 是否变**（`R/06_infercnv_scoring.R` cache_valid 判断）。必须清空 /
  隔离 `numbat/clone_post_*.tsv`，并设 `thresholds.numbat.force_rerun: true`。
- **SCEVAN**（若纳入比较）：cache key 基于 normalized.rds + 输入细胞集哈希，**不含
  reference**。需清空 `scevan_cell_calls.csv` / `scevan_cache_key.txt`，或设
  `thresholds.scevan.force_rerun: true`。

最稳妥：每臂用**独立 out_dir**（天然隔离上述所有 cache，并同时满足 audit 新鲜度要求），
而不是靠逐项 force_rerun 清理。

### Phase D：Benchmark 与专项验收

最低必须跑六样本 benchmark：

- P1 `CTC-20260101-1`
- P2 `CTC_20260103_1_xingeyuan`
- S1 `WBC-20250725-1`
- S2 `WBC-20251014-1`
- N1 `WBC-20250616-2`
- N2 `WBC-20251124-1`

额外专项样本：

- `RM260420-2`：paired-platform false CTC case；
- `RM260421-2`：LCN2/CD24 + neutrophil false CTC case；
- `RM260424-2`：AVIL / SCLC_P single-gene false CTC case；
- `RM260506-1`：low-quality whole-genome Numbat artifact case；
- 对应 paired clean 或同 donor 样本，如已有结果可用。

主要验收指标：

| 指标 | 期望方向 |
|---|---|
| healthy negative `ctc_total` | 不上升，最好下降 |
| healthy negative `cnv_class_*_malignant_n` | 不上升，最好下降 |
| spike-in `ctc_total` / known spike recovery | 不显著下降 |
| patient CTC / unresolved CNV+ | 允许重分布，但必须可解释 |
| Numbat clone count / segment count | 不产生新的 whole-genome artifact |
| `Expression_Only_CNV`（InferCNV / 表达驱动假阳） | **应明显下降** —— bridge 的主要收益面 |
| `BAF_Refuted_CNV` / BAF-anchored call | 预期**变化很小**；零效应是预期，不算 bridge 失败 |
| bridge group coverage | 应覆盖当前 observation 中的正常 WBC-like 模糊状态 |
| hard ref purity | CNV_Z / p_cnv / doublet 均应低 |

方向性预测（可证伪，见 §2.4）：bridge 通过补全表达 baseline，主要压低 InferCNV /
`Expression_Only_CNV` 一侧的假阳；对纯等位 / BAF-anchored 的 call 影响应很小。若 bridge
在 BAF-anchored 上无效，这符合预期，不构成否定；真正的失败信号是它在
`Expression_Only_CNV` 上也压不动，或反而压低了 spike-in 的真阳。

前置条件（blocking）：`Expression_Only_CNV` / `BAF_Refuted_CNV` / `cnv_class_*` 这些分项
必须确实出现在 `classification_complete` audit 里并被逐 run 追踪。当前 benchmark 未必稳定
追踪所有 CNV class 分项；若缺，须**先新增 tracked fields** 再做三臂比较 —— 否则「应明显
下降」只是无法核验的假设。且 promotion **不能只靠单一字段下降**，须与下方整组 Promotion
条件一并满足。

Promotion 条件：

- 两个健康阴性样本无 unexplained FAIL；
- spike-in sensitivity 没有不可接受下降；
- 已知假阳专项样本的 CTC-family 假阳减少或被转入更保守 compartment；
- 患者样本没有大规模丢失已知强证据 CNV+ 细胞；
- summary.md 的 Status matrix 和 Deltas-vs-previous 附在策略变更说明里；
- `configs/benchmark_panel.yaml::benchmark_expectations` 如需改，必须与策略同步提交。

spike-in 压力测试与盲区（necessary-not-sufficient，#7）：

- **按系 delta**，不看绝对 recall：hard+bridge vs hard-only/current，**哪个 spike-in 系的回收掉了**
  = bridge 把真 tumor 拉回 normal 的直接证据。
- **panel 盲区必须显式记录**：队列 spike-in 全是 solid epithelial（SW620 结肠 / MDA-MB-231·SK-BR-3
  乳腺 / HeLa 宫颈 / A549 肺腺），**无血液系 / NE-SCLC / EGFR-mut NSCLC 系**（lessons §391）。因此
  **「血液系恶性真和某免疫 bridge 重叠」这个最危险的失败 spike-in 测不到**；只能靠 bridge 准入纪律
  （donor-recurrence + atlas 重算 purity）兜，并记为残余风险。
- **per-line 回收本就 imperfect**：SW620 现行 ref 下仅 36/6580 判 ConfCNV（lessons §381）；spike-in
  recall 是 line-dependent 噪声基线，别把「recall 没掉」读成「各类癌都能回收」。

### Phase E：正式策略迁移

只有 Phase D 通过后，才允许进入生产迁移：

1. 新增或更新 `docs/reference_atlas_strategy_v1.md`，作为 reference 构造合同。
2. 更新 `docs/rare_cell_strategy_v15.md`：明确 rare-cell 分类消费 CNV-first 输出，
   不再把终末 label 当 reference 设计入口。
3. 更新 `docs/pan_leuko_strategy_v5.md`：明确 pan-leuko 终末分类与 reference-facing
   taxonomy 的边界。
4. 更新 `configs/run_config.yaml` 的 pooled ref 路径。
5. 更新 benchmark expectations 和 audit fields。
6. 将本 TODO 移到 `docs/archive/improvement/implemented/`，保留 probe 结果路径。

报告层 taxonomy 迁移（#9，**最后做、风险最高 —— 临床沟通变更而非纯 refactor**）：

- 从 CTC/CHC/CAML/LP-CTC/TEC 强标签迁到 **tiered medical output**：CNV-supported malignant /
  CNV-positive-but-reference-limited / CNV-positive-immune-imprinted-or-artifact / no-convincing-CNV；
  phenotype 作 **secondary**（epithelial-like / NE-like / myeloid-associated / endothelial-like）。
- 必须 **old→new 映射表 + 过渡期双轨展示 + 报告消费方签字**，不静默换词表。
- **无损**：CAML / LP-CTC 等细分**下沉到 secondary phenotype 字段，不删除**。
- tier 措辞（尤其 "CNV-positive but artifact / reference-limited"）须**过临床审**，避免被误读为阳性/对冲。
- golden（分类 CSV + PDF 页数）全变，须带理由重生成。

## 6. 代码改动清单

### 新增

```text
scripts/audit/reference_atlas_audit.R
R/10b_build_reference_atlas_v1.R
configs/probe_reference_atlas_v1_current.yaml
configs/probe_reference_atlas_v1_hard.yaml
configs/probe_reference_atlas_v1_hard_bridge.yaml
docs/reference_atlas_strategy_v1.md            # 仅 promotion 时新增
```

### 修改

```text
R/03_fetch_references.R                        # 后期：写 Reference_* fields
R/05_run_infercnv.R                            # 后期：消费新 ref annot
R/06_infercnv_scoring.R                        # 后期：消费新 lambdas_ref / audit
R/10_build_pooled_wbc_ref.R                    # 可保留为 legacy builder 或被 V1 builder 替代
configs/run_config.yaml                        # promotion 后更新默认 ref paths
configs/benchmark_panel.yaml                   # 如 expectation 变化，同步更新
docs/rare_cell_strategy_v15.md                 # promotion 后同步
docs/pan_leuko_strategy_v5.md                  # promotion 后同步
```

## 7. 不做什么

Reference Atlas V1 不应：

- 直接用 Harmony/scVI corrected expression 跑 InferCNV 或构建 Numbat `lambdas_ref`；
- 把患者样本中新出现的模糊群直接学习成 normal reference；
- 把所有 low-confidence cells 都塞进 bridge ref；
- 为了降低健康假阳而牺牲 spike-in sensitivity 后不记录；
- 同时改 reference、CTC gate、identity axes 和 Numbat 参数；
- 在没有 benchmark 的情况下替换 production pooled ref；
- 把 CNV+ 细胞仅凭 CNV 直接命名为 CTC；
- 用当前 reference 下产生的 `CNV_Z` / `Numbat_p_cnv` / `Numbat_Compartment` 当 bridge 资格的排除门；
- 在等位覆盖不足时用「无失衡」去 rescue 细胞进 reference；
- 把 allele-only 当作通用 reference-light 锚点（它只是 donor ground truth 之外的、需先验证功效的可选补充）。

## 8. 与现有 TODO 的关系

### `potential_gating_bug`

Reference Atlas V1 不替代 hard-anchor / panel-coverage / CNV-only 不升格 CTC
这些保护。它解决的是更上游的 baseline mismatch；`potential_gating_bug`
解决的是 CNV+ 后分型时的强标签纪律。两者应并行，但不要在同一次 probe 中混改。

### `numbat_reference_hca_harmony_stratified_ref_20260520`

本计划吸收该 TODO 的方向：优先测试 stratified pooled ref，而不是直接把 HCA 或
Harmony corrected expression 推成默认。HCA 可作为 probe arm，但不作为 V1 默认目标。

### `pan_leuko_v5_known_caveats`

本计划不复活已经 SUNSET 的 R/03 v5 soft-gate 路线。它只复用 pan-leuko V5 的
identity axes、known caveats 和 chip-aware 经验，重新定义 reference-facing
taxonomy。

## 9. 建议优先级

建议将 Reference Atlas V1 列为 P0/P1 之间的结构性工作。**诊断优先**——别上来就建 atlas：

1. Phase A audit-only：nearest-ref 覆盖审计 + **健康假阳机制图谱**（建议 1/3/8 是同一遍 audit，
   非循环、不影响生产）。
2. **闸门**：机制图谱决定 bridge atlas 值不值——单段免疫主导 → 走 refute、不建 bridge；
   no-near-ref / baseline-mismatch 主导 → 继续建。
3. 仅在闸门支持时做 Phase B 建 atlas → Phase C/D 三臂 probe（独立 out_dir）+ spike-in 按系压力测试，
   不直接改默认 config。
4. 只有三臂 probe 和专项样本都支持时，再进入生产迁移（含报告层 tiered-output 迁移，最后做）。

实现提示：全 10 条审查建议压在四个原语上，当**组件**做、别散在十处——① nearest-ref distance 机器
（原始 / frozen encoder，建议 1/3/6/8）；② per-call 机制 taxonomy（class×mechanism，4/8/9）；
③ spike-in 按系压力测试（7）；④ CNV-first + phenotype-secondary 架构（2/5/9）。

如果 Phase A 发现 bridge groups 无法稳定区分正常谱系交叉状态和已知假阳状态，
则不要强推 hard+bridge ref；退回 hard-only stratified ref，并把 bridge groups
保留为 audit-only。

## 10. Phase A 推理链全账（hypothesis ledger，2026-06-03）

> 本节把 Phase A 这一路**每个猜测 / 验证方法 / 结果（带数字与 artifact）/ 解读 / 状态**逐条
> 摊开，供审。状态标注：**设计选择 / 确认 / 推翻 / 未验证**。脚本：
> `scripts/audit/reference_atlas_phase_a_mechanism_map.R`、
> `scripts/audit/reference_atlas_pooled_ref_offset_diagnostic.R`。
> 数据：`<RES>/_reference_atlas_audit/<ts>/`。

### H0 — 机制归因必须非循环
- **猜测**：不能用"当前 reference 算出的 CNV_Z/p_cnv"判机制（会自证），要用独立信号。
- **验证**：脚本只用 Numbat `segs_consensus` 段落结构 + identity-轴空间 nearest-ref 距离；CNV_Z/p_cnv 仅描述。
- **结果/解读**：这是**设计选择**，非经验发现。它保证后续结论不被有缺陷的 reference 污染。
- **状态：设计选择。**

### H1 — 健康假阳 = 单段 chr11/chr19 Numbat 伪影
- **猜测**：来自 [[project_numbat_refute_investigation]] 先验。
- **验证**：N=2（WBC-20250616-2 / WBC-20251124-1）读 `segs_consensus`。
- **结果**：两样本各单段——chr11 bamp(LLR 19) / chr19。逐字坐实先验。
- **解读**：N=2 上确认。
- **状态：N=2 确认；N=10 部分推翻（见 H4）——"单段"是小样本假象，真相是"免疫染色体表达伪影，单或多段"。**

### H2 — 初版闸门："ATLAS 路径 66%"
- **猜测**：把表达轴假阳归成一个 catch-all 桶 `Expression_Baseline_Mismatch`，算进"atlas 可解"。
- **验证**：拆开这桶看成分（是否 Ref 细胞 / 低质量 / 谱系交叉）。
- **结果**：catch-all 里 **39% 是 Ref_\* 参照细胞、32% 低 RNA** —— 把 QC/校准噪声洗成了"atlas 需求"。
- **解读**：这是**我自己 gate 逻辑的 bug**：模糊大桶导向错误的大投入。
- **状态：自我推翻。** 修成诚实多路拆分。

### H3 — "参照悖论"= in-sample↔pooled-ref 失配（非缺 ref）
- **猜测**：Ref_\*-标签细胞表达-CNV+，可能是 in-sample 与外部 pooled ref 的批次失配。
- **验证**：① 查这 233 细胞 CNV_Z/Numbat；② 查 InferCNV 日志确认是否用外部 pooled ref。
- **结果**：CNV_Z 中位 2.04、**Numbat 0/233 阳性**；日志 `Pooled WBC ref (replace): 807 in-sample Ref_* → Observation; +35128 pooled ref cells` —— 确用外部 pooled ref，in-sample Ref 被降级去比外部基线。
- **解读**：确认 = 批次失配，**不是缺 ref**，bridge 补不了。
- **状态：确认。**

### H4 — 单段检测器漏掉多段免疫伪影，虚高 bridge 天花板
- **猜测**：N=10 里多段样本的 BAF 假阳没被"单段"检测器抓住，泄漏进 bridge-maybe 桶。
- **验证**：看多段样本 `segs_consensus` 状态 + 其 Numbat 阳性细胞落哪个机制。
- **结果**：多段样本段落是 **bamp/amp 落在 chr1/8/9/11/16/17/19/20/22**（chr19 bamp LLR 157）；BAF 细胞确被散进 bridge-maybe。
- **解读**：检测器 bug。改为"BAF 驱动 + 非 whole-genome + 段落全在基因密集免疫染色体（单/多段皆算）"。修后免疫伪影 = 24%。
- **状态：确认 bug 并修复。**

### H5 — `Clean_Residual_NearRef`（31%）是校准、不是 bridge ⭐核心
- **猜测**：这个最大单桶 near-ref、若折进 bridge 天花板会误导；它可能和"参照悖论"是同一机制。
- **验证**：对比四桶的 CNV_Z / Numbat / 距离 / Observation-vs-Ref。
- **结果**：Clean_Residual(CNV_Z 2.63, Numbat 0%, near, 100% Obs) ≈ Pooled_Mismatch(2.50, 0%, near, 100% Ref)；**No_Near_Ref CNV_Z 2.70——并不更高**；Immune(双峰, 100% Numbat+)。
- **解读（杀手证据）**：**CNV_Z 在到参照的距离上是平的**（near 2.6 ≈ far 2.7），且距离 0.00 的 Ref 细胞也显同样 2.5。若 bridge(缺态)驱动，CNV_Z 该随距离上升；它平 → 系统性偏移地板，非覆盖缺口。Clean_Residual + Pooled_Mismatch 是同一校准机制 = **47%**；bridge 真可解 [2%,12%]。
- **状态：确认（多腿证据；但仍是*推断*，非直接实验——见 H7）。**

### H6 — 校准偏移落在基因密集染色体上
- **猜测**（我在对话里提的次级假设，**未写进文档任何 calibration 声明**）。
- **验证**：`reference_atlas_pooled_ref_offset_diagnostic.R` —— per-sample 算"样本 pseudobulk vs pooled ref(剔自身贡献) "逐染色体 log2FC。
- **结果**：**rho(基因数,|偏移|)=−0.44；gene-dense |偏移|0.15 ≤ 其余0.17；各样本最大偏移染色体分散(19/18/21/7/13)。**
- **解读**：**推翻**。但 (a) gene-dense 只属 immune-artifact 桶（对，保留），calibration 从未声称 gene-dense；(b) whole-sample pseudobulk **混了细胞组成**，gene-poor 染色体因基因少中位不稳而排前 → 染色体位置本不可解读。**正面收获**：偏移是 **per-sample 结构化**的 → 支持 internal/sample-matched ref 能归零它。
- **状态：次级假设推翻；副产物（per-sample 结构）确认；染色体定位判为不可解读。**

### H7 — 偏移量级 → CNV_Z 一致 & internal ref 能消假阳
- **猜测**：~0.15 log2/chr 的偏移产生 CNV_Z ~2.5；换 internal ref 偏移归零 → 假阳塌掉。
- **验证**：**尚未做**，且**决定不做**（见 H8）。
- **状态：撤回。internal-ref 重跑是**被文档化的失败模式**，不是干净检验（H8）。**

### H8 — ⚠️ 用户反证 + 已有实证推翻 H5/H7（calibration 头条撤回）
- **触发**：用户指出 internal ref 会让 IFN+/未成熟中性粒被误判恶性，"文档里都有记录"。
- **验证**：读 `pan_leuko_v5_known_caveats.md` §6.3–6.10 + `scripts/qc/investigate_wbc616.R`；查 calibration 桶 ISG + 按样本集中度。
- **结果（决定性）**：
  1. 我的**两个 pilot 样本都是文档化的 HD outlier**：WBC-20250616-2（IFN→chr19 bamp，41.5% Type-I IFN）、WBC-20251124-1（inflammasome/innate→chr19）。
  2. 仓库**已建三层 cell-level refute**：B.3(IFN)、B.5(NLRP3/TLR4 innate)、**B.6(Reference-Confirmed Leukocyte：PanLeuko 确认白细胞→Numbat 伪信号 veto)**，在我两样本抓 **88–90%**。**B.6 那群"无炎症 signature、canonical 白细胞被 Numbat 并进 tumor compartment"的细胞 = 我的 calibration 桶。**
  3. **reference 角度仓库已实测 null**（§6.8 #3：pool-MAD 0.285 > sample-MAD 0.178、跨 donor 反而更宽，多抓 **0 cells**）。
  4. §6.3 line 494：**更干净/更匹配 baseline 暴露更多 IFN 伪信号** → internal/sample-matched ref 会让激活态 completeness 假阳**变多**，不是变少。
  5. 我的 ISG 检查：calibration 桶 ISG 不富集（0.177≈非FP 0.196）——这不是救 calibration，而是§6.8 早记的"多通路、无单一程序能抓"的特征。
- **解读**：**撤回** H5 的"batch-calibration/reference-matching 解法"与 H7 的"internal-ref 决定性检验"。calibration~47% 与免疫簇 24% **同属一个家族**=表达驱动 Numbat 伪影 on 确认二倍体白细胞，**杠杆是 refute（扩展 B.3/B.5/B.6），不是 reference engineering**。
- **状态：撤回 calibration 头条；改判 refute 为头号杠杆。**

### H9 — ⚠️ 用户再反证："pooled ref 没有跨谱系细胞，completeness 没解决"（撤回 bridge ~2%）
- **触发**：用户指出 pooled ref 里**没有**那些"看起来属于多个谱系"的细胞。
- **验证**：读 R/10 选 ref 的过滤条件；试测 calibration 桶的跨谱系程度（identity-轴 margin）。
- **结果**：
  1. R/10（L218-227）确认：ref 只选 **`Class ∈ {Ref_T/B/NK/Mono/Neutrophil}` 确信单谱系标签** 的 diploid 非 doublet 细胞 → **跨谱系/模糊细胞按构造被排除**。用户事实判断成立。
  2. 我的"no-near-ref ~2%"是 **identity-距离**量的；**跨谱系细胞居中（moderate 距离/margin），identity-距离结构上看不见**（H6 已撞过这堵墙）。所以 ~2% 是测量假象。
  3. 跨谱系 margin 试测**无效**（坏指标：非FP 含确信单谱系 Ref 细胞，margin 却 ≈ calibration 桶 → min-max 缩放抹平了，区分不了）。
- **解读（决定性限制）**：**bridge 是 UNMEASURED，不是 small。更根本——本审计结构上无法裁决 bridge**：所有假阳都是对着"已含这些态"的 pooled ref 算的，"ref 缺跨谱系→假阳"无法靠重切同一 run 量化，只能靠"含/不含跨谱系组的 ref 重打分再 diff"的**实验**（= 原计划 Phase B/C）。
- **状态：撤回"bridge ~2%/非杠杆/completeness 已解决"。bridge 待 Phase B/C 实验定量。**

### 认识论小结（修正后，含 H9）

| 结论 | 证据等级 | 备注 |
|---|---|---|
| 头号**可解**杠杆是 **refute**（表达驱动 Numbat 伪影 on 确认白细胞）| **已证**（§6.3–6.10 + 本审计）| 仓库已建 B.3/B.5/B.6 抓 88–90% |
| 管线用外部 pooled ref、in-sample Ref→Observation；ref 排除跨谱系细胞 | **已证**（日志 + R/10）| —— |
| ~~calibration 是头号、解法=sample-matched ref~~ | **已撤回**（H8）| §6.8 reference-swap 实测 null |
| ~~bridge completeness 不是杠杆 / 只 ~2% / 已由 pooled ref 解决~~ | **已撤回**（H9）| identity-距离看不见跨谱系；**本审计无法裁决 bridge** |
| **bridge / 跨谱系 completeness 的真实大小** | **UNMEASURED** | 需 Phase B/C 含/不含跨谱系组 ref 重打分实验 |
| 单段-only / ATLAS-66% / gene-dense-偏移 / internal-ref-决定性检验 | **已推翻/撤回** | —— |

### 仍在场的混杂 / 限制（不藏）
1. **审计的桶是 reference-state-dependent 的**，且部分**重新发现了仓库已映射并解决的现象**（B.3/B.5/B.6）。**当新审计与已有实证冲突，以已有实证为准**——我建 taxonomy 时没把 §6.3–6.10 载入上下文。
2. **N=10 仍 pilot**；阈值是启发式（改它们动桶大小，但不动"refute≫bridge"的定性序）。
3. **免疫染色体白名单是 healthy-audit 专用**：迁移患者样本会把"真肿瘤局限基因密集染色体"误标伪影，须先收紧。
4. **审计的耐用贡献比头条窄**：它确认 bridge-completeness 不是杠杆、并指回 refute——而 refute 正是仓库已经在做的。这是真结果，只是不是"47% calibration"那个。
