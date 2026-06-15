# 恶性检测器注册表 + `R/08` 解耦重构设计文档

**日期：** 2026-05-21
**范围：** `R/08_clinical_report.R`（主），`R/05_run_infercnv.R`、`R/06_infercnv_scoring.R`（检测器层），新增 `R/detectors/`、`R/report/`
**性质：** 设计文档（plan only）。本文不含任何代码改动，作为后续实施的策略合同。
**关联：** `docs/rare_cell_strategy_v14c.md`（V14c 当前基线）、`docs/numbat_integration_design.md`、`docs/archive/improvement/implemented/code_review_20260502.md`、`scope_review_20260504.md`

---

## 0. 动机与目标

### 0.1 用户诉求

1. `R/08_clinical_report.R` 已臃肿（4649 行），需要 code review + 重构方案。
2. **核心**：把"判定恶性细胞"那一层很好地抽象出来，使得 InferCNV / SCEVAN / Numbat / scCAD / kb-python 能作为可插拔检测器，用于仔细分析少量异常细胞。
3. 每样本落盘一张逐细胞 × 逐检测器的证据长表，作为人工复核面。

### 0.2 设计目标

- **解耦两个正交问题**：「这个细胞异常吗」（检测器层）与「它是哪种稀有细胞」（谱系门控层）。
- 新增一个检测器 = 新增一个文件 + 翻一个 `enabled` 开关，**门控层与报告层零改动**。
- 保持 V14c 全部分类行为不变（重构期间逐字节回归）。

---

## 1. 现状诊断（Code Review）

### 1.1 体量

| 文件 | 行数 | 性质 |
|---|---|---|
| `R/08_clinical_report.R` | 4649 | 上帝文件，7 职责混合 |
| `R/09_pan_leuko.R` | 3054 | 第二个上帝文件（本次不动） |
| `R/06_infercnv_scoring.R` | 618 | 唯一抽象较干净的文件——分层 CNV 证据模型 |

### 1.2 `08_clinical_report.R` 结构

| 函数 | 行范围 | 行数 | 阶段 |
|---|---|---|---|
| 文件级 utils + Numbat/veto readers | 1–595 | ~595 | — |
| `load_sample_data` | 603–741 | 138 | Phase 1 |
| `run_v12_classification` | 750–2447 | **1697** | Phase 2 ← 核心问题 |
| `profile_hallmarks` | 2448–2508 | 61 | Phase 3 |
| pseudobulk 5 函数 | 2509–3012 | ~503 | 子模块 |
| `build_report_pdf` | 3013–4297 | **1284** | Phase 4 |
| `generate_report` | 4298–4649 | ~351 | 编排 |

`run_v12_classification` 内部至少 6 个可分离子阶段：CNV 证据消费（758–858）、aMAD 锚点（860–1135）、14 门控分类（1136–1942）、B.3/B.5/B.6 伪 CNV veto（1896–1929）、Phase B 审计、Phase 1 细胞级恶性证据栈（2127–2248）。

### 1.3 问题清单

| 级别 | 问题 |
|---|---|
| P0 | **CNV 检测器接入分散三处**：InferCNV 在 R/05+06，SCEVAN 在 R/06，Numbat 同时在 R/06 与 R/08（`read_numbat_summary`/`read_numbat_cell_calls` 重复读盘）。无统一契约——加 scCAD/kb-python 须同时改 06、08。 |
| P1 | `run_v12_classification` 1697 行单函数；14 门控靠隐式共享中间变量耦合，无法单测。 |
| P1 | R 侧零单元测试（`tests/` 仅覆盖 Python Phase 0）。唯一回归网是 6 样本 benchmark——慢、集成级。 |
| P2 | `build_report_pdf` 1284 行，8 页 PDF 全内联。 |
| P2 | 文档-代码失同步：`R/06` 头部引用的 `docs/cnv_evidence_model.md` 不存在。 |
| P2 | `scope_review_20260504.md` 记录的 `<<-` 残留（S-2 行 3241、S-3 行 2224–2227 RNG 状态）。 |

### 1.4 已有的"半个抽象"——可继承的资产

`R/06` 已是 **检测器 → 逐细胞证据 → 融合** 的雏形：

- `compute_infercnv_evidence()` — InferCNV Z-score → `InferCNV_Evidence ∈ {high, moderate, negative, missing}`
- `run_scevan_restricted()` — SCEVAN 受限 bundle → `SCEVAN_Status`
- `compute_expression_cnv()` — InferCNV + SCEVAN 融合 → `Expression_CNV_Evidence`
- `compute_baf_cnv()` — Numbat → `BAF_CNV_Evidence`
- `compute_cnv_evidence_class()` — 表达轴 × BAF 轴 → `CNV_Evidence_Class`
- `derive_legacy_cnv_fields()` — 派生向后兼容的 `CNV_Verify_Status`

**缺陷**：硬编码恰好 3 个检测器；融合是写死的二维 `case_when`；加第 4/5 个工具须改融合函数本身。本设计把它泛化成 N 检测器注册表。

`R/08:2127–2248` 的 Phase 1 细胞级恶性证据栈也已有正确骨架：A. `CNV_Evidence_Score`、B. `Tumor_Identity_Score`、C. `Blood_Distance_Score`、D. `Anti_Evidence_Score`、E. 综合分、F. tier。其中 **D. Anti_Evidence_Score 正是 kb-python ambient 信号的天然消费点**。

---

## 2. 核心设计：恶性检测器注册表

### 2.1 检测器的两个 kind 与两条消费总线

用户澄清后明确：检测器并非全部回答「肿瘤/正常」。按输出语义分两类：

| kind | 检测器 | 输出语义 | 消费总线 |
|---|---|---|---|
| `expression` | InferCNV、SCEVAN、scCAD | 表达层非整倍体/异常 → tumor/normal | **肿瘤判定融合** |
| `allele` | Numbat | BAF 等位失衡 → tumor/normal + clone | **肿瘤判定融合** |
| `splice` | `splice_ambient` | 可疑细胞内白细胞基因的 spliced/unspliced 比 | **ambient / 反证层** |

> **splice 检测器的角色（用户澄清）**：不是 CNV caller。做 spliced/unspliced 定量，判断可疑细胞里检出的白细胞基因是否为**成熟（spliced）的 ambient 污染**。ambient soup 以成熟 mRNA 为主；unspliced（含内含子）代表细胞自身正在转录。若可疑细胞白细胞基因为 spliced 主导 → 环境污染、非细胞固有 → 强化「该细胞是真肿瘤、非白细胞」的判断。输出喂 `Anti_Evidence_Score` 与 veto 层，**不参与肿瘤判定融合投票**。
>
> **后端**：用户最初提及 kb-python，但 DLD 芯片的三段拼接条码难以表达成 kallisto `-x` 字符串；已选定 **STARsolo Velocyto 模式**（复用已验证条码几何）。检测器逻辑后端无关。**完整设计见 [`claude_detector_splice_ambient_design_20260521.md`](./claude_detector_splice_ambient_design_20260521.md)。**

因此注册表是「一个注册表、两条消费总线」：`expression`+`allele` 进肿瘤融合；`splice` 进 ambient/反证。这正好对应现有 Phase 1 证据栈的 A 子分（CNV 融合）与 D 子分（反证）。

### 2.2 文件布局

新建 `R/detectors/`，`source()` 进流水线：

```
R/detectors/
  contract.R            检测器接口定义 + 公共长表 schema + 校验器
  registry.R            从 config 构建启用检测器列表；run/read 调度
  detector_infercnv.R   迁入 compute_infercnv_evidence + R/05 调用封装
  detector_scevan.R     迁入 run_scevan_restricted
  detector_numbat.R     迁入 read_numbat_summary / read_numbat_cell_calls / compute_baf_cnv
  detector_sccad.R      新增（默认 enabled: false）
  detector_splice.R     新增（默认 enabled: false；kind: splice；后端 STARsolo Velocyto）
  fusion.R              N 检测器融合 → CNV_Evidence_Class；落盘长表
```

### 2.3 检测器接口契约（`contract.R`）

每个检测器是一个 list：

```r
detector <- list(
  name     = "infercnv",                # 唯一标识
  kind     = "expression",              # expression | allele | splice
  enabled  = TRUE,                      # 来自 config
  weight   = 1.0,                       # 融合权重（仅 expression/allele 用）
  requires = c("infercnv_run"),         # 依赖的上游工件 / 字段（见下）
  # 二选一：
  run  = function(ctx) {...},           # 需重计算的检测器（自带 ctx 输入）
  read = function(sample_dir) {...}     # 作为独立流水线步骤已跑完、只读工件
)
```

`ctx`（运行上下文）= `list(sobj, suspects, refs, sample_dir, config, logger)`。

**`requires` 字段**——显式声明检测器依赖的上游工件或字段（如 `splice_ambient` 依赖 `velocyto_matrix`、`numbat` 依赖 `numbat_dir`）。`registry.R` 在注册时预先检查依赖是否就绪，缺失则打 warning 并把该检测器降级为全 `not_evaluated`，而非等运行到一半才靠 `fallback_reason` 事后暴露。**同一机制也用于声明 veto 注册表项的跨步骤数据依赖**（如 B.6 veto 依赖 R/03 写入的 `PanLeuko_Class`，见 §5.1 注 6）。

### 2.4 公共逐细胞长表 schema（所有检测器统一归一）

每个检测器输出一张 data.frame，列固定：

| 列 | 类型 | 含义 |
|---|---|---|
| `cell` | chr | barcode |
| `detector` | chr | 检测器 name |
| `kind` | chr | expression / allele / splice |
| `in_scope` | bool | 该细胞是否在本检测器的评估范围内（见 §2.4.1） |
| `call` | chr | `tumor` / `normal` / `uncertain` / `not_evaluated`（语义由 `in_scope` 消歧） |
| `score` | num [0,1] | 归一化置信度（检测器自定义映射） |
| `tier` | chr | `high` / `moderate` / `negative` / `missing` |
| `n_segments` | int | CNV 段数（无则 NA） |
| `cnv_mb` | num | CNV 覆盖 Mb（无则 NA） |
| `clone_id` | chr | 克隆/亚群 ID（Numbat 等，无则 NA） |
| `aux` | list-col | 检测器特有附加（如 Numbat segs_df、kb 的 unspliced 比） |
| `fallback_reason` | chr | 优雅降级原因（"" 表示正常运行） |

**优雅降级**：检测器未运行（缺 BAM、细胞太少、包缺失）时仍须为候选宇宙每个细胞返回一行，`call = "not_evaluated"`、`tier = "missing"`、`fallback_reason` 填写原因——绝不返回 `NULL` 让下游崩溃（沿用 `read_numbat_summary` 现有的 `0L` 而非 `NA` 纪律）。

`contract.R` 提供 `validate_detector_output(df)` 校验列名/类型/枚举值。

### 2.4.1 `in_scope` 字段（消歧关键）

不同检测器的评估范围不同：InferCNV/SCEVAN/Numbat 跑 suspects+refs 子集；scCAD、kb-python 跑全样本。没有 scope 字段时，「某细胞被某检测器标 `not_evaluated`」会在「不在评估范围」与「评估了但失败/不确定」之间歧义——而 fusion 规则与人工复核都依赖这个区分。

约定：

- `in_scope = FALSE` → 该细胞不在本检测器范围内，`call` 恒为 `not_evaluated`、`tier = "missing"`、`fallback_reason = "out_of_scope"`。
- `in_scope = TRUE` 且 `call = "not_evaluated"` → 在范围内但本次未能评估（检测器失败/降级），`fallback_reason` 填具体原因。
- fusion 只对 `in_scope = TRUE` 的行计票；人工复核 CSV 两类行都保留。

### 2.5 融合（`fusion.R`）

输入：所有启用检测器长表的 `rbind`。输出两部分：

**(a) 逐细胞 `CNV_Evidence_Class`** —— 把现有二维 `case_when` 泛化为 N 检测器规则：
- 仅消费 `kind ∈ {expression, allele}` 的行；
- 可配置融合规则（`fusion.rule`），首版实现 `weighted_concordance`：
  - 按 `weight` 加权统计 `call == "tumor"` 且 `tier ∈ {high, moderate}` 的检测器；
  - `expression` 与 `allele` 两条子轴分别汇总（保留现有「表达轴 / BAF 轴」语义），再合成 class；
  - `fusion.strong_min_detectors`（默认 2）控制进强标签所需的一致检测器数；
- 输出枚举保持 V14c 不变：`Confident_CNV / Supported_CNV / BAF_Only_CNV / Expression_Only_CNV / No_CNV_Evidence / BAF_Refuted_CNV / CNV_Not_Evaluable`。
- `derive_legacy_cnv_fields()` 保留，继续派生 `CNV_Verify_Status` 供 R/08 门控向后兼容。

#### 2.5.1 融合的设计边界：allele 轴当前限于单源

融合**不是真正 N 检测器对称投票**，而是「N 个 expression 检测器折成一条表达轴 + 1 条 allele 轴」。这是 V14c 的策略合同，不能在重构中改动：

- `CNV_Evidence_Class` 的枚举名（`BAF_Only_CNV`、`Expression_Only_CNV`）**直接绑定「表达轴 / BAF 轴」二分**——表达轴可以容纳任意多个 `expression` 检测器，但 **allele 轴当前是 Numbat 单源**。
- 若将来新增第二个 `allele` 类检测器，是否让它对 allele 子轴投票、如何与 Numbat 合票，**属于策略变更**，须走独立的 V14d 策略提案 + 6 样本 benchmark，不在本结构重构范围内。
- `fusion.R` 头部注释须写死这条边界，避免后人误以为加 allele 检测器是「改个 config」。

**(b) 落盘人工复核面**（用户确认要）：`{output}/{sid}/{sid}_malignancy_detector_evidence.csv`
- 即长表本身（含 `splice` 行），每个候选细胞 × 每个检测器一行；
- 谁支持、谁反对、各自 score/tier、降级原因一目了然；
- 这是「逐个仔细分析少量异常细胞」的主复核界面，独立于 PDF。

### 2.6 配置：检测器注册表

`configs/run_config.yaml` 把零散的 `cnv_evidence.{scevan,numbat,infercnv}` 升级为统一注册表（保留旧键一个 deprecation 周期，由 `registry.R` 做兼容映射）：

```yaml
malignancy_detectors:
  infercnv:  { enabled: true,  kind: expression, weight: 1.0,
               strong_z: 4.0, moderate_z: null, pooled_wbc_ref_path: ... }
  scevan:    { enabled: true,  kind: expression, weight: 1.0,
               min_suspect_cells: 20, timeout_minutes: 30, par_cores: 4 }
  numbat:    { enabled: true,  kind: allele,     weight: 1.5,
               p_cnv_high: 0.9, p_cnv_moderate: 0.5, lambdas_ref_path: ... }
  sccad:         { enabled: false, kind: expression, weight: 0.8, ... }
  splice_ambient:{ enabled: false, kind: splice, backend: starsolo_velocyto, ... }
                 # 完整配置见 claude_detector_splice_ambient_design_20260521.md §8
fusion:
  rule: weighted_concordance
  strong_min_detectors: 2
```

**加 scCAD = 写 `detector_sccad.R` + 翻 `enabled: true`。门控层、报告层零改动。**

### 2.7 流水线位置

- 重计算检测器（InferCNV / SCEVAN / Numbat / kb-python）各自作为流水线步骤运行（即现 R/05 / R/06，未来 kb-python 新增一步），各写一份 per-detector 工件到样本目录。
- 融合步骤（R/06 收尾或独立 R 步骤）读所有工件 → 长表 → `CNV_Evidence_Class` + 落盘 CSV。
- **R/08 不再直接读 Numbat**：`read_numbat_*` 从 08 删除，08 只消费融合输出 + 长表。
- `splice_ambient` 的 `splice` 行进入 R/08 的 `Anti_Evidence_Score`（Phase 1 证据栈 D 子分）与 veto 注册表（属 Part B / V14d 策略变更，见 detector_splice 文档 §7）。

---

## 3. `R/08` 自身的拆分

拆为 `R/report/` 下 sourced 模块集；`R/08_clinical_report.R` 退化为 <150 行薄编排层。

```
R/08_clinical_report.R         薄编排 generate_report()
R/report/
  load.R                       load_sample_data (Phase 1)
  classify/
    engine.R                   编排各阶段，持有显式 ClassificationState
    cnv_consumption.R          z_aneu / z_dip 派生 (现 758–858)
    anchors.R                  aMAD 锚点 + 动态阈值 (现 860–1135)
    gates/
      chc_tic.R  caml_pla.R  caf_cf.R  ctc.R  cec_tec.R
      mdsc.R  lp_ctc.R  unresolved.R     每族纯函数 (state) -> 命名逻辑向量
    vetoes.R                   B.3/B.5/B.6 泛化成 veto 注册表
    subtype_assign.R           显式有序优先级赋值 + Phase 1 审计栈
  hallmarks.R                  profile_hallmarks
  pseudobulk.R                 5 个 pseudobulk 函数
  pdf/
    helpers.R                  make_section_title / make_risk_bar / wrap_*
    page1..page8.R             每页一个文件
```

### 3.1 三个关键设计点

1. **显式 `ClassificationState`**：用 environment 或 list 承载 `meta` + 11 轴打分 + 锚点 + 中间 burden 变量。每个门控变成可单测的纯函数 `(state) -> is_xxx 逻辑向量`，替代当前 1697 行里隐式共享的可变命名空间。
2. **veto 注册表**：B.3/B.5/B.6 已天然就绪——三者共享签名 `compute_*_artifact_mask(meta, sobj, sample_dir, base_mask, ...)`、都返回 `$is_artifact`。直接收进 `vetoes.R` 注册表；将来新增伪 CNV veto（含 kb-python ambient veto）只是往注册表加一项。
3. **显式优先级注册表**：现 14 行 `meta$Final_Subtype[is_xxx] <-` 的隐式 "last wins" 改成一张有序优先级表，消除靠书写顺序决定语义的脆弱性。

---

## 4. 实施顺序（增量、benchmark 把关）

6 样本 benchmark 是安全网；每步须 benchmark 中性（`classification_complete` 逐字节一致，或对 delta 给出书面解释）。**用户已选择：先出本设计文档，后续按文档分步实施。**

| 步 | 内容 | 风险 | 回归要求 |
|---|---|---|---|
| **0a** | **RNG / 非确定性审计**：先修 `scope_review_20260504.md` S-3（`08:2224–2227` 直接操作 `.GlobalEnv` 保存/恢复 RNG 状态）与 S-2（`08:3241` error handler 中 `<<-`）；审计 Numbat MCMC、SCEVAN `par_cores=4` 等非确定性来源并固定 seed。**不先做这步，golden 文件会抖动，下游「逐字节一致」失效。** | 中 | benchmark 中性 |
| **0b** | 补 R 侧 characterization 测试：对 6 个 benchmark 样本快照 `classification_complete` + 恶性 CSV 为 golden 文件。比慢 benchmark 更快的重构安全网。 | 无 | — |
| **1** | 纯机械拆分 08 为 `R/report/` sourced 文件集，`source()` 顺序保行为。**拆分后立即跑一次 benchmark，确认逐字节一致后再 commit**——`source()` 顺序、闭包环境、`set.seed` 调用位置任一变动都可能漂移。 | 低 | 逐字节一致（commit 前验证） |
| **2** | 抽出 `R/detectors/`：SCEVAN/Numbat/InferCNV 读取+打分迁入；定义统一长表 schema；R/06 收尾为融合步骤；08 消费融合输出。 | 中 | 逐字节一致 |
| **3** | 融合泛化为 N 检测器 + 配置注册表；落盘 `{sid}_malignancy_detector_evidence.csv`。 | 中 | 当前 3 检测器下逐字节一致 |
| **4a** | 新能力（轻）：加 `detector_sccad.R`，R-only，默认 `enabled: false`。 | 低 | 默认关闭 → benchmark 不变；开启后单独验证 |
| **4b** | 新能力（重）：加 `detector_splice.R` —— STARsolo 增 `Velocyto` feature + 现有样本重跑 BAM + 控制台校准。**结构层（Part A，4b-1~4b-4）属本重构、benchmark 中性；消费进 `Anti_Evidence_Score`/veto（Part B / 4b-5）属策略变更，单独立 V14d。** 完整子步骤见 [`claude_detector_splice_ambient_design_20260521.md`](./claude_detector_splice_ambient_design_20260521.md) §10。 | 中 | Part A 分类 benchmark 中性；Part B 策略变更级 |
| **5** | 拆分类引擎为 `gates/` + `vetoes.R` 注册表 + 显式优先级表。**风险最高，放最后**，靠 step 0b golden 测试兜底。 | 高 | 逐字节一致 |
| **6** | 拆 `build_report_pdf` 为每页一文件。 | 低 | PDF 视觉核对 |

每步独立可交付、独立 benchmark 门禁。

---

## 5. 风险与缓解

| 风险 | 缓解 |
|---|---|
| 1697 行引擎拆分引入隐性行为改变 | step 0b golden 测试 + step 5 放最后；每步 benchmark |
| 检测器长表 schema 设计不足以容纳未来工具 | `aux` list-col 兜底检测器特有字段；`kind` 可扩展 |
| 旧 config 键失效破坏现网 yaml | `registry.R` 保留旧 `cnv_evidence.*` 键一个 deprecation 周期并打 warning |
| `R/06` 引用的 `docs/cnv_evidence_model.md` 缺失 | 本重构落地时补写该文档，或更新 06 头部引用本文档 |
| benchmark 慢，迭代成本高 | step 0b 的 golden 文件提供秒级回归 |

### 5.1 advisor 复核补充注记

5. **splice 检测器接入分两段。** 结构层（`detector_splice.R` 产长表 + 落盘 + 审计字段，Part A）对分类 benchmark 中性，属本重构。但把 `splice` 信号消费进 `Anti_Evidence_Score`（现 `R/08:2205`：`0.5*is_dbl + 0.3*has_hema_imprint + 0.5*is_immature_neu`）会改变该公式 —— 按 skill 规则 23 属 classification-strategy 变更（Part B），须单独立 V14d 提案、走 6 样本 benchmark 并更新 `benchmark_expectations`。详见 detector_splice 文档 §7。

6. **B.6 veto 的跨步骤数据契约。** `compute_panleuko_ref_confirmed_mask` 读取 R/03 写入的 `PanLeuko_Class`。迁入 `vetoes.R` 注册表时须保留这条 R/03 → R/08 的跨步骤依赖；用 §2.3 的 `requires` 机制统一声明 veto 项消费的上游字段，注册时预检，避免拆分后断链。

---

## 6. 待确认 / 后续

- ✅ splice 检测器已细化为独立设计文档 [`claude_detector_splice_ambient_design_20260521.md`](./claude_detector_splice_ambient_design_20260521.md)（后端定为 STARsolo Velocyto）。
- `R/09_pan_leuko.R`（3054 行）同为上帝文件，本次不在范围内，建议后续比照本方案单独立项。
- 实施每一步须按 `dld-scrna-analysis` skill 规则 20/21/23：记录策略变更审计、docs-code 同步、benchmark 回归。

---

## 附：与 V14c 的关系

本重构**不改变任何 V14c 分类策略**（门控逻辑、aMAD 阈值、CNV 证据语义、Final_Subtype 枚举均不变）。它是纯结构重构 + 检测器层可扩展性增强。V14c 仍是当前策略基线；本文档是其实现层的重构合同。
