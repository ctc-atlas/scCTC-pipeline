# DLD V14b: 稀有细胞分层识别策略（分层 CNV 证据模型 + SCEVAN 表达层重引入）

> **本文地位**：V14b 是在 V14a 完成态基础上的增量策略说明。V14a 的全部内容（LP-CTC 修复、SCLC-P 身份轴、未成熟粒细胞 clone-context 信号）保持不变；V14b 仅改变 CNV 证据层（`§3`）的构建方式和消费规则。
>
> - 读 `docs/rare_cell_strategy_v14a.md` 了解 V14a 完整背景（V14b 继承其全部内容）。
> - 读本文 `§3` 了解 V14b 的核心新增：分层 CNV 证据模型。
> - 详细实施计划见 `.sisyphus/plans/hierarchical-cnv-evidence-model.md`。
> - 来源改进提案已归档至：`docs/archive/improvement/hierarchical_cnv_evidence_model.md`。
> - 本文是**目标策略合同草案**；在代码、配置、audit、benchmark 全部同步前，不应把本文单独视为已上线行为。
>
> **V14b 核心变更摘要**：
>
> | 变更 | 影响通道 | 文件 |
> |---|---|---|
> | SCEVAN 作为表达层辅助工具重新引入（受限 bundle 模式） | CNV 证据构建 | `R/06_infercnv_scoring.R` |
> | 新增分层 CNV 证据字段（`InferCNV_Evidence`, `SCEVAN_Status`, `Expression_CNV_Evidence`, `BAF_CNV_Evidence`, `CNV_Evidence_Class`） | CNV 审计与分类 | `R/06_infercnv_scoring.R`, `R/08_clinical_report.R` |
> | 分级 `z_aneu` 消费规则（classic CTC/LP-CTC/unresolved 使用不同门控）| CTC/LP-CTC/unresolved 门控 | `R/08_clinical_report.R` |
> | **Expression_Only_CNV（双工具一致）** 允许进入强标签 | classic CTC/CTM/LP-CTC 灵敏度提升 | `R/08_clinical_report.R` |
> | **BAF_Only_CNV** 允许进入强标签 | copy-neutral LOH 场景覆盖 | `R/08_clinical_report.R` |
> | `CNV_Verify_Status` 旧字段保留（从新字段派生） | 向后兼容 | `R/06_infercnv_scoring.R` |
> | Benchmark 新增 ~13 个 CNV 分层审计字段 | 回归监控 | `scripts/benchmark_summarize.py`, `configs/benchmark_panel.yaml` |
> | 新增 `docs/cnv_evidence_model.md` 词汇合同 | 文档-代码合同 | `docs/cnv_evidence_model.md` |

---

## 0. V14b 总体原则（在 V14a 三条底线之上）

V14b 完全继承 V14a 的三条底线（§0）。在此之上新增两条：

**4. Numbat BAF 证据仍是正交验证的最高层级**。InferCNV 和 SCEVAN 在同一表达层运行，不能被视为独立证据来源；只有当两者一致时，表达层 CNV 才达到允许进入强标签的最低门槛。

**5. 分层证据必须全程可追溯**。每个细胞的 `CNV_Evidence_Class` 以及各层证据字段必须写入 CSV、审计日志和 benchmark。任何降级路径（SCEVAN 跳过、Numbat 缺失、冲突状态）都必须用显式状态标注，不可静默。

---

## 3. 基因组 CNV 证据与 clone 语义（V14b 完整替换 V14a §3）

> V14a §3 描述了 InferCNV → GMM → Numbat 的三层单路径模型，CNV 最终只写入三态 `CNV_Verify_Status`。V14b 将其替换为分层证据模型。

### 3.1 架构概览

```
Layer 1 (Expression-CNV)
  ├── InferCNV Z-score  →  InferCNV_Evidence  (high / moderate / negative / missing)
  └── SCEVAN (受限 bundle)  →  SCEVAN_Status  (tumor / normal / missing)
         ↓ 融合
  Expression_CNV_Evidence  (high / moderate / negative / missing)

Layer 2 (BAF-CNV)
  └── Numbat p_cnv + compartment  →  BAF_CNV_Evidence  (high / moderate / negative / missing)

Layer 3 (Joint Classification)
  Expression_CNV_Evidence ⊕ BAF_CNV_Evidence  →  CNV_Evidence_Class  (7 种状态)
         ↓ 派生
  CNV_Verify_Status  (向后兼容，3 态)
  分级 z_aneu  (z_aneu_for_classic_ctc / z_aneu_for_lp_ctc / z_aneu_for_unresolved)
```

### 3.2 Layer 1：表达层 CNV 证据

#### 3.2.1 InferCNV 证据分级

InferCNV 仍为第一层表达 CNV 屏蔽，基于 GMM adaptive_z 阈值分级：

```r
InferCNV_Evidence <- case_when(
  is.na(CNV_Z_Score)              ~ "missing",
  CNV_Z_Score >= cnv_strong_z     ~ "high",      # cnv_strong_z = adaptive_z（默认复用 GMM 输出）
  CNV_Z_Score >= cnv_moderate_z   ~ "moderate",  # cnv_moderate_z = 0.5 × adaptive_z（默认）
  TRUE                            ~ "negative"
)
```

#### 3.2.2 SCEVAN 重引入（受限 bundle 模式）

SCEVAN 以**受限 bundle** 模式重新引入，作为 InferCNV 的表达层交叉验证，**不作为独立 CNV 工具**。

**运行规则**：
- 输入：仅 InferCNV suspects（`CNV_Z_Score > adaptive_z`）+ 参照池（`base_cand`，与 Numbat 共用）
- 绝不在全量细胞矩阵上运行
- 最小 suspects 数量：`min_suspect_cells = 20`（低于此阈值跳过）
- 超时保护：通过 `callr::r(timeout=1800)` 子进程隔离（R 原生 `setTimeLimit` 无法中断 C 级代码）

**SCEVAN API 关键事项**（Librarian 调研结论）：
- 使用 `FIXED_NORMAL_CELLS = FALSE`（默认）。**严禁 `TRUE`**：会强制所有非参照细胞为恶性
- `pipelineCNA()` 返回 data.frame，`class` 列（`"tumor"/"normal"/"filtered"`）为最稳定的 per-cell 字段
- SCEVAN 不自动写 CSV，需手动 `write.csv(classDf, ...)`
- 2-way 硬聚类限制：即使 suspects 全为正常细胞，SCEVAN 仍强制分出一个 "tumor" 类 → **必须用 InferCNV 二次校验**

**SCEVAN 结果二次校验**（防止 2-way 聚类假阳性）：
```r
# SCEVAN "tumor" 必须同时有 InferCNV 至少 moderate 才算有效
SCEVAN_valid_tumor <- SCEVAN_Status == "tumor" &
  InferCNV_Evidence %in% c("high", "moderate")
```

**降级状态**（显式，不静默）：

| 场景 | SCEVAN_Status | SCEVAN_Fallback_Reason |
|---|---|---|
| suspects 数 < min_suspect_cells | `"missing"` | `"too_few_suspects"` |
| callr 超时或运行错误 | `"missing"` | `"timeout"` 或错误信息 |
| SCEVAN 输出解析失败 | `"missing"` | `"output_parse_failed"` |
| SCEVAN 未安装 | `"missing"` | `"package_missing"` |
| 正常运行 | `"tumor"/"normal"/"filtered"` | `""` |

#### 3.2.3 表达层 CNV 融合（InferCNV high 绝对下限）

`InferCNV_Evidence = "high"` 要求 Z-score ≥ `max(adaptive_z, infercnv_strong_z)`。`infercnv_strong_z = 2.0`（用户决策 2026-05-02）作为绝对下限，防止 GMM adaptive_z 在低-CNV 样本上收敛到 0.5 以下，导致 WBC 噪声细胞被 SCEVAN 2-way 聚类假阳性提升为双工具一致的 "high"。

#### 3.2.4 表达层 CNV 融合

InferCNV 和 SCEVAN 融合为单一表达层证据：

```r
Expression_CNV_Evidence <- case_when(
  infercnv_high & scevan_valid_tumor           ~ "high",     # 双工具一致（InferCNV high ∩ SCEVAN tumor）
  infercnv_moderate & scevan_valid_tumor       ~ "high",     # moderate InferCNV + SCEVAN 确认
  infercnv_high & !scevan_evaluable            ~ "high",     # SCEVAN 不可评估时，InferCNV high 单独为 high
  infercnv_aneu & !scevan_valid_tumor          ~ "moderate", # InferCNV 有信号但 SCEVAN 不支持
  scevan_valid_tumor & !infercnv_aneu          ~ "moderate", # SCEVAN 支持但 InferCNV 无信号
  infercnv_evaluable | scevan_evaluable        ~ "negative",
  TRUE                                         ~ "missing"
)
```

> **注**：`infercnv_high` = `InferCNV_Evidence == "high"`；`infercnv_aneu` = `InferCNV_Evidence %in% c("high","moderate")`；`scevan_evaluable` = `SCEVAN_Status != "missing"`。

**SCEVAN 缺失或失败时的退化行为**：`Expression_CNV_Evidence` 上限降为 `"moderate"`（无论 InferCNV Z-score 多高）。这确保了"双工具一致"的语义——当 SCEVAN 无法运行时，不满足双阳条件，不允许进入强标签。退化后该细胞仍以 `Expression_Only_CNV`（moderate）进入 unresolved 可见池，不进入 classic CTC/CTM。

### 3.3 Layer 2：BAF-CNV 证据

Numbat 输出转化为 BAF 层证据：

```r
BAF_CNV_Evidence <- case_when(
  !numbat_ran & !numbat_attempted  ~ "missing",   # 无 allele/pileup 数据
  numbat_attempted & !numbat_ran   ~ "missing",   # LLR 过滤无 CNV 输出
  Numbat_p_cnv > p_cnv_high        ~ "high",      # p_cnv_high = 0.9（config）
  Numbat_p_cnv > p_cnv_moderate    ~ "moderate",  # p_cnv_moderate = 0.5（config）
  !is.na(Numbat_p_cnv)             ~ "negative",
  TRUE                             ~ "missing"
)
```

**关键语义**：`"missing"` ≠ `"negative"`。Numbat 未运行（无 BAM）是 missing，Numbat 评估后 p_cnv 低是 negative。

### 3.4 Layer 3：联合 CNV 状态

#### 3.4.1 CNV_Evidence_Class（7 种互斥状态）

使用优先级 case_when 链（绝不用重叠布尔条件）：

```r
CNV_Evidence_Class <- case_when(
  Expression_CNV_Evidence == "high"   & BAF_CNV_Evidence %in% c("high","moderate") ~ "Confident_CNV",
  Expression_CNV_Evidence == "moderate" & BAF_CNV_Evidence %in% c("high","moderate") ~ "Supported_CNV",
  Expression_CNV_Evidence %in% c("high","moderate") & BAF_CNV_Evidence == "negative" ~ "BAF_Refuted_CNV",
  Expression_CNV_Evidence %in% c("high","moderate") & BAF_CNV_Evidence == "missing"  ~ "Expression_Only_CNV",
  Expression_CNV_Evidence %in% c("negative","missing") & BAF_CNV_Evidence %in% c("high","moderate") ~ "BAF_Only_CNV",
  Expression_CNV_Evidence == "negative" & BAF_CNV_Evidence %in% c("negative","missing") ~ "No_CNV_Evidence",
  Expression_CNV_Evidence == "missing"  & BAF_CNV_Evidence %in% c("negative","missing") ~ "No_CNV_Evidence",
  TRUE ~ "CNV_Not_Evaluable"
)
```

| CNV_Evidence_Class | 语义 | 旧字段映射 |
|---|---|---|
| `Confident_CNV` | 表达 high + BAF 有信号 | `Verified_Tumor` |
| `Supported_CNV` | 表达 moderate + BAF 有信号 | `Verified_Tumor` |
| `Expression_Only_CNV` | 表达有信号 + BAF 缺失 | 见 §3.4.2 |
| `BAF_Only_CNV` | BAF 有信号 + 表达无信号 | 见 §3.4.2 |
| `BAF_Refuted_CNV` | 表达有信号 + BAF 明确否决 | `Refuted_Artifact` |
| `No_CNV_Evidence` | 双层均否定 | `Refuted_Artifact` |
| `CNV_Not_Evaluable` | 双层均缺失 | `Not_Evaluated` |

#### 3.4.2 分类消费规则（V14b 用户决策）

> **决策日期：2026-05-02**

**Expression_Only_CNV 进入强标签的条件**：
- `Expression_CNV_Evidence == "high"`（InferCNV ∩ SCEVAN 双工具一致）→ **允许进入** classic CTC/CTM/LP-CTC
- `Expression_CNV_Evidence == "moderate"`（单工具）→ **仅进入** unresolved 可见池，不进强标签

**理由**：两个独立的表达层工具（InferCNV 基于 HMM/envelope，SCEVAN 基于变分分割）在同一 restricted bundle 上均检出 CNV，为 "软正交" 证据；单工具噪声率较高，不足以支撑恶性标签。

**BAF_Only_CNV 进入强标签**：允许。Numbat p_cnv 代表等位频率层面的直接 CNV 证据，在 copy-neutral LOH 或低转录量肿瘤细胞场景下可能是唯一可用信号。

**分级 z_aneu 定义**：

```r
# 经典 CTC/CTM/LP-CTC：Confident + Supported + BAF_Only + Expression_Only(高一致性)
z_aneu_for_classic_ctc <- CNV_Evidence_Class %in% c("Confident_CNV","Supported_CNV","BAF_Only_CNV") |
  (CNV_Evidence_Class == "Expression_Only_CNV" & Expression_CNV_Evidence == "high")

# LP-CTC：同 classic（LP-CTC 额外通过 Numbat_Clone 熔断保护，见 §5.2）
z_aneu_for_lp_ctc <- z_aneu_for_classic_ctc

# Unresolved 可见池：包含单工具 Expression_Only
z_aneu_for_unresolved <- CNV_Evidence_Class %in%
  c("Confident_CNV","Supported_CNV","BAF_Only_CNV","Expression_Only_CNV")

# 主 z_aneu（向后兼容 R/08 现有引用）
z_aneu <- z_aneu_for_classic_ctc
z_dip  <- !z_aneu
```

#### 3.4.3 BAF_Refuted_CNV 的特殊处理

`BAF_Refuted_CNV`（表达 CNV 信号被 Numbat 明确否决）细胞：
- 不进入任何 z_aneu（包括 unresolved）
- 仍写入 `CNV_Evidence_Class` 字段（QC 可见）
- 在 audit 中记录数量（`cnv_class_baf_refuted_n`）
- 在报告中解释为 "expression-CNV signal not confirmed by allele-frequency evidence"
- 常见解释：低复杂度中性粒样 artifact、InferCNV 参照不匹配、cell-cycle/stress 驱动的表达结构

#### 3.4.4 向后兼容派生

`CNV_Verify_Status` 从 `CNV_Evidence_Class` 统一派生，**永不直接赋值**：

```r
CNV_Verify_Status <- case_when(
  CNV_Evidence_Class %in% c("Confident_CNV","Supported_CNV")          ~ "Verified_Tumor",
  CNV_Evidence_Class == "BAF_Only_CNV"                                  ~ "Verified_Tumor",
  CNV_Evidence_Class == "Expression_Only_CNV" & Expression_CNV_Evidence == "high" ~ "Verified_Tumor",
  CNV_Evidence_Class %in% c("BAF_Refuted_CNV","No_CNV_Evidence")       ~ "Refuted_Artifact",
  TRUE                                                                   ~ "Not_Evaluated"
)
```

### 3.5 LP-CTC 的 BAF-missing 场景（Q5 澄清）

BAM 完全缺失 → Numbat 未运行 → 所有细胞 `Numbat_Clone = NA` → LP-CTC 的 clone-context gate（`!is.na(Numbat_Clone)`）物理熔断。此场景下无论 `Expression_Only_CNV` 是否进入 `z_aneu_for_lp_ctc`，LP-CTC 均不会触发。

**结论**：LP-CTC 代码无需因 V14b 做额外改动。LP-CTC 在无 BAM 样本上的灵敏度为零是已知降级行为，应在 audit 字段 `lp_ctc_candidate_no_clone_total` 中体现。

### 3.6 clone 语义（延续 V14a）

V14b 对 clone 语义无改动。V14a §3 中的 clone purity gate、anchor clone 资格、`!is_immature_neu` 排除全部保留。

---

## 10. Audit 字段（V14b 新增，在 V14a §10 基础上追加）

V14b `classification_complete` 在 V14a 字段基础上新增以下字段：

```text
# Layer 1 InferCNV 分级
infercnv_evidence_high_n
infercnv_evidence_moderate_n
infercnv_evidence_negative_n
infercnv_evidence_missing_n

# Layer 1 SCEVAN
scevan_tumor_n
scevan_normal_n
scevan_evaluable_n
scevan_missing_n
scevan_skipped_reason       # 样本级跳过原因（字符串）

# Layer 1 Expression-CNV 融合
expression_cnv_high_n
expression_cnv_moderate_n
expression_cnv_negative_n

# Layer 2 BAF-CNV
baf_cnv_high_n
baf_cnv_moderate_n
baf_cnv_negative_n
baf_cnv_missing_n

# Layer 3 CNV_Evidence_Class 分布
cnv_class_confident_n
cnv_class_supported_n
cnv_class_expr_only_n           # Expression_Only_CNV 全部
cnv_class_expr_only_high_n      # 其中 Expression_CNV_Evidence == "high"（进强标签的部分）
cnv_class_baf_only_n
cnv_class_baf_refuted_n
cnv_class_no_cnv_n
cnv_class_not_evaluable_n

# 分类消费
z_aneu_classic_ctc_n            # z_aneu_for_classic_ctc 细胞数
z_aneu_unresolved_n             # z_aneu_for_unresolved 细胞数（包含单工具 Expr_Only）
lp_ctc_expr_only_cnv_total      # LP-CTC 中 Expression_Only_CNV 细胞数（监控软正交用量）
```

字段语义要点：

| 字段 | 监控意义 |
|---|---|
| `cnv_class_expr_only_high_n` | 健康阴性对照必须为 0（release blocker） |
| `scevan_missing_n` | 高值提示 SCEVAN 频繁跳过，可能影响双工具一致性保障 |
| `cnv_class_baf_refuted_n` | 高值在健康对照上提示 InferCNV 噪声或参照不匹配 |
| `lp_ctc_expr_only_cnv_total` | 监控软正交路径进入 LP-CTC 的比例 |

---

## 11. Benchmark 合同（V14b）

V14b 是分类策略变更，必须通过六样本 benchmark。

### 11.1 零回归要求

在**默认配置**下（所有 V14b 开关打开，但参数与 V14a 等效时），以下字段 delta = 0：

- `ctc_total`, `ctm_total`, `lp_ctc_total`, `caml_total`, `chc_total`
- `cec_total`, `tec_total`, `caf_total`, `unresolved_total`

> 注：V14b 在无 BAM 样本上可能引入 Expression_Only_CNV 路径的计数变化，这不属于回归——需在 benchmark summary 中解释。

### 11.2 健康阴性对照硬约束（release blocker）

```yaml
healthy_negative_hard_ceiling:
  cnv_class_expr_only_high_n: 0    # 双工具一致 Expression_Only 不得出现于健康对照
  cnv_class_confident_n: 0
  cnv_class_supported_n: 0
```

若健康阴性 `cnv_class_expr_only_high_n > 0`，提示 SCEVAN 2-way 聚类在纯正常 suspects bundle 上制造了假双阳，必须在融合逻辑中收紧 `scevan_valid_tumor` 的 InferCNV Z-score 下限。

### 11.3 spike-in 灵敏度

spike-in 样本的 CTC/CTM broad recovery 不得因 V14b 下降。若有下降，必须由 `cnv_class_baf_refuted_n` 或 `cnv_class_no_cnv_n` 的增量解释（说明某些 spike-in 细胞现在被 SCEVAN 额外识别为不一致）。

### 11.4 Rerun 起点

V14b 改动了 `R/06_infercnv_scoring.R`（SCEVAN 运行 + 证据计算）和 `R/08_clinical_report.R`（z_aneu 消费），必须从 `infercnv_score` 步骤重跑：

```bash
bash scripts/run_benchmark.sh --from infercnv_score --label v14b_round1
```

第一轮跑完后，根据实测值在同一 commit 中收紧 expectations，然后运行第二轮：

```bash
bash scripts/run_benchmark.sh --from report --label v14b_round2
```

确认 overall = PASS（或可接受的 WARN）后方可合并。

---

## 风险文档

以下风险经 Metis / Prometheus / Oracle / Librarian / Momus 五轮评审确认，实施前必须知晓：

### P0 风险

**R1：健康阴性对照假阳性（SCEVAN 2-way 聚类）**

SCEVAN 使用硬编码的 2-way 聚类，即使 suspects bundle 中无真正肿瘤细胞，仍会强制切出约 50% "tumor"。若这些假 tumor 细胞同时有 InferCNV high 信号（虽然本身是噪声），会产生假 "高" 一致性，进入强标签。

缓解：
- `compute_expression_cnv()` 中 SCEVAN "tumor" 必须伴随 `InferCNV_Evidence %in% c("high","moderate")` 才算有效（`SCEVAN_valid_tumor`）
- benchmark Phase E 对健康阴性 `cnv_class_expr_only_high_n` 设置 hard ceiling = 0
- 若 hard ceiling 触发，在融合层增加 InferCNV Z-score 绝对值下限保护

**R2：Benchmark 回归（z_aneu 语义漂移）**

V14b 改变了 `z_aneu` 的派生路径（从直接读 `CNV_Verify_Status` 改为读 `CNV_Evidence_Class`）。默认配置下行为必须等价。

缓解：Phase C 实施后运行单样本 `--only infercnv_score` 对比新旧 CSV 的 `CNV_Verify_Status` 列，cell-by-cell 完全一致方可进入 Phase D。

### P1 风险

**R3：SCEVAN 超时无法用 R 原生机制中断**

R 的 `setTimeLimit()` 和 `R.utils::withTimeout()` 无法中断 C 级别代码，SCEVAN 的变分分割核心在 C 层。

缓解：必须用 `callr::r(timeout=1800)` 子进程隔离，超时时 kill 子进程。

**R4：SCEVAN 2-way 聚类对纯正常 bundle 误判**

详见 R1。额外注意：`FIXED_NORMAL_CELLS = TRUE` 会将所有非参照细胞强制标为恶性，绝对禁止使用。

**R5：审计日志断裂**

`classification_complete` 新字段若使用 `%||% 0L` 等处理不一致，会导致 `benchmark_summarize.py` 解析失败。

缓解：所有新 audit 字段在 R/08 中使用防御性 `as.integer(sum(..., na.rm=TRUE))` 赋值；Python 端 missing 字段自动产生 FAIL，可提前发现。

### P2 风险

**R6：SCEVAN 输出文件命名不确定**

SCEVAN 写文件到运行时工作目录，文件名依赖 sample 参数，不固定。

缓解：用 `callr::r(wd=output_dir)` + `list.files(output_dir, pattern="class|cell_call")` 扫描，而非硬编码路径；在 `run_scevan_restricted()` 内手动 `write.csv(classDf, file.path(output_dir, "scevan_cell_calls.csv"))` 固定名称。

**R7：文档代码不同步**

缓解：`docs/cnv_evidence_model.md` 词汇合同与代码中的 `case_when` 链必须 1:1 对应；每个 Phase 验证步骤均包含文档检查。

---

## 与 V14a 的关系

V14b 不修改 V14a 的以下内容：
- Phase 0（CellBender、QC、doublet）
- 身份轴（SCLC-P、Immature_Neu 等）
- LP-CTC clone-context gate（purity、anchor count、`!is_immature_neu`）
- CTC/CTM/mCTC/CAML/CHC/TIC/CEC/TEC/CAF/MDSC/PLA 等非 CNV 门控逻辑
- pan-leukocyte 模型（R/09）
- Python Phase 0 全部代码

V14b 仅改动：
- `R/06_infercnv_scoring.R`：CNV 证据计算部分（新增约 150-200 行，不改已有 InferCNV/Numbat 运行逻辑）
- `R/08_clinical_report.R`：`load_sample_data()` 字段读取 + `z_aneu` 定义 + audit 字段（约 80-100 行改动）
- `configs/run_config.yaml`：新增 `thresholds.cnv_evidence` 块
- `scripts/benchmark_summarize.py`：`_TRACKED_FIELDS` 新增 ~13 个字段
- `configs/benchmark_panel.yaml`：新增 CNV 分层字段 expectations
