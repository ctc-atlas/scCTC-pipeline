# 恶性检测器注册表重构设计文档（OpenCode V1.1）

**日期：** 2026-05-22（V1.1，三轮 Oracle × Librarian 讨论后修订）
**前版：** V1.0 2026-05-21
**作者：** OpenCode / Sisyphus
**性质：** 主设计文档（plan only）。不含代码改动，作为后续实施的策略合同。
**与 claude 设计的关系：** 独立重写，纠正了三处架构错误（§0.2）。代码模板见 [`malignancy_detector_code_reference_opencode_20260521.md`](./malignancy_detector_code_reference_opencode_20260521.md)。
**关联：** `docs/rare_cell_strategy_v15.md`、[`claude_malignancy_detector_registry_refactor_plan_20260521.md`](../sunset/claude_malignancy_detector_registry_refactor_plan_20260521.md)、[`claude_detector_splice_ambient_design_20260521.md`](../sunset/claude_detector_splice_ambient_design_20260521.md)

---

## 0. 动机与目标

### 0.1 用户诉求

1. `R/08_clinical_report.R` 已臃肿（4649 行），需要重构方案。
2. **核心**：把"判定恶性细胞"那一层抽象出来，使得 InferCNV / SCEVAN / Numbat / scCAD / splice-ambient 能作为可插拔检测器，用于仔细分析少量异常细胞。
3. 每样本落盘一张逐细胞 × 逐检测器的证据长表，作为人工复核面。

### 0.2 与 claude 设计的核心差异（三处架构纠错）

| 编号 | claude 设计 | 本设计 | 原因 |
|---|---|---|---|
| **E1** | scCAD 放进 `kind: expression`，参与 `CNV_Evidence_Class` 融合 | scCAD 放进 `kind: wbc_similarity`，**不参与** CNV 融合 | scCAD 是转录组异常/WBC 相似性工具，不是 CNV caller；参与融合会通过 z_aneu 改变所有 14 个门控 = 策略变更 |
| **E2** | ClassificationState "environment 或 list" | **明确只用 list**，禁止 environment | R environment 引用语义会破坏门控函数的纯函数性质 |
| **E3** | Step 1（机械拆分）标为"低风险" | 标为**中高风险** | `build_report_pdf` 的 `list2env(cls, environment())`（L3023）隐式注入 120+ 变量，机械拆分对 source 作用域敏感 |

**勘误（V1.1 自查，2026-05-22）**：V1.0 曾把 `<<-`（L4638）与 `.GlobalEnv` RNG（L3442–3456）列为"非确定性 P0"，并据此引用行号质疑 claude 设计。经 `grep` 核实，**这两处都不构成非确定性**——详见 §1.2 与 §9 Step 0a 的修订。对 claude 设计的"纠错"应以同一证据标准自我约束：E1 是对 scCAD *未来归类* 的主张分歧（scCAD 当前未接入代码，对 V14c 回归零风险，见 §13）、E2 是数据结构选择、E3 是风险评级分歧，三者均成立；但不应附带未经核实的"行号错误"指控。

**勘误²（V1.2，2026-05-22）**：上面 V1.1 把 Step 0a 整个"取消"是**错的**。"R/08 无 RNG 非确定性"这一结论本身仍成立，但 V1.0 与 V1.1 都只盯着 R/08、漏查了 R/06。Step 1 基准重跑后 golden 回归网**实测**发现 R/06 的 `_final_malignant_barcodes.csv` 逐次重跑漂移：① `base_cand` 参照池用未播种的 `sample()` 构建 → 参照集成员漂移；② SCEVAN `pipelineCNA` 并行矩阵运算存在浮点归约序非确定性（`set.seed` / `par_cores=1` 实测均无法消除）。Step 0a 据此**复活并重新瞄准 R/06**（非 R/08），已实现并端到端验证 —— 见 §1.2、§9 Step 0a。教训：非确定性诊断必须落到"实测重跑 + diff"，靠读代码 grep 会漏掉第三方包内部和子进程里的随机性。

### 0.3 设计目标

- 解耦三个正交问题：「基因组异常吗」（CNV）、「转录组上像哪种 WBC 亚型」（WBC 相似性）、「它是哪种稀有细胞」（谱系门控）。
- V14c 分类行为不变（重构期间逐字节回归）。
- 新增一个检测器 = 新增一个文件 + 翻一个 `enabled` 开关。

---

## 1. 现状诊断

### 1.1 体量

| 文件 | 行数 | 性质 |
|---|---|---|
| `R/08_clinical_report.R` | 4649 | 上帝文件，7 职责混合 |
| `R/09_pan_leuko.R` | 3054 | 第二个上帝文件（本次不动） |
| `R/06_infercnv_scoring.R` | 618 | 已有分层 CNV 证据模型雏形 |

### 1.2 问题清单

| 级别 | 问题 |
|---|---|
| P0 | CNV 检测器接入分散：Numbat 在 R/06 与 R/08 均重复读盘（5-6 处）。 |
| ~~P0~~ | ~~`<<-`（L4638）与 `.GlobalEnv` RNG（L3442–3455）造成非确定性~~ —— **V1.1 撤回**。核实结论：① L3442–3456 已是确定性种子（`caml_seed <- sum(utf8ToInt(sid)) + length(caml_bcs)`）+ `on.exit` 隔离 `.Random.seed`，注释明写 "Deterministic tie-break"，等价于手写 `withr::with_seed()`；② L4638 `<<-` 是带注释的样本失败累加器，行为确定性；③ L3545 `set.seed(42)` 位于 `if (FALSE && …)` 死代码块内。**R/08 现状不存在 RNG 非确定性。** |
| P0 | **R/06 SCEVAN/Numbat 不可复现**（V1.2，golden 回归网实测）：`base_cand` 参照池未播种 + SCEVAN `pipelineCNA` 并行浮点归约序非确定 → `_final_malignant_barcodes.csv` 逐次漂移，使重构"逐字节一致"无法验证。**已修复**（Step 0a，见 §9）。 |
| P1 | `run_v12_classification` 1697 行单函数；14 门控靠隐式共享变量耦合，无法单测。 |
| P1 | R 侧零单元测试，唯一回归网是慢速集成 benchmark。 |
| P2 | `build_report_pdf` 1284 行，通过 `list2env(cls)` 隐式注入 120+ 变量。 |

### 1.3 可继承资产

`R/06` 的 `compute_infercnv_evidence`、`compute_baf_cnv`、`compute_cnv_evidence_class` 等函数已有检测器雏形，直接迁入 `R/detectors/`，不推倒重来。

---

## 2. 核心设计：五类 kind + 两层融合

### 2.1 五类 kind

| kind | 检测器 | 输出语义 | 消费目标 | 阶段 |
|---|---|---|---|---|
| `cnv_expression` | InferCNV、SCEVAN | 表达层 CNV 负担 → tumor/normal | **CNV 融合层** → `CNV_Evidence_Class` | V14c |
| `cnv_allele` | Numbat | BAF 等位失衡 → tumor/normal + clone | **CNV 融合层** → `CNV_Evidence_Class` | V14c |
| `wbc_similarity` | 31-WBC IF ensemble | 可疑细胞与已知 WBC 亚型的转录组相似性 | **反证层** → `WBC_Similarity_Score`（shadow V14c，activated V14d） | V14c shadow |
| `splice` | splice_ambient + scCDC | WBC 标志物 spliced/unspliced ratio → ambient vs 内源转录 | **反证层** → `Genuine_Hema_Transcription_Score`（shadow V14c） | V14c shadow |
| `cnv_anomaly` | scCAD（如后续启用） | 转录组异常候选（非 CNV，作为次要辅助） | `Transcriptome_Anomaly_Score`（shadow V14c，如启用） | 实验性 |

**核心原则**：`cnv_expression` 和 `cnv_allele` 回答「基因组有无非整倍体」；`wbc_similarity` 回答「可疑细胞有多像健康 WBC，是否应削弱恶性判断」；`splice` 回答「可疑细胞内 WBC 标志物是细胞自身转录的还是 ambient 污染」。三个问题正交，不混入同一融合函数。

### 2.2 两层融合架构

```
Layer 1（CNV 融合）— V14c 正式
  input:  cell_evidence_long WHERE kind IN ('cnv_expression', 'cnv_allele')
  output: CNV_Evidence_Class（V14c 枚举不变）

Layer 2（反证 Shadow 层）— V14c shadow，V14d 激活
  input:  cell_evidence_long WHERE kind IN ('wbc_similarity', 'splice')
  output（V14c shadow columns，不影响 Final_Subtype）：
    WBC_Similarity_Score          [0,1]，越高越像 WBC
    WBC_Outlier_Consensus         bool，31 模型共识判断是否离群
    Genuine_Hema_Transcription_Score  [0,1]，WBC marker unspliced fraction
    Ambient_Hema_Imprint_Score    [0,1]，WBC marker spliced（ambient）fraction
```

**V14c 当前 `Anti_Evidence_Score` 公式不变**：
```
Anti_Evidence_Score = 0.5*is_dbl + 0.3*has_hema_imprint + 0.5*is_immature_neu
```

**V14d 候选公式**（策略变更，须 benchmark + V14d 提案）：
```
Adjusted_Hema_Imprint = has_hema_imprint * Genuine_Hema_Transcription_Score
Anti_Evidence_Score_V14d =
  0.5*is_dbl + 0.3*Adjusted_Hema_Imprint + 0.5*is_immature_neu + w_wbc*WBC_Similarity_Score
```

### 2.3 WBC Similarity Detector（31 模型 ensemble）

**用途**：对已初步识别为"可疑恶性"的细胞，评估它与健康 WBC 亚型（未成熟中性粒细胞、炎症激活单核细胞等）的转录组相似性。这是**反证/排除工具**——相似性高意味着该候选可能是误捕的 WBC，不是恶性肿瘤细胞。

**训练数据**：31 个健康纯 WBC 样本（15 个 WBC-* + 16 个 RM26 健康人样本），不含患者 CTC、spike-in、RM 患者样本，防止训练集混入肿瘤细胞。具体清单已落盘 [`configs/wbc_similarity_training_samples.yaml`](../../../../configs/wbc_similarity_training_samples.yaml)（V1.1 据 `run_config_all_samples_20260505.yaml` 的 `disease:` 字段核查）。其中 RM260323-2/-4、RM260324-2/-4 在 config 中标注 `disease: Unknown`，经确认为「健康人5–8」同批配对 aliquot，已归类为健康纯 WBC。芯片型号混杂（Q115/Q6）尚未分层，列为该清单的待核实 caveat。

**架构**：
```
[Python 端 python/03b_wbc_similarity.py]
  1. 读 31 个健康 WBC 样本的 adata
  2. 生成 WBC subtype-discriminative gene set（来自各样本 scCAD remain_degs_list 的 union 或高频基因）
  3. 对每个样本 fit IsolationForest(n_estimators=100, n_jobs=-1)
  4. 对当前样本所有细胞（含可疑恶性细胞）score_samples
  5. 输出：31 个分数 + 共识统计 → 写入 adata.obs

[桥接：python/04_bridge.py 不变]
  → adata.obs 包含的 WBC_Similarity_* 列自动进入 metadata.csv

[R 端 R/detectors/detector_wbc_similarity.R]
  只读取 meta 中已有列，不训练、不打分、不用 reticulate
```

**重要约束**：
- `WBC_Similarity_Score` 高（像 WBC）→ 增强 Anti_Evidence → 质疑是否误捕 WBC
- `WBC_Similarity_Score` 低（不像 WBC）→ 仅削弱 WBC 反证，**不代表恶性**，不能提高 `Tumor_Identity_Score`
- IsolationForest `score_samples` 方向：越高越像 inlier（WBC），这一方向必须在 manifest 里写死并在健康 WBC 样本上做 sanity check

**模型产物位置**：

```
/path/to/scRNA-results/.wbc_similarity_ref/<version_tag>/
  manifest.yaml          # 训练样本 + 基因集 + sklearn版本 + score方向
  gene_set.txt           # 固定基因集
  gene_set_hash.txt      # MD5（invalidation 用）
  calibration_summary.csv
  models/
    <sid1>.joblib
    ...
```

模型预训练一次缓存，不每次分析重训。gene_set 版本变化时 hash 不一致，需重训。

**scCAD 的新角色**：scCAD 不再作为直接的恶性证据来源。其 `remain_degs_list` 输出用于构建 WBC similarity gene set，作为 `detector_wbc_similarity.R` 的上游 gene set 来源之一。scCAD 的 cluster-level anomaly score 只在需要单独探索时使用，不进入 V14c 的任何分类公式。

### 2.4 Splice Ambient Detector（两阶段）

**用途**：对可疑恶性细胞内检测到的 WBC 标志物（CD45/PTPRC、CD3D、LYZ、MPO 等），判断它们是该细胞自身主动转录的（genuine expression → 可能是 hybrid 或误捕 WBC），还是来自 ambient RNA 污染（spliced 成熟 mRNA → 可削弱 hema_imprint）。

**生物学依据**：ambient RNA 主要来自破裂细胞的胞浆 mature mRNA（已剪接）；细胞自身主动转录会产生 unspliced pre-mRNA。因此：
- per-gene unspliced fraction 高 → 该细胞在主动转录这个基因 → 可能是真实 WBC 表达
- per-gene unspliced fraction ≈ 0（几乎全 spliced）→ 更可能是 ambient 污染

**来源**：DropletQC (Muskovic & Powell 2021, doi:10.1186/s13059-021-02547-0) 在细胞级别确认了这一原理；本 detector 将其扩展到基因级别。此 per-gene per-cell 指标目前无公开先例，是本管线的新提案，文档中明确标注。

**两阶段实现**：

```
[阶段 1] scCDC (Genome Biology 2024, doi:10.1186/s13059-024-03284-w)
  输入：raw counts Seurat 对象 + cluster labels（在 CellBender 之前跑）
  输出：per-gene × per-cluster entropy divergence → WBC marker ambient-prone ranking
  用途：识别本样本内哪些 WBC marker 基因整体 ambient 嫌疑高
  定位：gene-list generator，不做 per-cell 判断

[阶段 2] STARsolo Velocyto
  输入：FASTQ 重比对（加 --soloFeatures Gene GeneFull_Ex50pAS Velocyto）
  输出：per-cell per-gene spliced/unspliced/ambiguous 矩阵
  计算：对阶段 1 筛出的嫌疑 WBC marker 基因：
    Genuine_Hema_Transcription_Score(cell, gene) = unspliced / (spliced + unspliced)
```

**STARsolo V3 配置**（已验证）：
```bash
--soloFeatures Gene GeneFull_Ex50pAS Velocyto
--soloAdapterSequence NNNNNNNNNACGATGNNNNNNNNNCATAGT
--soloCBposition 2_0_2_8 2_15_2_23 3_1_3_9
```

BAM 内容不变，只新增 `Solo.out/Velocyto/raw/` 下三个矩阵。**必须先完成 4b-0 阻塞验证**（1 个 xingeyuan V3 + 1 个 dapu 样本）再批量重跑。不使用 kb-python（无法处理新格元 V3 barcode geometry）。

**低 UMI 保护**：对 `spliced + unspliced < min_splice_total_umi`（配置化，不硬编码）的 gene-cell pair 输出 `insufficient_umi`，不强行解释为 ambient 或 genuine。

### 2.5 权重校准原则

`WBC_Similarity_Score` 和 `Genuine_Hema_Transcription_Score` 在 V14c 下 weight=0，作为 shadow evidence columns 存在。V14d 权重通过以下方式校准（参考 ikarus/scMalignantFinder 的 LR 校准方法）：
- Ground truth：健康对照（纯 WBC，应为全阴性）+ spike-in（已知肿瘤细胞系，应被检出）
- 方法：以各证据分量为 feature，fit Logistic Regression，coefficients 即校准权重

---

## 3. 文件布局

### 3.1 新增 `R/detectors/`

```
R/detectors/
  contract.R              检测器接口 + 公共长表 schema + status 枚举 + 校验器
  registry.R              从 config 构建检测器列表；read 调度；依赖预检
  detector_infercnv.R     迁入 compute_infercnv_evidence
  detector_scevan.R       迁入 run_scevan_restricted
  detector_numbat.R       迁入 read_numbat_summary / read_numbat_cell_calls
  detector_wbc_similarity.R  新增：读取 WBC_Similarity_* meta 列（不训练、不打分）
  detector_sccad.R        新增：读取 scCAD remain_degs_list（gene-set 来源，非分类来源）
  detector_splice.R       新增：读取 scCDC gene ranking + Velocyto spliced/unspliced
  fusion_cnv.R            Layer 1：cnv_expression + cnv_allele → CNV_Evidence_Class
  fusion_anti.R           Layer 2：wbc_similarity + splice → shadow anti-evidence columns
```

**所有检测器只有 `read` slot，无 `run` slot**。重计算在各自独立 pipeline step 完成，`R/detectors/` 只读取、标准化、校验工件。

### 3.2 新增 Python 步骤

```
python/03b_wbc_similarity.py    训练 31 个 WBC IF 模型 + 打分 → 写入 adata.obs
python/04_bridge.py             不变，自动携带 adata.obs 中的 WBC_Similarity_* 列
```

### 3.3 新增 `R/report/`

```
R/08_clinical_report.R         退化为 <150 行薄编排层
R/report/
  load.R                       load_sample_data（Phase 1）
  classify/
    engine.R                   编排各阶段，持有 ClassificationState
    cnv_consumption.R          z_aneu / z_dip 派生
    anchors.R                  aMAD 锚点 + 动态阈值
    gates/
      chc_tic.R  caml_pla.R  caf_cf.R  ctc.R  cec_tec.R
      mdsc.R  lp_ctc.R  unresolved.R
    vetoes.R                   B.3/B.5/B.6 + veto 注册表
    subtype_assign.R           显式有序优先级表 + Final_Subtype 赋值
  hallmarks.R
  pseudobulk.R
  shared_thresholds.R          R/08 和 R/09 共享 aMAD/neutrophil/category-order helper
  pdf/ helpers.R  page1.R..page8.R
```

---

## 4. 检测器接口契约

### 4.1 检测器 list 结构（无 `run` slot）

```r
detector <- list(
  name     = "numbat",
  kind     = "cnv_allele",       # cnv_expression|cnv_allele|wbc_similarity|splice|cnv_anomaly
  enabled  = TRUE,
  weight   = 1.5,                # 融合权重（仅 cnv_* kind 有意义）
  requires = c("numbat_dir"),    # 依赖预检
  read     = function(sample_dir) {...}
)
# ctx = list(sample_dir, meta, config, logger)
# 不含 sobj — detectors 只读打分/工件，不消费原始 counts
```

### 4.2 公共长表 schema

| 列 | 类型 | 含义 |
|---|---|---|
| `cell` | chr | barcode |
| `detector` | chr | 检测器 name |
| `kind` | chr | `cnv_expression`/`cnv_allele`/`wbc_similarity`/`splice`/`cnv_anomaly` |
| `in_scope` | bool | 该细胞是否在评估范围内 |
| `call` | chr | `tumor`/`normal`/`uncertain`/`not_evaluated` |
| `score` | num [0,1] | 归一化置信度 |
| `tier` | chr | `high`/`moderate`/`low`/`negative`/`missing` |
| `n_segments` | int | CNV 段数（NA 表示不适用） |
| `cnv_mb` | num | CNV 覆盖 Mb（NA 表示不适用） |
| `clone_id` | chr | 克隆 ID（Numbat，NA 表示不适用） |
| `status` | chr | `disabled`/`missing_artifact`/`failed`/`no_call`/`evaluated` |
| `source_artifact` | chr | 工件文件路径（provenance） |
| `params_hash` | chr | config 关键参数 MD5 |
| `fallback_reason` | chr | 降级原因 |
| `aux` | list-col | 检测器特有附加字段（CSV 落盘前转 aux_json） |

**`status` 五态**：`disabled`（config 关闭）/ `missing_artifact`（工件不存在）/ `failed`（解析失败）/ `no_call`（不在评估范围）/ `evaluated`（正常评估）

**fusion 只对 `in_scope=TRUE AND status="evaluated"` 的行计票**。

---

## 5. ClassificationState（冻结 list）

### 5.1 结构

```r
make_classification_state <- function(meta, scores, thresholds, evidence, config) {
  derived <- precompute_derived(meta, evidence, config)
  list(
    meta       = meta,       # 只读 data.frame（含 CNV 列 + WBC_Similarity_* shadow 列）
    scores     = scores,     # 11 轴 UCell 分数
    thresholds = thresholds, # aMAD 派生动态阈值
    evidence   = evidence,   # cell_evidence_long（只读）
    config     = config,
    derived    = derived     # 预计算重度查询
  )
}
```

**明确禁止 environment**：R environment 是引用语义（mutable by reference），破坏门控纯函数性质。参考 scGate 的 `bplapply + Reduce(cbind, preds)` 模式。

### 5.2 门控函数规范

```r
# gate_xxx(cs) -> named list of logical vectors
# 严格禁止：修改 cs 字段、I/O 操作、读全局变量
gate_ctc <- function(cs) {
  list(
    is_ctc_naked   = cs$derived$z_aneu & cs$thresholds$i_epi_high &
                     !cs$derived$is_dbl & !cs$derived$any_leuko,
    is_ctc_cloaked = cs$derived$z_aneu & cs$thresholds$i_epi_high &
                     cs$derived$i_plt_low & !cs$derived$any_leuko
  )
}
```

---

## 6. 显式映射链（A → I）

```
[A] pipeline steps（R/05、R/06、python/03b_wbc_similarity.py、R/07b_sccad.R 等）
    → 各自写工件/scores 到磁盘/adata.obs
    ↓
[B] python/04_bridge.py（不变）
    → metadata.csv 自动携带 WBC_Similarity_* 列
    ↓
[C] R/detectors/registry.R：read_artifacts() → cell_evidence_long
    validate + status 枚举校验
    ↓
[D] R/detectors/fusion_cnv.R：Layer 1 → CNV_Evidence_Class
    R/detectors/fusion_anti.R：Layer 2 → WBC_Similarity_Score（shadow）
                                        + Genuine_Hema_Transcription_Score（shadow）
    ↓
[E] writeback_to_meta()：
    meta$CNV_Evidence_Class ← fusion Layer 1
    meta$WBC_Similarity_Score ← shadow（weight=0，不进公式）
    meta$Genuine_Hema_Transcription_Score ← shadow（weight=0，不进公式）
    ↓
[F] make_classification_state(meta, scores, thresholds, evidence, config)
    → z_aneu 从 meta$CNV_Evidence_Class 派生（现有逻辑不变）
    ↓
[G] run_all_gates(cs) → gate_results
    ↓
[H] apply_vetoes(cs, gate_results) → B.3/B.5/B.6
    ↓
[I] assign_final_subtype(gate_results) → Final_Subtype
    ↓
[J] Phase 1 audit stack（含 shadow columns 写入）+ PDF
```

**步骤 E→F 是 z_aneu 的唯一来源**。`wbc_similarity` 和 `splice` kind 的输出永远不进入 `CNV_Evidence_Class`，永远不影响 `z_aneu`，永远不影响门控逻辑（V14c 阶段）。

---

## 7. 融合设计

### 7.1 Layer 1：CNV 融合（同 V1.0，不变）

```yaml
fusion:
  cnv_expression:
    strong_min_detectors: 2
    scevan_absent_fallback: "downgrade"
  cnv_allele:
    single_source_boundary: true   # allele 轴限于 Numbat 单源（策略边界）
```

SCEVAN 缺失时：InferCNV single-high → expression_axis = `moderate`，不是 `high`。

### 7.2 Layer 2：反证 Shadow 融合

```r
# R/detectors/fusion_anti.R

compute_anti_evidence_shadow <- function(evidence_long, meta, config) {
  # wbc_similarity kind → WBC_Similarity_Score（per-cell，越高越像 WBC）
  # splice kind       → Genuine_Hema_Transcription_Score（per-gene-cell unspliced fraction 均值）
  # V14c：只输出 shadow columns，不改变 Anti_Evidence_Score 公式
  # V14d：Adjusted_Hema_Imprint = has_hema_imprint * Genuine_Hema_Transcription_Score

  wbc_ev <- evidence_long[evidence_long$kind == "wbc_similarity" &
                           evidence_long$status == "evaluated", ]
  splice_ev <- evidence_long[evidence_long$kind == "splice" &
                              evidence_long$status == "evaluated", ]

  list(
    WBC_Similarity_Score           = compute_wbc_similarity(wbc_ev),
    WBC_Outlier_Consensus          = compute_wbc_consensus(wbc_ev),
    Genuine_Hema_Transcription_Score = compute_splice_genuine(splice_ev, config),
    Ambient_Hema_Imprint_Score     = compute_splice_ambient(splice_ev, config)
  )
}
```

---

## 8. 配置结构

```yaml
malignancy_detectors:
  infercnv:
    kind: cnv_expression
    weight: 1.0
    enabled: true
    strong_z: 4.0
    pooled_wbc_ref_path: /path/to/scRNA-results/.pooled_wbc_ref/pooled_wbc_counts.rds

  scevan:
    kind: cnv_expression
    weight: 1.0
    enabled: true
    min_suspect_cells: 20
    timeout_minutes: 30

  numbat:
    kind: cnv_allele
    weight: 1.5
    enabled: true
    lambdas_ref_path: /path/to/scRNA-results/.pooled_wbc_ref/lambdas_ref_pooled_wbc.rds

  wbc_similarity:
    kind: wbc_similarity
    enabled: true                    # 结构接入，shadow 模式
    phase: shadow_v14c               # 明确 V14d 才激活权重
    weight: 0.0                      # weight=0，不进 Anti_Evidence_Score 公式
    reference_dir: /path/to/scRNA-results/.wbc_similarity_ref/latest
    score_column: WBC_Similarity_Score
    consensus_column: WBC_Outlier_Consensus
    gene_set_hash_column: WBC_Similarity_GeneSet_Hash
    training_sample_manifest: configs/wbc_similarity_training_samples.yaml

  splice_ambient:
    kind: splice
    enabled: false                   # 4b-0 验证通过后开启
    phase: shadow_v14c
    weight: 0.0
    backend: starsolo_velocyto
    velocyto_dir: "{sample_dir}/starsolo/Solo.out/Velocyto/raw"
    sccad_gene_ranking_path: "{sample_dir}/sccad/ambient_gene_ranking.csv"
    wbc_marker_genes: [PTPRC, CD3D, CD3E, CD19, CD14, LYZ, MPO, S100A8, FCGR3A]
    min_splice_total_umi: 5          # 配置化，低于此值输出 insufficient_umi
    min_cells_per_gene_cluster: 10

  sccad:
    kind: cnv_anomaly                # 仅作 gene-set source，不作分类来源
    enabled: false
    weight: 0.0
    # scCAD 的 remain_degs_list 输出用于 wbc_similarity gene set 构建
    # 不输出 Transcriptome_Anomaly_Score 进入分类
    use_remain_degs_for_gene_set: true

fusion:
  cnv_expression:
    strong_min_detectors: 2
    scevan_absent_fallback: "downgrade"
  cnv_allele:
    single_source_boundary: true
  wbc_similarity:
    max_standalone_tier: shadow      # 单独不能影响 Final_Subtype（V14c）
  anomaly:
    max_standalone_tier: unresolved
    default_weight: 0.0
```

---

## 9. 实施顺序

| 步 | 内容 | 风险 | 回归要求 |
|---|---|---|---|
| **0a** | **R/06 确定性修复（已完成，V1.2）**：① R/06 每样本循环开头 `set.seed(config$seed)` —— `base_cand` 参照池抽样确定化（根因）；② `run_scevan_restricted` 加结果缓存（`scevan_cell_calls.csv` + `scevan_cache_key.txt`，镜像 R/06 既有 Numbat 缓存）—— 冻结 SCEVAN 内部不可控的并行非确定性；③ `run_numbat` 前 `set.seed`。R/08 无 RNG 非确定性（V1.1 核实仍成立），不在本步范围。 | 中 | 单样本连跑两次 `_final_malignant_barcodes.csv` 逐字节一致 + 6 样本 refresh→capture→confirm→golden check 端到端 6/6 PASS |
| **0b** | **Golden 文件**：`testthat::expect_snapshot_value(style="json2")` 对 6 benchmark 样本保存快照 | 无 | — |
| **0c** | **预训练 WBC similarity 模型**：`python/03b_wbc_similarity.py`，按 [`configs/wbc_similarity_training_samples.yaml`](../../../../configs/wbc_similarity_training_samples.yaml)（31 个样本，已落盘）训练并缓存到 `out/.wbc_similarity_ref/` | 低 | sanity check on WBC 样本 |
| **1** | **R/detectors/ 抽取**：迁移 InferCNV/SCEVAN/Numbat 读取；定义统一长表；R/06 收尾写 `cell_evidence_long`；R/08 双轨对比 | 中 | 逐字节一致 |
| **2** | **融合层建立**：`fusion_cnv.R`（Layer 1）+ `fusion_anti.R`（Layer 2，shadow）；R/08 全面切换 | 中 | 逐字节一致 |
| **3** | **显式映射链（D→F）**：`writeback_to_meta()`、`make_classification_state()` 函数化；`z_aneu` 派生集中 | 中 | 逐字节一致 |
| **4** | **机械拆分 R/08 → R/report/**：从无副作用 helper 开始逐步抽取，不一次性大拆 | **中高** | 逐字节一致（每 commit 前 golden 验证） |
| **5** | **ClassificationState + 门控纯函数化** | **高** | 逐字节一致（golden 兜底） |
| **6a** | **wbc_similarity shadow 接入**：`detector_wbc_similarity.R` 读 meta 列；`python/03b_wbc_similarity.py` 集成进 Phase 0 bridge 流 | 低 | shadow 不改 Final_Subtype；benchmark no-op |
| **4b-0** | **STARsolo Velocyto 验证**（阻塞）：1 个 xingeyuan V3 + 1 个 dapu 样本，验证三 feature 并存 | 低 | 产物完整性核查 |
| **6b** | **splice 检测器结构层**（Part A）：scCDC 基因清单 + Velocyto spliced/unspliced；shadow columns | 中 | 分类 benchmark 中性 |
| **7** | **PDF 拆分**：每页一文件 | 低 | PDF 视觉核对 |

**V14d（独立策略变更）**：激活 `Anti_Evidence_Score` 新公式；启用 `WBC_Similarity_Score` 权重；必须 benchmark + V14d 策略提案 + `benchmark_expectations` 更新。

---

## 10. 风险与缓解

| 风险 | 缓解 |
|---|---|
| 训练数据泄漏：31 WBC 模型含 benchmark 阴性对照样本 | manifest 标记训练 vs benchmark 样本；V14d 做 leave-one-donor-out 敏感性分析 |
| IF score 方向混淆 | manifest 写死 score 方向；在健康 WBC + spike-in 上做 sanity check |
| 矩阵层不一致（训练 vs 推断） | 训练和推断必须使用同一表达层+transform；gene_set_hash 不一致则 fail fast |
| 只给可疑细胞打分导致阴性分布难校准 | 同批次对背景 WBC subset 同步打分，用于每批 sanity distribution |
| scCDC（raw counts）与 Velocyto（STARsolo）barcode 不对齐 | 要求 barcode namespace + gene symbols 一致性校验，作为 4b-0 验证的一部分 |
| V14c no-op 验证不充分 | Step 0b golden + 每步 benchmark diff；明确要求 `Final_Subtype` 完全一致才 commit |
| SCEVAN 缺失导致 expression axis 永远无 strong call | `scevan_absent_fallback: "downgrade"`；audit 字段记录 `scevan_absent_single_source` |
| allele 轴多检测器误导 | `fusion.R` 头部注释写死单源边界 |

---

## 11. 与文献的对照

| 设计选择 | 先例 | 结论 |
|---|---|---|
| 转录组分类器先行 → CNV 后验 | scATOMIC ([create_summary_matrix.R L437](https://github.com/abelson-lab/scATOMIC/blob/d332cd5cf6a1ecef7c32d0adc4a862a4c47bcd95/R/create_summary_matrix.R#L437)) | ✅ 成熟先例 |
| 31 WBC IF ensemble（cross-sample） | scCAD (Nat Commun 2024, doi:10.1038/s41467-024-51891-9) 是 intra-sample IF；跨样本 ensemble 是新颖扩展 | 新方向，需本项目数据验证 |
| ambient RNA 以 spliced 为主 | DropletQC (Genome Biology 2021, doi:10.1186/s13059-021-02547-0); DIEM (Sci Rep 2020) | ✅ 强文献支持 |
| per-gene spliced ratio 用于 ambient 判断 | DropletQC 只有 cell-level；scVelo 按 axis=1 求和（也是 cell-level）；scCDC 用 entropy 不是 splicing | per-gene per-cell 指标无先例，新提案 |
| per-gene ambient: scCDC → gene ranking | scCDC (Genome Biology 2024, doi:10.1186/s13059-024-03284-w)：gene × cluster entropy divergence | ✅ 成熟先例，仅用作 gene-list generator |
| Immutable ClassificationState (list) | scGate `bplapply + Reduce(cbind, preds)` ([main.R L180](https://github.com/carmonalab/scGate/blob/14dcede8f60298fddd2c47aa139e3edffbb31386/R/main.R#L180)) | R 圈最近先例 |
| Python 打分 → CSV → R | scrublet → CSV → AddMetaData idiom（3+ 公开仓库）| ✅ 标准 idiom |
| 04_bridge.py 复用 | 本仓库现有桥接（04_bridge.py:65 adata.obs.to_csv）| ✅ 零侵入方案 |

---

## 12. 与 V14c 的关系

本重构 V14c 阶段**不改变任何分类策略**：`wbc_similarity` 和 `splice` kind 只输出 shadow columns，当前公式保持 `Anti_Evidence_Score = 0.5*is_dbl + 0.3*has_hema_imprint + 0.5*is_immature_neu` 不变；进入反证公式（V14d）属策略变更，须单独立 V14d 提案 + 6 样本 benchmark。

---

## 13. 待后续处理

- `R/09_pan_leuko.R`（3054 行）同为上帝文件，本次不在范围内。
- **scCAD pipeline 当前不存在**（V1.1 核实：`R/` `python/` 树下无 scCAD/scCDC 任何实现，无 `R/07b_sccad.R`，无 `sccad/ambient_gene_ranking.csv`）。§3.1 `detector_sccad.R`、§6 `R/07b_sccad.R`、§8 `sccad` config 块均为**前置依赖未就位**：scCAD 计算 step 必须先单独立项实现，detector 读取层才有工件可读。`sccad.enabled` 与 `splice_ambient.enabled` 在该 step 落地前保持 `false`。
- `sccad.weight` 和 `w_wbc` 的 LR 校准计划：Step 6a 完成后，待健康对照/spike-in 数据充分，单独立校准 PR（V14d）。
- scCDC 在 CellBender 之前运行的 pipeline 位置：需在 `run_samples.sh` step 序列中确认（可能在 `python_phase0` 之前或作为新 step）。
- 新格元 V3 Velocyto barcode 对齐验证：4b-0 阻塞验证的关键任务之一。
