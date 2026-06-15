# Classification Benchmark Panel

> **当前策略合同**：`docs/rare_cell_strategy_v15.md` + `docs/pan_leuko_strategy_v5.md`。本文保留若干 V12/V13/V14 字段说明作为历史来源说明；这些版本号描述 audit 字段的引入背景，不表示当前 benchmark 仍停留在旧版策略。

> **范围**：本文件是所有分类策略改动（`R/08_clinical_report.R`、`R/06_infercnv_scoring.R`、`R/07_run_aucell.R`、`python/01_qc_ambient.py`，以及 `configs/run_config*.yaml` 中的 `thresholds.*` / `qc_thresholds.*` / `identity_axes.*` / `aucell.*` 块）的**回归测试合同**。任何对上述文件的修改都应在 PR 正文里附带一次基准面板 run 的 `summary.md`，并交代 FAIL/WARN 的处置方式。
>
> 对 AI agent 而言，本文是 benchmark 的 **long-form regression contract**；默认入口仍是 `.agents/skills/dld-scrna-analysis/SKILL.md`，涉及策略变更、期望边界或 release 判定时再继续读取 `.agents/skills/dld-benchmark-regression/SKILL.md` 与本文，而不是在普通分析任务里无条件全量加载整篇长文。

## 1. 面板构成

6 个样本覆盖 4 种代表性场景，兼顾两个测序平台（dapu + xingeyuan）、两条不同组织起源 spike 细胞（HeLa 宫颈鳞癌 + A549 肺腺癌）、两个跨时间点健康对照（2025-06-16 + 2025-11-24）：

| 角色 | 样本 ID | 平台 | 来源 | 用途 |
|---|---|---|---|---|
| **P1** | `CTC-20260101-1` | dapu | 肺癌胸水 | **CTC / CHC / CAML 金标**（大量肿瘤细胞） |
| **P2** | `CTC_20260103_1_xingeyuan` | xingeyuan | 乳腺癌 + 心脏病血液 | **CEC 金标**（心血管应激→内皮脱落） |
| **S1** | `WBC-20250725-1` | dapu | 健康 WBC + HeLa 1 k | **spike-in 阳性**（宫颈鳞癌特征） |
| **S2** | `WBC-20251014-1` | dapu | 健康 WBC + A549 1 k | **spike-in 阳性**（肺腺癌特征，异谱系） |
| **N1** | `WBC-20250616-2` | dapu | 纯 WBC 健康 | **阴性对照**（99.2 % viability） |
| **N2** | `WBC-20251124-1` | dapu | 纯 WBC 健康 | **阴性对照**（95.7 % viability, 时间跨度） |

### 选型逻辑

- **两种癌患样本覆盖不同稀有细胞金标**：P1 测 CTC 族（含 CHC/CAML 混合双胞），P2 测 CEC（心血管应激特有）。
- **两条 spike 线来自不同组织起源**：HeLa（宫颈鳞状上皮）与 A549（肺腺泡上皮）在 lineage marker 空间里几乎不重叠。若某次策略修改只救一条而漏另一条，说明出现了 tissue-specific 过拟合。
- **两个健康对照时间跨度 5 个月**：捕捉 ambient RNA 批次漂移与 CellBender 模型行为变化。
- **两个测序平台（droplet vs microwell）**：`platform_params.*` 修改会被 P1 (droplet) 与 P2 (microwell) 同时交叉验证。

若你需要替换/扩充样本，请遵守以下不变量：
1. 至少 1 个肺癌/胸水样本作 CTC 族金标。
2. 至少 1 个心血管合并症样本作 CEC 金标。
3. 至少 2 个 spike-in 样本，两条 cell line **必须来自不同器官/组织**。
4. 至少 1 个纯健康样本（零肿瘤期望）。

---

## 2. 运行方式

### 2.1 第一次跑（冷启动）

```bash
bash scripts/run_benchmark.sh --label v14c_current
```

这条命令会：

1. 串行对 6 个样本做 pileup → CellBender → QC → bridge → lineage → InferCNV → Numbat → AUCell → §8 临床分类 → §9 泛白细胞模块。注: Numbat 需 BAM 文件及 pileup/Eagle2 产物; 如无 BAM 则 `CNV_Verify_Status = Not_Evaluated`。
2. 样本级 PDF 报告落在 canonical 样本目录 `/path/to/scRNA-results/<sid>/reports/`。
3. `scripts/benchmark_summarize.py` 拉取 `/path/to/scRNA-results/benchmark/_strategy_audit/<sid>/strategy_change_audit.jsonl` 里最近一条 `classification_complete`，与 `configs/benchmark_panel.yaml::benchmark_expectations` 对齐比对，产出：
   - `/path/to/scRNA-results/benchmark/benchmark_runs/<UTC_TS>/summary.md`
   - 同目录 `summary.json`
   - 追加到 `/path/to/scRNA-results/benchmark/benchmark_runs/history.jsonl`（供下次 run 做 delta 对比）
   - 同目录 `strategy_audit/<sid>/strategy_change_audit.jsonl` 快照（固定本次 summary 使用的审计证据）

### 2.2 快速迭代 — 复用 CellBender + 上游 CNV

CellBender 权重和 InferCNV/Numbat 的 RDS 都落在 canonical 样本目录 `/path/to/scRNA-results/<sid>/` 下，`run_pipeline.sh` 的 `--from <step>` 会跳过所有 `.done` 标记之前的步骤：

```bash
# 只改了 R/08_clinical_report.R → 2-5 分钟出新 benchmark
bash scripts/run_benchmark.sh --from report --label fix_stroma_amad

# 改了 AUCell signature → 跳过 CNV
bash scripts/run_benchmark.sh --from aucell --label tune_aucell_emt

# 改了 Numbat 参数 → 从 pileup/infercnv_score 步骤重跑 (无需重跑 CellBender)
bash scripts/run_benchmark.sh --from pileup --label tune_numbat_p_cnv

# 改了 CellBender 参数 → 必须 --from python_phase0, 且先清理对应样本 cellbender cache
# 例如: rm -rf /path/to/scRNA-results/WBC-20250616-2/cellbender
bash scripts/run_benchmark.sh --label tune_cellbender_fpr

# 改了 QC rescue marker panel / qc_thresholds.rescue → 从 python_phase0 重跑 QC;
# 若 CellBender 参数和原始矩阵未变，可复用既有 CellBender cache
bash scripts/run_benchmark.sh --from python_phase0 --label tune_qc_rescue_panel

# 改了 SCLC QC-delay rescue cap（如 rescue_max_mt / rescue_min_nfeature）
# 同样必须从 python_phase0 重跑，并重点审查健康阴性新增 rescued 细胞
bash scripts/run_benchmark.sh --from python_phase0 --label sclc_qc_delay_35mt_150genes
```

**⚠️ 修改 `identity_axes` 时的陷阱**：`--from lineage` 只清除 `lineage.done`，下游 `aucell.done`/`report.done`/`pan_leuko.done` 不会自动删除，必须手动 `rm`。历史上 `scripts/ops/archive/benchmark_legacy/run_benchmark_v14a.sh` 曾封装过这类清理；当前新任务应优先使用 `scripts/run_benchmark.sh` 并按 rerun/checkpoint skill 明确处理下游 checkpoint。

此外，`R/02_lineage_scoring.R` 会在每次运行后清理旧的 `Identity_*` 列；若 RDS 中有 stale 列（例如重新加载旧对象），R/08 会通过防御性读取（`if (!is.null(config$identity_axes[["SCLC_Y"]])) .gm(...) else rep(0, ...)` 模式）返回 0，避免污染。

### 2.3 样本产物与 benchmark 产物分层

Benchmark 使用 `/path/to/scRNA-results/<sid>/` 作为样本级输出目录。`bridge/`、`pileup/`、`infercnv/`、`processed/`、`reports/`、`cellbender/` 等可复用或样本绑定产物都留在各自样本目录里，不再复制到 `/path/to/scRNA-results/benchmark/<sid>/`。

`/path/to/scRNA-results/benchmark/` 只保存 benchmark 自身的跨样本产物：

```text
_strategy_audit/<sid>/strategy_change_audit.jsonl
benchmark_runs/<UTC_TS>/summary.md
benchmark_runs/<UTC_TS>/summary.json
benchmark_runs/<UTC_TS>/strategy_audit/<sid>/strategy_change_audit.jsonl
benchmark_runs/history.jsonl
```

这样可避免重复跑 pileup/CNV/CellBender，也避免 benchmark 样本树与日常样本树结果分叉。

### 2.4 仅跑汇总（已有 audit、换一套 expectations 想看对比）

```bash
python3 scripts/benchmark_summarize.py --config configs/benchmark_panel.yaml --label retrospective
```

---

## 3. 期望合同 (`benchmark_expectations`)

`configs/benchmark_panel.yaml` 末尾的 `benchmark_expectations:` 是本面板的**真值边界表**。它按样本列出每个需要检查的 audit 字段及其数值边界，由 `scripts/benchmark_summarize.py` 判断 PASS/WARN/FAIL。

### 3.1 边界语法

每个字段接受三种边界之一：

```yaml
field_name: {min: N}                  # 观测必须 ≥ N
field_name: {max: N}                  # 观测必须 ≤ N
field_name: {between: [lo, hi]}       # 观测必须 lo ≤ obs ≤ hi
# 二选一可合并：
field_name: {min: lo, max: hi}        # 等价 {between: [lo, hi]}
```

### 3.2 严重度分级

- `expected:` 块下的字段 — 违反 = **FAIL**，会被 CI / summarizer 返回非零退出码。
- `warn:` 块下的字段 — 违反 = **WARN**，只提示，不阻塞。用于尚无明确生物学真值但需要监控的指标（例如内皮脱落在健康人里允许少量存在）。

### 3.3 可用字段（来自 `classification_complete` audit block）

所有字段定义的权威源是 `R/08_clinical_report.R::generate_report()` 中的 `write_strategy_audit(..., "classification_complete", ...)` 调用体和 `scripts/benchmark_summarize.py::_TRACKED_FIELDS`。下表按语义分组列出 V12.8 终态字段集。

#### 3.3.1 分类计数 (Classification Counts)

| 字段 | 语义 |
|---|---|
| `retained_cells` | §0 QC+挽救后保留的细胞数 |
| `ctc_total` | §3.6 伞变量, 严格 4 亚型之和 (V12.1 起不含 `is_unresolved_tumor`) |
| `ctc_naked` / `ctc_cloaked` / `ctm_total` / `mctc_total` | §3.6 四个 CTC 亚型分项 |
| `unresolved_tumor_total` | §3.8 CNV+ 未定类肿瘤（V12.1 起独立计数, V12.7 起由 `!any_hema_moat` 守护） |
| `unresolved_immune_imprinted_total` | V13 HCC 修订: `z_aneu + !any_leuko + has_hema_imprint` 的 CNV+ 免疫印迹未定类可见池; 不并入 `ctc_total` |
| `unresolved_leukocyte_lineage_total` | V13.1 Numbat 可见池: `z_aneu + any_leuko + !already_classified` 的 CNV+ 白细胞谱系未定肿瘤相关细胞; 不并入 `ctc_total` |
| `unresolved_numbat_residual_total` | V13.1 Numbat 兜底可见池: Numbat `compartment_opt == tumor` 但谱系/QC 证据不足以进入命名类或其他未定类的细胞; 不并入 `ctc_total` |
| `unresolved_guard_blocked_by_any_leuko` | V13.1 起 release-facing 的救援后仍隐藏 guard 计数; 高 = strict-aMAD 免疫破限 / ambient 混杂仍未被可见池承接 |
| `unresolved_guard_visible_by_any_leuko` | V13.1 起进入白细胞谱系未定类可见池的 strict-aMAD 免疫破限细胞数 |
| `unresolved_guard_trimmed` | §3.8 被免疫护城河 (V12.7 `any_hema_moat`) 命中的 z_aneu 细胞 (legacy 合集; V13 后包含已转入可见池的 hema-imprint 子集, 不再单独代表静默丢失) |
| `unresolved_guard_trimmed_by_any_leuko` | **V12.7 拆分**: V12.1 strict-aMAD 层拦截; 高 = ambient 污染 / 免疫活化碰瓷 |
| `unresolved_guard_trimmed_by_hema_imprint` | **V12.7 拆分**: V12.7 winner-takes-all 层拦截; 高 = Numbat 粒/淋 z_aneu 幻觉 |
| `chc_total` / `tic_total` | §3.5 恶性杂交 (髓/粒 vs 淋巴主导), V12.5c 起 = double + single 合并 |
| `chc_double_total` / `chc_single_total` / `tic_double_total` / `tic_single_total` | **V12.5c**: pre-fusion 双胞 vs post-fusion 单体分支拆分 |
| `chimera_epi_hema_single_total` | **V12.5c**: `chimera_epi_hema_single_core` 上限计数 (单体 CHC 救援候选) |
| `caml_total` / `pla_total` | §3.3 CAML / §3.4 PLA |
| `caf_total` / `cf_total` | §3.2 CAF（恶性间质相关）/ CF（良性循环纤维母） |
| `cec_total` / `tec_total` | §3.1 良性内皮 / 肿瘤衍生内皮 |
| `mgk_total` | §3.6.0 巨核细胞 |
| `m_mdsc_total` / `pmn_mdsc_total` | §3.7 髓系/粒系 MDSC |
| `technical_doublet_total` / `artifact_total` | 技术双胞 + 皮肤/红系伪影 |
| `background_wbc` | 背景白细胞（总细胞 − 所有稀有类） |

#### 3.3.2 V12.3/V12.4 §3.1 内皮通道诊断字段

| 字段 | 版本 | 语义 |
|---|---|---|
| `cec_by_burden_only` / `tec_by_burden_only` | V12.3 | 仅物理 burden 通过、UCell rank 未达标的 CEC/TEC 数 |
| `cec_by_ucell_only` / `tec_by_ucell_only` | V12.3 | 仅 UCell rank 通过、物理 burden 未达标的 CEC/TEC 数 |
| `cec_by_both` / `tec_by_both` | V12.3 | 两路证据都通过的 CEC/TEC 数 |
| `cec_platelet_carried` / `tec_platelet_carried` | V12.3 | 最终 CEC/TEC 中 `i_plt=TRUE` 的细胞数 |
| `cec_leuko_burden_vetoed` / `tec_leuko_burden_vetoed` | **V12.4** | burden-only 候选中被 `dominates_leuko_burden` 反向一票否决的细胞数 |
| `strict_leuko_genes` | **V12.4** | 实际用到的白细胞身份基因清单 (默认 `PTPRC / CD14 / ITGAM`) |

#### 3.3.3 V12.5 §3 正交嵌合界碑诊断字段

| 字段 | 语义 |
|---|---|
| `mads_chimera` / `mads_plt_chimera` | V13 嵌合 aMAD 的 n_mads；epi 侧保持弱档, plt 侧可独立收紧 |
| `dyn_thr_epi_chimera` / `dyn_thr_plt_chimera` / `dyn_thr_plt_burden` | V13 嵌合与 PLA burden 阈值快照 |
| `chimera_epi_mye_total` / `chimera_epi_neu_total` / `chimera_epi_lym_total` | V12.5b 上限计数 (双胞 mye/neu/lym 方向) |
| `chimera_pla_leuko_pre_burden_total` | V13 PLA rank+hema 候选池, 尚未应用 platelet burden 锁 |
| `chimera_pla_leuko_total` | V13 PLA 最终候选池, 已通过 platelet burden 锁 |
| `chimera_pla_leuko_burden_vetoed` / `pla_burden_positive_total` | V13 PLA burden 锁拦截数 / 全样本 platelet burden 阳性数 |

> **V12.5 废除字段**: `dyn_thr_chimeric` (几何嵌合指数架构整体移除, 不再出现在 audit 输出中, 历史 `history.jsonl` 可见但 delta 对比会显示 `(removed)`)。

#### 3.3.4 V12.5d/V12.6 T1 Hema_Imprint 单基因触发诊断

| 字段 | 版本 | 语义 |
|---|---|---|
| `hema_imprint_genes_present` | V12.5d | 本批次参与 UCell 评分的 Hema_Imprint 基因 (dropout 剔除后) |
| `hema_imprint_dist_0 .. _5` | V12.5d | 全样本每细胞在 5 基因中 `>0` 的基因数分布 |
| `hema_imprint_positive_total` | V12.5d | `has_hema_imprint=TRUE` 总数 |
| `hema_imprint_single_gene_trigger` | V12.5d | 仅 1 基因触发 `has_hema_imprint` 的细胞数 (雾霾代理) |
| `chimera_single_core_single_gene_trigger` | V12.5d | 单体 CHC 救援窗口里仅 1 基因触发的细胞数 (核心高危) |
| `hema_single_trigger_global_{PTPRC,CD34,CD14,ITGAM,CXCR4}` | **V12.6 T1** | 按基因拆解的 `hema_imprint_single_gene_trigger` (5 个字段) |
| `chimera_single_core_single_trigger_{PTPRC,CD34,CD14,ITGAM,CXCR4}` | **V12.6 T1** | 按基因拆解的 `chimera_single_core_single_gene_trigger` (5 个字段) |

#### 3.3.5 V12.5f CAF_Imprint 硬物理锚诊断

| 字段 | 语义 |
|---|---|
| `dyn_thr_caf_imprint` | 本批次 anchor-aMAD 天花板 (`percent.caf_specific` 百分比) |
| `caf_imprint_positive_total` | `has_caf_imprint=TRUE` 总数 |
| `caf_imprint_dist_0 .. _6` | 每细胞中 imprint 基因 `>0` 的基因数分布 |
| `caf_imprint_single_gene_trigger` | 仅 1 基因触发的细胞数 |
| `caf_single_gene_trigger_in_caf` | 最终 `is_caf=TRUE` 且仅 1 基因触发的细胞数 (核心警报) |

#### 3.3.6 aMAD 动态阈值快照

`dyn_thr_epi` / `dyn_thr_mye` / `dyn_thr_caf` / `dyn_thr_endo_gold` / `dyn_thr_stroma_burden` / `dyn_thr_plasma` / 以及 §3.3.3 的 `dyn_thr_epi_chimera` / `dyn_thr_plt_chimera` / `dyn_thr_plt_burden` 等 — 用于跨 run 对比阈值漂移。

#### 3.3.7 添加新字段流程

若添加新的 audit 字段, 请按以下顺序确保三方同步:
1. 在 `R/08_clinical_report.R` 的 `classification_complete` 调用里登记。
2. 更新 `scripts/benchmark_summarize.py::_TRACKED_FIELDS` 让其进入 delta 报告。
3. 在 `configs/benchmark_panel.yaml::benchmark_expectations` 中按需添加 PASS/WARN 边界。
4. 在当前策略文档 `docs/rare_cell_strategy_v15.md` 和本文件的相应小节添加说明。

#### 3.3.8 V14a 新增字段（LP-CTC 修复 + SCLC-P identity）

| 字段 | 版本 | 语义 |
|---|---|---|
| `dyn_thr_im_neu` | V14a | Immature_Neu 动态阈值快照 |
| `i_immature_neu_total` | V14a | `Immature_Neu` strict 阳性数量 |
| `im_neu_anchor_median` / `im_neu_anchor_mad` | V14a | anchor 背景分布，用于检测 ambient-driven threshold inflation |
| `pct_immature_neu` | V14a | 样本级 immature-neutrophil-like 细胞比例 |
| `i_ery_total` / `erythroid_marker_set_present` | V14a | 红系排除锁规模与实际可用 marker |
| `lp_ctc_im_neu_vetoed` | V14a | LP-CTC 候选因 `!is_immature_neu` 被排除的数量 |
| `lp_ctc_purity_gated_candidates` | V14a | 因 clone purity 不达标而未进入 LP-CTC 的候选数 |
| `anchor_clone_count_total` / `anchor_clone_count_pass` | V14a | LP-CTC anchor clone 候选总数 / 通过 purity gate 数 |
| `anchor_clone_purity_min/median/max` | V14a | LP-CTC anchor clone purity 分布 |
| `lp_ctc_clone_min_count` / `lp_ctc_clone_min_purity` | V14a | LP-CTC anchor purity 参数快照 |
| `immature_neu_clone_context_total` | V14a | 探索性：clone context 相关未成熟粒样细胞数（非主分类） |
| `lp_ctc_candidate_no_clone_total` | V14a | 满足其他条件但无 Numbat clone 的 LP-CTC 候选数 |
| `lp_ctc_anchor_clone_size_min/median/max` | V14a | 通过 anchor gate 的 clone size 分布 |
| `dyn_thr_sclc_p` | V14a | SCLC-P 动态阈值快照（SCLC-Y 因移出 identity_axes 恒为 min_floor）|
| `i_sclc_p_total` | V14a | SCLC-P strict 阳性数量（健康阴性 warn:{max:30}，实测 8-20）|
| `i_sclc_y_total` | V14a | SCLC-Y 阳性（因 SCLC_Y 移出 identity_axes，当前恒为 0）|
| `sclc_y_end/str/mye_high_total` / `sclc_y_plt_chimera_total` | V14a | SCLC-Y 阳性背景监控（均为 0；占位符供后续引入时使用）|

> **SCLC-Y benchmark 经验**：V14a 实施时发现 YAP1/WWTR1/REST 在健康外周血 WBC 中于 5σ 阈值下约 17% 阳性，无法用于血液样本 identity gate。`SCLC_Y` 已从 `identity_axes` 移除，相关字段保留为占位符（全为 0）。

#### 3.3.9 V15 单段 Numbat 伪影 — 终态分型后的恶性 CNV 计数

| 字段 | 版本 | 语义 |
|---|---|---|
| `cnv_class_confident_n` / `cnv_class_supported_n` | (既有) | **终态分型前**的 CNV 证据计数 `sum(CNV_Evidence_Class == "Confident_CNV"/"Supported_CNV")`，观测性。健康供体的单段表达伪影（如 chr11/chr19 白细胞基因簇 bamp/amp，`numbat_cnv_chrom_n=1`）会被计入，数值偏高（健康阴性实测 11/32、13/80）。 |
| `cnv_class_confident_malignant_n` / `cnv_class_supported_malignant_n` | V15 | **终态分型后**的确认恶性分型 CNV 计数 `sum(CNV_Evidence_Class ∈ {Confident,Supported} & Final_Subtype ∈ CTC-family)`。单段伪影细胞在 `Final_Subtype` 已被降级为 Numbat-Artifact / IFN+ / Innate+ / Tumor-like-Unresolved-Leukocyte，故排除在外。**健康阴性 benchmark gate 这两个字段（`≤1`）而非 raw 字段。** CTC-family = CTC / mCTC / CTM / CTC-Cloaked / LP-CTC（见 `R/08_clinical_report.R::.CONFIRMED_MALIGNANT_SUBTYPES`）。 |

> **语义区别**：raw `cnv_class_*_n` 衡量"有多少细胞拿到 confident/supported CNV 证据"（诊断性，不减伪影）；`cnv_class_*_malignant_n` 衡量"有多少 confident/supported CNV 细胞经终态分型后仍归入确认恶性分型"。健康供体的单段表达伪影使前者偏高、后者≈0。

---

## 4. 汇总报告结构

### 4.1 `summary.md` 人类可读

三个部分：

1. **Status matrix** — 一张 10 列的概览表，把 CTC/CHC/CAML/CEC/TEC/CAF/mCTC/Unresolved 的观测值与 PASS/WARN/FAIL 状态并列在同一行，一眼看完 6 个样本。
2. **Per-sample checks** — 每个样本一段表格，列出每条期望（字段、严重度、边界、观测、状态、备注），供审查者精确定位哪一条触发。
3. **Deltas vs previous benchmark run** — 如果 `benchmark_runs/history.jsonl` 有上一次记录，则列出每个样本在 tracked 字段上的变化量（`Previous → Current → Δ`）。这是回归判定的主要依据。

运行元数据中会同时记录：

- `sample_out_dir` — 样本级 pipeline 产物根目录，当前为 `/path/to/scRNA-results`。
- `benchmark_out_dir` — benchmark 汇总、历史和 audit 快照目录，当前为 `/path/to/scRNA-results/benchmark`。

### 4.2 `summary.json` 机器可读

与 md 结构相同但更适合做程序化比对：

```
{
  "timestamp_utc": "...",
  "label": "...",
  "overall_status": "PASS | WARN | FAIL",
  "samples": [ {sample_id, role, status, observed, checks: [...]} ],
  "deltas_vs_previous": { sid: {field: {prev, curr}} }
}
```

### 4.3 `benchmark_runs/history.jsonl`

append-only，每次 run 一行 JSON。这是**跨迭代的回归追踪 log**，不要手工删除——删除会导致下次 run 无法产生 delta 区块。

---

## 5. PR 审查流程（强约束）

分类策略相关改动必须在 PR 描述里贴 `summary.md` 的前 20 行（即 Status matrix + 运行元数据），并在文字里交代：

1. **FAIL 样本** — 每一个 FAIL 的样本为什么 FAIL？是策略真的变好但 expectation 未及时调松，还是真出了回归？
2. **WARN 样本** — 是否需要升级为 FAIL？
3. **Deltas 解读** — 哪些字段的 delta 是**期望中的**（算法改得更紧所以 healthy ctc_total 从 3 降到 1），哪些是**意料外的**（healthy cec_total 突然从 2 飙到 15）。
4. **Expectation 更新** — 如果策略真的让某个类别的数量系统性变化，更新 `benchmark_expectations`**在同一 PR**里完成；不允许 merge 后补。

---

## 6. 已知限制 & 下一步

- **真值本质是临床经验，不是 ground truth**。`min/max` 边界体现的是"合理区间"，不是精确数字；panel 的价值在于捕捉**大幅度异常变化**而非亚细胞级精度。
- **冷启动需要 2–3 小时 CellBender（GPU）+ 30–60 分钟 InferCNV（CPU）**；热启动（改 `R/08` + `--from report`）为 5–10 分钟。
- Spike-in 绝对计数取决于加载效率；若更换 spike 批次请根据 FACS 验证结果重新校准 `min` 边界。
- 当前 panel 不包含 `mCTC` (EMT-CTC) 金标样本；该类别的 FP/FN 护栏暂时只能靠 healthy negative + spike 的 `max: 2`/`max: 5` 约束。若后续获得 mCTC 验证样本，请作为 P3 加入面板。
