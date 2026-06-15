# V14a 实施计划（Codex 修订版）

> **当前基线**: V14.0 (`docs/rare_cell_strategy_v14.md`, `R/08_clinical_report.R`)  
> **目标版本**: V14a  
> **修订日期**: 2026-05-01  
> **需求来源**: `docs/archive/v14_plans/V14a_upgrade_suggestions.md`, `docs/archive/v14_plans/V14a_suggestions.txt`, `docs/archive/v14_plans/v14a_opencode_plan.md`  
> **适用范围**: rare-cell classification strategy, LP-CTC gate, SCLC-P/Y identity axes, benchmark audit contract  
> **实施姿态**: 先修 LP-CTC 假阳性风险，再分阶段引入 SCLC-P/Y 身份轴；任何分类行为变化必须同步 code + docs + audit + benchmark。

---

## 0. Skill / Contract 对齐结论

本计划按以下仓库合同修订:

1. `dld-scrna-analysis` 是 mandatory entry point。
2. rare-cell 逻辑以 `docs/rare_cell_strategy_v14.md` 为当前长文合同。
3. 涉及 `R/08_clinical_report.R`, `R/07_run_aucell.R`, `configs/run_config.yaml::identity_axes`, `thresholds.*` 的任何行为变化，都必须跑六样本 benchmark，并把 `summary.md` 的 Status matrix 与 Deltas-vs-previous 纳入变更说明。
4. 新增 audit 字段不只写入 R 输出，还必须同步:
   - `R/08_clinical_report.R::classification_complete`
   - `scripts/benchmark_summarize.py::_TRACKED_FIELDS`
   - `configs/benchmark_panel.yaml::benchmark_expectations` 或至少在 warn 监控中登记
   - `docs/benchmark_panel.md` 可用字段说明
5. 新增 `identity_axes` 后，不能只从 `report` 重跑；必须从能重新计算 UCell identity scores 的阶段开始，或显式清理相关 `.done` 标记。
6. 当前 `configs/run_config.yaml::docs_contract.strategy_docs` 仍可能指向 V13，V14a 策略变更应把 `docs/rare_cell_strategy_v14.md` 纳入 audit 合同。

---

## 1. V14.0 当前基线

实施前必须确认这些已经存在，不重复实现:

| 功能 | 当前位置 | V14.0 行为 |
|---|---|---|
| pan-NE identity axis | `configs/run_config.yaml::identity_axes.Neuroendocrine` | 由 `R/02_lineage_scoring.R` 生成 `Identity_Neuroendocrine` |
| NE strict threshold | `R/08_clinical_report.R` | `dyn_thr_ne`, `i_ne`, strict aMAD |
| NE chimera threshold | `R/08_clinical_report.R` | `dyn_thr_ne_chimera`, `i_ne_chimera` |
| CTC / CTM NE 平权 | `R/08_clinical_report.R` | `is_ctc_base`, `is_ctm` 接受 `(epi OR i_ne)` |
| MGK NE 排除 | `R/08_clinical_report.R` | `is_mgk` 排除 `(epi OR i_ne)` |
| LP-CTC | `R/08_clinical_report.R` | 通过经典 `is_ctc_base | is_ctm` 提供 Numbat clone anchor，无 clone purity 门，无 immature-neutrophil 排除 |
| SCLC subtype AUCell | `R/07_run_aucell.R` | SCLC-A/N/P/Y 仅表型评分，不参与 identity gate |
| NCAM1 / CD56 | `docs/rare_cell_strategy_v14.md`, `configs/run_config.yaml` | 在 NE 身份轴中明确排除；本次不解禁 |

---

## 2. V14a 总目标

V14a 分成两个可独立验证的策略层:

### Part A: LP-CTC Gate 修复

目标是降低 LP-CTC 把未成熟粒细胞或低纯度 clone 内白细胞误纳入的风险。

核心变化:

1. 新增 `Immature_Neu` identity axis。
2. 新增 `is_immature_neu` 动态阈值。
3. LP-CTC candidate 必须不满足 `is_immature_neu`。
4. `anchor_malignant_clones` 必须满足 clone-level tumor anchor purity 与 anchor count 下限。
5. 记录被 immature-neutrophil 排除、被 clone purity 排除的候选数量。

Part A 是所有样本通用修复。

### Part B: SCLC-P/Y Identity Axes

目标是把非典型 SCLC-P 与 SCLC-Y/I 从纯 AUCell 表型层提升为可参与 CTC / CTM gate 的 identity axis，降低非 NE、低 epithelial SCLC 的假阴性。

核心变化:

1. 新增 `SCLC_P` 和 `SCLC_Y` identity axes。
2. 计算 `i_sclc_p`, `i_sclc_y` strict dynamic thresholds。
3. `anchor_mask` 排除 SCLC-P/Y 高表达细胞，避免污染背景分布。
4. `any_tumor`, `is_ctc_base`, `is_ctm`, `is_mgk`, `is_lp_ctc` 与 SCLC-P/Y 同步。
5. AUCell SCLC subtype sets 更新为文献扩充版。

Part B 应在 Part A benchmark 通过后实施。

### Part C: CAIN / Immature Neutrophil Reporting

原 OpenCode 计划中的 `Clone_Associated_Immature_Neu` 需要降级处理。

原因:

- 如果细胞是 `z_dip` 未成熟粒细胞，它不应被表述为共享恶性 clone。
- 如果它真的带有 Numbat malignant clone ID，则它不再只是普通副肿瘤未成熟粒细胞。
- `Numbat_Clone` 在非肿瘤细胞中的解释风险高，不能直接把 clone ID 等同于恶性来源。

V14a 建议把该项改为 **exploratory audit/report metric**，不作为强分类类目进入主 rare-cell taxonomy。

推荐命名:

- audit 字段: `immature_neu_clone_context_total`
- 可选报告短语: `clone-context immature neutrophil-like cells`
- 中文描述: `克隆背景相关未成熟中性粒样细胞`

除非后续有 SCLC cohort benchmark 和正交验证，否则不建议把它作为 `Final_Subtype` 新类别。

---

## 3. 命名规范

当前 `R/02_lineage_scoring.R` 会把 `config$identity_axes` 的 key 自动转成 `Identity_<axis_key>`。

因此 V14a 必须使用以下命名:

```yaml
identity_axes:
  Immature_Neu:
    - MPO
    - ELANE
    - PRTN3
    - AZU1
    - CAMP
    - DEFA4

  SCLC_P:
    - POU2F3
    - AVIL
    - CHAT
    - SOX9
    - ASCL2
    - POU2AF2
    - DCLK1
    - TRPM5

  SCLC_Y:
    - YAP1
    - WWTR1
    - REST
    - ITGAV
    - AXL
```

下游 `R/08_clinical_report.R` 必须读取:

```r
im_neu <- .gm("Identity_Immature_Neu")
sclc_p <- .gm("Identity_SCLC_P")
sclc_y <- .gm("Identity_SCLC_Y")
```

不要使用以下不一致命名:

- `Identity_SCLC_P` 作为 YAML key
- `SCLC_P_Identity`
- `SCLC_P_Tuft`
- `SCLC_Y_Mesenchymal`

这些名字会让 R/02 生成与 R/08 预期不一致的 metadata 列。

SCLC-Y identity axis 必须使用净化版。`CTGF`, `CYR61`, `CAV1` 是合理的
SCLC-Y/I 表型基因，但它们在良性 CEC / CAF 中天然高表达；若放进 identity
gate 并进入 `any_tumor`，会误伤内皮和基质通道。因此:

- `configs/run_config.yaml::identity_axes.SCLC_Y` 只保留 `YAP1`, `WWTR1`, `REST`, `ITGAV`, `AXL`。
- `R/07_run_aucell.R::sclc_subtype_sets$SCLC_Y` 可保留完整表型集 `YAP1`, `WWTR1`, `CTGF`, `CYR61`, `CAV1`, `REST`, `ITGAV`, `AXL`。
- R/08 中仍建议对 SCLC-Y identity 加内皮/基质防撞锁，防止良性 CEC/CAF 因共享 YAP/TAZ 程序进入 tumor identity。

---

## 4. Config 变更

### 4.1 `docs_contract`

把 V14 当前策略文档加入 config audit 合同:

```yaml
docs_contract:
  require_sync: true
  strategy_docs:
  - docs/rare_cell_strategy_v14.md
  - docs/pan_leukocyte_strategy_v4.md
```

如果仍需保留 V13 作为历史引用，可放入注释或单独 history 字段，但不要让 audit 主合同继续只指向 V13。

### 4.2 `thresholds.lp_ctc`

新增 LP-CTC clone purity 参数:

```yaml
thresholds:
  lp_ctc:
    clone_min_count: 2
    clone_min_purity: 0.05
```

解释:

- `clone_min_count: 2`: 至少 2 个经典 CTC/CTM anchor cell 支撑该 clone。
- `clone_min_purity: 0.05`: 该 clone 内经典 CTC/CTM anchor 占比至少 5%。
- 这两个参数必须进入 audit，避免未来无法复现实验条件。

### 4.3 `thresholds.amad`

建议显式配置新增 identity axis 的 n_mads:

```yaml
thresholds:
  amad:
    im_neu_n_mads: 4
    sclc_p_n_mads: 5
    sclc_y_n_mads: 5
```

解释:

- `Immature_Neu` 用 4 MAD 是排除锁，偏向敏感识别未成熟粒细胞背景。
- `SCLC_P/Y` 用 5 MAD 是 tumor identity gate，必须保持严格。

---

## 5. R/08 实施细节

### 5.1 `load_sample_data()` 读取新增轴

在 `vals <- list(...)` 中加入:

```r
im_neu = .gm("Identity_Immature_Neu"),
sclc_p = .gm("Identity_SCLC_P"),
sclc_y = .gm("Identity_SCLC_Y")
```

注意:

- `.gm()` fallback 为 0，能保证旧对象不会立刻崩溃。
- 但 benchmark 正式验证必须重跑 lineage/UCell，不能依赖 fallback。

### 5.2 `anchor_mask` 排除新增 tumor-like axes

当前 anchor mask 已排除 `v$ne < ip`。V14a 需要追加:

```r
(v$im_neu < ip) &
(v$sclc_p < ip) &
(v$sclc_y < ip)
```

推荐完整结构:

```r
anchor_mask <- z_dip & !is_dbl & has_hema_imprint &
    (v$epi < ip) & (v$str < ip) & (v$end < ip) &
    (v$art < ip) & (v$plt < ip) &
    (v$ery < ip) & (v$ne < ip) &
    (v$im_neu < ip) &
    (v$sclc_p < ip) & (v$sclc_y < ip) &
    !(v$plasma > pmax(v$mye, v$lym, v$neu))
```

说明:

- `Immature_Neu` 也排除出 anchor，避免 immature granulocyte-heavy sample 把背景阈值抬高。
- `SCLC_P/Y` 排除出 anchor，避免真正 SCLC cell 污染 healthy-WBC baseline。

### 5.3 动态阈值

在 NE threshold block 附近加入:

```r
im_neu_n_mads <- thr$amad$im_neu_n_mads %||% 4
dyn_thr_im_neu <- get_dynamic_threshold(v$im_neu, anchor_mask, n_mads = im_neu_n_mads)
is_immature_neu <- safe_logical(v$im_neu > dyn_thr_im_neu)

sclc_p_n_mads <- thr$amad$sclc_p_n_mads %||% strict
sclc_y_n_mads <- thr$amad$sclc_y_n_mads %||% strict
dyn_thr_sclc_p <- get_dynamic_threshold(v$sclc_p, anchor_mask, n_mads = sclc_p_n_mads)
dyn_thr_sclc_y <- get_dynamic_threshold(v$sclc_y, anchor_mask, n_mads = sclc_y_n_mads)
i_sclc_p <- safe_logical(v$sclc_p > dyn_thr_sclc_p)
i_sclc_y <- safe_logical(v$sclc_y > dyn_thr_sclc_y)
i_sclc_y_strict <- safe_logical(i_sclc_y & !(v$end > dyn_thr_end) & !(v$str > dyn_thr_str))
```

### 5.4 Tumor identity composite

新增局部变量，避免多处重复表达式漂移:

```r
i_sclc_identity <- i_sclc_p | i_sclc_y_strict
i_tumor_identity <- i_epi | i_str | i_ne | i_sclc_identity
tumor_identity_break <- (v$epi > dyn_thr_epi) | i_ne | i_sclc_identity
```

使用位置:

```r
any_tumor <- i_tumor_identity
```

Do not feed raw `i_sclc_y` into `any_tumor`. Only `i_sclc_y_strict` may enter tumor identity, because raw SCLC-Y shares biology with benign endothelial/stromal programs.

After `is_immature_neu` is computed, fold it into the blood/leukocyte masks before CTC/MGK/LP-CTC gates:

```r
any_blood <- any_blood | is_immature_neu
any_leuko <- any_leuko | is_immature_neu
any_hema_moat <- any_hema_moat | is_immature_neu
```

This blocks immature granulocytes from entering classic CTC through the front door when mature leukocyte markers are weak or absent.

Implementation should avoid stale reads by creating updated mask variables immediately after `is_immature_neu` is available:

```r
any_blood_v14a <- any_blood | is_immature_neu
any_leuko_v14a <- any_leuko | is_immature_neu
any_hema_moat_v14a <- any_hema_moat | is_immature_neu
```

All downstream gates should consistently use the V14a-updated masks, whether by these explicit names or by reassignment before any consumer reads them.

### 5.5 MGK gate 更新

MGK 的 platelet dominance 需要把 SCLC-P/Y 和 Immature_Neu 纳入排除比较:

```r
dominates_plt <- (v$plt > pmax(v$mye, v$lym, v$neu, v$epi, v$ne, v$sclc_p, v$sclc_y, v$im_neu))
is_mgk <- safe_logical(
    (v$plt > dyn_thr_plt) & dominates_plt &
    (nFeature_RNA > dyn_thr_capacity) &
    !tumor_identity_break & !fatal_trash)
```

### 5.6 CTC / CTM gate 更新

```r
is_ctc_base <- safe_logical(
    z_aneu & tumor_identity_break & !is_dbl & !any_leuko &
    !fatal_trash & !is_mgk)

is_ctm <- safe_logical(
    z_aneu & tumor_identity_break & is_dbl & !any_hema_moat &
    !chimera_epi_hema_core &
    !fatal_trash & !is_mgk)
```

说明:

- `tumor_identity_break` 是进入经典 CTC/CTM 的正向实体瘤 identity 证据。
- `i_sclc_p/y` 必须和 `i_ne` 一样 strict，避免白细胞背景进入 CTC。

### 5.7 mCTC gate 是否排除 SCLC-P/Y

当前 V14 对 `mCTC` 加了 `!i_ne`，防止 NE+ SCLC 被 mCTC last-write 覆盖。

V14a 推荐同步加入:

```r
!i_ne & !i_sclc_identity
```

即:

```r
is_mctc <- safe_logical(
    z_aneu & (v$epi <= dyn_thr_epi) & !i_ne & !i_sclc_identity & !any_hema_moat &
    (gm("percent.plastic") > dyn_thr_plastic) &
    !is_dbl & !is_mgk & !fatal_trash)
```

### 5.8 LP-CTC clone purity gate

先计算 clone-level anchor stats:

```r
lp_min_count <- as.integer(thr$lp_ctc$clone_min_count %||% 2L)
lp_min_purity <- as.numeric(thr$lp_ctc$clone_min_purity %||% 0.05)

anchor_malignant_clones <- character(0)
lp_ctc_purity_gated_candidates <- 0L
anchor_clone_purity_stats <- data.frame()

if (has_numbat_clone) {
  clone_ids <- meta$Numbat_Clone
  valid_clone <- !is.na(clone_ids) & nzchar(clone_ids)
  clone_ids_valid <- clone_ids[valid_clone]
  anchor_valid <- (is_ctc_base | is_ctm)[valid_clone]
  clone_ctc_count <- tapply(as.integer(anchor_valid), clone_ids_valid, sum, na.rm = TRUE)
  clone_total <- tapply(rep(1L, length(clone_ids_valid)), clone_ids_valid, sum, na.rm = TRUE)
  clone_purity <- clone_ctc_count / pmax(clone_total, 1)

  pure_anchor_clones <- names(clone_purity)[
    clone_purity >= lp_min_purity &
      clone_ctc_count >= lp_min_count
  ]

  anchor_malignant_clones <- unique(meta$Numbat_Clone[
    (is_ctc_base | is_ctm) &
      valid_clone &
      (meta$Numbat_Clone %in% pure_anchor_clones)
  ])
}
```

建议把 stats 压缩成 audit-friendly 字符串或 JSON list，而不是在 audit JSONL 中塞复杂 R data.frame。

`clone_min_purity = 0.05` 是初始 release 参数，必须通过 benchmark 校准。实现时同时记录通过 gate 的 clone size 分布；如果大 clone 中出现低 purity 泄漏，再另行评估 size-adaptive purity gate，例如 `clone_size > 100` 时提高到 0.10 或 0.15。

最低 audit 内容:

```r
anchor_clone_count_total
anchor_clone_count_pass
anchor_clone_purity_min
anchor_clone_purity_median
anchor_clone_purity_max
lp_ctc_anchor_clone_size_min
lp_ctc_anchor_clone_size_median
lp_ctc_anchor_clone_size_max
lp_ctc_clone_min_count
lp_ctc_clone_min_purity
```

### 5.9 LP-CTC candidate gate

LP-CTC 应排除经典 epithelial / NE 身份突破的细胞，也排除 immature-neutrophil-like cells；不要排除 SCLC-P/Y，因为 SCLC-P/Y 髓系拟态细胞可能正是 LP-CTC 需要保留的对象:

```r
lp_ctc_candidate_base <- safe_logical(
  guard_base &
    any_hema_moat &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    !is.na(meta$Numbat_Clone) &
    nzchar(meta$Numbat_Clone)
)

is_lp_ctc <- if (lp_ctc_eligible) {
  safe_logical(
    lp_ctc_candidate_base &
      (meta$Numbat_Clone %in% anchor_malignant_clones)
  )
} else {
  safe_logical(rep(FALSE, nrow(meta)))
}
```

No-clone candidate audit:

```r
lp_ctc_candidate_no_clone <- safe_logical(
  guard_base &
    any_hema_moat &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    (is.na(meta$Numbat_Clone) | !nzchar(meta$Numbat_Clone))
)
lp_ctc_candidate_no_clone_total <- sum(lp_ctc_candidate_no_clone, na.rm = TRUE)
```

These cells must not be promoted to LP-CTC. Keep them visible through audit, and optionally through an unresolved-LP pool, because a high no-clone count means LP-CTC sensitivity is limited by Numbat clone assignment.

Immature-neutrophil exclusion audit:

```r
lp_ctc_im_neu_vetoed <- sum(
  guard_base &
    any_hema_moat &
    !((v$epi > dyn_thr_epi) | i_ne) &
    is_immature_neu &
    !is.na(meta$Numbat_Clone) &
    nzchar(meta$Numbat_Clone) &
    (meta$Numbat_Clone %in% anchor_malignant_clones),
  na.rm = TRUE
)
```

Clone purity exclusion audit:

```r
lp_ctc_purity_gated_candidates <- sum(
  guard_base &
    any_hema_moat &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    !is.na(meta$Numbat_Clone) &
    nzchar(meta$Numbat_Clone) &
    !(meta$Numbat_Clone %in% anchor_malignant_clones),
  na.rm = TRUE
)
```

### 5.10 CAIN / immature-neutrophil clone-context metric

Do not add as a primary `Final_Subtype` in V14a unless benchmark and biological review explicitly approve it.

Instead compute:

```r
immature_neu_clone_context <- safe_logical(
  z_dip &
    is_immature_neu &
    !already_classified &
    !is.na(meta$Numbat_Clone) &
    nzchar(meta$Numbat_Clone) &
    (meta$Numbat_Clone %in% anchor_malignant_clones)
)
```

Audit only:

```r
immature_neu_clone_context_total = sum(immature_neu_clone_context, na.rm = TRUE)
```

If the maintainer later decides this must become a visible report category, use a restrained label:

- `Immature-Neu-like (clone context)`
- `克隆背景相关未成熟中性粒样细胞`

Avoid claiming MDSC unless existing MDSC functional gates are satisfied.

---

## 6. R/07 AUCell 更新

AUCell remains phenotype-level only.

Replace `sclc_subtype_sets` with:

```r
sclc_subtype_sets <- list(
  SCLC_A = c("FOXA2", "NKX2.1", "PROX1", "SEZ6", "ISL1", "RET", "CALCA",
             "INSM1", "CHGA", "SYP"),
  SCLC_N = c("NHLH1", "SEMA6A", "NTNG2", "CHRNA3", "LSAMP", "NTRK2", "MYC",
             "NEUROD2"),
  SCLC_P = c("POU2F3", "AVIL", "CHAT", "SOX9", "ASCL2", "POU2AF2", "DCLK1", "TRPM5"),
  SCLC_Y = c("YAP1", "WWTR1", "CTGF", "CYR61", "CAV1", "REST", "ITGAV", "AXL")
)
```

Notes:

- SCLC-P/Y AUCell gene sets should match identity axes for interpretability.
- SCLC-A/N remain phenotype descriptions and do not become independent gates in V14a.
- `MYC` remains acceptable in SCLC-N AUCell phenotype layer, but should not be used as a primary identity gate because activated immune cells can express it.

---

## 7. Audit 字段

### 7.1 `run_v12_classification()` return list

Add returned fields:

```r
dyn_thr_im_neu = dyn_thr_im_neu,
im_neu_anchor_median = median(v$im_neu[anchor_mask], na.rm = TRUE),
im_neu_anchor_mad = mad(v$im_neu[anchor_mask], constant = 1.4826, na.rm = TRUE),
dyn_thr_sclc_p = dyn_thr_sclc_p,
dyn_thr_sclc_y = dyn_thr_sclc_y,
i_immature_neu_total = sum(is_immature_neu, na.rm = TRUE),
i_ery_total = sum(i_ery, na.rm = TRUE),
erythroid_marker_set_present = paste(intersect(config$identity_axes$Erythroid %||% character(0), rownames(layer_data)), collapse = ","),
i_sclc_p_total = sum(i_sclc_p, na.rm = TRUE),
i_sclc_y_total = sum(i_sclc_y, na.rm = TRUE),
lp_ctc_im_neu_vetoed = lp_ctc_im_neu_vetoed,
lp_ctc_purity_gated_candidates = lp_ctc_purity_gated_candidates,
anchor_clone_count_total = anchor_clone_count_total,
anchor_clone_count_pass = anchor_clone_count_pass,
anchor_clone_purity_min = anchor_clone_purity_min,
anchor_clone_purity_median = anchor_clone_purity_median,
anchor_clone_purity_max = anchor_clone_purity_max,
lp_ctc_clone_min_count = lp_min_count,
lp_ctc_clone_min_purity = lp_min_purity,
immature_neu_clone_context_total = sum(immature_neu_clone_context, na.rm = TRUE),
lp_ctc_candidate_no_clone_total = sum(lp_ctc_candidate_no_clone, na.rm = TRUE),
lp_ctc_anchor_clone_size_min = lp_ctc_anchor_clone_size_min,
lp_ctc_anchor_clone_size_median = lp_ctc_anchor_clone_size_median,
lp_ctc_anchor_clone_size_max = lp_ctc_anchor_clone_size_max,
sclc_y_end_high_total = sum(sclc_y_end_high, na.rm = TRUE),
sclc_y_str_high_total = sum(sclc_y_str_high, na.rm = TRUE),
sclc_y_mye_high_total = sum(sclc_y_mye_high, na.rm = TRUE),
sclc_y_plt_chimera_total = sum(sclc_y_plt_chimera, na.rm = TRUE),
pct_immature_neu = 100 * mean(is_immature_neu, na.rm = TRUE)
```

### 7.2 `classification_complete` audit block

Add:

```r
dyn_thr_im_neu = round(cls$dyn_thr_im_neu %||% NA_real_, 4),
im_neu_anchor_median = round(cls$im_neu_anchor_median %||% NA_real_, 4),
im_neu_anchor_mad = round(cls$im_neu_anchor_mad %||% NA_real_, 4),
dyn_thr_sclc_p = round(cls$dyn_thr_sclc_p %||% NA_real_, 4),
dyn_thr_sclc_y = round(cls$dyn_thr_sclc_y %||% NA_real_, 4),
i_immature_neu_total = as.integer(cls$i_immature_neu_total %||% 0L),
i_ery_total = as.integer(cls$i_ery_total %||% 0L),
erythroid_marker_set_present = cls$erythroid_marker_set_present %||% "",
i_sclc_p_total = as.integer(cls$i_sclc_p_total %||% 0L),
i_sclc_y_total = as.integer(cls$i_sclc_y_total %||% 0L),
lp_ctc_im_neu_vetoed = as.integer(cls$lp_ctc_im_neu_vetoed %||% 0L),
lp_ctc_purity_gated_candidates = as.integer(cls$lp_ctc_purity_gated_candidates %||% 0L),
anchor_clone_count_total = as.integer(cls$anchor_clone_count_total %||% 0L),
anchor_clone_count_pass = as.integer(cls$anchor_clone_count_pass %||% 0L),
anchor_clone_purity_min = round(cls$anchor_clone_purity_min %||% NA_real_, 4),
anchor_clone_purity_median = round(cls$anchor_clone_purity_median %||% NA_real_, 4),
anchor_clone_purity_max = round(cls$anchor_clone_purity_max %||% NA_real_, 4),
lp_ctc_clone_min_count = as.integer(cls$lp_ctc_clone_min_count %||% 2L),
lp_ctc_clone_min_purity = round(cls$lp_ctc_clone_min_purity %||% 0.05, 4),
immature_neu_clone_context_total = as.integer(cls$immature_neu_clone_context_total %||% 0L),
lp_ctc_candidate_no_clone_total = as.integer(cls$lp_ctc_candidate_no_clone_total %||% 0L),
lp_ctc_anchor_clone_size_min = as.integer(cls$lp_ctc_anchor_clone_size_min %||% NA_integer_),
lp_ctc_anchor_clone_size_median = round(cls$lp_ctc_anchor_clone_size_median %||% NA_real_, 2),
lp_ctc_anchor_clone_size_max = as.integer(cls$lp_ctc_anchor_clone_size_max %||% NA_integer_),
sclc_y_end_high_total = as.integer(cls$sclc_y_end_high_total %||% 0L),
sclc_y_str_high_total = as.integer(cls$sclc_y_str_high_total %||% 0L),
sclc_y_mye_high_total = as.integer(cls$sclc_y_mye_high_total %||% 0L),
sclc_y_plt_chimera_total = as.integer(cls$sclc_y_plt_chimera_total %||% 0L),
pct_immature_neu = round(cls$pct_immature_neu %||% 0, 3)
```

### 7.3 Benchmark tracked fields

Add to `scripts/benchmark_summarize.py::_TRACKED_FIELDS`:

```python
"lp_ctc_im_neu_vetoed",
"lp_ctc_purity_gated_candidates",
"i_immature_neu_total",
"im_neu_anchor_median",
"im_neu_anchor_mad",
"i_ery_total",
"i_sclc_p_total",
"i_sclc_y_total",
"immature_neu_clone_context_total",
"anchor_clone_count_total",
"anchor_clone_count_pass",
"lp_ctc_candidate_no_clone_total",
"lp_ctc_anchor_clone_size_median",
"lp_ctc_anchor_clone_size_max",
"sclc_y_end_high_total",
"sclc_y_str_high_total",
"sclc_y_mye_high_total",
"sclc_y_plt_chimera_total",
"pct_immature_neu",
```

Do not track every floating threshold unless the delta table remains readable. At minimum track counts and pass/fail-relevant values.

---

## 8. Benchmark Expectations

### 8.1 Part A expectations

For healthy negative controls:

```yaml
lp_ctc_total: {max: 0}
```

Add warn-only monitoring:

```yaml
lp_ctc_im_neu_vetoed: {min: 0}
lp_ctc_purity_gated_candidates: {min: 0}
i_immature_neu_total: {min: 0}
im_neu_anchor_median: {min: 0}
im_neu_anchor_mad: {min: 0}
i_ery_total: {min: 0}
lp_ctc_candidate_no_clone_total: {min: 0}
pct_immature_neu: {min: 0}
```

Do not require `lp_ctc_im_neu_vetoed > 0` as a hard PASS condition across all benchmark samples. A clean sample may legitimately have no immature-neutrophil LP-CTC candidates.

Better release criterion:

- healthy negative LP-CTC remains 0
- no new CTC / CHC / CAML / unresolved FAIL
- any decrease in patient LP-CTC is explained by `lp_ctc_im_neu_vetoed` or clone purity audit
- high `lp_ctc_candidate_no_clone_total` is discussed as Numbat-limited LP sensitivity, not silently ignored
- high `lp_ctc_anchor_clone_size_max` with LP-CTC inflation triggers clone-composition review and possible size-adaptive purity follow-up
- high `dyn_thr_im_neu` / `im_neu_anchor_median` / `im_neu_anchor_mad` with low `i_immature_neu_total` triggers CellBender and ambient RNA review for threshold inflation
- `i_ery_total` and `erythroid_marker_set_present` are reviewed when chemotherapy, hemolysis, or marrow-stress context suggests nRBC/erythroblast enrichment

### 8.2 Part B expectations

For healthy negative controls:

```yaml
i_sclc_p_total: {max: 0}
i_sclc_y_total: {max: 0}
sclc_y_end_high_total: {max: 0}
sclc_y_str_high_total: {max: 0}
sclc_y_mye_high_total: {max: 0}
sclc_y_plt_chimera_total: {max: 0}
```

If strict zero is too brittle after first observed run, move to warn bounds and justify:

```yaml
i_sclc_p_total: {max: 2}
i_sclc_y_total: {max: 2}
sclc_y_end_high_total: {max: 2}
sclc_y_str_high_total: {max: 2}
sclc_y_mye_high_total: {max: 2}
sclc_y_plt_chimera_total: {max: 2}
```

Part B review must inspect SCLC-Y positive cells by epi/end/str/myeloid/platelet-chimera context. If SCLC-Y positives in healthy or non-SCLC samples are mostly endothelial, stromal, myeloid/DC-like, PLA-like, or MGK-like, treat that as panel leakage or require a written biological explanation even if the raw count is within a permissive warn bound.

SCLC-P does not get an additional hard gate in V14a. If benchmark reveals SCLC-P false positives in healthy samples, first add monitoring for the tuft-like core 4 genes (`POU2F3`, `AVIL`, `CHAT`, `TRPM5`) before considering an `i_sclc_p_strict` gate.

For spike-in samples currently in the six-sample panel:

- HeLa and A549 are not SCLC sensitivity truth sets.
- They can test specificity and non-regression of broad CTC recovery.
- They cannot prove SCLC-P/Y sensitivity.

For release-grade Part B, add or separately run at least one SCLC-positive validation sample:

- SCLC cell line spike-in if available.
- Known SCLC patient sample with independent clinical annotation.
- If neither exists, mark Part B as specificity-validated but sensitivity-pending.

---

## 9. Benchmark Run Strategy

### 9.1 Parse / config checks

Use the conda environment path:

```bash
~/miniconda3/envs/sc_env/bin/Rscript -e 'yaml::read_yaml("configs/run_config.yaml"); parse(file="R/07_run_aucell.R"); parse(file="R/08_clinical_report.R")'
```

### 9.2 Part A benchmark

Because Part A adds `Immature_Neu` identity axis, rerun must include lineage scoring.

Recommended:

```bash
bash scripts/run_benchmark.sh --from lineage --label v14a_part_a
```

If `--from lineage` is not supported by the runner, inspect `run_pipeline.sh` step names and use the earliest supported step that reruns `R/02_lineage_scoring.R`.

Do not use:

```bash
bash scripts/run_benchmark.sh --from report --label v14a_part_a
```

That would skip UCell recomputation and leave `Identity_Immature_Neu` absent.

### 9.3 Part B benchmark

Part B adds `SCLC_P` and `SCLC_Y` identity axes and updates AUCell sets.

Recommended:

```bash
bash scripts/run_benchmark.sh --from lineage --label v14a_part_b
```

If AUCell step is downstream of lineage in the normal pipeline, this will also refresh SCLC subtype scores. If not, clear the AUCell/report done markers according to rerun checkpoint discipline.

### 9.4 Summary comparison

Use:

```bash
python3 scripts/benchmark_summarize.py --config configs/benchmark_panel.yaml --label v14a_part_a
python3 scripts/benchmark_summarize.py --config configs/benchmark_panel.yaml --label v14a_part_b
```

If a dedicated `--compare` option exists locally, compare:

- `v14a_part_a` vs latest V14 baseline
- `v14a_part_b` vs `v14a_part_a`

Otherwise use the generated Deltas-vs-previous section from benchmark history.

---

## 10. Docs 更新

### 10.1 `docs/rare_cell_strategy_v14.md`

Add a V14a section after LP-CTC:

Required content:

1. `Immature_Neu` gene set and rationale.
2. LP-CTC now requires:
   - clone anchor count >= `thresholds.lp_ctc.clone_min_count`
   - clone anchor purity >= `thresholds.lp_ctc.clone_min_purity`
   - `!is_immature_neu`
3. New audit fields:
   - `lp_ctc_im_neu_vetoed`
   - `lp_ctc_purity_gated_candidates`
   - `anchor_clone_count_total`
   - `anchor_clone_count_pass`
4. SCLC-P/Y identity axes:
   - gene sets
   - strict thresholding
   - participation in `is_ctc_base` / `is_ctm`
   - exclusion from `anchor_mask`
5. CAIN / immature-neutrophil clone-context remains exploratory unless validation promotes it.
6. Per-sample aMAD contract: rare-cell gates use per-sample anchor backgrounds even if upstream multi-sample integration exists.
7. Report evidence-stack table distinguishing classic CTC, LP-CTC, mCTC, unresolved-LP, and immature-neutrophil clone-context.

### 10.2 `docs/benchmark_panel.md`

Add the new audit fields to the available field table and mention:

- SCLC-P/Y identity axes require SCLC-positive validation for sensitivity.
- Existing HeLa/A549 spike-ins only cover non-SCLC broad CTC non-regression.
- SCLC-Y specificity review must include `sclc_y_end_high_total`, `sclc_y_str_high_total`, and `sclc_y_plt_chimera_total`.
- SCLC-Y myeloid/DC context monitoring must include `sclc_y_mye_high_total`.
- LP-CTC sensitivity review must include `lp_ctc_candidate_no_clone_total`.
- DLD size-enrichment review must include `pct_immature_neu`, with treatment/inflammation context when available.
- Immature_Neu ambient inflation review must include `im_neu_anchor_median` and `im_neu_anchor_mad`.
- nRBC/erythroblast review must include `i_ery_total` and `erythroid_marker_set_present`; consider adding `TFRC` to Erythroid only after benchmark.
- `pct_immature_neu` warn bounds should be stratified by `treatment_status` / infection-inflammation context rather than one universal threshold.
- `unresolved-LP` candidates are visible early-warning signals; do not set a clinical hard threshold until cohort distributions are available.

### 10.3 `docs/archive/v14_plans/v14a_codex_plan.md`

This file is the implementation plan, not the authoritative strategy contract. After implementation, `docs/rare_cell_strategy_v14.md` remains the source of truth.

---

## 11. Execution Phases

### Phase 0: Preflight

Checklist:

- Read `dld-scrna-analysis` skill.
- Read `dld-rare-cell-calling` skill.
- Read `dld-benchmark-regression` skill.
- Confirm current `docs/rare_cell_strategy_v14.md` matches code baseline.
- Confirm benchmark runner step names before choosing `--from`.

Deliverable:

- No code behavior change.
- Optional note in implementation log with chosen rerun start point.

### Phase 1: Config + Docs Contract

Files:

- `configs/run_config.yaml`
- possibly `configs/benchmark_panel.yaml`

Changes:

1. Add `Immature_Neu`, `SCLC_P`, `SCLC_Y` identity axes.
2. Add `thresholds.lp_ctc`.
3. Add `thresholds.amad.im_neu_n_mads`, `sclc_p_n_mads`, `sclc_y_n_mads`.
4. Update `docs_contract.strategy_docs` to include V14.

Validation:

```bash
~/miniconda3/envs/sc_env/bin/Rscript -e 'yaml::read_yaml("configs/run_config.yaml")'
```

### Phase 2: Part A LP-CTC Repair

Files:

- `R/08_clinical_report.R`
- `scripts/benchmark_summarize.py`
- `configs/benchmark_panel.yaml`
- `docs/rare_cell_strategy_v14.md`
- `docs/benchmark_panel.md`

Changes:

1. Read `Identity_Immature_Neu`.
2. Add `dyn_thr_im_neu`, `is_immature_neu`.
3. Add clone purity gate to `anchor_malignant_clones`.
4. Add `!is_immature_neu` to LP-CTC.
5. Add audit fields and tracked fields.
6. Update V14 strategy docs.

Validation:

```bash
~/miniconda3/envs/sc_env/bin/Rscript -e 'parse(file="R/08_clinical_report.R")'
bash scripts/run_benchmark.sh --from lineage --label v14a_part_a
```

Release criteria:

- No FAIL in six-sample benchmark.
- Healthy negative `lp_ctc_total = 0`.
- Any LP-CTC decrease has audit explanation.
- Summary Status matrix and Deltas-vs-previous are attached to change description.

### Phase 3: Part B SCLC-P/Y Identity

Files:

- `R/08_clinical_report.R`
- `R/07_run_aucell.R`
- `scripts/benchmark_summarize.py`
- `configs/benchmark_panel.yaml`
- `docs/rare_cell_strategy_v14.md`
- `docs/benchmark_panel.md`

Changes:

1. Read `Identity_SCLC_P`, `Identity_SCLC_Y`.
2. Add SCLC-P/Y thresholds.
3. Update `anchor_mask`.
4. Update `any_tumor`, `is_mgk`, `is_ctc_base`, `is_ctm`, `is_mctc`, `is_lp_ctc`.
5. Update AUCell SCLC subtype sets.
6. Add audit fields and tracked fields.
7. Update docs.

Validation:

```bash
~/miniconda3/envs/sc_env/bin/Rscript -e 'parse(file="R/07_run_aucell.R"); parse(file="R/08_clinical_report.R")'
bash scripts/run_benchmark.sh --from lineage --label v14a_part_b
```

Release criteria:

- No unexplained FAIL in six-sample benchmark.
- Healthy negatives have no or bounded SCLC-P/Y positives.
- HeLa/A549 broad CTC recovery does not regress.
- SCLC sensitivity remains explicitly marked pending unless SCLC-positive validation is added.

### Phase 4: Optional SCLC-Positive Validation

Trigger:

- Available SCLC spike-in or SCLC patient sample.

Minimum validation:

1. Confirm SCLC-P/Y axis scores are not active in healthy WBC controls beyond expected background.
2. Confirm known SCLC-positive sample has SCLC-P/Y or NE identity where biologically expected.
3. Compare against AUCell SCLC subtype phenotype scores.
4. Report false-positive / false-negative interpretation in restrained medical language.

Deliverable:

- Separate benchmark label, for example `v14a_sclc_validation`.
- Summary notes added to `docs/rare_cell_strategy_v14.md` or a linked validation note.

---

## 12. Non-Goals For V14a

Not implemented in this plan:

1. NCAM1 / CD56 conditional release.
   - Reason: NK false-positive risk remains high.
   - Revisit only with SCLC-specific validation and strong NK/T exclusion.
2. SCLC-A / SCLC-N as independent identity gates.
   - Reason: pan-NE already covers most A/N biology; ASCL1/NEUROD1 dropout risk is high.
3. Python QC rescue expansion.
   - Reason: V14 already has apoptotic NE-CTC rescue; change would affect preprocessing and requires QC companion skill plus broader rerun.
4. CAIN as a primary `Final_Subtype`.
   - Reason: clone-context immature neutrophil evidence is not yet strong enough for a new main classification category.

---

## 13. Risk Register

| Risk | Where | Mitigation |
|---|---|---|
| Identity axis name mismatch | Config / R/08 | Use YAML keys `Immature_Neu`, `SCLC_P`, `SCLC_Y`; read `Identity_<key>` |
| New UCell columns absent in cached objects | Benchmark rerun | Start from lineage or clear lineage/report done markers |
| LP-CTC over-tightening reduces true positives | Part A | Audit `lp_ctc_im_neu_vetoed`, `lp_ctc_purity_gated_candidates`, compare patient deltas |
| SCLC-P/Y false positives in WBC | Part B | strict n_mads=5, anchor exclusion, healthy negative expectations |
| SCLC-Y leakage into CEC/CAF/PLA/MGK contexts | Part B | purified identity set, `i_sclc_y_strict`, audit end/str/plt-chimera context |
| SCLC sensitivity unproven | Part B | Mark pending unless SCLC-positive sample is added |
| LP-CTC sensitivity limited by missing Numbat clone | Part A | Audit `lp_ctc_candidate_no_clone_total`; keep unresolved-LP candidates visible |
| LP-CTC large-clone low-purity leakage | Part A | Audit anchor clone size distribution; consider size-adaptive purity only after benchmark evidence |
| Immature_Neu ambient threshold inflation | Phase 0 / R08 | Audit `im_neu_anchor_median` and `im_neu_anchor_mad`; review CellBender fallback/noisy ambient logs |
| DLD size-enrichment confounds immature neutrophils / erythroid cells | Phase 0 / R08 | Audit `pct_immature_neu`; keep erythroid in `fatal_trash`, not `any_leuko` |
| nRBC / erythroblast front-door leakage | R08 config / audit | Audit `i_ery_total` and marker availability; evaluate `TFRC` as Erythroid support only with benchmark |
| CAIN overclaiming | Part C | audit-only metric, no primary subtype without validation |
| Benchmark fields invisible | Audit / summarizer | Update `_TRACKED_FIELDS`, expectations, benchmark docs |
| Docs-code drift | All phases | Update `docs/rare_cell_strategy_v14.md` in same change as code |

---

## 14. Final Acceptance Checklist

Before V14a can be considered complete:

- [ ] `configs/run_config.yaml` has `Immature_Neu`, `SCLC_P`, `SCLC_Y`.
- [ ] `configs/run_config.yaml` has `thresholds.lp_ctc.clone_min_count` and `clone_min_purity`.
- [ ] `docs_contract.strategy_docs` includes `docs/rare_cell_strategy_v14.md`.
- [ ] `R/08_clinical_report.R` parses.
- [ ] `R/07_run_aucell.R` parses.
- [ ] `R/08_clinical_report.R` writes all new audit fields.
- [ ] `classification_complete` includes SCLC-Y context, LP-CTC no-clone, LP anchor clone size, and `pct_immature_neu` audit fields.
- [ ] `classification_complete` includes Immature_Neu anchor background and erythroid/nRBC audit fields.
- [ ] `scripts/benchmark_summarize.py::_TRACKED_FIELDS` includes new count fields.
- [ ] `configs/benchmark_panel.yaml` includes updated expected/warn bounds.
- [ ] `docs/benchmark_panel.md` documents new fields.
- [ ] `docs/rare_cell_strategy_v14.md` documents LP-CTC V14a repair and SCLC-P/Y identity axes.
- [ ] Part A benchmark summary has no unexplained FAIL.
- [ ] Part B benchmark summary has no unexplained FAIL.
- [ ] Healthy negative controls retain `lp_ctc_total = 0`.
- [ ] SCLC-P/Y sensitivity is either validated with SCLC-positive data or explicitly marked pending.
- [ ] No NCAM1/CD56 identity gate was added.
- [ ] CAIN / immature-neutrophil clone-context remains audit-only unless separately approved with validation.
