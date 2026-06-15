# DLD V14a: 稀有细胞分层识别策略（LP-CTC 修复 + SCLC-P/Y 身份轴）

> **本文地位**: V14a 是在 V14.0 基础上的目标完成态策略说明。它保留 V13/V14 已验证的 CEC/TEC、CAF/CF、CAML/CHC/TIC、MDSC、PLA、NE-CTC 与 LP-CTC 框架，在此基础上修复 LP-CTC 对未成熟粒细胞和低纯度 clone 的敏感点，把 SCLC-P 从 AUCell 表型层提升为严格身份轴；SCLC-Y 因在健康 WBC 中背景过高，仅保留在 AUCell 表型层。
>
> - 新读者读本文 + `docs/pan_leukocyte_strategy_v4.md` + `docs/benchmark_panel.md` 即可掌握 V14a 完成后的稀有细胞识别策略。
> - V14.0 逻辑参见 `docs/rare_cell_strategy_v14.md`。
> - V13 基础逻辑与 V12.0 → V12.8 补丁历史参见 `docs/rare_cell_strategy_v13.md` / `docs/rare_cell_strategy_v12.md`。
> - V14a 详细实施计划已归档至 `docs/archive/v14_plans/v14a_codex_plan.md`。
> - 本文是**目标策略合同草案**；在代码、配置、audit、benchmark 全部同步前，不应把本文单独视为已上线行为。
>
> **V14a 核心变更摘要**:
>
> | 变更 | 影响通道 | 文件 |
> |---|---|---|
> | 新增 `Identity_Immature_Neu` | LP-CTC 排除锁、审计 | `configs/run_config.yaml`, `R/02_lineage_scoring.R` 自动生成, `R/08_clinical_report.R` |
> | LP-CTC clone purity gate | LP-CTC anchor clone 资格 | `configs/run_config.yaml::thresholds.lp_ctc`, `R/08_clinical_report.R` |
> | LP-CTC `!is_immature_neu` 排除 | LP-CTC 假阳性控制 | `R/08_clinical_report.R` |
> | 新增 `Identity_SCLC_P`（6 基因净化版） | SCLC-P CTC、CTM、MGK 排除 | `configs/run_config.yaml`, `R/08_clinical_report.R` |
| `SCLC_Y` benchmark 发现不适合血液 identity gate，已移出 `identity_axes` | 仅保留 AUCell 表型层 | `configs/run_config.yaml`, `R/07_run_aucell.R` |
> | SCLC subtype AUCell 扩充 | 表型描述层 | `R/07_run_aucell.R` |
> | immature-neutrophil clone-context audit | 探索性审计，不作为主分类 | `R/08_clinical_report.R`, `scripts/benchmark_summarize.py` |
> | benchmark 字段同步 | release 合同 | `scripts/benchmark_summarize.py`, `configs/benchmark_panel.yaml`, `docs/benchmark_panel.md` |

---

## 0. V14a 总体原则

V14a 延续 V13/V14 的三条底线:

1. **过滤保持宽，恶性标签保持严**。可疑细胞尽量保留到末端分类，但 CTC / CTM / LP-CTC 等恶性相关标签必须有多层证据。
2. **任何身份调用都使用本批次背景模型**。除配置中的保底参数外，终末分类不使用固定生物阈值；所有身份阳性均由 anchor-aMAD、rank-based UCell 或正交物理 burden 支持。
3. **健康对照和 spike-in 是策略边界的一部分**。健康对照监控假阳性，spike-in 监控回收灵敏度；SCLC-P/Y 新轴若缺少 SCLC 阳性样本，只能声明特异性和非回归通过，不能声明 SCLC 灵敏度完成。

V14a 相比 V14.0 的设计意图:

- LP-CTC 仍然保留，因为 SCLC-Y/I 或其他谱系重编程肿瘤细胞可能丢失上皮和 NE 信号，同时获得血系样印记。
- LP-CTC 不再只靠“同 clone 有经典 CTC/CTM”这一个条件，而是增加 clone purity 和 immature-neutrophil 排除，避免把幼稚粒细胞背景或低纯度 clone 内白细胞纳入。
- SCLC-P/Y 不再只作为 AUCell 报告层表型，而是成为严格身份轴，参与 CTC / CTM 的实体瘤身份证据。
- 未成熟粒细胞相关信号不直接改名为 MDSC，也不直接成为强分类类别；只在 clone context 中作为探索性审计与报告线索。

所有 aMAD 阈值和 anchor 背景均按 **per-sample** 计算。即使上游存在多样本整合、批次校正或联合可视化，终末 rare-cell gate 也不能把多个样本混成一个 anchor 池；否则健康背景、治疗状态和 DLD 富集偏好会互相污染，破坏阈值语义。

---

## 1. Phase 0 — 脱污染、QC 与 SCLC 易碎细胞保留

执行载体仍为:

- `python/01_qc_ambient.py`
- `python/02_doublet_rescue.py`
- `python/03_normalization.py`
- `R/02_lineage_scoring.R`

V14a 不修改 Python Phase 0 主逻辑。V14.0 已有 NE-CTC 高 MT 凋亡态挽救路径；V14c SCLC rescue patch 将该路径扩展为宽 SCLC 易碎细胞保留面板:

- CellBender 仍为主路径；失败时必须显式记录 fallback。
- 标准 QC 继续使用动态 MT / nFeature / rescue score。
- `ne_ctc_markers` 继续用于高 MT 但 SCLC/NE/上皮/增殖证据充分的可疑 CTC 保留。当前宽 rescue panel 为 `SYP`, `CHGA`, `CHGB`, `INSM1`, `DLL3`, `ASCL1`, `NKX2-1`, `UCHL1`, `ENO2`, `NCAM1`, `KRT8`, `KRT18`, `KRT19`, `EPCAM`, `MKI67`, `TOP2A`, `PCNA`, `MCM2`。
- V14c SCLC QC-delay 试验将 rescue cap 放宽到 `rescue_max_mt: 35`、`rescue_min_nfeature: 150`。标准 QC 门不变；该放宽只作用于 rescue 路径。
- 该 panel 只决定是否把高 MT 易碎细胞带入下游；不生成 `Identity_Neuroendocrine`，不改变 `Final_Subtype`，也不能单独支持 SCLC/CTC 恶性标签。

V14a 不在身份判定层解禁 `NCAM1/CD56`。原因:

- `NCAM1` 在外周血 NK 细胞中有高表达背景。
- 在泛癌种 DLD-chip 管线中，单纯把 `NCAM1` 放入 `identity_axes.Neuroendocrine` 会显著增加 NK 假阳性风险。
- V14c SCLC rescue patch 允许 `NCAM1` 进入 QC rescue，是为了避免高 MT SCLC 易碎细胞在 Phase 0 丢失；下游仍需 CNV、上皮/NE/SCLC-P 身份、血系排除和审计证据共同支持。

---

## 2. 身份轴与动态阈值

### 2.1 UCell identity axes

所有 identity axis 均在 `configs/run_config.yaml::identity_axes` 定义，由 `R/02_lineage_scoring.R` 自动生成 `Identity_<axis_key>` metadata 列。

V14a 新增两个轴:

```yaml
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
  - POU2AF2
  - DCLK1
  - TRPM5
```

对应下游变量:

| YAML key | metadata | R/08 连续值 | R/08 阳性布尔 |
|---|---|---|---|
| `Immature_Neu` | `Identity_Immature_Neu` | `v$im_neu` | `is_immature_neu` |
| `SCLC_P` | `Identity_SCLC_P` | `v$sclc_p` | `i_sclc_p` |

命名必须保持上述形式。不要使用 `SCLC_P_Identity` 等别名，以免 R/02 生成的列名与 R/08 读取名不一致。

**SCLC-Y 未加入 identity gate**：V14a benchmark 发现 `YAP1`, `WWTR1`, `REST` 在健康外周血 WBC 中于 5σ 阈值下有约 17% 细胞阳性（`i_sclc_y_total` = 666/3788），无法在血液样本中作为特异 identity gate。`SCLC_Y` 已从 `identity_axes` 移除，仅保留在 `R/07_run_aucell.R::sclc_subtype_sets` 作为表型描述层。待 SCLC 阳性样本验证后重新评估。

**SCLC-P gene set**：核心 4 基因 `POU2F3`, `AVIL`, `CHAT`, `TRPM5` 加上 2 个辅助基因 `POU2AF2`, `DCLK1`（dropout 场景下提高 UCell rank 稳定性，WBC 背景极低）。V14a benchmark 实测健康阴性 `i_sclc_p_total` ≤ 20（占 0.5%），在 warn:{max:30} 范围内，视为可接受的 6 基因 UCell 背景噪声。`SOX9`（DC/髓系有背景表达）和 `ASCL2`（记忆 T 细胞有背景）已从 identity axis 移除。

### 2.2 Anchor mask

V14a anchor 仍以 diploid、非双胞、血系印记存在、低肿瘤/低伪影背景细胞作为 aMAD 参照。新增轴必须同步排除出 anchor:

```r
anchor_mask <- z_dip & !is_dbl & has_hema_imprint &
    (v$epi < ip) & (v$str < ip) & (v$end < ip) &
    (v$art < ip) & (v$plt < ip) &
    (v$ery < ip) & (v$ne < ip) &
    (v$im_neu < ip) &
    (v$sclc_p < ip) &
    !(v$plasma > pmax(v$mye, v$lym, v$neu))
```

设计语义:

- `v$im_neu < ip`: 防止 immature granulocyte-rich 样本抬高未成熟粒细胞背景阈值。
- `v$sclc_p < ip`: 防止真正 SCLC-P 细胞污染白细胞背景（SCLC-Y 已移出 identity_axes，不需要单独排除）。
- `v$ne < ip`: 继承 V14，防止 NE ambient 或 NE CTC 污染 anchor。

### 2.3 动态阈值

V14a 新增两组动态阈值:

```r
dyn_thr_im_neu <- get_dynamic_threshold(v$im_neu, anchor_mask, n_mads = im_neu_n_mads)
is_immature_neu <- safe_logical(v$im_neu > dyn_thr_im_neu)

dyn_thr_sclc_p <- get_dynamic_threshold(v$sclc_p, anchor_mask, n_mads = sclc_p_n_mads)
i_sclc_p       <- safe_logical(v$sclc_p > dyn_thr_sclc_p)
```

推荐配置:

```yaml
thresholds:
  amad:
    im_neu_n_mads: 4
    sclc_p_n_mads: 5
```

解释:

- `Immature_Neu` 是排除锁，偏向敏感识别潜在未成熟粒细胞背景。
- `SCLC_P` 是肿瘤身份轴，必须使用 strict 档，避免白细胞背景进入恶性通道。
- `SCLC_Y` 已从 `identity_axes` 移除，不产生动态阈值（`v$sclc_y` 在 R/08 中以防御性读取方式返回 0）。

`Immature_Neu` 阈值需要额外监控 ambient inflation。早幼粒/中性粒细胞在 DLD 物理处理或样本制备中容易破裂，释放 MPO/ELANE/PRTN3/AZU1 等游离 RNA；如果 CellBender 脱污染不足，anchor 池的 `v$im_neu` 背景会整体升高，导致 `dyn_thr_im_neu` 被推高，排除锁反而变钝。V14a 因此应记录 anchor-level 背景:

```r
im_neu_anchor_median <- median(v$im_neu[anchor_mask], na.rm = TRUE)
im_neu_anchor_mad <- mad(v$im_neu[anchor_mask], constant = 1.4826, na.rm = TRUE)
```

Benchmark 中若出现 `dyn_thr_im_neu` / `im_neu_anchor_median` 异常升高而 `i_immature_neu_total` 很低，应按 threshold inflation 风险解释，并回看 Phase 0 ambient removal 日志。

---

## 3. 基因组 CNV 证据与 clone 语义

V14a 不改变 InferCNV / GMM / Numbat 的基本层级:

1. InferCNV 提供表达层大跨度 CNV 信号。
2. GMM 与健康白细胞分位数共同确定候选恶性细胞。
3. Numbat 使用 BAF + expression 正交验证，写入 `CNV_Verify_Status`, `Numbat_Clone`, `Numbat_p_cnv`。Numbat 的表达参照（`lambdas_ref`）现优先从本次 run 的二倍体 WBC 参照细胞（`base_cand`，即 InferCNV 参照群中 `CNV_Z_Score < 0.5` 的细胞）内部构建，使用 `numbat::aggregate_counts()` 生成与 `ref_hca` 格式一致的比例矩阵；当 `base_cand` 不足 50 个细胞时退化到外部 `ref_hca`。详见 `docs/numbat_integration_design.md §2.2a`。

**InferCNV 参照拆分（Phase C，DLD-Activated Neutrophil-like 相关）**：`R/03_fetch_references.R` 现将 `Ref_Neutrophil` 拆分为三个子组——`Ref_Neutrophil_Resting`、`Ref_Neutrophil_DLD_Activated`、`Ref_Neutrophil_Immature`——供 InferCNV 用于计算表达基线包络（min-max envelope）。当任一子组低于 `min_ref_per_group` 时，显式降级回单一 `Ref_Neutrophil` 并写入日志（不可静默）。拆分依据：成熟中性粒中以 NF-κB 炎症轴（CXCL8/IL1B/NFKBIA/TNFAIP3）的原始 count 总和为代理，在 `is_neut` 池内按中位数二分为激活态与静息态。`PanLeuko_Class` 列不变（始终使用 `Ref_Neutrophil`），避免 `R/09_pan_leuko.R` 受影响。详见 `docs/archive/improvement/DLD_activated_neutrophil_like_cells.md §6` 和 `docs/pan_leukocyte_strategy_v4.md`。

**CNV 伪影风险审计字段（Phase B）**：`R/08_clinical_report.R` 的 `run_v12_classification()` 在 `Classification_Audit` 中为 `CNV_Verify_Status == "Refuted_Artifact"` 且 `Identity_Neutrophil > threshold` 的细胞写入专属标注："CNV-refuted neutrophil-like: ... consistent with DLD-chip activation-compatible expression-CNV artifact"，与其他 refuted 候选区分。`classification_complete` audit 写入三个新计数字段：
- `dld_neu_refuted_cnv_total`：中性粒身份 + Refuted_Artifact 细胞数
- `dld_neu_low_complexity_total`：中性粒身份 + nCount_RNA 低于样本中位数的细胞数
- `dld_neu_cnv_artifact_risk_total`：中性粒身份 + Refuted_Artifact + CNV_Z_Score ≥ 0.5（宽泛 CNV 信号但已被 Numbat 拒绝）细胞数

这三个字段是 Phase C（参照拆分）前后的对比基线，不影响分类结果。

V14a 对 clone 语义新增约束:

- `Numbat_Clone` 是 LP-CTC 的必要条件之一，但不是单独充分条件。
- clone ID 必须由经典 CTC/CTM anchor 提供资格。
- anchor clone 必须满足最小 anchor count 和 clone purity。
- 对 `z_dip` 且 `is_immature_neu` 的细胞，即使它出现在某个 clone context 中，也不能直接表述为恶性 clone 成员；只能作为探索性 clone-context signal。

---

## 4. 复合布尔掩码

V14a 在 V14 的 `any_tumor` 基础上加入 SCLC-P identity:

```r
i_sclc_identity      <- i_sclc_p                               # SCLC-Y 已移出 identity gate
i_tumor_identity     <- i_epi | i_str | i_ne | i_sclc_identity
tumor_identity_break <- (v$epi > dyn_thr_epi) | i_ne | i_sclc_identity

any_tumor <- i_tumor_identity
```

变量语义:

| 变量 | 语义 | 消费方 |
|---|---|---|
| `i_sclc_identity` | SCLC-P strict 身份轴阳性（V14a 仅 SCLC-P；SCLC-Y 已移出 identity gate） | CTC / CTM / MGK / LP-CTC |
| `i_tumor_identity` | 上皮、基质、NE、SCLC-P 任一肿瘤身份阳性 | CEC 排除、audit |
| `tumor_identity_break` | 可进入经典 CTC/CTM 的实体瘤身份突破 | CTC / CTM / MGK / LP-CTC |
| `is_immature_neu` | 未成熟粒细胞初级颗粒基因轴阳性 | LP-CTC 排除、探索性 audit |

V14a 中血系相关掩码分工如下:

| 掩码 | 定义语义 | 主要用途 |
|---|---|---|
| `any_leuko` | strict-aMAD 白细胞谱系阳性；V14a 加入 `is_immature_neu` | classic CTC 前门排除 |
| `has_hema_imprint` | Hema_Imprint 任一基因的 winner-takes-all 血系印记 | 低强度血系背景识别 |
| `any_hema_moat` | `any_leuko | has_hema_imprint | is_immature_neu` | CTM/mCTC/unresolved 排除；LP-CTC 反向作为正向条件 |
| `any_blood` | 泛血液底色，含血小板；V14a 加入 `is_immature_neu` | 审计与辅助解释 |

`Immature_Neu` 必须织入底层血系护城河，防止早幼粒/未成熟粒细胞在成熟白细胞 marker 弱表达时从 classic CTC 前门漏入。工程实现时应避免 stale read: 在 `is_immature_neu` 计算后立即生成 V14a 版本的掩码，并确保后续所有 gate 只使用更新后的名字。

```r
any_blood_v14a <- any_blood | is_immature_neu
any_leuko_v14a <- any_leuko | is_immature_neu
any_hema_moat_v14a <- any_hema_moat | is_immature_neu
```

本文后续出现的 `any_blood`, `any_leuko`, `any_hema_moat` 均指 V14a 更新后的语义；代码实现可选择重赋值，但必须保证所有消费方在更新之后读取。

`fatal_trash` 的 V13/V14 语义保持不变。

---

## 5. CTC family

### 5.1 CTC-Naked / CTC-Cloaked

V14a 的经典 CTC 不再局限于上皮或 NE:

```r
is_ctc_base <- safe_logical(
  z_aneu &
    tumor_identity_break &
    !is_dbl &
    !any_leuko &
    !fatal_trash &
    !is_mgk
)

is_naked_ctc <- is_ctc_base & (v$plt <= dyn_thr_plt)
is_cloaked_ctc <- is_ctc_base & (v$plt > dyn_thr_plt)
```

解释:

- `z_aneu` 提供恶性核型基础。
- `tumor_identity_break` 提供上皮 / NE / SCLC-P 任一严格身份证据（SCLC-Y 已移出 identity gate）。
- `!any_leuko` 保持 classic CTC 不被明确白细胞谱系覆盖。
- 血小板高低只决定 Naked / Cloaked 亚型，不决定是否为 CTC。

### 5.2 CTM

```r
is_ctm <- safe_logical(
  z_aneu &
    tumor_identity_break &
    is_dbl &
    !any_hema_moat &
    !chimera_epi_hema_core &
    !fatal_trash &
    !is_mgk
)
```

V14a 中 SCLC-P/Y 阳性的双胞恶性团块可进入 CTM，但仍需排除明确肿瘤-免疫嵌合核心，避免和 CHC/TIC/CAML 竞争。

### 5.3 mCTC

V14a 保留 mCTC 作为上皮静默、血系静默、结构塑性高、CNV 阳性的恶性通道，但避免覆盖已有 NE 或 SCLC-P/Y 身份:

```r
is_mctc <- safe_logical(
  z_aneu &
    (v$epi <= dyn_thr_epi) &
    !i_ne &
    !i_sclc_identity &
    !any_hema_moat &
    (gm("percent.plastic") > dyn_thr_plastic) &
    !is_dbl &
    !is_mgk &
    !fatal_trash
)
```

设计语义:

- mCTC 是无明确上皮 / NE / SCLC-P/Y 正向身份突破的恶性塑性通道。
- 若 SCLC-P/Y 已经阳性，优先进入 CTC/CTM，而不是被 mCTC 后续赋值覆盖。

### 5.4 LP-CTC

LP-CTC 是 V14 引入的谱系可塑性 CTC 通道。V14a 保留该类别，但把 clone anchor 资格和候选细胞排除条件收紧。

#### LP.1 生物学动机

部分 SCLC-Y/I 或高度谱系重编程肿瘤细胞可能:

- 丢失上皮 identity；
- 丢失或降低 NE identity；
- 获得血系样或髓系样转录印记；
- 仍与经典 CTC/CTM 属于同一恶性 clone context。

这些细胞会被 `any_hema_moat` 排除在常规 CTC / CTM / mCTC 外。LP-CTC 通过“经典 CTC/CTM anchor clone + CNV context + 非 immature-neutrophil”保留这一类可疑恶性细胞。

#### LP.2 Clone anchor purity

V14.0 的 anchor clone 只要求同 clone 中存在经典 CTC/CTM。V14a 新增:

```yaml
thresholds:
  lp_ctc:
    clone_min_count: 2
    clone_min_purity: 0.05
```

计算语义:

```r
clone_ctc_count <- count((is_ctc_base | is_ctm) per Numbat_Clone)
clone_total <- count(all cells per Numbat_Clone)
clone_purity <- clone_ctc_count / clone_total

pure_anchor_clones <- clones with:
  clone_ctc_count >= clone_min_count
  clone_purity >= clone_min_purity
```

只有 `pure_anchor_clones` 可成为 LP-CTC 担保 clone。

`clone_min_purity = 0.05` 是初始 release 参数，不是生物学常数。它对 clone size 有明显几何依赖:

- 小 clone 中通常由 `clone_min_count >= 2` 主导，例如 10-cell clone 需要 2 个 classic CTC/CTM，实际 purity 为 20%。
- 大 clone 中 `0.05` 可能偏松，例如 200-cell clone 只需要 10 个 classic CTC/CTM。

因此 V14a 必须记录通过 gate 的 clone size 分布，并在 benchmark 后评估是否需要 size-adaptive purity。若大 clone 中出现低 purity LP-CTC 泄漏，可考虑对 `clone_size > 100` 的 clone 提高 purity 门槛到 0.10 或 0.15；该调整必须作为后续策略变化另行 benchmark。

Benchmark Part A 应特别查看 `lp_ctc_anchor_clone_size_max`。若 Numbat 将数百个免疫/粒系细胞划入同一大 clone，固定 5% purity 可能让大量背景细胞获得 LP-CTC 资格；这种情况应作为 release blocker 处理，优先评估 size-adaptive purity，而不是放宽 expectation。

落地代码必须先使用 valid mask 去除 `NA` / 空 clone ID，再做 `tapply()` 或 `table()`:

```r
valid_mask <- !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone)
clone_ids_valid <- meta$Numbat_Clone[valid_mask]
anchor_valid <- (is_ctc_base | is_ctm)[valid_mask]
clone_ctc_count <- tapply(as.integer(anchor_valid), clone_ids_valid, sum, na.rm = TRUE)
clone_total <- tapply(rep(1L, length(clone_ids_valid)), clone_ids_valid, sum, na.rm = TRUE)
```

不要把 `NA` / 空 clone ID 卷入 clone purity 分母。

#### LP.3 Candidate gate

```r
lp_ctc_candidate_base <- safe_logical(
  guard_base &
    any_hema_moat &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    !is.na(meta$Numbat_Clone) &
    nzchar(meta$Numbat_Clone)
)

is_lp_ctc <- safe_logical(
  lp_ctc_candidate_base &
    (meta$Numbat_Clone %in% anchor_malignant_clones)
)
```

候选池还需拆出 no-clone 可见项:

```r
lp_ctc_candidate_no_clone <- safe_logical(
  guard_base &
    any_hema_moat &
    !((v$epi > dyn_thr_epi) | i_ne) &
    !is_immature_neu &
    (is.na(meta$Numbat_Clone) | !nzchar(meta$Numbat_Clone))
)
```

`lp_ctc_candidate_no_clone` 不应 promote 为 LP-CTC；它表示满足 LP-CTC 其他表型/护城河条件、但缺少 Numbat clone context 的细胞。若数量相对 `lp_ctc_total` 不可忽略，应进入 audit 和可见 unresolved-LP pool，提示 LP-CTC 灵敏度可能受 Numbat clone assignment 限制。

解释:

- `any_hema_moat` 在 LP-CTC 中是正向条件，表示细胞被常规血系排除层挡住。
- LP-CTC 只排除经典 epithelial / NE 身份突破，不排除 SCLC-P/Y。这样 SCLC-P/Y 细胞在发生髓系拟态并被 `any_hema_moat` 挡住 classic CTC/CTM 时，仍可通过 clone-context 进入 LP-CTC。
- `!is_immature_neu` 是 V14a 新增排除锁，防止初级颗粒基因阳性的未成熟粒细胞进入 LP-CTC。
- clone anchor 必须通过 count 与 purity 两道要求。

#### LP.4 报告与计数

- `Final_Subtype`: `LP-CTC (Lineage-Plasticity)`
- 不并入 `ctc_total` 伞变量。
- 报告中可与 CTC family 并列呈现，但必须标注为 clone-context supported。
- 若 LP-CTC 数量下降，必须通过 audit 字段解释是 immature-neutrophil veto 还是 clone purity gate 导致。

---

## 6. SCLC-P/Y 身份轴与 SCLC 表型层

### 6.1 V14a benchmark 结论：仅 SCLC-P 进入 identity gate；SCLC-Y 暂留表型层

V14.0 中 SCLC-A/N/P/Y 只在 AUCell 层表型评分。V14a 原计划把 SCLC-P 与 SCLC-Y/I 同时加入 identity axes，但 benchmark 显示 YAP1/WWTR1/REST（SCLC-Y 基因集）在健康外周血 WBC 中背景过高，5σ 阈值下 17% 健康细胞阳性，无法用作特异 identity gate。

**SCLC-P**（POU2F3-lineage）已加入 identity axis：可表现为 tuft-like，可能缺少典型上皮或 NE 强信号，且 6 基因集在血液中的健康背景可接受（≤0.5% 阳性率）。

**SCLC-Y**（YAP1/WWTR1-lineage）保留在 AUCell 表型层，不进入 identity gate：YAP/TAZ-like 表型对外周血 WBC 特异性不足，benchmark 验证后如有 SCLC 阳性样本可重新评估。

V14a 不把 SCLC-A/N 独立加入 identity gate:

- SCLC-A/N 通常由 pan-NE 轴覆盖。
- ASCL1 / NEUROD1 自身在 scRNA-seq 中有 dropout 风险。
- A/N 更适合作为 AUCell 表型描述层，而不是单独 gate。

### 6.2 CTC / CTM 平权

SCLC-P 进入 `tumor_identity_break`:

```r
tumor_identity_break <- (v$epi > dyn_thr_epi) | i_ne | i_sclc_p
```

因此:

- SCLC-P 单体可进入 `is_ctc_base`。
- SCLC-P 双胞可进入 `is_ctm`。
- SCLC-P 阳性细胞不会被 mCTC 覆盖。
- SCLC-P 阳性且未被血系护城河阻断的细胞优先进入 classic CTC/CTM。
- SCLC-P 阳性但出现髓系拟态、被 `any_hema_moat` 阻断 classic CTC/CTM 的细胞，仍可在 clone anchor 支持下进入 LP-CTC。

> `sclc_y_*` audit 字段（`i_sclc_y_total`, `sclc_y_end_high_total` 等）在代码中保留，但因 `SCLC_Y` 不在 `identity_axes`，所有输出均为 0，可作为占位符供后续重新引入时使用。

### 6.3 MGK 排除同步

V14a 把 SCLC-P 与 Immature_Neu 纳入 `dominates_plt` 对抗和 MGK 排除（不含 SCLC-Y，已移出 identity）:

```r
dominates_plt <- v$plt > pmax(v$mye, v$lym, v$neu, v$epi, v$ne, v$sclc_p, v$im_neu)

is_mgk <- safe_logical(
  (v$plt > dyn_thr_plt) &
    dominates_plt &
    (nFeature_RNA > dyn_thr_capacity) &
    !tumor_identity_break &
    !fatal_trash
)
```

这样可减少 SCLC-P 细胞或未成熟粒细胞-血小板团块因血小板相关转录信号或高转录容量被误入 MGK。

### 6.4 AUCell 表型层

V14a 扩充 `R/07_run_aucell.R::sclc_subtype_sets`:

```r
sclc_subtype_sets <- list(
  SCLC_A = c("FOXA2", "NKX2-1", "PROX1", "SEZ6", "ISL1", "RET", "CALCA",
             "INSM1", "CHGA", "SYP"),
  SCLC_N = c("NHLH1", "SEMA6A", "NTNG2", "CHRNA3", "LSAMP", "NTRK2", "MYC",
             "NEUROD2"),
  SCLC_P = c("POU2F3", "AVIL", "CHAT", "SOX9", "ASCL2", "POU2AF2", "DCLK1", "TRPM5"),
  SCLC_Y = c("YAP1", "WWTR1", "CTGF", "CYR61", "CAV1", "REST", "ITGAV", "AXL")
)
```

AUCell 输出用于表型解释和报告，不直接替代 strict identity gate。

SCLC-Y AUCell 集保留完整表型基因（YAP1, WWTR1, CTGF, CYR61, CAV1, REST, ITGAV, AXL），用于表型描述。SCLC-Y identity axis（`identity_axes.SCLC_Y`）则已从配置中移除，两者相互独立。

---

## 7. 未成熟粒细胞 clone-context 信号

V14a 不新增 `Paraneoplastic_PMN_MDSC` 或强分类 `Clone_Associated_Immature_Neu`。

原因:

- MDSC 需要功能性免疫抑制证据，例如既有 PMN-MDSC 逻辑中的 suppressive burden、HLA-DR loss 等。
- `Immature_Neu` 只说明初级颗粒基因轴阳性，不足以证明 MDSC 功能。
- `z_dip` 未成熟粒细胞与恶性 clone 共现，最多支持样本层或 clone-context 线索，不能直接证明该细胞属于恶性 clone。

V14a 仅保留探索性 audit:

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

报告建议:

- 可称为 `clone-context immature neutrophil-like cells`。
- 中文可写作 `克隆背景相关未成熟中性粒样细胞`。
- 只作为探索性免疫背景线索，不进入主 rare-cell 分类总表，除非后续 SCLC cohort benchmark 和正交验证支持升级。

---

## 8. 其他稀有细胞通道与 V14a 的关系

V14a 不改变以下 V13/V14 通道的核心定义:

| 通道 | V14a 关系 |
|---|---|
| CEC / TEC | 继承 V13 内皮 burden + UCell 三路结构；`any_tumor` 扩展后，SCLC-P 阳性细胞不应进入良性 CEC |
| CAF / CF | 继承 V13 `CAF_Core`, `CAF_Imprint`, stroma burden 逻辑 |
| CAML / CHC / TIC | 继承 V14 嵌合框架。**V14a 修订**：CAML gate 和 `chimera_tumor_hema_single_core`（单体 CHC/TIC 救援分支）改为只使用 epi+NE chimera，不使用 SCLC-P/Y chimera。原因：SCLC-P/Y chimera 弱档（2σ）在高 ambient 样本中导致健康 WBC doublet 误入 CAML/TIC。CHC/TIC double-branch 仍使用完整 `chimera_tumor_hema_core`（含 SCLC-P chimera）。|
| PLA | 继承 V13 platelet chimera + platelet burden 锁 |
| M-MDSC / PMN-MDSC | 继承既有功能性免疫抑制定义；`Immature_Neu` 不自动等于 PMN-MDSC |
| unresolved tumor-like compartments | 继承 V13 可见池策略，不因 V14a 新轴被静默删除 |
| MGK | `dominates_plt` 加入 SCLC-P 和 `Immature_Neu` 对抗（不含 SCLC-Y，已移出 identity）|

---

## 9. Final_Subtype 输出顺序

V14a 推荐保持 V14 的主分类顺序，只在 CTC family 和 LP-CTC 内部更新 gate 条件:

1. 技术双胞 / 明确伪影
2. CEC / TEC
3. CAF / CF
4. CAML / PLA / CHC / TIC
5. MDSC
6. MGK
7. CTC-Naked / CTC-Cloaked
8. CTM
9. mCTC
10. LP-CTC
11. unresolved tumor-like / leukocyte-lineage / Numbat residual pools
12. background WBC

`LP-CTC` 应在已命名通道之后追加，并更新 `already_classified` 后重算 `guard_base`，避免 LP-CTC 同时进入 unresolved pools。

`immature_neu_clone_context` 不应在 V14a 作为 `Final_Subtype` 覆写任何主分类。

---

## 10. Audit 字段

V14a `classification_complete` 至少新增以下字段:

```text
dyn_thr_im_neu
dyn_thr_sclc_p
dyn_thr_sclc_y
i_immature_neu_total
im_neu_anchor_median
im_neu_anchor_mad
i_ery_total
erythroid_marker_set_present
i_sclc_p_total
i_sclc_y_total
lp_ctc_im_neu_vetoed
lp_ctc_purity_gated_candidates
anchor_clone_count_total
anchor_clone_count_pass
anchor_clone_purity_min
anchor_clone_purity_median
anchor_clone_purity_max
lp_ctc_clone_min_count
lp_ctc_clone_min_purity
immature_neu_clone_context_total
lp_ctc_candidate_no_clone_total
lp_ctc_anchor_clone_size_min
lp_ctc_anchor_clone_size_median
lp_ctc_anchor_clone_size_max
sclc_y_end_high_total
sclc_y_str_high_total
sclc_y_mye_high_total
sclc_y_plt_chimera_total
pct_immature_neu
```

> （以上 `sclc_y_*` 字段在代码中保留但因 SCLC_Y 不在 identity_axes 全部为 0；仅作为占位符供后续重新引入）

字段语义:

| 字段 | 语义 |
|---|---|
| `i_immature_neu_total` | 全样本 `Immature_Neu` strict/dynamic 阳性数量 |
| `im_neu_anchor_median` / `im_neu_anchor_mad` | `Immature_Neu` anchor 背景，用于识别 ambient-driven threshold inflation |
| `i_ery_total` / `erythroid_marker_set_present` | 红系排除锁规模与实际可用红系 marker；用于 nRBC/erythroblast 风险审计 |
| `i_sclc_p_total` | SCLC-P strict identity 阳性数量（健康阴性实测 8-20，warn:{max:30}）|
| `i_sclc_y_total` | SCLC-Y strict identity 阳性（因 SCLC_Y 移出 identity_axes，当前恒为 0）|
| `lp_ctc_im_neu_vetoed` | 原本处于 LP-CTC clone context、但因 immature-neutrophil 排除锁被排除的候选数量 |
| `lp_ctc_purity_gated_candidates` | 因 clone purity / anchor count 不达标而未进入 LP-CTC 的候选数量 |
| `anchor_clone_count_total` | 有 Numbat clone 的候选 clone 总数 |
| `anchor_clone_count_pass` | 满足 LP-CTC anchor purity / count 的 clone 数 |
| `anchor_clone_purity_*` | clone-level 经典 CTC/CTM anchor purity 分布 |
| `immature_neu_clone_context_total` | 探索性 clone-context immature neutrophil-like cell 数量 |
| `lp_ctc_candidate_no_clone_total` | 满足 LP-CTC 其他条件、但 `Numbat_Clone` 缺失的候选数 |
| `lp_ctc_anchor_clone_size_*` | 通过 LP-CTC anchor gate 的 clone size 分布 |
| `sclc_y_end_high_total` / `sclc_y_str_high_total` / `sclc_y_mye_high_total` / `sclc_y_plt_chimera_total` | SCLC-Y 阳性背景监控（均为 0；占位符供后续引入时使用）|
| `pct_immature_neu` | 样本级 immature-neutrophil-like 细胞比例，用于 DLD 富集与治疗状态解释 |

这些字段必须同步进入 `scripts/benchmark_summarize.py::_TRACKED_FIELDS` 中的关键 count 字段。浮点阈值可选择性进入 delta，避免 summary 过度拥挤。

---

## 11. Benchmark 合同

V14a 是分类策略变化，必须通过六样本 benchmark。

### 11.1 Part A release criteria

**V14a Part A 实测结果（2026-05-01，label: v14a_part_a）**：
- `overall=WARN`（非 FAIL）
- 两个健康阴性 PASS；lp_ctc_total = 0 ✓
- 唯一 WARN：`CTC_20260103_1_xingeyuan` Numbat 无输出（numbat_tumor_cells_n=0）——该问题为预存在状态，与 V14a 策略变更无关
- Part A release criteria 全部满足

Part A 涉及 `Immature_Neu` 和 LP-CTC gate，最低要求:

- 六样本 benchmark 无 unexplained FAIL。
- 两个 healthy negative 样本 `lp_ctc_total = 0`。
- CTC / CHC / CAML / CEC / TEC / CAF / unresolved 等既有指标无不可解释回归。
- 若 patient sample LP-CTC 下降，需由 `lp_ctc_im_neu_vetoed` 或 `lp_ctc_purity_gated_candidates` 解释。
- 不要求 `lp_ctc_im_neu_vetoed > 0` 作为硬通过条件；干净样本可以没有被 veto 的候选。
- 若 `lp_ctc_anchor_clone_size_max` 很大且伴随 LP-CTC 异常升高，必须审阅 clone purity 与 clone composition，必要时转入 size-adaptive purity 方案。
- 若 `dyn_thr_im_neu`、`im_neu_anchor_median` 或 `im_neu_anchor_mad` 异常升高，同时 `i_immature_neu_total` 偏低，应审阅 CellBender / ambient RNA 日志，避免 Immature_Neu 排除锁因 threshold inflation 失效。

### 11.2 Part B release criteria

**注**：V14a 实施后发现 SCLC-Y identity axis 不适合血液样本（见 §6.1），故 Part B 仅涵盖 SCLC-P identity axis 的 specificity 验证；SCLC-Y 灵敏度验证延至 SCLC 阳性样本可用时另行进行。

Part B 涉及 SCLC-P identity axis，最低要求:

- 六样本 benchmark 无 unexplained FAIL。
- healthy negative 样本 `i_sclc_p_total` 为 0 或落在预先登记的 warn 上限内（实测 8-20，warn:{max:30}）。
- `i_sclc_y_total` 因 SCLC_Y 移出 identity_axes，预期全部为 0。
- HeLa / A549 spike-in broad CTC recovery 不下降。
- 若没有 SCLC-positive validation sample，必须在变更说明中写明: SCLC-P 灵敏度尚未完成 release-grade 验证；SCLC-Y sensitivity-pending（待 SCLC 阳性样本）。

### 11.3 Rerun 起点

新增 `identity_axes` 后不能只从 report 重跑。必须从能重新执行 `R/02_lineage_scoring.R` 的阶段开始，或按 checkpoint discipline 清理相应 `.done`。

推荐:

```bash
bash scripts/run_benchmark.sh --from lineage --label v14a_part_a
bash scripts/run_benchmark.sh --from lineage --label v14a_part_b
```

如 runner 不支持 `--from lineage`，使用最早能刷新 UCell identity metadata 的步骤。

**已知陷阱**：`run_pipeline.sh --from lineage` 只清除 `lineage.done` 本身，不自动清理下游 `aucell.done`/`report.done`/`pan_leuko.done`。必须手动删除。使用 `scripts/ops/run_benchmark_v14a.sh` 脚本会自动处理此问题。

**stale Identity_* 列**：`R/02_lineage_scoring.R` 现在会在每次运行后删除不在当前 `identity_axes` 中的旧 `Identity_*` 列（V14a 新增）。如果使用旧版 R/02（无此清理逻辑），需手动删除 normalized RDS 并重新运行 bridge 以清除 stale 列。

---

## 12. 报告语言

V14a 报告应继续使用克制医学表述:

- `consistent with`
- `suggestive of`
- `supported by`
- `not sufficient to conclude`

不应写成:

- 单个 SCLC-P/Y marker 即证明 SCLC。
- `Immature_Neu` 阳性即 PMN-MDSC。
- clone-context immature neutrophil-like cell 即恶性 clone 成员。
- LP-CTC 与 classic CTC 完全同等确定性。

推荐报告分层:

| 层级 | 报告表述 | 证据栈 |
|---|---|---|
| classic CTC / CTM | CNV-backed malignant epithelial/NE/SCLC identity cells | aneuploidy + tumor identity (epi/NE/SCLC-P/Y) + CNV support |
| LP-CTC | clone-context supported lineage-plastic CTC-like cells | aneuploidy + blood/hema moat + malignant anchor clone context + Numbat clone; no independent epithelial/NE identity |
| mCTC | CNV-backed mesenchymal/plastic CTC-like cells without epithelial/NE/SCLC identity breakthrough | aneuploidy + plastic/stromal burden + CNV support; no identity breakthrough |
| unresolved-LP candidate | LP-like candidate without Numbat clone assignment | LP-CTC-like gate context but no clone evidence; not promoted |
| immature-neutrophil clone-context | exploratory immune-background signal, not a primary malignant cell class | immature-neutrophil identity + clone context; insufficient for malignant classification |

---

## 12.1 DLD 富集偏好与治疗状态

DLD-chip size-based enrichment 会天然富集大细胞和大细胞团。V14a 报告和 benchmark 解释必须显式考虑:

- CTC / CTM / CAML 是目标富集对象。
- granulocytes，尤其 band cells、promyelocytes、myelocytes 和治疗后左移粒系前体，可能显著上升。
- megakaryocytes、巨大血小板团和 PLA-like platelet aggregates 可被富集。
- erythroblasts / reticulocytes 在化疗后、溶血或骨髓应激状态下也可能进入 DLD 富集。

`Immature_Neu` panel 用 MPO/ELANE/PRTN3/AZU1/CAMP/DEFA4 覆盖初级颗粒与相关抗菌肽程序，但治疗状态会改变 baseline。因此 `pct_immature_neu` 应作为 sample-level audit/warn 字段，并按治疗状态或感染/炎症背景解释。

`pct_immature_neu` 的 benchmark warn 上限不应使用全队列统一常数；应在 `configs/benchmark_panel.yaml::benchmark_expectations` 或后续 cohort expectation 中按 `treatment_status` / infection-inflammation context 分层登记。早期没有治疗分层信息时，只作为 warn 和解释字段，不作为 promotion blocker。

Erythroid identity 不并入 `any_leuko`。红系/红细胞碎片通过 `fatal_trash <- i_art | i_ery` 独立排除；若样本存在 erythroblast/reticulocyte 富集，应在 QC 和报告 caveat 中说明。

红系轴应覆盖有核红细胞和幼红细胞，而不仅是成熟红细胞血红蛋白背景。当前配置至少应包含 `ALAS2`, `GYPA` 与 HBA/HBB 轴；V14a 实施时应评估加入 `TFRC` (`CD71`) 作为 nRBC/erythroblast 支持 marker。由于 `TFRC` 也可见于增殖细胞或部分肿瘤细胞，加入前必须 benchmark，并作为红系 identity axis 的辅助基因，而不是单基因硬门。

`unresolved-LP candidate` 早期不设临床硬阈值。报告中可展示分布和相对趋势，但“多少算高”需要在积累患者队列、健康阴性和 spike-in 背景后再建立 sample-level warn 边界。

## 13. 与 V14.0 的关系

对不含 `Immature_Neu`、SCLC-P/Y、LP-CTC clone-context 候选的样本，V14a 与 V14.0 预期近似等价。

V14a 可能造成的有意变化:

1. LP-CTC 数下降: 未成熟粒细胞候选或低纯度 clone 候选被排除。
2. CTC / CTM 数上升: SCLC-P strict identity 阳性且 CNV 支持的细胞进入 classic CTC/CTM（SCLC-Y 已移出 identity gate，不参与此变化）。
3. MGK 数下降: 原本由 platelet dominance 捕获、但 SCLC-P 阳性的细胞退出 MGK。
4. `any_tumor` 相关排除更严格: SCLC-P 阳性细胞不再进入 CEC 等良性通道（SCLC-Y 因移出 identity gate 不参与）。
5. 新增 audit 字段提供解释链，而不是只看最终类别数。

这些变化必须在 benchmark summary 的 Deltas-vs-previous 中逐项解释。

---

## 14. 非目标项

V14a 不包括:

1. `NCAM1/CD56` 在身份判定层条件解禁。
2. SCLC-A / SCLC-N 独立身份门控。
3. 将宽 SCLC QC rescue panel 作为恶性分类证据消费。
4. 把 `Clone_Associated_Immature_Neu` 作为 `Final_Subtype` 主分类。
5. 放宽 benchmark expectation 来适配未解释的回归。

---

## 15. 最小上线清单

V14a 策略完成前，必须满足:

- [x] `configs/run_config.yaml` 新增 `Immature_Neu`, `SCLC_P`（SCLC_Y benchmark 发现不适合血液 identity gate，未加入）。
- [x] `configs/run_config.yaml` 新增 `thresholds.lp_ctc.clone_min_count`, `thresholds.lp_ctc.clone_min_purity`。
- [x] `configs/run_config.yaml::docs_contract.strategy_docs` 指向 `docs/rare_cell_strategy_v14.md` 或本文上线后的 V14a 文档。
- [x] `R/08_clinical_report.R` 读取新增 identity axes。
- [x] `R/08_clinical_report.R` 更新 `anchor_mask`, dynamic thresholds, `any_tumor`, MGK, CTC, CTM, mCTC, LP-CTC。
- [x] `R/07_run_aucell.R` 更新 SCLC subtype gene sets。
- [x] `classification_complete` 写入 V14a audit 字段。
- [x] `scripts/benchmark_summarize.py::_TRACKED_FIELDS` 跟进关键字段。
- [x] `configs/benchmark_panel.yaml::benchmark_expectations` 增加对应 expected / warn 边界。
- [x] `docs/benchmark_panel.md` 记录新增字段和 SCLC validation 边界。
- [x] 六样本 benchmark Part A 无 unexplained FAIL（overall=WARN，Part A release criteria 全部满足）。
- [x] 若无 SCLC-positive validation，明确写入 sensitivity pending。
- [x] CAML gate 和 chimera_tumor_hema_single_core 改用 epi+NE only chimera（V14a benchmark 修订）
- [x] R/02_lineage_scoring.R 新增 stale Identity_* 列清理
- [x] R/08 defensive sclc_y reading（config 中不存在 SCLC_Y 时返回 0）
- [x] Part A benchmark overall=WARN，Part A release criteria 全部满足
- [ ] Part B：SCLC-P specificity benchmark（待运行）；SCLC-Y sensitivity-pending（待 SCLC 阳性样本）
- [x] DLD-Neu Phase A/B：R/09 overlay + R/08 CNV 伪影审计字段（已实施并通过探测验证）
- [x] DLD-Neu Phase C：InferCNV 中性粒参照拆分（已实施，探测 PASS：RM260414-4 + RM260323-2 健康对照 CTC=0）
- [x] DLD-Neu Phase D：六样本 benchmark 回归（label=dld_neu_v1，overall=WARN，已豁免）
      WARN 说明：CTC_20260103_1_xingeyuan 的 numbat_tumor_cells_n=0 / numbat_cnv_seg_n=0
      为预存在问题（该样本无 pileup，Numbat 无法运行），与 DLD-neu Phase C 参照拆分无关，
      在本次改动之前的 benchmark（20260501T094532Z）中已同样存在。两个健康阴性对照
      CTC=0，两个 spike-in 样本 CTC>0，无新引入回归。
