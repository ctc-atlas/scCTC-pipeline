# V14a 实施计划（OpenCode Agent 版）

> **当前基线**：V14.0（`docs/rare_cell_strategy_v14.md`，代码 `R/08_clinical_report.R`）  
> **目标版本**：V14a  
> **需求来源**：`docs/archive/v14_plans/V14a_upgrade_suggestions.md`  
> **审查记录**：Oracle + Momus + Librarian × 2 轮审查（见 `.sisyphus/plans/v14a_plan.md`）  
> **用户决策**（2026-04-30）：
> - A4 克隆纯度：count ≥ **2**（不是 3），做成可配置项  
> - Part B 确认实施：有 SCLC 样本，且即将大量增加  
> - B2 基因集：在 V14.0 AUCell 集基础上扩充至 8 基因（见 §5）  
> - B3 NCAM1：保留为探索项，**本次不实施**  
> - B5 命名：`Paraneoplastic_PMN_MDSC` → `Clone_Associated_Immature_Neu`

---

## 1. V14.0 基准现状（已实现）

实施前必须理解的 V14.0 基线，**不要重复实现这些**：

| 已有功能 | 代码位置 | 备注 |
|---------|---------|------|
| `Identity_Neuroendocrine` UCell 轴（pan-NE）| `configs/run_config.yaml` L493-502 | SYP/CHGA/CHGB/INSM1/DLL3，覆盖 SCLC-A 和 SCLC-N |
| `v$ne` / `i_ne` 动态阈值 | `R/08_clinical_report.R` L515-516 | `n_mads=5`，strict |
| `is_ctc_base` NE 平权 | `R/08_clinical_report.R` L848-850 | `(v$epi > dyn_thr_epi) \| i_ne` |
| LP-CTC 克隆打捞（`is_lp_ctc`）| `R/08_clinical_report.R` L1105-1143 | 无纯度门，无 Immature_Neu 否决 |
| SCLC 四亚型 AUCell 表型评分 | `R/07_run_aucell.R` L30-35 | **仅表型层**，不参与 identity 门控 |
| NE 高 MT 凋亡特赦（Python）| `python/01_qc_ambient.py` | "Apoptotic NE-CTC rescue" 日志已确认 |
| `any_tumor` 含 `i_ne` | `R/08_clinical_report.R` L611 | `i_epi \| i_str \| i_ne` |
| ⚠️ NCAM1 永久排除注释 | `configs/run_config.yaml` L493-494 | 本次不推翻 |

---

## 2. V14a 变更范围一览

### Part A：LP-CTC 门控修复（必须，所有样本）

| # | 变更 | 文件 | 插入位置 |
|---|------|------|---------|
| A1 | 新增 `Immature_Neu` 基因集（6 基因）| `configs/run_config.yaml` | `identity_axes:` 节 |
| A2 | 计算 `dyn_thr_im_neu` + `is_immature_neu`（n_mads=4）| `R/08_clinical_report.R` | L515-516 之后（与其他 dyn_thr 同一代码块）|
| A3 | LP-CTC 门新增 `!is_immature_neu` 一票否决 | `R/08_clinical_report.R` | L1120（`is_lp_ctc` 赋值处）|
| A4 | 克隆纯度门（`clone_purity > 0.05 & count >= min_count`，默认 min_count=2）| `R/08_clinical_report.R` | L1110-1118（`anchor_malignant_clones` 计算处）|
| A5 | 纯度门参数进 config（`thresholds.lp_ctc.clone_min_count: 2`，`lp_ctc.clone_min_purity: 0.05`）| `configs/run_config.yaml` | `thresholds:` 节 |
| A6 | 新增审计字段：`lp_ctc_im_neu_vetoed` / `lp_ctc_purity_gated_candidates` / `anchor_clone_purity_stats` | `R/08_clinical_report.R` | `write_strategy_audit()` 调用处 |
| A7 | 策略文档同步更新（§LP-CTC 节追加"V14a 修复"小节）| `docs/rare_cell_strategy_v14.md` | §LP.3 之后 |

**benchmark 回归要求**：A3/A4 改变 LP-CTC 计数 → 必须通过 `bash scripts/run_benchmark.sh --label v14a_part_a`。

### Part B：SCLC 身份轴（确认实施，分步骤）

| # | 变更 | 文件 | 插入位置 |
|---|------|------|---------|
| B1 | 新增 `Identity_SCLC_P`（8 基因）+ `Identity_SCLC_Y`（8 基因）基因集 | `configs/run_config.yaml` | `identity_axes:` 节 |
| B2a | `v$sclc_p` / `v$sclc_y` 从 UCell metadata 读取（`R/02` 自动计算）；在 `R/08` 开头补充 `.gm()` 别名 | `R/08_clinical_report.R` | L236（与 `ne = .gm("Identity_Neuroendocrine")` 同处）|
| B2b | 计算 `dyn_thr_sclc_p` / `i_sclc_p` 和 `dyn_thr_sclc_y` / `i_sclc_y`（n_mads=5，strict）| `R/08_clinical_report.R` | L515-516 之后 |
| B2c | `anchor_mask` 加入 `(v$sclc_p < ip) & (v$sclc_y < ip)` 排除条件（防止 SCLC CTC 污染 anchor）| `R/08_clinical_report.R` | L419（`anchor_mask` 赋值处）|
| B2d | `any_tumor` 扩展：`i_epi \| i_str \| i_ne \| i_sclc_p \| i_sclc_y` | `R/08_clinical_report.R` | L611 |
| B2e | `is_ctc_base` 扩展：`(v$epi > dyn_thr_epi) \| i_ne \| i_sclc_p \| i_sclc_y` | `R/08_clinical_report.R` | L848-849 |
| B2f | `is_ctm` 同步扩展（与 `is_ctc_base` 对称）| `R/08_clinical_report.R` | L872 |
| B2g | `is_mgk` 排除条件扩展：`!((v$epi > dyn_thr_epi) \| i_ne \| i_sclc_p \| i_sclc_y)` | `R/08_clinical_report.R` | L841-844 |
| B2h | LP-CTC `is_lp_ctc` 的 `!(epi\|i_ne)` 扩展为 `!((v$epi > dyn_thr_epi) \| i_ne \| i_sclc_p \| i_sclc_y)` | `R/08_clinical_report.R` | L1120（A3 同一位置）|
| B3 | 新增分类：`is_cain`（Clone-Associated Immature Neu）| `R/08_clinical_report.R` | §3.7 MDSC 之后 |
| B4 | `is_cain` 审计字段：`cain_total` / `cain_clone_breakdown` | `R/08_clinical_report.R` | `write_strategy_audit()` |
| B5 | AUCell `sclc_subtype_sets` 更新（扩充至 librarian 推荐基因集）| `R/07_run_aucell.R` | L30-35 |
| B6 | 策略文档新增 §SCLC-P/Y 身份轴节 | `docs/rare_cell_strategy_v14.md` | §SCLC 亚型之后 |

**benchmark 回归要求**：B2e/B2f 改变 CTC/CTM 门控 → 必须通过 `bash scripts/run_benchmark.sh --label v14a_part_b`。

### Part C：探索项（本次不实施，仅记录）

| # | 构想 | 阻塞条件 | 预期工作量 |
|---|------|---------|----------|
| C1 | 条件解禁 NCAM1/CD56（SCLC config flag 下解禁，加 NK 排斥锁 + `FCGR3A` 排除 + aMAD 阈值替代 count>0）| 需要 SCLC 样本验证假阳性率 | 中（2–3 天）|

---

## 3. 执行顺序

```
Phase 1（config 准备，不改逻辑，可独立验证）:
  A1 → 新增 Immature_Neu 基因集
  A5 → 新增 lp_ctc 配置参数
  B1 → 新增 SCLC_P / SCLC_Y 身份轴基因集
  ↓
  验证: Rscript -e 'yaml::read_yaml("configs/run_config.yaml")' 无报错

Phase 2（R/08 LP-CTC 修复，包含原子提交）:
  A2 → dyn_thr_im_neu + is_immature_neu
  A3 → LP-CTC 一票否决 !is_immature_neu
  A4 → anchor_malignant_clones 纯度门
  A6 → 审计字段
  A7 → docs/rare_cell_strategy_v14.md 同步
  ↓
  验证: bash scripts/run_benchmark.sh --label v14a_part_a
  通过标准: 6 样本 Status 矩阵无 FAIL，delta-vs-v14 健康阴性对照 lp_ctc_total=0

Phase 3（SCLC 身份轴，依赖 Phase 2 通过后）:
  B2a-g → v$sclc_p/y 别名 + 动态阈值 + anchor_mask + any_tumor + is_ctc_base/ctm/mgk + is_lp_ctc
  B2h  → LP-CTC 门 SCLC-P/Y 排除
  B3   → is_cain 分类（Clone_Associated_Immature_Neu）
  B4   → cain 审计字段
  B5   → AUCell sclc_subtype_sets 扩充
  B6   → docs/rare_cell_strategy_v14.md §SCLC-P/Y 节
  ↓
  验证: bash scripts/run_benchmark.sh --label v14a_part_b
  通过标准: 无新增 FAIL；spike-in 阳性对照 SCLC-P/Y 细胞系出现在 CTC 计数中（如有）
```

---

## 4. 关键代码锚点（代理实施必读）

### A. LP-CTC 当前门控（`R/08_clinical_report.R` L1105–1143）

```r
# 当前 V14.0 锚点克隆逻辑（需在此处增加 A4 纯度门）
anchor_malignant_clones <- unique(meta$Numbat_Clone[
  (is_ctc_base | is_ctm) &          # ← B2e/B2f 之后这里会自动包含 SCLC-P/Y CTC
  !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone)
])

# 当前 is_lp_ctc 门（需在此处增加 A3 否决 + B2h SCLC 轴扩展）
is_lp_ctc <- if (lp_ctc_eligible) {
  safe_logical(
    guard_base &
    any_hema_moat &
    !((v$epi > dyn_thr_epi) | i_ne) &   # ← B2h: 扩展为 | i_sclc_p | i_sclc_y
    # ← A3: 在此加 !is_immature_neu
    !is.na(meta$Numbat_Clone) &
    (meta$Numbat_Clone %in% anchor_malignant_clones)  # ← A4: anchor_malignant_clones 计算已含纯度门
  )
}
```

### B. anchor_mask 定义（`R/08_clinical_report.R` L415–420）

```r
# 需要在此加入 B2c:
anchor_mask <- z_dip & !is_dbl & has_hema_imprint &
    (v$epi < ip) & (v$str < ip) & (v$end < ip) &
    (v$art < ip) & (v$plt < ip) & (v$ery < ip) &
    (v$ne  < ip) &                  # ← V14.0 已有
    # ← B2c: (v$sclc_p < ip) & (v$sclc_y < ip)
    !(v$plasma > pmax(v$mye, v$lym, v$neu))
```

### C. A4 纯度门代码模板

```r
# 读取配置（Phase 1 A5 写入后可用）
lp_min_count  <- thr$lp_ctc$clone_min_count  %||% 2L
lp_min_purity <- thr$lp_ctc$clone_min_purity %||% 0.05

# 计算克隆纯度
if (has_numbat_clone) {
  clone_ctc_count <- tapply(is_ctc_base | is_ctm, meta$Numbat_Clone, sum,   na.rm = TRUE)
  clone_total     <- tapply(rep(1, nrow(meta)), meta$Numbat_Clone, sum, na.rm = TRUE)
  clone_purity    <- clone_ctc_count / clone_total

  pure_anchor_clones <- names(clone_purity)[
    clone_purity >= lp_min_purity & clone_ctc_count >= lp_min_count
  ]

  # Fallback：若无满足纯度门的克隆，lp_ctc_eligible = FALSE，is_lp_ctc 全 FALSE
  # 并记录 lp_ctc_purity_gated_candidates（被排除的细胞数）
  lp_ctc_purity_gated_candidates <- sum(
    guard_base & any_hema_moat & !((v$epi > dyn_thr_epi) | i_ne) &
    !is.na(meta$Numbat_Clone) &
    (meta$Numbat_Clone %in% setdiff(names(clone_purity), pure_anchor_clones)),
    na.rm = TRUE
  )

  anchor_malignant_clones <- unique(meta$Numbat_Clone[
    (is_ctc_base | is_ctm) &
    !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone) &
    (meta$Numbat_Clone %in% pure_anchor_clones)
  ])
  lp_ctc_eligible <- length(anchor_malignant_clones) > 0
}
```

---

## 5. 基因集完整定义

> 文献来源：Rudin *Nat Rev Cancer* 2019 · Gay *Cancer Cell* 2021 · Borromeo *Cell Rep* 2016 · Huang *Genes Dev* 2018 · Wu *Nature* 2022 · *Virchows Archiv* 2026

### 5.1 `Immature_Neu`（A1，新增 config identity_axes 节）

```yaml
Immature_Neu:    # 初级颗粒酶 / 抗菌肽，所有成熟淋巴/单核/NK 不表达
  - MPO    # 髓过氧化物酶（初级颗粒核心）
  - ELANE  # 中性粒细胞弹性蛋白酶
  - PRTN3  # 蛋白酶 3
  - AZU1   # 天青杀素 1
  - CAMP   # 抗菌肽（LL-37 前体）
  - DEFA4  # 防御素 α-4
```

### 5.2 `Identity_SCLC_P`（B1，新增 config identity_axes 节）

```yaml
# SCLC-P tuft 细胞样亚型身份轴
# 外周血 WBC（含 NK 细胞）均不表达以下基因
# ⚠️ 故意排除: LRMP（B 细胞高表达）、ALOX5（单核/中性粒/B 细胞）
# 文献锚点: Huang et al. Genes Dev 2018; Wu et al. Nature 2022
SCLC_P_Identity:
  - POU2F3   # Tuft-like SCLC 主调控 TF
  - AVIL     # Advillin，最高特异性 tuft 标志
  - CHAT     # 胆碱乙酰转移酶，经典 tuft 标志
  - SOX9     # POU2F3+ SCLC 的关键 TF 依赖
  - ASCL2    # Tuft 细胞标志 & 中间依赖因子
  - POU2AF2  # POU2F3 必需共激活因子（C11orf53/OCA-T1）
  - DCLK1    # 双肾上腺皮质激酶 1，tuft 标志
  - TRPM5    # 味觉受体通道，tuft 标志（已被前轮 Librarian 验证）
```

### 5.3 `Identity_SCLC_Y`（B1，新增 config identity_axes 节）

```yaml
# SCLC-Y/I 间质/炎症型亚型身份轴
# ⚠️ 故意排除: CD44/VIM（白细胞普遍高表达）、NOTCH1（T 细胞）
# CYR61 在活化单核细胞有中度表达，但多基因 anchor 可抵消
# 文献锚点: Gay et al. Cancer Cell 2021; Rudin et al. Nat Rev Cancer 2019
SCLC_Y_Identity:
  - YAP1     # Hippo 通路效应器（dropout 风险，需多基因 anchor）
  - WWTR1    # TAZ，YAP1 共效应器
  - CTGF     # CCN2，直接 YAP1/TAZ 靶基因
  - CYR61    # CCN1，直接 YAP1/TAZ 靶基因（中度单核风险，已纳入）
  - CAV1     # Caveolin-1，YAP1 靶基因，间质标志
  - REST     # NE 基因阻遏因子，非 NE SCLC 激活
  - ITGAV    # 整合素 αV（V14.0 AUCell 集已有，血细胞低表达）
  - AXL      # 间质型 RTK（V14a 需求建议 + 文献验证）
```

### 5.4 `R/07_run_aucell.R` 更新（B5）

将现有 `sclc_subtype_sets` 替换为文献扩充版，同时将 `SCLC_A/N` 更新为
downstream-target 基因集（因为 ASCL1/NEUROD1 本身 scRNA-seq dropout 严重）：

```r
sclc_subtype_sets <- list(
  # SCLC-A: ASCL1 下游靶基因（Borromeo Cell Rep 2016; Gay Cancer Cell 2021）
  # 排除 BCL2（T/B 细胞高表达）
  SCLC_A = c("FOXA2", "NKX2.1", "PROX1", "SEZ6", "ISL1", "RET", "CALCA",
             "INSM1", "CHGA", "SYP"),         # 7 ASCL1 特异 + 3 pan-NE 保留
  
  # SCLC-N: NEUROD1 下游靶基因（Borromeo Cell Rep 2016）
  # MYC 有活化 T/B 细胞风险，在此列为 AUCell 表型层可接受
  SCLC_N = c("NHLH1", "SEMA6A", "NTNG2", "CHRNA3", "LSAMP", "NTRK2", "MYC",
             "NEUROD2"),
  
  # SCLC-P: 扩充版（同 Identity_SCLC_P 基因集，确保一致性）
  SCLC_P = c("POU2F3", "AVIL", "CHAT", "SOX9", "ASCL2", "POU2AF2", "DCLK1", "TRPM5"),
  
  # SCLC-Y/I: 扩充版（同 Identity_SCLC_Y 基因集）
  SCLC_Y = c("YAP1", "WWTR1", "CTGF", "CYR61", "CAV1", "REST", "ITGAV", "AXL")
)
```

---

## 6. 新分类：`Clone_Associated_Immature_Neu`（B3）

### 6.1 生物学定义

在 SCLC 患者（尤其是高肿瘤负担阶段）外周血中，被 LP-CTC 一票否决排除的未成熟粒细胞，
与恶性克隆共存，是副肿瘤骨髓增殖激活的间接证据。

**不命名为 MDSC**：现有 `is_pmn_mdsc` 要求 `burden_suppress > burden_inflam` +
HLA-DR loss（功能性免疫抑制证据）。本分类仅有初级颗粒基因证据，不满足功能性定义，
命名为 `Clone_Associated_Immature_Neu`（克隆相关未成熟粒细胞）。

**临床报告价值**：
- 丰度与 PD-L1 免疫治疗耐药性正相关（文献支持 ✅）
- 作为高肿瘤负担/系统性炎症代理指标，间接关联 Tarlatamab CRS 风险（文献间接支持 ⚠️）

### 6.2 门控逻辑

```r
# CAIN 门: 被 LP-CTC 的 Immature_Neu 否决的克隆关联细胞
# 前提: Numbat 已运行，is_immature_neu 已计算（A2 完成后）
# z_dip: 未成熟粒细胞本身是二倍体（不是肿瘤本身，是副肿瘤反应产物）
is_cain <- safe_logical(
  z_dip &
  is_immature_neu &                              # 初级颗粒基因阳性
  !is.na(meta$Numbat_Clone) &
  (meta$Numbat_Clone %in% anchor_malignant_clones) &  # 恶性克隆中共存
  !already_classified                            # 未被其他通道命名
)
```

**注意**：`is_cain` 应在 `is_lp_ctc` 之后、`already_classified` 更新之前计算；
使用相同的 `anchor_malignant_clones`（含纯度门）。

---

## 7. docs-code 同步合规清单

在每个 Phase 完成时验证：

```
Phase 2 完成后:
  [ ] docs/rare_cell_strategy_v14.md §LP-CTC 节包含 V14a 修复说明
  [ ] configs/run_config.yaml 有 Immature_Neu 基因集
  [ ] configs/run_config.yaml 有 thresholds.lp_ctc.clone_min_count/purity
  [ ] R/08_clinical_report.R 的 write_strategy_audit() 写入 lp_ctc_im_neu_vetoed 等字段
  [ ] benchmark summary.md Status 矩阵无 FAIL 样本

Phase 3 完成后:
  [ ] docs/rare_cell_strategy_v14.md 有 §SCLC-P/Y 身份轴节
  [ ] docs/rare_cell_strategy_v14.md 有 §CAIN 分类节
  [ ] configs/run_config.yaml 有 Identity_SCLC_P / Identity_SCLC_Y
  [ ] R/08_clinical_report.R 的 write_strategy_audit() 写入 cain_total / sclc_p_total / sclc_y_total
  [ ] R/07_run_aucell.R sclc_subtype_sets 已更新为 8 基因集
  [ ] benchmark summary.md Status 矩阵无 FAIL 样本
```

---

## 8. benchmark 回归规程

```bash
# Phase 2 回归（Part A）
bash scripts/run_benchmark.sh --label v14a_part_a
python scripts/benchmark_summarize.py --label v14a_part_a --compare v14_baseline

# 通过标准:
# 1. 健康阴性对照（2 个 unspiked healthy）lp_ctc_total 不增加
# 2. lp_ctc_im_neu_vetoed > 0（说明 Immature_Neu 否决确实工作了）
# 3. 无新增 FAIL 样本

# Phase 3 回归（Part B）
bash scripts/run_benchmark.sh --label v14a_part_b
python scripts/benchmark_summarize.py --label v14a_part_b --compare v14a_part_a

# 通过标准:
# 1. 健康阴性对照 sclc_p_total = sclc_y_total = 0（无假阳性）
# 2. 含 SCLC spike-in 的样本 CTC 计数不下降
# 3. 无新增 FAIL 样本
```

---

## 9. 不实施的项目及原因

| 项目 | 原因 | 重新评估条件 |
|------|------|------------|
| B3 NCAM1 条件解禁 | V14.0 已标注"永久排除"；CD56-dim NK（外周血 ~90% NK）会造成假阳性，当前排斥锁漏掉 FCGR3A | 获取 SCLC 样本后验证 CD56+/CD45-/CD16- 策略的实际假阳性率 |
| SCLC-A / SCLC-N 独立门控 | pan-NE 轴（`i_ne`）已覆盖 SCLC-A/N；ASCL1/NEUROD1 本身 scRNA-seq dropout 严重 | 当有大量 SCLC 样本后评估 SCLC-A vs SCLC-N 误分类率 |
| B4 Python SCLC rescue 参数调优 | V14.0 已有 "Apoptotic NE-CTC rescue"；需先确认当前 rescue 使用的具体基因集再决定是否扩充 | 读取 `python/01_qc_ambient.py` 中 rescue 触发基因集后决定 |

---

## 10. 文件变更汇总

| 文件 | 变更类型 | Phase |
|------|---------|-------|
| `configs/run_config.yaml` | 新增 3 个基因集 + 2 个阈值参数 | 1 |
| `R/07_run_aucell.R` | 替换 `sclc_subtype_sets`（扩充至 8 基因/亚型）| 3 |
| `R/08_clinical_report.R` | 修改 `anchor_mask` + `dyn_thr` + `LP-CTC gate` + `is_cain` + 审计字段 | 2 & 3 |
| `docs/rare_cell_strategy_v14.md` | 追加 §LP-CTC V14a 修复 + §SCLC-P/Y 身份轴 + §CAIN 节 | 2 & 3 |
