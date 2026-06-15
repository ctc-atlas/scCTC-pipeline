# 实现 Spec：中性粒成熟分期 detector 上生产(Tier 3)

> 日期：2026-05-29
> 依据:`neutrophil_maturation_continuum_pilot_20260529.md`(22 样本验证 + Q115-HD 混淆对照)。
> 目标:把已验证的 **ambient-robust 中性粒分期 detector** 接进 `R/09_pan_leuko.R` 生产报告。
> ⚠️ **开工前置**:等当前两个 open PR merge,先 `bash scripts/pr/check-open-pr-overlap.sh` 确认不动 `R/09_pan_leuko.R` / pan-leuko config / immune report 页,避免冲突。

## 0. 范围(本次做什么 / 不做什么)

**做(都已验证、混淆已排除)**:
- **(A) 修 item-K 坏指标**:报告里显示的 `Immature_Neu_Frac_Of_PMN_Pct`(early-block,ambient MPO/ELANE 噪声主导,HD 假显 9–52%,见 item K)→ 换成 **coherent 多基因共表达的真未成熟分数**(HD/resting <2%,真左移 8–54%)。
- **(B) 加分期分布 + 左移读出**:promyelo / band / mature 三档(超过标量 `Left_Shift_Index` 的分期分辨)。
- **(C) 门控改成实际中性粒数(≥N),不用有 bug 的 `Chip_Type`**:达普(droplet)样本中性粒天然 <300,自动落入"不适用"。

**不做**:
- ❌ Phase 2(pseudotime / Nh0–Nh6 聚类 / Montaldo 投影)——形态是 promyelo–mature 双峰、band 段薄、无平滑梯度,硬排会无中生有。
- ❌ **无偏跨平台绝对比例**——Q115 大细胞分选可能在左移高端抬高 promyelo%(低端已证与 Q6 一致 0–0.7%,高端无 Q6+新格元 左移样本校准)。绝对横向比较等测序中的 Q6+新格元 数据回来再校准;本次报告口径为 **flag + 同平台/同患者纵向**,不做跨分选绝对横比。
- ❌ 不碰 BM_Suppression 的中性粒判据本身(item K 结论 C:`mature<30%`/`immature>70%` 阈值不可达、从不触发,保留现状)。本次只改"**显示的未成熟数字口径**" + 加分期,不改 BM 触发逻辑。

## 1. 核心算法:coherent granule-stage detector

复用代码里**已存在**的共表达积木(`has_count()`,`R/09_pan_leuko.R:868-870` / `1976-1978` 的 `neu_granule_sum`),但**拆分成分期**:

| 分期 | 颗粒程序 panel(config 可调) | 判据(per Ref_Neutrophil cell) |
|---|---|---|
| `Promyelocyte`(primary/azurophil)| MPO, ELANE, PRTN3, AZU1, DEFA4, CTSG | primary 共阳 **≥3/6** |
| `Band_Metamyelocyte`(secondary/specific)| LTF, LCN2, CAMP, CEACAM8, MMP8 | secondary 共阳 **≥2/5** 且 primary <3 |
| `Mature_Segmented`(secretory)| FCGR3B, CXCR2, S100A12, SELL, FPR1 | secretory 共阳 **≥2** 且 primary <2 |

- **per-cell** 计算单一 in-memory canonical 向量 `neu_stage`（不持久化为 per-cell 列，与 `Assigned_Lineage`/`Lineage_Subtype` 一致；见 §2.0 实现修订）；**per-sample** 写三档占 PMN 百分比。
- 用**绝对计数共表达**(非 z-score argmax,非 UCell 绝对尺度),这是抗 dropout/ambient 的关键(pilot §3 证明相对 argmax 会假性 over-call 17–31% 未成熟,而 ambient MPO-only 细胞被本判据正确排除)。
- 验证基线(已实测,benchmark 必须重现):HD/resting promyelo <2%;真左移 RM260414-2 promyelo 54.5%;Q115-HD 对照 0–0.7%(证明非分选假象)。

## 2. 改动点(函数 / 行级)

### ⚠️ 2.0 前置(BLOCKING):canonical per-cell stage 列,绝不依赖 `pmn_cells` 变量
**问题**:`pmn_cells`/`mature_neu_cells` 在 `build_pan_leuko()`(665+)同一作用域被**两次赋值**——早块(814-815,`clean_im_neu` UCell 阈值集,item K 证明 ambient 噪声主导)与晚块(998-1007,基于 `Assigned_Lineage=="Neutrophil"` + `Lineage_Subtype`,在条件性 "v5 partitioning" 块内)。消费点 line 2519 用的是**运行时哪个赋值活着**——item K 实证(WBC-20250702-1:`Immature_Neu_Frac_Of_PMN_Pct`=51.7% 但 `Left_Shift_Index`=0.033,算术不同源)证明 2519 实际拿的是早块噪声集,与 late-block LSI 打架(§2.G)。
**所以**:若在晚块算分期再塞进 2519,会**混用 late 分子 + early 分母**,重现 §2.G 分歧。**§2.G 收敛对本指标是必做前置,不是"顺手"**。
**修法(canonical 单一来源向量)**:
- 在**一个地方**(晚块 Assigned_Lineage 定稿后,~line 1007 之后)算 per-cell `neu_stage` 向量,**基于 `neu_idx <- which(Assigned_Lineage=="Neutrophil")`(与 LSI 同基底)**。
- 下游**所有**中性粒成熟分数都从**这一个向量 + `neu_idx`** 派生,**绝不**用 `length(mature_neu_cells)/length(pmn_cells)`(那个变量作用域不确定)。
- 实现时先 `grep -n "pmn_cells <-\|mature_neu_cells <-" R/09_pan_leuko.R` 复核 2519 处实际活的赋值并写进 PR 描述。

> **实现修订 (2026-05-30, review 001-codex BLOCKING 2)**:本节早稿写"写成 metadata 列",措辞误导。**实现为函数内单一 canonical 向量 `neu_stage`(in-memory),不持久化到 per-cell 输出**——这与 `Assigned_Lineage` / `Lineage_Subtype` 一致(它们在 `build_pan_leuko` 里也是 in-memory 局部向量、不写 per-cell CSV;R/09 不回写 normalized.rds、无 per-cell pan-leuko 输出契约)。**本节的 blocking 目的是"消除早/晚块作用域歧义",单一来源向量已完全满足**(分子分母同源于 `neu_stage`/`neu_idx`,不碰 `pmn_cells`)——持久化并非该保证所必需。成熟分期以 **sample-level summary 字段**交付(§2.3 的 `Neu_*_Frac_Of_PMN_Pct` + `Neutrophil_Maturation_Evaluable`)+ phase-3 audit 字段(§B3)。若 maintainer 日后需要 cell-level 审计,可作 follow-up 新增 per-cell 输出(与现有 lineage 标签一并持久化更一致),不在本 PR 范围。

### 2.1 分期分类 helper
late block 已算 `neu_granule_sum`(868/1976)。抽 helper `classify_neutrophil_stage(has_count_fn, panels)` 返回 per-cell stage:
- `primary_sum`/`secondary_sum`/`secretory_sum` = 各 panel `has_count` 求和。
- `stage <- ifelse(primary_sum>=3, "Promyelocyte", ifelse(secondary_sum>=2 & primary_sum<3, "Band_Metamyelocyte", ifelse(secretory_sum>=2 & primary_sum<2, "Mature_Segmented", "Unclassified")))`。
- 仅对 `neu_idx`(Assigned_Lineage=="Neutrophil")赋值,其余 NA。保存为函数内 in-memory `neu_stage` 向量(§2.0;不持久化为 per-cell 列),所有下游分数从该向量 + `neu_idx` 派生。

### 2.2 修 item-K 坏指标(`R/09_pan_leuko.R:2519–2524`),从 canonical 列派生
```r
stg <- neu_stage[neu_idx]                              # in-memory canonical 向量, 同 LSI 基底
n_neu_total <- length(neu_idx)
n_promyelo  <- sum(stg=="Promyelocyte", na.rm=TRUE)
n_band      <- sum(stg=="Band_Metamyelocyte", na.rm=TRUE)
n_mature_stg<- sum(stg=="Mature_Segmented", na.rm=TRUE)
n_unclass   <- sum(stg=="Unclassified", na.rm=TRUE)
immature_neu_frac_display <- (n_promyelo + n_band) / max(n_neu_total, 1)   # ambient-robust 显示口径
```
**关键安全(advisor 强调,最重要)**:`Immature_Neu_Frac_Of_PMN_Pct` 同时被 BM gate(2535-2538 `mature_neu_frac_p3 < 0.30`)消费。本次**只改显示口径**;**BM gate 用的旧 `mature_neu_frac_p3` 变量原样保留、不动**(item-K 结论 C:它从不触发、无影响;改它需 maintainer 临床签字)。→ 实现时**显式两个变量**:`mature_neu_frac_p3`(旧,gate 专用,不改)vs `immature_neu_frac_display`(新,显示/summary 专用)。绝不让新口径回流进 gate。

### 2.3 新 summary CSV 列(`R/09_pan_leuko.R:2548+` `summary_row`)
新增:
- `Neu_Promyelocyte_Frac_Of_PMN_Pct`、`Neu_Band_Frac_Of_PMN_Pct`、`Neu_Mature_Frac_Of_PMN_Pct`、`Neu_Unclassified_Frac_Of_PMN_Pct`(四项和=100%,§2.6)
- `Neutrophil_Maturation_Evaluable`(布尔,见 §2.4)
- `Immature_Neu_Frac_Of_PMN_Pct` 保留但改用新 `immature_neu_frac_display` 口径(§2.2);旧 noisy 值不再写,或加 `_Legacy` 后缀过渡一个版本。

### 2.4 门控:实际中性粒数 **AND** 非 droplet 平台(都非可选)
```r
NEU_MATURATION_MIN <- config$thresholds$neu_maturation_min_cells %||% 200L
is_droplet <- grepl("达普|Dapu|droplet", seq_type_or_pid, ignore.case=TRUE)   # 测序类型「达普 3端」/Patient_ID 前缀
neu_maturation_evaluable <- (length(neu_idx) >= NEU_MATURATION_MIN) && !is_droplet
```
- **达普(droplet)必须显式排除,不能只靠 count gate**:达普 HD 最高 ~292 个中性粒,会漏过 `>=200`,而 droplet 恰是 ambient 最差、产生本指标要清除的噪声的平台 → 让它过门就是引狼入室(advisor)。所以 **count gate ∧ 非 droplet** 两条都要。
- droplet 判定源:复用 `get_chip_type` 同源的快照「测序类型」列(`达普 3端` vs `新格元 3端`),或 Patient_ID 前缀含 `Dapu`。
- `evaluable=FALSE` 时三档分数写 `NA`,报告标"中性粒不足/平台不适用,成熟度不评估"。

### 2.6 分母与 Unclassified(必须显式定义)
- 三档为共表达阈值,dropout 较重的成熟细胞会落 `Unclassified`(pilot 实测 ~1–10%)→ **三档不会自动加到 100%**。
- **分母 = `n_neu_total`(= `length(neu_idx)`,全部 Assigned_Lineage=="Neutrophil")**;summary 同时写 `Neu_Unclassified_Frac_Of_PMN_Pct`,使四项(promyelo+band+mature+unclassified)= 100%,避免临床看到三项不齐以为出错。报告脚注注明 Unclassified = dropout 导致分期证据不足,非生物分期。

### 2.5 报告呈现(render block `R/09_pan_leuko.R:587–604` `advanced_df` / BM 证据表)
- BM 证据表"未成熟中性粒/PMN"那行(line 597 `Immature_Neu_Frac_Of_PMN_Pct`)→ 用新 ambient-robust 口径;`evaluable=FALSE` 标"中性粒不足/不评估"(替换原"非Q6不评估"的芯片门控措辞)。
- 新增**中性粒成熟分期小表/行**:promyelo / band / mature %(仅 evaluable 时)。
- 左移呈现:沿用 `Left_Shift_Index`/`left_shift_alert`(line 2261/2276),旁附分期 detail。
- **措辞**:标注"分期比例为同平台/同患者纵向口径,跨分选(Q115 vs Q6)绝对比例不可直接横比"。

## 3. 与现有指标的关系(不重复造轮子)

| 现有 | 关系 |
|---|---|
| `Left_Shift_Index`(2261,late-block subtype ratio,item K 证明干净)| **保留**;新 detector 是更细(3 档)+ ambient-robust 的补充,不替换 LSI |
| `Immature_Myeloid_Boundary`(2259)| 正交(granule+mono 双阳的 GMP-like 边界),保留 |
| BM_Suppression 中性粒判据(2537)| 不动(item K 结论 C:dead 但安全) |
| PMN-MDSC overlay(1045-1047)| 正交(免疫抑制态,≠ 成熟度);N1/N2 评估已确认促肿瘤=PMN-MDSC |
| early/late 双 block(§2.G)| §2.1 helper 顺手收敛一致性 |

## 4. config 改动(`configs/run_config.yaml` 等所有生产 config 同步)
`pan_leuko_ana:` 或 `gene_sets:` 下新增:
```yaml
neu_stage_primary:   [MPO, ELANE, PRTN3, AZU1, DEFA4, CTSG]
neu_stage_secondary: [LTF, LCN2, CAMP, CEACAM8, MMP8]
neu_stage_mature:    [FCGR3B, CXCR2, S100A12, SELL, FPR1]
```
`thresholds:` 下:`neu_maturation_min_cells: 200`,(可选)`neu_stage_primary_min: 3`、`neu_stage_secondary_min: 2`、`neu_stage_mature_min: 2`。

## 5. Benchmark / 验收(Tier 3,§2.6 + lessons §0.10)
- 跑六样本 pan-leuko panel(`configs/pan_leuko_v5_phase1_benchmark.yaml` / full RM acceptance)。
- `metrics_denominator_invariant_pass == TRUE`。
- **重现 22 样本表(回归冒烟,非独立验证)**:阈值(≥3/≥2/≥2)是**在这 22 样本上定的**,重现它只证明实现无回归,**不是独立验收**(§0.1 同理我对自己 marker 结论的要求)。HD/resting + Q115-HD promyelo <2%;Q115 左移梯度 promyelo 8–54%;达普样本 `evaluable=FALSE`。
- **独立验收 = 测序中的 Q6+新格元 数据作 held-out**:回来后跑,确认 HD/非左移 promyelo <2%、若有左移病例被正确分期。阈值若需微调以该 held-out 为准。
- **PDF 页数检查**(lessons §0.10):immune summary page 仍生成、页数不掉(CSV golden 不覆盖 PDF 丢页)。
- HD 不得系统性假阳(promyelo 应 <2%)。

## 6. docs / memory 同步(同一 PR)
- `pan_leuko_strategy_v5.md`:§11(新分期指标 + alert)、§8.1(中性粒成熟度门控从 `Chip_Type==Q6` 改为**实际中性粒数**)、§13(新 summary 字段)。
- `pan_leuko_v5_known_caveats.md` item K:标注"显示口径已修(ambient-robust)、门控改 neu count";§2.G 一致性如 §2.1 收敛则更新。
- 关联 `neutrophil_maturation_continuum_pilot_20260529.md`、`neutrophil_n1_n2_subtyping_feasibility_20260529.md`。
- memory `project_neutrophil_n1_n2_feasibility` 更新为"已上生产"。

## 7. 风险 / 边界
- **跨分选绝对比例未校准**(本次不声称);报告口径限 flag + 同平台/纵向。
- mature panel 与 identity marker(FCGR3B/CXCR2)重叠 → mature 主要作"非未成熟"补集,不强解释为功能态。
- count gate=200 的边界(个别达普 HD ~292)——如需严格排 droplet,叠加平台判定。
- 改 R/09 = Tier 3:必跑 benchmark + PDF 页数 + docs 同步。

## 8. 实现顺序(PR 清后)
1. config 加 3 个 stage panel + thresholds。
2. `R/09` 加 `classify_neutrophil_stage()` helper,early+late block 调用。
3. 改 §2.2 显示口径(显式分离 gate 变量)、§2.3 summary 列、§2.4 门控、§2.5 报告呈现。
4. 跑六样本 benchmark + 22 样本验证表 + PDF 页数。
5. docs/memory 同步,开 PR,贴 benchmark Status + Deltas。
</content>
