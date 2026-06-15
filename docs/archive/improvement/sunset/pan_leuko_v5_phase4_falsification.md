# Pan-Leuko v5 Phase 4 — R/03 上游同步路径"证伪"记录

> Status: 实证结论 / 设计决策记录  
> Date: 2026-05-16  
> Conclusion: **Phase 4 R/03 改造对临床输出 (HD/PT CTC 计数) 无显著影响。pooled_wbc_ref 是真正决定 InferCNV baseline 的因素。**

## TL;DR

经过 4 轮 InferCNV 全管线重跑（38 RM samples × ~5h each，共 ~20 小时计算），实证发现：

1. v5 R/03 改造（UCell argmax + Neutrophil-first）**不解决** HD 假阳性 CTC 问题
2. NK panel 调整（去 FCGR3A / 加 KLRF1 / FGFBP2）**只让 NK 池更小**，对 CTC 无影响
3. Anti-evidence penalty stack 设计**理论正确但对 CTC 无影响**（因为 InferCNV 用 pooled_wbc_ref，不读 in-sample R/03 标签）
4. **真正的 HD CTC 暴涨原因是 pooled_wbc_ref 切换**（commit 87a4cc9，发生在 v5 工作开始之前）

## 1. 实证数据

### 1.1 HD CTC 数量在所有 4 个 run 上几乎不变

| Run | R/03 path | NK panel | InferCNV ref | HD CTC | PT CTC |
|---|---|---|---|---:|---:|
| v4 baseline (5/05) | v4 单基因 | original (含 FCGR3A) | **in-sample** (1,360 cells) | 309 | 287 |
| Phase 4 first (5/14) | v5 UCell argmax | original (含 FCGR3A) | pooled (49,764 cells) | 1,177 | 290 |
| NK fix attempt (5/15) | v5 UCell argmax | +NCAM1/NCR1/TYROBP | pooled (49,764) | 1,939 | 338 |
| A4 clean rollback (5/15) | **v4 单基因** | new (KLRF1/FGFBP2) | pooled (49,764) | **1,947** | 456 |
| **B test (5/16)** | **v5 + anti-evidence** | new + anti-evidence | pooled (49,764) | **1,947** | 443 |

**关键观察**：

- v4 baseline 与所有 pooled_ref runs 之间：HD CTC **309 → 1,947**（+529%）。这跨越**唯一**变量是 InferCNV reference（in-sample → pooled）。
- A4（v4 R/03 + pooled）vs B（v5 R/03 + pooled + anti-evidence）：HD CTC **1,947 == 1,947**。R/03 改动**毫无影响**。
- Phase 4 first vs A4：v5 R/03 vs v4 R/03，HD CTC 1,177 vs 1,947。这个差值（770 cells）方向上是 v5 反而少 → 说明 v5 R/03 改造其实没让 HD 假阳性变多，是我之前的归因错误。

### 1.2 NK 池规模随 panel 变化（与 CTC 无关）

| Run | NK pool (HD+PT) | NK panel |
|---|---:|---|
| v4 baseline | 17,052 | NKG7/GNLY/KLRD1/KLRF1/KLRC1/FCGR3A |
| A4 clean (v4 R/03) | 17,052 | same |
| Phase 4 first | 6,218 | same + v5 R/03 argmax |
| NK fix | 6,093 | +NCAM1/NCR1/TYROBP |
| **B test** | **4,141** | **KLRF1/FGFBP2/GNLY/NKG7/KLRD1 + anti-evidence** |

**NK 池规模与 HD CTC 数字的耦合度极低**：池缩 4 倍，CTC 不变。

## 2. 机制解释 — 为什么 R/03 不影响 CTC？

```
R/03 写 PanLeuko_Class + InferCNV_Reference 列
         ↓
样本自身 Ref_T/B/NK/Mono/Neu 细胞 → remap 为 "Observation"  ← v14c §12.4
         ↓
pooled_wbc_ref (49,764 跨样本 cells) 提供 InferCNV reference baseline
         ↓
InferCNV 输出 几乎不受 in-sample R/03 标签变化影响
         ↓
R/06 Numbat 用 in-sample R/03 标签做 BAF baseline (理论上可受 R/03 影响)
         ↓
但 38 RM 实证表明影响极小
         ↓
R/08 clinical_report 最终 CTC 计数: 与 R/03 改动几乎独立
```

## 3. 之前的归因错误

我在 2026-05-14 至 2026-05-15 期间，把"HD CTC +281%"归因为 R/03 v5 改造，主要错误来源：

1. **baseline 文件的时间错配**：我在 5/14 18:10 捕获的 baseline，反映各样本最近一次 R/05 输出的状态。但 InferCNV pooled_ref 是 commit 87a4cc9 在 v5 工作开始 *之前* 启用的，所以 baseline 文件反映的是**pre-pooled-ref 时代**（5/05 RM260316-1 last R/05 时还是 in-sample ref）。
2. **未单独控制 pooled_ref 这一变量**：所有重跑都用 pooled_ref，没法分离 R/03 改动 vs pooled_ref 切换的效应。
3. **InferCNV step cache 一度污染**：5/15 上午的 rollback 验证 cache 没清，结果与 Phase 4 first 一样，让我误以为"回退没生效"。直到 A4 干净清 cache 重跑才看清。

## 4. 为什么 pooled_wbc_ref 让 HD CTC 涨这么多？

两种可能（用户已确认 "pooled 更好"，接受为生产默认）：

- **(a) Pooled ref 揭露了真实信号**：v4 in-sample ref (1,360 cells) 过严，z-score baseline 太紧，遗漏真 CNV 弱信号。Pooled ref (49,764 cells) 提供更稳健的 baseline，"HD CTC = 1947" 是 chip-processed control 样本里的真实背景。
- **(b) Pooled ref 引入新偏差**：跨样本 cells 多样性大，z-score baseline 变宽，普通细胞跨阈值。HD CTC 1947 是新假阳性。

我们的 RM 数据里所谓 "HD" 不是真正健康血液——是 DLD 芯片处理后的 control 样本，可能存在芯片诱导的转录异常。所以 1947 也可能不全是 false positive。

无论哪种解释，**R/03 改造解决不了这个问题**。修 pooled_ref 是单独的工程（v14c §12.5 SOP 待写）。

## 5. 设计决策记录

### 5.1 保留代码 + flag，默认关闭
```r
# R/03_fetch_references.R
use_v5_gates <- isTRUE(config$pan_leuko_v5_r03_soft_gates_enabled %||% FALSE)
```
- v5 UCell argmax + Neutrophil-first + anti-evidence stack 代码全部保留
- Config flag 默认 FALSE → 生产用 v4 单基因门
- 未来如需重新评估，加 `pan_leuko_v5_r03_soft_gates_enabled: true` 即可启用

### 5.2 R/09 Phase 2 anti-evidence stack 保留
```r
# R/09_pan_leuko.R Phase 2 (early + late blocks)
ae_cfg <- config$thresholds$lineage_anti_evidence %||% list()
# 默认权重: nk_penalty_from_nmono=0.60, nk_penalty_from_t=0.80, ...
```
- 代码保留
- 默认权重保留（v14c §3.4 风格直觉初值）
- 配置可调，未来如有 ground truth benchmark 可以 grid search 校准
- 注意：R/09 anti-evidence 与 R/03 flag **解耦**——anti-evidence 总在 R/09 Phase 2 跑（影响 pan-leuko CSV/PDF），R/03 标签独立用 v4 路径（影响 InferCNV reference）

### 5.3 R/02 Identity panels 保留新版
- `Identity_NK_cell` = [KLRF1, FGFBP2, GNLY, NKG7, KLRD1]（移除 FCGR3A + KLRC1）
- `Identity_NonClassical_Mono` = [FCGR3A, MS4A7, LST1, LYPD2, CDKN1C, HES4]（加 CDKN1C/HES4 护城河锚点）

这些 panel 在 R/09 anti-evidence stack 下使用，提供更"纯正"的谱系评分。R/03 v4 路径不用 UCell axes，所以 panel 改动**不影响** R/03 输出。

### 5.4 R/03 vs R/09 NK 池规模的不对称（已知 caveat）
- R/03 v4 路径 NK 池: ~17,000 (含 FCGR3A+NKG7+ 任何 lymphoid)
- R/09 Phase 2 anti-evidence NK 池: ~4,000 (严格 UCell argmax + 跨谱系 penalty)
- 两个数字反映**不同问题**:
  - R/03 NK 用于 InferCNV reference selection (实际不重要, 因为 pooled_ref 接管)
  - R/09 NK 用于临床 pan-leuko 报告 (反映"真正像 NK 的细胞"数量)
- 用户/医生看 pan_leuko PDF 时看到的是 R/09 数字 (更严格)
- Reasonably 不对称, 但需要在 SOP/培训中说清

## 6. 影响与启示

### 6.1 Phase 4 工程价值
**实质性收获**：
- 排除了 R/03 改造作为 HD CTC FP 的元凶
- 建立了 anti-evidence stack 代码基础设施（配置可调）
- 验证了 InferCNV step cache 的污染风险，写入了 ops 脚本预防

**未实现的收益**：
- R/03 + R/09 标签一致性（pooled_ref 让这个目标变得无关紧要）
- HD geneset_rescue% < 15% 这个 §9.2 验收门

### 6.2 v14c §12.5 SOP 暴露
v14c 文档预言：R/03 改造后 pooled_wbc_ref 必须重建以保证一致性。实证发现：在 pooled_ref 主导 InferCNV baseline 的架构下，R/03 改造**几乎无意义**——除非整套上下游（R/03 + pooled_ref 重建）一起做。

未来如要真正测 v5 R/03，必须完成的工作：
1. 全 68 样本跑 v5 R/03 + R/02 v5 panels
2. R/10_build_pooled_wbc_ref.R 重建 pooled_wbc_ref（基于 v5 标签）
3. 6 样本 benchmark 跑 with new pooled_ref
4. 完整 §9.2 验收
5. **预计工作量：30+ 小时**

不在当前路线图。

### 6.3 关于"v5 已完成"的范围
**v5 Phase 1-3 全部生效**：
- 13 个 UCell Identity axes（R/02）
- argmax 谱系分类 + Neutrophil-first + anti-evidence stack（R/09 Phase 2）
- CBC 五分类对齐
- Immune State Summary (CSV/tracker/PDF)
- Strata PDF v5 数字
- Clinical metrics (Immature_Myeloid / Left_Shift / MDSC)
- 验收: residual median 29.4% → 6.0%, mono_subtype_failure 19/38 → 0/38

**v5 Phase 4 已终止**：
- R/03 改造证伪
- 代码保留 + config flag 默认 FALSE
- Pooled_wbc_ref 是真正的 InferCNV baseline 决定者（v14c §12 设计意图）

## 7. 后续 backlog（不立即做）

参见 [pan_leuko_v5_known_caveats.md](../../../improvement/todo/pan_leuko_v5_known_caveats.md) §2，特别相关：

- D. **Pooled_wbc_ref 重建 SOP**：未来如改 R/03 需配套
- E. **Anti-evidence 权重 grid search 校准**：现已 config 可调，待 ground truth benchmark 出来再校
- **(新)** R/03 vs R/09 NK 池规模不对称的临床报告解释 SOP
- **(新)** Pooled_ref 影响下 v5 §9.2 验收门重新定义（HD CTC 1947 是 acceptable baseline 还是问题？需 6-sample benchmark 上验证）

## 8. 总投入与教训

| 时间 | 活动 |
|---|---|
| 2026-05-14 17-23 | Phase 4 first run + baseline 捕获 + 第一轮 compare（误归因 R/03）|
| 2026-05-15 09-13 | NK fix attempt run + compare（更糟）|
| 2026-05-15 11-17 | A4 clean rollback run（关键转折，识破 cache 问题 + pooled_ref 真正影响）|
| 2026-05-16 02-05 | B test run（最终证伪）|
| **总计** | **~30+ 小时墙钟时间, 4 轮全管线重跑** |

**教训**：
1. **变量隔离**：每次实验改一个变量。这次 R/03 + pooled_ref 同时变（pooled_ref 在 v5 之前就启用了），导致归因错误。
2. **Baseline 时间锚**：捕获 baseline 必须明确"针对什么 state"。这次的 baseline 实际上是 pre-pooled-ref 状态，不是 R/03 v4 + pooled_ref 状态。
3. **InferCNV step cache**：任何 R/05 重跑前必须清 `.infercnv_obj`（已写入 ops 脚本）。
4. **证伪也是知识**：花了 4 轮 run 证明 R/03 改造无用，避免了未来在错误方向继续投入。
