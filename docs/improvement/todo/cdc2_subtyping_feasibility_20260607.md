# cDC2 ↔ 单核重合率 feasibility 评估（P8）

> 日期：2026-06-07（ROI 口径修正 2026-06-08）｜ 判定：**GO（有条件 / 限定 CD14-阴核心，audit-only）；但 ROI 低、实现无限期搁置，见 §1.1**
> 背景：docs-code 审计 P8。`docs/pan_leuko_strategy_v5.md` §7.2 把 DC_APC 子型标为「当前不细分（Lineage_Subtype=NA）」，§14 列「cDC2 真实性」为 audit-only 风险，理由是 DC 参考池源自单核池、cDC2↔单核 marker 重合。本评估在动代码前先验证是否真的不可分。

## 1. 结论（先行）

**cDC2 可在 CD14-阴核心可靠细分**，原「cDC2↔单核不可分」的担忧**未被数据支持**；但存在一块**真实且较大的 CD1C+CD14+ DC3 中间态**，它不可分、当前被归入单核——所以 cDC2 子细分只覆盖干净核心，不等于全部 DC3。

→ **GO（有条件）**：可作为 **audit-only** 子型实现（§7.1），条件见 §5。**不是无条件 GO**（DC3 中间态不可解），也**不是 NO-GO**（核心独立可分，证据强）。

cDC1 / pDC 不在本评估命名范围（cDC2↔单核），且多数样本计数偏低（cDC1 1–64、pDC 0–62），ROI 受限，单列后续。

### 1.1 ROI 与优先级（口径修正 2026-06-08）

**GO（技术可分）≠ 值得现在实现。** 按 §0.5 ROI 戒律明确：cDC2 子型实现**运营 ROI 低，实现无限期搁置**，除非将来出现一个明确的临床问题真的需要 DC 细分。理由：

1. **不去除任何假阴性，尤其不去 CTC / 恶性假阴性。** cDC2 子型纯属 pan-leuko（白细胞免疫宏环境）模块里 `DC_APC` 主谱系下的 audit-only 子标签，**不碰 rare-cell/CTC 检测**，与"漏掉真 CTC"无关。
2. **不改 DC_APC 主谱系判定。** 细胞早已判为 DC_APC，子型只是再贴 cDC1/cDC2/pDC 细分；DC↔单核主边界（含 DC3 被吸入单核）是主谱系 argmax 的事，子型化动不了。
3. **价值仅为免疫画像粒度**（cDC1↔抗肿瘤 CTL、pDC↔IFN/自免 的参考），而主报告本就克制、不拿 DC 子型下强结论（§7.1）。临床上没有"因未分出 cDC2 而漏判"的场景。

**本评估的真正收获是方法论而非临床价值**：(a) 数据驱动推翻「cDC2↔单核不可分」旧直觉（§0.4）；(b) 沉淀「轴内基因验证=循环」教训（已入 `docs/lessons_learned.md` §0.17）。§5 的实现条件仅在将来确有临床需求、决定动手时才适用。

## 2. 方法（§0 纪律对齐）

- **§0.1 多样本多平台**：14 样本 × **3 平台**（droplet/达普 7 个 Q6 HD WBC + microwell/星格元 4 + droplet 患者 2 + xingeyuan_v3 1）。远超 3×2 下限。
- **§0.2 Ref_Monocyte 对照**：以 `PanLeuko_Class=="Ref_Monocyte"`（明确不应是 cDC2）量化污染**下限**。注意 advisor 提醒的不对称：Ref_Monocyte 是"易判单核"，干净分离**只能干净地给 NO-GO，不能干净地给 GO**——故加了下面两层独立证据。
- **argmax 复现**：从 9 个 lineage 轴复现 pan-leuko 的 DC_APC argmax（限 Observation 池，即 cDC2 实际产生处），cDC2-called = DC_APC 且 cDC2=max(cDC1,cDC2,pDC)。
- **pass-1（轴基因共表达）——已知缺陷**：先比 CD1C/FCER1A/CLEC10A vs CD14/S100A8…，结果 cDC2-called 全 CD14-阴/CD1C-阳。但 advisor 指出**这近乎循环**：这些基因正是 cDC2 轴/Classical_Mono 轴的定义基因，"CD14-阴"部分是 argmax 强制的，不构成独立验证。
- **pass-2（独立 marker，判定层）**：改用**两轴之外**的基因——DC 端 FLT3/ZBTB46/FCGR2B，单核端 MNDA/CSF1R/SERPINA1（FLT3 为 3' 下最可靠的 cDC-vs-mono 标记）。
- **DC3 普查**：直接清点 CD1C+ 且 CD14+ 双阳细胞（cDC2↔单核重合的真身）数量及去向。

## 3. 证据

### 3.1 产量 / ROI（§0.5）

| 样本 | 平台 | n_obs | cDC2 | cDC1 | pDC | cDC2 %obs |
|---|---|--:|--:|--:|--:|--:|
| WBC-20250821-1 | droplet | 734 | 21 | 6 | 12 | 2.86 |
| WBC-20250821-2 | droplet | 758 | 20 | 14 | 8 | 2.64 |
| WBC-20251124-1 | droplet | 654 | 10 | 3 | 19 | 1.53 |
| WBC-20251204-1 | droplet | 2447 | 18 | 21 | 62 | 0.74 |
| RM260414-3 | droplet | 1045 | 30 | 6 | 40 | 2.87 |
| RM260414-4 | microwell | 3228 | 9 | 5 | 20 | 0.28 |
| RM260417-3 | droplet | 3431 | 247 | 55 | 273 | 7.20 |
| RM260417-4 | microwell | 4561 | 336 | 64 | 254 | 7.37 |
| RM260420-2 | microwell | 2216 | 49 | 13 | 0 | 2.21 |
| RM260423-2 | xingeyuan_v3 | 1749 | 8 | 7 | 5 | 0.46 |

cDC2 召出 2–336/样本（患者队列可达 ~7% obs），非全单位数 → ROI 足以支撑 audit-only 子型。

### 3.2 独立 marker FLT3（判定依据，非循环）

cDC2-called vs Ref_Monocyte 的 **FLT3 阳性率**（FLT3 不在任一轴）：

| 样本 | 平台 | cDC2-called FLT3+ | Ref_Mono FLT3+ | 富集 |
|---|---|--:|--:|--:|
| WBC-20250821-2 | droplet | 75.0% | 4.0% | 18.8× |
| WBC-20251124-1 | droplet | 80.0% | 5.0% | 16× |
| RM260414-4 | microwell | 66.7% | 7.5% | 8.9× |
| RM260417-3 | droplet | 38.1% | 4.3% | 8.9× |
| RM260417-4 | microwell | 26.2% | 2.7% | 9.7× |
| RM260420-2 | microwell | 59.2% | 9.5% | 6.2× |
| RM260423-2 | xingeyuan_v3 | 75.0% | 4.9% | 15.3× |

**全部 14 样本一致 5–19× 富集**（cDC2-called 26–80% vs Ref_Mono 2.7–9.9%）。FLT3 在 3' 数据稀疏（绝对阳性率非 100% 属 dropout），但**富集方向跨 3 平台稳健** → cDC2-called 确为 DC 谱系，非 CD1C+ 单核。单核侧 MNDA/CSF1R/SERPINA1 因 cDC2 本属髓系而共享、不判别（符合生物学）。ZBTB46 稀疏/噪声大（Ref_Mono 背景在 RM260417-3 达 30%），**不作 load-bearing**。

### 3.3 CD1C+CD14+ DC3 中间态普查（关键限定）

| 样本 | 平台 | CD1C+CD14+ 双阳 | →cDC2-called | →单核(主含 Ref_Mono strict) |
|---|---|--:|--:|--:|
| WBC-20250821-1 | droplet | 28 | 0 | 24 |
| RM260414-4 | microwell | 254 | 0 | 190 |
| RM260417-3 | droplet | 336 | 4 | 283 |
| RM260417-4 | microwell | **1120** | 8 | 871 |
| RM260420-2 | microwell | 742 | 1 | 680 |
| RM260421-2 | microwell | 103 | 0 | 81 |

双阳云在微孔患者**很大**（最高 1120），但**进 cDC2-called 仅 0–8 个**（cDC2 召出里双阳占比仅 ~2–3%，4/247、8/336）；绝大多数经 Ref_Monocyte strict path 归入单核。

→ cDC2 召出**干净**，恰恰因为 DC3 中间态被分流到单核。这是**限定条件而非否定**：cDC2 子型 = 干净核心，不含 DC3 中间态。

### 3.4 污染下限（§0.2，supporting）

Ref_Monocyte 中 cDC2 轴 > Classical_Mono 的比例仅 0–5.5%（多数 <1%）；Ref_Mono cDC2 轴 q90 ≈ 0。干净单核未点亮 cDC2（下限低）。按不对称原则这不单独证明 GO，但移除了强 NO-GO 信号；判定依据为 §3.2 独立 marker。

## 4. 判定逻辑（§0.4 + advisor）

- 原直觉「cDC2↔单核不可分 → NO-GO」被数据推翻：独立 FLT3 证据强、跨 3 平台、非循环。
- 但 advisor 抓出 pass-1 轴基因循环陷阱 + DC3 不对称：双阳云大且被甩进单核 → 不能写无条件 GO，落在 advisor 预判的"**核心可分、中间态不可解**"的有条件支。
- 故：**GO（有条件，限 CD14-阴核心，audit-only）**。

## 5. 实现条件（**当前搁置**，见 §1.1；仅在将来确有临床需求决定推进时适用，另起 Tier 3 PR + benchmark）

1. **audit-only**（§7.1）：DC 子型只进 audit CSV，主报告不把 cDC2 当强生物结论（沿用现有 §7.1 口径）。
2. **CD14-low 负门 + CD1C/FCER1A 正门**：cDC2-called 已天然 CD14-阴；显式加门以防 DC3 中间态混入。
3. **CLEC10A / FCGR2B 不作 load-bearing**：二者偏漏（Ref_Mono CLEC10A 最高 59%、FCGR2B 最高 53%，均 RM260417-4 微孔）。靠 CD1C+FCER1A+（轴）+ FLT3 富集（独立）。
4. **显式记录 DC3 中间态归口**：CD1C+CD14+ 报为单核/未定，**不**报为 cDC2；cDC2 计数=干净核心，避免宣称完整 DC3 计数。
5. **实现方式**：对 DC_APC 细胞在 3 个 DC 轴重跑 argmax 写 Lineage_Subtype（cDC1/cDC2/pDC/DC_NOS），≈10 行；属分类变更 → 走 benchmark + 同步 §7.2 文档。

## 6. 方法论教训（候选入 lessons §0）

**轴内基因做"独立"验证 = 循环**：用 detector/轴的定义基因去验证该 detector 的输出，是同义反复。验证 identity 轴的特异性必须用**轴外**的 canonical marker（如本例 FLT3 之于 cDC2 轴）。已在本评估 pass-1→pass-2 体现（advisor 截获）。

## 7. 证据可复现

```bash
# pass-1 (轴基因, 仅作背景, 已知循环):
#   scripts/audit/p8_cdc2_feasibility_pass1_axis.R        → /tmp/p8_counts.csv, /tmp/p8_markers.csv
# pass-2 (独立 marker + DC3 普查, 判定层):
#   scripts/audit/p8_cdc2_feasibility_pass2_independent.R → /tmp/p8_independent_markers.csv, /tmp/p8_dc3_census.csv
# 输入: 14 样本 /path/to/scRNA-results/<sid>/processed/<sid>_normalized.rds (Identity_* 轴 + PanLeuko_Class)
~/miniconda3/envs/sc_env/bin/Rscript scripts/audit/p8_cdc2_feasibility_pass2_independent.R
```
脚本随本 PR 提交于 `scripts/audit/`（durable，可重跑）；只有其 CSV 输出写到 `/tmp`（scratch）。本文表格为脚本输出摘要，是 durable 结论源。
