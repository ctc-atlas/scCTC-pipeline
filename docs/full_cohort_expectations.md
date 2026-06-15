# 全量 43 样本 V13 跑批预期结果 (Full-Cohort Expectations for V13)

> **生成时间**: 2026-04-20, 用于 `configs/run_config_full.yaml` 的 43 样本 V13 全量回归。
>
> **预期口径**: 沿用 `configs/benchmark_panel.yaml::benchmark_expectations` 中 V12.8/V13 终态的 FP/FN 护栏; 本表按队列归纳, 为每个样本设定 `expected` (硬门) 与 `warn` (软哨), 跑完由 `scripts/benchmark_summarize.py` 类似思路人工比对 `_strategy_audit/<sid>/strategy_change_audit.jsonl`。
>
> **不跑 benchmark 哨兵的理由**: benchmark_panel 只含 6 样本, 全量另有 43 个。本文档是全量版, 专门对齐 `matrix_inventory.md` 的真实临床标签 (config 里仍写 "Unknown" 的条目以 manifest 为准)。
>
> **参考口径**:
>
> - `docs/rare_cell_strategy_v15.md` — 当前分类判据逻辑
> - `docs/matrix_inventory.md` — 临床/处理元数据
> - `configs/benchmark_panel.yaml::benchmark_expectations` — 单样本 FP/FN 门槛模板

---

## 全局阈值模板 (Template Per Role)

| 角色 | ctc_total | chc_total | tic_total | caml_total | caf_total | mctc_total | tec_total | cec_total | unresolved_tumor_total |
|---|---|---|---|---|---|---|---|---|---|
| `healthy_negative` (纯健康 WBC) | ≤2 硬 | ≤2 | ≤2 | ≤2 | ≤2 | ≤2 | ≤2 | ≤15 warn | ≤5 |
| `healthy_spike` (健康+癌细胞系) | ≥10 硬, 主信号 | ≤5 | ≤5 | ≤5 | =0 硬 | ≤5 | ≤5 | ≤15 warn | ≤50 warn |
| `patient` (CTC 富集 / 胸水 / 灌洗液) | ≥5 硬下限 | warn | warn | warn ≥1 | warn ≥1 | warn | warn ≤50 | warn | ≤100 warn |

`healthy_spike` CTC 下限按细胞系载量分层:
- **SW620 / SK-BR-3 / MDA-MB-231 / HeLa / A549** 上机 ~1000 细胞 → 回收率 20-80% → CTC ≥ 10 合理下限。
- V12.8 源头净化后, **A549** 会被释放回 CTC 通道 (原 126 例误入 unresolved), 设 A549 spike CTC ≥ 50 为硬下限, 非 A549 spike 维持 ≥ 10。

`patient` 按部位分层:
- **外周血 CTC 分选** (结直肠癌 / 乳腺癌 / 肝癌血液): CTC ≥ 5 为经验下限, 少于 5 属于罕见 / 需要 core review。
- **胸水 / 灌洗液**: CTC ≥ 20 (组织脱落细胞载量高), unresolved 可 warn 到 100。

---

## A. 健康纯 WBC (阴性对照, 14 + 1 个)

**判定规则**: 所有恶性通道 ≤ 2, CEC warn ≤ 15 (shed endothelium + 心血管应激合理存在), unresolved_tumor ≤ 5。

| Sample_ID | Platform | 处理 | 备注 |
|---|---|---|---|
| WBC-20250616-2 | dapu | ctc 分选 Q6, 活率 99.2% | benchmark N1 金标, 预期与 benchmark 一致 |
| WBC-20250616-4 | dapu | ctc 分选 Q6, 活率 99.3% |  |
| WBC-20250702-1 | dapu | ctc 分选 Q6, 活率 99.2% |  |
| WBC-20250821-1 | dapu | wbc 分选 Q6I, 活率 87.5% | 经清洗, 轻度应激 |
| WBC-20250821-2 | dapu | wbc 分选 Q6I, **活率 37.2%** | **低活率极端对照**, 大量 MT rescue, unresolved_tumor 可能 warn 到 ~10 |
| WBC-20250821-3 | dapu | ficoll, 活率 99.3% | Ficoll 梯度, 红细胞背景更低 |
| WBC-20251105-1 | dapu | ctc 分选 Q115, 活率 98.4% |  |
| WBC-20251105-2 | dapu | ctc 分选 Q115, 活率 97.4% |  |
| WBC-20251124-1 | dapu | wbc 分选 Q6I3-V3, 活率 95.7% | benchmark N2 金标 |
| WBC-20251203-1 | dapu | wbc 分选 Q6I3-V3, 活率 99.4% | RM251203-1, 纯白细胞 |
| WBC-20251204-1 | dapu | wbc 分选 Q6I3-V3, 活率 99.4% | RM251204-1, 纯白细胞 |
| WBC-20251215-H1-1 | dapu | ctc 分选 Q115-V5, 活率 98.4% | H1-1 纯白细胞对照 (与 H1-2 配对) |
| WBC-20250623-1 | xingeyuan | ctc 分选 S5, 活率 97.5% |  |
| WBC_20250305_Ficol | xingeyuan | ficoll, 活率 94.6% |  |
| WBC_20250305_S5 | xingeyuan | ctc 分选 S5, 活率 94.4% |  |

---

## B. 健康 + 癌细胞系 spike-in (11 个)

**判定规则**: CTC ≥ 硬下限 (按细胞系分层), CAF = 0 (纯细胞系无基质), CHC/TIC/CAML ≤ 5 (细胞系是裸 CTC, 不该出现嵌合)。

| Sample_ID | Platform | Spike 类型 | 上机比例 | target_tumor_type | CTC 硬下限 | 备注 |
|---|---|---|---|---|---|---|
| WBC-20250616-1 | dapu | SW620 (CRC) | WBC:1.9w + SW620:1k | colorectal_cancer | ≥10 | 活率 97.2%; benchmark 库无此样本, 首次 V13 预期 |
| WBC-20250725-1 | dapu | HeLa (宫颈癌) | WBC:2.4w + HeLa:1k | cervical_cancer → 无配套 marker, fallback 到 generic epi | ≥10 | benchmark S1 金标 |
| WBC-20250725-2 | dapu | HeLa | 同上 (P2) | 同上 | ≥10 |  |
| WBC-20251014-1 | dapu | A549 (NSCLC) | WBC:1.9w + A549:1k | non_small_cell_lung_cancer | ≥50 | benchmark S2; V12.5/V12.8 专修样本 |
| WBC-20251202-1 | dapu | SK-BR-3 (乳腺) | WBC:1.8w + SKBR3:0.4w | breast_cancer | ≥10 | 活率 96.8%; SK-BR-3 死细胞多结团, 实际捕获 ~2k |
| WBC-20251202-2 | dapu | SK-BR-3 | 同上 | 同上 | ≥10 | 活率 98.0% |
| WBC-20251203-2 | dapu | MDA-MB-231 (TNBC) | WBC:1.9w + 231:0.1w | breast_cancer | ≥10 | RM251203-2, TNBC 为 Basal-like |
| WBC-20251204-2 | dapu | MDA-MB-231 | 同上 | 同上 | ≥10 | RM251204-2 |
| WBC-20251215-H1-2 | dapu | MDA-MB-231 | 同上 | 同上 | ≥10 | H1-2 (与 H1-1 配对) |
| WBC-20250724-1 | xingeyuan | HeLa | WBC:2.3w + HeLa:0.1w | cervical_cancer | ≥10 | 活率 98.7%; **已有 V13 PDF, 可首批对照** |
| WBC-20250724-2 | xingeyuan | HeLa | 同上 | 同上 | ≥10 | 活率 99.2% |

**关键风险**: HeLa / 宫颈癌在 `aucell::tumor_subclones` 里没有对应 subclone 基因集 (当前支持 Luminal_ER_PR / HER2_Enriched / Basal_Like_TNBC / Prostate_AR / Colorectal / SCLC / NSCLC / Pancreatic), 报告 AUCell 子克隆映射会为空或退化到 Basal_Like。**这是 V13 已知限制**, 非 FN 回归。

---

## C. 癌症患者 · 结直肠癌血液 (10 个)

**判定规则**: CTC ≥ 5 为经验下限; CAML / CEC 可能 ≥ 1; 如患者载癌极低 CTC 可 warn 下限 (需要 core review)。CAF 偶见 (血液中通常无, 但转移性患者可见活化基质)。

| Sample_ID | Platform | 临床 | CTC 下限 | 备注 |
|---|---|---|---|---|
| CTC-20250109-1 | xingeyuan | 结直肠癌血液, 活率 97% | ≥5 warn | 上机 2.5w |
| CTC-20250116-1 | xingeyuan | 同上 | ≥5 warn |  |
| CTC-20250117-1 | xingeyuan | 同上, 2.8w | ≥5 warn |  |
| CTC-20250210-1 | xingeyuan | 同上, 3.0w, 活率 94% | ≥5 warn |  |
| CTC-20250212-1 | xingeyuan | 同上, 2.0w | ≥5 warn | 10x-style outs 路径 |
| CTC-20251202-1 | xingeyuan | 同上, 2.5w, 活率>90% | ≥5 warn |  |
| CTC-20251225-1 | xingeyuan | 同上, 2.8w, 活率 95% | ≥5 warn |  |
| CTC_20250227_S | xingeyuan | 同上, 3.25w, 活率 99.1% | ≥5 warn | 新格元建库 Index01 |
| CTC_20250227_R_OM | xingeyuan | 同上, Index02 | ≥5 warn | 同批次复制实验 |
| CTC_20250227_R_COP | xingeyuan | 同上, 6.5w, Index03 | ≥5 warn | 双倍上机量 |

**异常哨**: 若 CTC_total < 5 且 unresolved_tumor > 10, 提示要么载癌极低, 要么 plasma/hema 通道有新污染源 (参考 V12.8 SDC1/XBP1 模式)。

---

## D. 癌症患者 · 肝癌 (4 个)

**判定规则**: CTC ≥ 1 warn 下限 (AFP/GPC3/EPCAM/CD24 联合); 灌洗液样本 CEC/unresolved 偏高属物理合理。

| Sample_ID | Platform | 临床 | 备注 |
|---|---|---|---|
| CTC-20251220-1 | xingeyuan | **灌洗液-2h**, 2.5w, 活率 97% | 组织脱落细胞多, 预期 CEC 上限放到 30, unresolved 上限 warn 50 |
| CTC_20250304_Liver | xingeyuan | 血液, 3w, 活率 96.5% |  |
| CTC_20250307_Liver | xingeyuan | 血液, 3.24w, 活率 99.0% |  |
| CTC_20250311_Liver | xingeyuan | 血液, 3.13w, 活率 99.7% |  |

---

## E. 强证据但 config 标 Unknown (2 个, benchmark 金标)

| Sample_ID | 真·临床 | benchmark 期望 |
|---|---|---|
| CTC-20260101-1 | 肺癌胸水 (NSCLC) | ctc ≥ 20, caml ≥ 1, caf ≥ 1, unresolved ≤ 100 warn |
| CTC_20260103_1_xingeyuan | 乳腺癌+心脏病血液 | cec ≥ 5, caml ≥ 1, tec ≤ 50 warn, unresolved ≤ 10 warn (V12.7 双层免疫神盾修复后) |

---

## F. 真·Unknown (1 个)

`CTC_20260102_1_dapu` — manifest 也是 Unknown, 暂不设 expectation, 跑完做自由探索。可按 "CTC 分选 + dapu droplet" 背景推断是血液/液体活检样本; 若出现 CTC > 5 + has_hema_imprint 主导 → 当 CRC 候选; CTC > 5 + 突出 CEC → 当乳腺/心血管; 保留核验余地。

---

## 跑完后比对方法 (Post-run Comparison Protocol)

每个样本的分类计数读自:
```
/path/to/scRNA-results/<sid>/_strategy_audit/<sid>/strategy_change_audit.jsonl
```
其中 `event: "classification_complete"` 的 JSON 含 ctc_total / caml_total / caf_total / cec_total / tec_total / chc_total / tic_total / mctc_total / unresolved_tumor_total 等字段。

跑完后用 `scripts/benchmark_summarize.py` 的思路写一个 43-样本版 summarizer, 对每个样本:
1. 读实际计数
2. 与本文件的角色阈值对比
3. 输出 Status Matrix (PASS / WARN / FAIL) + Deltas (与前次运行对比)

FAIL 样本列表按照 skill Rule #23 必须解释清楚, 不可暗中放宽阈值。

---

## 已知限制 (Known Limits Before Running)

1. **AUCell subclone 映射不全**: HeLa (宫颈癌)、SW620 (CRC, 虽有 subclone), 各肝癌患者都没有 Hepatocellular_Carcinoma 亚型基因集。肝癌会退化到 generic epi + AFP/GPC3 (`absolute_tumor_markers.liver_cancer`), 不报告亚克隆组成。
2. **Spike-in 嵌合误判**: SK-BR-3 / MDA-MB-231 体外混合 WBC 过程中会形成物理聚团 (SK-BR-3 结团率 3.3-6.4% 即是证据), 可能产生少量 is_dbl=TRUE 的 "伪 CHC", V12.5c `has_hema_imprint` winner-takes-all 设计为拦截这类假阳, 但 warn ≤ 5 为合理预期。
3. **肝癌灌洗液 (`CTC-20251220-1`)**: 组织脱落的正常肝上皮、胆管上皮都带 EPCAM + KRT8/18, 会与 HCC 肿瘤细胞混在一起, 仅凭 UCell 无法分辨; 需要 SCEVAN/InferCNV 的 z_aneu 区分。若 ctc > 0 但 cnv 支持薄弱 → 标 suspicious 而非 confident。
4. **低活率样本 (`WBC-20250821-2` 0.37)**: MT rescue 会大量放入, unresolved_tumor 波动预期偏高 (warn ≤ 10 而非 ≤ 5)。

---

## Audit 字段速查

以下字段在 `strategy_change_audit.jsonl::classification_complete` 里可直接读取, 用于对比:

- `ctc_total`, `ctc_naked`, `ctc_cloaked`, `ctm_total`, `mctc_total` — CTC 系列
- `caml_total` — 巨噬吞噬上皮
- `caf_total`, `cf_total` — 基质
- `cec_total`, `tec_total` — 内皮
- `chc_total`, `chc_double_total`, `chc_single_total` — 循环杂交
- `tic_total`, `tic_double_total`, `tic_single_total` — 肿瘤免疫簇
- `m_mdsc_total`, `pmn_mdsc_total` — 髓系抑制
- `unresolved_tumor_total`, `unresolved_guard_trimmed`, `unresolved_guard_trimmed_by_any_leuko`, `unresolved_guard_trimmed_by_hema_imprint` — V12.7/V12.8 新增诊断
- `dyn_thr_epi`, `dyn_thr_mye`, `dyn_thr_neu`, `dyn_thr_lym`, `dyn_thr_plasma`, `dyn_thr_caf_imprint`, `dyn_thr_stroma_burden`, `dyn_thr_endo_gold` — aMAD 动态阈 (用于 Deltas 对比)
