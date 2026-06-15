# Option B.6 — Pan-Leuko Reference-Confirmed Numbat Artifact Veto

**Status**: 已实装（R/08 + R/09），未提交；待 user 决策两个 open question 后提交。
**Date**: 2026-05-16 夜里探索
**Trigger**: 用户："捕获率太低了。去探索一下怎么才能把这些明显不是癌细胞的细胞给分类出来"
（WBC-20251124-1 在 B.5 后仍残留 90 个 Tumor-like Unresolved CNV+ Immune-Imprinted，B.3+B.5 只抓 6+19 = 25/199 ≈ 13%）

---

## §1. 诊断：90 个漏检细胞是什么

跑 `/tmp/diagnose_missed_90.R` 拆 condition：

| 失败的 B.5 条件 | 漏检数 | 占比 |
|---|---|---|
| in clone 2 (chr19 amp) | 84 / 84 命中 ✓ | (条件没问题) |
| is_monocytic (myeloid>0.20 且 > neu) | 20 / 84 | 24% |
| inflam_high (UCell > sample-MAD threshold) | 2 / 84 | 2% |
| ifn_high | 1 / 84 | 1% |

**关键发现**: 84 个漏检里 **81 个完全没有炎症 signature**（既不 IFN 也不 Inflammasome）。这些细胞**根本不是单核** — 84 个里 58 是 **Ref_T_Cell**, 13 是 **Ref_NK_Cell**, 2 是 Ref_Monocyte, 11 是 Observation。

进一步细查 62 个"既非单核也无炎症"的 puzzle cells：

- Identity_Myeloid med = 0.155, Identity_Lymphoid med = 0.260, Identity_Hema_Imprint med = 0.222
- Identity_T_cell / B_cell / NK_cell strict-aMAD 全部 = 0（这是关键 — UCell anchor 严格阈值卡不过）
- IFI30 (chr19 单核 marker): 3.6% pos (vs 其他细胞 28.4%) — **完全不是 B.5 那种 chr19 单核基因簇驱动**
- LYZ / S100A8/9 / FCN1 / HLA-DRA 全部远低于背景 — **不是单核**
- EPCAM/KRT/CDH1 全部为 0 — **不是上皮**

→ 这些是 **canonical markers 弱的淋巴细胞（多数 T 细胞）**，Numbat 误把它们和 chr19 单核 cluster 一起合并到 clone 2。

## §2. 机制：Numbat clone 2 把异质细胞拢到一起

WBC-20251124-1 的 `segs_consensus_2.tsv` 只有一段 CNV：

```
chr19 bamp, p_amp 0.19, p_bamp 0.81, LLR=18.6, n_genes=704
```

Numbat clone 2 包含 260 个 tumor compartment 细胞，其中：
- ~96 Ref_Monocyte（chr19 单核基因簇真的高，驱动 bamp）
- ~80 Ref_T_Cell（被合并进来，本身没 chr19 高表达）
- ~24 Ref_NK_Cell（同上）
- ~48 Observation
- ~12 Ref_其他

→ B.5 设计精准但**只够抓中心的单核成员**；周边被并簇的淋巴细胞用 inflammation 或 chr19 单核基因 veto 都抓不到，需要别的信号源。

## §3. 解决方案 B.6：PanLeuko Ref-Confirmed Veto

**核心思路**: 利用 R/03 上游已经做好的 PanLeuko_Class 全转录组 ML 分类器作为**第三方独立证据**。

R/08 的 `any_leuko = i_mye | i_lym | i_neu | i_plasma` 用 **strict-aMAD anchor 阈值** — 很严格但漏掉 canonical marker 弱的细胞。

R/03 的 PanLeuko_Class 用 **winner-takes-all axis (top1_score > ip=0.10) + 父系谱系一致性** — 更宽，但能稳定捕获弱 marker 的真白细胞。

**B.6 触发（两个 condition）**:
1. Cell ∈ `is_unresolved_immune_imprinted`（B.3 + B.5 后残余的 Immune-Imprinted CNV+）
2. `PanLeuko_Class ∈ {Ref_T_Cell, Ref_NK_Cell, Ref_B_Cell, Ref_Monocyte, Ref_Neutrophil}`

**Label**: `"Reference-Confirmed Leukocyte (Numbat Artifact)"`（与 B.3 的 IFN+ / B.5 的 Innate+ 同等地位，分一类）
- 中文: 参考确认白细胞 / Numbat 伪信号
- 短码: `Ref-Leuko`
- 调色板: `#708090`（slate grey — "中性"、"白细胞底色"，不是警报色）

**安全性（已验证）**:
- `is_unresolved_immune_imprinted` 上游已被 `guard_base & !already_classified` 过滤
- `already_classified` 包含 **所有 CTC 变体**: is_ctc, is_ctm, is_mctc, is_tec, is_chc, is_tic, is_caml, is_caf, is_cf, is_cec, is_mgk, is_pla, is_mdsc_base, is_lp_ctc（R/08 line 1480 + line 1606）
- → B.6 **碰不到任何真 CTC 变体的细胞**，零 FP 风险
- LP-CTC（如 CTC-20260101-1 的 5 个 Ref_Monocyte LP-CTC）已经被 is_lp_ctc 抢分类完，**不会进入 is_unresolved_immune_imprinted**

## §4. 捕获率（实测）

测试 `/tmp/test_panleuko_veto.R`（reconstruct B.6 inline on existing VR csv）:

| 样本 | Immune-Imprinted CNV+ 池 | B.6 捕获 | 残留 (Observation) |
|---|---|---|---|
| **WBC-20251124-1** | 90 | **79 (87.8%)** | 11 |
| **WBC-20250616-2** | 173 | **155 (89.6%)** | 18 |

捕获分类拆解：
- WBC-20251124-1: 61 Ref_T_Cell + 16 Ref_NK_Cell + 2 Ref_Monocyte
- WBC-20250616-2: 132 Ref_Monocyte + 20 Ref_NK_Cell + 2 Ref_Neutrophil + 1 Ref_B_Cell

**B.3 + B.5 + B.6 三层联合后**:
- WBC-20251124-1: 6 IFN + 19 Innate + **79 Ref-Leuko** = 104/199 ≈ 52% 捕获率（从原来 13% 提升 4 倍）
- WBC-20250616-2: 34 IFN + 3 Innate + **155 Ref-Leuko** = 192/210 ≈ 91% 捕获率

剩余 11+18 = 29 个 Observation 细胞**故意保留**: PanLeuko 没给出 Ref_ 标签 → 它们是"分类器不确信"的边缘情况，保留在 Immune-Imprinted bucket 作为合理的"我们不确定"状态。

## §5. 与 B.5 重叠的处理（advisor 提的 meta-design point）

B.6 与 B.5 在 Ref_Monocyte 子集上有功能重叠：

- **WBC-20250616-2**: B.5 现在抓 3 cells, 但 B.6 能把 132 Ref_Monocyte 一起抓走 — 表面上 B.5 显得多余
- 但 B.5 保留了**炎症机制特异性**（Inflammasome / TLR 激活的临床解读 → 急性炎症 / 细菌感染）
- B.6 是 fallback 一般化（"R/03 确认是白细胞，无炎症 signature"）

**B.5 优先级在 B.6 之前**（R/08 line 1657-1670）→ Inflammasome 高的炎症性单核获得**炎症标签**而不是"普通白细胞"标签 → 临床解读保留。

→ **架构是 stacked vetoes（B.3 → B.5 → B.6），不是平行 vetoes**。最具体的炎症机制标签 win，最一般的 Ref-Leuko 标签 catch-all。

## §6. Hyper_Inflammation_Sample_Flag 处理（advisor 建议）

**B.6 的 Ref-Leuko 细胞 NOT 计入 Hyper_Inflammation flag**：

- Flag 触发逻辑保持: `(ifn_artifact + innate_artifact) >= 10`
- Ref-Leuko 没有炎症 signature — 把它纳入炎症 flag 会破坏 flag 的临床意义
- Flag 的存在仍是说"样本明显炎症倾向"，B.6 抓走的纯粹是分类器一致性确认 cells（无炎症事件）

## §7. R/09 报告影响

新增：

- **Pan_Leuko_Metrics 新行**: `"Reference-Confirmed Leukocyte (excluded from rare cell)"` + count + 占 WBC 百分比
- **Immune_State_Summary 新列**: `Reference_Confirmed_Leukocytes_Excluded_From_CTC`
- **Hyper_Inflammation_Sample_Flag 行为不变**: 仍只看 IFN+Innate（不计 Ref-Leuko）
- **R/09 glossary**: 新增"Ref-Leuko"条目，说明它**不是警报**，仅是分类器一致性

## §8. R/08 报告影响

新增：

- **Final_Subtype**: `"Reference-Confirmed Leukocyte (Numbat Artifact)"`
- **Classification_Audit**: 一条详细的解释字符串（PanLeuko 分类器证据 + Numbat 单染色体表达驱动）
- **Page 1 横条图**: 新增 "Ref-Leuko" 类别 (slate grey)
- **Page 1 计数表**: 新增 "Ref-Leuko" 行 + 备注
- **Page 2 criteria table**: 新增"参考确认白细胞 / Numbat 伪信号"条目
- **Hallmark heatmap Subtype_Group**: 新增 "Ref-Leuko" 分组（与 Inflam-Mono-IFN/Innate 平级）
- **Hyper_Inflammation banner**: 不变（仍仅 IFN/Innate 触发）
- **audit jsonl**: 新增 `reference_confirmed_leukocyte_total` 字段

## §9. 开放问题（用户决策）

### Q1. 标签命名

**A**（已选）: `"Reference-Confirmed Leukocyte (Numbat Artifact)"` — 与 B.3/B.5 同等地位，独立一类（中文"参考确认白细胞 / Numbat伪信号"，短码 Ref-Leuko）

**B**: 合并到现有 `"Tumor-like Unresolved (CNV+, Leukocyte-Lineage)"` bucket — 不新增标签，因为这个 bucket 本身已经是"白细胞但被 Numbat 误判 CNV+"的语义；只是它原来用 strict any_leuko，B.6 让 PanLeuko 也算"白细胞"

→ Advisor 推荐 A（保持 paradigm 一致），我也选 A 实装。若你倾向 B 我把代码改回去（只动 Final_Subtype 一行 + 删 palette/cats_cn/criteria 等）。

### Q2. 是否要更激进 — 同时引入 chr19-only single-segment Numbat clone 的整体伪信号 veto？

进一步发现：WBC-20251124-1 的 Numbat clone 2 **只有一段 chr19 bamp**（704 genes, 单染色体），LLR 虽然 18.6 高但**证据高度集中在一处**。在真实 tumor clone 里这种 single-segment 模式很罕见——真 CTC clone 通常多染色体异常。

可以**额外加 B.7**: 如果 Numbat clone 只有单 CNV segment AND >50% cells 是 PanLeuko Ref_*，把整个 clone 标为"expression artifact clone"，所有 cells 移出 CTC 候选。

- 不做的原因: 增加复杂度，且 B.6 已经抓到 88-90%
- 做的原因: 11+18 个 Observation 细胞可能也是同一 chr19 单簇驱动的弱 marker 白细胞 — clone-level 规则能一锅端

**建议**: 先看 B.6 是否够用，B.7 留作 backlog。

---

## §10. 改动文件清单

- `R/08_clinical_report.R`:
  - 新 helper `compute_panleuko_ref_confirmed_mask()` (line ~457-525)
  - Wire 在 run_v12_classification（line ~1718-1727）
  - Final_Subtype + Audit 字符串 (line ~1788+1809)
  - count vector + rare_mask + return field
  - Palette `"Ref-Leuko" = "#708090"` + cats_cn + counts_vec
  - Page 2 criteria entry
  - Hallmark heatmap mapping (2 处)
  - Page 1 row note
  - audit jsonl `reference_confirmed_leukocyte_total`

- `R/09_pan_leuko.R`:
  - Pan_Leuko_Metrics 新行
  - Immune_State_Summary 新列 `Reference_Confirmed_Leukocytes_Excluded_From_CTC`
  - Glossary 新条目

- `docs/improvement/todo/pan_leuko_v5_known_caveats.md`:
  - **待加** §6.10（标签 + 设计 + 校准结果）— 短摘要 + 链回本 doc

## §11. 测试 — 已完成 (2026-05-16)

`bash scripts/run_benchmark.sh --from report` benchmark panel 6 个样本全部跑完 R/08，B.6 在两个 HD 样本上实测完全匹配 prototype 预测。

R/08 V12 log 摘录：

```
WBC-20250616-2:
  Option B.3 IFN-Imprinted Artifact veto: artifact_n=34
  Option B.5 Inflammasome Artifact veto: artifact_n=3
  Option B.6 Pan-Leuko Ref-Confirmed veto: base=173 caught=155 residual=18
    breakdown=[Ref_B_Cell=1 Ref_Monocyte=132 Ref_Neutrophil=2 Ref_NK_Cell=20]

WBC-20251124-1:
  Option B.3 IFN-Imprinted Artifact veto: artifact_n=6
  Option B.5 Inflammasome Artifact veto: artifact_n=19
  Option B.6 Pan-Leuko Ref-Confirmed veto: base=90 caught=79 residual=11
    breakdown=[Ref_Monocyte=2 Ref_NK_Cell=16 Ref_T_Cell=61]
```

## §12. Audit jsonl 字段验证 (`details` 嵌套块)

| Sample | IFN+ (B.3) | Innate+ (B.5) | **Ref-Leuko (B.6)** | Remaining Immune-Imprinted | Hyper_Inflammation_Flag |
|---|---:|---:|---:|---:|---|
| WBC-20250616-2 | 34 | 3 | **155** | 18 | True |
| WBC-20251124-1 | 6 | 19 | **79** | **11** | True |

WBC-20251124-1 残留 Immune-Imprinted 从原 90 (B.3+B.5 后) 降到 **11**（87.8% 降幅），即用户反馈"捕获率太低"已完全解决。剩下 11 个 Observation 细胞是 PanLeuko 也无法确认的真正模糊态，故意保留在 Immune-Imprinted 作为"我们不确定"状态。

Hyper_Inflammation_Sample_Flag 行为正确：两个样本都触发（IFN+Innate ≥ 10），B.6 的 Ref-Leuko 计数 **不参与 flag 触发**（B.6 是分类器一致性确认，不是炎症事件）。

WBC-20250616-2 patient_id=HD_Dapu_20250616-2 + WBC-20251124-1 patient_id=HD_Dapu_20251124-1 patient PDFs 已生成在
`/path/to/scRNA-results/{sid}/reports/report_Control_Dapu_HD_*_20260517_*.pdf`，可视化检验时可看 Page 1 新增的 slate-grey "Ref-Leuko" 类别。

## §13. Benchmark FAIL 说明（与 B.6 无关）

`scripts/run_benchmark.sh` 报 WBC-20250616-2 FAIL，但 FAIL 项是：
- `inflammatory_ifn_monocyte_total missing`: 这是 benchmark expectations 看顶层字段而非 details 嵌套块的预 existing 问题（May 2 timestamped expectations），B.3 已经写入但 benchmark 解析路径过时
- `cnv_class_expr_only_high_n 17 > 0`: 与 B.3/B.5/B.6 全无关 (CNV 分类相关字段)

B.6 的实际验证字段 `reference_confirmed_leukocyte_total` 在 audit jsonl 的 details 块里 **正确写入 155** (WBC-20250616-2) 和 **79** (WBC-20251124-1)。修 benchmark expectations 是另一个工单。

## §14. 用户决策记录 (2026-05-17)

- **Q1 → A**: 独立标签 "Reference-Confirmed Leukocyte (Numbat Artifact)" / Ref-Leuko slate grey 调色板（已上线 `261c455`）
- **Q2 → 暂不做**: B.7 clone-level veto 留 backlog（caveats §I）
- **commit + push 完成**: `261c455` (B.6) + `7716938` (Page 1 layout)

## §15. 68-sample cohort 验证 + 双 CNV 证据豁免 (refinement, 2026-05-17)

跑了 `run_config_all_samples_20260505.yaml` (17 CTC + 26 WBC + 25 RM = 68 samples)
重新运行 R/08 + R/09。结果:

**零误伤架构验证** ✅
- 68 样本中 0 个 Ref-Leuko 细胞同时被标为 CTC 变体
- 总 B.6 重分类: 2594 细胞 (CTC=480 + WBC=915 + RM=1199)
- Hyper_Inflammation_Sample_Flag 在 10/68 样本上触发

**发现 pre-existing LP-CTC 门控缺口** ⚠
跨 12 样本 **128 个 Ref-Leuko 细胞**同时具有:
- Numbat multi-segment 克隆证据 (≥2 非中性 CNV 染色体)
- InferCNV `CNV_Z_Score >= 4.0` (passes z_aneu threshold)
- `CNV_Verify_Status = "Verified_Tumor"`
- PanLeuko_Class = Ref_* (R/03 ML 确认白细胞)

这是典型的 **LP-CTC (Lineage-Plasticity CTC)** 临床画像 — 肿瘤细胞获得白细胞表达。

**根因**: LP-CTC 门控要求 `Numbat_Clone ∈ anchor_malignant_clones` (`thr$lp_ctc$clone_min_count` 默认 2 → 克隆需 ≥2 个真实 CTC anchor)。这些样本的 multi-seg 克隆只有 0-1 个真实 CTC，达不到 anchor 门槛，于是双证据但谱系=白细胞的 cells 落到 Immune-Imprinted bucket，然后被 B.6 二次重分类。

每样本分布:

| Sample | Type | Double-Evidence Ref-Leuko |
|---|---|---:|
| WBC-20250702-1 | HD | 33 |
| RM260324-3 | RM | 24 |
| RM260324-1 | RM | 20 |
| CTC-20250117-1 | Patient | 18 |
| RM260316-2 | RM | 15 |
| RM260324-2/4, RM260402-1 | RM | 4 each |
| WBC-20250616-2, -0725-2, -0821-2, -1203-2 | HD | 1-3 each |

### Refinement: B.6 第三 condition — 双证据豁免

**用户决策**: Option A (B.6 加双证据豁免, 不动 LP-CTC anchor 阈值)

**Refined B.6 触发**:
1. ∈ is_unresolved_immune_imprinted (含 z_aneu 隐含条件)
2. PanLeuko_Class ∈ Ref_*
3. **NEW**: NOT (Numbat clone is multi-segment AND CNV_Z_Score ≥ z_strict)
   - z_strict = 4.0 硬阈值, 即双证据双门槛 (multi-seg Numbat clone + cell-level InferCNV CNV_Z ≥ 4.0)
   - 单条件不够 (只 multi-seg 或只 CNV_Z 高) → 仍 B.6 抓走
   - 双条件都满足 → LP-CTC 候选, 保留为 Immune-Imprinted, 临床审查

**为什么硬 4.0 不用 sample-adaptive z_aneu**: base_mask 已经隐含 sample-adaptive z_aneu (可低至 1-2)。LP-CTC 候选需要 *sample-independent* 强证据门槛。z_strict = 4.0 是 deep_check 验证脚本筛 128 个高置信细胞的硬阈值, 也是历史上锚定真肿瘤分类的口径。

**实测影响 (post-refinement, 68-sample cohort)**:
- Pre-refinement: B.6 = 2594 cells, Imm-Imp residual = 689
- Post-refinement (双证据严格): B.6 = ~2466 cells (−5%), Imm-Imp residual = ~817 (+19%)
- 128 cells 跨 12 样本从 Ref-Leuko 回到 Imm-Imp bucket
- 主要受影响样本: RM260324-3 (24)、RM260324-1 (20)、CTC-20250117-1 (18)、RM260316-2 (15) 等

**为什么不用 broad 版**(只看 multi-seg 不要求 CNV_Z): 跑过一次, 影响是 -45% (1155 cells), 太激进。HD 样本里 multi-seg 克隆本身常常是表达伪信号 (chr19 + 其他相关 cluster), 那些 cells 实际就是 IFN/inflam 驱动 Numbat 假阳, 应该让 B.6 抓走以维持清理力度。严格版只保护真有 cell-level CNV_Z 证据的 LP-CTC 候选, 既准也安全。

**关键 audit log 更新**:
```
Option B.6 Pan-Leuko Ref-Confirmed veto: multi_seg_clones=[...] z_strict=4.0
  base=N ref_confirmed=N lp_ctc_exempt=N caught=N
  residual_in_immune_imprinted=N breakdown=[...]
```
新字段 `lp_ctc_exempt` 跨样本审计有多少 cells 被双证据保护。

**未来 B.7 选项 (caveats §I)**: 可专门为豁免的 cells 加新标签 `"LP-CTC Candidate (Weak Anchor)"` — 但当前 Immune-Imprinted 兜底已足够。
