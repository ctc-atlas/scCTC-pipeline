# Pan-Leuko v5 — 已知坑与改进 backlog

> 整理 2026-05-15 v5 Phase 4 alt 验收前的审查发现。文档分两类：
> 1. **运行时风险**（每次 v5 重跑前要注意）
> 2. **遗留改进项**（需 Phase 5+ 或单独项目）

## 1. 运行时风险与缓解（每次 v5 跑前 check-list）

### 1.1 InferCNV step cache 必须手动清

**风险**：InferCNV 在 `${OUT}/${sid}/infercnv/` 写中间 step `.infercnv_obj` 文件。重跑时检测到这些文件 → **跳过 smooth_by_chromosome 直接接力** → 输出实际是旧 state，不反映新输入。

**实证**：2026-05-15 Phase 4 first rollback run 没清 cache → R/03 v4 正确写入新标签但 InferCNV 输出沿用 v5 state → HD CTC 数字没回到 baseline。

**缓解**：
- `scripts/ops/run_pan_leuko_v5_phase4_alt.sh` 已在 pre-flight Step 1 自动清理
- 任何手工 R/03 改造后的验收 rerun 必须清 `*.infercnv_obj`

### 1.2 Pooled_wbc_ref 与 R/03 一致性

**风险**：`/path/to/scRNA-results/.pooled_wbc_ref/pooled_wbc_counts.rds` 是从 68 样本汇聚构建，基于**v4 R/03 单基因门**标签。若启用 v5 R/03 anti-evidence 改造，in-sample 标签和 pooled ref 来源不一致 → Numbat baseline 失稳风险。

**v14c §12.5 文档化的解决路径**：R/03 改造后必须重建 pooled ref。

**Phase 4 alt 当前状态**：
- 实际验收需要重建 pooled ref
- 但鉴于 38 RM ≠ 68 samples (pooled ref 来源)，做单独 pooled ref 重建需要全 68 样本走 R/02+R/03 v5
- 短期可接受 "用 v4 pooled ref 做 v5 Phase 4 alt 验收" 作为 known confounder
- 长期：[issue D] 加入 SOP

### 1.3 配置覆盖检查

**风险**：v5 R/03 用 `config$pan_leuko_v5_r03_soft_gates_enabled` flag。默认 FALSE（rollback 后）。Phase 4 alt 测试必须用 runtime config（覆盖到 TRUE）。

**缓解**：`run_pan_leuko_v5_phase4_alt.sh` 自动生成 runtime config 设 TRUE。手工跑时记得用 `SCRNA_CONFIG_PATH=` 指向那个 runtime config。

---

## 2. 遗留改进项 backlog

### A. Send_To_Rare_Cell_Audit 死端 — Phase 5 集成

**现状**：
- v5 R/09 Phase 2 标 `Send_To_Rare_Cell_Audit = TRUE` 给 Epi-dominant cell (Identity_Epithelial > Identity_Hema_Imprint AND > 0.2)
- 但 cells **没有真正回送到 R/08 clinical_report 的稀有细胞 pipeline**
- 这些 Epi-dominant cells 在 v5 main lineage 被归为 `Not_WBC`
- v14c rare-cell pipeline 不会去看 v5 R/09 的 metadata 字段

**影响**：理论 CTC-WBC cluster 候选可能漏报。规模未知（实证 RM260325-2 有 1,699 个 Epi-dominant，但多数本来就在 v4 rare-cell pipeline 候选宇宙中，所以重叠不丢）。

**Phase 5 设计**：
1. R/09 完成后输出 `_send_to_rare_cell.csv` 列表
2. R/08 clinical_report 增加 "v5 referral candidates" 段：对这些 cells 单独跑 CNV verification
3. 在 PDF 报告里增列 "Pan-leuko referred suspect" 类别
4. benchmark：合并前后 CTC 计数变化必须有可控差异

### B. Confidence anchoring 在小 ref pool 上的 fallback 策略

**现状**：
- v5 R/09 Phase 2 用 strict_ref pool quantile 锚定 Lineage_Confidence (High/Intermediate/Low)
- 如果某个谱系的 strict_ref pool < `min_ref_n_for_anchor` (默认 30) → fallback to fixed threshold 0.10
- 当 NK 池 < 30 (RM 患者样本常见, 如 RM260420-2 NK=12)，所有 NK 救援都用 0.10 阈值 → Confidence 失真

**问题**：fixed 0.10 + low strict_ref n 时，Confidence 报告不可信。

**改进设想**：
1. 跨样本 pooled NK distribution 作为 fallback (类似 pooled_wbc_ref 思路)
2. 或对 strict_ref < 30 的样本，标 `Confidence = Insufficient_Reference` 而非估算
3. Phase 1 audit 输出 `confidence_anchored_pool_size` 字段，下游可过滤

### C. DC 子型 panel 进一步净化（cDC2 假阳）

**现状**：
- `Identity_DC_cDC2` panel = `CD1C, IRF4, CLEC10A, FCER1A`
- CD1C 在部分 Classical_Mono 也表达（数据上观察过 cDC2 中位 1,951、最高 11,541，明显假阳）
- v5 把 DC 子型 collapse 到单一 DC_APC 主轴 (`pmax(cDC1, cDC2, pDC)`)，子型只作 audit 字段
- 主分类不受影响，但子型分布失真

**改进设想**：
1. cDC2 panel 加入更严格 anchor: `FLT3` (DC 通用 + 强 lineage marker)
2. cDC2 anti-evidence: 惩罚 Classical_Mono base (CD14+LYZ+)
3. 或对 cDC2 加 `≥ 2 of 4` 规则 (类似 Eos Tier-1)

### D. Pooled_wbc_ref 重建 SOP

**触发条件**（任一）：
1. R/03 v5 anti-evidence 启用后第一次稳定上线
2. 上游样本队列新增 ≥ 10% (e.g., 68 → 75 samples)
3. v5 NK / ncMono / Mono panel 变化超过 50% 基因覆盖

**SOP（待写）**：
```
1. 所有 68 样本完成 R/02 + R/03 v5 输出
2. 备份当前 pooled_wbc_ref 目录
3. bash scripts/ops/run_build_pooled_wbc_ref.sh
4. 6 样本 benchmark 跑 --from infercnv (用新 pooled ref)
5. compare rare-cell counts pre vs post rebuild
6. acceptance: 稀有细胞计数变化 ≤ 5%, Healthy control 不出新假阳性
7. 若 PASS, 更新主 config (默认 pooled_wbc_ref_path); 否则回退
```

### E. Anti-evidence 权重的实证 grid search 校准

**现状**：v5 R/03 + R/09 Phase 2 anti-evidence stack 权重默认值：
```
nk_penalty_from_nmono:   0.60
nk_penalty_from_t:       0.80
nmono_penalty_from_nk:   0.70
nmono_penalty_from_t:    0.80
t_bonus_from_nk:         0.30
t_penalty_from_nmono:    0.80
```
是 v14c §3.4 风格的直觉初值，**未实证校准**。

**问题**：
- 权重太严：真 NK / ncMono / cytotoxic T 错杀（false negatives）
- 权重太松：FCGR3A 共享问题残留（false positives 仍存在）

**已实现的可调性**：权重通过 `config$thresholds$lineage_anti_evidence` 配置（无需改代码）。

**校准设想**：
1. 设计 grid search: 6 个权重各 3 档 (0.50/0.65/0.80) × 6 = 729 组合 → 太多
2. 实用：每个权重 ±0.1 单独扫，3-5 个 RM benchmark samples × few 组合 = 可行
3. 评价指标：HD CTC 数量 + NK 池规模 + CBC 临床范围对齐
4. v14c §11 benchmark 已有的 6 样本 panel 是天然 grid search 测试集

### F. Basophil/Mast cell panel 解耦

**现状**：`Identity_Basophil` panel 含 `MS4A2, TPSAB1, TPSB2, CPA3, HDC, GATA2` — 其中 `TPSAB1, TPSB2, CPA3` 实际是 mast cell tryptase/carboxypeptidase。

**影响**：
- 外周血上几乎全是 basophil（mast 极少），实践影响小
- 但 panel 严格性差，论文 reviewer 可能质疑
- 字段名 "Basophil" 误导

**改进**：
1. 改 yaml 字段名为 `Basophil_Mast` (要同步改 R 代码 9 处)
2. 或拆成 `Basophil` (MS4A2, HDC, GATA2) + `Mast_Cell` (TPSAB1, TPSB2, CPA3) 两个独立 axes，加 anti-evidence
3. 临床判读改为 "嗜碱/肥大样" 表述

### G. Phase 2 "早晚双 block" 一致性自动检查

**现状**：
- R/09 Phase 2 early block (line ~194) 算 Assigned_Lineage 并覆写 cell pools
- R/09 Phase 2 late block (line ~1240) 重算 Assigned_Lineage（幂等但浪费 ~1s/样本）
- 二者必须保持 logic 完全一致；如有人改 early 忘改 late → silent inconsistency

**改进设想**：
1. 提取 5-step + anti-evidence 到一个函数 `compute_v5_lineage_assignment()`
2. 放到 `scripts/init_pipeline.R` 或新建 `R/utils/lineage_v5.R`
3. R/03 + R/09 Phase 2 early + late 都调用此函数
4. 单一真理源，自动一致

### H. Lineage_Subtype.cDC2 标 "experimental" 字段

**现状**：v5 §第二阶段策略文档已提及 cDC2 子型假阳风险 (§11)。代码层面没有显式标记。

**改进**：
1. 当 `cDC2_count / DC_APC_total > 0.5` 时，audit jsonl 加 `cdc2_overcall_warning = TRUE` 字段
2. 报告侧把 cDC2 子型列名标 "(experimental, validate before clinical use)"
3. 校验后从 experimental 提升为 production

### I. Option B.7 — Numbat single-CNV-segment clone × PanLeuko-leukocyte-majority artifact veto (clone-level)

**动机**：B.6 在 WBC-20251124-1 上抓 79/90 (88%)，但仍残留 11 个 `PanLeuko_Class = Observation` 细胞 — 它们因分类器自身不确定无法被 B.6 触发，但很可能也是同一 Numbat 单染色体表达伪信号的"卷入"细胞。

**WBC-20251124-1 提供的物理观察**：
- Numbat clone 2 **只有一段 CNV** (`chr19 bamp`, 704 genes, LLR 18.6)
- 真实 tumor clone 通常**多染色体异常**——单染色体 high-LLR clone 是典型的"表达驱动伪 CNV"模式
- Clone 2 里大多数 cells (≥80%) 是 PanLeuko `Ref_*` (T/NK/Monocyte)，少数 Observation cells 共享同一伪 CNV 母体

**已实施 (2026-06-10) — 源头版，非逐桶 veto**：

> **关键纠正**：原草案把 B.7 设计成"移出 `is_unresolved_immune_imprinted` 桶"——这是**错的**。诊断 WBC-20251124-1 的 benchmark FAIL 时发现：clone 2 (单段 chr19 amp, 679 genes) 把 **168 个健康白细胞全标成 Verified_Tumor**，下游散进**九个去向**：B.3/B.5/B.6 各抓一部分(2+20+32)，但漏进 `is_unresolved_tumor` 桶 12 个 + `is_unresolved_immune_imprinted` 1 个 + CTC/mCTC 通道各 1 个。**B.3/B.5/B.6 都只在 immune_imprinted 桶里逐个剔除，碰不到 unresolved_tumor 桶与 CTC 通道**，所以逐桶版的 B.7 修不好真正 FAIL 的 `unresolved_tumor_total=12`。

实现为 `R/report/classify/cnv_consumption.R::apply_expression_artifact_clone_isolation()`，与 `apply_neutrophil_cnv_isolation` **同构的源头降级**：在所有分类门控之前(engine.R Step 5-3b，紧接 neutrophil isolation)就地把伪克隆成员 `z_aneu→FALSE` + `CNV_Verify_Status→"Refuted_Artifact"` + source=`Expression_Artifact_Clone`，**一次清空所有下游桶**(unresolved_tumor / immune_imprinted / CTC / mCTC)。
触发：
1. Numbat 终轮 `segs_consensus_*.tsv` 某克隆**只有 1 段非 neu CNV，且该段为 amp/bamp**(扩增方向 = 表达驱动指纹)
2. AND 该克隆 ≥ 50% 成员被 PanLeuko 判为 `Ref_*`
FN 护栏(逐细胞 escape)：`tumor_anchor_n ≥ 2`(上皮/肿瘤锚标记)。**注意：escape 绝不可用 `CNV_Z_Score`**——单段 chr19 伪信号恰恰把整群成员 CNV_Z 一起抬高，用它豁免=让 artifact 自己逃过 veto(第一版踩了这坑，59/168 误逃，已纠正为只看 tumor_anchor → 167/168 正确降级)。

**Benchmark 验证 (2026-06-10, `--from report`)**：

| 样本 | 降级 | 结果 |
|---|---|---|
| WBC-20251124-1 (N2, 原 **FAIL**) | clone2 降 167/168 | `unresolved_tumor` 12→**0**, `immune_imprinted` 1→**0** → **FAIL→WARN** (唯一残留 WARN = `numbat_tumor_cells_n=168`，即 Numbat **原始**输出，刻意不改) |
| WBC-20250616-2 (N1 IFN, 原 WARN) | clone2 降 153 | 全清 0 → **WARN→PASS** |
| CTC-20260101-1 (患者) | **不降** (多段克隆) | CTC=423 **不变** |
| WBC-20251014-1 (A549 spike) | **不降** | CTC=140 **不变** |
| RM260402-1 (HeLa spike) | **不降** | CTC=147 **不变** |

→ **零假阴回归**(三个肿瘤阳性样本 CTC 一字未动)，两个健康阴性 CNV 假阳清零。原草案担忧的"早期单段 CTC 误伤"由 `ref_frac ≥ 0.5` + `tumor_anchor` escape 双护栏拦住，且 patient/spike-in 是多段克隆天然不进候选集。

**遗留 follow-up**：(a) golden 网需 re-bless（这是有意的分类改动）；(b) `numbat_tumor_cells_n` WARN 反映 Numbat 原始过判，可在 §J 方向单独处理；(c) N1 当年为容忍 IFN artifact 放宽的 benchmark 边界(`numbat_tumor_cells_n max 260` 等)现可重新收紧。

参考: [`option_b6_panleuko_ref_confirmed_design.md`](../../archive/improvement/implemented/option_b6_panleuko_ref_confirmed_design.md) §9 Q2；同构降级见 `apply_neutrophil_cnv_isolation`。

### J. Option B.8 候选 — Sample-level Low-Quality + Whole-Genome Numbat Artifact Flag (audit-only)

**发现样本 (2026-05-19)**: `RM260506-1` (HD VIP-女, Q6I3-V3 chip)
- 19 strict CTC FP labels (14 Naked + 3 Cloaked + 2 mCTC)
- 177 Tumor-Unresolved (Immune-Imprinted) + 22 Leuko-Lineage + 5 QC-Limited
- 同一 donor 的 paired sample `RM260506-3` (Q115-V5 chip) 完全干净 (0 CTC, 0 Numbat clone)

**症状画像** (与之前已知 HD FP 模式都不同):
- Numbat 输出 **22/22 染色体全部 amp** (no del, no loh, no bdel), LLR 50-500 强信号
- theta_mle 0.05-0.10 (BAF deviation 弱但全部一致方向), phi_mle 1.4-2.2 (表达 1.4-2.2× diploid)
- 564 / 1241 cells (45%) 落入 Numbat tumor compartment
- Scrublet `Doublet_Score` 在 tumor / normal compartment 几乎相同 (0.028 vs 0.030) — **不是 doublet**
- 但 tumor compartment cells 的 `nCount_RNA` 反而**更低** (median 716 vs normal 981)

**根因 (实证)**:

| 指标 | RM260506-1 (Q6 chip) | RM260506-3 (Q115 chip, 同 donor) |
|---|---|---|
| nCount_RNA median | **1,226** | **4,748** (3.9×) |
| nCount < 1000 比例 | **42%** | 5% (8×) |
| nFeature_RNA median | 678 | 1,917 (2.8×) |

RM260506-1 是 sample-level 低质量。机制因果链:
1. 整样本 anchor pool 质量差 → R/08 `dyn_thr_epi` strict-aMAD 跌到 ~0.03-0.05
2. 任何 Identity_Epi > 0.05 (本来不显著) 都触发 `i_epi` → 进 CTC gate
3. Numbat 在低 count 数据上 HMM 把噪声当 CNV → 22 染色体全 amp ("whole-genome aneuploidy" 假阳)
4. `z_aneu` 通过 → 低质量中性粒 (nCount median 681, Identity_Neutrophil median 0.746, Identity_Epithelial median 0) 被打成 "CTC"

**为什么这是 Cluster B (WBC-20251203-1) 的加强版**:
- WBC-20251203-1 只有 strict-aMAD 阈值崩塌
- RM260506-1 strict-aMAD 阈值崩塌 + **Numbat 多染色体假阳叠加**
- Fix 2 (`min_floor=0.10`) 已实证在 cohort 上损失 -1040 真癌细胞 (HeLa/MDA/SK-BR-3 spike + 真患者 CTC), **不可走 cell-level 紧化路线**

**为什么 B.6 (Pan-Leuko Ref-Confirmed) 在这里部分有效但不够**:
- B.6 抓走了 128 个 cells (其中很多是 Ref_Monocyte / Ref_Neutrophil 已确认白细胞)
- 但 19 个 strict CTC labels 不在 B.6 触发范围（已是 CTC bucket, 不在 Immune-Imprinted bucket）

**候选 B.8 设计** (sample-level, audit-only, **不改 classification**):

触发 (sample 层级 AND 条件):
1. `nCount_RNA < 1000` 比例 ≥ 30%  (低质量 sample 指征)
2. Numbat clone 覆盖 ≥18/22 chromosomes 全 amp (无 del / loh / bdel) (whole-genome artifact 指征)
3. clone 内 cells 的 nCount median 比 sample median 低 ≥ 20% (低质量 cells 富集到 "tumor" compartment)

动作:
- audit jsonl 加 `low_quality_whole_genome_artifact_flag`
- R/08 Page 1 + R/09 integrated report 加 banner: "样本质量警示: 低质量 + Numbat 全基因组伪 amp; CTC 计数不可信"
- **classification 不动** — 让临床医生判读

**为什么不实施 (待时机)**:
1. **只 1 个样本 observed** (RM260506-1)。需要更多 case 才能校准阈值 (30% / ≥18 chr / 20% nCount 降幅)。
2. **HeLa/MDA-MB-231 spike-in 风险**: 这些真癌细胞也可能 whole-genome 异常 + 部分低 count, B.8 阈值需调到不误伤 spike-in。
3. **真早期 CTC 风险**: 极少数患者真 CTC 是 polyploid (e.g., MGK-like) + 低 count 可能误伤。

**做的条件**:
- 累积 ≥3-5 个 HD 样本展现同 pattern (whole-genome amp + 低 count + 同 donor 另一 chip 干净)
- 或: 一次性 audit 全部 spike-in 样本的 Numbat segs，确认它们 *不是* 此 pattern
- 或: 调研 doublet detector 是否能在 chip-level 检出"低 count rich" 模式 (Scrublet 本案例 0.028 vs 0.030 没用，可能需 vaeda / DoubletFinder 或别的)

**实验上必要的下一步** (do later):
1. 跨 cohort 跑 `low_quality_whole_genome_pattern_audit.R` (待开发)，看多少 sample 已经命中
2. 对比 HeLa/MDA/SK-BR-3 spike-in 的 Numbat segs，确认它们不是全 22-chr 同向 amp
3. 评估 RM260506-1 上机记录: snapshot CSV 显示 35,000 cells 上机 vs 推荐 9-10k → **过载**可能是低 count 的根因。可以加 "snapshot.上机细胞数 > 上限 2×" 自动 flag。

**关联文档**:
- 此发现是 [`hd_ctc_fp_exploration_2026_05_17.md`](../../archive/improvement/implemented/hd_ctc_fp_exploration_2026_05_17.md) §3 Cluster B 的扩展案例
- 与 Codex 整合 report 风险分层 (`report_output_simplification_plan_20260517.md`) 的 "假阳性压力" Page 3 相关 — Page 3 可显式列出此类样本

### K. BM 抑制「中性粒成熟度」判据阈值不可达 — 调查已完成 (2026-05-29)

> **调查结论 (2026-05-29)**：BM 抑制的中性粒判据 `mature-neu/PMN < 30%`（≡ immature > 70%）在外周血 scRNA 里**阈值不可达、从不触发**。但根因是**阈值设在近白血病极值**，**不是**检测 / signature / aMAD 地板问题（检测有效、左移已由 `Left_Shift_Index` 正确捕获）。下方原"近饱和/under-call"的初判已被**证伪并修正**。

**调查方法**:
1. 全队列 (93) 扫已持久化的左移家族（`Left_Shift_Index` 等，无 rds）→ 定位 positive control：**RM260414-2**（SCLC, Q115, LSI=0.4515，全队列唯一 >0.20 左移告警、中性粒仅占 11%，典型化疗 SCLC 神经粒减少 + 左移）。
2. 核对代码：BM 门的 immature **不是** `Identity_Immature_Neu > 0.05` 阈值，而是 V5 phase-2 的**比较式** `Lineage_Subtype=="Immature"` = `ax_NImm(Identity_Immature_Neu) > ax_NMat(Identity_Neutrophil_Mature)`（line 942-943），且 `mature` 还**包含** `Immature_Myeloid_Boundary`（line 1002）。比较式对 UCell 绝对尺度稳健 → **不存在地板/under-call 问题**。（早期误用 early-block `clean_im_neu`/0.05 阈值复刻得到 14.76%，与持久化 0.99% 不符而被识破。）
3. 重跑 R/09 取**正确**持久化 `Immature_Neu_Frac_Of_PMN_Pct`，覆盖 LSI 全范围 10 样本。

**结果（跨 LSI 0.0017–0.4515 全范围）**:

| 样本 | 队列 | LSI | immature/PMN | BM 触发因子 |
|---|---|---:|---:|---|
| RM260414-2 (最左移) | PT | 0.4515 | **8.55%** | — (未触发) |
| WBC-20251215-H1-1 | HD | 0.1486 | **14.58%** (全段最高) | — |
| RM260421-1 | PT | 0.1594 | 2.59% | — |
| RM260506-2 | PT | 0.1168 | 3.27% | — |
| RM260423-1 | PT | 0.1103 | 1.95% | — |
| RM260424-1 | PT | 0.0232 | 0.99% | mono<3% |
| RM260424-2 | PT(Q6) | 0.0029 | 0.24% | T<10% (Q6) |

全段 immature/PMN 最高 **14.58%**，cohort 最左移样本仅 **8.55%** —— **无一接近 70% 门槛**。所有 `BM_Suppression_Alert=TRUE` 都来自 `mono<3%` 或 (Q6) `T<10%`，**从不来自中性粒成熟度判据**。

**诊断**:
- **检测有效**：颗粒基因（MPO/ELANE/PRTN3/AZU1/DEFA4）在左移样本中性粒里真实高表达（RM260414-2 中性粒 85.9% 表达≥1、高分细胞 75% 表达≥2）。注：immature/PMN 与 LSI **并非单调** —— HD WBC-20251215-H1-1 (14.58%, LSI 0.1486) 反而高于最左移 PT RM260414-2 (8.55%, LSI 0.45)（因 LSI 把 boundary 计入分子、immature/PMN 不计）；不可声称"随 LSI 干净上升"。
- **左移已被捕获**：`Left_Shift_Index`（含 boundary 细胞，alert >0.20）正确把 RM260414-2 标为左移。所以左移信号**有报告**，走 LSI 而非 BM 中性粒门。
- **真问题 = 阈值不可达**：`immature > 70%`（再生骨髓被未成熟形态淹没）是近白血病极值，外周血 scRNA 比较式定义下达不到（boundary 被算作成熟，进一步压低 immature 计数）。该中性粒判据**实质从不触发**。

**性质**: **pre-existing** —— 门 + 比较式定义在 immune-report PR (`98cca88`) 之前已存在；该 PR 只把数值可见化（持久化 `Immature_Neu_Frac_Of_PMN_Pct`），门控逻辑 `mature_neu_frac_p3 < 0.30` 字节未变。

**代码位置** (`R/09_pan_leuko.R`):
- immature 定义 (line 942-943): `ifelse(ax_NImm > ax_NMat, "Immature", "Mature")`；boundary 计入 mature (line 1002)
- BM 门 (line ~2517): `mature_neu_frac_p3 < 0.30`；展示字段 `Immature_Neu_Frac_Of_PMN_Pct`
- 平行的 `Left_Shift_Index` (line 2256): `(immature + boundary) / mature`，alert `>0.20`

**建议 (signature/检测不动；任何代码改动 Tier 3 + 六样本 benchmark + docs §11.2)**:

⚠️ 关键临床区分：**BM 抑制 = 骨髓停摆（化疗后 cytopenia）**，**左移 = 骨髓亢进/再生（感染/紧急造血）**，二者生理相反。所以不能把左移信号塞进 BM 抑制判据。

- **(C, 低风险默认)** 保留现状 + 文档化为"仅极端（近白血病）安全触发"，graded 左移由 `Left_Shift_Index`（alert >0.20）负责。因该判据**从不触发**，保留对当前输出**零影响**；无需临床签字。
- **(A) 仅当你想让 BM_Suppression 也标 graded 左移**：把中性粒判据换成 `Left_Shift_Index > 0.20`。**代价**：(1) 会让 BM_Suppression 在左移/再生样本上触发（如 RM260414-2 FALSE→TRUE）——这是把**再生**当**抑制**，可能是范畴错误；(2) 污染复合 flag —— `emergency_granulopoiesis = left_shift AND (mdsc OR bm)` 会部分坍缩成 `left_shift AND left_shift`，`ambiguous_inflammation_bm = crs AND bm` 同理。**引入新触发行为，需 maintainer 临床签字**。
- **(B) 重校 immature/PMN 阈值到可达值**：上限仅 ~15%，且 HD WBC-20251215-H1-1 已达 14.58% → 任何可达阈值都易在 HD 假阳。同样引入新触发行为，不推荐。

默认按 (C) 收口（仅文档化、不改代码）；除非 maintainer 明确要 BM_Suppression 覆盖 graded 左移并接受其临床含义，才考虑 (A)，且须 Tier 3 + benchmark + 复合 flag 影响评估。

**文献调研 (2026-05-29, deep-research，21/25 claim 对抗验证通过)**:

外周血循环未成熟中性粒比例在文献上**全部是个位到低两位数**，70% 只有近白血病/APL/CML 急变才可能：

| 指标 (循环血) | 健康 | 左移/告警阈 | 重病典型 | 来源 |
|---|---|---|---|---|
| 自动 IG%（promyelo+myelo+metamyelo，bands/segs 算成熟，占 WBC） | <1%（0–0.63%） | 分析仪 left-shift flag 3% | sepsis 中位 6.4%（IQR 3.1–11.6%）| Linko-Parvinen *J Lab Precis Med*; PMID 24451038/33491418; PMC8680375 |
| Band%（占 WBC，形态学） | 极低 | ROC 最优 8.5% / SIRS >10% | — | Mare/Drifte *Crit Care* 2015, PMC4355545 |
| Myelocyte+metamyelocyte（占粒系，**与我们 PMN 分母同口径**） | ~0% | — | 死亡<1 周 sepsis 中位 **9%**（range 0–42%）| PMC4355545 |
| scRNA 最不成熟簇 Nh0（健康） | ~20%（14.4–30.1%）但是"成熟连续体的最不成熟端"，非真前体 | — | 重病 COVID/sepsis 仅"定性富集"，无干净 immature/PMN % | Montaldo *J Immunol* 2022 PMC9712146; Grieshaber-Bouyer *Nat Commun* 2021; Kwok *Nat Immunol* 2023; Lourda *PNAS* 2021 |

**口径不可直接互换（关键）**：(1) 我们的 signature（MPO/ELANE/PRTN3/AZU1/CAMP/DEFA4，azurophil/primary 颗粒 = pro-neutrophil 最早期）与健康血 Nh0 marker（MMP9/ITGAM/FCN1/CAMP/CYBB/CST3）**只在 CAMP 重叠** → 我们的口径比 Nh0 **更早期/更严**，会数出**更小**的比例。(2) IG%/band% 分母是总 WBC；我们是 immature/总 PMN。**最接近的临床类比是 myelo+metamyelo/粒系（同 PMN 分母），重病中位仅 9%**。(3) 颗粒基因确是分期 marker（MPO/ELANE 主在 myeloblast/promyelocyte 转录；Gullberg/Borregaard *Blood* 1995, PMID 7833481），但成熟细胞**仍含 MPO 蛋白 + 低残留 mRNA**，且 droplet scRNA 的 ambient MPO/ELANE 污染可能抬高/噪化未成熟分数（"成熟细胞强抑制颗粒基因"这条 claim 被验证否决 1-2，勿过度依赖近零）。

**对我们 cohort 的映射**：实测 immature/PMN 上限 14.58%、最左移样本（RM260414-2，化疗 SCLC）8.55% —— 与"重病 sepsis myelo+metamyelo 中位 9%"同量级，是真实但中等的左移，**完全在生物学合理区间内**；而 70% 门槛比任何非白血病文献值高约一个数量级。

**结论强化**：(C) 默认更稳——因为 (i) 70% 确证为不可达/错；(ii) 但**不能直接搬临床数字**（口径不可互换），正确做法是用**我们自己 pipeline 的 HD 基线分布**校准（flag 高于 HD 上尾 / cohort 90–95 百分位），这需要先跑 HD-only 基线（见 open question）；(iii) 更根本：所有临床类比（IG%/band%/左移）都是**感染/再生**标志，与"骨髓**抑制**"语义相反 → 即使校准到可达阈值，把它放进 `BM_Suppression_Alert` 仍是范畴问题，应作为独立的「左移/紧急造血」信号（已有 `Left_Shift_Index`/`Left_Shift_alert` 承担）。

**若要真正校准（Tier 3 前的数据准备）**：跑全部 HD 样本，取我们 signature 口径下 immature/PMN 的 HD 分布（均值/95 百分位/上限），据此设阈；并评估 ambient MPO/ELANE 污染对该分数的影响。

**HD-only 基线实测 (2026-05-29, 重跑全部 46 个 HD 样本)**:

| 分层 | n | mean | median | p90 | p95 | max |
|---|---:|---:|---:|---:|---:|---:|
| 全 HD | 46 | 10.6% | **9.05%** | 20.3% | 23.7% | **51.7%** |
| Q6 | 7 | 6.9% | 5.7% | 11.9% | 14.0% | 16.1% |
| Q115 | 30 | 10.2% | 10.7% | 17.0% | 21.7% | 23.8% |
| Unknown(达普/ficol) | 9 | 15.1% | 8.5% | 39.1% | 45.4% | **51.7%** |

- **0/46 HD 触发 BM**（max 51.7% < 70%）→ 现 70% 门"误打误撞安全"（dead 但不假阳）。
- **基线不低且很噪**：HD median 9%，部分健康人高达 36–52%（WBC-20250702-1=51.7%、WBC-20250725-2=35.9%），**比最左移患者 RM260414-2(8.55%) 还高** → 此 immature/PMN 指标**根本不能区分 HD 与左移**。

**新发现：BM 门的 immature/PMN 与 `Left_Shift_Index` 用的是不同 block 的 immature 口径，且严重不一致**：
- BM 门 `mature_neu_frac_p3`(line 2514) 取 **early phase-2 block** 的 `mature_neu_cells/pmn_cells`(line 993-1002)。
- `Left_Shift_Index`(line 2253) 取 **late phase-2 block** 的 `Assigned_Lineage/Lineage_Subtype`(line 2069)。
- 二者本应一致（§2.G「早/晚双 block 一致性」风险），实测**严重打架**：WBC-20250702-1 BM-immature/PMN=51.7% 但 LSI=0.033（算术上不可能同源）。**early block 噪声主导**（把大量低质中性粒判成 immature，疑似叠加 droplet ambient MPO/ELANE 污染，达普/Unknown 芯片最严重）；**late block(LSI) 干净**：HD 全部 LSI 0–0.05，而左移患者 RM260414-2 LSI=0.45 → **LSI 能干净分离 HD 与左移，immature/PMN 不能**。

**结论强化（数据支持）**:
- **(C) 默认确证最优**：dead 但误打误撞安全；不改代码。
- **(B) 重校阈值——明确否决**：HD 基线 median 9%、上限 52%、且噪声主导，任何可达阈值都会在 HD 大量假阳。
- **我在 immune-report PR 里展示的 `Immature_Neu_Frac_Of_PMN_Pct`（BM 证据表那行）来自噪声 early block** → HD 会显示 9–52%（看着像大左移、其实是噪声，但因 <70% 不触发、无害）。若保留该行展示，宜改用 late-block/LSI 一致的口径，或直接在证据表用 `Left_Shift_Index`。
- **左移的正确信号是 `Left_Shift_Index`（late block，alert>0.20）**，已干净分离 HD vs 左移；BM 抑制的中性粒臂若要有意义，应改挂 LSI 而非 early-block immature/PMN——但这又回到"BM 抑制 vs 左移语义相反"的范畴问题（见上）。
- 关联既有 backlog：本发现是 §2.G「早/晚双 block 一致性」的一个**实证大分歧**案例。

**芯片有效性修正（关键，2026-05-29 maintainer 指出）**：上面的"全 HD"基线**不可用**——非 Q6 芯片（Q115 / 达普大细胞分选）**分不出淋巴细胞、不能忠实代表 WBC 群体**（与 immune-report PR `98cca88` 确立的"WBC 比例参考仅 Q6 有效"同理），因此其 immature/PMN 也是分选假象（大细胞分选偏向更大的细胞，系统性抬高未成熟分数）。经验印证：Q6 median 5.7% ≪ Q115 median 10.7% ≪ Unknown(达普) max 51.7%。

**唯一有效基线 = Q6-only HD (n=7)**：mean **6.9%**, median **5.7%**, p90 11.9%, p95 **14.0%**, max **16.1%**；LSI 全部 0–0.03（干净）。样本：WBC-20250821-1/-2, WBC-20251124-1, WBC-20251203-1/-2, WBC-20251204-1/-2。(n=7 偏小，结论方向稳但精确分位需更多 Q6 HD。)

**推论（接 immune-report PR 的芯片门控逻辑）**：immature/PMN（中性粒成熟度）指标与 WBC 比例一样**只在 Q6 有效**；非 Q6 上它被大细胞分选混淆 → BM 中性粒判据 / 报告里展示的 `Immature_Neu_Frac_Of_PMN_Pct` 应像淋巴依赖指标那样**按芯片门控/标注**（非 Q6 标"芯片不适用/仅观测"）。注意我前面用作"最左移"例子的 RM260414-2(8.55%) 是 Q115，其 immature/PMN 同样被分选混淆，不应作为有效左移基准——有效的左移评估也须用 Q6 样本。

**对阈值的最终判断**：即便用 Q6-only 有效基线，70% 仍不可达（Q6 HD max 16.1%）；可达的 Q6-校准阈值需 Q6 HD 上尾（~14–16%）+ Q6 真左移患者上界共同界定，且要先解决 early/late block 分歧与 ambient 污染。当前 (C) 默认（保留 >70%、不改代码、仅文档化 + 芯片门控展示）仍是低风险最优。

**实施时的 Tier / 约束**: 改 R/09 分类或阈值 → **Tier 3** + 六样本 benchmark（§2.6）+ docs 同步（`pan_leuko_strategy_v5.md` §11.2）。

**关联**: merged commit `98cca88`（immune-report PR）；报告脚注已注明「成熟池含 PMN-MDSC / 活化中性粒，不代表功能正常」——本条是其根因（检测层）。另注：「成熟」近 100% 部分原因是该池把 PMN-MDSC / 活化中性粒也计为成熟（非未成熟信号者），与未成熟检测 under-call 叠加。

**实施进展（2026-05-30，maturation-stage PR）**：本条诊断出的两个根因均已在生产修复（分支 `pr/neutrophil-maturation-stage-20260529`，spec `docs/improvement/todo/neutrophil_maturation_stage_production_spec_20260529.md`）：

1. **展示口径修复**：`Immature_Neu_Frac_Of_PMN_Pct` 不再来自 ambient-噪声的 early-block；改用 §10.1 的 **ambient-robust 颗粒程序共表达**口径（基底 `Assigned_Lineage=="Neutrophil"`，同 LSI），并新增 promyelo/band/mature/unclassified 四项分期。隔离验证：HD/非左移 micro­well 患者 promyelo ~1%、mature ~91%；真左移 RM260414-2 promyelo 升高；droplet 标 `Neutrophil_Maturation_Evaluable=FALSE`。
2. **芯片门控方向修正**：成熟度展示/分期改用**实际中性粒数（≥200）+ 非 droplet 平台**门控,不再用 `Chip_Type==Q6`（该字段把 droplet 误标为 Q6，是本条揭示的 bug）。Q115 微孔有中性粒、被正确纳入;droplet（无论 Q6 标签）被正确排除。
3. **BM gate 行为零变化**：BM_Suppression 的 `mature_neu_frac_p3 < 0.30` 判据**未改**（结论 C 保留，dead-but-safe）；本次只改"展示的数字口径"+ 加分期，不改触发逻辑。跨分选绝对比例不横比，无偏定量待 Q6+新格元 数据。

---

## 3. v5 主体设计中的"已接受 trade-off"（不计划改）

这些是经过深思后保留的设计选择，列出以避免重复审查：

- **Plasma_cell 在 9 轴主 argmax 中又映射回 B_cell main lineage + Plasma subtype**：取舍是让 plasmablast (双高 B+Plasma) 公平竞争; CBC 五分类还是把 Plasma 计入 Lymphocytes 大类。
- **DC_APC 是 cDC1/cDC2/pDC 三子型 pmax 合并**：主分类保持克制（v4 已经是单 DC 主行），子型只在 audit 字段。
- **Neutrophil-first 优先级凌驾 argmax**：因为 FCGR3B/CXCR2/CEACAM3 在 mono/eos/baso 中接近零表达 (RM260420-2 实证)，Tier-1 阳性即足以锁定中性粒身份。
- **Tier-1 Neutrophil 仍有 ~2.9% CXCR2 leak 到 mono**：可接受（数十细胞/样本规模），未来如需可改为 Tier-1 ≥ 2 markers。
- **R/03 v5 default FALSE**：Phase 4 first attempt failed; Phase 4 alt 通过 runtime config 显式启用，避免误用。

### 3.1 R/09 阈值策略 — fixed 与 adaptive 混用是有意为之 (2026-05-16 audit)

**问题来源**: R/08 几乎全部用 aMAD 动态阈值 (`get_dynamic_threshold` = median(anchor) + n_mads × MAD)；R/09 在 `is_epi` / `is_ery` / `is_plt` / pass_safety `ip=0.1` / `dbl_thr=0.25` 等处用固定阈值。直觉上 "R/08 设计更合理" → 想把 R/09 也改成动态。

**事实核对** (2026-05-16, 6 样本 audit):

1. **R/09 早已大量动态化**: 共 ~20 处 `adaptive_upper` (与 R/08 同算法) + 9 轴主分类 quantile(0.10) 锚定 strict_ref pool + sample_hema_floor 也 MAD-based。固定阈值仅集中在"非 WBC 排除门"和"dropout 下限"两类。
2. **稀疏轴动态会塌缩**: UCell rank-based, WBC anchor 在 Epi/Art/Str/Endo 上 **anchor median=0 mad=0** (6 样本一致)。如果套 R/08-style `dyn = max(0.05, 0 + 5×0)`, 永远 = **0.05 floor**。
3. **实证后果**: RM260325-2 上 `is_epi` fixed 0.2 catches 1654 cells; dyn 0.05 catches 4902 cells (+3248), 多收的全是 ambient noise → **dyn 比 fixed 更宽松, 不是更严**。
4. **架构根因 — 两边设计不可互换**:

   | | R/08 | R/09 |
   |---|---|---|
   | 阈值后面的保护 | 二级 CNV 验证 (z_aneu + Numbat + Doublet + any_leuko 多重组合) | 一锤子归类 (argmax + exclusion) |
   | 容许"宽进"? | ✅ 后面有二审 | ❌ 没有二审兜底 |
   | 阈值策略 | dyn 5σ 宽进 + 二审筛 | fixed 严进 + 无需二审 |

5. **可考虑动态化的小子集** (anchor 有非零基线): Erythroid (med 0.025-0.116), Platelet (0.015-0.048), Doublet_Score (0.030-0.069)。但 fixed 0.3/0.3/0.25 实测跨 6 样本表现稳定，跨样本起伏的 dyn 可能引入回归。**优先级低，需 grid search 验证后再改**。

**Why**: 避免下次有人看 R/08 跟 R/09 不一致就直觉地"对齐"成全动态 → 反而把 R/09 弄坏。

**How to apply**:
- 改 R/09 阈值前先看本节
- 改 `is_epi/is_ery/is_plt/pass_safety` 任何固定阈值之前, 在 ≥6 样本上实测 `(anchor_med, anchor_mad, dyn_n5)` 三元组, 确认 dyn 不塌缩到 floor。脚本可复用 [/tmp/r09_threshold_audit.R 模式]。
- 真要全面对齐 R/08, 同时也要把 R/09 后端补上二级验证 — 那是 Phase 5+ 的重构, 不在当前 backlog。

---

## 4. Phase 4 alt 验收 — 已完成 (2026-05-16, **证伪** R/03 改造作用)

**完整记录见 [pan_leuko_v5_phase4_falsification.md](../../archive/improvement/sunset/pan_leuko_v5_phase4_falsification.md)**

核心发现：

| Run | R/03 path | NK panel | InferCNV ref | HD CTC | PT CTC |
|---|---|---|---|---:|---:|
| v4 baseline | v4 | original | **in-sample** | 309 | 287 |
| A4 clean rollback | v4 | new | pooled | **1,947** | 456 |
| B test (anti-evidence) | v5 + AE | new | pooled | **1,947** | 443 |

**关键结论**: A4 与 B 的 HD CTC **完全一致 (1,947 == 1,947)**, 证明 R/03 v5 改造对最终 CTC 计数**毫无影响**. 真正决定 HD CTC 数字的是 **pooled_wbc_ref 切换** (commit 87a4cc9, v5 工作开始之前已生效).

**生产决策**:
- R/03 v5 default flag = FALSE (生产用 v4 单基因门)
- R/09 Phase 2 anti-evidence stack 保留 (默认权重), config 可调
- R/02 panels 保留 v3 (KLRF1/FGFBP2 NK + CDKN1C/HES4 ncMono)
- 已知 caveat: R/03 NK 池 (~17k) ≠ R/09 anti-evidence NK 池 (~4k), 用途不同 (前者 InferCNV 参照, 后者临床报告); 需 SOP 说明

---

## 5. (历史) Phase 4 alt 验收门 (B 测试前的期望表)

| 指标 | v4 baseline | Phase 4 first (失败) | Phase 4 alt (期望) |
|---|---|---|---|
| HD CTC | 309 | 1,177 (+281%) | 待测 (target ~309) |
| PT CTC | 287 | 290 (+1%) | 待测 |
| NK 池 (HD+PT) | 13,784 | 6,218 (-55%) | 待测 (target ~12k+) |
| HD ncMono assignments | (baseline 数字待补) | 偏多 | 待测 (CDKN1C/HES4 拉低) |
| CD8 effector 误判 NK | n/a | 部分 | 待测 (T 的 +0.30 NK bonus 修正) |

记录方式：在 PR 描述里贴 `compare_phase4.sh` 输出 + 上表填写。

---

## 6. pooled_wbc_ref v3 + Phase 6 (2026-05-16, **已上线生产**)

### 6.1 v3 与 Phase 6 包含的改动

构建脚本 [R/10_build_pooled_wbc_ref.R](../../../R/10_build_pooled_wbc_ref.R) 加了：

1. **`lymph_only_samples` filter** — 只有列出的 Q6 chip 样本贡献 T/B/NK 池；其他样本只贡献 Mono+Neu。理由：Q115 大细胞分选 chip 不能解析淋巴细胞，混进去的"淋巴"是漏网细胞 → baseline 污染。
2. **RM260414-4 排除** — Q6 但深度仅其他 Q6 donor 一半 (~1800 vs ~3200 median)。手动从 lymph_only_samples 剔除。
3. **Ref_Plasma_Cell 拆出** — 用 `Identity_Plasma_Cell > 0.2` 把浆细胞从 Ref_B_Cell 抽出。浆细胞 Ig 蛋白基因爆炸 + MHC-II 下调，污染 B 基线。
4. **Ref_DC 拆出** — 用 `FCER1A + CD1C + FLT3 ≥ 2 of 3` 把 DC 从 Ref_Monocyte 抽出。DC 的 MHC-II / IFN response 偏倚 Mono 基线。
5. **MDSC 排除** — `M_MDSC suppressor genes ≥ 2 of {PDCD1LG2, IDO1, LGALS9, VSIR} & all HLA-DR = 0` → 从 Ref_Monocyte 排除 (不重分类)。MDSC 是免疫抑制态异常细胞，不应入 diploid baseline。
6. **Tukey 3×IQR 高极端 cap (per group)** — 每组深度 > Q3+3×IQR 的细胞排除。Immature_Neu 3.7% 高 outlier (符合 audit 预测)。

### 6.2 v3 cell pool 组成 (vs v1)

| Group | v1 (orig) | v3 | 备注 |
|---|---:|---:|---|
| Ref_Monocyte | 13,489 | 13,334 | -14 (DC + MDSC 拆) + Tukey -48 |
| Ref_Neutrophil_* (合计) | 16,772 | 18,168 | refresh 后 phase C split 调整 + Tukey 总 -199 |
| Ref_T_Cell | 5,401 | **1,200** | Q6 only + Tukey -10; donor 6 |
| Ref_NK_Cell | 8,825 | **1,014** | Q6 only + Tukey -20 |
| Ref_B_Cell | 5,277 | **703** | Q6 only - 浆细胞拆走 - Tukey |
| **Ref_Plasma_Cell** | — | **608** | 🆕 (主要来自 WBC-20250821-1/-2 — 推测疫苗反应) |
| **Ref_DC** | — | **291** | 🆕 (从 60 个 source 样本拆出) |
| **总计** | 49,764 | **35,128** | |

构建配置: [configs/run_config_pooled_wbc_ref_rebuild_v3_20260516.yaml](../../../configs/run_config_pooled_wbc_ref_rebuild_v3_20260516.yaml)

### 6.3 验收 — WBC-20250616-2 暴露 IFN driven CNV artifact

6 样本 benchmark `--from infercnv` (使用 v3 ref):

| Sample | v1 baseline | v3 result | Δ% | Pass | 备注 |
|---|---:|---:|---:|---|---|
| CTC-20260101-1 | 839 | 881 | +5.0% | ⚠️边界 | +42 CTC (可能真多检出) |
| CTC_20260103_1_xingeyuan | 47 | 52 | +10.6% | ⚠️ | +1 CTC, 小样本 |
| WBC-20250725-1 | 229 | 242 | +5.7% | ⚠️ | +13 CTC |
| WBC-20251014-1 | 180 | 188 | +4.4% | ✅ | +8 platelet-armored CTC |
| **WBC-20250616-2** | **15** | **260** | **+1633%** | ❌ 重大 | **+210 IFN-driven artifact** |
| WBC-20251124-1 | 392 | 392 | 0% | ✅ | Q6 chip, 完全一致 |

### 6.4 WBC-20250616-2 = IFN-active outlier

**症状**: 260 verified rare cells (baseline 15)，**210 个 "Tumor-like Unresolved (CNV+, Immune-Imprinted)"**。

**实证调查 (scripts/qc/investigate_wbc616.R)**:

1. **不是单克隆扩张** — Numbat clone 2 + 3 (210 cells) 散布在 4 个主 leiden 簇 (cluster 9/4/6/7, 6-23% per cluster)。真克隆应在单簇内 ~100% 命中。
2. **Numbat 两次迭代不稳定** — chr8/chr17 仅 iter 1，chr16 仅 iter 2 出现；只有 chr19a bamp 稳定，但跨 iter LLR 13→77 不收敛。
3. **chr19a bamp seg 197K-58.5M ≈ 整条 chr19** (chr19 长 58.6 Mb)。真生物极少出现整条 chr 双等位扩增。
4. **细胞表达 IFN response** — ISG15 35.7%, STAT1 26.7%, MX1 21.9%, OAS1 25.2%, IFI6 32.4% positive。
5. **整个样本 Type_I_IFN_Response = 41.52%** (HD 正常 < 5%)，CBC_Monocytes 67.43% (高)，DC = 30% of Mono pool (异常)。
6. **Lineage 是 monocyte** — 77% PanLeuko=Ref_Monocyte。Identity_Epithelial = 0 (不是上皮)。
7. **Numbat BAF 区分不了 bamp 真伪** — bamp 真假都 MAF≈0.5；BAF audit 无法救援。

**生物学诊断**: 该 "HD" 捐者采血时**有亚临床感染 / 疫苗反应 / 急性炎症** — IFN response 把单核活化 → 大量 ISG 簇基因表达升高 → InferCNV/Numbat 模型把"集体高表达"读成 chr19 bamp。**v3 干净 baseline 暴露了 v1 noisier baseline 隐藏的真生物信号 (IFN active)，但下游 CNV 模型把它误读为肿瘤。**

### 6.5 跨 3 个 report 的协调 (Option B 已实施)

| Report | 修复后 |
|---|---|
| Immune State Summary | A3: Hyper_IFN_Alert 阈值 50%→25%; 新增字段 `Inflammatory_IFN_Monocytes_Excluded_From_CTC` |
| Pan_Leuko_Metrics | 新增行 `Inflammatory Monocyte / IFN+ (excluded from rare cell)` |
| Clinical Report | 新增 Final_Subtype `Inflammatory Monocyte / IFN+ (Non-CTC)` — 不计入 CTC/unresolved_tumor |

### 6.6 Option B.3 设计 (已上线)

**演进**: B.1 (scattered + non-epi) → B.2 (scattered + non-epi + non-stromal + 强免疫信号) → **B.3 (narrow IFN-mechanism specific)**。

理由：B.1/B.2 用 `scattered + non-epithelial` 启发式，但 EMT-CTC / LP-CTC / CTC-Cloaked / mCTC 也是 Identity_Epi 低，**风险过高**。改 B.3 — 只针对 "IFN response 导致 Numbat 表达驱动假 CNV" 这个**单一机制**veto。

**IFN → Numbat 假阳机制**：
- Type-I IFN 激活 100+ ISG (interferon-stimulated genes)
- ISG 在某些染色体上有 cluster (chr19q13 IFI16/IFI30, chr1q21 S100A, chr12q24 OAS cluster)
- Numbat 表达路径把整片 ISG 升高读成 amp/bamp
- BAF 路径无法救援：bamp 真假 MAF 都 ≈ 0.5

**B.3 四条件 (R/08 `compute_ifn_artifact_mask`)**:

| 条件 | 含义 | 保护谁 |
|---|---|---|
| (1) cell ∈ `base_mask` | 已被判 Immune-Imprinted CNV+ | 只 touch gray-zone bucket; 不动 R/08 显式 lineage 门已捕获的 CTC/CAML/CHC/mCTC/LP-CTC 等 |
| (2) cell IFN UCell > `max(0.05, median + 1.5 × MAD)` | cell 个体确有 IFN response | 保护真 CTC（epi-derived 细胞不表达 ISG）|
| (3) cell 所在 Numbat clone consensus segs **全是 amp/bamp** (无 LOH/del) | 与 IFN 表达驱动指纹一致 | 保护真 CHIP / 真 leukemia (它们通常 mixed amp+LOH+del) |
| (4) cell looks monocytic: `Identity_Myeloid > 0.20 AND > Identity_Neutrophil` | 与 label 一致 | 不误标中性粒为 "Monocyte" |

**Cell-level 不"连坐"**: 每个细胞独立证据。同一克隆内只有真正 IFN-active 的细胞被 veto，剩余 cells 仍以 Immune-Imprinted CNV+ 留存（供人工复审）。

**已废止思路**:
- Numbat BAF audit 区分 bamp 真伪 — bamp 真假 MAF 都 ≈ 0.5
- 复合票数累加 (B.1) — scattered + non-epi 启发式风险过高
- 全克隆 veto (B.2) — Identity_Epi < 0.10 不能保护 EMT/LP/mCTC

**B.3 命名升级**: "IFN-Imprinted Artifact (Non-CTC)" → **"Inflammatory Monocyte / IFN+ (Non-CTC)"**。理由：医生需要这个临床信息 (recent vaccination / viral infection / autoimmunity)，单"Artifact"低估了价值。

### 6.7 WBC-20250616-2 实证（确认是 Q6-style HD 单核炎症态）

210 个 Immune-Imprinted 细胞的 lineage 来源：
- 77% PanLeuko_Class = Ref_Monocyte (161/210)
- CD14 / LYZ / CD68 阳性比例 83% / 93% / 66% (单核-巨噬)
- FCGR3B / CXCR2 阳性比例 0.5% / 2.4% (中性粒特异 marker, 几乎全阴)
- Identity_Myeloid med 0.55, Identity_Neutrophil med 0.36 (S100A8/A9 双线高表达造成 Neut 分偏高)

**确认是炎症性单核**（M-MDSC-like），不是中性粒。所以 label "Monocyte" 准确。

### 6.8 Option C 调研 — sample-level Hyper_Inflammation flag (替代 cell-level alarmin veto)

**初衷**：剩 176 cells (post-B.3) 是否能用 alarmin / DAMP / 别的炎症通路 narrow veto？

**调研三轮否定**：

1. **Alarmin panel 扫描** (S100A8/9/12, HMGB1, CALR, HSP family, 多个 panel 组合): 最佳 panel (Mixed_DAMP) 在 remaining 176 上的 pct > 阈值 仅 8.5%, 实际 4 条件 veto 只多抓 11/176 (6%)。
2. **多机制扫描** (Hypoxia / Glycolysis / mTOR / Cell_Cycle / Oxidative_Stress / Anti_Apoptosis / TNF_NFkB / Lipid_Metabolism / MDSC_Suppressive / M2_Tumor_Educated / Wound_Healing): 没有任何 panel 产生 cell-level >15% capture。
3. **Pooled ref 阈值替代 sample-MAD**: 假设 sample MAD 被 IFN cells 污染拉高，用 pooled_wbc_ref_v3 (35k 健康 WBCs) 替代。实测 pool MAD = 0.285 vs sample MAD = 0.178 — **pool MAD 反而宽** (跨 donor 拉宽), 阈值 0.306 vs 0.199, 多抓 = **0 cells**。

**结论**: 剩 176 cells 没有 cell-level 单一机制 signal。它们是 Numbat 在 chr19/chr16/chr9q34 整体表达偏移上 sweep up 的 monocytes 集合, 个体证据分散在多个通路上, narrow cell-level veto 抓不住。

**Option C 实施 (sample-level flag, 不动 cell-level)**:

- **触发**: `inflammatory_ifn_monocyte_total >= 10` (即 B.3 抓住 ≥10 IFN-active cells)
- **R/08**: audit jsonl 新增 `hyper_inflammation_sample_flag`
- **R/09**: Immune_State_Summary 新增列 `Hyper_Inflammation_Sample_Flag` + log warning when flag fires
- **临床解读**: flagged samples 的 unresolved_immune_imprinted_total **可能受 IFN-driven Numbat artifact 污染**, 建议相关临床信息 (近期接种 / 病毒感染 / 自身免疫)

**为什么 sample-level 比 cell-level 更合适这种情况**:
- 剩 176 cells **个体证据散布**, 任何 cell-level 阿阈值都漏抓大多数
- 但**整个样本**的状态明显异常 (B.3 抓到 ≥10 IFN-active = 明确的炎症倾向)
- Sample-level flag 提供**完整的解释**给临床, 不需逐细胞重新分类

### 6.9 Option B.5 设计 — Inflammasome / TLR / Innate-driven chr19 单核 artifact veto (已上线)

WBC-20251124-1 是第二个 HD outlier，与 WBC-20250616-2（IFN-driven, B.3 抓 34）机制不同：

- WBC-20251124-1 leiden 7 monocyte cluster：**IFI30 (chr19p13.11) 91.3% pos** (vs 其他 cluster 8.2%)
- 主导 DE 基因：**NLRP3 / TLR4 / TREM1 / AQP9 / CSF3R**（典型 inflammasome + TLR signature）
- **不是 Type-I IFN 通路**：ISG15/IFIT/MX1 与背景持平
- Numbat clone 2 调出 chr19 bamp (704 genes, LLR 18.6) 被 IFI30+CEACAM 簇高表达驱动

**B.5 四 condition narrow veto**:
1. ∈ is_unresolved_immune_imprinted (B.3 之后剩余)
2. Inflammasome UCell > sample-MAD threshold (panel: NLRP3/TLR4/TREM1/AQP9/CSF3R/FPR1/S100A8/A9/A12/CXCL8/IER3)
3. Numbat clone 包含 chr19 amp/bamp 段
4. 单核谱系 (Identity_Myeloid > 0.20 AND > Identity_Neutrophil)

**Label**: `"Inflammatory Monocyte / Innate+ (Non-CTC)"` (中文 "炎症性单核 / Innate+ (非CTC)", 调色板 `#00A86B` 绿)
**Hyper_Inflammation_Sample_Flag**: B.5 计数与 B.3 合并触发 (≥10)

**实测捕获**:
- WBC-20251124-1: 19 cells (chr19_amp_clones=[2], inflam_thr=0.050)
- WBC-20250616-2 (IFN 主导): 3 cells (B.3 已经包揽 34, B.5 边角)

→ B.5 精准抓住 inflammasome 驱动的 chr19 单核 cluster 中心，但 narrow rule 不抓被 Numbat 误并的周边淋巴细胞（推动了 B.6 设计）。

### 6.10 Option B.6 设计 — Pan-Leuko Reference-Confirmed Numbat Artifact veto (已实装, 待提交)

WBC-20251124-1 上 B.5 仅抓 19/199（残留 90 Immune-Imprinted CNV+），机制诊断：

- 90 cells 中 84 完全无炎症 signature (既不 IFN 也不 Inflammasome)
- 84 cells 中 **58 是 PanLeuko_Class=Ref_T_Cell + 13 Ref_NK_Cell**（canonical T/NK markers 弱但 ML 分类器确认是淋巴细胞）
- Numbat clone 2 把这些异质细胞与 chr19 单核一起合并到同一 tumor compartment

**B.6 两 condition veto**:
1. ∈ is_unresolved_immune_imprinted (B.3 + B.5 之后)
2. `PanLeuko_Class ∈ {Ref_T_Cell, Ref_NK_Cell, Ref_B_Cell, Ref_Monocyte, Ref_Neutrophil}` (R/03 v5 ip=0.10 winner-takes-all)

**Label**: `"Reference-Confirmed Leukocyte (Numbat Artifact)"` (中文 "参考确认白细胞 / Numbat伪信号", 短码 `Ref-Leuko`, 调色板 `#708090` slate grey — 中性、非警报色)
**Hyper_Inflammation_Sample_Flag**: B.6 **不计入** flag (无炎症 signature)
**安全**: B.6 仅作用于 is_unresolved_immune_imprinted，所有 CTC 变体已被 already_classified 上游隔离 (line 1480 + 1606)，零 FP

**实测捕获 (2026-05-16 benchmark)**:
- WBC-20251124-1: base=90 → caught=79 (87.8%) → residual=11 Observation
- WBC-20250616-2: base=173 → caught=155 (89.6%) → residual=18 Observation
- 完整设计 / 决策 / 改动清单见 [`option_b6_panleuko_ref_confirmed_design.md`](../../archive/improvement/implemented/option_b6_panleuko_ref_confirmed_design.md)

**Open Q (待用户决策)**:
- Q1: 标签独立 (当前实装) vs 合并 "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)"? → A 已选 (独立)
- Q2: 是否再加 B.7 — Numbat 单 CNV-segment clone × PanLeuko 多数白细胞 = clone-level expression artifact veto? → 留 backlog (§I)

**Refinement (2026-05-17, 68-sample cohort validation 后)**:

B.6 加入第 3 个 condition: **NOT (Numbat clone is multi-segment AND CNV_Z_Score ≥ 4.0)**。即双证据 cells (Numbat 克隆有 ≥2 非中性 CNV 染色体 *并且* cell-level InferCNV CNV_Z ≥ 4.0) 豁免为 LP-CTC 候选, 保留 `Tumor-like Unresolved (CNV+, Immune-Imprinted)` for 临床审查。单条件不够 (只 multi-seg 或只 CNV_Z 高) 仍 B.6 抓走。

**触发原因**: 68 样本 cohort 跑发现 128 个 Ref-Leuko 跨 12 样本同时有 Numbat multi-seg + InferCNV `CNV_Z>=4.0` + `Verified_Tumor` 双证据 — 典型 LP-CTC 画像。LP-CTC 门控要求 ≥2 CTC anchor 才认 clone, 弱 anchor clone 的 LP-CTC 候选都漏到 B.6 这里。窄修复在 B.6 加双证据豁免, 不动 LP-CTC anchor 门槛 (避免 HD 假 LP-CTC 风险)。详见 `option_b6_panleuko_ref_confirmed_design.md` §15。

