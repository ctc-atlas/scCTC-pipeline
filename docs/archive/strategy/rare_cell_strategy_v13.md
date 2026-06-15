# DLD V13: 稀有细胞分层识别策略 (Rare Cell Identification Strategy)

> **本文地位**: V13.0 是 **V12.8 终态逻辑的干净整合**, 删除 patch-on-patch 叙事, 作为 DLD-chip scRNA 稀有细胞分类当前运行规范。
>
> - 新读者只读本文 + `docs/pan_leukocyte_strategy_v4.md` + `docs/benchmark_panel.md` 即可掌握完整管线。
> - V12.0 → V12.8 演进历史与每个补丁的 FN/FP 触发证据参见 `docs/rare_cell_strategy_v12.md §6 V12 Chronology`。
> - V13.0 起任何判据变更必须: (a) 追加 commit + bench 验证, (b) 同步更新本文, (c) 按 SKILL Rule 21 保持 docs-code 同步。
> - 对 AI agent 而言，本文是 rare-cell 的 **long-form strategy contract**；默认入口仍是 `.agents/skills/dld-scrna-analysis/SKILL.md`，需要 rare-cell 细节时再继续读取 `.agents/skills/dld-rare-cell-calling/SKILL.md` 与本文，而不是在普通任务里无条件全量加载整篇长文。
>
> **运行时契约** (自 `2026-04-16` 起):
>
> - 配置由 `python/config_utils.py` 与 `scripts/init_pipeline.R` 统一规范化; `out_dir` 若指向 Git 工作区内部会自动重定向到仓库外部 sibling 目录。
> - `samples:` 缺失时运行时从 `configs/sample_manifest.csv` / `configs/sample_manifest_raw.csv` 自动发现样本。
> - 每个样本运行在 `<out_dir>/_strategy_audit/<sample_id>/strategy_change_audit.{jsonl,md}` 落审计。
> - 本文与 `docs/pan_leukocyte_strategy_v4.md` 作为运行时契约一部分, 路径写入 audit。

---

## 0. Phase 0 — 脱污染与非线性 QC (Decontamination & QC)

执行载体: `python/01_qc_ambient.py`, `python/02_doublet_rescue.py`, `python/03_normalization.py`; 谱系打分由 `R/02_lineage_scoring.R` 的 UCell 通路完成。

### 0.1 游离 RNA 脱污染 (Ambient RNA Clearance)

**主路径 CellBender**: 所有细胞矩阵**强制**通过 CellBender 学习背景分布 (`skip_cellbender: false`)。贝叶斯深度生成模型从微滴中剥离游离 RNA 信号。

- 入口: `python/01_qc_ambient.py::run_cellbender_or_fallback`
- 三级降级: GPU (`--cuda --epochs=<epochs_gpu>`) → CPU (`--epochs=<epochs_cpu>`) → raw 回退 + WARN
- 缓存: `{sample_dir}/cellbender/{sid}_out_filtered.h5` 持久化, 重跑自动复用

**降级策略**: CellBender GPU/CPU 均失败时以 WARN 日志降级加载原始矩阵, 下游 `val_epi / val_art / val_ery` 背景噪声可能偏高, 临床解读需注意标记。

**DecontX**: 早期 V10/V11 文档描述的 DecontX 双路径**当前未实现**, CellBender 为单主路径 + raw 回退。DecontX (R 侧 `celda::decontX`) 作为 future-work 候选。

### 0.2 标准 QC (MT / nFeature / 非线性挽救)

`python/01_qc_ambient.py` 不把 `500 genes / 10% MT / 0.5 rescue score` 视为刚性阈值, 而是作为 ceiling/floor, 在本批次 `median ± n×MAD` 分布上生成动态 QC 地板、MT 天花板与 rescue score。

**非线性挽救协议 (Rescue Protocol)**:

1. **凋亡态 CTC 豁免**: MT 高于本批次动态天花板、但不超过 `rescue_max_mt`, 且配置的 epithelial rescue marker 原始比例分数高于本批次动态 `epi_rescue_score` → 保留为高 MT 上皮可疑细胞。
2. **低转录粒细胞豁免**: 基因数低于本批次动态 `min_nfeature`, 但高于动态 `rescue_min_nfeature_eff`, 且配置的 neutrophil rescue marker 原始比例分数高于本批次动态 `neu_rescue_score` → 保留为低转录粒细胞。

`thresholds.rescue_score` / 历史 `0.5 rescue score` 只作为动态 rescue floor 的配置来源之一; 当前运行时以 `python/01_qc_ambient.py::_run_standard_qc_with_rescue` 里的 `_robust_upper` / `_robust_lower` 结果为准。

### 0.3 延迟双胞判定与融合体挽救

`python/02_doublet_rescue.py` 计算 `Doublet_Score` 但**绝不删除**。真 CAML (巨噬吞噬上皮) 物理本质是双胞, 硬剔会失去关键诊断信息。全量放行到终端模块, 由 §3.3 `is_caml` / §3.4 `is_pla` / §3.5 `is_chc` 正交界碑进行下游分辨。

---

## 1. 核心前置判定基础变量

### 1.1 谱系 UCell 相对排名 + aMAD 动态天花板 (身份轴)

**aMAD 动态引擎** (`R/08_clinical_report.R::get_dynamic_threshold`):

```r
dyn_thr_x <- median(anchor[x]) + n_mads × MAD(anchor[x])
anchor_mask <- z_dip & !is_dbl & has_hema_imprint &
    (val_epi < thresholds.identity_positive) &
    (val_str < thresholds.identity_positive) &
    (val_end < thresholds.identity_positive) &
    (val_art < thresholds.identity_positive) &
    (val_plt < thresholds.identity_positive) &
    (val_ery < thresholds.identity_positive) &
    !(val_plasma > pmax(val_mye, val_lym, val_neu))
```

所有 `i_xxx <- val_xxx > dyn_thr_xxx` 布尔标记均基于本批次 anchor 自适应; 废除所有 V11 绝对硬编码 (如 `> 0.1`)。`thresholds.identity_positive` 只用于构造低背景 WBC anchor 和 R/03 参考池清洁门槛, 不直接作为终末稀有细胞阳性阈值。任一判据不允许做"Include - Exclude"减法算分 (弱表达稀有细胞易被一点底噪拉成负分)。

**基因集** (权威定义在 `configs/run_config.yaml::identity_axes`):

| 轴 | 基因 (典型示例, 完整清单见 config) |
|---|---|
| `val_epi` | EPCAM, KRT8, KRT18, KRT19, KRT7, TACSTD2, SFN, CLDN4, CLDN7, MUC1, CDH1, LCN2, KRT17, KRT5, DSP, PKP1, CD24, GABRP, AGR2 |
| `val_mye` | FTH1, FTL, CD74, B2M, S100A4, S100A6, CD14, CD68, ITGAM, CD163, LYZ, CST3, TYROBP, C1QA, C1QB, FCGR3A, FCGR1A, CSF1R, MSR1, MRC1, MARCO, S100A8, S100A9, SPI1 |
| `val_str` (Stromal_CAF) | AXL, CAV1, TGM2, FN1, SPARC, COL1A1, COL3A1, PDGFRB, MMP2, POSTN, LUM, FAP, DCN, ACTA2 |
| `val_caf` (CAF_Core) | COL1A1, COL3A1, FAP, PDGFRB, ACTA2, POSTN |
| `val_lym` | CD3D, CD3E, TRBC1, IL7R, LTB, CD79A, MS4A1, CD74, NKG7, GNLY, CD19, CD2, GZMB, PRF1, KLRD1, TRAC, CD8A, CD4 |
| `val_neu` | FCGR3B, CXCR2, CSF3R, S100A8, S100A9, MNDA, G0S2, IFITM2 |
| `val_end` | VWF, CDH5, KDR, TEK, NOS3, CLDN5, ESAM, PLVAP, ROBO4, SCHIP1, EMCN, CLEC14A, FLT1, PGF |
| `val_plt` | PPBP, PF4, GNG11, ITGA2B, TUBB1, SDPR, GP9, SPARC, CLU, NRGN, TREML1, SELP, GP1BA, PLEK, ITGB3, MPL |
| `val_ery` | HBA1, HBB, SLC25A37, ALAS2, GYPA, GATA1, PLEK, ITGA2B, GATA2, ZFPM1, SLC4A1, EPB42, KLF1, ANK1, SNCA |
| `val_art` (Artifact) | KRT1, KRT10, KRT14, KRT5, SBSN, KRT16, IVL, SPRR1B, LOR, FLG, LCE1C, DSG1, DSC1, KRT6A, KRT15, KRT13 |
| `val_plasma` | **MZB1, JCHAIN, IGHG1, IGHA1, IGKC** (5 抗体流水线独占, V13 基线; SDC1 + XBP1 已于 V12.8 永久剔除, 见 §3.8.2) |
| `has_hema_imprint` (Hema_Imprint) | PTPRC, CD34, CD14, ITGAM, CXCR4 — UCell > 0 即触发 (winner-takes-all) |
| `has_caf_imprint` (CAF_Imprint) | DCN, LUM, POSTN, PDGFRA, PDGFRB, THY1 — anchor-aMAD 动态天花板 (见 §3.2) |

### 1.2 物理计数锁 / 转录配额

**`burden_endo_gold > dyn_thr_endo_gold`** (§3.1 内皮主门):

- `burden_endo_gold = sum_log_norm(CDH5, VWF, CLDN5, ROBO4, PLVAP)` (5 基因)
- `dyn_thr_endo_gold = median(anchor_WBC_burden) + n_mads × MAD(...)`, 默认 `n_mads=5`, `min_floor=0.1`
- CD31 (`PECAM1`) / CD105 (`ENG`) 单基因不再单独构成内皮证据; 仍可作 `val_end` UCell 秩序贡献者。

**双轨制基质配额 (Stroma Budget)**:

- 轨道 A `percent.structural`: 实体瘤 / 成纤维特有胶原 (`^COL[1-9]|^DCN$|^LUM$|^POSTN$|^FAP$`)
- 轨道 B `percent.plastic`: 应激可高表达的柔性骨架 (`^VIM$|^FN1$|^ACTA2$`)
- `has_true_stromal_budget = (percent.stroma > dyn_thr_stroma_burden) & (percent.structural > 0)`; `dyn_thr_stroma_burden` 默认 `n_mads=5, min_floor=0.5` (min_floor 继承硬编码语义作 anchor 退化保底)。

**`dominates_immune`**: `val_caf > pmax(val_mye, val_lym, val_neu, val_plt)` — 纯相对势能对抗, 无硬阈。

**`dominates_plasma`**: `val_plasma > pmax(val_epi, val_caf, val_end)` — 同样相对对抗。

**`dominates_leuko_burden`** (内皮通道专用正交 CD45 物理剥离锁, 非对称消费):

- `burden_strict_leuko = sum_log_norm(PTPRC, CD14, ITGAM)` (3 基因, 与 `burden_endo_gold` 同尺度)
- `dominates_leuko_burden = burden_endo_gold > burden_strict_leuko`
- 基因选择: **刻意不含 CD34 / CXCR4** (EPC / 新生内皮 / 炎症内皮共享)
- 仅在 §3.1 `endo_by_burden_only` 一路消费 (非对称); UCell-only 和 both 两路绕过, 避免 ambient CD45 残留误伤真 CEC

### 1.3 `val_ → i_` 布尔桥

```r
i_xxx <- val_xxx > dyn_thr_xxx  # TRUE = 该谱系越过患者专属动态阈值
```

### 1.4 复合布尔掩码

```r
fatal_trash   <- i_art | i_ery                                # 致命伪影 (皮肤污染 + 红细胞碎片)
any_blood     <- i_mye | i_lym | i_neu | i_plasma | i_plt    # 泛血液底色 (含血小板, 审计留存)
any_leuko     <- i_mye | i_lym | i_neu | i_plasma            # 纯白细胞底色 (strict-aMAD 层)
any_tumor     <- i_epi | i_str                                # 上皮 + 基质
any_hema_moat <- any_leuko | has_hema_imprint                # 双层免疫神盾 (V13 核心)
```

**消费方角色表**:

| 掩码 | 消费方 | 设计语义 |
|---|---|---|
| `fatal_trash` | 所有肿瘤/稀有通道 | 测序级清除线, 任一通道不可救回 |
| `any_blood` | 仅 audit (历史遗留; CEC/TEC 自 V12.3 起不再消费 `i_plt`) | 审计纵向追踪 |
| `any_leuko` | `is_ctc_base` (有 `i_epi` strict-aMAD 锚); CEC/TEC `is_not_leuko_noise` (有 `z_dip/z_aneu` 基础); `chimera_epi_hema_single_core` (反向作正向嵌合证据) | 保留 strict-aMAD 天花板; 升级会 FN 真 CTC 与真 CEC |
| `any_hema_moat` | `is_ctm` / `is_mctc` / `is_unresolved_tumor` (3 个无独立第二锚的恶性通道) | 双层: 上线 anti ambient fog, 下线 anti Numbat 粒/淋 z_aneu 幻觉 |
| `any_tumor` | CEC (`!any_tumor` 与 TEC 正面分离) | 良性内皮必须非肿瘤衍生 |
| `dominates_leuko_burden` | §3.1 `endo_by_burden_only` (仅 burden-only 一路) | 正交 CD45 物理剥离锁, 非对称消费 |

---

## 2. 基因组大型染色体拷贝数推断 (CNV Evaluation)

"降采样获取基线 → 广谱 GMM 筛选 → 极少量靶标克隆验真" 三级漏斗。

### 2.1 参照系严格定义与分层选取 (`R/03_fetch_references.R`)

**清洁门槛** (可配置, 非硬编码): 细胞必须同时满足

- `Identity_Artifact / Epithelial / Stromal_CAF / Endothelial < thresholds.identity_positive` (默认 0.1)
- `Doublet_Score < thresholds.doublet_score` (默认 0.25)

**5 大参照类群 + marker 硬筛 + 优先级**:

| 群 | UCell 身份轴 | marker 门 |
|---|---|---|
| Ref_T_Cell | Identity_Lymphoid > ip | CD3D > 0 |
| Ref_B_Cell | Identity_Lymphoid > ip | CD79A > 0 |
| Ref_NK_Cell | Identity_Lymphoid > ip | CD3D == 0 & NKG7 > 0 |
| Ref_Monocyte | Identity_Myeloid > ip | CD14 > 0 |
| Ref_Neutrophil | Identity_Neutrophil > ip | FCGR3B > 0 |

代码按 Neutrophil → Monocyte → B → NK → T 顺序 `ref_label[is_*] <- "..."`, 因此最终标签**生效优先级 T > NK > B > Monocyte > Neutrophil**。

**分层采样**: 每群按 `nFeature_RNA` 分 10 分位, 均匀随机抽取 `max_cells_per_type` (默认 300) 细胞组建标尺。5 类上限 1500 细胞。

### 2.2 InferCNV → GMM → Numbat 级联 (`R/05_run_infercnv.R` + `R/06_infercnv_scoring.R`)

- **InferCNV 免疫基因屏蔽**: `^IGH|^IGK|^IGL|^JCHAIN|^TR[ABDG][VJC]|^HLA-|^S100A` 进 InferCNV 前 counts 归零 (消除 BCR/TCR 重排 / MHC 应激造成的伪局部畸变)。
- **GMM 自适应切线 + 白细胞 95 分位保底**: GMM 算出 `adaptive_z` 后, 必须不低于纯白细胞 Z 排名 95 分位; 否则强行抬到 95 分位 (防止异常样本 GMM 切线过分切入正常白细胞群)。
- **Numbat 验真** (等位频率正交验证): 仅对 `CNV_Z_Score > adaptive_z` 的嫌疑细胞 + 500 个分层抽样的"暗桩混悬液"(均匀分层抽样, 总量 `ref_pool_size` 默认 500) 运行 `numbat::run_numbat()`。Numbat 联合等位频率 (BAF) 与表达量共同推断 CNV, 与 InferCNV 的纯表达路径形成正交证据。前置条件: pileup (`python/01_pileup.py`) + Eagle2 单倍体分型须在 R/06 前完成; 结果列: `CNV_Verify_Status` / `Numbat_Clone` / `Numbat_p_cnv`。
- **最终状态** (`CNV_Verify_Status` 列):
  - `Verified_Tumor` → **`z_aneu = TRUE`**: Numbat p_cnv 超过 `thresholds.numbat.p_cnv_threshold`, 或以下任一强制覆盖规则触发 (独立于 Numbat, 兜底拓扑假阴性):
    - `CNV_Z_Score >= supreme_override_z_extreme` (默认 11.0) — Z 极端, 无条件判恶性
    - `i_epi & CNV_Z_Score >= supreme_override_z_epi` (默认 6.0) — 上皮 UCell 已过 aMAD 动态阈值 (`i_epi = TRUE`) **且** CNV Z-score 高于 6.0; 注意 `supreme_override_z_epi` 是 CNV Z-score 门槛, 不是 UCell 分直接比较
    - `Class == "Spike_In"` — Spike-in 细胞系强制标记
    覆盖后写入 `CNV_Verify_Override = TRUE` 及原因列; 新增列 `Numbat_Clone` / `Numbat_p_cnv`
  - `Refuted_Artifact` → **`z_dip = TRUE`**: Numbat 主动否决
  - `Not_Evaluated` → **`z_dip = TRUE`** (与 `Refuted_Artifact` 在门控层面等价; 见下方重要说明)
  - 健康对照中的 `Verified_Tumor` 不得静默消失, 至少保留为 "CNV+ 未定类肿瘤样细胞" (§3.8)

  > **`Not_Evaluated` 的两种场景与统一处理**
  >
  > `Not_Evaluated` 在代码中有两种产生路径, 但门控逻辑对二者一视同仁 (`z_dip = !z_aneu`):
  >
  > 1. **正常运行路径** (pileup 存在): R/06 仅对 `CNV_Z_Score > adaptive_z` 的嫌疑细胞触发 Numbat。低于截断线的细胞从未被怀疑, 保持 `Not_Evaluated`。这类细胞是 InferCNV 本就未发现异常的背景群体 (WBC、二倍体基质细胞等), 归入 `z_dip` 完全正确。
  > 2. **降级回退路径** (无 BAM/pileup): Numbat 从未运行, 全体细胞保持 `Not_Evaluated`。R/08 的 else 分支将 `z_aneu` 初始化为全 FALSE, 同样归入 `z_dip`。
  >
  > **`Not_Evaluated` 不是独立于 `z_dip` 的第三门控状态。** 若需区分"有证据的二倍体"(Refuted_Artifact) 与"未验证的背景"(Not_Evaluated), 请查阅 audit 字段 `cec_cnv_grayzone` (追踪 CEC 中 Z ∈ (0.5, adaptive_z) 的灰区子集) 或直接查询 `meta$CNV_Verify_Status`。代码修改路线 (让 `z_dip` 排除 `Not_Evaluated`) 将错误地把所有背景白细胞逐出 CEC/CAF/CAML/MDSC 通道, 属于 L3 长期改进而非当前修复范畴。

---

## 3. 细胞终末分类通道 (Classification Gates)

### 3.0 前置防线

血小板是正常血液成分, 不是技术伪影。V12 起血小板从 `fatal_trash` 降级到 `i_plt`, 允许真 CTC / CEC 合法携带血小板铠甲 (TGF-β EMT 推手 + 剪切力保护, 免疫逃逸生理机制)。

**正交界碑基础结构** (V13 融合通道共用):

```r
mads_chimera     <- thresholds.amad.chimera_n_mads      # 默认 2, epi 侧
mads_plt_chimera <- thresholds.amad.plt_chimera_n_mads  # 默认回退到 mads_chimera; 生产配置为 3
dyn_thr_epi_chimera <- get_dynamic_threshold(val_epi, anchor_mask, n_mads = mads_chimera)
dyn_thr_plt_chimera <- get_dynamic_threshold(val_plt, anchor_mask, n_mads = mads_plt_chimera)
i_epi_chimera <- val_epi > dyn_thr_epi_chimera
i_plt_chimera <- val_plt > dyn_thr_plt_chimera

# 上皮-造血嵌合核心 (CAML/CHC/TIC 双胞分支共用)
chimera_epi_hema_core <- is_dbl & i_epi_chimera & has_hema_imprint

# 方向分辨 winner-takes-all (不依赖 aMAD 天花板, 免疫侧反向稀释陷阱的防御)
is_chimera_epi_mye <- chimera_epi_hema_core & (val_mye >= val_neu) & (val_mye >= val_lym)
is_chimera_epi_neu <- chimera_epi_hema_core & (val_neu >  val_mye) & (val_neu >= val_lym)
is_chimera_epi_lym <- chimera_epi_hema_core & (val_lym >  val_mye) & (val_lym >  val_neu)

# 血小板-白细胞嵌合 (PLA 专用): rank 入口 + 多基因 burden 物理锁
burden_plt_core <- sum_log_norm(PPBP, PF4, ITGA2B, GP9, SELP, GP1BA)
dyn_thr_plt_burden <- get_dynamic_threshold(
    burden_plt_core, anchor_mask,
    n_mads = thresholds.pla_burden.n_mads, min_floor = 0
)
is_chimera_pla_leuko_pre_burden <- is_dbl & i_plt_chimera & has_hema_imprint
is_chimera_pla_leuko <- is_chimera_pla_leuko_pre_burden &
                         (burden_plt_core > dyn_thr_plt_burden)
```

**为何 epi/plt 分离 aMAD, 且 mye/neu/lym 用 hema_imprint + winner-takes-all**:

- `val_epi` 在 anchor 中 ≈ 0, 弱档天花板 (`n_mads=2`, min_floor≈0.05) 允许真 CAML/CHC/TIC 的稀释上皮信号 (~0.1-0.3) 破之。
- `val_plt` 同样是低背景目标高方向, 但 platelet ambient RNA 与原 Platelet 轴中的 B2M 可放大普通 WBC doublet; 因此 plt 侧独立使用 `plt_chimera_n_mads` 并新增 6 基因 platelet burden 锁。
- `val_mye / val_neu / val_lym` 在 anchor 中 ≈ 0.5-0.7 (anchor 本身是白细胞本体), "碾压 anchor 上界" 方向**物理错误** — 真 CAML 被吞噬上皮反向稀释后免疫侧低于 anchor 中位; 任何 `n_mads ≥ 0` 的天花板都会把 CAML 打成假阴。改用 `has_hema_imprint` (winner-takes-all 物理存在), 同时方向分辨交给 winner-takes-all (谁最大归谁)。

### 3.1 内皮通道分叉 (CEC / TEC)

```r
# 证据 OR 门 (V12.3): 物理金标 burden 或 UCell rank 任一成立
# 三条分支 (V12.4 非对称消费正交锁 + V13 R3 UCell-only 内皮主导检验):

# R3: UCell-only 路径的内皮主导性检验 (V13 新增)
# 真 CEC/TEC 的内皮 UCell 轴应在所有非免疫轴中严格占优 (使用 >，并列不等于主导)。
# WBC 吸收 ambient 内皮 RNA 时, 自身的 v$str / v$epi 通常更高; EMT 残留癌细胞也如此。
# 该检验与 burden-only 的正交锁不同: 它作用于 UCell 信号内部, 无需物理 burden 对抗。
non_immune_max            <- pmax(v$epi, v$str, v$caf, v$art, v$plt, v$ery)
endo_dominates_non_immune <- v$end > non_immune_max

endo_by_both        <- endo_gold_pass &  i_end                                              # 两证据齐全, 绕过正交锁
endo_by_ucell_only  <- !endo_gold_pass &  i_end & endo_dominates_non_immune                # rank 自洽且内皮轴占优, 绕过正交锁
endo_by_burden_only <-  endo_gold_pass & !i_end & dominates_leuko_burden                   # 缺 rank → 正交锁兜底
endo_evidence       <- endo_by_both | endo_by_ucell_only | endo_by_burden_only

# 血小板悖论对称 (V12.3): 继承 mCTC 的 !any_leuko 语义, 放行真 CEC 粘附
is_not_leuko_noise <- !any_leuko & !i_epi & !i_art & !i_ery & !dominates_plasma

# 良性循环内皮 (CEC): 二倍体 + 内皮证据 + 非白细胞/上皮/伪影/浆细胞/肿瘤
is_cec <- z_dip  & endo_evidence & is_not_leuko_noise & !any_tumor & !is_dbl

# 肿瘤衍生内皮 (TEC, 血管拟态): 非整倍体 + 内皮证据 + 非白细胞/非双胞/非巨核
is_tec <- z_aneu & endo_evidence & is_not_leuko_noise & !is_dbl & !is_mgk
```

### 3.2 肿瘤相关成纤维细胞 / 循环纤维细胞 (CAF / CF)

**CAF_Imprint 硬物理锚** (堵 `percent.structural > 0` 单 UMI 漏洞):

```r
# 专属鉴别基因 UMI 占比
percent.caf_specific <- 100 * sum(counts[CAF_Imprint_genes,]) / nCount_RNA

# anchor-aMAD 动态天花板 (n_mads=5 strict, min_floor=0)
dyn_thr_caf_imprint <- get_dynamic_threshold(
    percent.caf_specific, anchor_mask, n_mads = 5, min_floor = 0
)

# 严格不等式: 健康 anchor 不表达 CAF 专属基因 → 天花板 = 0 → 只有 pct > 0 通过
has_caf_imprint <- percent.caf_specific > dyn_thr_caf_imprint
```

```r
# CAF 肿瘤相关 (良性间质, 二倍体铁锁):
is_caf <- z_dip & i_caf_core & dominates_immune & has_true_stromal_budget &
          has_caf_imprint & !is_dbl & !fatal_trash

# CF 循环纤维 (有造血印记的间质 / 免疫间质亚型):
is_cf  <- i_caf_core & has_hema_imprint & dominates_immune & has_caf_imprint &
          (percent.plastic > dyn_thr_plastic) & !i_epi
```

**z_dip 铁锁**: 高基质打分 + 非整倍体核型 → 极可能是 EMT-CTC 伪装, 归还给 mCTC 通道。

### 3.3 巨噬介导的肿瘤融合复合体 (CAML)

```r
# 二倍体 + 物理双胞 + 上皮弱档破限 + 髓/粒系 winner-takes-all
is_caml <- z_dip & (is_chimera_epi_mye | is_chimera_epi_neu)
# 等价展开: z_dip & is_dbl & i_epi_chimera & has_hema_imprint & (val_mye 或 val_neu 最大)
```

### 3.4 血小板-白细胞聚集体 (PLA, 炎性双胞)

```r
is_pla <- z_dip & is_chimera_pla_leuko & !is_caml
# 显式 !is_caml 硬互斥 (优先级: CAML > PLA, CAML 是更强生物学断言)
```

PLA 纳入 `rare_mask` 和 `v_pla` 单独计数, PDF 报告独立颜色桶。

### 3.5 恶性循环杂交细胞 / 肿瘤-免疫簇 (CHC / TIC) — 双支构架

**学术锚点**: 文献 CHC (Sutton/Kerbel et al.) 本质是**tumor-leukocyte 融合完成后的单核杂交细胞** (aneuploid + 双母本印记, 循环中以单体形式出现)。V13 双支同时覆盖 pre-fusion 共包裹态与 post-fusion 融合完成态。

```r
# ======== 双胞分支 (pre-fusion 共包裹态) ========
is_chc_double <- z_aneu & (is_chimera_epi_mye | is_chimera_epi_neu)
is_tic_double <- z_aneu & is_chimera_epi_lym

# ======== 单体分支 (post-fusion 融合完成态) ========
# 四重护栏对齐 §3.8 护城河拦截空间:
#   z_aneu + !is_dbl + i_epi_chimera + has_hema_imprint + any_leuko + !fatal_trash
chimera_epi_hema_single_core <- z_aneu & !is_dbl & i_epi_chimera &
                                has_hema_imprint & any_leuko & !fatal_trash

is_chc_single <- chimera_epi_hema_single_core & (pmax(val_mye, val_neu) >= val_lym)
is_tic_single <- chimera_epi_hema_single_core & (val_lym > pmax(val_mye, val_neu))

# ======== 合并 ========
is_chc <- is_chc_double | is_chc_single
is_tic <- (is_tic_double | is_tic_single) & !is_chc
```

**几何陷阱防护** (为何 A549/白血病/浆细胞瘤不会误入 CHC):

| 场景 | i_epi_chimera | has_hema_imprint | any_leuko | 结论 |
|---|---|---|---|---|
| A549 纯单体 CTC | TRUE | **FALSE** | FALSE | 走 `is_ctc_base`, 不进 CHC ✓ |
| 白血病伪 z_aneu (BCR/TCR) | **FALSE** (val_epi≈0) | TRUE | TRUE | 被 §3.8 拦截 ✓ |
| 浆细胞瘤伪 z_aneu | FALSE | FALSE/TRUE | TRUE | 被 §3.8 拦截 ✓ |
| 真 post-fusion CHC 单体 | TRUE | TRUE | TRUE | `is_chc_single` 救出 ✓ |

**空间互斥**: `is_ctc_base` 要求 `!any_leuko`; `is_chc_single` 要求 `any_leuko`。严格布尔互斥, 无抢票风险。

### 3.6 纯正恶性实体分层 (CTC / CTM / mCTC) + 巨核细胞拦截

```r
# 3.6.0 巨核细胞 (MGK, 必须在 CTC 之前拦截)
dyn_thr_capacity <- get_dynamic_threshold(nFeature_RNA, anchor_mask, n_mads = 5)
dominates_plt <- (val_plt > pmax(val_mye, val_lym, val_neu, val_epi))
is_mgk <- (val_plt > dyn_thr_plt) & dominates_plt &
          (nFeature_RNA > dyn_thr_capacity) &
          (val_epi <= dyn_thr_epi) & !fatal_trash

# 3.6.1 经典上皮型 CTC 基座: z_aneu + i_epi + 物理单体 + !any_leuko + !mgk
# 注: 保留 !any_leuko (不升级到 !any_hema_moat) —
#    is_ctc_base 已有 i_epi strict-aMAD 独立第二锚, 升级会 FN 真 CTC (ambient
#    雾霾样本的真 CTC 常 has_hema_imprint=TRUE)
is_ctc_base <- z_aneu & (val_epi > dyn_thr_epi) & !is_dbl & !any_leuko &
               !fatal_trash & !is_mgk

is_naked_ctc   <- is_ctc_base & (val_plt <= dyn_thr_plt)   # 裸露 CTC
is_cloaked_ctc <- is_ctc_base & (val_plt > dyn_thr_plt)    # 血小板铠甲 CTC

# 3.6.2 循环肿瘤微栓子 (CTM): 恶性多胞胎
# 双层免疫神盾 + CHC 绝缘墙 (防真 CHC 双胞在 CTM 同构空间被 silent overwrite)
is_ctm <- z_aneu & (val_epi > dyn_thr_epi) & is_dbl & !any_hema_moat &
          !chimera_epi_hema_core &
          !fatal_trash & !is_mgk

# 3.6.3 纯间质化 CTC (mCTC / EMT-CTC): 上皮静默 + 形变骨架
# 双层免疫神盾 (mCTC 只靠 z_aneu + percent.plastic, 无 i_epi 二级锚)
# has_hema_imprint 不含血小板基因, 血小板铠甲豁免权继承
is_mctc <- z_aneu & (val_epi <= dyn_thr_epi) & !any_hema_moat &
           (percent.plastic > get_dynamic_threshold(percent.plastic, anchor_mask, n_mads = 4)) &
           !is_dbl & !is_mgk & !fatal_trash

# 伞变量: 严格 4 亚型 (未定类不并入)
is_ctc <- is_naked_ctc | is_cloaked_ctc | is_ctm | is_mctc
```

### 3.7 髓系来源抑制性细胞 (MDSC)

```r
suppress_genes <- intersect(c("TGFB1", "IL10", "ARG1", "VEGFA", "IDO1"), rownames(counts))
inflam_genes   <- intersect(c("TNF", "IL1B", "CXCL8", "CCL2", "IFNG"), rownames(counts))
hla_genes      <- grep("^HLA-DR|^HLA-DQ|^HLA-DP", rownames(counts), value = TRUE)

burden_suppress  <- Matrix::colSums(counts[suppress_genes, , drop = FALSE])
burden_inflam    <- Matrix::colSums(counts[inflam_genes,   , drop = FALSE])
HLA_presentation <- Matrix::colSums(counts[hla_genes,      , drop = FALSE])

dyn_thr_suppress <- get_dynamic_threshold(burden_suppress, anchor_mask, n_mads = 3)

is_mdsc_base <- z_dip &
                ((val_mye > dyn_thr_mye) | (val_neu > dyn_thr_neu)) &
                (burden_suppress > burden_inflam) &
                (burden_suppress > dyn_thr_suppress) &
                !dominates_plasma

# 谱系相对势能对抗取代危险的 Counts > 0 单基因硬卡
is_m_mdsc   <- is_mdsc_base & (val_mye > val_neu) & (burden_suppress > HLA_presentation)
is_pmn_mdsc <- is_mdsc_base & (val_neu > val_mye) & !is_m_mdsc
```

### 3.8 双层免疫神盾 + CNV+ 未定类肿瘤样细胞

**双层神盾** (V13 核心):

```r
any_hema_moat <- any_leuko | has_hema_imprint
```

- **上层 `any_leuko`**: strict-aMAD 天花板, 捕捉"ambient fog 超线破限 / 免疫超活化碰瓷"
- **下层 `has_hema_imprint`**: winner-takes-all, 锁住"基线以下本尊白细胞" (Numbat 粒/淋 z_aneu 幻觉典型场景)

**CNV+ 未定类肿瘤样细胞**:

```r
already_classified <- is_ctc | is_ctm | is_mctc | is_tec | is_chc | is_tic |
                      is_caml | is_caf | is_cf | is_cec | is_mgk | is_pla | is_mdsc_base

guard_base <- z_aneu & !already_classified & !is_dbl & !fatal_trash & !i_art & !i_ery

# 双路审计 (幻觉与污染监控雷达)
unresolved_guard_trimmed_by_any_leuko    <- sum(guard_base &  any_leuko, na.rm = TRUE)
unresolved_guard_trimmed_by_hema_imprint <- sum(guard_base & !any_leuko & has_hema_imprint, na.rm = TRUE)
unresolved_guard_trimmed <- sum(guard_base & any_hema_moat, na.rm = TRUE)  # 合集
unresolved_guard_blocked_by_any_leuko <- unresolved_guard_trimmed_by_any_leuko

is_unresolved_immune_imprinted <- guard_base & !any_leuko & has_hema_imprint

is_unresolved_tumor <- z_aneu & !already_classified &
                       !any_hema_moat & !i_art & !i_ery &
                       !is_dbl & !fatal_trash

# 注: 未定类独立计数, 不并入 is_ctc 伞变量
```

**标签语义** (保守双层含义, 不等同于"休眠干样 CTC"):
1. 基因组上已被 Numbat 识别为肿瘤样或高度可疑 (CNV_Verify_Status = Verified_Tumor);
2. 终态谱系门控尚不足以支持更具体命名。

**免疫印迹未定类可见池** (`is_unresolved_immune_imprinted`):

- 命名为 `Tumor-like Unresolved (CNV+, Immune-Imprinted)`;
- 要求 `z_aneu + !already_classified + !is_dbl + !fatal_trash + !any_leuko + has_hema_imprint`;
- 不并入 `is_ctc` / `ctc_total`, 不升级为 CTC / CHC / TIC;
- 目的仅是让 Numbat 强支持但带弱造血印迹的未解决肿瘤样细胞在报告和审计中可见。

**白细胞谱系未定类可见池** (`is_unresolved_leukocyte_lineage`):

- 命名为 `Tumor-like Unresolved (CNV+, Leukocyte-Lineage)`;
- 要求 `z_aneu + !already_classified + !is_dbl + !fatal_trash + any_leuko`;
- 不并入 `is_ctc` / `ctc_total`, 不升级为 CTC / CHC / TIC;
- 目的仅是让 Numbat/等位基因 CNV 支持、但表达谱严格落在白细胞谱系的肿瘤相关细胞可见。

设计边界: 该池是癌症相关 / 克隆性 CNV+ 可见层, 不是 CTC 层。它主要服务于小细胞肺癌等
小直径肿瘤细胞富集场景, 以及 Numbat reference-pool 中被识别为 tumor compartment 的细胞。
若这一路在健康阴性对照中升高, 应视为 Numbat 粒/淋 z_aneu 幻觉或批次噪音信号, 通过
`unresolved_leukocyte_lineage_total` 和 `unresolved_guard_visible_by_any_leuko` 追踪。

**谱系/QC 受限未定类可见池** (`is_unresolved_numbat_residual`):

- 命名为 `Tumor-like Unresolved (CNV+, Lineage/QC-Limited)`;
- 要求 Numbat `clone_post` 中 `compartment_opt == "tumor"`, 且尚未被任何命名类或上述未定类承接;
- 不并入 `is_ctc` / `ctc_total`, 不升级为 CTC / CHC / TIC;
- 用于保留低 RNA、谱系证据不足、或被 artifact/双胞软标记限制但仍具 Numbat tumor-compartment 证据的细胞。

审计语义: `unresolved_guard_trimmed` 和 `unresolved_guard_trimmed_by_hema_imprint`
作为 V12.7 历史兼容字段继续记录 `any_hema_moat` 的总规模和 hema-imprint 子集规模；
V13 起 release-facing 的“仍被隐藏”指标是
`unresolved_guard_blocked_by_any_leuko`, 而 hema-imprint 子集的可见输出由
`unresolved_immune_imprinted_total` 表示。

**双路审计解读**:

| 指标爆高 | 根因类型 | 行动 |
|---|---|---|
| `by_any_leuko` 爆高 | 批次 ambient 污染 / 免疫超活化 | 回查 CellBender 收敛 + 样本生理状态 |
| `by_hema_imprint` 爆高 | Numbat 粒/淋 z_aneu 算法幻觉 | 回查 InferCNV 免疫基因 mask + Numbat 参数 |

**升级非对称** (为何不全局铺开 `!any_hema_moat`, 见 §1.4 消费方表): `is_ctc_base` / `is_not_leuko_noise` 保留 `!any_leuko`, 升级会 FN 24 真 CTC + 117 真 CEC。

### 3.8.1 Plasma_Cell 基因集源头净化 (V12.8 永久落地)

`identity_axes.Plasma_Cell` 从 V13.0 起固定为 **5 个抗体流水线独占基因**:

```yaml
Plasma_Cell:
  - MZB1    # J-chain 上游 TF
  - JCHAIN  # 抗体 J 链
  - IGHG1   # IgG 重链
  - IGHA1   # IgA 重链 (粘膜)
  - IGKC    # Ig kappa 轻链
```

**永久剔除** `SDC1` (CD138, pan-carcinoma + MM 共享) 和 `XBP1` (UPR 核心 TF, ER 应激 CTC 假阳)。这两个基因让 ER 应激型肺腺癌 secretory CTC 在 UCell 排名里冒充浆细胞, 被 `any_leuko` 护城河误钉 (V12.7 观测到 CTC-20260101-1 的 82/169 = 33% 系统性漏诊)。

**为何不能下游打补丁 (Ambient Ig Trap)**: 外周血/胸水环境游离 Ig UMI 典型占比 0.5-3%, ER 应激 CTC nCount=5-15k 裹挟 50-300 个 `IGHG1/IGKC` UMI → `percent.ig_specific ≈ 1-2%`, 击穿任何 aMAD `min_floor` 同时仍让真浆细胞 (5-15%) 正常触发。下游物理锚无法分辨"ambient-Ig-污染的应激 CTC"与"低 Ig 真浆细胞"。MLOps 铁律: 源头污染时清理源头。

**MM 场景前瞻**: 若本管线纳入多发性骨髓瘤样本, 需新增 `Identity_Plasma_Cell_MM` 变体 (重新纳入 SDC1, 继续弃用 XBP1) + per-sample gene-set selector (按 `disease / target_tumor_type` 元数据切换)。当前 DLD-chip 只做实体瘤 CTC, 不涉及。

---

## 4. 下游恶性表型深度刨析 (Downstream Hallmarks)

细胞身份与状态表型解耦: §1-§3 判定"你是谁", §4 剖析"你在干什么"。

### 4.1 12 大恶性通路矩阵 (Cancer Hallmarks)

`R/08_clinical_report.R` 在所有靶标细胞通过 §3 分类后, 加载 `cancer_hallmarks` 计算通路激活度, 输出 PDF `Page 2: Biological Hallmarks & Antigen Profiles`:

1. **Hypoxia** (HIF1A, VEGFA, SLC2A1, PGK1, LDHA, ENO1, ALDOA)
2. **Apoptosis** (BAX, CASP3, CASP8, CASP9, FAS, FADD, APAF1)
3. **Angiogenesis** (VEGFA/B/C, FLT1, KDR, ANGPT1/2) — TEC 检出时联合解读抗血管生成靶向药疗效
4. **Glycolysis** (HK2, PGAM1, PKM, ALDOA, GAPDH, LDHA, TPI1) — Warburg 效应
5. **EMT** (VIM, SNAI1/2, TWIST1/2, ZEB1/2, CDH2) — 转移核心指标
6. **Proliferation** (MKI67, PCNA, TOP2A, CCND1, BIRC5, CDK1, TYMS) — 休眠 vs 活跃
7. **Immune Evasion** (CD274, PDCD1LG2, IDO1, TIGIT, HAVCR2, LAG3) — PD-1/PD-L1 疗效参考
8. **Inflammation** (IL6, CXCL8, TNF, IL1B, CCL2, PTGS2, CXCL1)
9. **Senescence** (CDKN1A, CDKN2A, GLB1, SERPINE1, TP53) — 化疗后休眠
10. **DNA Repair** (BRCA1/2, RAD51, ATM, ATR, CHEK1/2) — 放化疗耐药
11. **Stemness** (PROM1, ALDH1A1, POU5F1, NANOG, SOX2, MYC, CD44) — CSC 种子细胞
12. **Invasion** (MMP2/9/14, PLAU, PLAUR, CTSB, CTSD) — 基质金属蛋白酶 / 穿透力

### 4.2 AUCell 深度表型分流 (`R/07_run_aucell.R`)

AUCell 不参与 §3 身份判定, 只作为"深度表型证据链":

1. **AUCell 排名构建**: Observation 细胞上 `AUCell_buildRankings`, 对 `gene_sets` (`CAML_Base / Macrophage_Myeloid / Epithelial_Core / Endothelial_CEC / Epidermal_Contam / Leukocyte_PBMC`) 和 `config$aucell$tumor_subclones` 子克隆基因集分别算 AUC。
2. **自适应分位门控**: 各模块 90/95 分位数作 sample-specific cutoff。
3. **CAML 亚型分叉**:
   - Classic CAML = Macrophage_Myeloid 富集 & Epithelial_Core 富集
   - KRT-Independent Tumor-Phagocytic Macrophage = Macrophage_Myeloid 富集 & 非上皮 & 任一子克隆 AUC > 0.01
4. **CEC / 表皮污染剥离**: CEC 扣除已被判 CAML 的细胞; `Epidermal_Contam` 模块给 KRT10+ 皮肤污染贴显式标签。
5. **亚克隆吞噬 argmax**: CAML 细胞按 `tumor_subclones` 里 AUC 最大的模块推断吞入了哪一类癌细胞程序。
6. **产物**:
   - `processed/<sid>_aucell_identities.csv` — Observation 细胞 AUCell 身份列
   - `processed/<sid>_CAML_subclones.csv` — CAML 吞噬主导抗原

`Final_Identity` (AUCell) 与 `Final_Subtype` (§3) **不冲突不覆盖**, 前者是表型证据层, 后者是身份判定层。

---

## 5. 运行时审计 (Strategy Change Audit)

### 5.1 审计落点

每次运行在 `<out_dir>/_strategy_audit/<sample_id>/strategy_change_audit.{jsonl,md}` 追加以下 hook:

- `Python_Phase0 / phase0_start`
- `Python_Phase0 / phase0_complete`
- split 模式下 `QC_PhaseB1 / qc_start`
- split 模式下 `QC_PhaseB1 / qc_complete`
- `M08_ClinicalReport / report_start`
- `M08_ClinicalReport / classification_complete` ← **主数据**
- `M08_ClinicalReport / report_complete`
- `M09_PanLeuko / pan_leuko_start`
- `M09_PanLeuko / pan_leuko_metrics`

`--cellbender-only` Phase A 当前只写模块日志并产出 CellBender h5, 不单独追加 strategy audit; split 模式的正式 QC 记录从 `QC_PhaseB1 / qc_start` 开始。

### 5.2 `classification_complete` 字段 (权威源: `R/08_clinical_report.R::generate_report()` 中 `write_strategy_audit(..., "classification_complete", ...)`)

完整字段参考 `docs/benchmark_panel.md §3.3`。按语义组划分:

- **分类计数**: `ctc_total / ctc_naked / ctc_cloaked / ctm_total / mctc_total / unresolved_tumor_total / unresolved_immune_imprinted_total / unresolved_leukocyte_lineage_total / unresolved_numbat_residual_total / chc_total / tic_total / caml_total / pla_total / caf_total / cf_total / cec_total / tec_total / mgk_total / m_mdsc_total / pmn_mdsc_total / technical_doublet_total / artifact_total / background_wbc / retained_cells`
- **V12.5c CHC/TIC 双支**: `chc_double_total / chc_single_total / tic_double_total / tic_single_total / chimera_epi_hema_single_total`
- **V13 护城河/可见池拆分**: `unresolved_guard_blocked_by_any_leuko` (可见池救援后仍隐藏的 strict-aMAD 免疫破限细胞) / `unresolved_guard_visible_by_any_leuko` (进入白细胞谱系未定类可见池的 strict-aMAD 免疫破限细胞) / `unresolved_immune_imprinted_total` (已救出可见的 hema-imprint 未定类) / `unresolved_leukocyte_lineage_total` (白细胞谱系未定类) / `unresolved_numbat_residual_total` (谱系/QC 受限 Numbat tumor-compartment 未定类) / legacy `unresolved_guard_trimmed*`
- **V12.3/V12.4 CEC/TEC 诊断**: `cec_by_{burden_only,ucell_only,both} / tec_by_{burden_only,ucell_only,both} / cec_platelet_carried / tec_platelet_carried / cec_leuko_burden_vetoed / tec_leuko_burden_vetoed / strict_leuko_genes`
- **V13 CEC 诊断补充**: `cec_emt_flagged` (EMT 残留软标记, 见 §3.1 R2) / `cec_cnv_grayzone` (CNV Z-score 介于噪声底与 Verified_Tumor 阈值之间的 CEC 数; 见下方 PDF 报告行为)
- **V13 嵌合界碑**: `mads_chimera / mads_plt_chimera / dyn_thr_epi_chimera / dyn_thr_plt_chimera / dyn_thr_plt_burden / chimera_epi_mye_total / chimera_epi_neu_total / chimera_epi_lym_total / chimera_pla_leuko_pre_burden_total / chimera_pla_leuko_total / chimera_pla_leuko_burden_vetoed / pla_burden_positive_total`
- **V12.5d Hema_Imprint 诊断**: `hema_imprint_genes_present / hema_imprint_dist_0..5 / hema_imprint_positive_total / hema_imprint_single_gene_trigger / chimera_single_core_single_gene_trigger`
- **V12.6 T1 Hema_Imprint 按基因拆解**: `hema_single_trigger_global_{PTPRC,CD34,CD14,ITGAM,CXCR4}` + `chimera_single_core_single_trigger_{PTPRC,CD34,CD14,ITGAM,CXCR4}`
- **V12.5f CAF_Imprint**: `dyn_thr_caf_imprint / caf_imprint_positive_total / caf_imprint_dist_0..6 / caf_imprint_single_gene_trigger / caf_single_gene_trigger_in_caf`
- **aMAD 动态阈值快照**: `dyn_thr_epi / dyn_thr_mye / dyn_thr_caf / dyn_thr_endo_gold / dyn_thr_stroma_burden / dyn_thr_plasma` 等

### 5.2a PDF 报告 Page 1 的 CEC/TEC 特殊渲染行为

以下两项渲染规则在 `R/08_clinical_report.R` 的 `build_report_pdf()` 中实现,
不涉及任何门控逻辑变更, 仅影响临床 PDF 的表格标签和页面布局。

**① CNV 灰区全量注释** (`cec_cnv_grayzone == cec_total && cec_total > 0` 时触发):

当 Page 1 计数表中所有 CEC 均落于 CNV 灰区时, CEC 行标签会自动追加:

```
⚡全灰区(N/N) — Numbat p=X.XX 单克隆强分离, 灰区信号可能为肿瘤ambient渗透
```

**意图**: 在 Numbat 功率足够强 (高 p_cnv_tumor, 单克隆) 的样本中, 真正属于
已检出克隆的细胞几乎必然呈 z_aneu; CNV 灰区对良性内皮细胞而言是正常的"空信号",
不代表近二倍体肿瘤亚克隆。此注释帮助临床读者区分"灰区 = ambient 渗透"与
"灰区 = 隐患"两种语境, 避免过度解读。

**② 内皮双通道解读面板** (`v_cec > 0 && v_tec > 0` 时触发):

当 CEC 和 TEC 同时检出时, Page 1 底部追加一个蓝色信息框, 分段呈现两类细胞的
临床含义:

```
[内皮双通道解读]
CEC (循环内皮, 良性) = N: z_dip + 内皮证据 — 血管损伤性内皮脱落, 关联心脏/血管合并症。
TEC (肿瘤衍生内皮) = N: z_aneu 确认非整倍体 + 内皮证据 — 肿瘤血管生成指标, 抗血管靶向药参考。
```

**意图**: CEC (`z_dip`) 和 TEC (`z_aneu`) 的核型属性截然相反, 临床意义完全不同
(前者关联心脏/血管合并症, 后者关联肿瘤血管生成及抗 VEGF 疗效)。同时检出时若没有
显式区分, 临床读者容易将二者混为同一"内皮信号"。面板通过分段叙述防止此类混淆。

两项改动均无需 benchmark 回归 (不改变任何门控逻辑, 仅改变报告显示)。

### 5.3 延伸阅读

- **V12 演进历史**: `docs/rare_cell_strategy_v12.md §6 V12 Chronology` (每个子版本的 FN/FP 触发样本 + 代码变更 + benchmark delta)
- **基准回归合同**: `docs/benchmark_panel.md` + `configs/benchmark_panel.yaml`
- **白细胞宏环境纵向分析**: `docs/pan_leukocyte_strategy_v4.md`
- **SKILL 规范**: `.agents/skills/dld-scrna-analysis/SKILL.md` (Rule 1/2/10/11/20/21/23 是稀有细胞通道的关键合规面)

---

## 6. V13 起步的下一代候选 (Forward Roadmap)

以下改动在 V12 系列被有意延迟, 等 T1 诊断数据 (V12.6 T1 per-gene 追踪) 累积 3 个 release 周期 (≥ 18 样本) 后再评估:

| 候选 | 触发条件 | 预期收益 |
|---|---|---|
| **L3: Hema_Imprint 基因集重构** | `chimera_single_core_single_trigger_{CD34,CXCR4}` 在任何一样本上 > 0 | 剔除 CD34 (TEC/HSC 共享) + CXCR4 (肿瘤上皮 co-express); 替换为 `CD68 / ITGB2` (成熟白细胞特异) |
| **L4: `burden_strict_hema >= 3` 硬底线** | `hema_imprint_single_gene_trigger / hema_imprint_positive_total > 10%` 持续 3 release 周期 | 抵御单 UMI 雾霾触发 `has_hema_imprint` 的噪音通道 |
| **Hema_Imprint anchor-aMAD 迁移** | L3/L4 任一落地后同步 | 镜像 V12.5f CAF_Imprint 模式; 需两阶段 bootstrap (tentative anchor → threshold → final anchor) 因 `has_hema_imprint` 被 `anchor_mask` 反向消费 |
| **`Identity_Plasma_Cell_MM` 变体** | 纳入多发性骨髓瘤样本 | 重新纳入 SDC1 作 CD138+ 恶性浆细胞合法分类锚; per-sample gene-set selector 按 `disease` 切换 |
| **Platform-specific anchor** | microwell / droplet 之外新增平台 / 观察到平台相关 aMAD 漂移 | 按 `platform_params` 维护独立 anchor_mask 阈值族 |

---
