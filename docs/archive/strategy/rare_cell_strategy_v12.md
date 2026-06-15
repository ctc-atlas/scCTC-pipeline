# DLD V12: 稀有细胞分层识别策略 (Rare Cell Identification Strategy)

这份文档详细总结了我们在 V12（包含 V11 全部修正 + 血小板防空洞补丁 + 内皮通道分叉 TEC + mCTC 血小板悖论修复 + Null CTC 休眠底网）目前部署在 `R/08_clinical_report.R` 中的**稀有细胞终末分类逻辑**。
该逻辑系统摒弃了单一的硬性绝对阈值，转而采用了以**「秩序相对打分 (UCell) + 物理/代谢极限拦截 + 竞争降维对抗」**为核心的三维全光谱排查框架。

自 `2026-04-16` 起，运行时契约同时由 `python/config_utils.py` 与 `scripts/init_pipeline.R` 统一规范：

- `out_dir` 若指向 Git 工作区内部，运行时会自动重定向到仓库外部的 sibling 结果目录，避免中间结果和报告写回仓库。
- 当配置未显式给出 `samples:` 时，运行时会优先从 `configs/sample_manifest.csv` / `configs/sample_manifest_raw.csv` 自动发现带矩阵路径的样本。
- 每个样本运行都会在外部输出目录下追加 `"_strategy_audit/<sample_id>/strategy_change_audit.{jsonl,md}"`，记录本次分类策略变更摘要、理论收益、测试项和关键阈值。
- `docs/rare_cell_strategy_v12.md` 与 `docs/pan_leukocyte_strategy_v4.md` 被视为代码契约的一部分，运行时会把这两份文档路径一并写入 audit，防止后续只改代码不改文档。

---

## 0. 数据清洗与全方位非线性过滤 (Phase 0: Decontamination & Non-linear QC)
在任何高级模块（UCell、SCEVAN）运行前，单细胞必须先经受严苛的物理过滤。这也是阻止本底噪声将正常细胞伪装成目标癌细胞的第一道宏观防线。本阶段的执行核心位于 `python/01_qc_ambient.py`、`02_doublet_rescue.py` 与 `03_normalization.py`；谱系打分统一由 R 侧 `R/02_lineage_scoring.R` (UCell) 完成：

### 0.1 游离 RNA 脱污染 (Ambient RNA Clearance)

**主路径 — CellBender**：所有细胞矩阵**强制尝试**通过 **CellBender** 进行剥杂（配置 `skip_cellbender: false`）。血液样本中游离着大量破裂细胞溢出的碎片 RNA（如上皮细胞剥落的角蛋白、红细胞破裂释出的血红蛋白），CellBender 的贝叶斯深度生成模型会从单个微滴中"抽走"不属于它的背景 RNA 信号，洗掉跨界污染。

- 执行入口：`python/01_qc_ambient.py::run_cellbender_or_fallback`。
- GPU → CPU → raw 三级降级：先 `--cuda --epochs=<epochs_gpu>`，失败（含 OOM/驱动故障）自动退到 CPU `--epochs=<epochs_cpu>`，再失败才降级到未脱污染的原始矩阵并 WARN。
- 缓存：CellBender 输出按样本持久化在 `{sample_dir}/cellbender/{sid}_out_filtered.h5`，重跑时自动复用，避免重复 GPU 训练。

> **降级策略**: 若 CellBender GPU 和 CPU 模式均失败，管道将以 WARNING 级日志标记后降级加载原始矩阵继续运行，而不是硬中断。下游结果中的 `val_epi`/`val_art`/`val_ery` 背景噪声可能偏高，需在临床解读时注意此标记。

> **关于 DecontX**：早期 V10/V11 文档曾描述"DecontX 或 CellBender 双路径"，但当前代码 (`python/01_qc_ambient.py`) 并未实现 DecontX 分支，落到 CellBender **单主路径 + raw 回退**。DecontX（R 侧 `celda::decontX`）作为 future-work 候选 —— 若后续要加入，需新增 Python↔R 子进程桥、celda 依赖、以及针对 `decontXcounts` 矩阵的 AnnData 回读层；本文件须在实现同步落地时更新本节描述并扩展 audit。

### 0.2 线粒体与基因检出数控制 (Standard QC)
*   **基础设限**: 利用 `n_genes_by_counts` (检出基因数量) 与 `pct_counts_mt` (线粒体百分比) 排除破裂缺血和发育不完整的微滴。
*   **V12 运行时修正**: `python/01_qc_ambient.py` 不再直接把 `500 genes / 10% MT / 0.5 rescue score` 当成刚性阈值，而是将其作为上限或地板，再用当前样本分布的 `median ± n*MAD` 生成动态 QC 地板、动态 MT 天花板和动态 rescue score。
*   **运行时约束**: Phase 0 的配置入口已收敛到 `python/config_utils.py`，因此 QC 与输出目录、样本发现、策略审计共享同一个规范化配置对象，不再允许 Python / R 各自维护一套脱节的样本清单。

### 0.3 极其关键的“非线性挽救协议 (Rescue Protocol)”
因为稀有细胞极度脆弱，传统的硬性 QC 往往会在第一步就把快要凋亡的癌细胞给杀掉。我们引入了非线性挽救法则：
1. **凋亡态 CTC 豁免**: 如果一个细胞的线粒体极高，本来该死，但它的 `EpCAM_Score > 0.5`，系统会认为这是“正在循环中濒临凋亡的真实癌细胞”，启动特赦！
2. **低转录粒细胞豁免**: 中性粒细胞本身的活跃转录数量就不高（经常低过 `min_nfeature`）。只要其 `Neutrophil_Score > 0.5`，就不受最低基因数量门槛的限制，立刻拉回健康对照池。

### 0.4 延迟双胞判定与融合体挽救 (Soft-Flagging & Doublet Rescue)
在传统单细胞流程中，双胞 (Doublet) 会被 Scrublet/DoubletFinder 等算法一刀切剔除。但这会成为液态活检的灾难——真正的巨噬细胞吞噬肿瘤后形成的 **CAML (肿瘤相关巨噬单核衍生细胞)**，其物理本质和测序拼图完全就是一个“双胞”（包含两套不同细胞系的 mRNA）。
*   **软标记 (Soft-Flagging)**: 在 `python/02_doublet_rescue.py` 中，算法计算所有细胞的 `Doublet_Score`，但**绝对不删除任何细胞**。
*   **系统级挽救 (V12.5 正交界碑)**: 带着高双胞分数的细胞会被全量放行至终端模块。在 `R/08_clinical_report.R` 中，V12.5 起 CAML 的判定基于**正交界碑 (Orthogonal Bounding Box)** 的布尔 AND 门控：细胞必须同时满足 (1) 物理双胞 (`is_dbl`)、(2) 正常二倍体核型 (`z_dip`)、(3) 上皮独立破 aMAD 天花板 (`i_epi = val_epi > dyn_thr_epi`) 且 (4) 髓/粒系独立破 aMAD 天花板 (`i_mye | i_neu`)。V12.1–V12.4 曾采用的几何嵌合指数 `Chimeric_Max = sqrt(val_epi × val_immune)` + 双胞锚点 `bg_doublet_mask` + `dyn_thr_chimeric` 在 V12.5 起**全部废除**，原因见 §3 前置说明（「锚点自含偏差」+「几何乘数陷阱」两类结构性缺陷）。

---

## 1. 核心前置判定基础变量
在进入终极门逻辑之前，系统会预先收集多维度的特征信息进行打底。

### 1.1 细胞底层谱系 (Lineage) 基因相对排名特征 (自适应 aMAD 动态天花板)
本环节不对单一基因的绝对表达量进行粗暴的一刀切，而是通过评估细胞全转录组的等级秩序，来界定该细胞宏观发源的**生物学主系骨架 (Lineage)**。反映在细胞内各模块相对谱系排名是否具备显著的优势。

**[架构飞跃: aMAD 动态引擎 (Adaptive MAD Engine)]**
在 V12 的自适应逻辑架构中（继承自 V11 的 aMAD 重构），我们彻底抛弃了以往绝对固定值（如 `> 0.1`）的生硬切割！
系统首先会提取出本次测序样本中最纯净的健康二倍体免疫单细胞群作为**“纯净生态位锚点 (anchor_mask)”**。基于该队列的打分中位数 (Median) 与绝对中位差 (MAD, Median Absolute Deviation)，系统自动计算出 `dyn_thr = bg_med + n_mads * bg_mad`。
**所有的判定红线将自动随着极低深度、或者是本底高应激炎症的影响而随波逐流**，真正做到了免调参 (Parameter-Free) 防御！

*(注：自 V11 起已全面废除 `Include - Exclude` 的双边减法算分机制，V12 继续沿用。因为减法算分容易导致弱表达的稀有细胞被哪怕一点点底噪强行拉成负分而惨遭“数学抹杀”。当前架构中，所有维度的分数均为**独立并行计算的绝对连续数值**，排他性校验统一由末端的“竞争降维对抗”、“aMAD 天花板拦截”与“融合体独立结界”来完成。)*
*   **`val_epi` (Epithelial)**: `EPCAM`, `KRT8`, `KRT18`, `KRT19`, `KRT7`, `TACSTD2`, `SFN`, `CLDN4`, `CLDN7`, `MUC1`, `CDH1`, `LCN2`, `KRT17`, `KRT5`, `DSP`, `PKP1`, `CD24`, `GABRP`, `AGR2`
*   **`val_mye` (Myeloid)**: 包含超级铁锚基因 (`FTH1`, `FTL`, `CD74`, `B2M`, `S100A4`, `S100A6`) 及传统和吞噬受体 (`CD14`, `CD68`, `ITGAM`, `CD163`, `LYZ`, `CST3`, `TYROBP`, `C1QA`, `C1QB`, `FCGR3A`, `FCGR1A`, `CSF1R`, `MSR1`, `MRC1`, `MARCO`, `S100A8`, `S100A9`, `SPI1`)
*   **`val_str` (Stromal_CAF)**: `AXL`, `CAV1`, `TGM2`, `FN1`, `SPARC`, `COL1A1`, `COL3A1`, `PDGFRB`, `MMP2`, `POSTN`, `LUM`, `FAP`, `DCN`, `ACTA2`
*   **`val_caf` (CAF_Core)**: 极精简实体制备组 (`COL1A1`, `COL3A1`, `FAP`, `PDGFRB`, `ACTA2`, `POSTN`)
*   **`val_lym` (Lymphoid)**: `CD3D`, `CD3E`, `TRBC1`, `IL7R`, `LTB`, `CD79A`, `MS4A1`, `CD74`, `NKG7`, `GNLY`, `CD19`, `CD2`, `GZMB`, `PRF1`, `KLRD1`, `TRAC`, `CD8A`, `CD4`
*   **`val_neu` (Neutrophil)**: `FCGR3B`, `CXCR2`, `CSF3R`, `S100A8`, `S100A9`, `MNDA`, `G0S2`, `IFITM2`
*   **`val_end` (Endothelial)**: `VWF`, `CDH5`, `KDR`, `TEK`, `NOS3`, `CLDN5`, `ESAM`, `PLVAP`, `ROBO4`, `SCHIP1`, `EMCN`, `CLEC14A`, `FLT1`, `PGF`
*   **`val_plt` (Platelet)**: `PPBP`, `PF4`, `GNG11`, `ITGA2B`, `TUBB1`, `SDPR`, `GP9`, `SPARC`, `CLU`, `NRGN`, `TREML1`, `B2M`, `SELP`, `GP1BA`, `PLEK`, `ITGB3`, `MPL`
*   **`val_ery` (Erythroid)**: `HBA1`, `HBB`, `SLC25A37`, `ALAS2`, `GYPA`, `GATA1`, `PLEK`, `ITGA2B`, `GATA2`, `ZFPM1`, `SLC4A1`, `EPB42`, `KLF1`, `ANK1`, `SNCA`
*   **`val_art` (Artifact)**: 皮肤鳞状剥落污染特征 (`KRT1`, `KRT10`, `KRT14`, `KRT5`, `SBSN`, `KRT16`, `IVL`, `SPRR1B`, `LOR`, `FLG`, `LCE1C`, `DSG1`, `DSC1`, `KRT6A`, `KRT15`, `KRT13`)
*   **`val_plasma` (Plasma Cell)**: 浆细胞独立秩序 (`MZB1`, `JCHAIN`, `IGHG1`, `IGHA1`, `IGKC`, `SDC1`, `XBP1`)
*   **`has_hema_imprint` (Hema_Imprint)**: 造血底层不可动摇的印记 (`PTPRC`, `CD34`, `CD14`, `ITGAM`, `CXCR4`)

### 1.2 物理计数锁定与转录代谢配额
针对 UCell 因为 Dropout 导致的假阳性上升，加入绝对的物理锁与转录百分比拦截：
*   **`burden_endo_gold > dyn_thr_endo_gold`** (V12 内皮金标 aMAD 动态锁)：
    *   **burden** = 5 个内皮金标基因 (`CDH5, VWF, CLDN5, ROBO4, PLVAP`) 在 log-normalized 层上的**求和** (`sum`；也支持 `max`/`mean`，由 `thresholds.endo_gold.aggregation` 控制)。
    *   **dyn_thr_endo_gold** = `median(anchor_WBC_burden) + n_mads × MAD(anchor_WBC_burden)`，由 §1.1 aMAD 引擎在本批次纯健康二倍体 WBC 锚点上计算；默认 `n_mads = 5` (strict)、`min_floor = 0.1`。
    *   **设计意图**：彻底废除原 `score_endo_gold > 0` 硬编码。真内皮通常共表达多个金标 → burden 被拉高；而血浆内皮碎片 ambient 泄漏只污染少数基因、幅度有限 → 同样会抬高 anchor(WBC) 的 burden，因此 dyn_thr 天然反映本批次的"泄漏配额"。两端同步抬高后仍能区分真假。
    *   **已知局限**：若真 TEC 在 5 个金标上同时深度 dropout（极稀见），当前实现**不做救济覆盖**；后续若观察到 TEC 召回不足，可在 §2 CNV 证据 + §1.1 `i_end` UCell 秩序的双重支持下评估 override。
    *   **伴随拦截**：`CD31 (PECAM1) / CD105 (ENG)` 单基因表达不再单独构成内皮身份证据；仍可作为 UCell 14 基因面板 (`val_end`) 的秩序贡献者。
*   **双轨制基质代谢配额 (Stroma Budget)**:
    *   **轨道 A: `percent.structural` (刚性结构工厂)**: 只有真实体瘤/成纤维能产出的胶原类 (`^COL[1-9]|^DCN$|^LUM$|^POSTN$|^FAP$`)。
    *   **轨道 B: `percent.plastic` (柔性形变骨架)**: 巨噬和 EMT-CTC 等应激即可高表达的骨架 (`^VIM$|^FN1$|^ACTA2$`)。
    *   **`has_true_stromal_budget`** (V12.2 aMAD 动态锁 — 替代原 `percent.stroma > 0.5` 硬编码)：
        *   `dyn_thr_stroma_burden = median(anchor_WBC.percent.stroma) + n_mads × MAD(...)`，由 §1.1 aMAD 引擎在本批次纯健康二倍体 WBC 锚点上计算；默认 `n_mads = 5`、`min_floor = 0.5`（`min_floor` 继承原 `0.5%` 硬编码的语义，仅作 anchor 退化时保底）。
        *   最终判据：`(percent.stroma > dyn_thr_stroma_burden) & (percent.structural > 0)`。
        *   **设计意图**：真 CAF 的总基质产出显著高出背景；健康 WBC 会受 ambient 胶原污染抬高 anchor.percent.stroma，动态阈值自动反映本批次的"泄漏配额"，避免某批次 ambient 升高时把普通 WBC 误判为 CAF / CF。
        *   `percent.structural > 0` 保留为"物理证据 ≥ 1 胶原分子"的附加护栏，而非单独判据；CAF 判定同时要求 `percent.stroma > dyn_thr` / `dominates_immune` / `i_caf_core` / `z_dip`，所以单个胶原分子不会单独触发 CAF 身份。该 `> 0` 保护与 §3.1 废弃的 `endo_gold > 0`（独立判据）定位不同。
*   **`dominates_immune` & `dominates_plasma`**: 相对势能主权对抗，仅作相对大小判定不设硬阈值，例如 `(val_plasma > pmax(val_epi, val_caf, val_end))`。
*   **`dominates_leuko_burden`** (V12.4 内皮通道专用正交 CD45 物理剥离锁 — 非对称消费)：
    *   **定义**：`burden_endo_gold > burden_strict_leuko`，其中 `burden_strict_leuko = sum(log_norm[PTPRC, CD14, ITGAM])`，与 `burden_endo_gold` 同尺度（同为 log-normalized 层求和）。
    *   **设计意图**：纯势能对抗的一票否决，**零参数 / 零阈值 / 零 MAD**。真内皮谱系对 `PTPRC (CD45) / CD14 / ITGAM (CD11b)` 在生物学上零表达（跨物种保守身份硬约束），所以"真内皮的 endo 金标算力必须在 log-norm 尺度上物理碾压自身 CD45/CD14/ITGAM 算力"是可作反向一票否决的正交判据。
    *   **三基因面板选择**：刻意不采用 `has_hema_imprint` 的 5 基因面板——已剔除 `CD34`（EPC / 新生内皮血管生成标志，双重身份）和 `CXCR4`（炎症内皮可表达），也未纳入 `LYZ / S100A8/9` 等应激调控基因（以免违反 SKILL Rule 11 "区分激活 vs 原生"）。留下的 PTPRC / CD14 / ITGAM 是稳定的泛白细胞 + 髓系核心身份抗原。
    *   **消费方**：§3.1 CEC / TEC 门控（V12.4 起），且**只作用于 burden-only 分支**（`endo_gold_pass & !i_end`）。UCell-only 和 both 两路绕过正交锁。对称应用会因高 ambient 样本的 ambient CD45 残留（CellBender 去噪不完全时每液滴仍带微量 CD45）制造"`burden_strict_leuko > burden_endo_gold`"的 ambient 驱动伪不等式，从而误杀真 CEC（V12.4 首次对称版本回归已验证：`CTC_20260103_1_xingeyuan` CEC 133 → 0 灾难性崩溃）。其他稀有细胞门控（CAF / CF / MDSC / CAML / CTC）**不消费**——他们的正交方向不同（CAF 关心的是基质 vs 免疫；MDSC 关心的是抑制 vs 促炎）。
    *   **与 `dominates_immune` 的区别**：`dominates_immune` 比较 UCell rank 打分（`val_caf` vs `pmax(val_mye, val_lym, val_neu, val_plt)`）；`dominates_leuko_burden` 比较**物理 log-norm burden sum**（绝对转录算力）。前者对 rank 稀释敏感但对阈值无需求；后者对 rank 稀释免疫但需要同尺度基因表达矩阵，并对 ambient 残留敏感（故只能非对称消费）。两者在各自通道上互补。

### 1.3 连续值到布尔标记的转换桥梁 (`val_` → `i_`)
上文 §1.1 定义的 `val_epi`, `val_mye` 等均为**连续打分**。在 Phase 3 门控中使用的 `i_epi`, `i_mye` 等为**布尔标记**，其转换规则统一为：

```R
i_xxx <- (val_xxx > dyn_thr_xxx)   # TRUE = 该谱系越过患者专属动态阈值
```

门控中的 `!i_epi` 等价于 `(val_epi <= dyn_thr_epi)`，即"上皮连续打分未越过动态阈值"。这种写法保持了布尔逻辑的可读性，同时底层阈值仍由 aMAD 引擎全自适应计算。

### 1.4 复合布尔掩码 (Composite Masks)

多个 `i_xxx` 布尔标记被逻辑运算进一步组合为语义明确的复合掩码。这些复合掩码在 §3 所有门控中被频繁引用，应视为 §1.3 的一等公民定义，而不是即兴的局部变量：

```R
fatal_trash <- i_art | i_ery          # 致命垃圾: 皮肤伪影 或 红细胞碎片
any_blood   <- i_mye | i_lym | i_neu | i_plasma | i_plt   # 泛血液底色 (含血小板)
any_leuko   <- i_mye | i_lym | i_neu | i_plasma            # 纯白细胞底色 (不含血小板, 供 mCTC)
any_tumor   <- i_epi | i_str          # 上皮 或 基质阳性
```

角色速查：

| 掩码 | 覆盖谱系 | 主要消费方 | 设计意图 |
| --- | --- | --- | --- |
| `fatal_trash` | 皮肤伪影 + 红细胞碎片 | 所有肿瘤 / 稀有细胞门控 | 测序级"清除线"：任何通道都不能救回致命伪影 |
| `any_blood` | 白细胞 + 血小板 | （历史遗留；V12.3 起 CEC/TEC 不再消费） | V12.2 以前供 CEC/TEC 屏蔽血小板，但在心血管应激样本中会错杀粘附血小板的真实 CEC（参见 §3.1 V12.3 补丁） |
| `any_leuko` | 白细胞（不含血小板） | `is_ctc_base` (保留) + CEC/TEC `is_not_leuko_noise` (V12.3 起) + `chimera_epi_hema_single_core` (V12.5c 起, 反向作正向证据) | 允许极危 CTC 合法携带血小板铠甲（TGF-β EMT 推手）；V12.3 起 CEC/TEC 同步放行血小板粘附，只屏蔽纯白细胞底色。**注**: V12.7 起 mCTC / CTM / 未定类肿瘤样细胞的护城河已升级为 `!any_hema_moat`（见下一行）；`any_leuko` 保留专供那些有独立第二锚（`i_epi` strict-aMAD、`z_dip` 良性基础或嵌合正向证据）的通道 |
| `any_hema_moat` | `any_leuko ∪ has_hema_imprint` (V12.7 双层神盾) | `is_ctm` / `is_mctc` / `is_unresolved_tumor` (3 个无独立第二锚的恶性通道) | V12.7 §3.8.1 精准分治: 对仅由 `z_aneu` 锚定、无 `i_epi` / `z_dip` 二次护栏的通道升级为双层免疫神盾, 同时阻挡 "ambient fog 超线破限" (any_leuko 层) 与 "基线以下本尊白细胞 SCEVAN 幻觉" (has_hema_imprint 层)。有二锚的通道不升级 (避免 -141 FN) |
| `dominates_leuko_burden` | 物理 log-norm burden 对抗（`burden_endo_gold > burden_strict_leuko`, 3 基因 `PTPRC/CD14/ITGAM`） | **CEC / TEC (V12.4) — 非对称, 仅 burden-only 分支** | 正交 CD45 物理剥离锁：零参数反向一票否决，兜底 `dyn_thr_endo_gold` 命中 `min_floor` 时的亚阈值白细胞 FP。**只作用于 burden-only 分支 (`endo_gold_pass & !i_end`)，UCell-only 和 both 两路绕过**——对称应用会因 ambient CD45 残留误杀高 ambient 样本的 UCell-only 真 CEC（见 §3.1 V12.4 补丁） |
| `any_tumor` | 上皮 + 基质 | CEC 良性内皮 | CEC 必须非肿瘤衍生；通过 `!any_tumor` 与 TEC 正面分离 |

---

## 2. 基因组变异深层结构推断 (Phase 2: Genomic Structural Evidence)

### 2.1 基因组大型染色体拷贝数异常推断 (CNV Evaluation Pipeline)
本阶段是判定细胞核底层生物学起源是健康（二倍体）还是恶性（非整倍体）的最强硬核锁。由于计算消耗极大，采用了**“降采样获取基线 -> 广谱 GMM 筛选 -> 极少量靶标克隆验真”**的漏斗级连架构：

**1. 参照系的严格定义与分层选取 (`R/03_fetch_references.R`)**：
*   **清洁门槛 (可配置, 非硬编码)**: 细胞必须同时满足 `Identity_Artifact / Identity_Epithelial / Identity_Stromal_CAF / Identity_Endothelial < thresholds.identity_positive` 且 `Doublet_Score < thresholds.doublet_score`。这两个阈值默认是 `0.1` 与 `0.25`, 但通过 `configs/run_config*.yaml::thresholds.identity_positive` / `thresholds.doublet_score` 可以按样本/平台覆盖, 代码里只给出 `%||%` 回退值, 不存在"魔法常数"。
*   **5 大参照类群 — `counts` 层 marker 正向门控 + 后写覆盖优先级**:
    *   **读取层**: 代码里 `counts_mat <- GetAssayData(sobj, layer = "counts")` 直接取 Seurat **原始 integer counts** 层 (不是 `data` log-norm 层); 判定条件用 `marker > 0`, 即只要求 marker 基因有一个以上 UMI, 并不要求"强表达"。选择 `counts` 层是为了避免 log-norm 稀释后 0 变成极小非负值带来的判定歧义, 而 log-norm 本身不会产生负值。
    *   **UCell 身份轴 + marker 硬筛双条件 (全部相对 clean gate 之上追加)**:
        *   `Ref_T_Cell` : `Identity_Lymphoid > ip`  **且** `CD3D > 0`
        *   `Ref_B_Cell` : `Identity_Lymphoid > ip`  **且** `CD79A > 0`
        *   `Ref_NK_Cell`: `Identity_Lymphoid > ip`  **且** `CD3D == 0` **且** `NKG7 > 0`
        *   `Ref_Monocyte`  : `Identity_Myeloid > ip`   **且** `CD14 > 0`
        *   `Ref_Neutrophil`: `Identity_Neutrophil > ip` **且** `FCGR3B > 0`
    *   **优先级 (后写覆盖)**: 代码按 Neutrophil → Monocyte → B → NK → T 的顺序依次 `ref_label[is_*] <- "..."`, 因此**最终标签的生效优先级正好相反 —— `T > NK > B > Monocyte > Neutrophil`**。生物学动机: T 细胞谱系身份最特异, 允许在边缘样本里覆盖掉同时被其他标签命中的 cross-axis 噪声; 粒细胞身份最宽泛所以放在最底层, 只有未被前四类盖住才落成 `Ref_Neutrophil`。
*   **测序深度分层采样 (Stratified Random Sampling)**: 为了保证 CNV 推断基线不仅稳定且具有全尺度代表性，防患于未然地规避由于“死掐高深度”可能造成的归一化计算偏差，系统在每个健康类群中，将按细胞的总计测序深度 (`nFeature_RNA`) 划分为 10 个层级 (Deciles)，并从每个层级中**均匀随机抽取等量细胞**从每类中抽取至多 `max_cells_per_type`（默认 300，可配置）个细胞组建标尺阵列，5 类总量最多可达 `max_cells_per_type × 5`。这样既能保证质量，又拥有了从浅到深完整连续的生物学横截面。

**2. InferCNV 引路与 SCEVAN 二次验证级联 (`R/05_run_infercnv.R` + `R/06_infercnv_scoring.R`)**：
*   **InferCNV 免疫生理基因屏蔽 (Masking, `R/05_run_infercnv.R`)**：在矩阵传入 InferCNV 前，将浆细胞的高变区和应激基因（`^IGH|^IGK|^IGL|^JCHAIN|^TR[ABDG][VJC]|^HLA-|^S100A`）对应的 Counts 拦截归零。完美抹除免疫细胞产生的生理性局部伪非整倍体波峰假象。
*   **GMM 自适应卡点与本底保底校验 (`R/06_infercnv_scoring.R`)**：
    *   所有观测细胞与参考群对比获得连续的 `CNV_Z_Score`。系统通过高斯混合模型 (GMM) 自动寻找二倍体主峰与异常偏移峰的波谷，寻找第一切线 `adaptive_z` 阈值。
    *   **本底保底校验 (Calibration Trigger)**：为了防止异常样本导致 GMM 算出的切线过分切入正常白细胞群聚落内部，系统会同时计算当前所有极纯白细胞本底 (`pure_base_mask`) Z-Score 排名的 **95% 分位数 (95th percentile)**。如果 GMM 切线甚至低于这个白细胞的常规天花板，系统会直接将其推翻，并把阈值强行**拔高覆盖到白细胞基线的 95分位**，从物理上确保了不会有大量正常的健康背景噪音被误抓进重症组。
*   **只对高危异常者进行 SCEVAN 立体验证**：为了极大提升运算速度，SCEVAN **绝对不全扫**！系统仅将 `CNV_Z_Score > adaptive_z` 的嫌疑细胞（通常只有几十到几百个），外加至多 500 个用于为 SCEVAN 重建健康地基的“暗桩混悬液 (Spike-In)”，送入 `SCEVAN::pipelineCNA` 进行亚克隆拓扑结构验真。
    *   *注: 这些暗桩由系统自动从被推断为最纯净健康 (`CNV_Z_Score < 0.5`) 的 5 大参照系（T、B、NK、Mono、粒细胞）中**等额抽调**组建，彻底杜绝了 SCEVAN 仅以占据主导比例的 T 细胞为单一基准进而误伤异源健康组的结构性偏移。*
*   **终极状态输出**：
    *   **`z_aneu` (Aneuploid)**：经 SCEVAN 确认为阳性克隆 (Verified_Tumor) 的恶性印记。此外，如果细胞 Z-Score 呈爆炸性畸变 (如 `> 11.0`) 或伴随强上皮分数 (`> 4.5`)，可以直接触发强制覆盖规则 (Override rule) 强行判定为非整倍体。所有 override 救回细胞都必须带有显式审计标记。
    *   **`z_dip` (Diploid)**：正常两倍体，或被 SCEVAN 结构否决掉的伪影 (Vetoed_Artifact)。
    *   **SCEVAN→终态分类审计**：每个经 SCEVAN 复核的细胞都必须可追踪到最终标签；健康对照中的 `Verified_Tumor` 不得静默消失，至少要保留为“CNV+未定类肿瘤样细胞”或其他显式未定类。

## 3. 细胞终末分类通道 (Phase 3: Classification Gates)

通过前置变量交叉组合，按照极其严格的顺序生成判定网。

### [前置防线打包与融合体结界准备]

**[V12 补丁: 废除血小板垃圾论，建立防空洞]**
血小板 (`val_plt`) 是正常的血液组成成分，不是技术伪影。V11 将其与皮肤污染 (`val_art`) 和红细胞碎片 (`val_ery`) 等量齐观，会导致：
1.  血小板-白细胞聚集体 (PLA) 中的白细胞被"株连"误杀；
2.  粘附了血小板的真实 CTC 被错误拦截（血小板粘附是 CTC 免疫逃逸的常见生理机制）。

V12 的修正：将血小板从"致命垃圾"降级为"正常血液底色"。非恶性内皮通道 (CEC/TEC) 仍通过 `any_blood`（含血小板）屏蔽底色；而恶性间质通道 (mCTC) 则使用 `any_leuko`（纯白细胞底色，不含血小板），允许极危 mCTC 合法携带血小板铠甲——因为血小板释放的 TGF-β 正是 EMT 的最强推手。

```R
# 1. 致命垃圾：仅限皮肤伪影和红细胞碎片 (血小板已被移出)
fatal_trash <- (val_art > dyn_thr_art) | (val_ery > dyn_thr_ery)

# 2. 泛血液底色 (含血小板——用于 CEC/TEC 等非恶性通道的底色屏蔽)
any_blood <- (val_mye > dyn_thr_mye) | (val_lym > dyn_thr_lym) | (val_neu > dyn_thr_neu) | (val_plasma > dyn_thr_plasma) | (val_plt > dyn_thr_plt)

# 2b. 纯白细胞底色 (不含血小板——专供 mCTC 门控)
# 生物学依据: 间质化 CTC 最易裹挟血小板铠甲 (TGF-β 驱动 EMT + 抗剪切力保护)
# 若用 any_blood 会误杀携带血小板的极危 mCTC; z_aneu 铁锁保证恶性核型
any_leuko <- (val_mye > dyn_thr_mye) | (val_lym > dyn_thr_lym) | (val_neu > dyn_thr_neu) | (val_plasma > dyn_thr_plasma)

# 修复 pmax 防止标量坍塌
dominates_plasma <- (val_plasma > pmax(val_epi, val_caf, val_end)) 
```

**[V12.5 补丁 — 正交界碑 (Orthogonal Bounding Box) 取代几何嵌合指数]**

V11 ~ V12.4 通过 `Chimeric_Max = sqrt(val_epi × val_immune)` + 双胞锚点 `bg_doublet_mask = z_dip & is_dbl & has_hema_imprint` + `dyn_thr_chimeric = aMAD(Chimeric_Max, bg_doublet_mask, n_mads=4, min_floor=0.08)` 的几何乘数+双胞锚点动态阈值来刻画融合体。V12.5 基准回归发现这一架构存在两类结构性缺陷：

1. **锚点自含偏差 (Anchor Self-inclusion Bias)**：真正的 CAML 既满足 `z_dip & is_dbl`，又天然携带造血印记 `has_hema_imprint`，它们本身就会被纳入 `bg_doublet_mask` 参与阈值估计；再叠加胸水/术后炎症等复杂样本的游离上皮 ambient 污染，`dyn_thr_chimeric` 会被抬升到 0.89 量级（`CTC-20260101-1` 观测值），导致真 CAML 几乎全部被漏抓（该样本 `caml_total = 0`）。

2. **几何乘数陷阱 (Geometric Multiplier Trap)**：纯正 A549 CTC `val_epi ≈ 0.8` 叠加 ambient 髓系底噪 `val_mye ≈ 0.01` 会产生 `Chimeric_Max = sqrt(0.8 × 0.01) ≈ 0.089`；在干净 A549 样本上 MAD≈0 使 `dyn_thr_chimeric` 触底到 `min_floor = 0.08`，`0.089 > 0.08` 恰好越线 → `is_ctc_base / is_ctm / is_caf` 的 `(Chimeric_Max <= dyn_thr_chimeric)` 排他锁把 126 个顶级靶点 A549 CTC 强行打入 `unresolved_tumor` 黑洞（V12.4 已确认）。

**V12.5 物理基础** — **Rank 同构 (Rank Isomorphism)**：
UCell 打分基于秩和检验 (Rank)。当两个细胞黏连成双胞时，总 RNA 翻倍，游离 ambient 沾染也同比翻倍，但目标基因在整个双胞内部的**相对排名**与单体同构（归一化会抵消加倍效应）。这意味着单体纯净白细胞锚点算出的 aMAD 动态阈值对双胞同样成立，无需为双胞单独建背景锚点。

**重要限定** — Rank 同构只对**同谱系**双胞+单体（例如 CTC+CTC 同源 CTM）严格成立。对**异谱系**双胞（CAML = 巨噬 + 吞噬上皮碎片），吞噬物的秩和分布与"单体同类细胞"不完全同构：吞噬碎片的 `val_epi` 会被母体强髓系基因**反向稀释**，双胞的 `val_mye` 也会被吞入的上皮基因**反向稀释**。因此异谱系嵌合通道需要专用的"弱档"天花板（详见下文 V12.5b 弱档秘技）。

**V12.5 新范式** — 真实融合 = **物理双胞 (is_dbl) AND 正交独立地击穿两系各自的 aMAD 动态天花板**：

```R
# V12.5b 非对称混合秘技: 上皮侧弱档 aMAD + 免疫侧 hema_imprint + 方向分辨 winner-takes-all
mads_chimera <- thresholds.amad.chimera_n_mads %||% 2
dyn_thr_epi_chimera <- get_dynamic_threshold(val_epi, anchor_mask, n_mads = mads_chimera)
dyn_thr_plt_chimera <- get_dynamic_threshold(val_plt, anchor_mask, n_mads = mads_chimera)

i_epi_chimera <- val_epi > dyn_thr_epi_chimera
i_plt_chimera <- val_plt > dyn_thr_plt_chimera

# 嵌合核心: 物理双胞 AND 上皮弱档破界 AND 造血 imprint (V12.4 5 基因 UCell)
chimera_epi_hema_core <- is_dbl & i_epi_chimera & has_hema_imprint

# 方向分辨 (winner-takes-all on mye / neu / lym): 不依赖 aMAD 天花板
is_chimera_epi_mye <- chimera_epi_hema_core & (val_mye >= val_neu) & (val_mye >= val_lym)
is_chimera_epi_neu <- chimera_epi_hema_core & (val_neu >  val_mye) & (val_neu >= val_lym)
is_chimera_epi_lym <- chimera_epi_hema_core & (val_lym >  val_mye) & (val_lym >  val_neu)

# PLA: 与 CAML 架构对称 (血小板侧弱档 + 免疫侧 hema_imprint)
is_chimera_pla_leuko <- is_dbl & i_plt_chimera & has_hema_imprint
```

**非对称物理原理** — aMAD 天花板语义**只在方向正确时成立**。`anchor_mask` 是纯健康 WBC 单体：
- **`val_epi / val_plt` 在 anchor 里 ≈ 0**：aMAD 天花板收敛到 `min_floor` (~0.05)。真 CAML / PLA 的上皮或血小板碎片信号 (~0.1-0.3) 能破之。启用**弱档 `n_mads=2`** 避免把中等信号当作 FP 丢弃。
- **`val_mye / val_neu / val_lym` 在 anchor 里 ≈ 0.5-0.7**（anchor 本身就是髓系/粒系/淋巴系本体）：天花板语义 "碾压 anchor 上界" 在此方向**物理错误**——真 CAML 的免疫侧被吞噬上皮反向稀释到**低于** anchor 中位，任何 `n_mads ≥ 0` 的天花板都会把 CAML 打成假阴。改用 V12.4 久经验证的 `has_hema_imprint = Identity_Hema_Imprint > 0`（基于 **PTPRC / CD34 / CD14 / ITGAM / CXCR4** 五基因 UCell 分数，**实际基因清单由 `configs/run_config.yaml` 的 `identity_axes.Hema_Imprint` 定义，此为 V12.5d 修正后真实运行时清单**；注意 CD34/CXCR4 不是成熟白细胞特异 marker，**特异性不足的风险**由 V12.5c 四重护栏联合压制，并由 V12.5d 新增 `hema_imprint_n_positive_genes` 审计字段追踪 1-UMI 雾霾触发频率），物理语义是 "该双胞带有造血 imprint"（而非 "免疫信号异常强"）：
  - 对 `anchor_mask` 自身恒为 TRUE（anchor 要求已含 `has_hema_imprint`）
  - 对纯 A549 CTC / CTM **必为 FALSE**（A549 不表达造血基因） → 天然防护几何陷阱
  - 对真 CAML **必为 TRUE**（母体巨噬保留 PTPRC/CD14 表达，吞噬上皮稀释不足以抹除）
- **方向分辨**：`val_mye / val_neu / val_lym` 谁最大归谁（winner-takes-all），不依赖 aMAD 天花板。这保留了 CHC（mye/neu）vs TIC（lym）的分辨率，同时避开了稀释方向的天花板陷阱。

**几何陷阱防护**：
- 纯 A549 CTM：`has_hema_imprint = FALSE` → `chimera_epi_hema_core = FALSE` ✓（不会被打入 CAML/CHC/TIC）
- 健康 WBC 双胞：`val_epi ≈ 0` → `i_epi_chimera = FALSE` → `chimera_epi_hema_core = FALSE` ✓（epi 侧弱档仍然卡住）
- 真 CAML（胸水巨噬吞噬上皮）：`is_dbl & i_epi_chimera & has_hema_imprint` 全 TRUE → 被正确抓取 ✓

**阶段区分**：
- **V12.5a**（初版）：所有通道统一 strict 档 `i_epi / i_mye`；实测 `chimera_epi_mye_total = 0` 跨所有样本（strict 档对稀释 epi 过严）。
- **V12.5b 对称弱档**（短暂迭代，已弃）：所有通道统一 `n_mads=2` 弱档；仍 CAML=0，因为 mye/neu/lym 的弱档天花板仍在 0.3-1.2（方向本身错）。
- **V12.5b 非对称 strict 复用**（短暂迭代，已弃）：epi/plt 弱档 + mye/neu/lym 复用 strict 档布尔；仍 CAML=0，strict 档天花板也在错误方向上。
- **V12.5b hema_imprint + winner-takes-all**（当前正式）：epi/plt 弱档（方向正确）+ 免疫侧 `has_hema_imprint`（方向无关，物理正确）+ 方向用 winner-takes-all。实测 `CTC-20260101-1 CAML=31`（V12.4 下被锚点污染打成 0），`xingeyuan CAML=14`（V12.4 下 28 含锚点污染 FP），A549 CTC=126 保留，`unresolved_tumor=0`。

V12.5 起以下变量**全部废除**：`Chimeric_Idx_Mye / Neu / Lym`、`Chimeric_Max`、`bg_doublet_mask`、`dyn_thr_chimeric`。`_strategy_audit/classification_complete` 的相应字段也同步移除，改为写入 2 个 V12.5b 弱档阈值 (`dyn_thr_epi_chimera`, `dyn_thr_plt_chimera`) + 4 个嵌合布尔计数（见 §5.1）。

### 3.1 内皮通道分叉 (CEC / TEC)

内皮通道根据基因组完整性分为两个独立出口：

- **CEC (Circulating Endothelial Cell)**：良性循环内皮细胞，来源于血管损伤或炎性剥落，核型为正常二倍体。
- **TEC (Tumor-derived Endothelial Cell)**：肿瘤衍生内皮细胞，来源于肿瘤干细胞分化为血管内皮网络（血管拟态 / Vasculogenic Mimicry），携带恶性非整倍体核型。TEC 的检出预示抗血管生成靶向药（如贝伐珠单抗）的潜在疗效。

**[V12.3 补丁 — 内皮证据 OR 门 + 血小板悖论对称修复]**

V12.0 的两条设计决策在心血管应激 / 胸水 / 术后炎症 / DLD-chip 高 ambient 样本里会交叠失灵，导致 CEC 召回坍塌（典型病例：`CTC_20260103_1_xingeyuan`，基准面板上 CEC 观测 2 < 期望下限 5）：

1. **串联硬 AND 冲突** — V12.2 已在 §1.2 把 `score_endo_gold > 0` 独立硬编码废除，代之以 5 基因物理 burden-aMAD 动态锁。但 §3.1 的 `is_cec / is_tec` 仍把 `i_end` (UCell rank) 与 `endo_gold_pass` (物理 sum) 串成硬 AND：任一证据未达标即否决。在 ambient 极高的样本里，UCell rank-based 的 `val_end` 会被背景基因池压至 0（`CTC_20260103_1_xingeyuan` 70 个 `endo_gold_pass` 细胞中 57 个 `val_end < dyn_thr_end`），物理证据的红利被 UCell 稀释通道抵消。

2. **血小板悖论不对称** — `mCTC` 在 §3.6.3 已用 `!any_leuko`（不含血小板）放行「血小板铠甲」，生物学依据是剪切力保护 + TGF-β EMT 推手。而内皮脱落后暴露的 vWF / P-selectin 本就是血小板聚集的分子开关，真 CEC 在心血管应激样本里几乎必然携带血小板粘附——强行用 `any_blood`（含 `i_plt`）屏蔽，会把真实 CEC 和 ambient 等量齐观（`CTC_20260103_1_xingeyuan` 剩余 9 个候选中 7 个被 `any_blood` 砍掉，`i_plt` 是主凶）。

V12.3 把两处修正合并：

```R
# [V12.3] 内皮证据 OR 门: 物理金标 burden 或 UCell rank 任一成立即算内皮证据.
# 两路证据互为安全网—
#   * 高 ambient 样本: val_end 被背景压扁, 靠物理 burden 保召回
#   * 低背景 + burden 基因 dropout 场景: UCell 14 基因更广面板可救援
endo_evidence <- endo_gold_pass | i_end

# [V12.3] 血小板悖论对称修复: CEC/TEC 与 mCTC 统一使用 any_leuko (不含血小板).
# 内皮脱落暴露 vWF/P-selectin → 血小板聚集粘附, 是真实 CEC 的生理特征,
# z_dip/z_aneu + endo_evidence 已锁定内皮身份, 继续纳入 i_plt 只会错杀真 CEC.
is_not_leuko_noise <- !any_leuko & !i_epi & !i_art & !i_ery & !dominates_plasma

# CEC 良性内皮: 二倍体 + 内皮证据 + 屏蔽白细胞/上皮/伪影/浆细胞底色 + 非双胞
is_cec <- z_dip  & endo_evidence & is_not_leuko_noise & !any_tumor & !is_dbl

# TEC 肿瘤衍生内皮: 非整倍体 + 内皮证据 + 屏蔽白细胞底色 + 非双胞 + 非巨核
# 肿瘤干细胞亲自下场分化为血管内皮，携带恶性核型畸变
is_tec <- z_aneu & endo_evidence & is_not_leuko_noise & !is_dbl & !is_mgk
```

**前置锁未变** — 5 基因物理金标 aMAD 动态锁（§1.2 `burden_endo_gold > dyn_thr_endo_gold`）仍是主门，OR 门只是新增 UCell rank 作为第二证据。

**审计字段 (V12.3 新增，写入 `classification_complete`)**：

| 字段 | 含义 |
| --- | --- |
| `cec_by_burden_only` / `tec_by_burden_only` | 仅物理 burden 通过、UCell rank 未达标的 CEC/TEC 数（OR 门新救援量） |
| `cec_by_ucell_only` / `tec_by_ucell_only`   | 仅 UCell rank 通过、物理 burden 未达标的 CEC/TEC 数（反向救援，低背景场景） |
| `cec_by_both` / `tec_by_both`               | 两路证据都通过的 CEC/TEC 数（最可信子集） |
| `cec_platelet_carried` / `tec_platelet_carried` | 最终 CEC/TEC 中 `i_plt=TRUE` 的细胞数（血小板悖论修复新放行的数量） |

**假阳风险控制（V12.3 版本）** — OR 门放宽看似激进，但被以下前置条件保底：
- `endo_gold_pass` 仍是 5 基因 log-normalized sum 越过 anchor WBC 的 aMAD 上限（n_mads=5 严格档），小 dropout 抬不上去；
- `i_end` 也是本批次 aMAD 动态阈（median + 4σ），ambient 抬高 anchor 的同时抬高阈值；
- 健康对照的血小板大量存在，但 `i_epi / i_str / any_leuko` 绝大部分覆盖，`dominates_plasma` 与 `fatal_trash` 共同兜底。

**[V12.4 补丁 — 非对称正交 CD45 物理剥离锁（只作用于 burden-only 分支）]**

V12.3 基准回归暴露的一处残余 FP：高活性健康样本 (`WBC-20250616-2`, 活率 99.2%) 上 `dyn_thr_endo_gold` 因锚点 MAD≈0 退化至 `min_floor = 0.1`，导致带有 trace 内皮基因捕获的亚阈值白细胞（`any_leuko=FALSE` 但仍有造血转录残迹）越线，产生 28 / 29 的 burden-only FP。任何阈值（含 aMAD + min_floor）在健康活性样本上都无法规避这种"地板塌陷"问题。

V12.4 不再在"阈值健康性"上内卷，而是引入**正交维度的物理算力对抗**（§1.2 `dominates_leuko_burden`）——但关键在**非对称地仅应用于 burden-only 分支**：

```R
# V12.4 §3.1 非对称正交 CD45 物理剥离锁 — 绝对算力同级对抗 (零参数反向投票)
# 三基因选择: PTPRC(CD45), CD14, ITGAM(CD11b) — 内皮谱系生物学零表达
# 刻意不含 CD34 (EPC/新生内皮共享) / CXCR4 (炎症内皮可表达) 避免真 CEC 误杀
strict_leuko_genes  <- intersect(c("PTPRC", "CD14", "ITGAM"), rownames(layer_data))
burden_strict_leuko <- Matrix::colSums(log_norm[strict_leuko_genes, , drop = FALSE])
dominates_leuko_burden <- burden_endo_gold > burden_strict_leuko

# V12.4 非对称 endo_evidence: 正交锁只替代 burden-only 一路的 rank 证据
endo_by_both        <- endo_gold_pass &  i_end                              # 两证据齐全, 不需正交锁
endo_by_ucell_only  <- !endo_gold_pass &  i_end                             # rank 证据自洽, 不需正交锁
endo_by_burden_only <-  endo_gold_pass & !i_end & dominates_leuko_burden    # 缺 rank → 用正交锁兜底
endo_evidence       <- endo_by_both | endo_by_ucell_only | endo_by_burden_only

# V12.4 §3.1 CEC / TEC 最终判据
is_cec <- z_dip  & endo_evidence & is_not_leuko_noise & !any_tumor & !is_dbl
is_tec <- z_aneu & endo_evidence & is_not_leuko_noise & !is_dbl & !is_mgk
```

**为何必须非对称（对称应用的失败教训）**：V12.4 首次回归曾采用对称设计 `endo_evidence & dominates_leuko_burden`，结果 `CTC_20260103_1_xingeyuan` 的 CEC 从 133 崩溃到 0。根本原因：高 ambient 样本（xingeyuan 133 CEC 里 92 为 UCell-only）的 ambient CD45 RNA 在 CellBender 去噪后仍有残留，每个液滴都有非零的 `burden_strict_leuko`；而 UCell-only 真 CEC 自身 `burden_endo_gold` 本就低（所以需要 rank 救援），此时 `burden_strict_leuko > burden_endo_gold` 是**ambient 驱动的伪不等式**，并非生物学否定。对称应用会把 rank 证据已足的真 CEC 也一起杀掉，严重违反 SKILL Rule 2（"Keep filtering permissive enough to avoid losing fragile suspicious tumor cells"）。

**三条证据路径的语义分工**：

| 分支 | 通过条件 | 证据性质 | 正交锁角色 |
| --- | --- | --- | --- |
| `endo_by_both` | `endo_gold_pass & i_end` | 物理 burden + UCell rank 双锁 | 不需要（信心最强） |
| `endo_by_ucell_only` | `!endo_gold_pass & i_end` | 仅 UCell rank — 内皮基因在该 cell 内部 rank 排前已直接否决白细胞主导 | **不作用**（数学自洽，避免 ambient 误伤） |
| `endo_by_burden_only` | `endo_gold_pass & !i_end & dominates_leuko_burden` | 仅物理 burden — 缺 rank 证据, 用正交锁作**替代**: 真内皮的 endo 金标 log-norm burden 物理碾压自身 PTPRC/CD14/ITGAM burden | **必须作用** |

**P1 血小板对称（V12.3）继续横贯三路**：`is_not_leuko_noise`（不含 `i_plt`）在 `is_cec / is_tec` 最外层与 `endo_evidence` 同级 AND，三条证据路径都允许真 CEC 合法携带血小板粘附。

**V12.4 的 FP 拦截原理**：N1 高活性健康样本的 FP 来源是 `dyn_thr_endo_gold` 塌陷到 `min_floor=0.1` 后，trace 内皮基因捕获的亚阈值白细胞（`i_end=FALSE` 但 `endo_gold_pass=TRUE`）——正好落在 burden-only 分支。这些细胞同时带着自身的 PTPRC/CD14/ITGAM 身份表达，`burden_strict_leuko > burden_endo_gold`，被正交锁精准否决。而 UCell-only 分支（真 CEC 的主要救援路径）绕过正交锁，在高 ambient 样本里不受 ambient CD45 干扰。

**审计字段 (V12.3 + V12.4 共同写入 `classification_complete`)**：

| 字段 | 版本 | 含义 |
| --- | --- | --- |
| `cec_by_burden_only` / `tec_by_burden_only` | V12.3 | 仅物理 burden 通过、UCell rank 未达标的 CEC/TEC 数（V12.4 起这些细胞必定满足 `dominates_leuko_burden`） |
| `cec_by_ucell_only` / `tec_by_ucell_only`   | V12.3 | 仅 UCell rank 通过、物理 burden 未达标的 CEC/TEC 数（绕过正交锁） |
| `cec_by_both` / `tec_by_both`               | V12.3 | 两路证据都通过的 CEC/TEC 数（最可信子集，绕过正交锁） |
| `cec_platelet_carried` / `tec_platelet_carried` | V12.3 | 最终 CEC/TEC 中 `i_plt=TRUE` 的细胞数 |
| `cec_leuko_burden_vetoed` / `tec_leuko_burden_vetoed` | **V12.4** | burden-only 候选中被 `dominates_leuko_burden` 反向一票否决的细胞数。健康高活性样本上应显著（亚阈值白细胞 FP 被清除），癌症样本上应很小 |
| `strict_leuko_genes` | **V12.4** | V12.4 实际用到的白细胞身份基因清单（默认 `PTPRC, CD14, ITGAM`；若某基因在某批次完全 dropout, `intersect` 会自动剔除） |

**基准面板预期上限** — V12.4 将两个纯健康对照样本（`WBC-20250616-2` / `WBC-20251124-1`）的 CEC `warn` 上限从 V12.3 的 35 收紧回 15 左右。N1 样本的 28 个 burden-only FP 应大部分被正交锁清除，而 xingeyuan 的 92 个 UCell-only 真 CEC + 9 个 both 真 CEC 完整保留。

### 3.2 肿瘤相关成纤维细胞 / 免疫间质亚型 (CAF / CF)

通过势能对抗防线和纤维代谢上限隔离虚高背景噪音，同时确保没有发生骨髓系杂交。

**[V12 补丁: 二倍体基因铁锁]**
真正的循环 CAF 是良性间质来源，核型必须为正常二倍体。如果一个高基质打分的细胞同时呈现非整倍体，它极可能是发生了上皮间质转化 (EMT) 的恶性 CTC 伪装成间质表型——加上 `z_dip` 可将其正确归还给 CTC 通道。同时 `dominates_immune` 扩展纳入 `val_plt`，防止血小板 SPARC 等基质样标记污染。

**[V12.5f 补丁: CAF_Imprint 硬物理锚 — 堵 `percent.structural > 0` 单 UMI 漏洞]**

V12.5e 的 `has_true_stromal_budget = (percent.stroma > aMAD) & (percent.structural > 0)` 里的 `percent.structural > 0` 是硬底线 —— `^COL[1-9]|^DCN|^LUM|^POSTN|^FAP` 中**任一基因 ≥1 UMI** 即过关。在 HeLa spike-in 样本 `WBC-20250725-1` 上暴露了一个结构性 FP：

- 2 个低复杂度细胞（nFeature=846/1308, nCount=1569/3159）仅因 COL1A1=1–2 UMI + ACTA2/VIM/TAGLN 等**泛谱结构蛋白**被 UCell rank 哄抬，就同时通过 `val_caf > aMAD` + `percent.stroma > aMAD` + `percent.structural > 0`。而它们**没有任何一个 CAF 专属鉴别基因**（FAP/PDGFRA/PDGFRB/LUM/DCN/POSTN 全 0），是典型的 rank-based artifact。
- 4 个健康对照（WBC-20251014-1/-20250616-2/-20251124-1 和 A549 spike-in）caf_total=0 保持，但缺少对"基质底噪飘到健康 WBC 细胞"的硬保护。

V12.5f 铸造 `has_caf_imprint` 作为第五道硬物理锚（与现有 4 判据正交叠加），以 skill 规则 1/10 对齐的方式封死该漏洞：

```R
# [V12.5f §3.2.1 新增] CAF 专属物理锚: percent.caf_specific = 专属基因 UMI 占比
# 基因 (config.identity_axes.CAF_Imprint, 方案 E / set B):
#   DCN / LUM / POSTN / PDGFRA / PDGFRB / THY1
#   - 剔除通用间充质 (COL[1-9]/ACTA2/VIM/TAGLN: 低复杂度细胞易 rank 哄抬)
#   - 剔除血系交叉 FAP (activated T/NK) 与 MMP2 (neutrophil/endothelial)
#   - 保留 THY1 (外周血 anchor 仍 median=0/MAD=0, 救回 high-UMI 真 CAF
#     如 CTC-20260101-1#4 THY1=5 UMI 单锚)
percent.caf_specific <- 100 * sum(counts[CAF_Imprint_genes,]) / nCount_RNA

# anchor-derived aMAD 动态天花板 (非硬编码数字, skill 规则 1 合规)
dyn_thr_caf_imprint <- get_dynamic_threshold(
    percent.caf_specific, anchor_mask,
    n_mads = 5,   # strict: CAF FP 代价高于 FN
    min_floor = 0 # 允许 anchor 完全无 imprint, 天花板退化为 0
)

# 严格不等式 > dyn_thr: 当 anchor 底噪 = 0 (健康 WBC 不表达 CAF 专属基因),
# 天花板 = 0, 只有 percent.caf_specific > 0 的细胞过关 → 自动拒掉专属
# 基因全 0 的 HeLa 型 FP (它们的 pct = 0 = 天花板, 严格不等式 0>0=FALSE)
has_caf_imprint <- percent.caf_specific > dyn_thr_caf_imprint
```

**合规性对齐**：

| skill 规则 | has_caf_imprint 合规方式 |
|---|---|
| 规则 1 (禁硬编码生物学阈) | 全 within-run anchor-aMAD, 无硬编码数字 |
| 规则 2 (permissive filtering, 保弱恶) | dropout 鲁棒: 高 UMI 真 CAF (p≈0.5) 6 基因全 dropout 概率 0.5⁶ ≈ 1.6% |
| 规则 10 (禁少量单基因定身份) | 6 基因物理 burden, 非单基因触发 (附 L2 `caf_imprint_single_gene_trigger` 监控单锚点占比) |

```R
# [前置] 基质 burden aMAD 动态锁 (V12.2 - 替代 percent.stroma > 0.5 硬编码, 定义见 §1.2)
dyn_thr_stroma_burden   <- get_dynamic_threshold(percent.stroma, anchor_mask, n_mads = 5, min_floor = 0.5)
has_true_stromal_budget <- (percent.stroma > dyn_thr_stroma_burden) & (percent.structural > 0)

# [前置] 柔性形变骨架动态阈 (CF / mCTC 共用)
dyn_thr_plastic <- get_dynamic_threshold(percent.plastic, anchor_mask)

# [前置] 势能对抗: val_caf 必须碾压全免疫谱系(含血小板), 防止 SPARC 样标记污染
dominates_immune <- (val_caf > pmax(val_mye, val_lym, val_neu, val_plt))

# V12.5f 循环纤维细胞 (CF): 同步加 has_caf_imprint 防 percent.structural 单 UMI 碰瓷
is_cf <- i_caf_core & has_hema_imprint & dominates_immune &
         has_caf_imprint &
         (percent.plastic > dyn_thr_plastic) & !i_epi

# V12.5f CAF 肿瘤相关成纤维细胞 (二倍体铁锁 + V12.5f 专属硬物理锚):
#   二倍体 + CAF 核基因组 + 势能碾压免疫 + 真实基质 burden +
#   + has_caf_imprint (V12.5f 新增硬锚) + 非双胞 + 非致命伪影
# 双保险: has_true_stromal_budget 保留做老判据, has_caf_imprint 堵单 UMI 碰瓷漏洞
is_caf <- z_dip & i_caf_core & dominates_immune & has_true_stromal_budget &
          has_caf_imprint &
          !is_dbl & !fatal_trash
```

**V12.5f 预期 benchmark 影响**（来自诊断探针, `/tmp/p2_caf_probe_v3.R`）：

| 样本 | V12.5e caf_total | V12.5f 预期 caf_total | 细节 |
|---|---|---|---|
| CTC-20260101-1 | 6 | **5** | 剔除 1 个低复杂度 artifact (nFeature=644, 专属基因全 0) |
| WBC-20250725-1 (HeLa spike) | 2 | **0** | FP 彻底封死 (两细胞 pct=0, 严格 > 0 天花板 false) |
| 其余 4 样本 | 0 | **0** | 不变 |

**L2 诊断审计字段**（V12.5f 新增, 写入 `strategy_audit` 的 `classification_complete`）：

| 字段 | 语义 | 监控阈值 |
|---|---|---|
| `dyn_thr_caf_imprint` | 本批次 anchor-aMAD 天花板 (%) | 期望 = 0 (健康 anchor 不表达 CAF 专属基因) |
| `caf_imprint_positive_total` | has_caf_imprint=TRUE 细胞总数 | 未来若 >> n_caf，需关注 anchor 质量 |
| `caf_imprint_dist_k` (k=0..6) | 每细胞中 imprint 基因 > 0 的基因数分布 | 绝大部分细胞应在 k=0 |
| `caf_imprint_single_gene_trigger` | 仅 1 基因触发 has_caf_imprint 的细胞数 | 高占比 → 升级 L3 剔除 THY1 或 L4 多基因 burden 底线 |
| `caf_single_gene_trigger_in_caf` | 最终 is_caf=TRUE 且仅 1 基因触发的细胞数 | **核心警报**: >0 时需人工核实单锚点 |

### 3.3 巨噬/粒细胞介导的肿瘤融合复合体 (CAML) / 早期免疫包裹簇

由健康二倍体巨噬细胞非特异性接触、吞噬了肿瘤上皮碎片形成的循环复合体巨型细胞。V12.5 起改用正交界碑 — 要求物理双胞 AND 上皮独立破限 AND 髓/粒系独立破限，彻底避开几何乘数陷阱。

```R
# V12.5: 二倍体 + 物理双胞 + 上皮独立破 aMAD + 髓/粒系任一独立破 aMAD
is_caml <- z_dip & (is_chimera_epi_mye | is_chimera_epi_neu)
# 等价展开: z_dip & is_dbl & i_epi & (i_mye | i_neu)
```

**为何不再需要嵌合越墙比较** — V11 几何嵌合指数需要单独的 `dyn_thr_chimeric` 噪音墙区分"真实嵌合"与"ambient 伪嵌合"，因为 `sqrt(val_epi × val_immune)` 无法自带阈值。V12.5 改用 `i_epi & i_mye` 的布尔 AND 后，两系各自的 aMAD 天花板已经分别消化 ambient 底噪：ambient `val_epi << dyn_thr_epi` → `i_epi = FALSE`；同理 ambient `val_mye` 达不到 `dyn_thr_mye`。两系各自独立破限 AND 后，剩下的只能是生物学上真实存在的跨谱系融合。

### 3.4 血小板-白细胞聚集体 (PLA) 炎性双胞分离

**[V12 新增: 炎性双胞显式命名 — 防止冒充 CAML]**
血小板-白细胞聚集体 (Platelet-Leuko Aggregate, PLA) 是血栓炎性反应的物理产物，不是肿瘤。其特征是：二倍体核型 + 双胞标签 + 血小板信号 + 至少一种免疫谱系。如果把 PLA 默认丢进 "Technical Doublet (Discard)" 桶，会掩盖炎症 / 血栓信号；如果任其进入 CAML 通道，又会混淆巨噬吞噬融合体的生物学含义。

V12 为 PLA 设立独立门控，判据比 CAML 更松（不要求嵌合越墙），但被下游所有恶性稀有细胞通道严格排除：

```R
# V12.5 PLA: 二倍体 + 物理双胞 + 血小板独立破限 + 任一白细胞独立破限 (与 CAML 互斥)
#   生物学: 血小板-白细胞形成的炎性聚集, 血栓形成标志物, 与 CAML 吞噬融合体不同
is_pla <- z_dip & is_chimera_pla_leuko & !is_caml
# 等价展开: z_dip & is_dbl & i_plt & (i_mye | i_lym | i_neu | i_plasma) & !is_caml
```

PLA 与 CAML 的边界 (V12.5)：

- **CAML** 要求 `i_epi=TRUE`（上皮独立破 aMAD 天花板）AND `i_mye | i_neu`；PLA 没有上皮要求。
- **CAML** 不要求血小板；PLA 必须 `i_plt=TRUE`。
- V12.5 起通过显式的 `!is_caml` 硬互斥，不再依赖 Final_Subtype 赋值顺序覆盖（若一个双胞同时满足两者，CAML 是更强的生物学断言，优先命名为 CAML）。

PLA 独立纳入 `rare_mask`（供下游图表单独计数）和 `v_pla`（供临床报告区分炎性 vs 肿瘤源双胞），也在 Page 1 PDF 报告里有独立桶，避免与 CAML 混在一个颜色里。

### 3.5 恶性循环杂交细胞 / 肿瘤-免疫簇 (CHC / TIC) — V12.5c 双支构架

核心染色体已经发生恶性非整倍体畸变，但在转录特征上与白细胞发生深度破限共振交融的怪物群体。V12.5b 以 "嵌合正交界碑 + hema_imprint + winner-takes-all" 统一架构处理双胞侧，V12.5c 进一步引入**单体 (post-fusion) 分支**完成学术对齐。

**学术锚点（V12.5c 动机）**：文献定义的 Circulating Hybrid Cell (Sutton/Kerbel et al.) 本质是**tumor-leukocyte 融合完成后的单核杂交细胞** — 细胞核 aneuploid（来自肿瘤母本），同时保留上皮和免疫 marker（双母本印记），在循环血中以**单体**形式出现。V12.5b 的 `is_chc` 要求 `is_dbl`，严格讲只覆盖了 "pre-fusion / 共包裹" 双胞中间态，把真正的 post-fusion 主流 CHC 丢到 §3.8 免疫护城河拦截。V12.5c 对称新增单体分支，与双胞分支并列构成完整的 "融合全生命周期" 描述。

```R
# ======== 双胞分支 (V12.5b 保留, pre-fusion 共包裹态) ========
chimera_epi_hema_core <- is_dbl & i_epi_chimera & has_hema_imprint
is_chimera_epi_mye <- chimera_epi_hema_core & (v$mye >= v$neu) & (v$mye >= v$lym)
is_chimera_epi_neu <- chimera_epi_hema_core & (v$neu >  v$mye) & (v$neu >= v$lym)
is_chimera_epi_lym <- chimera_epi_hema_core & (v$lym >  v$mye) & (v$lym >  v$neu)
is_chc_double <- z_aneu & (is_chimera_epi_mye | is_chimera_epi_neu)
is_tic_double <- z_aneu & is_chimera_epi_lym

# ======== 单体分支 (V12.5c 新增, post-fusion 融合完成态) ========
# 四重护栏完整对齐 §3.8 护城河拦截空间, 确保救援的是 "aneuploid + 免疫印记
# 单体" 而非白血病/淋巴瘤伪影:
#   - z_aneu           : 非整倍体 (融合自肿瘤母本)
#   - !is_dbl          : 物理单核 (post-fusion / 原生 hybrid)
#   - i_epi_chimera    : 上皮弱档 (n_mads=2) 破限 — 保留融合来源的上皮 marker
#                        关键: 用此判据区分真 CHC vs BCR/TCR 克隆扩增伪 z_aneu
#                        (白血病细胞 val_epi≈0, 永远无法破 i_epi_chimera)
#   - has_hema_imprint : 5 基因 UCell (PTPRC/CD34/CD14/ITGAM/CXCR4) > 0,
#                        保留白细胞母本的造血印记 (基因清单由
#                        run_config.yaml:identity_axes.Hema_Imprint 定义;
#                        CD34/CXCR4 的特异性风险由诊断审计 §5.1 追踪)
#   - any_leuko        : strict 档 (n_mads=5) 至少一免疫谱系破限 — 与 §3.8
#                        护城河拦截空间严格对齐, 确保救的正是被护城河丢弃的
#                        aneuploid 免疫候选子集
chimera_epi_hema_single_core <- z_aneu & !is_dbl & i_epi_chimera &
                                has_hema_imprint & any_leuko & !fatal_trash

is_chc_single <- chimera_epi_hema_single_core & (pmax(v$mye, v$neu) >= v$lym)
is_tic_single <- chimera_epi_hema_single_core & (v$lym > pmax(v$mye, v$neu))

# ======== 合并 ========
is_chc <- is_chc_double | is_chc_single
is_tic <- (is_tic_double | is_tic_single) & !is_chc
```

**几何陷阱 / FP 防护自检**：

| 候选场景 | i_epi_chimera | has_hema_imprint | any_leuko | 结论 |
| --- | --- | --- | --- | --- |
| A549 纯单体 CTC | TRUE | **FALSE** | FALSE | `is_ctc_base` 通过, 不进 CHC ✓ |
| 白血病伪 z_aneu (BCR/TCR) | **FALSE** (val_epi≈0) | TRUE | TRUE | 仍被 §3.8 拦截 ✓ |
| 浆细胞瘤伪 z_aneu | FALSE | FALSE/TRUE | TRUE | 仍被 §3.8 拦截 ✓ |
| **真 post-fusion CHC 单体** | TRUE | TRUE | TRUE | `is_chc_single` 救出 ✓ |

**空间互斥保证**：`is_ctc_base` 要求 `!any_leuko`（strict 档全 FALSE），`is_chc_single` 要求 `any_leuko`（strict 档至少一破限），两者 Boolean 完全互斥，无抢票风险。

**互斥拓扑 (V12.5c)**：

- CAML / CHC 的双胞分支均定义为 `(is_chimera_epi_mye | is_chimera_epi_neu)`，区别只在 `z_dip` vs `z_aneu`（CNV 状态排他）；PLA 进一步由 `!is_caml` 硬互斥。
- CAML / PLA 仅保留双胞分支（学术定义 CAML 本就是"巨噬吞噬上皮碎片"的双核/多核形态，单体缺乏语义支撑）。
- TIC 通过 `!is_chc` 硬互斥防止与 CHC 串频（若单体或双胞同时在髓/粒和淋巴两条通道破限，winner-takes-all 方向分辨已在 core 层完成 mye/neu vs lym 的排他）。
- `is_chc_single` 额外 `!fatal_trash` 护栏（双胞分支天然受 `chimera_epi_hema_core` 继承保护）。

### 3.6 纯正恶性实体分层 (CTC / CTM / mCTC) 彻底解构异质性

**[V12 补丁: CTC 异质性解构 + 巨核细胞拦截]**
V11 只有一个笼统的 `is_ctc`，无法区分裸露 CTC、血小板铠甲 CTC、肿瘤微栓子和纯间质化 CTC。V12 将其拆解为 4 个临床亚型，并增加巨核细胞 (MGK) 拦截防止其污染 CTC 池。

```R
# [前置] 健康白细胞的"物理转录容量极限" (用于巨核细胞识别)
dyn_thr_capacity <- get_dynamic_threshold(nFeature_RNA, anchor_mask, n_mads = 5)

# 3.5.0 巨核细胞拦截 (Megakaryocyte Bomb Defusal)
# 多倍体巨核细胞转录量极高且血小板标记主导——必须在 CTC 之前拦截
dominates_plt <- (val_plt > pmax(val_mye, val_lym, val_neu, val_epi))
is_mgk <- (val_plt > dyn_thr_plt) & dominates_plt &
           (nFeature_RNA > dyn_thr_capacity) &
           (val_epi <= dyn_thr_epi) & !fatal_trash

# V12.5 §3.6.1 经典上皮型 CTC: 非整倍体 + 上皮主导 + 物理单体 + 白细胞零破限 + 非巨核
# V12.5: 拆除 (Chimeric_Max <= dyn_thr_chimeric) 排他锁 — 几何乘数陷阱会误杀干净样本
# 上的真 CTC (A549 126 例 unresolved 案例); 物理单体 (!is_dbl) 配合 !any_leuko 保障纯洁.
# 纯正 A549 ambient 髓系底噪 val_mye << dyn_thr_mye → i_mye 恒 FALSE → 绝不会进 any_leuko.
is_ctc_base <- z_aneu & (val_epi > dyn_thr_epi) & !is_dbl & !any_leuko &
               !fatal_trash & !is_mgk

# 裸 CTC (Naked): 纯净无血小板粘附
is_naked_ctc   <- is_ctc_base & (val_plt <= dyn_thr_plt)
# 铠甲 CTC (Platelet-Cloaked): 血小板包裹的免疫逃逸态
is_cloaked_ctc <- is_ctc_base & (val_plt > dyn_thr_plt)

# V12.5 §3.6.2 循环肿瘤微栓子 (CTM): 同源恶性多胞胎 (恶性双胞 + 白细胞零破限)
# V12.5: is_dbl + z_aneu 刻画"恶性多胞胎", !any_leuko 保障非跨界融合; 无需嵌合冰点.
# V12.5d §3.6.2 绝缘墙: 真 CHC 双胞的免疫轴被上皮稀释后 any_leuko=FALSE, 物理落入
# CTM 的 (z_aneu & is_dbl & i_epi & !any_leuko) 同构空间. 由于 Final_Subtype 优先级
# last-wins 序 CHC(619) < CTM(626), 若不显式互斥, 真 CHC 双胞会被 CTM 静默覆盖
# (silent overwrite). 新增 !chimera_epi_hema_core 显式隔离, 对纯恶性 CTM
# (has_hema_imprint=FALSE) 零影响.
# V12.7 升级: !any_leuko → !any_hema_moat (双层免疫神盾; 对称防御 ambient fog 双胞)
is_ctm <- z_aneu & (val_epi > dyn_thr_epi) & is_dbl & !any_hema_moat &
          !chimera_epi_hema_core &
          !fatal_trash & !is_mgk

# 3.5.3 纯间质化 CTC (mCTC - Mesenchymal CTC)
# 彻底褪去上皮外衣：上皮静默 + 白细胞静默 + 骨架极度形变 + 恶性核型
# V12.5 语义: 使用 !any_leuko 而非 !any_blood (允许 mCTC 合法携带血小板铠甲)
# V12.7 升级: !any_leuko → !any_hema_moat (双层免疫神盾)
# 物理原因: mCTC 只靠 z_aneu + percent.plastic 锚定, 无 i_epi 二级硬锚, 是最薄弱的
# 恶性通道; 升级到 has_hema_imprint 层锁住基线以下本尊白细胞伪 z_aneu. has_hema_imprint
# 刻意不含血小板基因, 血小板铠甲豁免权完整继承.
is_mctc <- z_aneu & (val_epi <= dyn_thr_epi) & !any_hema_moat &
           (percent.plastic > get_dynamic_threshold(percent.plastic, anchor_mask, n_mads = 4)) &
           !is_dbl & !is_mgk & !fatal_trash

# 伞变量：严格 4 亚型 (V12.1 起不再并入未定类, 未定类见 §3.8)
is_ctc <- is_naked_ctc | is_cloaked_ctc | is_ctm | is_mctc
```

### 3.7 髓系来源抑制性细胞 (MDSC - Myeloid-derived Suppressor Cell)
在二倍体健康免疫（髓系/粒细胞）背景中，呈现出强烈的病态炎症/调节抑制特征。

```R
# 1. 安全提取基因集 (使用 intersect/grep 防止个别基因在某批次完全未表达导致底层报错)
suppress_genes <- intersect(c("TGFB1", "IL10", "ARG1", "VEGFA", "IDO1"), rownames(counts))
inflam_genes   <- intersect(c("TNF", "IL1B", "CXCL8", "CCL2", "IFNG"), rownames(counts))
hla_genes      <- grep("^HLA-DR|^HLA-DQ|^HLA-DP", rownames(counts), value = TRUE)

# 2. 评估抑制派、促炎派及抗原递呈的绝对资源算力 (drop = FALSE 保证即使只有1个基因也能正常求和)
burden_suppress  <- Matrix::colSums(counts[suppress_genes, , drop = FALSE])
burden_inflam    <- Matrix::colSums(counts[inflam_genes, , drop = FALSE])
HLA_presentation <- Matrix::colSums(counts[hla_genes, , drop = FALSE])

# 3. 【彻底告别硬编码！】计算纯净白细胞生态位中的“生理性抑制算力天花板”
# (如果 anchor_mask 是极其干净的 0，get_dynamic_threshold 底层自带的 min_floor 会完美托底)
dyn_thr_suppress <- get_dynamic_threshold(burden_suppress, anchor_mask, n_mads = 3)

# 4. MDSC 基座判定：抑制天平内部倾斜 + 外部突破患者专属抑制底噪极限
is_mdsc_base <- z_dip & 
                ((val_mye > dyn_thr_mye) | (val_neu > dyn_thr_neu)) & 
                (burden_suppress > burden_inflam) & 
                (burden_suppress > dyn_thr_suppress) & 
                !dominates_plasma

# 5. 细分子类：使用“谱系相对势能对抗”彻底替代危险的单基因硬卡 (Counts > 0)

# 单核细胞型 MDSC (M-MDSC)：
# 底层骨架势能属于单核/髓系主导 (val_mye 碾压 val_neu，免除 CD14 Dropout)
# 且抗原递呈能力被自身的抑制配额强行压制
is_m_mdsc <- is_mdsc_base & (val_mye > val_neu) & (burden_suppress > HLA_presentation) 

# 多形核型 MDSC (PMN-MDSC)：
# 底层骨架势能属于粒细胞系反向主导 (val_neu 逆向碾压 val_mye)
is_pmn_mdsc <- is_mdsc_base & (val_neu > val_mye) & !is_m_mdsc
```

### 3.8 终极底网: CNV+ 未定类肿瘤样细胞

**[V12 补丁: 对抗“未定类被静默吞掉”]**
有一类细胞在基因组层面已经被 InferCNV → GMM → SCEVAN 反复确认可疑，但转录组上又不足以支撑“经典 CTC / mCTC / TEC / CAML / CAF”等更强生物学命名。如果把这部分细胞直接命名为“休眠干样 CTC”，会把“命名保守”误写成“生物学结论”；如果完全丢弃，又会掩盖健康对照中的假阳性风险。

因此，V12 将这类细胞保留为**CNV+ 未定类肿瘤样细胞**。这个标签只表达两层含义：
1. 基因组上已被判为肿瘤样或高度可疑；
2. 终态谱系门控尚不足以支持更具体命名。

它不是“休眠”“干样”“终将复发”的直接证明，而是一个需要在 spike-in、健康对照和患者样本之间继续审阅的保守审计桶。

**[V12.1 修订: 免疫受体护城河 + 切断 CTC 伞变量污染]**

V12 原始规则存在两处结构性漏洞，在 V12.1 中同时修复：

1. **BCR/TCR 克隆重排被 InferCNV 误读为 `z_aneu`**：免疫球蛋白/T 细胞受体基因座在成熟 B/T 细胞中会经历大规模 V(D)J 重排，InferCNV 的表达残差窗常把这种局部波动读作染色体片段畸变。健康老年人或重症感染患者的 T/B 克隆扩增群最容易被此陷阱捕获。原规则只要求 `!already_classified`，此类假阳性会直接落入未定类桶。V12.1 增加三层护城河：`!any_leuko`（挡 BCR/TCR 克隆重排伪 z_aneu）、`!i_art`（挡 KRT10 皮肤伪影残余）、`!i_ery`（挡血红蛋白环境 RNA 假性畸变）。因为同时要求 `!already_classified`，真正的免疫-肿瘤杂交（CAML/CHC/TIC/PLA/CF/MDSC）已被各自命名门控领走，护城河不会误伤它们。

2. **`is_ctc <- is_ctc \| is_unresolved_tumor` 伞变量污染**：原代码把未定类细胞并入 `is_ctc` 以“防止静默消失”，但静默消失的真正防线是 `Final_Subtype` / `rare_mask` / `Classification_Audit` / return 字段（均已独立携带 `is_unresolved_tumor`）。union 反而把基因组可疑但谱系未定的细胞强行塞进 CTC 总数，并污染下游所有 `is_ctc` 消费点（检出率、FACS 散点、CNV overlay、细胞类型标签、SCEVAN 交叉验证等）。V12.1 彻底切断此污染。

同时将护城河拦截细胞数（`unresolved_guard_trimmed`）写入 `_strategy_audit/classification_complete`，作为健康对照标定的核心信号：若该值在健康对照样本中异常高，提示本批次 InferCNV 对 BCR/TCR 重排的误判率上升，需要回查参考基因组掩码或样本质量。

```R
# 汇总所有已被上游门控捕获的身份
already_classified <- is_ctc | is_ctm | is_mctc | is_tec | is_chc | is_tic | is_caml |
                      is_caf | is_cf | is_cec | is_mgk | is_pla | is_mdsc_base

# V12.7 双层免疫神盾 (any_hema_moat) — 见 §3.8.1
guard_base <- z_aneu & !already_classified & !is_dbl & !fatal_trash & !i_art & !i_ery
unresolved_guard_trimmed_by_any_leuko    <- sum(guard_base &  any_leuko,                    na.rm = TRUE)
unresolved_guard_trimmed_by_hema_imprint <- sum(guard_base & !any_leuko & has_hema_imprint, na.rm = TRUE)
unresolved_guard_trimmed <- sum(guard_base & any_hema_moat, na.rm = TRUE)  # 合集 (向后兼容)

# V12.7 CNV+ 未定类肿瘤样细胞:
# 非整倍体 + 未被任何命名门控认领 + 双层免疫神盾 + 非双胞 + 非致命垃圾
is_unresolved_tumor <- z_aneu & !already_classified &
                      !any_hema_moat & !i_art & !i_ery &
                      !is_dbl & !fatal_trash

# V12.1: 未定类不再并入 CTC 伞变量；v_ctc 严格限定 4 亚型
# is_ctc 保持为 is_naked_ctc | is_cloaked_ctc | is_ctm | is_mctc (见 §3.6)
```

### 3.8.1 V12.7 双层免疫神盾 — 精准分治部署 (Precision Partition)

**P3 触发场景**: `CTC_20260103_1_xingeyuan` 自 V12.5a 以来 `unresolved_tumor_total=57` 稳定超 warn 上限 50。探针 (`/tmp/p3_unresolved_probe.R`) 确认这 57 个细胞全部为中性粒细胞（`val_neu` 平均 0.85, 100% 阳性; `has_hema_imprint` 93% 阳性），但 `any_leuko=FALSE` 对所有 57 个 (0/57) — 完美踩中 **strict-aMAD 反向陷阱**: 当 anchor_mask 主要由髓/粒/淋组成时, 真实中性粒/静息 T 的 UCell 分布中位常常 ≤ anchor 中位, 导致 strict aMAD 阈值对本尊白细胞**失效**.

**物理防线**: 引入 `has_hema_imprint` (UCell_Identity_Hema_Imprint > 0) 作为**第二层 winner-takes-all 物理势能防线**. 它不依赖 anchor 中位, 反而锁住基线以下的本尊白细胞 (5 基因 PTPRC/CD34/CD14/ITGAM/CXCR4 任一阳性即触发).

**合集**:
```R
any_hema_moat <- any_leuko | has_hema_imprint
```

**精准分治原则 (为什么不全局铺开)**: `has_hema_imprint` 的副作用是**真 CTC/CEC 在高雾霾微孔样本里也会 `has_hema=TRUE`** (xingeyuan `has_hema∩ctc=9/11`, `has_hema∩cec=101/101`). 若将 `!any_leuko` 全局替换为 `!any_hema_moat`, 将在当前 6-sample bench 造成 **-141 FN** (24 真 CTC + 117 CEC). 因此按 **"通道是否有独立第二锚"** 分治:

| 通道 | 独立第二锚 | V12.7 决策 | 当前 bench delta | 理由 |
|---|---|---|---|---|
| `is_ctc_base` | ✓ `i_epi` strict-aMAD | **保留** `!any_leuko` | 0 | val_epi 独立破限阻挡中性粒(v$epi≈0); 升级会 FN 24 真 CTC |
| `is_ctm` | ✓ `i_epi` + `is_dbl` | **升级** `!any_hema_moat` | 0 | 对称防御, 未来雾霾双胞防护 |
| `is_mctc` | ✗ 仅 z_aneu + plastic | **升级** `!any_hema_moat` | 0 | 最薄弱恶性通道, 结构性必须 |
| `is_unresolved_tumor` | ✗ 无任何锚 | **升级** `!any_hema_moat` | **-53 FP** (xingeyuan) | P3 核心修复, 零 FN |
| `is_not_leuko_noise` (CEC/TEC) | ✓ `z_dip` 良性基础 | **保留** `!any_leuko` | 0 | CEC 生物学性抓血小板 + 雾霾; 升级全军覆没 |
| `chimera_epi_hema_single_core` | (反向使用 `any_leuko=TRUE`) | **不动** | - | 嵌合识别需 `any_leuko` 正向证据 |

**审计拆分**: 原 `unresolved_guard_trimmed` 被分解为两路:

- `unresolved_guard_trimmed_by_any_leuko` — V12.1 strict-aMAD 层拦截; 高 = 环境 ambient RNA 污染 / 免疫活化碰瓷
- `unresolved_guard_trimmed_by_hema_imprint` — V12.7 winner-takes-all 层拦截; 高 = SCEVAN 粒/淋 z_aneu 幻觉

这两个指标构成**"幻觉与污染监控雷达"** (Dual Radar): 1k+ 队列里, by_any_leuko 爆高 → 批次 ambient 污染升级; by_hema_imprint 爆高 → SCEVAN 算法幻觉升级. 两种故障具备**完全物理独立的根因**, 故必须分开追踪.

**V12.7 6-sample bench 验证** (由 `/tmp/p3_global_aegis_cost.R` 验证):
- xingeyuan: `unresolved_tumor_total` 57 → 4 (解决 P3 warn)
- WBC-20251124-1: 1 → 0  
- 其他 4 样本: 全部 ZERO delta (CTC/CTM/mCTC/CEC/TEC/CAML/CAF/CHC/TIC 逐项字节对齐)

---

### 3.8.2 V12.8 浆细胞基因集源头净化 (Source Purification)

**P5 触发场景**: V12.7 部署后 `CTC-20260101-1` 的 `unresolved_guard_trimmed=82` (全部 `by_any_leuko` 路径) 异常高。逐细胞画像 (`/tmp/p5_*`) 发现这 82 个 `z_aneu=TRUE` 细胞 **100% 同时 `i_plasma=TRUE` 且 `i_epi=TRUE`**, 但其中 80/82 **零 Ig 基因表达**, 仅 SDC1 + XBP1 高表达, 同时强表达上皮 marker (KRT8/KRT18/EPCAM) 和典型肺腺癌 CTC CNV 图谱 — 这是一批被 `any_leuko` 误钉于"浆细胞"耻辱柱的**真正 ER 应激型肺癌 CTC**, 对本样本构成**系统性 33% 漏诊率** (82/169 潜在 CTC)。

**根因**: V12.7 及更早版本的 `identity_axes.Plasma_Cell` 为 `[MZB1, JCHAIN, IGHG1, IGHA1, IGKC, SDC1, XBP1]`, 后两个基因是污染源:

| 基因 | 生物学角色 | 在真浆细胞 | 在 CTC | 污染后果 |
|---|---|---|---|---|
| `SDC1` (CD138) | 细胞表面 syndecan-1, **pan-carcinoma marker** | 蛋白层高, RNA 层 2-5 | 肺腺癌 secretory 亚型 3-8 (与浆细胞重叠) | UCell 共同霸榜 |
| `XBP1` | **UPR 核心转录因子** | 2-6 | ER 应激/分泌型 CTC 5-15 (>浆细胞) | 让应激 CTC 冲上 UCell top rank |

这两个基因让一个表型是 **ER 应激型分泌型 CTC** 的细胞, 在 UCell 排名中冒充浆细胞, 触发 `i_plasma=TRUE → any_leuko=TRUE → 护城河驱逐`。

**为什么不能在下游打补丁 — Ambient Ig Trap 的物理击穿**: 直觉方案 B/C 是在 `any_leuko` 里加一道物理锚 `i_plasma & has_plasma_ig_imprint` (要求 Ig 基因存在), 但外周血/胸水 **环境游离 Ig UMI 典型占比 0.5-3%**。ER 应激 CTC 的 `nCount_RNA` 常达 5-15k, 裹挟游离 `IGHG1/IGKC` UMI 约 50-300 个, `percent.ig_specific` 约 1-2%, **击穿任何 aMAD min_floor** (min_floor 若设到 2%+ 真浆细胞又会漏掉)。下游物理锚无法分辨 "ambient-Ig-污染的应激 CTC" 和 "低 Ig 真浆细胞" — 两者在 ambient 对角线上完全重叠。

**MLOps 铁律**: 当源头被污染时, 必须清理源头, 而非在下游叠加补丁 (否则 `i_plasma` / `val_plasma` 将作为污染变量继续在系统中游荡)。

**落地 (V12.8)**:

```yaml
# configs/run_config.yaml + run_config_full.yaml
Plasma_Cell:
- MZB1      # J-chain 上游 TF, 浆细胞独占
- JCHAIN    # 抗体 J 链, 浆细胞独占
- IGHG1     # IgG 重链, 终末浆细胞独占
- IGHA1     # IgA 重链, 粘膜浆细胞独占
- IGKC      # Ig kappa 轻链, 大部分抗体制造独占
# 删除 SDC1 (CD138, pan-carcinoma + MM 共享)
# 删除 XBP1 (UPR 核心 TF, ER 应激 CTC 假阳)
```

**下游代码零改动**: `R/08_clinical_report.R:244` 的 `i_plasma <- v$plasma > dyn_thr_plasma` 和 `L360` 的 `any_leuko` 合集**保持不变** — 修复完全通过上游 UCell 分数自适应实现 (rank-based 特性 + anchor-aMAD 动态阈)。

**数学零回归保证**: UCell 是 rank-based 打分, 真浆细胞在 5 个抗体流水线独占基因上必然连续霸榜 top-5, 删除 SDC1/XBP1 不仅不降分, 反因噪音剔除而**更加极化**; ER 应激 CTC 失去 SDC1+XBP1 双驱动后 UCell 排名断崖下跌至 dyn_thr_plasma 以下, `i_plasma=FALSE` 恢复正解。

**V12.8 预期 6-sample bench delta**:

| 样本 | 指标 | V12.7 → V12.8 | 解读 |
|---|---|---|---|
| `CTC-20260101-1` | `unresolved_guard_trimmed_by_any_leuko` | 82 → ~0-10 | P5 核心修复 |
| `CTC-20260101-1` | `ctc_total + caml_total + ctm_total` | 净 **+72-82** | 释放应激 CTC 回正确通道 |
| `xingeyuan` | `unresolved_tumor_total` | 4 → 4 | V12.7 固化, 中性粒路径独立 |
| 健康对照 | `plasma_total` | 波动 <5% | 5 独占基因充分覆盖 |
| 健康对照 / spike-in | `ctc_total / caml_total` | **0 → 0** 严格守护 | 不触碰恶性通道阈值 |

**前瞻风险 — 多发性骨髓瘤 (MM) 场景**: SDC1 (CD138+) 是 WHO 对 MM 恶性浆细胞的合法分类锚, 若未来本管线用于 MM 外周血/骨髓样本, 需引入 `Identity_Plasma_Cell_MM` 变体 (重新纳入 SDC1, XBP1 继续弃用) 并按 `disease / target_tumor_type` 元数据做 per-sample gene-set 切换。当前 DLD-chip 只做实体瘤 CTC, 该风险不涉及。

**SKILL 合规性**:
- Rule 1 (no hard-coded biology thresholds): ✓ 本改动仅净化 gene set, 无任何硬阈值
- Rule 10 (no identity from single contamination-prone gene): ✓ 保留的 5 基因均是抗体流水线独占; 原本的 SDC1 + XBP1 恰好违反该条 (pan-carcinoma + UPR 通用)
- Red-team ambient trap refutation: 记录于本节, 也写入 `configs/benchmark_panel.yaml` `strategy_audit` 块

---


## 4. 下游恶性表型深度刨析 (Downstream 12-Hallmark Profiling)

您在 `run_config.yaml` 中精心编排的 12 大癌症标志物（包含 `hypoxia, apoptosis, angiogenesis, glycolysis, emt, proliferation` 等）并没有消失！但在 V12 的架构中，它们的功能发生了一次阶级跃升。

### 4.1 从“作为筛选器”进化为“下游表型鉴定器”
在早期的单细胞研究中，人们常常用 EMT 表达与否来作为判定某个细胞是不是 CTC 的硬性标准。但这在临床上极其危险：大量处于增殖早期、并未发生上皮间质转化的原位脱落 CTC 会因为缺失 EMT 信号而被当作本底误杀。
在 V12 逻辑网中，**身份鉴别（你是谁）和状态表型（你在干什么）被彻底按先后分拆开来**。

1.  **终端鉴别**: 细胞首先必须通过第 2 节里记载的严苛交叉火力网和 SCEVAN 基因组复核，被证实是真正的罕见目标靶点（CTC、CNV+未定类肿瘤样细胞、CAML、TEC 等）。
2.  **十二轴原生剖析 (Terminal State Profiling)**: 一旦靶标细胞通过全部筛查，系统会在 `R/08_clinical_report.R` 模块的后半段加载这些 `cancer_hallmarks`，并直接在 Seurat 底层计算其通路激活富集度。
3.  **临床可视化 (PDF Report)**: 这 12 个维度的动态打分最终会被送入 `Page 2: Biological Hallmarks & Antigen Profiles` 转化为全景热图和浸透率长条图，为您提供针对该名患者特定稀有细胞群的用药和存活态参考靶点。

### 4.2 十二大恶性状态通路矩阵 (The 12 Hallmarks of Cancer)
目前已在系统中硬编码追踪的 12 大通路，涵盖了极度复杂的肿瘤求生、逃逸与转移能力。它们不参与判定“它是谁”，只用来客观丈量“它的危险水平”：

*   **1. 缺氧适应 (Hypoxia)** `HIF1A, VEGFA, SLC2A1, PGK1, LDHA, ENO1, ALDOA`
    *   **临床意义**: 衡量细胞为了在血液极度缺氧的恶劣微环境中存活而启动的窒息抗性。
*   **2. 细胞凋亡 (Apoptosis)** `BAX, CASP3, CASP8, CASP9, FAS, FADD, APAF1`
    *   **临床意义**: 衡量该细胞是被免疫系统击溃正在濒危死亡，还是强硬挺过来了（结合其他增殖信号）。
*   **3. 血管生成驱动 (Angiogenesis)** `VEGFA, VEGFB, VEGFC, FLT1, KDR, ANGPT1, ANGPT2`
    *   **临床意义**: 考察 CTC 在未来“新家”驻扎时，呼叫和引燃毛细血管网络为其输血的潜能。当合并检出 **TEC** (肿瘤衍生内皮细胞) 时，血管生成通路的高激活更进一步证实肿瘤已具备自主构建血管网络的能力，是抗血管生成靶向药（如贝伐珠单抗/雷莫芦单抗）疗效评估的关键联合指标。
*   **4. 糖酵解代谢 (Glycolysis)** `HK2, PGAM1, PKM, ALDOA, GAPDH, LDHA, TPI1`
    *   **临床意义**: 经典的瓦博格效应 (Warburg Effect)，细胞疯狂燃烧糖分，代表极其恶性且不顾一切的能量掠夺。
*   **5. 上皮间质转化转移 (EMT)** `VIM, SNAI1, SNAI2, TWIST1, TWIST2, ZEB1, ZEB2, CDH2`
    *   **临床意义**: 恶性转移的最核心指标。分数越高，说明细胞脱落能力越强，游走转移的“滑板鞋”穿得越好。
*   **6. 增殖与分裂引擎 (Proliferation)** `MKI67, PCNA, TOP2A, CCND1, BIRC5, CDK1, TYMS`
    *   **临床意义**: 如果一个 CTC 的这个分数很高，说明它不是休眠态，而是一个在血液里都在疯狂翻倍的极危炸弹。
*   **7. 免疫逃逸与躲避 (Immune Evasion)** `CD274 (PD-L1), PDCD1LG2, IDO1, TIGIT, HAVCR2, LAG3`
    *   **临床意义**: PD-L1等检查点高光，这类细胞能够让 T 细胞“致盲”，直接指导临床的 PD-1 免疫抑制剂疗法评估。
*   **8. 促瘤炎症环境 (Inflammation)** `IL6, CXCL8, TNF, IL1B, CCL2, PTGS2, CXCL1`
    *   **临床意义**: 招募坏巨噬细胞和 MDSC 来保护自己的护城河信号。
*   **9. 细胞衰老休眠 (Senescence)** `CDKN1A, CDKN2A, GLB1, SERPINE1, TP53`
    *   **临床意义**: 高度衰老的细胞通常是化疗后进入休眠躲避追杀的细胞，它们伺机在几年后复发。
*   **10. DNA损伤修复 (DNA Repair)** `BRCA1, BRCA2, RAD51, ATM, ATR, CHEK1, CHEK2`
    *   **临床意义**: 代表肿瘤极其顽强的自行修补能力，往往预示着对传统放化疗的强对抗耐药性。
*   **11. 干细胞重塑性 (Stemness)** `PROM1, ALDH1A1, POU5F1, NANOG, SOX2, MYC, CD44`
    *   **临床意义**: 揭示这是不是一颗“王牌种子细胞(CSC)”。哪怕只杀漏了一颗高干性细胞，肿瘤都能整建制重组。
*   **12. 组织摧毁与穿透 (Invasion)** `MMP2, MMP9, MMP14, PLAU, PLAUR, CTSB, CTSD`
    *   **临床意义**: 分泌基质金属蛋白酶，代表它撕裂血管壁钻进新器官基质的“物理破坏力”。

通过解耦这 12 大通路，我们能让临床医生立刻看穿：这个被抓住的液态活检 CTC，究竟是快死了，是在转移的路上，还是正在呼叫免疫护卫伞。

### 4.3 AUCell 深度表型分流 (`R/07_run_aucell.R`)
12 Hallmark 负责「危险水平」，AUCell 则负责在 **Observation** 细胞（非参照白细胞）之上做**模块富集度秩排序**，
把下游 CAML / CEC / 皮肤污染 / 巨噬吞噬亚克隆再拆一层。这一步不参与 §3 的身份判定，而是作为临床报告的
「深度表型证据链」：

1. **AUCell 排名构建**：对每个样本的 Observation 细胞一次性构建 `AUCell_buildRankings`，随后对所有
   `gene_sets`（`CAML_Base / Macrophage_Myeloid / Epithelial_Core / Endothelial_CEC / Epidermal_Contam /
   Leukocyte_PBMC`）与 `config$aucell$tumor_subclones` 子克隆基因集分别计算 AUC。
2. **自适应分位门控**：单基线绝对阈值不稳定，改为各模块的 **90 / 95 分位数** 作 sample-specific cutoff，
   保证在不同测序深度、不同富集比例下都能分出富集尾部。
3. **CAML 亚型分叉**：
    * **Classic CAML** = `Macrophage_Myeloid 富集 & Epithelial_Core 富集`
    * **KRT-Independent Tumor-Phagocytic Macrophage** = `Macrophage_Myeloid 富集 & 非上皮 & 任一子克隆
      AUC > 0.01`（巨噬吞噬了“无 KRT 的癌细胞程序”时启动）
4. **CEC / 表皮污染剥离**：CEC 通道会扣除已被判为 CAML 的细胞；`Epidermal_Contam` 模块给 KRT10+ 皮肤污
   染贴上显式标签供下游排除。
5. **亚克隆吞噬 argmax**：对所有 CAML 细胞计算 `tumor_subclones` 里 AUC 最大的模块，推断该巨噬吞入了哪
   一类癌细胞转录程序。
6. **产物**：
    * `processed/<sid>_aucell_identities.csv` — Observation 细胞的 AUCell 身份列
    * `processed/<sid>_CAML_subclones.csv` — CAML 细胞的吞噬主导抗原
    * 这些表随后会被 `R/08_clinical_report.R` 引用，用于 PDF 报告中的 CAML 吞噬饼图与抗原富集视图。

需要强调的是：AUCell 产生的 `Final_Identity` 与 §3 的 `Final_Subtype` **不冲突也不覆盖**。它是一个「表
型证据层」而非「身份判定层」；同一个 CAML 细胞既会在 §3 中被命名为 CAML，也会在 §4.3 中被归入 Classic
/ KRT-Indep 其中之一，并附带最可能的吞噬亚克隆名。

## 5. 附录：目前的优化里程碑 (Appendix: Optimization Milestones)
在我们此前的测试报告中，曾因 **CAF / CF 的 `percent.stroma > 0.5` 遭遇了 `^VIM$` (波形蛋白) 的通用交叉污染。**
因为外周血几乎所有应激的单核巨噬细胞都会海量表达 Vimentin，导致它们容易冲破代谢网漏入 CAF 细胞堆。但在当前 V12 继续沿用的 **双轨制结构工厂补丁（V11 引入）** 中，通过严格分离 `percent.structural` (核心胶原蛋白) 与 `percent.plastic` (动态骨架)，该致命污染源已经被彻底封堵。

### 5.1 运行时审计补充

当前实现会在以下时点自动落 audit（位于 `<out_dir>/_strategy_audit/<sample_id>/strategy_change_audit.{jsonl,md}`）：

- `Python_Phase0 / phase0_start`
- `Python_Phase0 / phase0_complete`
- `M08_ClinicalReport / report_start`
- `M08_ClinicalReport / classification_complete`
- `M08_ClinicalReport / report_complete`
- `M09_PanLeuko / pan_leuko_start`
- `M09_PanLeuko / pan_leuko_metrics`

其中 `classification_complete` 会记录关键动态阈值（如 `dyn_thr_epi`、`dyn_thr_mye`、`dyn_thr_caf`、`dyn_thr_endo_gold`、`dyn_thr_stroma_burden`）和主要稀有细胞检出计数；自 V12.1 起还额外写入 `unresolved_tumor_total` 与 `unresolved_guard_trimmed`，前者是 §3.8 保留下来的 CNV+ 未定类细胞数，后者是被免疫受体护城河（`!any_leuko`）拦截的细胞数——两者一起提供健康对照 / BCR-TCR 误判率的纵向追踪信号。另外 `endo_gold` 子字段（`genes / aggregation / n_mads / min_floor / n_anchor / n_pass`）和 V12.2 新增的 `stroma_burden` 子字段（`n_mads / min_floor / n_anchor / n_pass`）用于后续比较假阳性/假阴性变化时追溯分类边界。

> **V12.5 重要变更**：V11 ~ V12.4 在 `classification_complete` 中写入的 `dyn_thr_chimeric` 字段已**彻底废除**（几何嵌合指数架构同步移除）。历史基准 `history.jsonl` 中遗留的 `dyn_thr_chimeric` 字段仍保留不清理，但 V12.5 起的 delta 对比会显示为 `(removed)`；新的 4 个 V12.5 正交嵌合计数字段见下方 V12.5 补丁说明。

V12.3 补丁（§3.1 内皮 OR 门 + 血小板悖论对称修复）新增以下八个诊断字段到 `classification_complete`：

- `cec_by_burden_only / tec_by_burden_only`：仅 5 基因物理 burden 通过而 UCell rank 未达标的 CEC/TEC 数（即 V12.3 OR 门相对原 AND 门新救援的量）
- `cec_by_ucell_only / tec_by_ucell_only`：仅 UCell rank 通过而物理 burden 未达标的 CEC/TEC 数（反向救援，覆盖 burden 基因 dropout 的场景）
- `cec_by_both / tec_by_both`：两路证据都通过的 CEC/TEC 数（最可信子集）
- `cec_platelet_carried / tec_platelet_carried`：最终 CEC/TEC 中 `i_plt = TRUE` 的细胞数（V12.3 从 `!any_blood` 改为 `!any_leuko` 所新放行的血小板粘附内皮）

这八个字段使基准面板能纵向观测「OR 门新增救援」与「血小板悖论放行」两条独立贡献链条，任何一侧数量异常爆发（如健康对照 `cec_platelet_carried` 飙升）都能被 `scripts/benchmark_summarize.py` 的 deltas 区块捕获。

V12.4 补丁（§3.1 **非对称**正交 CD45 物理剥离锁，仅作用于 burden-only 分支）进一步追加三个字段到 `classification_complete`：

- `cec_leuko_burden_vetoed / tec_leuko_burden_vetoed`：`endo_gold_pass & !i_end`（burden-only 候选）中被 `dominates_leuko_burden` 反向一票否决的细胞数。在高活性健康对照（N1 `dyn_thr_endo_gold` 命中 `min_floor` 的样本）上应显著（数量级与 V12.3 burden-only FP 相当），在高 ambient 癌症样本上应较小（因为 burden-only 分支本身占比小）。
- `strict_leuko_genes`：V12.4 实际用到的白细胞身份基因清单（默认 `PTPRC / CD14 / ITGAM`；若某基因在本批次完全 dropout，`intersect` 自动剔除，审计留痕）。

这三个字段让基准面板的 deltas 区块能纵向监控"正交锁拦截量"本身是否符合预期：健康对照上的拦截量突然归零意味着正交锁失灵（如基因名变更或 dropout），而 xingeyuan 等高 ambient 样本上的 UCell-only 通道（`cec_by_ucell_only` 字段）保留度是判断非对称设计是否工作的关键指标——正交锁**绝不应**消费 UCell-only 细胞。

V12.5 补丁（§3 前置正交界碑替代几何嵌合指数，§3.2 / §3.3 / §3.4 / §3.5 / §3.6 全线拆除 `Chimeric_Max` 锁）同步修改 `classification_complete`：

- **移除** `dyn_thr_chimeric` 字段（V11 几何嵌合指数架构已整体废除）。
- **新增** 4 个正交嵌合布尔标记总数（弱档 aMAD）：
  - `chimera_epi_mye_total`：`is_dbl & i_epi_chimera & i_mye_chimera` 的细胞数（CHC 与 CAML 的上限之和，再由 `z_dip / z_aneu` 二分拆分）
  - `chimera_epi_neu_total`：同上，粒系方向
  - `chimera_epi_lym_total`：`is_dbl & i_epi_chimera & i_lym_chimera` 的细胞数（TIC 的上限，再由 `!is_chc` 硬互斥排除后命名为 TIC）
  - `chimera_pla_leuko_total`：`is_dbl & i_plt_chimera & (i_mye|i_lym|i_neu|i_plasma)_chimera` 的细胞数（PLA 的上限，再由 `!is_caml` 硬互斥排除后命名为 PLA）
- **新增 V12.5b 弱档阈值快照** 便于纵向审计：`mads_chimera`、`dyn_thr_epi_chimera`、`dyn_thr_plt_chimera`。这些值会随本批次 anchor 主分布自适应，基准面板 deltas 区块可以监控阈值是否跨批次剧烈漂移（提示锚点质量不稳）。髓系/粒系/淋巴系方向由于 anchor 本身就是该谱系本体，aMAD 天花板语义不适用，故不记录 chimera 专用阈值，免疫侧直接复用 strict 档 `dyn_thr_mye / dyn_thr_neu / dyn_thr_lym / dyn_thr_plasma`。

这 4 个字段的基准面板预期分布：

| 样本类型 | epi_mye | epi_neu | epi_lym | pla_leuko | 含义 |
| --- | --- | --- | --- | --- | --- |
| 纯健康对照（`WBC-*`） | 接近 0 | 接近 0 | 接近 0 | 接近 0 | 正交 AND 的 aMAD 天花板在本批次 anchor 上零破限 |
| 肺癌患者胸水 / 术后炎症 | 中等 | 中等 | 低 | 中等 | 真 CAML / CHC / PLA 活跃 |
| A549 spike-in 对照 | 近 0 | 近 0 | 近 0 | 近 0 | 物理单体 A549 不应触发任何 is_dbl 嵌合 |
| 重症感染 | 低 | 低 | 低 | 高 | 炎性血栓 PLA 主导 |

任一字段的纵向突变都会被 `scripts/benchmark_summarize.py` 的 deltas 区块捕获。健康对照上 `epi_mye + epi_neu > 0` 是 V12.5 下 CAML FP 的第一预警信号（V12.4 及之前的 `dyn_thr_chimeric` 塌陷 FP 机制已被正交界碑彻底阻断）。

**V12.5c 补丁** 在上述 4 个双胞上限字段之外，**新增 5 个 CHC/TIC 双支构架字段**，用于追踪 post-fusion 单体救援通道的实际召回情况：

| 字段 | 语义 | 纵向监控意义 |
| --- | --- | --- |
| `chimera_epi_hema_single_total` | `z_aneu & !is_dbl & i_epi_chimera & has_hema_imprint & any_leuko & !fatal_trash` 的细胞数（单体嵌合核心上限） | 真 CHC post-fusion 样本上应 > 0；健康对照上应严格为 0 |
| `chc_double_total` | `z_aneu & (is_chimera_epi_mye \| is_chimera_epi_neu)` | V12.5b 双胞分支 CHC 计数（pre-fusion 共包裹） |
| `chc_single_total` | `chimera_epi_hema_single_core & (pmax(mye,neu) >= lym)` | V12.5c 单体分支 CHC 计数（post-fusion 融合完成） |
| `tic_double_total` | `z_aneu & is_chimera_epi_lym & !is_chc` | V12.5b 双胞分支 TIC 计数 |
| `tic_single_total` | `is_tic_single & !is_chc` | V12.5c 单体分支 TIC 计数 |

与 `unresolved_guard_trimmed`（§3.8 免疫护城河拦截量）联动解读：

- 若某样本 `chc_single_total` 上升且 `unresolved_guard_trimmed` 同步下降，说明护城河释放的 z_aneu 单体细胞被 V12.5c 正确归类为 post-fusion CHC（理想情形）。
- 若 `chc_single_total` 上升但 `unresolved_guard_trimmed` 不变，意味着 V12.5c 救的不是护城河里的候选（空间互斥假设失败），需要审查。
- 若健康对照上 `chimera_epi_hema_single_total > 0`，触发 V12.5c 架构告警（正交防护失效，可能 `i_epi_chimera` 弱档崩溃或 `has_hema_imprint` 污染）。

**V12.5d 补丁** 包含两项改动：**(a)** `is_ctm` 通道新增 `!chimera_epi_hema_core` 绝缘墙（修复狙击一 — 真 CHC 双胞被稀释后 `any_leuko=FALSE`、落入 CTM 同构空间导致 silent overwrite 的结构性缺陷）；**(b)** L2 诊断审计字段新增 9 个，用于量化 `has_hema_imprint` 的物理可靠性：

| 字段 | 语义 | 纵向监控意义 |
| --- | --- | --- |
| `hema_imprint_genes_present` | 本批次参与 UCell 评分的 Hema_Imprint 基因（dropout 剔除后） | 健康对照上应 == 配置的全部 5 基因；癌症样本偶有 1-2 基因 dropout |
| `hema_imprint_dist_0 ... _5` | 全样本每细胞在 5 基因中 > 0 的基因数分布（0/1/2/3/4/5） | 分布右偏（3/4/5 主导）= 真 imprint；左偏（1/2 主导）= 雾霾污染 |
| `hema_imprint_positive_total` | `has_hema_imprint == TRUE` 总数（等价于 `hema_imprint_dist_1 + _2 + _3 + _4 + _5`） | 应 ≈ 背景 WBC 数量 |
| `hema_imprint_single_gene_trigger` | 仅 1 基因 > 0 触发的 `has_hema_imprint` 数（雾霾代理） | 占 `hema_imprint_positive_total` 比例 > 10% 时需警惕，考虑升级 L3/L4 |
| `chimera_single_core_single_gene_trigger` | V12.5c `chimera_epi_hema_single_core` 里单基因触发的细胞数（最高危子集） | 若 `chc_single_total > 0` 且此字段 == `chc_single_total`，说明单体 CHC 救援可能是雾霾假阳，触发基因清单重构（L3）或硬核 burden 底线（L4） |
| `hema_single_trigger_global_{PTPRC,CD34,CD14,ITGAM,CXCR4}` | **V12.6 T1 新增** — 按基因拆解 `hema_imprint_single_gene_trigger`：每列表示 "落入单基因触发伞 & 仅该基因 `> 0`" 的细胞数。总和 ≤ `hema_imprint_single_gene_trigger`（有可能小于，因共表达细胞会一次命中多个基因，但分母只计 `n_positive_genes == 1` 的真单基因触发） | **PTPRC/CD14/ITGAM 偏高** = 成熟白细胞真实残留或纯雾霾（符合预期）；**CD34 偏高** = 干祖/内皮共享基因误触发，提示 TEC/CEC 被误挂 Hema_Imprint；**CXCR4 偏高** = 干祖/肿瘤共表达基因误触发，提示 CTC/CTM 被误挂造血印记。CD34 + CXCR4 合计占 `hema_imprint_single_gene_trigger` 比例 > 20% 即为升级 L3 重构信号 |
| `chimera_single_core_single_trigger_{PTPRC,CD34,CD14,ITGAM,CXCR4}` | **V12.6 T1 新增** — 按基因拆解 `chimera_single_core_single_gene_trigger`：核心高危视窗（单体 CHC 救援候选 ∩ 单基因触发） | 任一 CD34 或 CXCR4 分量 `> 0` 即强烈指示 L3（剔除 CD34/CXCR4）或 L4（`burden_strict_hema >= 3`）必须落地。全部 0 = V12.5c 正交防护仍然稳固 |

**Hema_Imprint 基因清单特异性风险**：当前 `identity_axes.Hema_Imprint = [PTPRC, CD34, CD14, ITGAM, CXCR4]`，其中 **CD34** 同时是 TEC/HSC marker、**CXCR4** 在部分肿瘤上皮（含 A549）内源表达，**非成熟白细胞特异**。该风险目前由 V12.5c 四重护栏（`i_epi_chimera` 弱档 + `any_leuko` strict 档 + `!is_dbl` 空间互斥 + `z_aneu`）联合压制，V12.5c 基准实测 HeLa/A549 spike-in 的 `chimera_epi_hema_single_total == 0`。但该联合防护是**偶然性**（依赖 ambient RNA 未单 UMI 沾染到 `val_mye ≥ strict dyn_thr_mye`），V12.5d 的 L2 字段即为"未来触发红线"的监控哨兵。**V12.6 T1** 进一步把单基因触发按 5 个基因拆开审计（零运行时回归，纯数据收集），形成证据链后再决定是否进入 L3（运行时改为 `[PTPRC, CD14, ITGAM, ITGB2, CD68]` — 全部成熟白细胞特异）或 L4（新增 `burden_strict_hema >= 3` 硬核底线）。

**V12.6 T1 落地**（零判据变更、零回归）：

- 运行时逻辑 `has_hema_imprint <- gm("Identity_Hema_Imprint") > 0.0` 保持不变。
- 仅新增 10 个 audit 字段（5 基因 × 2 视角：global + chimera_single_core 子集）进入 `_strategy_audit/classification_complete.json`。
- `scripts/benchmark_summarize.py::_TRACKED_FIELDS` 同步追踪，支持纵向跨 run 回归监控。
- `configs/benchmark_panel.yaml` 为 CD34/CXCR4 分量设置 **warn 级**早期报警阈值：
  - `hema_single_trigger_global_CD34` / `_CXCR4`：健康对照 `max: 0`；癌症样本 `max: 2 warn`（超过即进入下一代 L3 调研）。
  - `chimera_single_core_single_trigger_*`：全部样本 `max: 0`（单体 CHC 救援窗口里一旦出现任何单基因雾霾触发都是红线）。
- 证据收集原则：T1 至少跑 3 个 release 周期（≥ 18 个样本 × 5 基因维度），确认 CD34/CXCR4 纵向分量稳定 0 后，才有资格把 L3/L4 从"未来触发红线"降级为"已关闭风险"。

---

## 6. V12 编年史 (Chronology: V12.0 → V12.8)

本节是 V12 系列全部落地补丁的"一页浏览"。每个子版本对应一次 `git commit`，commit ID 附在标题后便于回溯；`为什么 (Why)` 说明触发该版本的 FN/FP 或架构缺陷，`做了什么 (What)` 是代码落地变更，`验证 (Verify)` 是 6-sample benchmark 的 delta。

> V13 干净基线详见 `docs/rare_cell_strategy_v13.md`。该文件整合 V12.8 终态逻辑, 删除 patch-on-patch 叙事, 适合新读者一次读懂当前运行中的规则。回归测试契约继续由 `docs/benchmark_panel.md` + `configs/benchmark_panel.yaml` 联合约束。

### V12.0 — 初版 aMAD 架构落地 (`318f65c`)

**Why**: V11 遗留大量硬编码 (`score_endo_gold > 0`, `percent.stroma > 0.5`, `val_epi > 0.1`) — 在不同测序深度 / ambient 污染水平下无法自适应, 违反 SKILL Rule 1。CTC 异质性只用单个 `is_ctc` 伞变量表达, 无法区分裸露/铠甲/CTM/mCTC。

**What**:
- §1.1 aMAD 动态引擎落地 (`get_dynamic_threshold(x, anchor_mask, n_mads)`), 全面替代硬编码。
- §1.2 `burden_endo_gold > dyn_thr_endo_gold` 替代 `score_endo_gold > 0`。
- §3 血小板降级 (从 `fatal_trash` 移出) + `any_leuko` 专供 mCTC (血小板铠甲豁免)。
- §3.6 CTC 拆解为 4 亚型 (`is_naked_ctc`, `is_cloaked_ctc`, `is_ctm`, `is_mctc`) + §3.6.0 巨核细胞 (`is_mgk`) 拦截。
- §3.8 CNV+ 未定类肿瘤样细胞显式保留 (对抗"静默吞掉")。
- `dld-scrna-analysis` SKILL 落地为仓库级 AI 契约。

**Verify**: 全量回归通过 (V10/V11 遗留样本在 V12.0 下零新增 FP/FN)。

### V12.1 — §3.8 漏斗修复 + 免疫护城河 (`12d7a54`)

**Why**:
1. InferCNV 对 BCR/TCR 克隆重排误读为 `z_aneu` — 健康老年人 / 重症感染 T/B 克隆扩增被误入未定类桶。
2. `is_ctc <- is_ctc | is_unresolved_tumor` 伞变量污染 — 基因组可疑但谱系未定的细胞被强行塞入 CTC 总数, 污染下游所有 `is_ctc` 消费点。

**What**:
- 新增免疫护城河 `!any_leuko & !i_art & !i_ery`。
- 废除 `is_ctc` 伞变量污染, `v_ctc` 严格限定 4 亚型。
- 新增 `unresolved_guard_trimmed` audit 字段。

**Verify**: 健康对照的 `is_ctc` 计数去污染, 未定类桶独立存在。

### V12.2 — `percent.stroma` aMAD 替代硬编码 (`6ed9d6d`)

**Why**: `percent.stroma > 0.5` 硬编码违反 SKILL Rule 1; 高 ambient 胶原污染样本上会把应激单核误判 CAF。

**What**:
- §1.2 `dyn_thr_stroma_burden = get_dynamic_threshold(percent.stroma, anchor_mask, n_mads=5, min_floor=0.5)`, `has_true_stromal_budget = (percent.stroma > dyn_thr) & (percent.structural > 0)`。
- `min_floor=0.5` 继承原硬编码语义作 anchor 退化保底。

**Verify**: 健康对照 CAF FP 归零, CTC-20260101-1 真 CAF 保留。

### V12.3 — 内皮 OR 门 + 血小板悖论对称修复 (`671c484`)

**Why**: V12.0 `is_cec = endo_gold_pass & i_end` 硬 AND — 在高 ambient 样本上 UCell `val_end` 被背景压扁, 物理证据红利被抵消; 同时 V12.0 `!any_blood` 里的 `i_plt` 把真 CEC 的血小板粘附误杀。典型症状: `CTC_20260103_1_xingeyuan` CEC 2 < 期望下限 5。

**What**:
- `endo_evidence = endo_gold_pass | i_end` (OR 门, 两路互为安全网)。
- `is_not_leuko_noise = !any_leuko & ...` (从 `!any_blood` 降级, 放行血小板粘附)。
- 8 个新增 audit 字段 (`cec_by_burden_only / _ucell_only / _both`, `cec_platelet_carried` + TEC 对称 4 字段)。

**Verify**: xingeyuan CEC 2 → 133, N1 CEC 28 (FP warn), V12.4 将 N1 FP 解决。

### V12.4 — 非对称正交 CD45 物理剥离锁 (`53b29e6`)

**Why**: V12.3 对称实验 (`endo_evidence & dominates_leuko_burden`) 导致 xingeyuan CEC 133→0 崩溃 — ambient CD45 残留在 CellBender 去噪后仍有微量, 对 UCell-only 真 CEC 的 `burden_endo_gold` 低于 `burden_strict_leuko` 是 ambient 驱动的伪不等式。

**What**:
- §1.2 `dominates_leuko_burden = burden_endo_gold > burden_strict_leuko` (`PTPRC/CD14/ITGAM` 3 基因面板, 刻意不含 CD34/CXCR4)。
- §3.1 三条证据路径分治: `endo_by_both` 和 `endo_by_ucell_only` **绕过**正交锁 (避免 ambient 误伤); 仅 `endo_by_burden_only` **必须通过**正交锁 (兜底阈值塌陷 FP)。
- 新增 `cec_leuko_burden_vetoed / tec_leuko_burden_vetoed / strict_leuko_genes` audit。

**Verify**: N1 CEC FP 28 → ~3, xingeyuan UCell-only 真 CEC 完整保留。

### V12.5 系列 — 正交界碑取代几何嵌合指数 (6 个子版本)

**Why (共同)**: V11 ~ V12.4 的 `Chimeric_Max = sqrt(val_epi × val_immune) + bg_doublet_mask + dyn_thr_chimeric` 几何嵌合架构有两类结构性缺陷:

1. **锚点自含偏差**: 真 CAML (z_dip & is_dbl & has_hema_imprint) 本身进入 `bg_doublet_mask`, 在胸水/术后炎症样本上 `dyn_thr_chimeric` 被抬升到 0.89, 真 CAML 全部漏抓 (CTC-20260101-1 CAML=0)。
2. **几何乘数陷阱**: 纯 A549 CTC `sqrt(0.8 × 0.01) = 0.089 > min_floor=0.08`, 126 个顶级 A549 CTC 被打入 unresolved。

#### V12.5a (初版) — 拆除 `Chimeric_Max`

**What**: 废除 `Chimeric_Max / bg_doublet_mask / dyn_thr_chimeric`。改为 `is_caml = z_dip & is_dbl & i_epi & (i_mye | i_neu)` 正交 AND。
**Verify**: A549 126 CTC 救回, 但 `chimera_epi_mye_total = 0` 跨所有样本 — strict 档对稀释 epi 过严。**已弃**。

#### V12.5b 对称/非对称迭代 → `has_hema_imprint` + winner-takes-all (当前正式版, `4c0d2ad`)

**What**:
- epi/plt 弱档 `n_mads=2` (方向正确: anchor 中位 ≈ 0, 破限有意义)。
- mye/neu/lym 方向语义错 (anchor 本身是髓/粒/淋本体, 被吞噬稀释后反而低于 anchor 中位), 改用 `has_hema_imprint = Identity_Hema_Imprint > 0` (winner-takes-all, 物理证据, 不依赖阈值)。
- 方向分辨 winner-takes-all (`val_mye / val_neu / val_lym` 谁最大归谁)。
- 新增 4 个 chimera 总量 audit + `dyn_thr_epi_chimera / dyn_thr_plt_chimera / mads_chimera`。

**Verify**: CTC-20260101-1 CAML 31 (V12.4 下 0), xingeyuan CAML 14 (V12.4 下 28 锚点污染), A549 CTC=126 保留。

#### V12.5c — §3.5 CHC/TIC 单体 (post-fusion) 分支 (`c957653`)

**Why**: 文献 CHC (Sutton/Kerbel et al.) 定义是 **tumor-leukocyte 融合完成后的单核杂交细胞**, V12.5b 的 `is_chc` 只覆盖 pre-fusion 双胞。真正 post-fusion 主流 CHC 被 §3.8 护城河拦截。

**What**:
- 新增 `chimera_epi_hema_single_core = z_aneu & !is_dbl & i_epi_chimera & has_hema_imprint & any_leuko & !fatal_trash` (四重护栏与 §3.8 互斥空间对齐)。
- `is_chc = is_chc_double | is_chc_single`, `is_tic` 同步双支。
- 新增 5 个 CHC/TIC 双支 audit 字段。

**Verify**: CTC-20260101-1 `chc_single=2` (V12.5c 诞生), 其余样本 0 (健康对照零回归)。

#### V12.5d — §3.6.2 CTM 绝缘墙 + L2 诊断审计 (`a0f05b8`)

**Why**: 真 CHC 双胞的免疫轴被上皮稀释后 `any_leuko=FALSE`, 物理落入 CTM 同构空间 `(z_aneu & is_dbl & i_epi & !any_leuko)`。Final_Subtype 优先级 CHC(619) < CTM(626) 导致 silent overwrite。

**What**:
- `is_ctm <- ... & !chimera_epi_hema_core` 显式互斥 (对纯恶性 CTM 零影响, `has_hema_imprint=FALSE`)。
- 9 个 L2 `hema_imprint_*` audit 字段 (`dist_0..5`, `single_gene_trigger`, etc.)。

**Verify**: 零回归, 2 个 CHC 双胞不再被 CTM silent overwrite。

#### V12.5e — config hygiene + CHC expectation 升级 (`5bf416c`)

**What**:
- 暴露 `thresholds.amad.chimera_n_mads` (V12.5b 起代码已读但未在 config 声明)。
- CTC-20260101-1 `chc_total` 从 warn 升级为 expected `{min:1}` (V12.5c/d 已稳定=2)。
- 新增 `chimera_single_core_single_gene_trigger` warn 字段 (L3/L4 升级前哨)。
- **注**: 此 expected bound 在 V12.8 §3.8.2 反转回 warn — 见下文。

#### V12.5f — CAF_Imprint 硬物理锚 (`84cd71e`)

**Why**: V12.5e `has_true_stromal_budget` 里的 `percent.structural > 0` 单 UMI 硬底被 HeLa spike-in (WBC-20250725-1) 击穿: 2 个低复杂度细胞仅凭 COL1A1=1-2 UMI + 泛间充质基因 (ACTA2/VIM/TAGLN) UCell 哄抬, 被误判 CAF。

**What**:
- `identity_axes.CAF_Imprint = [DCN, LUM, POSTN, PDGFRA, PDGFRB, THY1]` (剔除通用间充质 + 血系交叉 FAP/MMP2, 保留 THY1)。
- `has_caf_imprint = percent.caf_specific > dyn_thr_caf_imprint` (anchor-aMAD 动态天花板, n_mads=5, min_floor=0)。
- `is_caf` 和 `is_cf` 同步新增 `& has_caf_imprint`。
- 11 个 CAF_Imprint L2 audit 字段。

**Verify**: CTC-20260101-1 caf_total 6→5 (低复杂度 artifact 剔除), HeLa 2 FP → 0, A549/N1/N2 zero regression。

### V12.6 T1 — Hema_Imprint 按基因拆解诊断 (`294ddf2`)

**Why**: `Hema_Imprint = [PTPRC, CD34, CD14, ITGAM, CXCR4]` 里 **CD34** 是 TEC/HSC marker, **CXCR4** 在部分肿瘤上皮 (含 A549) 内源表达 — 这两个基因的单基因触发可能让 TEC/CTC 被误挂造血印记。V12.5c 四重护栏是偶然性防护。T1 阶段**不改判据**, 只做按基因证据收集, 为后续 L3 (剔除 CD34/CXCR4) 或 L4 (`burden_strict_hema >= 3`) 提供数据依据。

**What**: 零运行时回归, 新增 10 个按基因拆解的 audit 字段:
- `hema_single_trigger_global_{PTPRC,CD34,CD14,ITGAM,CXCR4}` (5 个)
- `chimera_single_core_single_trigger_{PTPRC,CD34,CD14,ITGAM,CXCR4}` (5 个)

**Verify**: 所有分类计数与 V12.5f 字节对齐 (零回归契约)。

### V12.7 — 双层免疫神盾 (`afd1a59`)

**Why**: `CTC_20260103_1_xingeyuan` 自 V12.5a 起 `unresolved_tumor_total=57` 稳定超 warn 上限 50。探针确认这 57 个细胞全部是中性粒细胞 (`val_neu` 100%, `has_hema_imprint` 93%), 但 `any_leuko=FALSE` 对全部 57 个 — 完美踩 **strict-aMAD 反向陷阱**: 当 anchor 主要由髓/粒/淋组成, 真实中性粒的 UCell 分布中位 ≤ anchor 中位, strict aMAD 阈值对本尊白细胞失效。

**What**:
- 新增 `any_hema_moat = any_leuko | has_hema_imprint` (双层 winner-takes-all)。
- **精准分治** (不全局铺开, 避免 -141 FN):
  - **升级** 到 `!any_hema_moat`: `is_ctm`, `is_mctc`, `is_unresolved_tumor` (3 个无独立第二锚的通道)
  - **保留** `!any_leuko`: `is_ctc_base` (有 `i_epi` 锚), `is_not_leuko_noise` (CEC/TEC; 生物学放行血小板 + ambient)
- `unresolved_guard_trimmed` 拆分: `by_any_leuko` (V12.1 层, ambient 污染监控) + `by_hema_imprint` (V12.7 层, SCEVAN 幻觉监控)。

**Verify**: xingeyuan `unresolved_tumor_total` 57→4, 其他 5 样本全部 ZERO delta。

### V12.8 — 浆细胞基因集源头净化 (`c2eb8c8`)

**Why**: V12.7 部署后 `CTC-20260101-1` `unresolved_guard_trimmed=82` (全 `by_any_leuko`) 异常高。逐细胞诊断发现这 82 个 `z_aneu` 细胞 100% 同时 `i_plasma=TRUE` 且 `i_epi=TRUE`, 80/82 零 Ig 表达, 仅 SDC1+XBP1 高 — 是真正的 ER 应激型肺癌 CTC 被 `any_leuko` 误钉于"浆细胞"耻辱柱 (系统性 33% 漏诊)。

**根因**: `Identity_Plasma_Cell` 原含 `SDC1` (CD138, pan-carcinoma) + `XBP1` (UPR 核心 TF) — 这两个基因让 ER 应激 CTC 在 UCell 排名里冒充浆细胞。

**为何下游打补丁无解 (Ambient Ig Trap)**: 外周血/胸水环境游离 Ig UMI 典型占比 0.5-3%, ER 应激 CTC nCount=5-15k 裹挟 50-300 个 `IGHG1/IGKC` UMI → `percent.ig_specific ≈ 1-2%`, 击穿任何 aMAD min_floor。源头污染时必须清理源头。

**What**:
- `configs/run_config.yaml` + `run_config_full.yaml`: `Plasma_Cell` 基因集移除 `SDC1, XBP1`, 保留 `[MZB1, JCHAIN, IGHG1, IGHA1, IGKC]` (5 个抗体流水线独占)。
- R/08 代码**零改动** — 修复完全通过 UCell rank-based 特性自适应 (真浆细胞 5 基因霸榜, ER 应激 CTC 失去 SDC1+XBP1 双驱动后断崖下跌)。
- `benchmark_panel.yaml` CTC-20260101-1 chc_total 从 expected `{min:1}` 重新降级为 warn `{min:0}` (V12.7 chc_single=2 是 plasma-ambient 耦合假阳, 净化后路由回 CTC 通道; 待 n≥3 post-fusion 样本再升级)。
- `unresolved_guard_trimmed` warn max 150→10, 新增 `unresolved_guard_trimmed_by_any_leuko` warn max=10。
- R/09_pan_leuko.R incidental bug fix: 0-row tracker guard (schema migration 分支崩溃)。

**Verify** (`20260420T061943Z` benchmark run, overall=PASS):
- CTC-20260101-1: `ctc_total` 169→**251** (+82), `unresolved_guard_trimmed` 82→**2** (-80)。
- WBC-20251014-1 (A549 spike): `ctc_total` 126→**137** (+11), `unresolved_guard_trimmed` 11→0 (同种 Ambient Ig Trap 在肿瘤细胞系侧的修复)。
- 健康 N1/N2: 字节对齐, 零回归。
- xingeyuan: P3 固化, `unresolved_tumor_total=6` 维持。

**前瞻风险**: 若本管线用于多发性骨髓瘤 (MM) 场景, 需新增 `Identity_Plasma_Cell_MM` 变体重新纳入 SDC1 (CD138+ 是 MM 恶性浆细胞合法分类锚)。当前 DLD-chip 只做实体瘤 CTC, 不涉及。

### V12 系列 SKILL 合规性统一声明

| SKILL Rule | V12 落实 |
|---|---|
| 1. No hard-coded biology thresholds | aMAD 引擎 (V12.0) + `dyn_thr_stroma_burden` (V12.2) + `dyn_thr_caf_imprint` (V12.5f) + anchor-derived `has_hema_imprint` UCell 动态 |
| 2. Permissive filtering, preserve fragile tumor cells | `!any_hema_moat` 精准分治 (V12.7) 避免 -141 FN; `endo_by_ucell_only` 绕过正交锁 (V12.4) |
| 3. Healthy-donor FP risk estimation | 健康对照 N1/N2 两时间点 + `benchmark_expectations` expected `{max:2}` 所有稀有通道 |
| 4. Spike-in FN risk | HeLa (宫颈鳞) + A549 (肺腺) 两种不同组织 spike-in 交叉验证 |
| 10. No identity from single contamination-prone gene | `has_hema_imprint` 5 基因多锚 (V12.5b) + `has_caf_imprint` 6 基因多锚 + 单基因触发 audit (V12.5d/f) |
| 11. Distinguish DLD-chip activation vs native | `strict_leuko_genes` 刻意剔除 CD34/CXCR4 (活化混淆源, V12.4) |
| 14. Canonical ordering + zero-count dropping | R/09_pan_leuko.R 报告 (V12.6+) |
| 20. Strategy change audit trail | `_strategy_audit/<sid>/strategy_change_audit.{jsonl,md}` per sample; `classification_complete` 包含所有 V12.x 新增动态阈值和按基因 audit |
| 21. Docs-code sync | 本文 + `docs/rare_cell_strategy_v13.md` (V13 基线) + `docs/benchmark_panel.md` 三方同步 |
| 23. Benchmark-gated classification changes | `scripts/run_benchmark.sh` + `configs/benchmark_panel.yaml::benchmark_expectations` 每次 V12.x 补丁落地都附 6-sample overall=PASS |

### V12 未落地 / 延迟到 V13+ 的候选

- **L3 (Hema_Imprint 重构)**: 剔除 CD34/CXCR4, 添加 `CD68 / ITGB2` — V12.6 T1 数据收集中, 至少 3 个 release 周期 (≥18 样本) 后才决定。
- **L4 (`burden_strict_hema >= 3`)**: Hema_Imprint 硬核 burden 底线, 与 L3 互斥选择。
- **Hema_Imprint anchor-aMAD 迁移**: 镜像 V12.5f CAF_Imprint 模式, 但 `has_hema_imprint` 当前被 `anchor_mask` 定义消费, 需要两阶段 bootstrap (tentative → final anchor), V12.5f 选择不同步迁移以降低回归风险。
- **`Identity_Plasma_Cell_MM` 变体**: 仅在纳入 MM 样本时启用, 重新纳入 SDC1 (per-sample gene-set selector 依据 `disease / target_tumor_type`)。
- **Platform-specific anchor**: microwell (xingeyuan) vs droplet (dapu) 的 anchor_mask 可能需要按平台分治; 当前 6 样本未触发需求。

---
