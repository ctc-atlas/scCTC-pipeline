# DLD V11: 稀有细胞分层识别策略 (Rare Cell Identification Strategy)

这份文档详细总结了我们在 V11（包含 V10.2 优化补丁）目前部署在 `R/10_clinical_report.R` 中的**稀有细胞终端裁决逻辑**。
该逻辑系统摒弃了单一的硬性绝对阈值，转而采用了以**「秩序相对打分 (UCell) + 物理/代谢极限拦截 + 竞争降维对抗」**为核心的三维全光谱排查框架。

---

## 0. 数据清洗与全方位非线性过滤 (Phase 0: Decontamination & Non-linear QC)
在任何高级模块（UCell、SCEVAN）运行前，单细胞必须先经受严苛的物理过滤。这也是阻止本底噪声将正常细胞伪装成目标癌细胞的第一道宏观防线。本阶段的执行核心位于 `python/01_qc_ambient.py` 与 `02_doublet_rescue.py`：

### 0.1 游离 RNA 脱污染 (Ambient RNA Clearance)
所有细胞矩阵强制通过 **DecontX 或 CellBender** 进行剥杂。血液样本中游离着大量破裂细胞溢出的碎片 RNA（如上皮细胞剥落的角蛋白、红细胞破裂释出的血红蛋白），脱污染层能使用复杂的深度学习或贝叶斯网络从单个微滴中“抽走”不属于它的背景 RNA 信号，洗掉跨界污染。

### 0.2 线粒体与基因检出数控制 (Standard QC)
*   **基础设限**: 利用 `n_genes_by_counts` (检出基因数量) 与 `pct_counts_mt` (线粒体百分比) 排除破裂缺血和发育不完整的微滴。

### 0.3 极其关键的“非线性挽救协议 (Rescue Protocol)”
因为稀有细胞极度脆弱，传统的硬性 QC 往往会在第一步就把快要凋亡的癌细胞给杀掉。我们引入了非线性挽救法则：
1. **凋亡态 CTC 豁免**: 如果一个细胞的线粒体极高，本来该死，但它的 `EpCAM_Score > 0.5`，系统会认为这是“正在循环中濒临凋亡的真实癌细胞”，启动特赦！
2. **低转录粒细胞豁免**: 中性粒细胞本身的活跃转录数量就不高（经常低过 `min_nfeature`）。只要其 `Neutrophil_Score > 0.5`，就不受最低基因数量门槛的限制，立刻拉回健康对照池。

### 0.4 延迟双胞裁决与融合体挽救 (Soft-Flagging & Doublet Rescue)
在传统单细胞流程中，双胞 (Doublet) 会被 Scrublet/DoubletFinder 等算法一刀切剔除。但这会成为液态活检的灾难——真正的巨噬细胞吞噬肿瘤后形成的 **CAML (肿瘤相关巨噬单核衍生细胞)**，其物理本质和测序拼图完全就是一个“双胞”（包含两套不同细胞系的 mRNA）。
*   **软标记 (Soft-Flagging)**: 在 `python/02_doublet_rescue.py` 中，算法计算所有细胞的 `Doublet_Score`，但**绝对不删除任何细胞**。
*   **系统级挽救**: 带着高双胞分数的细胞会被全量放行至终端模块。在 `10_clinical_report.R` 中，只要细胞呈现出双胞特性 (`Doublet_Score > 0.25`)，且同时激活了恶性肿瘤特征 (`val_epi > dyn_thr_epi`) 与吞噬免疫特征 (`val_mye > dyn_thr_mye | val_neu > dyn_thr_neu`)，它就会被豁免斩杀，并光荣地被“挽救”册封为 `CAML`！

---

## 1. 核心前置判定基础变量
在进入终极门逻辑之前，系统会预先收集多维度的特征信息进行打底。

### 1.1 细胞底层谱系 (Lineage) 基因相对排名特征 (自适应 aMAD 动态天花板)
本环节不对单一基因的绝对表达量进行粗暴的一刀切，而是通过评估细胞全转录组的等级秩序，来界定该细胞宏观发源的**生物学主系骨架 (Lineage)**。反映在细胞内各模块相对谱系排名是否具备显著的优势。

**[架构飞跃: aMAD 动态引擎 (Adaptive MAD Engine)]**
在全新的 V11 逻辑架构中，我们彻底抛弃了以往绝对固定值（如 `> 0.1`）的生硬切割！
系统首先会提取出本次测序样本中最纯净的健康二倍体免疫单细胞群作为**“纯净生态位锚点 (anchor_mask)”**。基于该队列的打分中位数 (Median) 与绝对中位差 (MAD, Median Absolute Deviation)，系统自动计算出 `dyn_thr = bg_med + n_mads * bg_mad`。
**所有的判定红线将自动随着极低深度、或者是本底高应激炎症的影响而随波逐流**，真正做到了免调参 (Parameter-Free) 防御！

*(注：V11 已全面废除 `Include - Exclude` 的双边减法算分机制。因为减法算分容易导致弱表达的稀有细胞被哪怕一点点底噪强行拉成负分而惨遭“数学抹杀”。当前架构中，所有维度的分数均为**独立并行计算的绝对连续数值**，排他性校验统一由末端的“竞争降维对抗”、“aMAD 天花板拦截”与“融合体独立结界”来完成。)*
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

### 1.3 物理计数锁定与转录代谢配额
针对 UCell 因为 Dropout 导致的假阳性上升，加入绝对的物理锁与转录百分比拦截：
*   **`score_endo_gold > 0`**: 内皮物理金标准。强制要求含有 (`CDH5, VWF, CLDN5, ROBO4, PLVAP`) 至少 1 个原始分子，绝对剔除单纯的 `CD31 / CD105` 假象。
*   **双轨制基质代谢配额 (Stroma Budget)**:
    *   **轨道 A: `percent.structural` (刚性结构工厂)**: 只有真实体瘤/成纤维能产出的胶原类 (`^COL[1-9]|^DCN$|^LUM$|^POSTN$|^FAP$`)。
    *   **轨道 B: `percent.plastic` (柔性形变骨架)**: 巨噬和 EMT-CTC 等应激即可高表达的骨架 (`^VIM$|^FN1$|^ACTA2$`)。
    *   **`has_true_stromal_budget`**: 必须同时满足总产出充足 (`percent.stroma > 0.5`) 且具备真实的刚性产出 (`percent.structural > 0`)。
*   **`dominates_immune` & `dominates_plasma`**: 相对势能主权对抗，仅作相对大小判定不设硬阈值，例如 `(val_plasma > pmax(val_epi, val_caf, val_end))`。

---

## 2. 基因组变异深层结构推断 (Phase 2: Genomic Structural Evidence)

### 1.2 基因组大型染色体拷贝数异常推断 (CNV Evaluation Pipeline)
本阶段是判定细胞核底层生物学起源是健康（二倍体）还是恶性（非整倍体）的最强硬核锁。由于计算消耗极大，采用了**“降采样获取基线 -> 广谱 GMM 筛选 -> 极少量靶标克隆验真”**的漏斗级连架构：

**1. 参照系的严格定义与分层选取 (`05_fetch_healthy_leuko.py`)**：
*   **获取门槛**: 细胞必须绝对干净（上皮、内皮、基质和伪影分数全部 `< 0.1`，同时非双胞）。
*   **5 大参照类群**: 依据基因强绝对表达量（提取 `.layers['data']` 防止归一化产生假负值），依次优先锁定 `Ref_Neutrophil` (FCGR3B+), `Ref_Monocyte` (CD14+), `Ref_B_Cell` (CD79A+), `Ref_NK_Cell` (NKG7+), `Ref_T_Cell` (CD3D+)。
*   **测序深度分层采样 (Stratified Random Sampling)**: 为了保证 CNV 推断基线不仅稳定且具有全尺度代表性，防患于未然地规避由于“死掐高深度”可能造成的归一化计算偏差，系统在每个健康类群中，将按细胞的总计测序深度 (`n_genes_by_counts`) 划分为 10 个层级 (Deciles)，并从每个层级中**均匀随机抽取等量细胞**组建出 500 人的标尺阵列。这样既能保证质量，又拥有了从浅到深完整连续的生物学横截面。

**2. InferCNV 引路与 SCEVAN 终审级联 (`08_infercnv_scoring.R`)**：
*   **InferCNV 免疫生理基因屏蔽 (Masking)**：在矩阵传入 InferCNV 前，将浆细胞的高变区和应激基因（`^IGH|^IGK|^IGL|^JCHAIN|^TR[ABDG][VJC]|^HLA-|^S100A`）对应的 Counts 拦截归零。完美抹除免疫细胞产生的生理性局部伪非整倍体波峰假象。
*   **先算 InferCNV 并进行 GMM 自适应卡点与本底保底校验**：
    *   所有观测细胞与参考群对比获得连续的 `CNV_Z_Score`。系统通过高斯混合模型 (GMM) 自动寻找二倍体主峰与异常偏移峰的波谷，寻找第一切线 `adaptive_z` 阈值。
    *   **本底保底校验 (Calibration Trigger)**：为了防止异常样本导致 GMM 算出的切线过分切入正常白细胞群聚落内部，系统会同时计算当前所有极纯白细胞本底 (`pure_base_mask`) Z-Score 排名的 **95% 分位数 (95th percentile)**。如果 GMM 切线甚至低于这个白细胞的常规天花板，系统会直接将其推翻，并把阈值强行**拔高覆盖到白细胞基线的 95分位**，从物理上确保了不会有大量正常的健康背景噪音被误抓进重症组。
*   **只对高危异常者进行 SCEVAN 立体验证**：为了极大提升运算速度，SCEVAN **绝对不全扫**！系统仅将 `CNV_Z_Score > adaptive_z` 的嫌疑细胞（通常只有几十到几百个），外加 500 个用于为 SCEVAN 重建健康地基的“暗桩混悬液 (Spike-In)”，送入 `SCEVAN::pipelineCNA` 进行亚克隆拓扑结构验真。
    *   *注: 这 500 个暗桩由系统自动从被推断为最纯净健康 (`CNV_Z_Score < 0.5`) 的 5 大参照系（T、B、NK、Mono、粒细胞）中**等额抽调**组建，彻底杜绝了 SCEVAN 仅以占据主导比例的 T 细胞为单一基准进而误伤异源健康组的结构性偏移。*
*   **终极状态输出**：
    *   **`z_aneu` (Aneuploid)**：经 SCEVAN 确认为阳性克隆 (Verified_Tumor) 的恶性印记。此外，如果细胞 Z-Score 呈爆炸性畸变 (如 `> 11.0`) 或伴随强上皮分数 (`> 4.5`)，可以直接触发霸王条款 (Supreme Override) 强行判定为非整倍体。
    *   **`z_dip` (Diploid)**：正常两倍体，或被 SCEVAN 结构否决掉的伪影 (Vetoed_Artifact)。

## 3. 细胞终审分流通道 (Phase 3: Classification Gates)

通过前置变量交叉组合，按照极其严格的顺序生成判定网。

### [前置防线打包与融合体结界准备]
```R
# 1. 定义全局垃圾印记 (只要有一项突破该项底噪天花板，即视为污染)
any_trash <- (val_art > dyn_thr_art) | (val_plt > dyn_thr_plt) | (val_ery > dyn_thr_ery)

# 2. 泛免疫底色判定 (确保纯系细胞绝对没有免疫背景)
any_immune <- (val_mye > dyn_thr_mye) | (val_lym > dyn_thr_lym) | (val_neu > dyn_thr_neu) | (val_plasma > dyn_thr_plasma)

# 修复 pmax 防止标量坍塌
dominates_plasma <- (val_plasma > pmax(val_epi, val_caf, val_end)) 

# 3. 跨界融合纠缠度 (Geometric Chimeric Index)
# 采用 pmax(0, val) 防止极少数负分因为开根号导致 NaN 报错
Chimeric_Idx_Mye <- sqrt(pmax(0, val_epi) * pmax(0, val_mye))
Chimeric_Idx_Neu <- sqrt(pmax(0, val_epi) * pmax(0, val_neu))
Chimeric_Idx_Lym <- sqrt(pmax(0, val_epi) * pmax(0, val_lym))

# 全局最高嵌合度，囊括髓系、粒系、淋巴系
Chimeric_Max <- pmax(Chimeric_Idx_Mye, Chimeric_Idx_Neu, Chimeric_Idx_Lym)
# (利用纯洁的背景双胞动态计算出 dyn_thr_chimeric 噪音墙)
```

### 3.1 循环内皮细胞 (CEC - Circulating Endothelial Cell)

完全屏蔽血液底色，要求最纯净的内皮原生物理特征。
```R
# 剥离血液底色 (用 <= dyn_thr 替代所有硬编码和连续变量的布尔取反 !)
is_not_blood_noise <- !any_immune & (val_epi <= dyn_thr_epi) & !any_trash & !dominates_plasma

is_cec <- z_dip & 
          (val_end > dyn_thr_end) & 
          (score_endo_gold > 0) & 
          is_not_blood_noise & 
          (val_caf <= dyn_thr_caf) & # 替代旧版未定义的 any_tumor
          !is_dbl
```

### 3.2 肿瘤相关成纤维细胞 / 免疫间质亚型 (CAF / CF)

通过势能对抗防线和纤维代谢上限隔离虚高背景噪音，同时确保没有发生骨髓系杂交。
```R
# 循环纤维细胞 (CF): val_caf 势能必须碾压髓系底色，允许骨架形变，且未越过上皮红线
is_cf <- (val_caf > dyn_thr_caf) & has_hema_imprint & (val_caf > val_mye) & (percent.plastic > 0.5) & (val_epi <= dyn_thr_epi)

# 实体瘤相关成纤维 (True CAF): 碾压免疫势能 + 必须具有真金白银的“刚性结构产能”，仅靠 VIM 混不过去，且绝对纯正！
dominates_immune <- (val_caf > pmax(val_mye, val_lym, val_neu))
is_caf <- (val_caf > dyn_thr_caf) & dominates_immune & has_true_stromal_budget & !is_dbl & (Chimeric_Max <= dyn_thr_chimeric) & !any_trash
```

### 3.3 巨噬/粒细胞介导的肿瘤融合复合体 (CAML) / 早期免疫包裹簇

由健康二倍体巨噬细胞非特异性接触、吞噬了肿瘤上皮碎片形成的循环复合体巨型细胞。不再盲目采用包含法，必须越过纯净免疫双胞带来的生理嵌合噪音墙！
```R
is_caml <- is_dbl & z_dip & (pmax(Chimeric_Idx_Mye, Chimeric_Idx_Neu) > dyn_thr_chimeric)
```

### 3.4 恶性循环杂交细胞 / 肿瘤-免疫簇 (CHC / TIC)

核心染色体已经发生恶性非整倍体畸变，但在转录特征上与白细胞发生深度破限共振交融的怪物群体。
```R
# CHC: 髓/粒系主导的非整倍体杂交
is_chc <- is_dbl & z_aneu & (pmax(Chimeric_Idx_Mye, Chimeric_Idx_Neu) > dyn_thr_chimeric)

# TIC: 淋巴系主导的非整倍体杂交 (必须独立验证淋巴结界，防止与 CHC 互相串频)
is_tic <- is_dbl & z_aneu & (Chimeric_Idx_Lym > dyn_thr_chimeric)
```

### 3.5 经典纯正循环肿瘤细胞 (CTC - Circulating Tumor Cell)

剥离了一切可能造成混淆的周边杂音，唯我独尊的裸露恶性肿瘤单体。其单体必须纯粹到不能跨入融合结界半步！
```R
is_ctc <- z_aneu & 
          (val_epi > dyn_thr_epi) & 
          !is_dbl & 
          (Chimeric_Max <= dyn_thr_chimeric) & 
          !any_trash
```

### 3.6 髓系来源抑制性细胞 (MDSC - Myeloid-derived Suppressor Cell)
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

---


## 4. 下游恶性表型深度刨析 (Downstream 12-Hallmark Profiling)

您在 `run_config.yaml` 中精心编排的 12 大癌症标志物（包含 `hypoxia, apoptosis, angiogenesis, glycolysis, emt, proliferation` 等）并没有消失！但在 V11 的超级架构中，它们的功能发生了一次阶级跃升。

### 4.1 从“作为筛选器”进化为“下游表型鉴定器”
在早期的单细胞研究中，人们常常用 EMT 表达与否来作为判定某个细胞是不是 CTC 的硬性标准。但这在临床上极其危险：大量处于增殖早期、并未发生上皮间质转化的原位脱落 CTC 会因为缺失 EMT 信号而被当作本底误杀。
在 V11 逻辑网中，**身份鉴别（你是谁）和状态表型（你在干什么）被彻底按先后分拆开来**。

1.  **终端鉴别**: 细胞首先必须通过第 2 节里记载的严苛交叉火力网和 SCEVAN 基因组复核，被证实是真正的罕见目标靶点（CTC、CAML等）。
2.  **十二轴原生剖析 (Terminal State Profiling)**: 一旦靶标细胞通过全部筛查，系统会在 `10_clinical_report.R` 模块的后半段加载这些 `cancer_hallmarks`，并直接在 Seurat 底层计算其通路激活富集度。
3.  **临床可视化 (PDF Report)**: 这 12 个维度的动态打分最终会被送入 `Page 2: Biological Hallmarks & Antigen Profiles` 转化为全景热图和浸透率长条图，为您提供针对该名患者特定稀有细胞群的用药和存活态参考靶点。

### 4.2 十二大恶性状态通路矩阵 (The 12 Hallmarks of Cancer)
目前已在系统中硬编码追踪的 12 大通路，涵盖了极度复杂的肿瘤求生、逃逸与转移能力。它们不参与判决“它是谁”，只用来客观丈量“它的危险水平”：

*   **1. 缺氧适应 (Hypoxia)** `HIF1A, VEGFA, SLC2A1, PGK1, LDHA, ENO1, ALDOA`
    *   **临床意义**: 衡量细胞为了在血液极度缺氧的恶劣微环境中存活而启动的窒息抗性。
*   **2. 细胞凋亡 (Apoptosis)** `BAX, CASP3, CASP8, CASP9, FAS, FADD, APAF1`
    *   **临床意义**: 衡量该细胞是被免疫系统击溃正在濒危死亡，还是强硬挺过来了（结合其他增殖信号）。
*   **3. 血管生成驱动 (Angiogenesis)** `VEGFA, VEGFB, VEGFC, FLT1, KDR, ANGPT1, ANGPT2`
    *   **临床意义**: 考察 CTC 在未来“新家”驻扎时，呼叫和引燃毛细血管网络为其输血的潜能。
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
## 5. 附录：目前的优化里程碑 (Appendix: Optimization Milestones)
在我们此前的测试报告中，曾因 **CAF / CF 的 `percent.stroma > 0.5` 遭遇了 `^VIM$` (波形蛋白) 的通用交叉污染。**
因为外周血几乎所有应激的单核巨噬细胞都会海量表达 Vimentin，导致它们容易冲破代谢网漏入 CAF 细胞堆。但在当前的 **V11 补充补丁（双轨制结构工厂）** 引入后，通过严格分离 `percent.structural` (核心胶原蛋白) 与 `percent.plastic` (动态骨架)，该致命污染源已经被彻底封堵。

---

