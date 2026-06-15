# HCC 分类策略调整建议
> 来源：Oracle 逻辑审查 + Librarian 文献审查（2026-04-28）；第二轮 Oracle+Librarian 审查（Plan C，2026-04-28）
> 触发样本：CTC-20251220-1（HCC，灌洗液-2h）
> P0A 验证：完成。CNV 段比对确认 HCC（1q+/4q LOH/16q LOH，theta 偏斜排除多倍体假说）
> 状态：P1 已转向实施 CNV-driven immune-imprinted visible pool；A/C 暂缓，B 不作为首选

> **2026-04-28 补充审查**：Plan A（AUCell 4基因模块）和 Plan C（CHC 上皮臂扩展）在第三轮
> 方法论审查中被暂缓。主要顾虑：4 个 HCC 基因（GPC3/ASGR1/AFP/CYP3A4）在 DLD-chip
> 高 dropout + ambient RNA 背景下 AUCell 信号不可靠，违反 V13 Rule 10（不得从少量高
> dropout 基因指派细胞身份）。566 个 CNV Verified_Tumor + hema_imprint 细胞的根本问题
> 是 V12.7 `any_hema_moat` 护城河对 Numbat 级别验证肿瘤细胞的误伤，而非缺少 AUCell 信号。
> 已采纳替代方向：CNV-driven immune-imprinted visible pool。该路径不新增 HCC marker
> 身份门控，不把细胞升级命名为 CTC/CHC/TIC，只将 `z_aneu + !any_leuko +
> has_hema_imprint + !already_classified` 的未解决肿瘤样细胞保留为可见类别
> `Tumor-like Unresolved (CNV+, Immune-Imprinted)`。

---

## 背景

当前管道（设计目标：血液 CTC 检测）在处理 HCC 灌洗液样本时出现系统性分类偏差：
- 管道确认稀有细胞 ~290 个（CTC+mCTC+TEC+Unresolved）
- Numbat 独立 CNV 分析识别 1012 个肿瘤细胞（p=0.908）
- 566 个 CNV Verified_Tumor 细胞落入 Observation/Diploid Baseline，在报告中不可见

P0A 段级 CNV 比对已支持 HCC 方向；当前策略不再以 HCC 小基因集补门控，而是优先
解决 Numbat 强支持肿瘤样细胞在 `has_hema_imprint` 保护层下不可见的问题。

---

## 调整建议清单

### 【A】AUCell 模块扩充 — 增加 HCC 专属基因集

**来源**：Librarian（文献强支持）+ Oracle（确认缺失是循环论证入口）
**第二轮审查更新**：2026-04-28 Librarian 对基因集逐基因评估，Oracle 对 ALB ambient 污染风险定量分析

**问题**：当前 AUCell 无 HCC 专属模块，HCC 细胞无法被正面鉴定，只能靠 CNV 被动归入 unresolved

**推荐基因集（按特异性排序）：**

```
核心（必选，WBC 背景几乎为零）：
  - GPC3   ★★★  HCC 70-80% 阳性；正常 WBC/正常肝细胞不表达；非肝肿瘤不表达
                 文献：PMID:38441611, PMID:31150442

辅助（可选，有限背景风险）：
  - ASGR1  ★★   肝细胞高度特异，但部分单核细胞有非特异表达（PMID:30047175）
  - AFP    ★★   HCC 特异，但 scRNA-seq dropout 率 >90%，贡献不稳定
  - CYP3A4 ★★   肝脏特异，单核细胞有微量表达，可接受

⚠️ 建议移除（Oracle 风险评级：中-高）：
  - ALB    ✗    血浆蛋白，ambient mRNA 极丰富；在 5 基因模块中单基因权重=20%
                 CellBender 不能保证完全清除；可用 APOA1 或 TTR 替代
  - TF     ✗    同 ALB，血浆蛋白 ambient 污染风险高
  - APOH   ✗    同上
```

**推荐最终基因集（4基因）**：`GPC3, ASGR1, AFP, CYP3A4`
- GPC3 必选；其余三个增加灵敏度但不增加核心 FP 风险
- 如需更保守：仅 `GPC3, ASGR1`（2基因，特异性最高）

**优先级**：P1（P0 验证已完成，可开始实施）
**影响范围**：`R/07_run_aucell.R`（基因集定义），需更新 `docs/rare_cell_strategy_v13.md`
**benchmark 要求**：是，需跑六样本回归面板
**benchmark 专项审计**：在健康样本（RM 系列）输出 `v$hcc_hepato` 的 P95/P99/max 值，确认远低于动态阈值

> ⚠️ **暂缓（2026-04-28）**：DLD-chip dropout + ambient 背景下 4 基因 AUCell 信号不可靠，
> 违反 V13 Rule 10。见文件头补充审查说明。

---

### 【B】上皮候选门放宽 / 补充 HCC 上皮替代路径

**来源**：Librarian（EpCAM 灵敏度证据）+ Oracle（pre-CNV 仅 65 个上皮候选是最大瓶颈）
**问题**：pre-CNV 阶段上皮候选门（KRT8/KRT18/KRT19/EPCAM）仅捕获 65/18319 个细胞，HCC 细胞因 EMT 大量逃逸
**调整**：
```
方案 1（保守）：在上皮候选门中增加 GPC3 作为备选正向标志
方案 2（中性）：对 GPC3+ 细胞开放独立的 HCC-CTC 候选路径，
              与现有上皮路径平行，不改动现有 KRT/EPCAM 门
方案 3（激进）：引入 AFP mRNA ISH 类似的多标志物评分
```

**推荐**：方案 2（平行路径，最小化对血液 CTC 检测的影响）
**优先级**：P1
**影响范围**：`R/08_clinical_report.R`（pre-CNV 候选筛选逻辑），需同步 `docs/`

---

### 【C】CHC 上皮臂扩展 — 向 i_epi_chimera 增加 HCC 肝细胞标志物路径

**来源**：Librarian（Nature Commun 2024, PMID:38575612）+ 代码审查
**第二轮审查更新**：2026-04-28 Oracle 逻辑审查（7问题）+ Librarian 生物学验证
**澄清**：CHC 类别已经存在（`is_chc = is_chc_double | is_chc_single`），不需要新建类别。

**根本问题**：CHC 入场条件（`R/08_clinical_report.R` 第 418 行）：
```r
chimera_epi_hema_core <- is_dbl & i_epi_chimera & has_hema_imprint
```
`i_epi_chimera` 依赖 KRT/EPCAM。HCC 不表达 → `i_epi_chimera=FALSE` → CHC 门不可见 → 被 hema_imprint guard 拦截。

**修改方案（含 Oracle 审查修订）：**

```r
# Step 1: Plan A 先输出 v$hcc_hepato

# Step 2: 独立计算 HCC 上皮臂阈值（⚠️ 不复用 dyn_thr_epi_chimera）
# Oracle 发现：HCC 模块（5基因）的 anchor 分布与 Epithelial 模块（18基因）统计性质
# 不同（单基因 ALB ambient 权重 = 20%，而 KRT 单基因权重 = 5.5%）
# 必须用同一 anchor 独立计算，才能保持 aMAD 框架的自适应特性
dyn_thr_hcc_chimera <- get_dynamic_threshold(
    v$hcc_hepato, anchor_mask,
    n_mads = mads_chimera,  # 与 epi_chimera 参数对齐
    min_floor = 0.05        # 同 epi 下限
)

# Step 3: 扩展上皮臂（OR 联合）
i_epi_chimera_hcc <- v$hcc_hepato > dyn_thr_hcc_chimera
i_epi_chimera_any <- i_epi_chimera | i_epi_chimera_hcc

# Step 4: 修改 CHC 入场条件（双胞分支 + 单体分支同步更新）
chimera_epi_hema_core        <- is_dbl  & i_epi_chimera_any & has_hema_imprint
chimera_epi_hema_single_core <- z_aneu & !is_dbl & i_epi_chimera_any & has_hema_imprint & any_leuko & ...
```

**⚠️ 重要设计说明（Oracle 第2问，Librarian 第6主张共同确认）：**

> HCC-Kupffer 融合的主要生物学形态是 **post-fusion 单核体**（在体内已完成融合，单细胞转录组）。
> Scrublet 只检测技术双胞（两个独立细胞共捕获），**不会将 post-fusion 单核体判为 `is_dbl=TRUE`**。
>
> 因此：
> - **双胞分支**（`chimera_epi_hema_core`，第418行）：主要捕获 pre-fusion 共包裹（技术双胞形式，罕见），是附加收益
> - **单体分支**（`chimera_epi_hema_single_core`，第559-566行）：**主路径**，捕获 post-fusion 已融合单核体
>
> 如果单体分支的 `any_leuko` 因 Kupffer 信号被 HCC 转录组稀释而失效（`any_leuko=FALSE`），
> 该细胞会降级至 §3.8 `unresolved_tumor`（不丢失，但分型降级）。
> **首版接受此行为**；benchmark 后根据实际通过率决定是否开 HCC-CHC 专属通道。

**FP 风险评估（Oracle 第3问）：**
- 正常肝细胞在血液中不存在（无 CHC FP 路径）
- 吞噬 GPC3 碎片的巨噬细胞：GPC3 单基因 UCell ≤ 0.04，低于 min_floor；且 `z_dip=TRUE` → 走 CAML 通道
- CAML vs CHC：`z_aneu ⊥ z_dip` 硬互斥，无竞争风险
- 健康对照：GPC3/AFP/ASGR1/CYP3A4 在 WBC 中极低 + `z_aneu` 铁锁 → 预期 CHC 维持 0

**依赖关系**：**依赖 Plan A**（必须先有 HCC AUCell 模块，才能计算 `v$hcc_hepato`）
**优先级**：P1（Plan A 完成后）
**影响范围**：`R/08_clinical_report.R`（第 418 行、第 559-566 行，新增独立阈值计算约3行）
**benchmark 要求**：是，重点审计：
  1. 健康样本（RM 系列）`v$hcc_hepato` 的 P95/P99/max（应远低于阈值）
  2. 健康样本 CHC 计数变化（应维持 0）
  3. HCC 样本（CTC-20251220-1）单体分支通过率（`any_leuko` 是否卡住）

> ⚠️ **暂缓（2026-04-28）**：依赖 Plan A，而 Plan A 已暂缓。此外，根本问题应通过
> CNV-driven immune-imprinted rescue 路径解决，而非 AUCell 信号扩展。
> 见文件头补充审查说明。

---

### 【D】样本类型标记 — 灌洗液 specimen_type 分层

**来源**：Oracle（根本性设计错配）
**问题**：管道无法区分血液样本和灌洗液样本，hema_imprint 等门控参数对两类样本不应相同
**调整**：
```
在 configs/*.yaml 中增加字段：
  specimen_type: lavage  # 或 blood（默认）

触发不同的门控权重：
  - lavage 模式：relaxed hema_imprint guard（因灌洗液中 HCC 可携带 hema 标记）
  - lavage 模式：开启 HCC AUCell 模块
  - lavage 模式：报告中 Numbat CNV 证据权重升高
```

**优先级**：P2（架构层面改动，需要完整设计后实施）
**影响范围**：`configs/` schema、`python/config_utils.py`、`R/08_clinical_report.R`

---

### 【E】Numbat CNV 段与 HCC canonical CNV 比对 — 加入常规验证流程

**来源**：Oracle（P0 验证）+ Librarian（HCC CNV 特征文献）
**问题**：当前管道将 Numbat 肿瘤细胞计数直接作为数字报告，但未核验 CNV 段是否符合 HCC 已知图谱
**调整**：在 `R/08_clinical_report.R` 的 Numbat 集成部分，增加：
```
HCC canonical CNV 核验（自动）：
  检查 segs_consensus 中是否包含：
    - 1q gain（HCC 最常见，>70% 频率）
    - 8q gain（MYC 扩增）
    - 8p loss
    - 17p loss（TP53）
    - 4q loss
    - 16q loss

输出：
  numbat_hcc_cnv_match: TRUE/FALSE
  numbat_hcc_canonical_hits: [1q_gain, 8q_gain, ...]
  numbat_hcc_confidence: high/medium/low
```

**优先级**：P1
**影响范围**：`R/08_clinical_report.R` Numbat 集成段，audit JSONL schema

---

### 【F】VM-like Malignant Cells — CEC CNV 灰区重新归类

**来源**：Librarian（HCC vasculogenic mimicry 文献）
**问题**：当前 35 个 CEC 在 CNV 灰区（Z 中位 1.55）+ 10 个 EMT 标记，被保守归入 CEC；文献支持这可能是 HCC 血管模拟细胞（CDH5/VE-cadherin 阳性 HCC）
**调整**：
```
对 cec_cnv_grayzone 且 cec_emt_flagged 同时为真的细胞，
增加独立子标签 "VM-like (CEC+EMT+CNV-gray)"
在报告中附注"与 HCC vasculogenic mimicry 一致，建议验证"
```

**优先级**：P2（较低风险，不改变门控逻辑，只增加注释层）
**影响范围**：`R/08_clinical_report.R`（CEC 报告分组逻辑）

---

### 【G】报告文本修订 — Numbat 数字表述

**来源**：Oracle（撤回"1012 为主要指标"）
**问题**：当前建议将 Numbat 1012 作为主要报告指标过强，在无 HCC marker 验证的条件下存在高估风险
**调整**：
```
现状措辞（需避免）：
  "Numbat CNV 分析共识别到 1012 个肿瘤概率细胞，建议以 Numbat 数字为补充报告指标"

修订措辞：
  "Numbat CNV 分析在 1365 个评估细胞中识别到 1012 个具有肿瘤样 CNV 特征的细胞
  （p_cnv=0.908，12 条染色体，~999 Mbp）。
  由于灌洗液中正常多倍体肝细胞可产生类似 CNV 信号，
  且管道缺乏 HCC 专属表达验证，上述数字为上界估计。
  保守估计真实 HCC 细胞数量在 [待 P0A 比对后填写] 范围。"
```

**优先级**：P0（立即适用于本样本报告文本）

---

## 实施顺序

```
P0（当前，验证优先）
  └─ P0A：Numbat segs_consensus HCC canonical CNV 比对  ← 已完成（1q+/4q LOH/16q LOH 确认）
  └─ P0B：566 Diploid Baseline 细胞 AFP/GPC3/ALB 表达回溯
  └─ P0C：353 Numbat normal 细胞中 ALB/HNF4A 阳性比例（参考集质量核验）

P1（P0 完成后，需 benchmark 回归）
  └─ A：添加 HCC AUCell 模块  ← ⚠️ 暂缓（见补充审查）
  └─ B：补充 HCC-CTC 上皮替代路径（GPC3 平行门）
  └─ C：Hybrid-CTC 分类（hema_imprint+CNV+ 保留）  ← ⚠️ 暂缓（依赖 A）
  └─ E：Numbat HCC canonical CNV 比对自动化

P1 替代方向（已实施）
  └─ CNV-driven immune-imprinted visible pool：为 z_aneu + !any_leuko +
     has_hema_imprint + !already_classified 的 Numbat 级别验证细胞建立独立可见分类，
     不依赖 AUCell 表达信号，不并入 CTC 总数

P2（架构层面，排期实施）
  └─ D：specimen_type 分层配置
  └─ F：VM-like 子标签

即时（报告文本，不需要代码改动）
  └─ G：修订 Numbat 数字的报告措辞
```

---

## 关键参考文献

| 编号 | 文献 | PMID/DOI | 支持主张 |
|---|---|---|---|
| 1 | Nature Commun 2024, CD45+ CTC in HCC | PMID:38575612 | C（Hybrid-CTC）|
| 2 | Theranostics 2023, HCC-macrophage fusion | PMID:37554258 | C（Hybrid-CTC）|
| 3 | Nature Rev Gastroenterol Hepatol 2020, 肝细胞多倍体 | DOI:10.1038/s41575-020-0284-x | D（多倍体干扰）|
| 4 | Nature 2024, HCC 全基因组 CNV | DOI:10.1038/s41586-024-07054-3 | E（canonical CNV）|
| 5 | Sci Rep 2023, GPC3 HCC CTC | PMID:38012241 | A/B（HCC marker）|
| 6 | J Exp Clin Cancer Res 2021, HCC VM | PMID（见 Front Oncol 2022）| F（VM-like）|
