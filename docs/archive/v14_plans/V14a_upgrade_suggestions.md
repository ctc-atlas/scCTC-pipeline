# V14a 升级优化建议

> **文件地位**：这是 V14 系列的初步需求建议稿，尚未纳入正式代码实现。
> 正式策略变更必须通过 benchmark 回归后同步写入 `docs/rare_cell_strategy_v14.md`（待创建）。

---

## 问题 1：LP-CTC 门控优化

### 背景

真正的 SCLC 谱系可塑性（如向 YAP1 炎症/间质型转化）确实会发生**髓系拟态（Myeloid Mimicry）**，
但它们模仿的是巨噬/单核细胞或间质细胞（如表达 VIM、CD44、吞噬基因），
**绝无可能**从头开启骨髓造血最早期的**初级颗粒基因**。

**核心假设**：凡在 LP-CTC 候选细胞上检测到初级颗粒酶表达，即可用"颗粒蛋白一票否决"将其清除。

### 解决方案：两道防线

#### 防线 1：增设未成熟粒细胞排斥锁（`Immature_Neu` 基因集）

在 `configs/run_config.yaml` 的 `identity_axes` 下新增：

```yaml
Immature_Neu:
  - MPO    # 初级颗粒（髓过氧化物酶）
  - ELANE  # 初级颗粒（中性粒细胞弹性蛋白酶）
  - PRTN3  # 蛋白酶 3
  - AZU1   # 天青杀素 1
  - CAMP   # 抗菌肽
  - DEFA4  # 防御素
```

#### 防线 2：V14 代码修正 ── 提纯锚点克隆 + 严格否决

在 `R/08_clinical_report.R` 中修改 LP-CTC 逻辑，要求 Numbat 担保克隆具有足够的"纯正 CTC"浓度：

```r
# --- 补丁 A：计算未成熟粒细胞动态阈值 ---
dyn_thr_im_neu <- get_dynamic_threshold(v$immature_neu, anchor_mask, n_mads = 4)
is_immature_neu <- v$immature_neu > dyn_thr_im_neu

# --- 补丁 B：提纯 Numbat 担保克隆（拒绝极少数细胞带货全家）---
# 计算每个克隆中"经典 CTC/CTM"的数量与占比
clone_classic_ctc_count <- tapply(
  is_ctc_base | is_ctm, meta$Numbat_Clone, sum, na.rm = TRUE
)
clone_total_count <- tapply(
  rep(1, nrow(meta)), meta$Numbat_Clone, sum, na.rm = TRUE
)
clone_purity <- clone_classic_ctc_count / clone_total_count

# 要求克隆内至少有 3 个经典 CTC，且经典 CTC 纯度 > 5% 才能作为担保锚点
pure_anchor_clones <- names(clone_purity)[
  clone_purity > 0.05 & clone_classic_ctc_count >= 3
]

anchor_malignant_clones <- unique(meta$Numbat_Clone[
  (is_ctc_base | is_ctm) &
  !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone) &
  (meta$Numbat_Clone %in% pure_anchor_clones)  # 锁死锚点克隆纯度
])

# --- 更新 LP-CTC 逻辑 ---
is_lp_ctc <- safe_logical(
  guard_base &
  any_hema_moat &
  !((v$epi > dyn_thr_epi) | i_ne) &
  !is_immature_neu &               # 核心修复：一票否决未成熟粒细胞
  !is.na(meta$Numbat_Clone) &
  (meta$Numbat_Clone %in% anchor_malignant_clones)
)
```

### 预期效果

这套组合拳打完，未成熟粒细胞（高 MPO/ELANE 表达）将被从 LP-CTC 通道彻底清除，
留下来的将是真正发生间质/单核重编程的 LP-CTC 细胞。

---

## 问题 2：SCLC 专病维度增强

> **定位说明**：V14a 的底层设计哲学是"泛实体瘤平权"，但 SCLC 是极度异类的肿瘤
> （细胞极小、极易异质化、极易坏死）。以下 4 项构想专为 SCLC 队列设计，
> 建议以独立分支（如 `sclc-oracle` 专版）或 per-sample config 开关实施。

### 构想 1：将 SCLC-P（簇细胞样）和 SCLC-Y（间质型）提权至"初级身份轴"

**背景**：SCLC P 型（POU2F3+）和 Y 型（YAP1+）本身极少甚至不表达 EpCAM 和 NE 标志物。
当前仅在 AUCell 层打分，依赖 LP-CTC 黑箱打捞，效率低且易产生假阴性。

**提议重构**：将 P 型和 Y 型建构为并列于 `v$epi` 和 `v$ne` 的**一级门控通道**：

```r
i_tuft <- v$sclc_p > dyn_thr_p   # SCLC-P: POU2F3, TRPM5, ...
i_yap  <- v$sclc_y > dyn_thr_y   # SCLC-Y: YAP1, AXL, ...

# SCLC 四大亚型身份全面平权，主动抓取，而非被动打捞
any_sclc_identity <- (v$epi > dyn_thr_epi) | i_ne | i_tuft | i_yap
```

**建议新增基因集**（`configs/run_config.yaml`）：

```yaml
SCLC_P_Tuft:
  - POU2F3  # Tuft/SCLC-P 主调控 TF
  - TRPM5   # 味觉受体通道（Tuft 特征）

SCLC_Y_Mesenchymal:
  - YAP1    # YAP1 亚型驱动 TF
  - AXL     # 间质型酪氨酸激酶受体
```

---

### 构想 2：有条件解禁 SCLC 金标准 ── CD56（NCAM1）

**背景**：在泛癌种管线中，NCAM1 因外周血 NK 细胞引发大量假阳性而被排除。
但在临床病理学中，CD56 是确诊 SCLC 最硬核的标志物。

**提议重构**：在 SCLC 管线中，给 CD56 挂载极致的免疫排斥锁后予以解禁：

```r
# 只要彻底没有 NK 细胞或 T 细胞的核心武装，高表达 CD56 就是 SCLC
i_ncam1_pure <- (counts["NCAM1", ] > 0) &
                !(v$nk > dyn_thr_nk | counts["NKG7", ] > 0 | counts["CD3D", ] > 0)

i_ne_total <- i_ne | i_ncam1_pure  # 将纯净的 CD56 并入强 NE 轴
```

**注意事项**：此逻辑必须仅在 `target_tumor_type: "SCLC"` 或专属 config flag 下激活，
不能进入泛癌管线。

---

### 构想 3：针对"燕麦细胞（Oat cells）"的 Python Phase 0 特赦协议

**背景**：SCLC 细胞核质比极高（胞浆极少），RNA 总量低，血液循环中易凋亡，
线粒体百分比（MT%）往往居高不下。常规 QC 会大量误杀真实 SCLC 微栓子（CTM）。

**提议重构**：在 `python/01_qc_ambient.py` 的 rescue 协议中新增 SCLC 高凋亡免死通道：

**触发条件**：  
- MT% ≥ 30-40%（甚至更高），或 `nFeature < 500`  
- **且** 以下 SCLC 金标准基因中任意一个有强特征：`SYP`、`INSM1`、`DLL3`、`ASCL1`

**处理方式**：强制标记为 `Apoptotic_SCLC`，绕过标准 QC 剔除门。

> **设计哲学**：对 SCLC 而言，高凋亡是特征，不是 Bug。

---

### 构想 4：化敌为友 ── 将未成熟粒细胞重分类为 `Paraneoplastic_PMN_MDSC`

**背景**：SCLC 患者外周血中涌现的未成熟中性粒细胞，是副肿瘤免疫抑制的副产物，
本质是 **副肿瘤多形核髓源性抑制细胞（Paraneoplastic PMN-MDSC）**。

**提议**：在问题 1 中将其从 LP-CTC 排除之后，不要删除这类细胞，
而是在 MDSC 通道中为其单独开辟独立分类：

| 指标 | 临床意义 |
|------|---------|
| 外周血 Paraneoplastic PMN-MDSC 丰度 | 与 PD-L1 免疫治疗耐药性正相关 |
| 外周血 Paraneoplastic PMN-MDSC 丰度 | 与 Tarlatamab（DLL3 双抗）治疗 CRS 风险正相关 |

**临床价值**：这群细胞的丰度是 SCLC 独特的液态活检 Biomarker，具有商业和转化医学价值。

---

## 变更范围汇总

| 模块 | 变更 | 优先级 | 适用范围 |
|------|------|--------|---------|
| `configs/run_config.yaml` | 新增 `Immature_Neu` 基因集 | 必须 | 所有样本 |
| `R/08_clinical_report.R` | 动态 `dyn_thr_im_neu` + LP-CTC 否决 | 必须 | 所有样本 |
| `R/08_clinical_report.R` | 克隆纯度门控（purity > 5%, count ≥ 3） | 必须 | 所有样本 |
| `configs/run_config.yaml` | 新增 `SCLC_P_Tuft` / `SCLC_Y_Mesenchymal` 基因集 | 可选 | SCLC 队列 |
| `R/08_clinical_report.R` | `i_tuft` / `i_yap` 一级轴 + `any_sclc_identity` | 可选 | SCLC 队列 |
| `R/08_clinical_report.R` | 条件解禁 NCAM1/CD56 + NK 排斥锁 | 可选 | SCLC 队列 |
| `python/01_qc_ambient.py` | SCLC Apoptotic rescue 通道（高 MT + NE 强） | 可选 | SCLC 队列 |
| `R/08_clinical_report.R` | 新分类：`Paraneoplastic_PMN_MDSC` | 可选 | SCLC 队列 |
| `docs/rare_cell_strategy_v14.md` | 策略文档（需同步创建） | 必须 | 所有变更 |
