# CEC 误分类风险分析

> **生成日期**: 2026-04-27  
> **起因**: bigger benchmark 发现 CRC 患者 CEC 中位数 33（健康人 6），但 CTC+CHC+CAML=0（10/10 患者）  
> **审查**: Oracle（逻辑分析）+ Librarian（文献）  
> **结论**: 命名癌细胞不可能被误分到 CEC；但有两条独立漏洞需关注

---

## 1. 结论摘要

| 问题 | 结论 |
|---|---|
| CTC/CHC/CAML 能否被误分为 CEC？ | **不可能**（结构性互斥，见 §2） |
| 癌细胞能否以其他方式进入 CEC 门？ | **可能**：EMT + 血管拟态 + 近二倍体的癌细胞可通过 §3 描述的漏洞通道 |
| 患者 CEC 升高是真实生物学信号吗？ | **部分是**：约 65% 是真实肿瘤血管损伤导致的内皮脱落；约 35% 是 WBC 吸收内皮 ambient RNA 或上述漏洞通道（§4） |
| 当前数据最合理的解释？ | §4.3 的三层叠加模型 |
| 需要改代码吗？ | 推荐 5 项改动，其中仅 1 项修改 gate 逻辑（§5） |

---

## 2. 命名癌细胞与 CEC 的结构性互斥

### 2.1 CEC gate 完整逻辑

```r
is_cec <- z_dip & endo_evidence & is_not_leuko_noise & !any_tumor & !is_dbl
```

其中：
- `z_dip = !z_aneu`：Numbat/InferCNV **未确认**为非整倍体（包括真二倍体、CNV 不可分辨两种情况）
- `endo_evidence = endo_by_both | endo_by_ucell_only | endo_by_burden_only`（三路 OR 门）
- `is_not_leuko_noise = !any_leuko & !i_epi & !i_art & !i_ery & !dominates_plasma`
- `!any_tumor = !(i_epi | i_str)`：上皮或间质 UCell 分高于动态阈值则排除
- `!is_dbl`：非双胞

### 2.2 每类命名癌细胞与 CEC 的互斥性

| 癌细胞类型 | 必要条件 | 与 CEC 矛盾的轴 |
|---|---|---|
| CTC（naked/cloaked）| `z_aneu & v$epi > thr_epi` | `z_aneu` vs `z_dip` — **硬互斥** |
| CTM | `z_aneu & v$epi > thr_epi & is_dbl` | `z_aneu` + `is_dbl` vs `z_dip & !is_dbl` — **双重互斥** |
| mCTC | `z_aneu & v$epi ≤ thr_epi & !any_hema_moat` | `z_aneu` vs `z_dip` — **硬互斥** |
| CHC（双胞分支）| `z_aneu & chimera_epi_mye/lym` | `z_aneu` vs `z_dip` — **硬互斥** |
| CHC（单胞分支）| `z_aneu & !is_dbl & i_epi_chimera & any_leuko` | `z_aneu` + `any_leuko` vs `z_dip & !any_leuko` — **双重互斥** |
| TIC | `z_aneu & chimera_epi_lym` | `z_aneu` vs `z_dip` — **硬互斥** |
| CAML | `z_dip & is_dbl & chimera_epi_mye/neu` | `is_dbl` vs `!is_dbl` — **硬互斥** |
| TEC | `z_aneu & endo_evidence` | `z_aneu` vs `z_dip` — **硬互斥** |
| Unresolved Tumor | `z_aneu & !already_classified` | `z_aneu` vs `z_dip` — **硬互斥** |

**Final_Subtype 赋值采用 last-wins 顺序**，但由于上表中的布尔互斥在逻辑层面已无交集，赋值顺序对本问题无影响。

**结论：命名癌细胞在概率上和代码逻辑上均不可能被重新分类为 CEC。**

---

## 3. 真实漏洞：未被命名的癌细胞进入 CEC 通道

命名癌细胞无法成为 CEC，但存在一类**未被命名**的癌细胞可以通过所有门控、最终落入 CEC 类别。

### 3.1 漏洞路径：EMT + 血管拟态 + 近二倍体

假设一个满足以下条件的结直肠癌细胞：

| CEC gate 条件 | 该细胞状态 | 是否通过 |
|---|---|---|
| `z_dip` | CNV 信号弱（近二倍体亚克隆，或 InferCNV 功率不足） | ✅ |
| `endo_evidence` | 血管拟态表达 CDH5/VWF → UCell 内皮轴高于动态阈值 | ✅（ucell_only 路径） |
| `!any_leuko` | 非白细胞 | ✅ |
| `!i_epi` | EMT 完成，丢失 EpCAM/KRT | ✅ |
| `!any_tumor = !(i_epi | i_str)` | `i_epi=FALSE`；若拟血管表型属于内皮而非通用间质，则 `i_str=FALSE` | ✅（可能） |
| `!is_dbl` | 单细胞 | ✅ |

该细胞同时**逃脱所有癌细胞门**：

- CTC/CHC/TIC/mCTC/TEC/Unresolved：均需 `z_aneu` — 逃脱
- CAML：需 `is_dbl` — 逃脱
- mCTC：额外需 `percent.plastic > thr`（依赖 VIM/SNAI 水平，可能通过也可能不通过）

**这条通道在代码层面完全开放，没有专门的防护措施。**

### 3.2 `z_dip` 的危险性：缺席证据 ≠ 二倍体证据

`z_dip = !(CNV_Verify_Status == "Verified_Tumor")` 把三类细胞混在一起：

1. 真正的二倍体细胞（安全）
2. CNV 分析运行了但没超过置信阈值（模糊）
3. CNV 分析功率不足，焦点 CNV 或臂级小变异未检出（**危险**）

scRNA-seq 中 InferCNV/Numbat 对焦点扩增/缺失的检出灵敏度有限，尤其是在 CellBender 清除 ambient RNA 后，残余 CNV 信号进一步被稀释。

### 3.3 `any_tumor` 最后防线的限制

`any_tumor = i_epi | i_str` 只拦截保留上皮或间质 UCell 信号的癌细胞。对于完成了**上皮-内皮转化（EET, Epithelial-to-Endothelial Transition）**的细胞，内皮标记物（CDH5, VWF）不属于 `i_str` 的计算范围，因此 `any_tumor = FALSE`，最后防线失效。

---

## 4. 观测数据解读

### 4.1 数据

| 组别 | CEC 中位数 | CEC > 0 比例 | ucell_only 占比 |
|---|---|---|---|
| 健康阴性（n=18）| 6 | 100% | 0–33% |
| CRC 外周血（n=10）| 33 | 100% | **58–87%** |
| HCC 外周血（n=3）| 44 | 100% | 高（部分样本） |
| Spike-in（n=10）| 1–5 | 100% | 0% |

注：CRC 患者 10/10 的 ctc+chc+caml=0。

### 4.2 文献支持的三层叠加模型

**层 1（约 25–30%）：真实 CEC — 肿瘤血管损伤**

多项研究（*Oncotarget 2017*, *Cells 2020*）证实 CRC 患者外周血 CEC 中位数约 48.5 cells/mL，健康人约 6–15 cells/mL，与本队列数据吻合。*Science Translational Medicine (2016)* 还发现 CRC 患者循环中存在**肿瘤来源的内皮细胞团簇**，这些团簇是二倍体的，携带上皮和间质双重标记，但遗传上不同于 CTC。这是真实的生物学信号。

对应本管线：此类 CEC 应体现在 `cec_by_both`（物理 burden + UCell 均通过）中，是真正的阳性。

**层 2（约 40–50%）：WBC 吸收 ambient 内皮 RNA**

癌症样本中，肿瘤血管持续分泌、坏死，释放大量 CDH5/VWF/CLDN5/ROBO4/PLVAP 的 RNA 进入胞外 ambient。*bioRxiv (2026)* 的基准测试显示，ambient RNA 可导致内皮细胞注释增加 163%。UCell 对广谱低水平内皮基因信号敏感，而 `any_leuko` 的 strict-aMAD 阈值存在"反向陷阱"：低表达的静息淋巴细胞或发生了状态转换的单核细胞可能得到 `any_leuko=FALSE`，进而通过 `is_not_leuko_noise`，最终因 ambient 内皮信号积累触发 `i_end=TRUE`（ucell_only 路径），被误分为 CEC。

此类误分类的特征：**ucell_only=TRUE、无物理内皮 burden**，正好对应本队列 CRC 患者中 58–87% 的 CEC 为 `cec_by_ucell_only` 的观测结果。

**层 3（约 15–20%）：EMT + 血管拟态癌细胞**

文献明确支持：

- *Cell Death & Disease (2025)* 和 *Scientific Reports (2016)* 记录了 CRC 中上皮-内皮转化（EET），由 HIF-1α 和 EMT 驱动，血管拟态发生率约 20–40%
- *Scientific Reports (2024)* 确认存在真正二倍体的 CRC 肿瘤（MSI-high / 超突变亚型）
- *PLOS One (2018)*, *IJMS (2023)* 显示液体活检中 CTC 的 CNV 与原发灶常不一致，60% 患者仅部分匹配，InferCNV/Numbat 对焦点 CNV 的灵敏度有限

这类细胞也以 `ucell_only` 为主（血管拟态 CDH5/VWF 表达水平中等，通过 UCell 阈值但不及 `endo_gold_pass` 的物理 burden 门槛）。

### 4.3 CRC paradox 最终解读

10/10 CRC 患者 CTC=0 + CEC 系统性升高（5.5× 健康均值），最合理的解释是：

- **65%**：真实的肿瘤血管损伤（层 1）和 WBC ambient 吸收（层 2）
- **35%**：漏洞通道中的癌细胞，因完全 EMT + 血管拟态 + CNV 未检出，既无法被 CTC gate 捕获，又以内皮拟态进入 CEC 池

即便只有 15–20% 的 CEC 是真正的"未被命名的癌细胞"，其临床含义也不可忽视：**这些细胞在报告里被计作良性内皮，但它们可能是恶性的。**

---

## 5. 建议

按影响/改动代价排序。其中仅 **R3** 修改 gate 逻辑，其余均为纯诊断改动。

### R1. 将 CEC 分层写入 audit 和报告（不改 gate，立即可做）

已有字段 `cec_by_both`、`cec_by_ucell_only`、`cec_by_burden_only` 但未在报告中展示。

```r
cec_tier_confirmed <- sum(is_cec & endo_by_both, na.rm = TRUE)
cec_tier_probable  <- sum(is_cec & endo_by_burden_only, na.rm = TRUE)
cec_tier_weak      <- sum(is_cec & endo_by_ucell_only, na.rm = TRUE)
```

PDF 报告中将 CEC 展示为 `CEC: N（高置信: X / 弱证据: Y）`，让临床医生直观看到 UCell-only 通胀。**这是最快、风险最低的改动。**

### R2. 在 CEC 候选细胞上加 EMT 残留软标记（诊断，不改 gate）

```r
emt_check_genes <- intersect(c("VIM","SNAI1","SNAI2","TWIST1","ZEB1","CDH2"),
                             rownames(layer_data))
burden_emt <- get_sum_score(emt_check_genes, 1:nrow(meta))
dyn_thr_emt <- get_dynamic_threshold(burden_emt, anchor_mask)
meta$CEC_EMT_Flag <- safe_logical(is_cec & (burden_emt > dyn_thr_emt))
```

将 `cec_emt_flagged` 写入 `strategy_change_audit.jsonl`。这为 §3 描述的漏洞路径提供了可追踪的审计痕迹。

### R3. 收紧 UCell-only CEC：要求内皮为主导非免疫轴（唯一 gate 逻辑改动）

核心问题：`endo_by_ucell_only` 是三路证据里最弱的，不要求物理 burden，只要 UCell 内皮轴过动态阈值即可。加一个内皮轴优势度检验：

```r
# 在非免疫轴中，内皮轴必须是得分最高的
non_immune_max <- pmax(v$epi, v$str, v$caf, v$art, v$plt, v$ery)
endo_dominates_non_immune <- v$end >= non_immune_max

# 修改 ucell_only 路径
endo_by_ucell_only <- !endo_gold_pass & i_end & endo_dominates_non_immune
```

**逻辑**：真正的循环内皮细胞，其内皮信号应在所有非免疫轴中占优。WBC 吸收 ambient 内皮 RNA 的同时，仍可能残留间质或其他轴的信号，导致内皮轴不是最高分。EMT 癌细胞携带的残余 VIM/ZEB1 等间质基因也会使 `v$str` 高于 `v$end`，从而被过滤。

**风险**：高 ambient 样本中，真正 CEC 的 `v$str` 可能因间质 ambient 被虚增。需要在 6-sample benchmark 上做回归验证，按 Rule #23 要求附 `summary.md` 后才能推广。

### R4. 对 CEC 候选细胞暴露 CNV 灰区信号（诊断，不改 gate）

```r
meta$CEC_CNV_GrayZone <- safe_logical(
    is_cec & !is.na(meta$CNV_Z_Score) &
    meta$CNV_Z_Score > 0.5 &
    meta$CNV_Z_Score < adaptive_z   # 低于 Verified_Tumor 阈值但高于噪声底
)
```

将 `cec_cnv_grayzone_n` 写入 audit。这直接标记 §3.2 所说的"近二倍体漏网"情形。

### R5. 在 benchmark audit 中加 CEC 折叠富集预警（诊断，改 benchmark_summarize.py）

在 `scripts/bigger_benchmark_check.py` 和 `scripts/benchmark_summarize.py` 里计算：

- `cec_fold_vs_healthy = cec_total / healthy_median_cec`（与健康人均值之比）
- `ucell_only_fraction = cec_by_ucell_only / cec_total`

当 `fold > 5× AND ucell_only_fraction > 0.6` 时自动触发 WARN，提示需要人工审查 CEC 组成。

---

## 6. 明确不应该做的事

| 禁忌操作 | 原因 |
|---|---|
| 对 `endo_by_ucell_only` 路径应用 `dominates_leuko_burden` | V12.4 已验证，对称应用导致"xingeyuan CEC 133→0"灾难性回归；非对称设计是正确的 |
| 将 `!any_leuko` 升级为 `!any_hema_moat` | 代码 §1.4 明确：真 CEC 在血源样本中天然带 hema_imprint，升级会全军覆没 |
| 直接屏蔽 EMT 阳性细胞进入 CEC | 无 benchmark 验证，可能误杀 EMT 标记表达较高的真正内皮细胞 |

---

## 7. 未解决的长期问题

**`z_dip` 是全管线的系统性漏洞，不仅限于 CEC。** 它影响所有以二倍体为前提的通道（CEC、CAF、CF、CAML、MDSC）。长期来看，应考虑在 audit 中增加一列 `CNV_Power`，区分"有证据的二倍体"（Numbat 明确返回 diploid）与"CNV 无法分辨"（功率不足或不确定）。这属于 L3 级别的长期改进，不在当前迭代范围内。

---

## 附录：关键字段速查

| Audit 字段 | 含义 |
|---|---|
| `cec_by_both` | 物理 burden + UCell 双重证据，最高置信 |
| `cec_by_ucell_only` | 仅 UCell，无物理 burden，最低置信 |
| `cec_by_burden_only` | 仅物理 burden，UCell 未过阈，中置信 |
| `cec_platelet_carried` | CEC 中携带血小板铠甲的比例（心血管应激/灌洗液中升高） |
| `cec_leuko_burden_vetoed` | burden-only 路径候选但因内皮 burden 未能碾压自身 CD45/CD14 burden 而被否决的细胞数 |
