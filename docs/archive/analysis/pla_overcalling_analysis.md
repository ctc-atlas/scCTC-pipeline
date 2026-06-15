# PLA 高报率根因分析

> **生成日期**: 2026-04-28
> **起因**: 全量 47 个样本中几乎每个样本都检出大量血小板-白细胞聚集体 (PLA)，
> 全量 3483 PLA / 430454 细胞 = 0.81%，最高单样本 341 个
> **审查**: 数据探查（Sisyphus）+ Oracle（逻辑分析）+ Librarian（文献核查）
> **结论**: 门控存在三条已知缺陷 + 两条被遗漏的放大器；Ficoll 反例方向错误；
> 当前 0.81% 检出率文献支持为生物学合理范围，上限样本存在技术放大成分。
> 2026-04-29 已落地首轮修正: plt/epi chimera aMAD 拆分、PLA platelet burden 锁、
> Platelet 轴移除 B2M；具体行为仍需 6 样本 benchmark 回归确认。

---

## 1. 结论摘要

| 问题 | 结论 |
|------|------|
| PLA 大量出现的主要原因？ | 三条门控缺陷叠加（见 §3），但并非全为假阳 |
| `pla_total == chimera_pla_leuko_total` 在 37/47 样本成立是否异常？ | 正常——WBC 恒为二倍体且不含上皮信号，z_dip/!is_caml 本就不筛选 |
| 0.81% 的检出率是否偏高？ | **不能直接判为高报**——流式 PLA 与 DLD-scRNA 捕获分母不同；当前率处于生物学可解释范围 |
| Ficoll 样本 PLA=341 说明是技术噪声吗？ | **方向相反**——Ficoll 富集真实 PLA（见 §4.3） |
| 需要改代码吗？ | 已落地首轮 3 项改动: burden 锁、B2M 移除、epi/plt 参数拆分；白细胞谱系升级暂缓 |
| 改动后必须做什么？ | 跑 6 样本 benchmark 回归，重点检查 PLA、CAML/CHC/TIC、CEC/TEC 和 negative controls |

---

## 2. 门控逻辑回顾

```r
# R/08_clinical_report.R §3.4

is_dbl          <- Doublet_Score > 0.25              # Scrublet 软标记，硬编码
i_plt_chimera   <- v$plt > dyn_thr_plt_chimera
                   # get_dynamic_threshold(v$plt, anchor_mask, n_mads=plt_chimera_n_mads)
has_hema_imprint <- gm("Identity_Hema_Imprint") > 0  # PTPRC/CD34/CD14/ITGAM/CXCR4 UCell > 0
burden_plt_core <- sum_log_norm(PPBP, PF4, ITGA2B, GP9, SELP, GP1BA)
i_plt_burden    <- burden_plt_core > dyn_thr_plt_burden
z_dip           <- CNV_Z_Score < aneuploidy_threshold # WBC 恒 TRUE

is_chimera_pla_leuko <- is_dbl & i_plt_chimera & has_hema_imprint & i_plt_burden
is_pla           <- z_dip & is_chimera_pla_leuko & !is_caml
```

**血小板特征基因面板**（`val_plt`，16 基因；2026-04-29 已移除 B2M）：
PPBP, PF4, GNG11, ITGA2B, TUBB1, SDPR, GP9, SPARC, CLU, NRGN,
TREML1, SELP, GP1BA, PLEK, ITGB3, MPL

历史 `dyn_thr_plt_chimera` 全量实测范围：0.050–0.111；2026-04-29 起
生产配置使用独立 `plt_chimera_n_mads=3`，并叠加 `dyn_thr_plt_burden`。

---

## 3. 三条门控缺陷

### 3.1 `has_hema_imprint > 0` —— 缺少正向白细胞谱系验证层

**实测数据**：全量 47 个样本 `hema_imprint_positive_total` 占比 **37–99%**，
绝大多数样本 > 89%。

**根因**：`has_hema_imprint` 的**设计目的**是排除非造血细胞嵌合（与 CAML 的 winner-takes-all
架构对称），而非正向筛选特定白细胞谱系。PTPRC（CD45）在几乎所有外周血白细胞上强表达，
UCell > 0 的触发门槛极低（任意 1 个 UMI 进入 rank 即可触发）。

**历史后果**：在外周血中该条件形同虚设，PLA 门控事实上退化为：

```
is_chimera_pla_leuko ≈ is_dbl & i_plt_chimera
```

**对比 CAML**：CAML 有 `winner-takes-all on mye/neu/lym` 作为正向谱系分辨层；
PLA 缺少对应的"哪种白细胞"验证，导致任何 doublet 只要有血小板信号就能入门。
2026-04-29 修正后, PLA 仍不升级到 strict 白细胞谱系门，以避免真实 PLA 假阴性；
改由 platelet burden 多基因锁处理血小板侧假阳性。

---

### 3.2 `i_plt_chimera` n_mads=2 门槛过低 —— 叠加两个放大器

**已知问题**：n_mads=2 在 platelet ambient RNA 高背景下过于宽松。

**放大器 A — anchor_mask 自选择偏差（严重）**

```r
anchor_mask <- z_dip & !is_dbl & has_hema_imprint &
    (v$plt < 0.1)   # ← 主动排除 plt 信号偏高的细胞
```

当 platelet ambient RNA 广泛抬高 `v$plt` 时，anchor 被限制为信号最低的子集。
对这个偏低分布求 median + 2×MAD，`dyn_thr_plt_chimera` **系统性低估**真实
WBC 群体的血小板背景。这是自强化循环：

```
ambient 越高 → anchor 越被偏向低端 → 阈值越低 → 更多细胞触发 i_plt_chimera
```

**放大器 B — B2M 面板污染（严重）**

B2M（β₂-微球蛋白）是所有有核细胞 UMI 最丰富的基因之一。UCell 基于 rank，
B2M 几乎恒定排入每个细胞的 top ranks，等于给**所有细胞**的 `Identity_Platelet`
评分提供了一个**常量增益底板**，压缩了真血小板与 ambient+B2M 虚增之间的信噪间距。
该项已在 2026-04-29 从主配置、全量配置和测试配置的 Platelet 轴移除。

类似问题（但较弱）：CLU 和 SPARC 也在多种免疫细胞中泛表达。

---

### 3.3 Scrublet 无法区分技术双胞与生物 PLA

**Scrublet 的根本局限**：Scrublet 模拟合成双胞时随机配对观测细胞，
血液中血小板含量高的样本会产生大量 WBC+platelet 合成配对，导致高血小板信号
细胞被系统性打高 doublet score。真实的血小板-白细胞物理聚集体与合成双胞的
转录组分布几乎不可区分。

**注意**：`chimera_pla ≈ scrublet_dbl` 是**构造性相关**，不是独立证据——
`is_chimera_pla_leuko` 的第一条就是 `is_dbl`，PLA 本来就是 doublet 严格子集。
真正需要的数字是：**`is_dbl` 细胞中 `i_plt_chimera` 的命中率**。

**z_dip 和 !is_caml 无额外筛选力**（符合预期，不是 bug）：
所有 WBC 均为二倍体，血小板主导细胞不含上皮信号，所以这两个条件
对 WBC doublets 必然全部通过——37/47 样本 `pla_total == chimera_pla_leuko_total`
是正确的设计行为。

---

## 4. 对观测现象的重新解读

### 4.1 全量数据汇总

| 样本类型 | 代表样本 | PLA | 总细胞 | PLA% |
|----------|----------|-----|--------|------|
| 大型癌症样本 | CTC-20250210-1 | 246 | 13586 | 1.81% |
| 大型 RM 样本 | RM260318-4 | 284 | 16405 | 1.73% |
| 高双胞健康样本 | WBC-20250821-3 | 278 | 24114 | 1.15% |
| **Ficoll 分离** | WBC_20250305_Ficol | **341** | 19166 | **1.78%** |
| HeLa spike-in | WBC-20250725-1 | 1 | 2480 | 0.04% |
| A549 spike-in | WBC-20251014-1 | 4 | 1852 | 0.22% |

### 4.2 Spike-in 样本 PLA 极少的解释

- 样本规模小（1852–2480 细胞），Scrublet 绝对双胞数少（11–20）
- 肿瘤细胞系稀释了 hema_imprint 占比（54–73%），但总 WBC 数量仍有限
- 小样本 + 少双胞 = 极少 PLA；与 §3.3 一致

### 4.3 Ficoll 样本 PLA 最高的解释（原分析方向错误）

> ⚠️ **原分析错误**："Ficoll 去除了血小板，所以 PLA=341 说明是技术噪声"

**正确解释**：
- Ficoll 密度梯度去除的是**游离血小板**（低密度，浮于上层）
- PLA 密度接近 PBMC（约 1.077 g/mL），**与单核细胞共同沉降**到界面层
- 文献表明：Ficoll 实际上**富集**了真实生物学 PLA，同时消除了游离血小板 ambient RNA

因此 WBC_20250305_Ficol PLA=341（全量最高）**支持**真实生物学 PLA 的存在，
同时 Ficoll 消除了背景血小板 RNA 噪声 — 这部分细胞可能是质量最好的 PLA 信号。

### 4.4 当前 0.81% vs 生理预期

文献报告健康人外周血 PLA 约占 WBC 总数的 **2–8%**（静息状态 2–3%，
炎症/肿瘤状态可升至 8% 以上），但这些数字主要来自流式检测，和
DLD 捕获后的 scRNA 可识别 PLA 不是同一分母。当前全量检出率 0.81%
不应直接解读为离谱高报；过度收紧门控存在**假阴性风险**，可能丢失
真实的炎症/血栓信号。

---

## 5. 改进建议（Oracle 评级）

### 优先级 #1 — 添加 platelet burden 多基因锁（已落地，仍需 benchmark）

参照 `endo_gold_pass`（CEC/TEC 门控）和 `has_caf_imprint`（CAF 门控）的已有模板，
为 PLA 的血小板侧增加物理 burden 验证：

```r
# 核心血小板专属基因（去除 B2M/SPARC/CLU 等泛表达基因）
plt_core_genes <- c("PPBP", "PF4", "ITGA2B", "GP9", "SELP", "GP1BA")
burden_plt <- get_sum_score(plt_core_genes, 1:nrow(meta))
dyn_thr_plt_burden <- get_dynamic_threshold(
    burden_plt, anchor_mask, n_mads = strict, min_floor = 0
)

# 修改后的 PLA 候选门控
is_chimera_pla_leuko_pre_burden <- is_dbl & i_plt_chimera & has_hema_imprint
is_chimera_pla_leuko <- is_chimera_pla_leuko_pre_burden &
                        (burden_plt > dyn_thr_plt_burden)
```

**理由**：ambient PPBP/PF4 单基因可以哄抬 UCell rank；但 6 个专属基因的 log-norm
求和受 ambient 抬升有限，物理粘附的血小板才会使多基因共表达显著升高。

### 优先级 #2（并行）— 从面板移除 B2M，考虑移除 CLU/SPARC（B2M 已落地）

修改 `configs/run_config.yaml`（以及 `run_config_full.yaml`）中的 `identity_axes.Platelet`：

```yaml
# 改前（当前）
Platelet:
  - PPBP
  - PF4
  - GNG11
  - ITGA2B
  - TUBB1
  - SDPR
  - GP9
  - SPARC       # 泛间质，建议移除
  - CLU         # 泛表达，建议移除
  - NRGN
  - TREML1
  - SELP
  - GP1BA
  - PLEK
  - ITGB3
  - MPL

# 改后（建议）
Platelet:
  - PPBP
  - PF4
  - GNG11
  - ITGA2B
  - TUBB1
  - SDPR
  - GP9
  - NRGN
  - TREML1
  - SELP
  - GP1BA
  - PLEK
  - ITGB3
  - MPL
  # 已移除: B2M（泛有核细胞）
  # 暂保留观察: SPARC（泛间质/髓系), CLU（泛表达）
```

**注意**：任何修改 `identity_axes.Platelet` 的改动都会影响 `Identity_Platelet` UCell 评分，
进而影响 `i_plt`、`any_blood`、`is_not_leuko_noise`（CEC/TEC）等多条下游门控。
**必须通过 6 样本 benchmark 回归验证**。

### 优先级 #2（并行）— 拆分 chimera_n_mads 为 epi/plt 独立参数（已落地）

当前 `chimera_n_mads` 同时控制 `dyn_thr_epi_chimera` 和 `dyn_thr_plt_chimera`（L447–449）。
提升 plt 侧严格度必须先拆分，否则会同时收紧 epi 侧并引发 CAML 假阴性。

```yaml
# configs/run_config.yaml
thresholds:
  amad:
    chimera_n_mads: 2        # 保留 epi 侧（CAML/CHC/TIC 使用）
    plt_chimera_n_mads: 3    # ← 新增 plt 侧独立参数，建议 3–4
```

```r
# R/08_clinical_report.R
mads_chimera     <- thr$amad$chimera_n_mads     %||% 2
mads_plt_chimera <- thr$amad$plt_chimera_n_mads %||% mads_chimera  # 向后兼容
dyn_thr_epi_chimera <- get_dynamic_threshold(v$epi, anchor_mask, n_mads = mads_chimera)
dyn_thr_plt_chimera <- get_dynamic_threshold(v$plt, anchor_mask, n_mads = mads_plt_chimera)
```

### 优先级 #3 — 升级 hema_imprint 为具体白细胞谱系（风险中等，暂缓）

将 `has_hema_imprint` 替换为至少一个具体谱系的 winner-takes-all 判断：

```r
# 方案（待 T1 数据积累后评估）
has_leuko_lineage <- i_mye | i_lym | i_neu
is_chimera_pla_leuko <- is_dbl & i_plt_chimera & has_leuko_lineage & (burden_plt > dyn_thr_plt_burden)
```

**风险**：`i_mye/i_lym/i_neu` 使用严格 aMAD 天花板；真实 PLA 中白细胞侧信号被血小板
稀释后可能低于天花板 → 假阴性。建议等优先级 #1/#2 运行 1–2 个 release 周期后再评估。

### ⛔ 不推荐 — 全局升高 chimera_n_mads（CAML 假阴性风险高）

直接升高 `chimera_n_mads`（当前=2）会**同时**收紧 epi_chimera 阈值，
CAML 免疫侧因双胞稀释本就偏低，会被进一步误杀。必须先完成参数拆分（优先级 #2）。

---

## 6. 下游影响评估

| 分类通道 | 是否受 PLA 高报影响 | 说明 |
|----------|---------------------|------|
| CTC / CTM / mCTC | **无** | 要求 z_aneu，与 z_dip 互斥 |
| CAML | **无** | `is_pla` 显式排除 `is_caml`（L615）；CAML 要求 epi_chimera 而非 plt_chimera |
| CHC / TIC | **无** | 同 CAML，epi_chimera 独立通道 |
| CEC / TEC | **轻微间接** | V13 中 CEC/TEC 不再消费 `!any_blood`，不会因 `i_plt` 直接误排；但 Platelet 轴变动仍可能通过 `v$plt` 参与 `endo_dominates_non_immune`、携带血小板审计和图表分层 |
| Technical Doublet 统计 | **有影响** | PLA 吸收了部分本应入 "Technical Doublet (Discard)"（L1035）的细胞，doublet discard 计数偏低，影响 QC 指标准确性 |
| Pan-leuko | **无** | WBC 分类不涉及 PLA 通道 |

---

## 7. 实施前置条件

1. **拆分 chimera_n_mads 参数**（已完成）——保证 epi 侧不被误伤
2. **benchmark 回归**（每次 config/代码改动后必须通过；本轮仍待运行）：
   - `bash scripts/run_benchmark.sh --label pla_v1`
   - 检查 `caml_total`、`chc_total`、`ctc_total` 无回归
   - 检查 `pla_total` 在健康对照中是否合理下降
   - 检查 `cec_total`（B2M 移除后的 CEC 间接影响）
3. **Ficoll 样本作为正向验证集**：优化后若 WBC_20250305_Ficol PLA 仍较高，
   说明确为真实生物学信号，应保留；若大幅下降，说明主要是 burden 假阳

---

## 8. 文献核查（Librarian 结果）

### 8.1 Librarian 最终判断

> "Observed PLA-like events are consistent with known circulating
> platelet–leukocyte aggregates, but their absolute rate may be inflated
> by microfluidic handling and ambient platelet RNA; orthogonal
> validation is needed."
>
> 0.1–1.8% PLA / 捕获细胞 **生物学上合理**，但上限样本可能被 DLD 处理、
> 停留时间、剪切力、ambient platelet RNA 以及 doublet calling 共同放大。

### 8.2 Q1 — 健康及肿瘤外周血 PLA 频率

流式细胞术参考范围（以占对应白细胞亚群百分比计）：

| 群体 | 健康人 PLA 率 | 来源 |
|------|-------------|------|
| 单核细胞 | 4.1–7.2% | Finsterbusch et al., *Platelets* 2018 |
| 中性粒细胞 | 3.7–5.7% | Finsterbusch et al., 2018 |
| 淋巴细胞 | 2.4–5.2% | Finsterbusch et al., 2018 |
| 总 WBC（综合） | ~10–20%（静息基线） | Pluta et al., *Biology (Basel)* 2022 |

癌症患者整体高于健康对照，NSCLC、乳腺癌、MPN、晚期实体瘤均有升高报道，
但绝对值高度依赖实验流程与定义（Meikle et al., *PLoS One* 2020；
Vidal et al., *Cancer Immunol Immunother* 2021；
Stoiber & Assinger, *Cells* 2020）。

**与本数据的对应**：本流程分母是"DLD 捕获的全部细胞"，
换算后 **0.1–1.8% 不构成离谱高报**，且按癌症患者 PLA 升高规律仍处于合理范围。

### 8.3 Q2 — PLA 形成的分子机制

核心通路：**P-selectin–PSGL-1**（起始），稳定化涉及
GPIb/αIIbβ3、CD40L、Mac-1、ICAM-2 等。
结合频率：单核细胞 > 中性粒细胞 > 淋巴细胞。
癌症促进 PLA 的机制：肿瘤因子诱导组织因子表达 → 血小板激活 → PLA 形成
（Rolling et al., *Front Cardiovasc Med* 2023；
Johnston et al., review 2024；Stoiber & Assinger 2020）。

### 8.4 Q3 — DLD-chip / 微流控处理是否诱导血小板激活

**有间接证据支持**：

- DLD arrays 可触发 platelet-driven clot formation；
  EDTA + PPACK 可抑制（D'Silva et al., *Lab Chip* 2015）
- 微流控综述明确：剪切力、停留时间、微通道表面相互作用均可激活血小板和白细胞
  （"Blood microfluidics: progress and challenges" 2026）
- 样本处理延迟（30–60 分钟）已知会显著改变 PLA 计数
  （Finsterbusch 2018，preanalytic variable 分析）

**尚无** "DLD-chip 专门导致 PLA 假阳性" 的直接定量论文。
**实践意义**：DLD 处理可能**放大真实 PLA 频率**，尤其在处理耗时长或剪切高的情况下，
而非凭空创造假阳性细胞。

### 8.5 Q4 — scRNA-seq 血液样本中血小板 ambient RNA

**PF4、PPBP 是最典型的血小板 ambient RNA 信号**：

- 血小板转录组研究证实 PF4/PPBP 是高表达核心基因；
  未校正的 PBMC/WBC 数据里血小板群可被 ambient RNA 恢复
  （Chebbo et al., *IJMS* 2022；Arora et al., 2025）
- 2026 ambient RNA benchmark preprint 显示 PBMC 数据中血小板群
  主要由 PF4/PPBP ambient interference 产生

**推论**：部分"PLA"候选细胞可能仅是 CD45⁺ WBC 携带了 PF4/PPBP ambient 信号，
而非真实物理聚集体——这与 §3.2 的 n_mads=2 / anchor 偏差分析一致。

### 8.6 Q5 — Scrublet 在血液样本中的假阳率

- Scrublet **没有固定假阳率**；阈值依赖数据集、期望双胞率和模拟分布
- 原始论文（Wolock et al., *Cell Systems* 2019）precision ≈ 66%，recall ≈ 49%；
  false positives 常位于 boundary states（两种细胞态之间的过渡群）
- 综述 benchmark（Lähnemann et al. 2021；2025 PLoS One multiplet paper）
  发现多种工具互相不一致，**生物学 heterotypic aggregates 常被误识别为技术双胞**
- 0.25 是用户选择的阈值，不是生物学普适门槛

**推论**：Scrublet score > 0.25 在血液样本中会捕获一部分**真实
WBC-血小板物理复合体**，而非仅有技术双胞，与 §3.3 的分析一致。

### 8.7 文献支持的修正结论

| 原分析结论 | 文献修正后 |
|------------|----------|
| "多数为技术假阳" | **过强**。0.81% 低于文献生理下限（健康人 WBC 的 2–8%）；多数可能是真实信号 |
| "Ficoll 去除血小板所以高报=噪声" | **方向错误**。Ficoll 富集真实 PLA（co-sedimentation with PBMC） |
| "0.81% 偏高需要收紧" | **风险偏向**。跨平台分母不可直接比较，上限样本宜先用 burden 锁鉴别而非直接压低 |
| "ambient RNA 是主要来源" | **部分成立**。PF4/PPBP ambient 确实存在，但 DLD 剪切力也真实增加 PLA 频率 |

---

### 参考文献

| 序号 | 引用 |
|------|------|
| 1 | Finsterbusch M et al. "Measuring and interpreting platelet-leukocyte aggregates." *Platelets* 2018; 29(7):677-685. |
| 2 | Pluta A et al. "Platelet-leukocyte aggregate formation — an overview." *Biology (Basel)* 2022; 11(2):254. |
| 3 | Meikle CK et al. "Cancer and thrombosis: the platelet-leukocyte aggregate connection." *PLoS One* 2020. |
| 4 | Vidal C et al. "Platelet-leukocyte aggregates in cancer patients." *Cancer Immunol Immunother* 2021. |
| 5 | Stoiber D & Assinger A. "Platelet-leukocyte crosstalk in cancer." *Cells* 2020; 9(4):855. |
| 6 | Rolling CC et al. "Platelet-leukocyte interaction and inflammation." *Front Cardiovasc Med* 2023. |
| 7 | D'Silva J et al. "Clot formation in microfluidic DLD arrays." *Lab Chip* 2015; 15:2240. |
| 8 | Chebbo M et al. "Single-cell platelet transcriptomics." *IJMS* 2022. |
| 9 | Arora M et al. "Ambient RNA in blood scRNA-seq." *PubMed* 2025. |
| 10 | Wolock SL et al. "Scrublet: computational identification of cell doublets." *Cell Systems* 2019; 8:281-291. |
