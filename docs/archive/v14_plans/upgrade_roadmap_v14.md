# V14 升级路线图

> **来源**: `upgrade_roadmap_v14.txt`（转写为 Markdown，2026-04-30）
> **定位**: V13 基础上的重大功能扩展，以神经内分泌（NE）坐标系为核心，实现"泛实体瘤化平权"。
> **范围**: 涵盖配置层、Phase 0 QC 层、核心分类逻辑层、克隆打捞协议、AUCell 表型雷达。
> **前置条件**: V13 baseline + 2026-04-29 PLA/CEC 首轮修正的 6 样本 benchmark 回归通过后方可推进。

---

## Epic 1 — 配置层：建立纯正的神经内分泌 (NE) 坐标系

在 `configs/run_config.yaml` 中正式确立与上皮 (`val_epi`) 平起平坐的 `val_ne`（神经内分泌）身份轴。

### 1.1 基因集雕琢 (`Identity_Neuroendocrine`)

**安全核心基因**（高特异性，白细胞不表达）:

| 基因 | 角色 |
|------|------|
| `SYP` | 突触素，最纯正的 NE 标志，白细胞绝不表达 |
| `CHGA` | 嗜铬粒蛋白 A，经典 NE 分泌颗粒标志 |
| `CHGB` | 嗜铬粒蛋白 B |
| `INSM1` | NE 核心转录因子，极高灵敏度与特异性 |
| `DLL3` | SCLC 最重要的 ADC/双抗药物靶点（Tarlatamab），纳入可直接输出伴随诊断 |

> ⚠️ **致命排雷警告 — 生信陷阱**
>
> **绝对不能**加入 `NCAM1 (CD56)` 和 `ENO2 (NSE)`！
>
> - `CD56` 在病理 IHC 中是 SCLC 的铁标，但在单细胞转录组中是**自然杀伤细胞 (NK Cell) 的特异性标志物**。加入后，成千上万正常 NK 细胞的 `val_ne` 将被瞬间打爆，导致管线崩溃。
> - `ENO2` 在神经元、红细胞及多种免疫细胞中均有表达，特异性不足。

### 1.2 建立 NE 专属动态天花板 (`R/08_clinical_report.R`)

沿用 V13 成熟的 anchor-aMAD 引擎：

```r
# 标准天花板（用于经典 NE-CTC）
dyn_thr_ne <- get_dynamic_threshold(val_ne, anchor_mask, n_mads = 5)
i_ne <- val_ne > dyn_thr_ne

# 弱档嵌合破限（用于融合了巨噬细胞、NE 信号被极度稀释的 CAML/CHC）
dyn_thr_ne_chimera <- get_dynamic_threshold(val_ne, anchor_mask,
                                            n_mads = thresholds.amad.chimera_n_mads)
i_ne_chimera <- val_ne > dyn_thr_ne_chimera
```

---

## Epic 2 — Phase 0 质控层：针对 SCLC 的"易碎特赦"

### 背景

SCLC 细胞（燕麦细胞）由于恶性增殖极快，在血液中极易发生缺氧坏死和凋亡。大量珍贵的 SCLC 细胞在 CellBender 后，因线粒体比例（MT%）过高被第一步就清除。

V13 的非线性挽救协议中，**只有 `EpCAM_Score > 0.5` 才能豁免高 MT**。SCLC 细胞不表达 EpCAM（上皮标志丢失），因此完全被挡在挽救门之外。

### 升级方案 (`python/01_qc_ambient.py`)

```python
# V13 原逻辑
is_apoptotic_tumor_rescue = (MT_percent > mt_ceiling) & (EpCAM_Score > 0.5)

# V14 升级：上皮或神经内分泌任一打分极高，均赋予高 MT 特赦权
is_apoptotic_tumor_rescue = (MT_percent > mt_ceiling) & (
    (EpCAM_Score > 0.5) | (NE_Score > 0.5)
)
```

> **注意**: `NE_Score` 须由 Python 端计算对应的原始比例分数（与 `EpCAM_Score` 同方法），
> 使用 `SYP, CHGA, CHGB, INSM1, DLL3` 的 raw count 比例。阈值 `0.5` 为 V13 风格的配置化 floor，
> 实际运行时以当前样本分布的动态 rescue score 为准。

---

## Epic 3 — 核心逻辑门："泛实体瘤化"平权

这是 V14 最核心的代码手术：把所有写死依赖 `i_epi`（上皮）的分类门控，全部升级为 `(i_epi | i_ne)` 双引擎驱动。

### 3.1 重构嵌合界碑（广义实体瘤嵌合核心）

```r
# V13 原版：仅检测上皮信号
i_tumor_chimera <- i_epi_chimera

# V14 升级：上皮 OR 神经内分泌均可触发嵌合
i_tumor_chimera <- i_epi_chimera | i_ne_chimera

# 广义双胞融合核心（供 CAML / CHC / TIC 等通道共用）
chimera_tumor_hema_core <- is_dbl & i_tumor_chimera & has_hema_imprint
```

**收益**: 不表达 KRT 但携带微弱 `SYP/INSM1/DLL3` 信号的 SCLC-巨噬细胞微栓子融合体，能够合法突破物理锁，进入杂交细胞诊断通道（CAML / CHC / TIC）。

### 3.2 经典 CTC 基座平权

```r
# V13 原版
is_ctc_base <- z_aneu & (val_epi > dyn_thr_epi) & !is_dbl &
               !any_leuko & !fatal_trash & !is_mgk

# V14 升级：上皮 OR NE 均可作为第二锚
is_ctc_base <- z_aneu & ((val_epi > dyn_thr_epi) | i_ne) & !is_dbl &
               !any_leuko & !fatal_trash & !is_mgk
```

### 3.3 巨核细胞 (MGK) 拦截修正

SCLC 因无上皮信号且容易吸附血小板，在 V13 极易被误判为巨核细胞 (`is_mgk`) 而被清除。

```r
# V13 原版：仅检查是否缺乏上皮信号
is_mgk <- (val_plt > dyn_thr_plt) & dominates_plt &
          (val_epi <= dyn_thr_epi) & (nFeature_RNA > dyn_thr_capacity) &
          !fatal_trash

# V14 升级：必须同时缺乏上皮信号和 NE 信号，才算真正的巨核细胞
is_mgk <- (val_plt > dyn_thr_plt) & dominates_plt &
          !((val_epi > dyn_thr_epi) | i_ne) &
          (nFeature_RNA > dyn_thr_capacity) & !fatal_trash
```

---

## Epic 4 — 杀手锏："克隆打捞协议" (Clonal Rescue Gate) 🌟

### 问题场景

某些肿瘤细胞（典型场景：19号染色体缺失 + 极端谱系可塑性）会发生**造血谱系拟态（Myeloid Mimicry）**：

- 上皮标志完全丢失（无法被 CTC gate 捕获）
- NE 标志也完全丢失（无法被 Epic 3 的 NE 平权捕获）
- 免疫 UCell 信号极强（触发了 `any_hema_moat` 双层免疫神盾，被锁死在 Unresolved 池）

然而这些细胞在基因组层面与同一肿瘤的经典恶性克隆**共享 Numbat 克隆 ID**。

### 解决方案：克隆同源担保（Anchor Clone Inheritance）

```r
# 步骤 1：寻找"合法担保人"
# 从经典途径（确凿的上皮或 NE 途径）已鉴定的铁标恶性克隆中提取 Numbat 克隆 ID
anchor_malignant_clones <- unique(
    Numbat_Clone[(is_ctc_base | is_ctm) & !is.na(Numbat_Clone)]
)

# 步骤 2：创立"谱系可塑性 CTC"（LP-CTC）专属分类
# 穿透免疫神盾，捞出真正发生了谱系重编程的克隆同源细胞
is_lp_ctc <- guard_base &
             any_hema_moat &                        # 表面身披极强的白细胞伪装（触发了神盾）
             !((val_epi > dyn_thr_epi) | i_ne) &    # 实体瘤转录程序彻底静默
             (Numbat_Clone %in% anchor_malignant_clones)  # 核心防线：拥有经典癌细胞的基因组担保
```

### 设计的零 FP 原理

| 场景 | 能否拿到担保人资格？ | 最终分类 |
|------|---------------------|---------|
| 普通健康样本：Numbat 误判 T 细胞为 z_aneu | ❌（无经典 CTC → 无 anchor clone） | 死锁在 Unresolved |
| 真实肿瘤克隆发生了谱系重编程 | ✅（经典 CTC 已提供 anchor clone ID） | 合法进入 LP-CTC |

**哲学原则**: 只有真正的肿瘤克隆发生了重编程，才能顺藤摸瓜地把同谋合法捞出。Numbat 幻觉无法自我担保，天然零 FP 风险。

### 输出标签

`LP-CTC (Lineage-Plasticity CTC)` — 独立计数，不并入 `is_ctc` 伞变量，报告中单独呈现。

---

## Epic 5 — AUCell 深度表型雷达扩容

既然管线能抓 SCLC 了，在 `R/07_run_aucell.R` 的 Cancer Hallmarks 字典中必须新增 SCLC 亚型模块。

### SCLC 国际四大转录亚型

| 亚型 | 驱动基因 | 生物学特征 | 临床意义 |
|------|---------|-----------|---------|
| **SCLC-A** | `ASCL1` | 经典神经内分泌驱动 | 对化疗最敏感 |
| **SCLC-N** | `NEUROD1` | 神经内分泌变异型，倾向 MYC 扩增 | 恶性度更高 |
| **SCLC-P** | `POU2F3` | 簇细胞（Tuft cell）样特征，非神经内分泌 | 治疗策略有别 |
| **SCLC-Y** | `YAP1` / 炎症基因集 | 炎症浸润型/间质型，NE 特征丢失最彻底 | 最易发生谱系重编程和巨噬融合；Epic 4 LP-CTC 的主要来源 |

> **SCLC-Y 是 Epic 4 的关键对接点**：此亚型细胞是发生极端谱系重编程并与巨噬细胞融合互作的主要来源，
> AUCell 对其的标注将为 LP-CTC 的可信度提供表型层面的独立旁证。

---

## 实施优先级与依赖关系

```
前置条件
  └─ 6 样本 benchmark 回归（验证 2026-04-29 PLA/CEC 改动无回归）
        │
        ▼
Epic 1  配置层 NE 基因集 + 动态天花板（纯配置+R，风险低）
  │
  ├─ Epic 2  Phase 0 NE 特赦（Python，依赖 Epic 1 的基因集定义）
  │
  └─ Epic 3  核心门控平权（R/08，依赖 Epic 1 的 i_ne 变量）
        │
        └─ Epic 4  克隆打捞协议（依赖 Epic 3 anchor clone 逻辑成立）
              │
              └─ Epic 5  AUCell 扩容（依赖 Epic 3/4 正确识别 SCLC 细胞）
```

## 合规要求

按 SKILL Rule 21/23 的要求，V14 的每一个 Epic 落地时必须：

1. 同步更新 `docs/rare_cell_strategy_v14.md`（本文档的演进版本）
2. 对任何改变分类行为的 gate 修改，运行 6 样本 benchmark 回归并附 `summary.md`
3. 更新 `configs/benchmark_panel.yaml::benchmark_expectations`（如新策略合理移动了期望范围）
4. 对 Epic 4 LP-CTC 新类别，在 `R/08_clinical_report.R::write_strategy_audit` 中新增 `lp_ctc_total` 计数字段
