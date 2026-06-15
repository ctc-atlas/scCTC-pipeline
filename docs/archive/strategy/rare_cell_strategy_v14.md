# DLD V14: 稀有细胞分层识别策略 (Rare Cell Identification Strategy)

> **本文地位**: V14.0 是 **V13 逻辑的扩展整合**，在 V13 所有门控的基础上引入神经内分泌（NE）身份轴、谱系可塑性 CTC（LP-CTC）和 SCLC 亚型表型评分，实现"泛实体瘤化平权"。
>
> - 新读者读本文 + `docs/pan_leukocyte_strategy_v4.md` + `docs/benchmark_panel.md` 即可掌握完整管线。
> - V13 → V14 演进动机与审查记录参见 `.sisyphus/plans/v14_implementation_plan.md`。
> - V13 基础逻辑（CEC/TEC/CAF/CHC/CAML/MDSC/PLA 等）未变动，仍可参见 `docs/rare_cell_strategy_v13.md`。
> - V14.0 起任何判据变更必须: (a) 追加 commit + bench 验证, (b) 同步更新本文, (c) 按 SKILL Rule 21 保持 docs-code 同步。
>
> **V14 核心变更摘要**:
>
> | 变更 | 影响通道 | 文件 |
> |------|---------|------|
> | 新增 `Identity_Neuroendocrine` UCell 轴 (SYP/CHGA/CHGB/INSM1/DLL3) | 全局 | `configs/run_config.yaml`, `R/02_lineage_scoring.R`（自动）|
> | NE 高 MT 凋亡特赦 | Python Phase 0 QC 救援 | `python/01_qc_ambient.py` |
> | `i_ne` / `i_ne_chimera` / `i_tumor_chimera` | `is_ctc_base`, `is_ctm`, `is_mctc`, `is_mgk`, CAML/CHC/TIC | `R/08_clinical_report.R` |
> | `is_lp_ctc` 克隆打捞协议 | 新类别 LP-CTC | `R/08_clinical_report.R` |
> | SCLC 四大亚型 AUCell 评分 | 表型层 | `R/07_run_aucell.R` |
> | `any_tumor` 加 `\| i_ne` (P3-1) | `is_cec` 排除条件 | `R/08_clinical_report.R` |

---

## V14 新增：§NE — 神经内分泌身份轴

### NE.1 基因集 (`Identity_Neuroendocrine`)

```yaml
Neuroendocrine:
  - SYP      # 突触素，最纯正的 NE 标志，白细胞不表达
  - CHGA     # 嗜铬粒蛋白 A
  - CHGB     # 嗜铬粒蛋白 B
  - INSM1    # NE 核心转录因子
  - DLL3     # SCLC ADC/双抗靶点（Tarlatamab）
```

> ⚠️ **身份轴永久排除**: `NCAM1/CD56`（NK 细胞特异，加入 `Identity_Neuroendocrine` 会造成 NK 细胞海量假阳性）和 `ENO2/NSE`（非特异）。V14c 允许它们进入 QC rescue panel，仅用于保留高 MT 易碎候选细胞，不作为 NE 身份或恶性分类证据。
>
> 文献锚点: Rudin et al. *Nat Rev Cancer* 2019; Gay et al. *Cancer Cell* 2021

### NE.2 动态阈值引擎

```r
dyn_thr_ne      <- get_dynamic_threshold(v$ne, anchor_mask, n_mads = 5)   # strict 档
i_ne            <- v$ne > dyn_thr_ne

dyn_thr_ne_chimera <- get_dynamic_threshold(v$ne, anchor_mask, n_mads = mads_chimera)  # 弱档 (≈2)
i_ne_chimera    <- v$ne > dyn_thr_ne_chimera
```

`anchor_mask` 同步加入 `(v$ne < ip)` 排除条件，防止 NE ambient RNA 污染锚点。

### NE.3 广义实体瘤嵌合核心

```r
i_tumor_chimera    <- i_epi_chimera | i_ne_chimera
chimera_tumor_hema_core <- is_dbl & i_tumor_chimera & has_hema_imprint

# CAML/CHC/TIC 通过 SNAPSHOT 别名自动继承（不修改各门控代码）
chimera_epi_hema_core <- chimera_tumor_hema_core
```

---

## V14 新增：§LP-CTC — 谱系可塑性 CTC

### LP.1 生物学动机

SCLC-Y（YAP1/炎症型）在循环中发生极端谱系重编程（Myeloid Mimicry）：上皮标志丢失、NE 标志丢失、表面呈造血谱系表型。V13 的 `any_hema_moat` 神盾将其锁死在 Unresolved 池。LP-CTC 通过 Numbat 克隆 ID 担保机制将同克隆的谱系重编程细胞合法救出。

文献: Stewart et al. *Nature Cancer* 2020（CTC NE 丢失与异质性）

### LP.2 零 FP 原理

健康样本无经典 CTC → `anchor_malignant_clones` 为空集 → `is_lp_ctc` 全 FALSE。Numbat 幻觉 z_aneu 不能自我担保。

### LP.3 门控逻辑

```r
# 步骤 1: 提取担保克隆（来自经典 CTC/CTM，有意排除 mCTC）
anchor_malignant_clones <- unique(meta$Numbat_Clone[
  (is_ctc_base | is_ctm) & !is.na(meta$Numbat_Clone) & nzchar(meta$Numbat_Clone)
])

# 步骤 2: LP-CTC 门 (any_hema_moat 为正向条件，与其他通道相反)
is_lp_ctc <- safe_logical(
  guard_base &
  any_hema_moat &
  !((v$epi > dyn_thr_epi) | i_ne) &
  !is.na(meta$Numbat_Clone) &
  (meta$Numbat_Clone %in% anchor_malignant_clones)
)

# 步骤 3 (Oracle C1 修正): 更新 already_classified 后立即重算 guard_base
already_classified <- already_classified | is_lp_ctc
guard_base <- z_aneu & !already_classified & !is_dbl & !fatal_trash & !i_art & !i_ery
```

### LP.4 报告标签与审计

- `Final_Subtype`: `LP-CTC (Lineage-Plasticity)`
- PDF 颜色: `#9400D3`（深紫）
- audit 字段: `lp_ctc_total`, `lp_ctc_eligible`, `lp_ctc_anchor_clone_ids`
- **不**并入 `is_ctc` 伞变量

---

## V14 修改：§门控平权

### 门.1 `is_ctc_base` 上皮→实体瘤平权

```r
# V13
is_ctc_base <- z_aneu & (v$epi > dyn_thr_epi) & !is_dbl & !any_leuko & !fatal_trash & !is_mgk

# V14
is_ctc_base <- z_aneu & ((v$epi > dyn_thr_epi) | i_ne) & !is_dbl & !any_leuko & !fatal_trash & !is_mgk
```

### 门.2 `is_ctm` 平权

```r
is_ctm <- z_aneu & ((v$epi > dyn_thr_epi) | i_ne) & is_dbl & !any_hema_moat &
          !chimera_epi_hema_core & !fatal_trash & !is_mgk
```

### 门.3 `is_mctc` 加 `!i_ne`（Oracle C2）

NE+ 细胞优先走 `is_ctc_base`，防止 last-wins 静默覆写 NE 身份：

```r
is_mctc <- z_aneu & (v$epi <= dyn_thr_epi) & !i_ne & !any_hema_moat &
           (gm("percent.plastic") > dyn_thr_plastic) & !is_dbl & !is_mgk & !fatal_trash
```

### 门.4 `is_mgk` 修正 + `dominates_plt` 语义补全

```r
dominates_plt <- v$plt > pmax(v$mye, v$lym, v$neu, v$epi, v$ne)  # 加入 v$ne
is_mgk <- (v$plt > dyn_thr_plt) & dominates_plt & (nFeature_RNA > dyn_thr_capacity) &
          !((v$epi > dyn_thr_epi) | i_ne) & !fatal_trash
```

### 门.5 `any_tumor` 加 `| i_ne`（P3-1）

```r
any_tumor <- i_epi | i_str | i_ne
```

---

## V14 新增：§SCLC 亚型 AUCell 评分

`R/07_run_aucell.R` 新增四个 AUCell 模块（表型描述层，不参与身份门控）：

| 亚型 | 驱动基因 | 基因集 | 临床意义 |
|------|---------|--------|---------|
| SCLC-A | ASCL1 | ASCL1, DLL3, HES6, NHLH1, RFX4, INSM1, CHGA, SYP | 经典 NE，化疗敏感 |
| SCLC-N | NEUROD1 | NEUROD1, NEUROD2, NEFM, OLFM1, MYC, MYCN | MYC 扩增，恶性度高 |
| SCLC-P | POU2F3 | POU2F3, CHAT, TRPM5, SOX9, ASCL2 | Tuft-like，非 NE |
| SCLC-Y | YAP1 | YAP1, WWTR1, CYR61, CTGF, ITGAV | 炎症/间质型，LP-CTC 主要来源 |

> ⚠️ 排除: GFI1（中性粒/粒细胞主调控因子），VIM/FN1（单核/血小板高表达）

---

## 审计字段新增（`classification_complete`）

```
lp_ctc_total, lp_ctc_eligible, lp_ctc_anchor_clone_ids
dyn_thr_ne, dyn_thr_ne_chimera, i_ne_total, i_ne_chimera_total
```

Python Phase 0 audit（`phase0_complete`）新增: `ne_ctc_rescued_total`

---

## 与 V13 的关系

V13 所有已验证的门控逻辑（CEC/TEC 三路 OR 门、CAF/CF 基质通道、CAML/CHC/TIC 嵌合架构、MDSC、PLA）在 V14 中**完全保留，未修改**。V14 的修改范围严格限于：

1. 新增 NE 轴（不影响无 NE 表达的细胞）
2. `is_ctc_base` / `is_ctm` / `is_mctc` / `is_mgk` 在现有逻辑上追加 NE 条件
3. LP-CTC 在 `already_classified` 之后追加，不影响先前已命名细胞
4. AUCell 表型层（不影响任何门控）

对不含 NE 信号、无 Numbat 克隆担保的样本，V14 与 V13 的分类结果**完全等价**。
