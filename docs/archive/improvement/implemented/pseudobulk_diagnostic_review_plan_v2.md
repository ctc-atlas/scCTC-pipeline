# Pseudobulk 诊断复核页实施计划 v2

**日期：** 2026-05-05  
**基于：** `pseudobulk_diagnostic_review_plan_20260505.md`（保留全部设计原则，本文档只写增量修正和新增内容）  
**范围：** `R/08_clinical_report.R` 报告层新增 Page 7c；不改变任何分类字段

---

## 与 v1 计划的主要差异

v1 计划的整体框架和设计原则正确，本文档在以下五个方面做出修正和增强：

1. **变量可用性问题**：`is_immature_neu` 和 `z_aneu_for_unresolved` 是 `classify_cells()` 的局部变量，不在 `cls$meta` 中，报告层无法直接引用。
2. **`Final_Subtype` 精确字符串**：实际赋值字符串比 v1 中的缩写长得多，需要精确匹配。
3. **`layer_data` 含义澄清**：R/08 中 `data$layer_data` 是 log-normalized 数据，不是 raw counts；pseudobulk 需要另取 `layer = "counts"`。
4. **可用 meta 列确认**：`Anti_Evidence_Score`、`Cell_Level_Malignancy_Score`、`Malignancy_Evidence_Tier` 已写入 `cls$meta`，可直接用于证据摘要表。
5. **与上游结构缺陷的关联**：本页是使 R/08 分类缺陷可观测的第一步，不替代但配合后续 R/08 补丁。

---

## 1. 变量可用性与前置准备

### 1.1 问题

`build_pseudobulk_review_groups()` 需要以下两个布尔向量来定义 `Immature_Neu_CNV_Suspect` 组：

- `is_immature_neu`（line 611）：`v$im_neu > dyn_thr_im_neu`
- `z_aneu_for_unresolved`（line 411）：`meta$CNV_Evidence_Class %in% c(...)`

两者均为 `classify_cells()` 的局部变量，当前 **不导出到 `cls$meta`**。

### 1.2 解决方案（推荐）

在 `classify_cells()` 中将两个变量写为审计列，紧接现有 V14c 审计列写入块（line 1667 附近）：

```r
# Audit-only boolean columns for pseudobulk diagnostic page
meta$Is_Immature_Neu_Bool      <- is_immature_neu
meta$Z_Aneu_For_Unresolved_Bool <- z_aneu_for_unresolved
```

这两列加 `_Bool` 后缀，与连续分数列区分。不参与任何门控逻辑，仅供报告层消费。

之后 `build_pseudobulk_review_groups()` 就可以用：

```r
cnv_suspect_mask <- !is.na(meta$Is_Immature_Neu_Bool) &
                    meta$Is_Immature_Neu_Bool &
                    !is.na(meta$Z_Aneu_For_Unresolved_Bool) &
                    meta$Z_Aneu_For_Unresolved_Bool
```

### 1.3 备用方案（不改 classify_cells）

若不愿加审计列，可用现有 meta 列构造等价代理：

```r
# Proxy for z_aneu_for_unresolved
unresolved_cnv_classes <- c("Supported_CNV", "Expression_Only_CNV",
                             "BAF_Only_CNV", "BAF_Refuted_CNV")
z_aneu_proxy <- !is.na(meta$CNV_Evidence_Class) &
                meta$CNV_Evidence_Class %in% unresolved_cnv_classes

# Proxy for is_immature_neu: Anti_Evidence_Score >= 0.5 includes is_dbl=TRUE too,
# but for CNV+ cells that's acceptable for audit purpose
im_neu_proxy <- !is.na(meta$Anti_Evidence_Score) &
               meta$Anti_Evidence_Score >= 0.5 &
               z_aneu_proxy
```

备用方案可能把部分高 `is_dbl` 的 doublet 错混入，因此**推荐方案 1.2**。

---

## 2. Final_Subtype 精确字符串

v1 用了缩写名。以下是 `R/08_clinical_report.R` 实际赋值的完整字符串（lines 1390-1411）：

| v1 简写 | 实际 Final_Subtype 字符串 |
|---|---|
| `CTC` | `"CTC (Circulating Tumor Cell)"` |
| `CTC-Cloaked` | `"CTC-Cloaked (Platelet-Armored CTC)"` |
| `CTM` | `"CTM (Circulating Tumor Microemboli)"` |
| `mCTC` | `"mCTC (Mesenchymal CTC)"` |
| `LP-CTC` | `"LP-CTC (Lineage-Plasticity)"` |
| `CHC` | `"CHC (Circulating Hybrid Cell)"` |
| `TIC` | `"TIC (Tumor-Immune Cluster)"` |
| `CAML` | `"CAML (Phagocytic Macrophage)"` |
| `PMN-MDSC` | `"PMN-MDSC (Polymorphonuclear Suppressor)"` |
| `M-MDSC` | `"M-MDSC (Monocytic Suppressor)"` |
| `CAF` | `"CAF (Cancer Associated Fibroblast)"` |
| `CF` | `"CF (Circulating Fibrocyte)"` |
| `CEC` | `"CEC (Circulating Endothelial Cell)"` |
| `TEC` | `"TEC (Tumor-derived Endothelial Cell)"` |
| `Tumor_Unresolved_CNV` | `"Tumor-like Unresolved (CNV+)"` |
| `Tumor_Unresolved_Immune_Imprinted` | `"Tumor-like Unresolved (CNV+, Immune-Imprinted)"` |
| `Tumor_Unresolved_Leukocyte_Lineage` | `"Tumor-like Unresolved (CNV+, Leukocyte-Lineage)"` |
| `Tumor_Unresolved_QC_Limited` | `"Tumor-like Unresolved (CNV+, Lineage/QC-Limited)"` |

实现时用精确字符串做 `%in%` 匹配，不依赖前缀正则，避免未来字符串变化时静默匹配失败。

---

## 3. 数据层的正确取法

### 3.1 R/08 中 layer_data 不是 raw counts

```r
# R/08 line 346 — 这是 log-normalized data，不是 raw counts
layer_data <- GetAssayData(sobj, assay = "RNA", layer = "data")
```

pseudobulk 汇总需要 raw counts，应单独取：

```r
# 在 compute_pseudobulk_counts() 中
counts_mat <- GetAssayData(sobj, assay = "RNA", layer = "counts")
```

`sobj` 在 `build_report_pdf()` 中通过 `hm$sobj` 可得（line 1929）。

### 3.2 raw counts 不可用时的退化

若 `counts` layer 缺失（某些老版本 Seurat 对象），退化为 `layer_data`（log-normalized），此时 logCPM 变换跳过，直接取 `expm1(mean(layer_data[genes, cells]))` 并在 PDF 注释中标注"counts unavailable; using log-normalized mean"。

---

## 4. 可用 meta 列确认（证据摘要表）

v1 §6.2 的证据摘要表所需列，在当前 `cls$meta` 中已存在的列：

| 字段 | `cls$meta` 列名 | 状态 |
|---|---|---|
| CNV 证据类别 | `CNV_Evidence_Class` | ✅ 已有 |
| 恶性评分 | `Cell_Level_Malignancy_Score` | ✅ 已有（lines 1667-1668） |
| 反证据评分 | `Anti_Evidence_Score` | ✅ 已有 |
| 恶性证据层级 | `Malignancy_Evidence_Tier` | ✅ 已有 |
| CNV Z-Score | `CNV_Z_Score` | ✅ 已有 |
| 分类标签 | `Final_Subtype` | ✅ 已有 |
| 参考群标签 | `Class`（`grepl("^Ref_", meta$Class)`）| ✅ 已有（R/08 line 2330 已用） |
| 未成熟粒细胞布尔 | `Is_Immature_Neu_Bool` | ⚠️ 需按 §1.2 新增 |
| Unresolved CNV 布尔 | `Z_Aneu_For_Unresolved_Bool` | ⚠️ 需按 §1.2 新增 |

---

## 5. 分组定义修正

基于 §2 的精确字符串和 §1.2 的布尔列，完整分组定义如下（替换 v1 §3.1）：

```r
build_pseudobulk_review_groups <- function(meta) {
  fs <- meta$Final_Subtype

  candidate_groups <- list(
    "CTC_Family" = fs %in% c(
      "CTC (Circulating Tumor Cell)",
      "CTC-Cloaked (Platelet-Armored CTC)",
      "CTM (Circulating Tumor Microemboli)",
      "mCTC (Mesenchymal CTC)",
      "LP-CTC (Lineage-Plasticity)"
    ),
    "Classic_CTC" = fs %in% c(
      "CTC (Circulating Tumor Cell)",
      "CTC-Cloaked (Platelet-Armored CTC)"
    ),
    "Plastic_CTC" = fs %in% c(
      "CTM (Circulating Tumor Microemboli)",
      "mCTC (Mesenchymal CTC)",
      "LP-CTC (Lineage-Plasticity)"
    ),
    "CHC_TIC_CAML" = fs %in% c(
      "CHC (Circulating Hybrid Cell)",
      "TIC (Tumor-Immune Cluster)",
      "CAML (Phagocytic Macrophage)"
    ),
    "Tumor_Unresolved_CNV" = fs == "Tumor-like Unresolved (CNV+)",
    "Tumor_Unresolved_Immune_Imprinted" =
      fs == "Tumor-like Unresolved (CNV+, Immune-Imprinted)",
    "Tumor_Unresolved_Leukocyte_Lineage" =
      fs == "Tumor-like Unresolved (CNV+, Leukocyte-Lineage)",
    "Tumor_Unresolved_QC_Limited" =
      fs == "Tumor-like Unresolved (CNV+, Lineage/QC-Limited)",
    "Immature_Neu_CNV_Suspect" = {
      # 关键诊断组: CNV+ 候选中被 anti-evidence 拦截、疑似髓系颗粒 false positive
      # 使用 §1.2 的审计列；若不存在则返回 FALSE 并产生 warning
      if ("Is_Immature_Neu_Bool" %in% colnames(meta) &&
          "Z_Aneu_For_Unresolved_Bool" %in% colnames(meta)) {
        !is.na(meta$Is_Immature_Neu_Bool) & meta$Is_Immature_Neu_Bool &
        !is.na(meta$Z_Aneu_For_Unresolved_Bool) & meta$Z_Aneu_For_Unresolved_Bool
      } else {
        warning("Is_Immature_Neu_Bool not in meta; Immature_Neu_CNV_Suspect group unavailable")
        rep(FALSE, nrow(meta))
      }
    },
    "MDSC" = fs %in% c(
      "PMN-MDSC (Polymorphonuclear Suppressor)",
      "M-MDSC (Monocytic Suppressor)"
    ),
    "CEC_TEC" = fs %in% c(
      "CEC (Circulating Endothelial Cell)",
      "TEC (Tumor-derived Endothelial Cell)"
    ),
    "CAF_CF" = fs %in% c(
      "CAF (Cancer Associated Fibroblast)",
      "CF (Circulating Fibrocyte)"
    )
  )

  healthy_ref_groups <- list(
    "Healthy_Ref_T"   = grepl("^Ref_T_Cell",       meta$Class %||% ""),
    "Healthy_Ref_B"   = grepl("^Ref_B_Cell",        meta$Class %||% ""),
    "Healthy_Ref_NK"  = grepl("^Ref_NK_Cell",       meta$Class %||% ""),
    "Healthy_Ref_Mono"= grepl("^Ref_Monocyte",      meta$Class %||% ""),
    "Healthy_Ref_Neu_Resting"   = grepl("^Ref_Neutrophil_Resting",      meta$Class %||% ""),
    "Healthy_Ref_Neu_DLD"       = grepl("^Ref_Neutrophil_DLD_Activated", meta$Class %||% ""),
    "Healthy_Ref_Neu_Immature"  = grepl("^Ref_Neutrophil_Immature",      meta$Class %||% "")
  )

  # 移除空组（没有细胞的）
  keep <- function(lst) Filter(function(x) sum(x, na.rm = TRUE) > 0, lst)

  list(
    candidate = keep(candidate_groups),
    reference = keep(healthy_ref_groups)
  )
}
```

---

## 6. 热图列分组

v1 §6.2 未说明列的视觉分组。建议在 PDF 页面用列分隔线和小标题分四区：

```
[  Identity Axes  ] | [ SCLC Phenotype ] | [ Hallmark Pathways ] | [ Artifact Risk ]
Epithelial           SCLC_A               EMT                      Myeloid_Granule_Burst
Myeloid              SCLC_N               Proliferation            Inflammatory_S100
Lymphoid             SCLC_P               Hypoxia                  Hema_Imprint
Neutrophil           SCLC_Y               Inflammation             Artifact
Immature_Neu                              ImmuneEvasion
Endothelial                               Angiogenesis
Stromal_CAF
Erythroid
Platelet
```

行顺序：candidate groups 在上（按 CTC-family → Unresolved → Mixed → Stromal 排序），健康 WBC 参考群在下，中间加灰色分隔线。

---

## 7. 与上游 R/08 分类缺陷的关联

**本页的首要价值**不只是展示，而是让两个已知结构缺陷变得可观测：

### 7.1 已知缺陷 1：is_ctc_base 缺少 !is_immature_neu

```r
# R/08 line 976 — is_ctc_base 当前
is_ctc_base <- z_aneu & tumor_identity_break & !is_dbl & !any_leuko
# 注意：!is_immature_neu 未包含
# 即使 any_leuko=FALSE（UCell 阈值未达到），是否为未成熟粒细胞仍可进 CTC 通道
```

`Immature_Neu_CNV_Suspect` 组在 pseudobulk 热图上若出现强 `Immature_Neu` + 弱 `Epithelial`，即直接证明此缺陷正在造成错误分类。

### 7.2 已知缺陷 2：is_unresolved_immune_imprinted 缺少 !is_immature_neu

```r
# R/08 line 1367 — 当前
is_unresolved_immune_imprinted <- safe_logical(
  guard_base & !any_leuko & has_hema_imprint
)
# !is_immature_neu 同样缺失
```

RM260414-2-paired 的 11 个细胞落入此标签，在热图 `Tumor-like Unresolved (CNV+, Immune-Imprinted)` 行若强 `Myeloid_Granule_Burst` + 强 `Immature_Neu`，即确认误判。

### 7.3 本页的定位

本页是**观察层**，不改标签。当热图确认误判模式后，后续 V14d patch 应在 `is_ctc_base` 和 `is_unresolved_immune_imprinted` 中加入 `!is_immature_neu`：

```r
# 建议修改（V14d，不在本计划范围内）
is_ctc_base <- z_aneu & tumor_identity_break & !is_dbl & !any_leuko & !is_immature_neu
is_unresolved_immune_imprinted <- safe_logical(
  guard_base & !any_leuko & has_hema_imprint & !is_immature_neu
)
```

---

## 8. 实现步骤（合并 v1 Phase A/B/C）

### Phase A：审计列 + 辅助函数

**A0（新增，不在 v1 中）**：在 `classify_cells()` 写入块（line 1667 附近）添加两个审计列（见 §1.2）。

**A1**：`build_pseudobulk_review_groups(meta)` — 见 §5 实现。

**A2**：`compute_pseudobulk_counts(sobj, groups)`
- 取 `GetAssayData(sobj, assay = "RNA", layer = "counts")`
- 按组聚合 raw counts，返回 gene × group matrix + 每组 QC summary
- counts 不可用时退化为 `expm1(layer_data)` 并记录

**A3**：`build_pseudobulk_signature_sets(config)` — 合并四类轴，加前缀区分

**A4**：`score_pseudobulk_signatures(pb_logcpm, sig_sets, ref_group_names)` — raw + WBC-centered z

**A5**：`plot_pseudobulk_diagnostic_page(scores, group_summary)` — 热图 + 摘要表，列四分区

### Phase B：接入 PDF

与 v1 §7 Phase B 相同；Page 7c 插入位置不变（Page 7b 后，Page 8 前）。

### Phase C：日志

与 v1 §7 Phase C 相同。

---

## 9. 验证计划

与 v1 §8 相同，额外验证：

- RM260414-2-paired 的 `Immature_Neu_CNV_Suspect` 组应出现且包含那 11 个细胞。
- 该组在 `Myeloid_Granule_Burst`、`Inflammatory_S100`、`Immature_Neu` 列上应显著高于 `Healthy_Ref_Neutrophil_Resting`。
- 该组在 `Epithelial`、`SCLC_A`、`SCLC_N` 列上应接近或弱于健康背景。

---

## 10. 完成标准

与 v1 §10 相同，新增：

7. `classify_cells()` 导出 `Is_Immature_Neu_Bool` 和 `Z_Aneu_For_Unresolved_Bool` 两列，现有 benchmark 分类计数字段无变化（两列为审计列，不参与门控）。
8. RM260414-2-paired 重跑 report 后，`Immature_Neu_CNV_Suspect` 组在热图中可见，且模式符合 §9 的验证预期。
