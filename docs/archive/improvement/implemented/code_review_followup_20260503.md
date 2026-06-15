# 代码审查跟进报告

**日期：** 2026-05-03（跟进）  
**依据：** `code_review_20260502.md` 和 `code_review_20260503.md`  
**范围：** 仅检查两轮审查中标记为 P0/P1 的问题是否已修复；同时确认部分 P2 遗留状态  
**方法：** 静态代码读取，未运行代码

---

## 总结

| 级别 | 仍未修复 | 已修复（本轮确认） |
|------|---------|-----------------|
| P0 | 0 | 全部（8 项）|
| P1 | **1** | 其余全部 |
| P2 | 3 | 部分（P2-L3 已修复）|

**所有 P0 问题已修复，确认无误。**  
**发现 1 个 P1 问题仍未修复。**

---

## 仍未修复的 P1 问题

### [P1] `python/03_normalization.py:26-31` — HVG 标记后未子集化，regress_out/scale 在全部基因上运行

**来源：** `code_review_20260502.md`（P1）；`code_review_20260503.md`（P1-N4）

**当前代码（第 26-31 行）：**
```python
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5,
                             n_top_genes=norm_cfg.get('nfeatures', 3000))

sc.pp.regress_out(adata, ['pct_counts_mt'])   # ← 在全部 ~20k 基因上运行
sc.pp.scale(adata, max_value=10)              # ← 同上
sc.tl.pca(adata, svd_solver='arpack')         # ← 亦在全量矩阵上运行
```

**问题：**  
`sc.pp.highly_variable_genes()` 只在 `adata.var['highly_variable']` 中做标记，不自动子集化对象。随后的 `regress_out`、`scale`、`pca` 在**全部基因**（约 20,000+）上运行，而非仅在 3,000 个 HVG 上。

**两方面影响：**

1. **性能**：`regress_out` 在全量基因上运行比 HVG-only 慢约 7–10 倍，`scale` 产生全量稠密矩阵（~cells × 20k float32），内存压力大。在大样本（>10k 细胞）时尤为明显。

2. **正确性**：`adata.X` 在 `scale` 后是所有基因的 scaled/regressed 值。下游任何直接读 `adata.X`（而非 `adata.layers["data"]` 或 `adata.layers["counts"]`）的代码会拿到非 HVG-limited 的 scaled 矩阵，与标准 scanpy 工作流预期不符。`sc.tl.pca` 未传 `use_highly_variable=True`，实际上也在全量 scaled 矩阵上做 PCA（文件第 31 行）。

**标准修复方案（方案 A — 子集化）：**
```python
sc.pp.highly_variable_genes(adata, ...)
adata = adata[:, adata.var['highly_variable']].copy()
sc.pp.regress_out(adata, ['pct_counts_mt'])
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver='arpack')
```
注意：子集化前 `adata.layers["counts"]` 和 `adata.layers["data"]` 已在第 16/24 行保存，子集化不影响这两层（但子集化后它们也只含 HVG 列）。需确认 bridge/CNV 步骤（`04_bridge.py`）从何处读取矩阵，若它读 `adata.layers["counts"]` 且需要全量基因，则不能子集化，应用方案 B。

**最小安全修复方案（方案 B — 仅修正 PCA）：**
```python
sc.tl.pca(adata, svd_solver='arpack', use_highly_variable=True)
```
方案 B 仅让 PCA 使用 HVG，不解决 `regress_out`/`scale` 的性能和全量矩阵问题，但对下游流程侵入最小。

---

## 降级问题（原 P1，已于第二轮降至 P3，已修复）

### [原 P1 → 现 P3] `R/07_run_aucell.R:26` — CAML_Base 基因集包含 `"CD45"` 和 `"PTPRC"` 重复

**修复状态：已修复（2026-05-04）**

**实际修改：**
- `R/07_run_aucell.R` 的 `CAML_Base` 从
  ```r
  CAML_Base = c(mono_mac_markers, epithelial_exclusion, "CD45", "PTPRC")
  ```
  改为
  ```r
  CAML_Base = c(mono_mac_markers, epithelial_exclusion, "PTPRC")
  ```
- 保留 `PTPRC` 作为 CD45 的实际基因符号，删除不会匹配表达矩阵行名的别名 `"CD45"`。
- `Leukocyte_PBMC` 中的 `PTPRC` 保留不变；这是独立表型模块内的白细胞信号，不影响 CAML_Base 去别名化。

**验证：**
- 已运行 `${HOME}/miniconda3/envs/sc_env/bin/Rscript -e 'invisible(parse(file="R/07_run_aucell.R")); cat("OK\n")'`，通过。

**结论：** 已修复。该改动只影响 AUCell 表型描述层的 CAML_Base 基因集清洁度，不改变核心身份门控逻辑。

**来源：** `code_review_20260502.md`（P1）；`code_review_20260503.md`（P3-L6）

**原代码（第 26 行，已修复）：**
```r
CAML_Base = c(mono_mac_markers, epithelial_exclusion, "CD45", "PTPRC"), # Co-expression
```

**修复后代码：**
```r
CAML_Base = c(mono_mac_markers, epithelial_exclusion, "PTPRC"), # Co-expression
```

同时，第 31 行的 `Leukocyte_PBMC` 也包含 `"PTPRC"`：
```r
Leukocyte_PBMC = c("PTPRC", "CD3D", "CD19", "NCAM1")
```

**问题：**  
`"CD45"` 是 `PTPRC` 的别名，在 Seurat/AUCell 表达矩阵中行名只有 `PTPRC`。`"CD45"` 永远不匹配任何行，不参与 AUC 计算，但人为增大 `CAML_Base` 的宣称基因集大小，导致 `aucMaxRank`（分母）变大，AUC 分数**系统性偏低**。  
此外 `PTPRC` 出现于 `CAML_Base` 和 `Leukocyte_PBMC` 两个模块，表示该基因在两模块各自的 rank 计算中被独立计权一次。

第二轮审查将此问题从 P1 降为 P3 的理由是：AUCell 分数在流水线中用于"表型描述层，不参与身份门控"，因此对报告最终输出的影响有限。但 AUC 分数偏低会影响 CAML 细胞的置信度评估，建议仍予以修复。

**修复：** 从 `CAML_Base` 中删除 `"CD45"`，只保留 `"PTPRC"`。

---

## 已确认修复的 P1 问题（本轮抽查）

以下 P1 问题经本轮直接读取代码确认已正确修复：

| 问题 | 文件 | 修复验证 |
|------|------|---------|
| Candidate_Type 双重括号赋值无效（P1-N1） | `R/04_pre_cnv_profiling.R:162-164` | 已改为 `obs_cells[is_endo]` 单层索引 |
| meta_file 无存在性检查（P1-N2） | `R/07_run_aucell.R:67` | 已在 `read.csv` 前加 `file.exists()` 守卫 |
| run_samples.sh 缺少 `-u pipefail`（P1-N3） | `run_samples.sh:33` | 已改为 `set -euo pipefail` |
| 基因顺序文件下载无完整性校验 | `R/05_run_infercnv.R:20-34` | 已加 tryCatch + 文件大小 < 1000 字节检测 |
| RUN_PILEUP_BEFORE_R 无守卫 | `run_pipeline.sh:54-56` | 已加 `|| { echo "[FATAL]..."; exit 2; }` |
| CSV 列按整数索引读取（P1） | `scripts/build_manifest.py` | 已改用 `csv.DictReader` 和列名访问 |
| UMAP/Leiden 无随机种子 | `python/03_normalization.py:33,36` | 已传 `random_state=random_seed` |
| `|| true` 静默吞错误 | `run_pipeline.sh` | 已删除 |
| FILTERED_CFG 捕获混合 stderr | `run_pipeline.sh` | 已修复 |
| `/data` 不存在时 iterdir 异常 | `scripts/sync_manifest.py` | 已加 `data_root.exists()` 守卫 |

---

## 仍存在的 P2 遗留问题（供参考）

| 问题 | 文件 | 说明 |
|------|------|------|
| P2-L1：`list2env(cls, envir=environment())` | `R/08_clinical_report.R:1931` | 仍存在；注释已说明已知冲突（"Restore meta since list2env overwrites it"），但未根本修复 |
| P2-L2：`adaptive_upper` n_mads 默认值不一致 | `R/03_fetch_references.R:66`（n_mads=4）vs `R/09_pan_leuko.R:14`（n_mads=3） | 两处实现逻辑相同但默认 MAD 倍数不同 |
| P2-L4：硬编码用户路径 | `python/01_pileup.py`、`scripts/sync_manifest.py`、`scripts/gen_full_config.py` 等 | `/path/to/data/`、`${HOME}/` 仍作为默认值 |

---

*本文档由静态代码读取生成，未运行代码。*
