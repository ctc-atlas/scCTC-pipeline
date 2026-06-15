# 代码审查报告 — scRNA-ana Pipeline（第二轮）

**日期：** 2026-05-03  
**范围：** 第一轮审查（2026-05-02）后仍未关闭的问题 + 新发现问题  
**方法：** 静态分析，未运行任何代码  

本文档仅记录问题，不包含任何代码修改。第一轮已修复的问题不再重复列出。

---

## 2026-05-03 本轮已修复记录

已完成以下 6 项低风险优先修复：

| 编号 | 文件 | 完成内容 |
|------|------|----------|
| P1-N1 | `R/04_pre_cnv_profiling.R` | 修复 `x[i][j] <- value` 临时副本赋值，UMAP 诊断图 `Candidate_Type` 可正确回写到 observation cells。 |
| P1-N2 | `R/07_run_aucell.R` | 在读取 `_infercnv_metadata.csv` 前增加存在性检查，缺失时记录清晰 error 并跳过当前样本。 |
| P1-N3 | `run_samples.sh` | 启用 `set -euo pipefail`，并给 `--samples` / `--from` / `--only` / `--max-parallel` 增加参数缺失守卫。 |
| P2-N5 | `run_pipeline.sh`, `run_samples.sh` | 内嵌 Python 改用 `SCRNA_REPO_ROOT` 拼接绝对 repo path 导入 `python/config_utils.py`，不再依赖调用目录。 |
| P2-N6 | `run_pipeline.sh` | 样本过滤临时 config 改用 `mktemp -d` 私有目录并注册 `trap` 清理，避免固定 `/tmp` 路径冲突和泄露。 |
| P2-L3 | `python/01_qc_ambient.py` | 提取 `_run_cellbender()`，统一 `run_cellbender_only()` 与完整 QC 入口的 GPU→CPU fallback 逻辑。 |

已验证：

- `bash -n run_pipeline.sh`
- `bash -n run_samples.sh`
- `python3 -m py_compile python/01_qc_ambient.py`
- `Rscript parse(file=...)` for `R/04_pre_cnv_profiling.R`, `R/07_run_aucell.R`
- `git diff --check`

---

## 目录

1. [总览与优先级](#总览与优先级)
2. [新发现问题](#新发现问题)
3. [仍未修复的遗留问题](#仍未修复的遗留问题)

---

## 总览与优先级

| 优先级 | 问题数（新） | 问题数（遗留） |
|--------|-------------|---------------|
| P1 — 功能正确性（逻辑 Bug、崩溃风险） | 4 | 0 |
| P2 — 代码质量（安全性、重复、可移植性） | 3 | 5 |
| P3 — 性能与可维护性 | 0 | 3 |
| P4 — 风格与一致性 | 0 | 1 |
| **合计** | **7** | **9** |

---

## 新发现问题

### `R/04_pre_cnv_profiling.R`

#### [P1-N1] 双重括号赋值无效，UMAP 诊断图永远全灰

**状态：✅ 已完成 2026-05-03。** `R/04_pre_cnv_profiling.R` 已改为直接索引 `obs_cells[mask]` 后回写 `Candidate_Type`。

**位置：** 第 162–164 行

```r
sobj$Candidate_Type[obs_cells][is_endo] <- "Suspicious Endothelial (CEC)"
sobj$Candidate_Type[obs_cells][is_epi]  <- "Suspicious Epithelial (CTC)"
sobj$Candidate_Type[obs_cells][has_target] <- "Suspicious Driver Expressor"
```

**问题：**  
在 R 中，`x[i][j] <- value` 当 `i` 为字符向量时，`x[i]` 返回一个**临时副本**，对该副本的 `[j] <-` 赋值会被静默丢弃，不回写到 `x`。  
`obs_cells` 是 barcode 字符向量（`colnames(sobj)[sobj$InferCNV_Class == "Observation"]`），因此第 159 行设置的 `"Unclassified / Background"` 对所有细胞永远保留，不会被覆盖。结果是 `UMAP_Malignant_Candidates.pdf` 中所有 obs_cells 均显示为背景色，诊断图失去意义。

**统计数据不受影响**（`sum(is_endo)` 等在第 103–106 行已正确计算），受影响的只是可视化层。

**正确写法：**
```r
sobj$Candidate_Type[obs_cells[is_endo]]  <- "Suspicious Endothelial (CEC)"
sobj$Candidate_Type[obs_cells[is_epi]]   <- "Suspicious Epithelial (CTC)"
sobj$Candidate_Type[obs_cells[has_target]] <- "Suspicious Driver Expressor"
```

---

### `R/07_run_aucell.R`

#### [P1-N2] `meta_file` 未做文件存在性检查

**状态：✅ 已完成 2026-05-03。** `R/07_run_aucell.R` 已在 `read.csv()` 前检查 `_infercnv_metadata.csv`，缺失时记录清晰 error 并跳过当前样本。

**位置：** 第 67–68 行

```r
meta_file <- file.path(sample_dir, "processed", paste0(sid, "_infercnv_metadata.csv"))
ref_meta  <- read.csv(meta_file, row.names = 1)
```

**问题：**  
上方第 60–62 行对 `obj_file`（normalized RDS）做了 `file.exists()` 守卫，但 `meta_file`（Step 04 输出的 InferCNV metadata CSV）未做检查。若 Step 04 失败或被跳过，`read.csv` 会抛出晦涩的 `Error in file(file, "rt"): cannot open the connection` 错误，无法区分"文件缺失"与"文件损坏"。

**修复：** 在第 68 行前加：
```r
if (!file.exists(meta_file)) {
  v10_log$error(sprintf("[%s] Missing metadata file: %s; step 04 may have failed.", sid, meta_file))
  return()
}
```

---

### `run_samples.sh`

#### [P1-N3] `set -e` 缺少 `-u` 和 `pipefail`

**状态：✅ 已完成 2026-05-03。** `run_samples.sh` 已改为 `set -euo pipefail`，并给需要值的 CLI 参数加空值守卫。

**位置：** 第 33 行

**问题：**  
`run_pipeline.sh` 和 `run_batch.sh` 在第一轮审查后已修复为 `set -euo pipefail`，但 `run_samples.sh` 仍为 `set -e`。  
- 缺少 `-u`：未绑定变量静默展开为空字符串（例如 `$RSCRIPT` 未设置时降级为系统 R）  
- 缺少 `-o pipefail`：`cmd1 | cmd2` 中 `cmd1` 失败不被检测

**修复：**
```bash
set -euo pipefail
```

---

### `python/03_normalization.py`

#### [P1-N4] HVG 标记结果未在 `regress_out`/`scale` 前应用

**位置：** 第 26–29 行

```python
sc.pp.highly_variable_genes(adata, ..., n_top_genes=norm_cfg.get('nfeatures', 3000))

sc.pp.regress_out(adata, ['pct_counts_mt'])   # 在全部 ~20k 基因上运行
sc.pp.scale(adata, max_value=10)              # 同上
```

**问题：**  
`sc.pp.highly_variable_genes()` 仅在 `adata.var['highly_variable']` 中标记基因，不自动子集化对象。后续的 `regress_out` 和 `scale` 在**全部**基因上运行，而非仅在 3000 个 HVG 上。  

影响：  
- **性能：** `regress_out` 在 20k 基因上运行，比标准 scanpy 工作流慢约 7–10 倍；`scale` 产生全量稠密矩阵，内存压力大  
- **正确性：** `adata.X` 在此步后变为所有基因的 scaled/regressed 矩阵，下游任何直接读 `adata.X`（非 `adata.layers["data"]`）的代码拿到的是非预期的 scaled 值

**修复选项 A（子集化）：**
```python
sc.pp.highly_variable_genes(adata, ...)
adata = adata[:, adata.var['highly_variable']].copy()
sc.pp.regress_out(adata, ['pct_counts_mt'])
sc.pp.scale(adata, max_value=10)
```
注意：子集化前需保存 `adata.layers["counts"]` 和 `adata.layers["data"]`（已在第 16/24 行保存），确认 bridge/CNV 步骤从 layers 读取而非 `adata.X`。

**修复选项 B（保留全量对象但仅 PCA 用 HVG）：**
```python
sc.tl.pca(adata, svd_solver='arpack', use_highly_variable=True)
```
选项 B 仅解决 PCA，不解决 `regress_out`/`scale` 的性能问题。

---

### `run_pipeline.sh` / `run_samples.sh` 内嵌 Python

#### [P2-N5] 内嵌 Python 用相对路径 `sys.path.insert(0, 'python')`

**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` / `run_samples.sh` 已设置 `SCRNA_REPO_ROOT`，内嵌 Python 通过绝对 repo root 导入 `python/config_utils.py`。

**位置：**  
- `run_pipeline.sh` 第 43、51、86、152 行  
- `run_samples.sh` 第 135、319 行

**问题：**  
`sys.path.insert(0, 'python')` 插入的是相对路径，依赖脚本从 repo 根目录运行。若用户从其他目录调用（如 `bash /abs/path/to/run_pipeline.sh`），Python 导入会静默失败，报出 `ModuleNotFoundError: No module named 'config_utils'` 而非清晰的路径错误。  
`python/00_main.py` 已在第一轮修复为 `Path(__file__).resolve().parent`，内嵌 Python 未同步。

**修复：** 在这些内嵌 Python 段中，将 `sys.path.insert(0, 'python')` 替换为：
```python
import os as _os
sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath('${BASH_SOURCE[0]}')), 'python'))
```
或在 shell 层面传入 `SCRNA_REPO_ROOT` 环境变量，Python 端读取。

---

### `run_pipeline.sh`

#### [P2-N6] 临时文件使用固定 `/tmp/` 路径

**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` 的过滤 config 已改用 `mktemp -d` 下的私有临时目录，并用 `trap` 清理。

**位置：** 第 94、98、102 行

```python
tmp = '/tmp/_run_pipeline_filtered.yaml'
```
```bash
" > /tmp/_pipeline_cfg_path.txt; then
FILTERED_CFG=$(cat /tmp/_pipeline_cfg_path.txt)
```

**问题：**  
- 共享计算节点（多用户）上不同用户的同名临时文件互相覆盖，导致一方读到另一方的 config  
- `/tmp/` 下文件世界可读，config 内容（样本路径、患者ID）可被其他用户读取  
- 并发运行同一脚本时（e.g., 两个样本批次）文件互相覆盖

**修复：** 改为 `mktemp` 生成唯一路径：
```bash
tmp_dir=$(mktemp -d)
trap 'rm -rf "$tmp_dir"' EXIT
# 之后用 "$tmp_dir/filtered.yaml" 替代 '/tmp/_run_pipeline_filtered.yaml'
```

---

## 仍未修复的遗留问题

以下问题在第一轮审查中已识别，当前代码中尚未修复。

### `R/08_clinical_report.R`

#### [P2-L1] `list2env(cls, envir = environment())` 模式过于脆弱

**位置：** 第 1931 行（原审查：第 1921–1922 行）

`cls` 包含 100+ 个字段，`list2env` 将所有字段注入当前函数局部作用域，产生：  
- 不透明的名称冲突（`cls$meta` 会覆盖上方第 1925 行从 `hm$sobj` 读取的局部变量）  
- 函数依赖关系完全不可见，静态分析工具（lintr、IDE）无法追踪  
- 重构时极易引入隐患（随意新增 `cls` 字段可能遮蔽同名局部变量）

注：第 1932 行的注释 `# Restore meta since list2env overwrites it` 已说明此处存在已知冲突，却用"注意事项"代替根本修复。

---

### `R/03_fetch_references.R` + `R/09_pan_leuko.R`

#### [P2-L2] `adaptive_upper` 两处定义的 `n_mads` 默认值不同

**位置：**  
- `R/03_fetch_references.R:66`：`n_mads = 4`  
- `R/09_pan_leuko.R:14`：`n_mads = 3`

两者实现逻辑完全相同（median + n_mads × MAD），但默认 MAD 倍数不一致，意味着 reference 池采样阈值（Step 03）和白细胞分层阈值（Step 09）使用不同严格度，且调用方未显式传入 `n_mads` 时不会察觉差异。`R/08_clinical_report.R` 中的 `get_dynamic_threshold` 是第三个实现。

**建议：** 统一到 `scripts/init_pipeline.R` 中一个函数，调用方显式传入各自场景的 `n_mads`。

---

### `python/01_qc_ambient.py`

#### [P2-L3] CellBender GPU→CPU 回退逻辑重复

**状态：✅ 已完成 2026-05-03。** `python/01_qc_ambient.py` 已提取 `_run_cellbender()`，`run_cellbender_only()` 和完整 QC 入口共用同一套 GPU→CPU fallback。

**位置：** `run_cellbender_only`（约第 88–141 行）和 `run_cellbender_or_fallback`（约第 189–260 行）

两函数包含几乎相同的 GPU→CPU→raw_dir 三级回退链，以及相同的 CellBender 参数组装逻辑。任何针对 CellBender 参数的修复必须同步修改两处。

---

### 多文件 — 硬编码用户路径

#### [P2-L4] `/path/to/data/` 和 `${HOME}/` 硬编码为默认值

**涉及文件：**

| 文件 | 示例行 | 内容 |
|------|-------|------|
| `python/01_pileup.py` | ~144, 153, 188, 258, 262, 266 | BAM 目录、VCF、Eagle2、1000G 参考路径 |
| `python/01_pileup.py` | ~271 | Rscript 路径 |
| `scripts/sync_manifest.py` | 多处 | `/data/from_Dxu_*`、`/path/to/data/` |
| `scripts/gen_full_config.py` | BASE 变量 | `/path/to/raw-matrices` |
| `run_pipeline.sh` | ~68 | `OUT_DIR` 默认值 |
| `run_samples.sh` | 123–124 | `RSCRIPT` / `PYTHON` 路径（但已用 `$HOME`，较好） |

以上路径在其他用户机器上静默失败，`FileNotFoundError` 不指出路径来源。

---

### `R/09_pan_leuko.R`

#### [P3-L5] 纵向追踪 CSV 全量读写

**位置：** 约第 480–505 行

每次样本运行都完整读取追踪 CSV、过滤旧条目、追加新条目、全量写回。随时间点增多（尤其长期纵向队列），文件增大后：
- 读写时间线性增长  
- 多样本并发运行存在写竞争（无文件锁）

---

### `R/07_run_aucell.R`

#### [P3-L6] `CAML_Base` 基因集包含 `"CD45"` 和 `"PTPRC"` 重复

**位置：** 第 26 行

```r
CAML_Base = c(mono_mac_markers, epithelial_exclusion, "CD45", "PTPRC")
```

`"CD45"` 是 `PTPRC` 的别名，在表达矩阵中只有 `PTPRC` 这一行名。`"CD45"` 永远不匹配任何行，人为增大基因集大小，导致 `aucMaxRank` 分母变大、AUC 分数系统性偏低。

同时，`PTPRC` 又出现在第 31 行的 `Leukocyte_PBMC` 基因集中，意味着该基因在两个模块中重复计权。

---

### `scripts/benchmark_summarize.py`

#### [P3-L7] `_TRACKED_FIELDS` 超长平铺列表无分版本分组

**位置：** 约第 219–317 行

100+ 条目的平铺列表混合了 V12–V14b 各版本字段，无注释标注字段所属版本或业务模块。废弃字段无法识别，字段拼写错误导致静默缺失（无启动时校验）。

---

### `configs/`

#### [P4-L8] 样本 ID 命名约定不统一

部分 `samples[].id` 使用连字符（`CTC-20250109-1`），部分使用下划线（`CTC_20250227_R_COP`）。影响检查点文件名、日志文件名及目录路径，跨样本对比脚本需额外处理。

---

#### [P3-L9] `strategy_audit` 块三处重复

同一 `pla_burden_lock_20260429` 块（完整内容相同）出现于：
- `configs/run_config.yaml` 第 17–33 行  
- `configs/test_config.yaml` 第 17–33 行  
- `configs/run_config_full.yaml` 第 18–31 行  

每次更新策略审计需同步修改三处，容易造成版本漂移。

---

*本文档由静态代码审查生成，未运行代码。建议按 P1-N → P2 顺序修复。*
