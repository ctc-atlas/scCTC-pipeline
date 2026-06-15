# 代码审查报告 — scRNA-ana Pipeline

**日期：** 2026-05-02  
**范围：** R/、python/、scripts/、configs/ 全部源文件  
**方法：** 静态分析，未运行任何代码  

本文档仅记录问题和建议，不包含任何代码修改。

---

## 目录

1. [总览与优先级](#总览与优先级)
2. [R 脚本](#r-脚本)
3. [Python 脚本](#python-脚本)
4. [Shell 脚本](#shell-脚本)
5. [YAML 配置文件](#yaml-配置文件)
6. [横向问题](#横向问题)

---

## 总览与优先级

| 优先级 | 问题数 |
|--------|--------|
| P0 — 生产安全性（静默错误、数据污染） | 8 |
| P1 — 功能正确性（逻辑 Bug、崩溃风险） | 18 |
| P2 — 代码质量（重复代码、魔法数字、命名） | 24 |
| P3 — 性能 | 9 |
| P4 — 风格与一致性 | 12 |
| **合计** | **71** |

### 最高优先级（P0）立即修复

| # | 位置 | 问题 |
|---|------|------|
| P0-1 | `scripts/logger_utils.R` | ✅ 已完成 2026-05-02：新增 `$warn()` → WARNING alias，保留现有 `$warning()` |
| P0-2 | `R/05_run_infercnv.R` | ✅ 已完成 2026-05-02：缺输入/无有效 reference 时 `stop()`，让 `mclapply` 失败检测生效 |
| P0-3 | `R/08_clinical_report.R:1486` | ✅ 已完成 2026-05-02：`background` 扣减项加入 `v_lp_ctc` |
| P0-4 | `R/03_fetch_references.R:214` | ✅ 已完成 2026-05-02：`keep_idx` 空值守卫，避免负索引崩溃 |
| P0-5 | `python/04_bridge.py:26` | ✅ 已完成 2026-05-02：先写入 `io.BytesIO()` 再 gzip，避免 `mmwrite` 直接写 gzip stream |
| P0-6 | `run_preprocess.sh:152` | ✅ 已完成 2026-05-02：H5 路径改由 `H5_PATH` 环境变量传入 Python |
| P0-7 | `scripts/post_starsolo_v3.sh:128` | ✅ 已完成 2026-05-02：checkpoint 清理改为每样本目录，避免删除整个运行目录 |
| P0-8 | `configs/run_config_full.yaml` | ✅ 已完成 2026-05-02：改为 `extends: run_config.yaml` 继承 V14 配置，并同步 `strategy_docs` / Numbat 参数 |

### Pileup 及前置步骤补充修复（2026-05-02）

| # | 位置 | 状态 |
|---|------|------|
| PILEUP-1 | `run_samples.sh` | ✅ 已完成：pileup checkpoint bootstrap 需 `df_allele.tsv.gz` 与当前 bridge hash 匹配 |
| PILEUP-2 | `run_samples.sh` / `run_qc_pileup.sh` | ✅ 已完成：bridge 完整性需 matrix/features/barcodes/metadata/hash 同时存在 |
| PILEUP-3 | `python/01_pileup.py` | ✅ 已完成：内嵌 R 脚本显式加载 `gtf_hg38` |
| PILEUP-4 | `configs/run_config.yaml` / `configs/run_config_full.yaml` | ✅ 已完成：默认启用 `run_pileup_before_r`，pileup 失败将显式阻断 downstream R |
| PILEUP-5 | `python/01_pileup.py` | ✅ 已完成：BAM discovery 增加 STARsolo batch output 路径 |
| PILEUP-6 | `run_qc_pileup.sh` / `python/04_bridge.py` | ✅ 已完成：bridge hash 改为 barcode 内容 + config 指纹，并写入 pileup `.bridge_hash` |
| PILEUP-7 | `python/01_qc_ambient.py` | ✅ 已完成：`filtered`→`raw` 只替换末级目录名 |
| PILEUP-8 | `python/01_qc_ambient.py` | ✅ 已完成：CellBender fallback 改读解析后的 raw matrix dir |

---

## R 脚本

### `scripts/logger_utils.R`

#### [P0] `$warn` 方法缺失
**状态：✅ 已完成 2026-05-02。** `scripts/logger_utils.R` 已新增 `warn = function(msg) .write_log("WARNING", msg)` alias。

logger 只暴露 `info`、`warning`、`error` 三个方法，但 `08_clinical_report.R` 多处调用 `v10_log$warn(...)`（简写形式）。R 中调用 NULL 列表元素静默返回 NULL，这些日志调用完全丢失。

**修复：** 在返回的 list 中添加 `warn = function(msg) .write_log("WARNING", msg)` 别名，或将所有 `$warn(` 替换为 `$warning(`。

#### [P2] 多 worker 共享同一日志文件
**状态：✅ 已完成 2026-05-03。** R logger 文件名已加入 `module_name`，从每样本 run-level 日志拆成每样本每模块日志，降低并行/长流程日志交错风险。

`05_run_infercnv.R` 使用 `mclapply` 时，所有 worker 写入同一个日志文件，日志行会交错混乱，且无文件锁保护。

**修复：** 在日志文件名中追加 worker PID 或 sample ID，或使用每样本独立日志目录。

---

### `scripts/init_pipeline.R`

#### [P1] `infer_tumor_type` 将 SCLC 错误映射为 NSCLC
**状态：✅ 已完成 2026-05-03。** `scripts/init_pipeline.R`、`python/config_utils.py`、`scripts/manifest_to_config.py` 已在通用 lung 匹配前识别 `sclc|小细胞` 并返回 `small_cell_lung_cancer`。

`infer_tumor_type("SCLC")` 返回 `"non_small_cell_lung_cancer"`，生物学上错误。`08_clinical_report.R` 用 `target_tumor_type` 选择标记物面板，此错误映射会导致 SCLC 样本使用错误的抗原面板。

**修复：** 在通用 lung 匹配之前添加 `if (grepl("sclc|小细胞", text)) return("small_cell_lung_cancer")`。

---

### `R/01_bridge.R`

#### [P1] 未验证 Read10X 所需文件是否存在
**状态：✅ 已完成 2026-05-03。** `R/01_bridge.R` 已在 `Read10X` 前检查 `matrix.mtx.gz`、`features.tsv.gz`、`barcodes.tsv.gz` 和 `metadata.csv`，并用清晰日志跳过损坏样本。

`Read10X(data.dir = bridge_dir)` 在 MTX/features/barcodes 三件套缺失时报错信息不友好。

**修复：** 调用 `Read10X` 前检查三个必需文件是否存在，并用 `tryCatch` 包裹并记录清晰的错误日志。

#### [P1] CreateSeuratObject 失败时无零细胞数守卫
**状态：✅ 已完成 2026-05-03。** `R/01_bridge.R` 已在 `CreateSeuratObject` 前守卫零细胞/零基因矩阵。

若 `counts_mat` 行数或列数为零，`CreateSeuratObject` 会报出难以理解的错误。

**修复：** 添加 `if (ncol(counts_mat) == 0 || nrow(counts_mat) == 0) { v10_log$error(...); next }`。

---

### `R/02_lineage_scoring.R`

#### [P2] 混用 `cat` 和 `v10_log` 日志风格
**状态：✅ 已完成 2026-05-03。** `R/02_lineage_scoring.R` 已将缺失输入和完成信息改为结构化 `v10_log` 记录。

第 23–24、78 行用 `cat(sprintf(...))` 输出"skipping"和"Error"信息，其余均使用 `v10_log`。`cat` 输出不写入结构化日志文件。

**修复：** 将所有 `cat(sprintf(...))` 替换为 `v10_log$warning(...)` / `v10_log$error(...)`。

#### [P1] `is.null(axes_list)` 时静默跳过而非报致命错误
**状态：✅ 已完成 2026-05-03。** `R/02_lineage_scoring.R` 已将缺失 `identity_axes` 改为记录 error 后 `quit(status=1)`；缺少输入 RDS 时改为结构化 warning。

config 缺少 `identity_axes` 时，模块对每个样本静默跳过（输出一行 `cat("Error: ...")`），流水线继续认为线性评分成功，污染所有下游模块。

**修复：** 改为 `v10_log$error(...)` 后 `quit(status=1)`，这是配置致命错误。

---

### `R/03_fetch_references.R`

#### [P0] `ref_label[-NULL]` 崩溃
**状态：✅ 已完成 2026-05-02。** `R/03_fetch_references.R` 已对空 `keep_idx` 增加守卫。

当 `keep_idx` 为空（所有参考类型细胞数均低于 `max_ref`）时，`ref_label[-logical(0)]` 抛出类型错误：*"only 0's may be mixed with negative subscripts"*。

**修复：**
```r
if (length(keep_idx) > 0) {
  all_pool <- unlist(lapply(ref_types, function(rt) which(ref_label == rt)))
  not_kept <- setdiff(all_pool, keep_idx)
  ref_label[not_kept] <- "Observation"
}
```

#### [P1] `set.seed(42)` 在池采样循环内部
**状态：✅ 已完成 2026-05-03。** `R/03_fetch_references.R` 已将 `set.seed(42)` 移到 reference 类型循环外。

第 201 行 `set.seed(42)` 在 `for (rt in ref_types)` 内部，每次循环都重置种子，使 T 细胞、单核细胞、中性粒细胞等各池的采样起点相同，结果相关且非独立随机。

**修复：** 将 `set.seed(42)` 移到循环外部。

#### [P1] `meta$nFeature_RNA` 无守卫
**状态：✅ 已完成 2026-05-03。** `R/03_fetch_references.R` 已显式检查 `nFeature_RNA`，缺失时记录 error 并停止当前模块。

若该列不存在，`cut(pool_depth, ...)` 会崩溃。

**修复：** 添加 `if (!"nFeature_RNA" %in% colnames(meta)) { ...; return(...) }`。

#### [P2] saveRDS 非原子写入
**状态：✅ 已完成 2026-05-03。** `R/03_fetch_references.R` 已改为 `tmp + file.rename()`，失败时 fallback 到 copy+unlink。

第 229 行直接覆盖写入，进程中断会产生损坏的 RDS。`02_lineage_scoring.R` 已有 tmp + rename 的原子写模式。

**修复：** 采用与 `02_lineage_scoring.R` 相同的原子写模式。

---

### `R/04_pre_cnv_profiling.R`

#### [P1] `num_obs == 0` 时除以零
**状态：✅ 已完成 2026-05-03。** `R/04_pre_cnv_profiling.R` 已在 0 个 Observation 细胞时记录 warning 并跳过 profiling；同时修复缺少 `Observation` table 项导致的 NA 计数。

第 99–120 行所有 `100 * sum(is_xxx) / num_obs` 运算在无观测细胞时产生 `NaN`/`Inf`。

**修复：** 添加 `if (num_obs == 0) { v10_log$warning("No Observation cells; skipping profiling."); return() }`。

#### [P2] `dist` 变量名遮蔽 `base::dist`
**状态：✅ 已完成 2026-05-03。** `R/04_pre_cnv_profiling.R` 已重命名为 `class_dist`。

第 32 行 `dist <- table(...)` 覆盖 base R 的 `dist()` 函数。

**修复：** 重命名为 `class_dist` 或 `ref_class_counts`。

#### [P2] 魔法数字 `0.25` 硬编码
**状态：✅ 已完成 2026-05-03。** `R/04_pre_cnv_profiling.R` 已改为读取 `config$thresholds$doublet_score %||% 0.25`。

第 140 行 `Doublet_Score > 0.25` 硬编码，而其他模块从 config 读取 `thr$doublet_score %||% 0.25`。

**修复：** 从 config 读取阈值。

#### [P3] `GetAssayData` 调用两次
**状态：✅ 已完成 2026-05-03。** `R/04_pre_cnv_profiling.R` 已在打分前提取一次 RNA data layer 并复用。

第 57 行和第 75 行分别提取矩阵，造成重复开销。

**修复：** 在 `calc_score` 定义前提取一次，通过闭包传入。

---

### `R/05_run_infercnv.R`

#### [P0] `return()` 代替 `stop()` 导致失败检测失效
**状态：✅ 已完成 2026-05-02。** 缺少输入文件或无有效 reference group 时改为记录 error 后 `stop()`。

`run_infercnv_pipeline` 在前提条件失败时用 `return()` 而非 `stop()`。`mclapply` 通过 `try-error` 检测异常，但普通 `return(NULL)` 不触发此检测，导致 `failures` 向量永远为空，失败样本被静默忽略。

**修复：** 将所有错误分支的 `return()` 改为 `stop(sprintf("[%s] Missing required files...", sid))`。

#### [P2] `library(parallel)` 位置错误
**状态：✅ 已完成 2026-05-03。** `R/05_run_infercnv.R` 已将 `parallel` 纳入顶部 `suppressPackageStartupMessages` 块。

`library(parallel)` 出现在函数定义之后而非文件顶部的 `suppressPackageStartupMessages` 块内。

#### [P1] 基因顺序文件下载无完整性校验
**状态：✅ 已完成 2026-05-03。** `R/05_run_infercnv.R` 已改为下载到临时文件，检查下载成功和最小文件大小后再安装。

第 14–21 行从远端下载，无校验和验证，部分下载或网络故障会留下损坏文件并在后续运行中静默使用。

**修复：** 在 `download.file` 外加 `tryCatch`，检查下载文件大小，或在 config 中存储预期 MD5。

---

### `R/06_infercnv_scoring.R`

#### [P1] `moderate_z` 计算冗余且逻辑矛盾
**状态：✅ 已完成 2026-05-03。** `R/06_infercnv_scoring.R` 已删除不可达的重复赋值。

第 120 行已用 `%||%` 完成默认值赋值，第 121 行的 `if (is.null(...)) moderate_z <- ...` 是永远不会执行的死代码，但其存在令读者误以为 config 值会被覆盖。

**修复：** 删除第 121 行。

#### [P2] `mclust`、`data.table` 未在 library 块声明
**状态：✅ 已完成 2026-05-03。** `R/06_infercnv_scoring.R` 已在启动时用 `requireNamespace()` 检查 `mclust` 和 `data.table`。

这两个包通过命名空间调用（`mclust::Mclust`、`data.table::fread`），但未在顶部 `library()` 或可用性检查中声明。若包未安装，报错信息难以理解。

**修复：** 在文件顶部添加 `requireNamespace` 检查。

#### [P3] `GetAssayData` 多次提取同一矩阵
**状态：✅ 已完成 2026-05-03。** `R/06_infercnv_scoring.R` 已在读取 Seurat 对象后提取一次 counts layer，并传给 Numbat/SCEVAN 子流程复用。

`run_scevan_restricted` 和主循环中 `GetAssayData` 被多次调用，每次都提取可能很大的稀疏矩阵。

**修复：** 在循环外提取一次，按列子集化。

---

### `R/07_run_aucell.R`

#### [P1] `CAML_Base` 基因集包含 `"CD45"` 和 `"PTPRC"` 重复基因
第 15 行同时包含基因别名 `"CD45"` 和官方符号 `"PTPRC"`，但表达矩阵中只有 `PTPRC`，`"CD45"` 永远不匹配任何行，人为增大了基因集大小，AUC 分数偏低。

**修复：** 从基因列表中删除 `"CD45"`，只保留 `"PTPRC"`。

#### [P1] config 键为 NULL 时 `all_sets` 静默缩减
**状态：✅ 已完成 2026-05-03。** `R/07_run_aucell.R` 已将 AUCell gene set 构建移入函数，给关键 config 键加空值守卫和 warning，并在所有 gene set 为空时显式跳过。

若 `config$infercnv_baseline$mono_mac_markers` 等键缺失，`c()` 静默丢弃 NULL，可能产生过小甚至空的基因集，导致 `AUCell_calcAUC` 报错。

**修复：** 添加 NULL 守卫：`mono_mac_markers <- config$infercnv_baseline$mono_mac_markers %||% character(0)`，并在空集时记录警告。

#### [P1] 无观测细胞时静默返回，无日志
**状态：✅ 已完成 2026-05-03。** `R/07_run_aucell.R` 已在 0 个 Observation 细胞时记录 warning。

第 60–62 行静默返回，无法区分"运行后发现 0 个细胞"和"从未运行"。

**修复：** 添加 `v10_log$warning(sprintf("[%s] No Observation cells; AUCell skipped.", sid))`。

#### [P2] `all_sets` 在模块加载时组装而非在函数内部
**状态：✅ 已完成 2026-05-03。** `R/07_run_aucell.R` 已将 AUCell gene set 构建移入 `build_aucell_gene_sets()`，在样本运行时完成。

`all_sets` 在 `source()` 时即被评估，在 config 完全加载前运行。

**修复：** 将 `all_sets` 的组装移入 `run_aucell_profiling()` 函数内部。

---

### `R/08_clinical_report.R`

#### [P0] `v_lp_ctc` 未从 `background` 计数中减去
**状态：✅ 已完成 2026-05-02。** `background` 计算的扣减向量已加入 `v_lp_ctc`。

第 1486–1490 行的 `background` 计算减去了已分类细胞计数，但漏掉了 `v_lp_ctc`，导致 LP-CTC 细胞被双重计数：一次在 `background`（未减去），一次在报告指标中。

**修复：** 在 `background` 计算的求和中加入 `cls$v_lp_ctc %||% 0L`。

#### [P0] `v10_log$warn(...)` 方法不存在（见 logger_utils.R P0-1）
**状态：✅ 已完成 2026-05-02。** `scripts/logger_utils.R` 已新增 `$warn()` alias；此处为同一问题的交叉引用。

第 443、1046、1138、1872 行调用静默失败，其中包含临床重要警告（如 `endo_gold_collapsed` 指示假阳性风险升高）。

#### [P1] `exists("final_cnv_df")` 作用域检查不可靠
**状态：✅ 已完成 2026-05-03。** `R/08_clinical_report.R` 已在读取前初始化 `final_cnv_df <- NULL`，并改用 `!is.null(final_cnv_df)` 检查。

第 286 行依赖 `exists()` 检查局部变量，若同一 R session 中 `load_sample_data` 被调用两次，上一次调用残留的 `final_cnv_df` 可能骗过该检查。

**修复：** 在 `if (file.exists(final_cnv_path))` 块前添加 `final_cnv_df <- NULL`，并将 `exists("final_cnv_df")` 改为 `!is.null(final_cnv_df)`。

#### [P1] `..count..` 废弃语法
**状态：✅ 已完成 2026-05-03。** `R/08_clinical_report.R` 已替换为 `after_stat(count)`。

第 2535、2719 行使用 ggplot2 3.4.0 后已废弃的 `..count..` 语法，当前版本报 deprecation warning，未来版本将报错。

**修复：** 替换为 `after_stat(count)`。

#### [P3] InferCNV 对象从磁盘加载两次
**状态：✅ 已完成 2026-05-03。** `R/08_clinical_report.R` 已在 `build_report_pdf()` 内用闭包缓存 InferCNV expression matrix，Page 3/Page 8 复用同一次读取。

第 2298 和 2850 行在同一 `build_report_pdf` 调用中各加载一次 InferCNV RDS，两次加载大文件代价高昂。

**修复：** 在两个条件块外部加载一次并复用。

#### [P3] 每次 `build_report_pdf` 调用三次 O(n_samples) 线性扫描
**状态：✅ 已完成 2026-05-03。** `build_report_pdf()` 已提前按 `sid` 解析 `sample_cfg`，复用 matrix/tumor/patient/platform 元数据。

第 2133、2236、2428–2434 行用 `for(s in config$samples) { if(s$id == sid) ... }` 查找 `matrix_dir`、`target_tumor_type` 等，大样本队列性能差。

**修复：** 提前构建一次 `setNames(config$samples, ...)` 查找表。

#### [P3] `AddModuleScore` 在全 Seurat 对象上运行
**状态：✅ 已完成 2026-05-03。** Hallmark 打分已先子集到 rare cells，再把结果写回原 Seurat metadata。

第 1867 行对所有细胞（包括背景 WBC）计算 Hallmark 分数，但只导出 `rare_cells` 的结果，浪费大量 CPU/内存。

**修复：** 在 `profile_hallmarks` 中先将 Seurat 对象子集为 `rare_cells` 再计算。

#### [P2] `list2env(cls, envir = environment())` 模式过于脆弱
第 1921–1922 行将 100+ 个 `cls` 字段注入局部环境，产生不透明的名称冲突，使函数依赖关系完全不可见，极难重构。

**修复：** 改为显式传递所需字段，或以 `cls$field` 方式访问。

#### [P2] 多个包未在 library 块声明
**状态：✅ 已完成 2026-05-03。** `R/08_clinical_report.R` 已在启动块声明 `grid`、`gtable`、`cowplot`、`reshape2`、`stringr`。

`reshape2`、`stringr`、`cowplot`、`grid`、`gtable` 通过命名空间调用但未在 `suppressPackageStartupMessages` 中列出。

---

### `R/09_pan_leuko.R`

#### [P2] `adaptive_upper` 逻辑三处重复
`09_pan_leuko.R` 第 14–26 行、`03_fetch_references.R` 第 66–71 行、`08_clinical_report.R` 中的 `get_dynamic_threshold` 均实现了相同的 median + n_mads × MAD 逻辑。

**修复：** 将规范实现移入 `scripts/init_pipeline.R` 或共享工具文件。

#### [P1] CD4/CD8 基因集 NULL 时静默失效
**状态：✅ 已完成 2026-05-03。** `R/09_pan_leuko.R` 已在 CD4/CD8 split 前检查 `pan_leuko_ana.cd4_t` 与 `pan_leuko_ana.cd8_t`，缺失时记录 error 并跳过当前样本的 pan-leuko 输出。

第 164–165 行 `g_max(cfg$cd4_t, t_cells)` 在 `cfg$cd4_t` 为 NULL 时返回全零分数，所有 T 细胞被分配到 `other_t_cells`，CD4/CD8 分拆静默失败。

**修复：** 添加 `if (is.null(cfg$cd4_t) || is.null(cfg$cd8_t)) { v10_log$error(...); return() }`。

#### [P2] `for (i in 1:nrow(df))` 在空 data frame 时迭代两次
**状态：✅ 已完成 2026-05-03。** `R/09_pan_leuko.R` 已改为 `seq_len(nrow(df))`。

`1:0` 求值为 `c(1, 0)`，在空 data frame 时会以无效索引执行循环体两次。

**修复：** 改为 `seq_len(nrow(df))`。

#### [P3] 纵向追踪 CSV 每次运行全量读写
每次运行都全量读取、过滤、写回追踪文件，随时间点增多性能下降。

**修复：** 考虑使用 `data.table::fwrite` 或基于 append 的写入。

---

## Python 脚本

### `python/01_pileup.py`

#### [P1] embedded R 脚本中 `gtf_hg38` 未定义
**状态：✅ 已完成 2026-05-02。** 内嵌 R phasing 脚本已添加 `data("gtf_hg38", package = "numbat", envir = environment())`。

第 394 行调用 `numbat:::preprocess_allele(... gtf = gtf_hg38, ...)` 但 `gtf_hg38` 未在 R header/body 中赋值。某些 numbat 版本或安装配置下会报 `Error: object 'gtf_hg38' not found`。

**修复：** 在 R body 中添加 `data("gtf_hg38", package = "numbat", envir = environment())`。

#### [P1] `str.replace("filtered", "raw")` 替换所有匹配项
**状态：✅ 已完成 2026-05-02。** `python/01_qc_ambient.py` 已改用 `Path(...).name == "filtered"` 只替换末级目录。

第 88、197 行 `cb_input_dir.replace("filtered", "raw")` 会替换路径中所有 `"filtered"` 出现，例如 `<root>/filtered_results/sample/filtered` 会变成 `<root>/raw_results/sample/raw`，破坏中间路径组件。

**修复：**
```python
from pathlib import Path
p = Path(cb_input_dir)
if p.name == "filtered":
    cb_input_dir = str(p.parent / "raw")
```

#### [P2] CellBender 逻辑重复
`run_cellbender_only` 和 `run_cellbender_or_fallback` 中有近乎相同的代码块，包括相同的 `filtered`→`raw` 替换。

**修复：** 提取 `_run_cellbender(...)` 辅助函数。

#### [P2] CellBender subprocess 缺少 `capture_output`
**状态：✅ 已完成 2026-05-03。** `python/01_qc_ambient.py` 已统一通过 `_run_logged_subprocess()` 捕获 stdout/stderr，并记录尾部输出到样本日志。

CellBender 子进程输出直接到进程 stdout/stderr，在批量运行中不写入样本日志，且在终端产生噪音。

**修复：** 添加 `capture_output=True, text=True`，统一记录尾部输出行。

#### [P2] 硬编码用户特定路径作为默认值
`/path/to/data/...` 和 `${HOME}/miniconda3/...` 以默认参数形式硬编码在多处，在其他机器上静默失败。

**修复：** 将所有默认路径移入 YAML config；对 Rscript 使用 `shutil.which("Rscript")` 作为便携回退。

#### [P3] `_count_vcf_records` 逐行读取整个 VCF
**状态：✅ 已完成 2026-05-03。** `python/01_pileup.py` 已改为遇到第一条非注释 VCF 记录即返回，空文件才扫描到底。

对于全基因组 VCF（可能数百万条记录），仅为检查是否为空而逐行读取效率极低。

**修复：** 改为短路检测：找到第一条非注释行即返回 `True`。

#### [P1] phasing ncores 从 `pileup` config 读取而非 `phasing` config
**状态：✅ 已完成 2026-05-02。** phasing 线程数已优先读取 `config['phasing']['ncores']`，缺失时再回退到 `pileup.ncores`。

第 224 行从 `config['pileup']['ncores']` 读取，忽略了 `config['phasing']['ncores']`，若用户为 phasing 配置了独立核数（如因内存限制），该设置被静默忽略。

---

### `python/01_qc_ambient.py`

#### [P3] `_raw_mean_score` 重复计算 `adata.X.sum(axis=1)`
**状态：✅ 已完成 2026-05-03。** `python/01_qc_ambient.py` 已在 rescue 评分前预计算一次 `row_sums` 并复用。

第 315–318 行，`_raw_mean_score` 被调用三次，每次都重新计算行求和。对大矩阵代价较高。

**修复：** 在外部计算一次 `row_sums` 并传入，或缓存结果。

#### [P4] `from scipy.sparse import issparse` 在内部函数中重复导入
**状态：✅ 已完成 2026-05-03。** `python/01_qc_ambient.py` 已将 `issparse` 导入移到模块顶层。

每次调用 `_raw_mean_score` 都触发一次导入语句。

**修复：** 移到模块顶层。

---

### `python/02_doublet_rescue.py`

#### [P1] 回退时 `doublet_scores` 类型不一致
**状态：✅ 已完成 2026-05-03。** `python/02_doublet_rescue.py` 的 Scrublet 失败回退已改为 `np.zeros(len(adata), dtype=float)`。

Scrublet 失败时，`doublet_scores` 是 Python int 列表；成功时是 NumPy float 数组。拼接多个样本时会产生 dtype 不一致问题。

**修复：** 使用 `np.zeros(len(adata), dtype=float)` 作为回退值。

---

### `python/03_normalization.py`

#### [P1] HVG 选择结果未在 PCA 前应用
`sc.pp.highly_variable_genes()` 标记基因但不子集化对象，`regress_out` 和 `scale` 在**全部**基因上运行，比必要的慢得多。

**修复：** 在 `regress_out`/`scale` 前：`adata = adata[:, adata.var['highly_variable']].copy()`，或明确传 `use_highly_variable=True` 给 `sc.tl.pca()`。

#### [P1] UMAP 和 Leiden 无随机种子
**状态：✅ 已完成 2026-05-03。** `python/03_normalization.py` 已从 `normalization.random_seed` 读取随机种子，默认 42，并传给 UMAP/Leiden。

`sc.tl.umap()` 和 `sc.tl.leiden()` 未设 `random_state`，不同 scanpy 版本结果不可复现。临床流水线中可重复性是硬性要求。

**修复：** 添加 `random_state=42`；通过 `norm_cfg.get('random_seed', 42)` 暴露到 config。

#### [P2] `calculate_qc_metrics` 在 `03` 中重复调用
**状态：✅ 已完成 2026-05-03。** `python/03_normalization.py` 已仅在 `pct_counts_mt` 缺失时计算 QC metrics。

`01_qc_ambient.py` 已计算过 `pct_counts_mt`，`03_normalization.py` 第 17–18 行再次调用是冗余的。

**修复：** 添加守卫 `if 'pct_counts_mt' not in adata.obs`，或直接删除重复调用。

---

### `python/04_bridge.py`

#### [P0] `scipy.io.mmwrite` 写入 gzip 文件对象可能静默写出未压缩数据
**状态：✅ 已完成 2026-05-02。** `python/04_bridge.py` 已改为先写入 `io.BytesIO()`，再将完整 Matrix Market 内容写入 `matrix.mtx.gz`。

第 26–27 行将 `gzip.GzipFile` 传给 `mmwrite`，但 `mmwrite` 内部调用 `seek()` 回填头部维度。`gzip.GzipFile` 不支持 `seek()`，可能静默失败（旧 scipy）或抛出 `OSError`（新 scipy）。

**修复：**
```python
buf = io.BytesIO()
sio.mmwrite(buf, counts.T)
with gzip.open(matrix_path, 'wb') as gz:
    gz.write(buf.getvalue())
```

#### [P2] features 文件缺少 gene ID 列
**状态：✅ 已完成 2026-05-02。** `features.tsv.gz` 已改为标准 10x 三列：`gene_id`、`gene_name`、`feature_type`。

10x v3 features.tsv 格式要求三列（gene_id、gene_name、feature_type），当前只写 gene_name 单列，Seurat `Read10X` 可能失败或静默丢行。

**修复：** 每行写 `f"{g}\t{g}\tGene Expression\n"`。

---

### `python/00_main.py`

#### [P2] 模块导入使用硬编码相对路径
**状态：✅ 已完成 2026-05-03。** `python/00_main.py` 已基于 `Path(__file__).resolve().parent` 加载 Phase 0 子模块，不再依赖当前工作目录。

`import_mod("python/01_qc_ambient.py", ...)` 在模块**导入时**执行，依赖当前工作目录为 repo 根目录。若从其他目录运行则静默失败。

**修复：** 使用 `Path(__file__).parent` 构造绝对路径，或为 `python/` 目录添加 `__init__.py`。

#### [P1] 主循环无每样本异常捕获
**状态：✅ 已完成 2026-05-03。** `python/00_main.py` 已对每个样本包裹异常捕获，记录失败样本并在循环结束后以非零退出。

第 127–133 行的主处理循环无 per-sample `try/except`，单个样本的未处理异常会中断整个多样本运行。

**修复：** 为每个样本包裹 `try/except Exception`，记录错误后 `continue`。

---

### `python/config_utils.py`

#### [P2] `_infer_tumor_type` 中 spike-in 默认值为 `"breast_cancer"`
**状态：✅ 已完成 2026-05-03。** `python/config_utils.py` 已将无法识别的 spike-in tumor type 默认值改为 `"unknown"`。

当 spike-in 样本的病种字符串不匹配任何关键词时，静默返回 `"breast_cancer"`，A549 肺癌 spike-in 若缺少 "lung" 关键词会被错误分类。

**修复：** 不匹配时返回 `"unknown"`，或添加 `spike_tumor_type` 专用字段。

#### [P2] `_infer_tumor_type` 逻辑与 `scripts/manifest_to_config.py` 重复
**状态：✅ 已完成 2026-05-03。** `scripts/manifest_to_config.py` 已复用 `python/config_utils.py::_infer_tumor_type`。

相同的关键词映射逻辑在两处各维护一份副本，任何新增关键词必须同步修改两处。

**修复：** 统一到 `python/config_utils.py`，`manifest_to_config.py` 从中导入。

---

### `python/logger_utils.py`

#### [P2] `_loggers` 字典永不清理，logger 引用累积
**状态：✅ 已完成 2026-05-03。** `python/00_main.py` 和 `python/05_pileup_main.py` 已在每个样本完成后关闭对应 logger handler。

`close_v10_logger` 存在但从未在流水线代码中调用（`00_main.py`、`05_pileup_main.py` 均未调用），长期运行会积累旧 logger 引用和文件句柄。

**修复：** 在 `00_main.py` 每个样本处理函数末尾调用 `close_v10_logger(sid)`。

---

### `scripts/build_manifest.py`

#### [P1] 按整数索引读取 CSV 列，极度脆弱
**状态：✅ 已完成 2026-05-03。** `scripts/build_manifest.py` 已改为按 CSV 表头读取字段，并在启动时验证必需列，避免列插入/重排导致静默错位。

第 39–43、50–52 行通过硬编码索引（`row[1]`、`row[4]`、`row[12]`、`row[21]` 等）访问列，任意列的插入或重排都会静默导致字段赋值错误。`row[24]` 的访问无边界检查（`len(raw_row) < 15` 只守护到第 14 列）。

**修复：** 改用 `csv.DictReader`，按列名访问；启动时验证表头。

#### [P1] `f"{sn_clean}" in m_lower.split("/")[-3:]` 永远为 False
**状态：✅ 已完成 2026-05-03。** `scripts/build_manifest.py` 已改为 `any(sn_clean in part for part in m_lower.split("/")[-3:])`。

第 73 行对列表的 `in` 做精确匹配，而非子串匹配；样本名需与某个目录组件**完全相等**才匹配。

**修复：** 改为 `any(sn_clean in part for part in m_lower.split("/")[-3:])`。

#### [P4] 无 `main()` 守卫，导入时即执行
**状态：✅ 已完成 2026-05-03。** `scripts/build_manifest.py` 已封装为 `main()`，仅在脚本入口执行生成逻辑。

**修复：** 添加 `if __name__ == "__main__":` 守卫。

---

### `scripts/manifest_to_config.py`

#### [P1] `elif matrix_raw:` 分支逻辑错误
**状态：✅ 已完成 2026-05-03。** `scripts/manifest_to_config.py` 已删除 `matrix_raw == matrix_dir` 时仍写入 `matrix_raw` 的冗余分支。

第 88–91 行：

```python
if matrix_raw and matrix_raw != matrix_dir:
    entry["matrix_raw"] = matrix_raw
elif matrix_raw:                            # matrix_raw == matrix_dir
    entry["matrix_raw"] = matrix_raw       # 仍然存储，与意图相反
```

当 `matrix_raw == matrix_dir` 时 `elif` 分支依然存储 `matrix_raw`，而意图应是此时省略该字段。

**修复：** 删除 `elif` 分支。

#### [P3] `append_to_existing` 读取配置文件两次
**状态：✅ 已完成 2026-05-03。** `scripts/manifest_to_config.py` 已复用第一次读取的 config，仅在文件不存在时读取 base config。

函数先后两次 `open` 同一文件，第一次只为提取 `existing_samples`。

**修复：** 合并为单次 `yaml.safe_load`。

---

### `scripts/sync_manifest.py`

#### [P2] 循环内 `fq_files` 重复赋值
**状态：✅ 已完成 2026-05-03。** `scripts/sync_manifest.py` 已删除注册循环内重复的 `fq_files = s["fq_files"]`。

第 374 和 378 行对同一变量赋同一值，第 378 行是遗留的复制粘贴残留。

**修复：** 删除第 378 行。

#### [P1] `/data` 不存在时 `Path("/data").iterdir()` 未捕获异常
**状态：✅ 已完成 2026-05-03。** `scripts/sync_manifest.py` 已在自动发现 `/data/from_Dxu_*` 前检查 `/data` 是否存在。

第 291–296 行在开发机器上可能抛出 `FileNotFoundError`。

**修复：** 添加 `if data_root.exists():` 守卫。

#### [P2] fastq 文件 R1 检测模式不完整
**状态：✅ 已完成 2026-05-03。** `scripts/sync_manifest.py` 已改用正则识别 R1/R2 FASTQ 命名，覆盖 `_L001_R1_001.fastq.gz` 等常见形式。

第 189–190 行只检测 `_1.fq.gz` 和 `_R1` 两种命名模式，其他常见模式（如 `_L001_R1_001.fastq.gz`）静默遗漏。

**修复：** 使用正则表达式 `re.search(r'[_.]R?1[_.](fq|fastq)\.gz', f.name, re.IGNORECASE)`。

---

### `scripts/benchmark_summarize.py`

#### [P4] 返回类型注解 `-> (bool, str)` 语法不正确
**状态：✅ 已完成 2026-05-03。** `scripts/benchmark_summarize.py` 已改为 `-> tuple[bool, str]`。

第 130 行 `-> (bool, str)` 不是有效的类型注解，类型检查工具会报警。

**修复：** 改为 `-> tuple[bool, str]`（Python 3.9+）。

#### [P2] `_TRACKED_FIELDS` 超长平铺列表，无分组
100+ 条目的平铺列表难以管理，模块废弃时对应字段难以识别和清理。

**修复：** 改为按分析模块分组的字典，或从 YAML 加载。

#### [P3] `_compute_deltas` 全量读取历史文件
**状态：✅ 已完成 2026-05-03。** `scripts/benchmark_summarize.py` 已改为从文件尾部倒读最后一个有效 JSONL 记录。

第 320–338 行逐行读取 `history.jsonl` 找最新条目，随时间推移文件增大。

**修复：** 从文件末尾倒读最后一个 JSON 行。

---

### `scripts/gen_full_config.py`

#### [P4] 无 `main()` 守卫，硬编码路径，缺失路径无退出码
**状态：✅ 已完成 2026-05-03。** `scripts/gen_full_config.py` 已将写配置逻辑封装到 `main()`；缺失矩阵路径时写 stderr 并返回非零退出码。

脚本导入即执行；`BASE = "/path/to/raw-matrices"` 与其他脚本路径约定不同；`missing` 列表只在内存中累积从不输出。

**修复：** 添加 `main()` 守卫；打印缺失路径到 stderr 并 `sys.exit(1)`；长期考虑用 `manifest_to_config.py` 替代。

---

## Shell 脚本

### `run_pipeline.sh`

#### [P2] 只有 `set -e`，缺少 `-u` 和 `pipefail`
**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` 和 `run_batch.sh` 已改为 `set -euo pipefail`，并给需要参数的 CLI flag 加了空值守卫。

未绑定变量静默展开为空字符串，管道中间命令的失败不被检测。

**修复：** 改为 `set -euo pipefail`。

#### [P1] `RUN_PILEUP_BEFORE_R` 无空值守卫（第 46 行）
**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` 已对读取 `pipeline_flags.run_pileup_before_r` 的 Python 命令增加失败检测。

若上游 Python 命令失败，变量为空字符串，pileup 块被静默跳过。

**修复：** 添加 `|| { echo "[FATAL] ..."; exit 2; }` 或双步赋值。

#### [P1] `FILTERED_CFG` 捕获混合了 stderr（第 89 行）
**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` 的过滤 config 生成已改为只把 stdout 写入路径文件，Python 失败直接 fatal。

`> /tmp/_pipeline_cfg_path.txt 2>&1` 将 stderr 合并入文件，Python 报错时变量会包含错误信息而非路径。

**修复：** 将 stderr 路由到 `/dev/stderr`，stdout 单独捕获。

#### [P1] `|| true` 静默吞掉 Python 错误（第 139–144 行）
**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` 已删除该处 `|| true`，样本列表读取失败会中止脚本。

`SAMPLE_IDS_FOR_CHECK=$(python3 ... 2>/dev/null || true)` 在 Python 失败时静默跳过所有前提检查。

**修复：** 删除 `|| true`，让脚本在 Python 失败时中止。

#### [P2] `export VAR=$(cmd)` 屏蔽退出码（第 53 行）
**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` 已将 `PIPELINE_RUN_ID=$(date ...)` 与 `export PIPELINE_RUN_ID` 拆分。

**修复：** 拆分为 `VAR=$(cmd); export VAR`。

#### [P1] `auto_run.sh` 中 `$?` 永远为 0（第 9 行）
**状态：⚠️ 本地已修，未纳入本提交 2026-05-03。** `auto_run.sh` 被 `.gitignore` 明确忽略，当前不是仓库跟踪文件；本地副本已保存 `run_pipeline.sh` 的退出码到 `RC`，但未强行加入 Git。

`echo "... with code $?"` 时，`$?` 已被 `>>` 重定向覆盖，永远输出 0。

**修复：** `bash run_pipeline.sh >> auto_run.log 2>&1; RC=$?; echo "... code $RC" >> auto_run.log`。

---

### `run_batch.sh`

#### [P1] `Rscript` 使用 `$PATH` 上的版本，conda 激活失败时可能用系统 R
**状态：✅ 已完成 2026-05-03。** `run_batch.sh` 已改为使用 `"$HOME/miniconda3/envs/sc_env/bin/Rscript"`。

第 262 行无绝对路径。

**修复：** 使用 `"$HOME/miniconda3/envs/sc_env/bin/Rscript"`。

#### [P2] `export -f run_r_pipeline_for_sample` 冗余
**状态：✅ 已完成 2026-05-03。** `run_batch.sh` 已删除函数 export，仅保留子进程需要的环境变量导出。

函数通过 `&` 在 fork 子进程中调用，fork 已自动继承函数，`export -f` 无效果但有误导性。

---

### `run_preprocess.sh`

#### [P0] 路径插值到 Python `-c` 字符串（安全漏洞）
**状态：✅ 已完成 2026-05-02。** `run_preprocess.sh` 已通过 `H5_PATH` 环境变量传递路径，Python 端从 `os.environ` 读取。

第 152 行 `"$PYTHON" -c "... h5py.File('${h5}','r') ..."` 将文件路径直接插入代码字符串。若路径含单引号或反斜杠，可能导致 Python 语法错误或意外代码执行。

**修复：** 通过环境变量传递：`H5_PATH="$h5" "$PYTHON" -c "import os,h5py; h5py.File(os.environ['H5_PATH'],'r').close()"`。

#### [P1] `find` 命令 `-o` 优先级问题（第 120 行）
**状态：✅ 已完成 2026-05-03。** `run_preprocess.sh` 已给 FASTQ R1/R2 `find` 表达式添加括号并显式 `-print`。

`find ... -name "A" -o -name "B"` 无括号时，只有 `-name "B"` 一侧的匹配被打印。

**修复：** 添加括号：`find ... \( -name "A" -o -name "B" \) -print`。

#### [P2] `$h5_mtime` 赋值后从未使用（第 288 行）
**状态：✅ 已完成 2026-05-03。** `run_preprocess.sh` 已删除未使用的 `h5_mtime` 赋值。

死代码。

**修复：** 删除该行或使用 mtime 做缓存失效检测。

#### [P4] `grep -Po` 使用 Perl 正则，macOS 不可用（第 292 行）
当前 Linux 环境无问题，若移植需注意。

---

### `scripts/ops/lib.sh`

#### [P2] `OPS_LOG_DIR` 硬编码绝对路径（第 6 行）
**状态：✅ 已完成 2026-05-03。** `scripts/ops/lib.sh` 已支持 `SCRNA_OPS_LOG_DIR` 覆盖，默认仍为 `/path/to/scRNA-results/.ops_logs`。

结果目录变更时静默写到错误位置。

**修复：** 使用 `OPS_LOG_DIR="${SCRNA_OPS_LOG_DIR:-/path/to/scRNA-results/.ops_logs}"`。

#### [P1] lock 文件内容无数字验证（第 30 行）
**状态：✅ 已完成 2026-05-03。** `scripts/ops/lib.sh` 已在 `kill -0` 前验证 lock 中 PID 为纯数字。

`$(<"$lock")` 读取的 PID 若为非数字（崩溃时的部分写入），`kill -0 "$old_pid"` 会向 stderr 输出错误。

**修复：** 添加 `[[ "$old_pid" =~ ^[0-9]+$ ]]` 校验。

---

### `scripts/post_starsolo_v3.sh`

#### [P0] 删除整个运行目录的检查点（第 128 行）
**状态：✅ 已完成 2026-05-02。** `scripts/post_starsolo_v3.sh` 已改为只清理当前 `sample_dir` 下的 `.pipeline_checkpoints/*.done` 和 `.checkpoints/*.done`。

`rm -f "${RESULTS_DIR}/.pipeline_checkpoints/*.done"` 删除**所有**样本的检查点，而非仅当前处理的 V3 样本。

**修复：** 改为 `rm -f "${RESULTS_DIR}/${sid}/.pipeline_checkpoints/*.done"`，使用每样本路径。

#### [P0] Heredoc 变量插值到 Python 代码（安全漏洞）
**状态：✅ 已完成 2026-05-02。** 三处 Python heredoc 已改为单引号 heredoc，并通过环境变量传入路径和样本 ID。

第 60–89、93–112、150–166 行使用未加引号的 heredoc 分隔符（`<< PYEOF`），Shell 变量（如 `${MANIFEST}`、`${CTC_V3_SID}`）被插值到 Python 代码字符串中，路径中含引号或 Python 元字符时语法错误或执行任意代码。

**修复：** 使用 `<<'PYEOF'` 禁用 shell 替换，通过 `os.environ` 传递路径。

#### [P2] `RM_V3_SIDS` 数组定义但从未使用（第 13–14 行）
**状态：✅ 已完成 2026-05-03。** `scripts/post_starsolo_v3.sh` 已删除未使用数组。

**修复：** 删除。

---

## YAML 配置文件

### `configs/run_config_full.yaml` 缺少多个 V14 新增块（P0）
**状态：✅ 已完成 2026-05-02。** `configs/run_config_full.yaml` 已新增 `extends: run_config.yaml`，从 V14 base 继承 `thresholds.lp_ctc`、`thresholds.cec_emt_check`、`thresholds.cnv_evidence`、V14a aMAD 参数、`identity_axes.Immature_Neu`、`identity_axes.SCLC_P` 等块；同时当时同步 `strategy_docs` 到 `rare_cell_strategy_v14c.md`；当前合同已升级为 `rare_cell_strategy_v15.md` + `pan_leuko_strategy_v5.md`，并修正 Numbat `init_k: 3` / `min_LLR: 2`。

| 缺失的块 | `run_config.yaml` 中的位置 | 影响 |
|----------|---------------------------|------|
| `thresholds.lp_ctc` | 第 185–188 行 | `clone_min_count`/`clone_min_purity` 缺少默认值 |
| `thresholds.cec_emt_check` | 第 196–198 行 | EMT 检查基因列表缺失 |
| `thresholds.cnv_evidence` | 第 206–222 行 | 整个 V14b CNV 证据模型（SCEVAN 参数、表达阈值、BAF 标志）缺失 |
| `thresholds.amad.im_neu_n_mads` | 第 153 行 | 未成熟中性粒细胞阈值缺失 |
| `thresholds.amad.sclc_p_n_mads` / `sclc_y_n_mads` | 第 154–155 行 | SCLC 轴阈值缺失 |
| `identity_axes.Immature_Neu` | 第 556 行 | 整个基因集缺失 |
| `identity_axes.SCLC_P` | 第 567 行 | 整个基因集缺失 |
| `thresholds.numbat.min_LLR` | 第 234 行 | `min_LLR: 2` 缺失；`init_k` 值不一致（3 vs 2） |

生产运行使用 `run_config_full.yaml` 时，缺失块会静默使用下游默认值或触发 KeyError 崩溃。

### 批量 config (`configs/batch/*.yaml`) 缺少 `output:` 块
**状态：✅ 已完成 2026-05-03。** `configs/batch/*.yaml` 已补齐标准 `output:` 子块。

所有批量单样本 config 缺少 `output:` 块，直接传给 `run_batch.sh` 时会触发 `KeyError`。

### 批量 config 使用相对路径 `out_dir: results`
**状态：✅ 已完成 2026-05-03。** `configs/batch/*.yaml` 中历史 `out_dir: results` 已改为 `/path/to/scRNA-results`。

从非 repo 根目录运行时，输出静默写到错误位置。应改为绝对路径。

### 批量 config 缺少 `pipeline_flags.run_pileup_before_r`
**状态：✅ 已完成 2026-05-03。** 缺失该 flag 的历史 batch config 已补齐 `pipeline_flags.run_pileup_before_r: true`；已有显式配置的文件保持原值。

多个批量 config 缺少该 flag，pileup 步骤被静默跳过。

### `strategy_docs` 版本引用不一致
**状态：✅ 已完成 2026-05-03。** `configs/run_config.yaml` 与 `configs/test_config.yaml` 当时已同步到 `docs/rare_cell_strategy_v14c.md`；当前已改为 `docs/rare_cell_strategy_v15.md` + `docs/pan_leuko_strategy_v5.md`，与 `run_config_full.yaml` 保持一致。

`run_config.yaml` 引用 `rare_cell_strategy_v14a.md`，`run_config_full.yaml` 和 `test_config.yaml` 仍引用 `rare_cell_strategy_v13.md`，造成版本审计警告。

### `strategy_audit` 块三处重复
同一 `change_id` 和内容的 `strategy_audit` 块在三个 config 文件中各复制一份，维护时需同步修改。

### `.bak` 备份文件未加入 `.gitignore`
**状态：✅ 已完成 2026-05-03。** `.gitignore` 已新增 `*.bak.*`。

`configs/batch/` 下两个带时间戳的 `.bak` 文件未被追踪，若意外作为 `SCRNA_CONFIG_PATH` 传入会产生混乱。

**修复：** 将 `*.bak.*` 添加到 `.gitignore`。

### 样本 ID 命名约定不统一
`samples[].id` 混用连字符（`CTC-20250109-1`）和下划线（`CTC_20250227_R_COP`）两种约定，影响检查点文件名、日志文件名和目录路径命名。

---

## 横向问题

### [P2] 多处重复实现 `adaptive_upper` 逻辑
`03_fetch_references.R`、`09_pan_leuko.R`、`08_clinical_report.R` 中各有一份 median + n_mads × MAD 的阈值计算，`python/config_utils.py` 和 `scripts/manifest_to_config.py` 中各有一份 `_infer_tumor_type` 实现。

**修复：** 提取到各自的共享工具模块（R: `init_pipeline.R`；Python: `python/config_utils.py`）。

### [P2] 致命错误处理策略不统一
**状态：✅ 已完成 2026-05-03（主要入口）。** `run_pipeline.sh` / `run_batch.sh` 已启用 `set -euo pipefail` 并避免 Python/R 解释器回退；各模块中明确列出的致命配置问题已在对应条目修复，剩余 per-sample 缺输入场景按 warning/skip 语义保留。

`01`、`03`、`04`、`07` 中的配置致命错误使用 `return()`，`05` 和 `08` 使用 `quit(status=1)`。流水线编排器依赖退出码，静默 `return()` 会使失败样本被标记为成功。

**建议：** 建立统一策略：config 致命错误 → `stop()` / `quit(status=1)`；每样本跳过 → `v10_log$warning` + `next`。

### [P2] `python3` 未使用绝对路径
**状态：✅ 已完成 2026-05-03。** `run_pipeline.sh` 与 `run_batch.sh` 已统一使用 `PYTHON=${PYTHON:-$HOME/miniconda3/envs/sc_env/bin/python}`，R 入口同步支持 `RSCRIPT` 覆盖。

`run_pipeline.sh`、`run_batch.sh` 等使用 `python3` 而非 conda 环境绝对路径，conda 激活失败时静默使用系统 Python，产生难以理解的 `ModuleNotFoundError`。

`run_preprocess.sh` 和 `run_qc_pileup.sh` 已正确使用 `PYTHON="$HOME/miniconda3/envs/sc_env/bin/python"`，其余脚本应统一。

### [P2] 检查点目录约定不一致
`run_pipeline.sh` 使用单一共享目录 `${OUT_DIR}/.pipeline_checkpoints/`；`run_samples.sh` 使用每样本目录 `${OUT_DIR}/${SID}/.checkpoints/`。两套机制互不识别，`post_starsolo_v3.sh` 的检查点清理只针对前者。

### [P4] 日志语言混用
部分模块（如 `01_qc_ambient.py` 第 82 行）中文日志，其他模块英文日志，同一函数内混用。建议统一为英文（或中文），便于日志聚合工具检索。

---

*本文档由静态代码审查生成，未运行代码。建议按 P0 → P1 → P2 顺序逐步修复。*
