# 变量作用域审查报告

**日期：** 2026-05-04  
**范围：** R/ 全部源文件（01~09）、scripts/init_pipeline.R、scripts/logger_utils.R  
**方法：** 静态分析，专项检查 `<<-`、`.GlobalEnv` 直接操作、闭包捕获、循环变量泄漏  

---

## 总览

| 编号 | 文件 | 行号 | 类型 | 严重程度 |
|------|------|------|------|----------|
| S-1 | `R/08_clinical_report.R` | 2307 | `<<-` 懒加载缓存跨样本数据污染 | **P1 — 高** |
| S-2 | `R/08_clinical_report.R` | 3241 | `<<-` 在 error handler 中修改外层变量 | P2 — 中 |
| S-3 | `R/08_clinical_report.R` | 2224–2227 | 直接操作 `.GlobalEnv` 保存/恢复 RNG 状态 | P2 — 中 |

其余文件（01~07、09）未发现需要关注的作用域问题：循环变量、`lapply` / `sapply` 闭包均在安全范围内使用。

---

## S-1　`<<-` 懒加载缓存跨样本数据污染

### 修复状态

**已修复（2026-05-04，commit `dd83d1a`）**

实际修改：

- `R/08_clinical_report.R` 中 InferCNV 表达矩阵懒加载缓存从外层变量 + `<<-` 改为显式环境对象：
  ```r
  infercnv_cache <- new.env(parent = emptyenv())
  load_infercnv_expr <- function() {
      if (is.null(infercnv_cache$expr) && file.exists(icnv_path)) {
          infercnv_cache$expr <- readRDS(icnv_path)@expr.data
      }
      infercnv_cache$expr
  }
  ```
- 缓存仍限定在单次 `build_report_pdf()` / 单样本报告生成流程内，不会跨样本共享。
- 去除了该处 `<<-`，降低后续重构时被误提取为文件级状态的风险。

验证：

- 已运行 `${HOME}/miniconda3/envs/sc_env/bin/Rscript -e 'invisible(parse(file="R/08_clinical_report.R")); cat("OK\n")'`，通过。

结论：

- 已修复。该修复不改变 InferCNV 数据来源、绘图逻辑或分类策略，只澄清缓存作用域。
- 原文“将 `<<-` 改为 `<-`”的最简单修法不采用：在嵌套函数内直接 `<-` 会写入 `load_infercnv_expr()` 自己的局部环境，无法回填外层缓存；显式 `new.env()` 是本次采用的安全实现。

### 代码位置

`R/08_clinical_report.R` 第 2304–2310 行，位于 `generate_report()` 函数内部：

```r
infercnv_expr <- NULL
load_infercnv_expr <- function() {
    if (is.null(infercnv_expr) && file.exists(icnv_path)) {
        infercnv_expr <<- readRDS(icnv_path)@expr.data   # 第 2307 行
    }
    infercnv_expr
}
```

### 问题

`<<-` 将值写入**定义该函数时的外层作用域**，即 `generate_report()` 的函数体。  
在单次调用中这个懒加载模式是正确的——首次调用时读文件并缓存，后续调用直接返回缓存值。

但当外层主循环（第 3227 行）对多个样本循环调用 `generate_report(s$id)` 时，每次调用都会**重新创建**一个新的 `generate_report` 执行环境，`infercnv_expr` 也随之重新初始化为 `NULL`，所以跨样本并不会真正复用。

实际上这个 `<<-` 等价于在当前执行环境里做了一次普通赋值，行为正确，但**写法有误导性**：读者会误以为有跨调用的状态共享风险，或者担心缓存究竟属于哪一级作用域。此外，如果将来把 `load_infercnv_expr` 提取为文件级或全局函数，这段代码就会真正产生跨样本的数据污染。

### 影响

- **当前行为**：功能正确，无实际 bug。
- **潜在风险**：代码意图不清晰；重构时极易引入真正的跨样本污染。

### 修复方案

将 `<<-` 改为 `<-`，并把缓存变量的作用域显式限定在当前执行环境：

```r
# 修复后：用普通 <- 即可，不需要 <<-
infercnv_expr <- NULL
load_infercnv_expr <- function() {
    if (is.null(infercnv_expr) && file.exists(icnv_path)) {
        infercnv_expr <- readRDS(icnv_path)@expr.data
        infercnv_expr <<- infercnv_expr   # 如果确实需要写回父环境，保留此行并加注释
    }
    infercnv_expr
}
```

更简洁的做法是去掉懒加载包装，直接在需要时读取：

```r
infercnv_expr <- if (file.exists(icnv_path)) readRDS(icnv_path)@expr.data else NULL
```

如果懒加载是为了避免在后续条件不满足时浪费 I/O，可以改用显式的环境对象来缓存，意图更清晰：

```r
cache <- new.env(parent = emptyenv())
load_infercnv_expr <- function() {
    if (is.null(cache$expr) && file.exists(icnv_path)) {
        cache$expr <- readRDS(icnv_path)@expr.data
    }
    cache$expr
}
```

---

## S-2　error handler 中 `<<-` 修改外层 `failed_samples`

### 修复状态

**已处理（2026-05-04，commit `dd83d1a`）**

实际修改：

- 保留 `failed_samples <<- c(failed_samples, s$id)`，因为 `tryCatch(error = function(e) ...)` 的 handler 有独立函数环境，确实需要写回外层脚本作用域。
- 在该行前增加注释说明意图：
  ```r
  # The error handler has its own function environment; write back to the
  # outer script scope so the pipeline exits non-zero after all samples run.
  failed_samples <<- c(failed_samples, s$id)
  ```

验证：

- 已运行 `${HOME}/miniconda3/envs/sc_env/bin/Rscript -e 'invisible(parse(file="R/08_clinical_report.R")); cat("OK\n")'`，通过。

结论：

- 已处理。这里不是功能 bug；当前语义正确。本次修复目标是防止维护者误把必要的 `<<-` 改成局部 `<-`，导致失败样本汇总失效。

### 代码位置

`R/08_clinical_report.R` 第 3226–3244 行，位于脚本顶层（函数体外）：

```r
failed_samples <- character(0)                            # 第 3226 行：顶层变量
for (s in config$samples) {
  tryCatch(
    ...,
    error = function(e) {
      cat(sprintf("\n[M08] Failed: %s: %s\n", s$id, conditionMessage(e)))
      failed_samples <<- c(failed_samples, s$id)          # 第 3241 行
    }
  )
}
if (length(failed_samples) > 0) { stop(...) }
```

### 问题

`tryCatch` 的 `error` 参数是一个函数，其执行环境与外层脚本环境不同，因此在 error handler 内部对 `failed_samples` 的赋值**必须**使用 `<<-` 才能更新外层变量。从语义上看这是正确的。

问题在于：**`<<-` 在这个位置容易被误读为 bug**（有人可能以为应该用 `<-`，然后删掉 `<` 或改成 `<-` 导致逻辑失效），而且没有任何注释解释为什么用 `<<-`。

### 影响

- **当前行为**：逻辑完全正确，失败样本会被正确收集并在最后汇总报错。
- **风险**：代码维护时被误改，导致失败样本收集失效，pipeline 不报错地略过失败样本。

### 修复方案

加注释说明意图，或改用环境对象消除对 `<<-` 的依赖：

**方案 A（最简单）：加注释**

```r
error = function(e) {
    cat(sprintf("\n[M08] Failed: %s: %s\n", s$id, conditionMessage(e)))
    # <<- 是必须的：error handler 运行在独立环境中，
    # 需要写回外层脚本作用域的 failed_samples。
    failed_samples <<- c(failed_samples, s$id)
}
```

**方案 B（更健壮）：用环境对象**

```r
state <- new.env(parent = emptyenv())
state$failed <- character(0)

for (s in config$samples) {
  tryCatch(...,
    error = function(e) {
      cat(sprintf("\n[M08] Failed: %s: %s\n", s$id, conditionMessage(e)))
      state$failed <- c(state$failed, s$id)   # 环境对象用 $ 赋值，无需 <<-
    }
  )
}
if (length(state$failed) > 0) { stop(...) }
```

---

## S-3　直接操作 `.GlobalEnv` 保存/恢复 RNG 状态

### 修复状态

**已修复（2026-05-04，commit `dd83d1a`）**

实际修改：

- 未引入新的 `withr` 依赖，采用 base R 的 `local({ on.exit(...) })` 实现异常安全的 RNG 恢复。
- 为保持原始语义，RNG 恢复点仍限定在 CAML zero-jitter 生成之后，而不是延迟到整个 `build_report_pdf()` 返回时。
- 最终模式为：
  ```r
  zero_mask <- mat == 0
  mat[zero_mask] <- local({
      on.exit({
          if (is.null(prev_seed)) {
              if (exists(".Random.seed", envir = .GlobalEnv)) {
                  rm(".Random.seed", envir = .GlobalEnv)
              }
          } else {
              assign(".Random.seed", prev_seed, envir = .GlobalEnv)
          }
      }, add = TRUE)
      set.seed(caml_seed)
      runif(sum(zero_mask), 0, 0.001)
  })
  ```

验证：

- 已运行 `${HOME}/miniconda3/envs/sc_env/bin/Rscript -e 'invisible(parse(file="R/08_clinical_report.R")); cat("OK\n")'`，通过。

结论：

- 已修复。现在即使 jitter 生成过程中出错，也会通过 `on.exit()` 恢复调用前 RNG 状态。该改动只影响异常路径的可复现性保护，不改变正常路径下的随机种子、jitter 分布或报告逻辑。

### 代码位置

`R/08_clinical_report.R` 第 2223–2227 行，位于 `generate_report()` 函数内部：

```r
caml_seed <- sum(utf8ToInt(sid)) + length(caml_bcs)
prev_seed <- if (exists(".Random.seed", envir = .GlobalEnv))
               get(".Random.seed", envir = .GlobalEnv) else NULL
set.seed(caml_seed)
mat[mat == 0] <- runif(sum(mat == 0), 0, 0.001)
if (is.null(prev_seed))
    rm(".Random.seed", envir = .GlobalEnv)
else
    assign(".Random.seed", prev_seed, envir = .GlobalEnv)   # 第 2227 行
```

### 问题

这段代码的目的是：在函数内部临时使用一个确定性种子，用完后恢复调用者的 RNG 状态，避免影响后续的随机数生成。出发点是正确的（注释中也有说明）。

风险在于**没有错误保护**：如果 `set.seed()` 之后、`assign()` 之前的任何代码抛出异常，RNG 状态就不会被恢复，全局 RNG 会永久被 `caml_seed` 污染，影响该 session 中后续所有样本的随机数（例如参考细胞采样、降维初始化等）。

另外，直接读写 `.GlobalEnv` 的底层机制（`exists/get/rm/assign`）比较繁琐，容易出错。

### 影响

- **正常情况**：无 bug，RNG 状态被正确恢复。
- **异常情况**：如果 `runif()` 或 `mat[mat == 0] <- ...` 失败（例如内存不足），后续所有样本的随机数结果都会发生变化，导致结果不可复现且难以排查。

### 修复方案

使用 `withr` 包的 `with_seed()`，它通过 `on.exit` 确保即使出错也能恢复 RNG 状态：

```r
# 需要确保 withr 已在依赖中（Seurat 等通常已间接依赖）
withr::with_seed(caml_seed, {
    mat[mat == 0] <- runif(sum(mat == 0), 0, 0.001)
})
```

如果不引入 `withr`，至少用 `on.exit` 替代手动恢复，保证异常安全：

```r
prev_seed <- if (exists(".Random.seed", envir = .GlobalEnv))
               get(".Random.seed", envir = .GlobalEnv) else NULL
on.exit({
    if (is.null(prev_seed))
        suppressWarnings(rm(".Random.seed", envir = .GlobalEnv))
    else
        assign(".Random.seed", prev_seed, envir = .GlobalEnv)
}, add = TRUE)
set.seed(caml_seed)
mat[mat == 0] <- runif(sum(mat == 0), 0, 0.001)
```

---

## 无问题文件

以下文件经检查，无需关注的作用域问题：

| 文件 | 说明 |
|------|------|
| `R/01_bridge.R` | 无函数内全局赋值，闭包安全 |
| `R/02_lineage_scoring.R` | 同上 |
| `R/03_fetch_references.R` | 嵌套循环变量各自独立，无泄漏 |
| `R/04_pre_cnv_profiling.R` | 同上 |
| `R/05_run_infercnv.R` | 同上 |
| `R/06_infercnv_scoring.R` | `safe_extract()` 闭包捕获 `meta`，当前安全；若重构为独立函数需显式传参 |
| `R/07_run_aucell.R` | 同上 |
| `R/09_pan_leuko.R` | `lapply` 闭包捕获外层数据框，迭代中不变，安全 |
| `scripts/init_pipeline.R` | 无问题 |
| `scripts/logger_utils.R` | 无问题 |
