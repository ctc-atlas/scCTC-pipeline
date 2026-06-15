# 新发现 P0/P1 问题报告

**日期：** 2026-05-03  
**范围：** 全代码库新扫描（两轮 review 均未覆盖的问题）  
**方法：** 静态代码读取，未运行代码

---

## 总结

| 级别 | 新发现 |
|------|--------|
| P0   | 0      |
| P1   | **2**  |

---

## P1-NEW-1：`python/05_pileup_main.py:60-65` — 主循环只有 `try/finally` 无 `except`，样本异常会中断整个 pileup run

**修复状态：已修复（2026-05-04）**

**实际修改：**
- `python/05_pileup_main.py` 的每样本 pileup 调用增加 `except Exception as exc`。
- 单样本异常现在会写入 pileup logger，并向 stderr 输出 `[pileup] ERROR: <sid>: <error>`。
- 失败样本会记录到 `failed_samples`，循环继续处理后续样本。
- 循环结束后若存在失败样本，会输出统一摘要 `[pileup] FATAL: N sample(s) failed: ...`，并返回非零退出码。

**验证：**
- 已运行 `${HOME}/miniconda3/envs/sc_env/bin/python -m py_compile python/05_pileup_main.py`，通过。

**结论：** 已修复。该改动只增强批处理异常隔离和失败摘要，不改变 pileup 算法或 CNV 证据策略。

**位置：** `python/05_pileup_main.py` 第 60–68 行

```python
result = None
try:
    result = pileup_mod.run_pileup(sid, sample, config, log, sample_dir)
finally:
    close_v10_logger(sid, "Pileup_PhaseC")
if result:
    print(f"[pileup] DONE: {sid} -> {result}")
else:
    print(f"[pileup] FAIL: {sid}", file=sys.stderr)
    failed += 1
```

**问题：**  
`python/00_main.py` 的同一 P1 问题（"主循环无每样本异常捕获"）已在第一轮 review 中修复：`00_main.py` 已改为 `try/except Exception as exc`，确保单样本失败不中断多样本循环。

但 `python/05_pileup_main.py` 使用的仍是 `try/finally`（无 `except`）。若 `pileup_mod.run_pileup(sid, ...)` 抛出任何未捕获的异常（如网络超时、BAM 文件丢失、Eagle2 崩溃等），异常会：
1. 经 `finally` 关闭 logger
2. 继续向上传播，退出 `for sample in samples` 循环
3. 终止整个多样本 pileup run，剩余样本全部跳过，无错误摘要

在批量多样本场景下（ops 脚本中多次出现 `python 05_pileup_main.py --sample-id`），一个样本的 BAM 缺失或 cellsnp-lite 崩溃会打断后续所有样本的 pileup，且不会输出哪些样本未完成的摘要。

**对比：** `python/00_main.py` 的已修复模式（第 133–146 行）：
```python
try:
    result = run_sample(sid, sample, config, sample_dir)
except Exception as exc:
    v10_log.error(f"[{sid}] Unhandled exception: {exc}")
    failed_samples.append(sid)
finally:
    close_v10_logger(sid, module_name)
```

**修复：** 在 `python/05_pileup_main.py` 的 `try` 块中加入 `except Exception as exc`，记录错误后 `continue`，并在循环结束后以 `failed > 0` 的退出码返回。

---

## P1-NEW-2：`R/08_clinical_report.R:259` — `CNV_Z_Score` 赋值使用不安全 `match()` 模式，barcode 不匹配时触发报告失败

**修复状态：已修复（2026-05-04）**

**实际修改：**
- `R/08_clinical_report.R` 中 `CNV_Z_Score` 合并改为与后续 CNV 字段一致的安全 `match()` 模式：
  - 先计算 `idx <- match(final_cnv_df$Barcode, rownames(meta))`
  - 再用 `valid_rows <- !is.na(idx)` 过滤匹配成功的 barcode
  - 只对 `idx[valid_rows]` 赋值，避免 `NA` 下标进入赋值表达式
- 同一组 `idx` / `valid_rows` 被复用于 `CNV_Verify_Status`、`CNV_Verify_Override`、`CNV_Verify_Override_Reason`、`CNV_Verify_Source`、`Numbat_Clone`、`Numbat_p_cnv` 等后续字段，避免重复计算和逻辑分叉。
- 若存在未匹配 barcode，会写入 warning：
  `[%s] %d CNV bundle barcode(s) not found in report metadata; unmatched rows were skipped.`

**验证与更正：**
- 已运行 `${HOME}/miniconda3/envs/sc_env/bin/Rscript -e 'invisible(parse(file="R/08_clinical_report.R")); cat("OK\n")'`，通过。
- 原报告中“R 会静默丢弃 `NA` 下标赋值”的描述不准确。实际验证显示，R 会报错：`NAs are not allowed in subscripted assignments`。因此真实风险不是静默偏差，而是 barcode 不匹配时 M08 报告阶段直接失败。

**结论：** 已修复。该改动只增强 CNV bundle 合并的健壮性和日志可见性，不改变 CNV 分类策略、阈值或下游门控含义。

**位置：** `R/08_clinical_report.R` 第 259 行

```r
meta$CNV_Z_Score <- NA
meta$CNV_Z_Score[match(final_cnv_df$Barcode, rownames(meta))] <- final_cnv_df$CNV_Z_Score
```

**问题（原始静态审查记录；2026-05-04 已更正风险表述）：**  
当 `match()` 返回的向量中包含 `NA`（表示 `final_cnv_df$Barcode` 中某个 barcode 不在 `rownames(meta)` 中），R 的行为是：  
向量 `c(NA, 5, 10)` 对应的赋值会触发错误 `NAs are not allowed in subscripted assignments`，从而中断 M08 报告阶段。原始报告中“静默丢失、不触发错误或警告”的说法经实测不成立。

第 259 行之后的所有其他字段（`CNV_Verify_Status`、`Numbat_Clone`、`Numbat_p_cnv` 等）均使用安全模式（第 272–277 行）：
```r
idx <- match(final_cnv_df$Barcode, rownames(meta))
valid_rows <- !is.na(idx)
meta$CNV_Verify_Status[idx[valid_rows]] <- final_cnv_df$CNV_Verify_Status[valid_rows]
```

仅 `CNV_Z_Score` 使用了不安全的旧模式。`CNV_Z_Score` 在流水线后续被大量使用：
- 第 366–375 行计算 `adaptive_z`（InferCNV Z-score 的自适应阈值）
- 第 1155–1157 行判断 CEC 是否在灰区
- 第 2371–2413 行绘制 CNV Z-score 分布图（Page 6b）

若 barcode 因任何原因不匹配（步骤 06 和步骤 08 之间的过滤差异、barcode 格式后缀差异等），旧代码会在 `CNV_Z_Score` 赋值处直接失败，后续报告不会完成。

**正常流水线中触发条件：** 若 step06 输出的 `_final_malignant_barcodes.csv` 中有任何 barcode 与 step08 加载的 Seurat 对象的 `colnames` 不一致（例如不同版本的 cellranger 格式 `-1` suffix 差异），即会触发。

**修复：** 与第 272–277 行保持一致：
```r
meta$CNV_Z_Score <- NA
idx_z <- match(final_cnv_df$Barcode, rownames(meta))
valid_z <- !is.na(idx_z)
meta$CNV_Z_Score[idx_z[valid_z]] <- final_cnv_df$CNV_Z_Score[valid_z]
if (any(!valid_z)) {
    v10_log$warning(sprintf("[%s] %d CNV barcodes not found in meta; CNV_Z_Score will be NA for those cells.",
                            sid, sum(!valid_z)))
}
```

---

## 已排查但排除的疑似问题

以下是此次扫描中 agent 报告但经核实为误报的条目：

| 疑似问题 | 排除原因 |
|---------|---------|
| `R/08_clinical_report.R:2031` — `max(which(...))` 返回 -Inf | 外层 `if (v_ctc_family > 0)` 有效守护：`v_ctc_family > 0` 意味着 CTC 相关 category 在 `counts_vec` 中有正值，而 `cats_abbr` 键名与 `which()` 的查询字符串完全一致，`df_global` 过滤后仍含该 category，`which()` 不会返回空 |
| `scripts/ops/run_recovery_r_0429.sh:40` — bash 变量未展开 | bash 双引号串中 `'$OUT_DIR/'` 里的 `$OUT_DIR` 被正确展开（单引号在双引号串中无转义效果）；`\$sid` 被刻意转义，正确传给内层 bash 展开。路径拼接逻辑正确 |
| `scripts/ops/check_rm260414_phase_c_rerun.sh:43` — Python 代码注入 | `$OUT` 展开为硬编码路径 `/path/to/scRNA-results`，不含引号或特殊字符；Python f-string 中的 `{sid}` 是 Python 变量，非 shell 注入 |
| `scripts/ops/wbc_legacy_full_rerun_impl.sh` — mv 无错误处理 | `set -euo pipefail` 已激活，任何 `mv` 失败都会立即终止脚本，无需额外 `||` 处理 |

---

## 新增 ops 脚本整体观察（P2 级，供参考）

以下均为 P2 级，不在本次 P0/P1 报告范围内：

- `scripts/ops/run_recovery_r_0429.sh`：`SIDS` 数组（第 11–17 行）与轮询 `for` 循环中的样本列表（第 35–39 行）重复硬编码，两处需同步维护
- `scripts/ops/wbc_legacy_full_rerun_impl.sh:192`：内嵌 Python 用 `sys.path.insert(0, "python")` 相对路径；因脚本第 5 行已 `cd "$REPO"`，实际安全，但在库中 `lib.sh` 的 `ops_launch` 场景下若工作目录变化则有隐患（P2）
- 多个 check 脚本中 `/path/to/scRNA-results` 路径硬编码，无 `OPS_RESULTS_DIR` 等覆盖机制（与主流程 P2-L4 一致）

---

*本文档由静态代码读取生成，未运行代码。*
