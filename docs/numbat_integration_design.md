# Numbat 等位基因频率 CNV 集成设计 (Allele-Frequency CNV Integration)

> **版本**: V13 §2.3 增补设计稿；2026-05-25 复核为当前 Numbat/CNV 长版设计合同
> **日期**: 2026-04-24
> **状态**: 核心能力已实现并被 V15 吸收；本文保留为 CNV orthogonal verification 的长版设计/溯源合同
> **前置文档**: `docs/rare_cell_strategy_v15.md`（当前分类逻辑）、`docs/raw_data_inventory.md`（数据盘点）、`docs/benchmark_panel.md`（6 样本回归合同）
>
> 对 AI agent 而言，本文是 CNV orthogonal verification 的 **long-form design contract**；默认入口仍是 `.agents/skills/dld-scrna-analysis/SKILL.md`，涉及 InferCNV / GMM / Numbat / pileup / BAM 相关策略时再继续读取 `.agents/skills/dld-cnv-orthogonal-verification/SKILL.md` 与本文，而不是在普通 rare-cell 任务里无条件全量加载整篇长文。

---

## 当前实现状态（2026-05-25）

本文不是待办 backlog，也不应移动到 `docs/improvement/`。它记录 Numbat
进入管线的设计理由、约束和验证原则；当前紧凑操作口径见
`.agents/skills/dld-cnv-orthogonal-verification/SKILL.md`。

已实现并作为当前生产基线的一侧：

- `run_samples.sh` 在 `python_phase0` 之后运行 `pileup`，并支持
  `--max-pileup-parallel N`。
- `python/05_pileup_main.py` 调用 `python/01_pileup.py`，完成
  cellsnp-lite pileup、Eagle2 phasing、`pileup/phased/df_allele.tsv.gz` 缓存。
- `R/06_infercnv_scoring.R` 直接消费 `df_allele.tsv.gz`，运行 Numbat，
  读取/缓存 `clone_post_*.tsv`，写回 `Numbat_Clone`、`Numbat_p_cnv` 和
  BAF evidence fields。
- `R/report/shared_thresholds.R`、`R/08_clinical_report.R` 和 PDF Page 7b
  已读取最终迭代 `clone_post_*.tsv` / `segs_consensus_*.tsv` 并输出审计摘要。
- `configs/run_config.yaml::thresholds.numbat.lambdas_ref_path` 默认指向 pooled
  WBC reference；`use_internal_ref: true` 保留为文件缺失时的 graceful fallback。

历史计划中提到的文件名如 `python/06_pileup.py`、`R/06b_numbat_cnv.R` 和
`run_pipeline.sh align/numbat step` 没有按原名落地；对应能力已合并进
`python/01_pileup.py`、`python/05_pileup_main.py`、`R/06_infercnv_scoring.R`
和 `run_samples.sh`。因此下文 §3 以后属于历史实施计划 + 设计约束，不应
逐字当作当前文件地图。

## 0. 动机

当前 CTC/CHC 分类链的 CNV 判定完全依赖纯表达方法（InferCNV → SCEVAN）：

```
InferCNV (表达推断) → Z-score → GMM/95%保底 → SCEVAN (表达验真) → z_aneu → 分类门控
```

**根本局限**：基因表达波动 ≠ 拷贝数变异。纯健康样本中，InferCNV 可产生 Z=5-7 的噪音尾部，完全进入真实肿瘤区间。SCEVAN 拿到这些噪音后也会被误导。

**问题证据**（V13 SCEVAN 重跑后）：
- WBC-20250616-4（健康阴性）：10 个 FP CTC 全由 Override 规则的 InferCNV Z 噪音驱动
- WBC-20251203-1（健康阴性）：19 个 FP CTC，其中 15 个由 SCEVAN 自身在噪音中误判

`z_epi 4.5→6.0` 的下游补丁（commit `accfc99`）缓解了 Override 驱动的假阳，但无法解决 SCEVAN 自身在纯表达噪音中的误判。

**解决路径**：引入等位基因频率（B-allele frequency, BAF）信号。真实 CNV 导致杂合 SNP 的等位基因比例偏移，表达噪音不会。Numbat 同时利用 BAF + 表达 + 群体单倍型三重信号推断 CNV，特异度远高于纯表达方法。

**独立 benchmark 支持**（Schmid et al. 2025, Nature Communications, 21 个数据集）：Numbat 在二倍体/非整倍体分类上表现最优。无单一工具全面碾压，但 Numbat 是目前独立验证最充分的 allele-based scRNA CNV 工具。

---

## 1. 架构：双轨并行

核心思路：BAM 生成和 cellsnp-lite pileup 与现有 R pipeline **并行执行**，在 `infercnv_score`（R/06）之后汇合到 Numbat。

```
FASTQ ─→ STARsolo ─→ BAM + count_matrix
                      │
                      ├── count_matrix → CellBender → QC → bridge ──┐
                      │                                              │
                      │   bridge → lineage → ref → pre_cnv          │
                      │      → infercnv → infercnv_score ───────────┤
                      │                                              │
                      └── cellsnp-lite (全量 barcode, 缓存) ────────┤
                                                                     │
                                              ┌──────────────────────┘
                                              ▼
                                     [取 infercnv_score 嫌疑细胞]
                                     [子集 allele data + count matrix]
                                              ▼
                                      Numbat (50-200 cells)
                                              ▼
                                    aucell → report → pan_leuko
```

### 时间估算

| 阶段 | 当前耗时 | 加入 Numbat 后 | 说明 |
|---|---|---|---|
| Phase 0 (CellBender) | ~15 min | ~15 min | 不变 |
| **align (新增)** | — | ~30-40 min | **与 R pipeline 并行**；有 BAM 的样本跳过 |
| **pileup (新增)** | — | ~20-30 min | **与 R pipeline 并行**，结果缓存 |
| Phase 1-2 (R/01→R/06) | ~40 min | ~40 min | 不变 |
| **Numbat (新增)** | — | **~5-15 min** | 只跑嫌疑细胞（50-200 个） |
| Phase 3-4 (R/07→R/09) | ~10 min | ~10 min | R/08 加入 Numbat 证据 |
| **总墙钟** | **~65 min** | **~70 min** | **仅多 ~5 min**（并行收益） |

后续 re-run（`--from numbat`）：复用缓存的 pileup → **~20 min**。

---

## 2. Numbat 加速：只算嫌疑细胞

### 2.1 可行性确认

Numbat **原生支持**细胞子集化运算：

- `get_bulk(subset=barcode_vector)` 接受 barcode 向量，同时过滤 count matrix 和 allele dataframe
- `cellsnp-lite -b barcode_file` 支持只对指定细胞做 SNP pileup
- `run_numbat(min_cells=50)` 最低 50 个细胞（可降至 10-20，需验证）
- `lambdas_ref` 参照现为三级优先级（见 §2.2a）：内部构建 > 外部路径 > HCA 内置
- 质量不降：pseudobulk 只看等位基因总深度，不看细胞数

### 2.2 加速策略

| 优化层 | 机制 | 预期收益 |
|---|---|---|
| **cellsnp-lite 全量缓存** | 首次对全量 barcode 做 pileup，缓存结果；后续只子集 | pileup 只做一次，策略变更不重跑 |
| **Numbat 子集运算** | 只对 InferCNV/SCEVAN 标记的嫌疑细胞运行 HMM | 50-200 cells vs 3000-10000 → **10-50× 加速** |
| **内部参照优先** | `lambdas_ref` 优先从本次 run 的 `base_cand` 内部构建（见 §2.2a） | 批次一致，减少 FP；退化路径保留 ref_hca |

### 2.2a `lambdas_ref` 三级优先级（内部参照构建）

**背景**：Numbat 原设计使用外部 `ref_hca`（Human Cell Atlas pseudobulk）作为表达基线。由于 `ref_hca` 来自不同建库方案和批次，与本样本的 microwell/droplet 背景可能存在系统偏移，会在正常基因上产生虚假 logFC，进而增加 FP CNV 信号。

**解决方案**：从 `base_cand`（本次 run 中经二倍体 Z 分数过滤的 InferCNV 参照 WBC 细胞）用 `numbat::aggregate_counts()` 构建内部 `lambdas_ref`。

`aggregate_counts()` 产生的 `lambdas_ref`：
- 格式：genes × cell_types 矩阵（每列和 ≈ 1.0，与 `ref_hca` 完全一致）
- 细胞类型列：来自 `sobj$InferCNV_Reference`（`Ref_T_Cell` / `Ref_B_Cell` / `Ref_NK_Cell` / `Ref_Monocyte` / `Ref_Neutrophil`）
- Numbat 内部通过 `choose_ref_cor()` 为每个细胞匹配最相关的列，保留细胞类型特异性

**三级优先级**（`R/06_infercnv_scoring.R`，在 `base_cand` 确定后执行）：

```
1. lambdas_ref_path（YAML 显式路径，最高优先级）→ readRDS(path)
2. use_internal_ref=TRUE 且 base_cand ≥ min_ref_cells_for_lambda（默认 50）
   → aggregate_counts(ref_count_mat, ref_annot)，ref_annot$group = InferCNV_Reference
3. 兜底：numbat::ref_hca（外部 HCA 参照）
   — base_cand 不足时 WARN 日志，graceful degradation
```

**配置**（`configs/run_config.yaml::thresholds.numbat`）：
```yaml
use_internal_ref: true
min_ref_cells_for_lambda: 50
lambdas_ref_path: null
```

**统计说明**：`base_cand` 同时出现在 `count_mat` 和 `lambdas_ref` 中（与 InferCNV 的参照架构一致）。BAF 等位基因信号（`df_allele`）是主要判别力量，不受此影响；内部参照将 DLD-chip 激活效应吸收进基线，实际减少而非增加 FP。

### 2.3 嫌疑细胞选取标准

从 R/06 (`infercnv_scoring`) 输出的 Seurat metadata 中提取：

```r
suspicious <- (meta$SCEVAN_Status == "Verified_Tumor") |
              (meta$CNV_Z_Score > config$numbat$suspicious_z_threshold) |  # 建议 1.5
              (meta$SCEVAN_Override == TRUE)
```

若嫌疑细胞 < `min_cells`（默认 50）→ WARN 跳过 Numbat，`Numbat_Status = NA`，下游退化到纯 InferCNV/SCEVAN 逻辑。

---

## 3. 代码修改计划

### 3.1 新增文件

| 文件 | 职责 |
|---|---|
| `python/05_alignment.py` | FASTQ → STARsolo → BAM（有 BAM 跳过，路径从 config 读取） |
| `python/06_pileup.py` | BAM → cellsnp-lite → allele VCF（全量 barcode，缓存复用） |
| `R/06b_numbat_cnv.R` | **核心模块**：从 R/06 取嫌疑细胞 → 子集 allele data → `run_numbat()` → 写回 Numbat 列 |
| `docs/archive/strategy/rare_cell_strategy_v13.md` §2.3 | 在现有 V13 §2.2 后追加 Numbat 等位基因频率验真段落（Rule #20/21 合规） |

### 3.2 修改文件

| 文件 | 修改内容 |
|---|---|
| `R/08_clinical_report.R` | z_aneu 决策加入 Numbat 双重确认（方案 C，见 §4） |
| `run_pipeline.sh` | 新增 `align`、`pileup`、`numbat` 三个 step |
| `run_batch.sh` | 并行调度支持新步骤 |
| `configs/run_config.yaml` | 新增 `numbat:` 和 `alignment:` 配置块 |
| `configs/sample_manifest.csv` 或 sample entries | 新增 `fastq_r1` / `fastq_r2` / `bam_path` 字段 |

### 3.3 `python/05_alignment.py` — FASTQ → BAM

```
输入: sample.fastq_r1, sample.fastq_r2 (config), STAR index
输出: {sample_dir}/alignment/{sid}_Aligned.sortedByCoord.out.bam
缓存: BAM 存在 + FASTQ 未变 → 跳过
依赖: STAR genome index (/path/to/raw-matrices/GRCh38-2020-A/STAR_reference/, 已存在)
```

config 新增字段（每个 sample entry）:

```yaml
- id: WBC-20250616-1
  fastq_r1: /path/to/raw-matrices/dapu/WBC-20250616-1/WBC-20250616_R1_001.fastq.gz
  fastq_r2: /path/to/raw-matrices/dapu/WBC-20250616-1/WBC-20250616_R2_001.fastq.gz
  bam_path: null  # 如果已有 BAM 直接填路径跳过 align
```

已有 BAM 的 11 个样本直接填 `bam_path`，不需要重新比对。路径明细见 `docs/raw_data_inventory.md §5`。

### 3.4 `python/06_pileup.py` — BAM → allele counts

```
输入: BAM + CellBender 输出的 barcode list + SNP VCF
工具: cellsnp-lite -s BAM -b barcodes.txt -R snp_vcf -O outdir -p 8
输出: {sample_dir}/pileup/cellSNP.{base.vcf,cells.vcf,tag.{AD,DP,OTH}.mtx}
缓存: pileup 目录存在 + BAM 未变 → 跳过
```

对**全量 barcode** 做 pileup（不只是嫌疑细胞）。原因：
1. pileup 只做一次就缓存，后续 re-run 免费
2. 分类策略变更导致嫌疑细胞集变化时不需要重新 pileup
3. 未来可能对更多细胞运行 Numbat

### 3.5 `R/06b_numbat_cnv.R` — Numbat 子集运算（核心新模块）

```
输入:
  - sobj (R/06 已写入 CNV_Z_Score / SCEVAN_Status)
  - cellsnp-lite pileup 输出
  - lambdas_ref (Numbat 内置 HCA 参照 或 自建健康人参照)

逻辑:
  1. 从 sobj@meta.data 提取嫌疑细胞 (见 §2.3)
  2. 若嫌疑细胞 < min_cells → WARN 跳过
  3. 读取 cellsnp-lite 输出 (cellSNP.base.vcf + AD/DP mtx)
  4. 调用 Numbat pileup_and_phase.R 逻辑做 Eagle2 phasing
  5. 子集 count_mat 和 df_allele 到嫌疑细胞
  6. numbat::run_numbat(count_mat, lambdas_ref, df_allele,
                        min_cells, ncores, max_iter=2, plot=FALSE)
  7. 从 clone_post 提取 per-cell posterior:
     - Numbat_p_cnv: 后验概率 (cell is aneuploid)
     - Numbat_Status: "Aneuploid" / "Diploid" / NA
     - Numbat_Clone: 最优克隆分配 (clone_opt)
  8. 写回 sobj@meta.data + 保存 CSV

输出:
  - {sample_dir}/numbat/ (Numbat 完整输出: clone_post, segs_consensus, tree 等)
  - {sample_dir}/processed/{sid}_numbat_results.csv
  - sobj 更新 (Numbat_Status, Numbat_p_cnv, Numbat_Clone 列)
```

### 3.6 `R/08_clinical_report.R` — z_aneu 增强

**方案 C（推荐：分层双重确认）**：

```r
# 读取 Numbat 结果 (如果存在)
has_numbat <- !is.na(meta$Numbat_Status)
numbat_aneuploid <- has_numbat & (meta$Numbat_p_cnv > config$numbat$p_cnv_threshold)  # 建议 0.5

# 现有 z_aneu (来自 InferCNV + SCEVAN)
z_aneu_scevan <- meta$SCEVAN_Status == "Verified_Tumor"

# 分层增强:
#   有 Numbat 数据的细胞 → 要求 SCEVAN + Numbat 双重确认
#   无 Numbat 数据的细胞 → 退化到原有逻辑 (graceful degradation)
z_aneu <- ifelse(has_numbat,
                 z_aneu_scevan & numbat_aneuploid,   # 双重确认
                 z_aneu_scevan)                       # 退化

z_dip <- !z_aneu
```

**为何推荐方案 C**：
- 健康对照 CTC 假阳性被 Numbat 二倍体判定拦截（解决 Issue #2 根因）
- Spike-in 真 CTC 不受影响（真 CNV 有 BAF 偏移，Numbat 会确认）
- 不要求 Numbat 覆盖所有细胞 — 跑不了的退化到原逻辑
- 不改变现有 InferCNV/SCEVAN 逻辑，只在最终 z_aneu 上加一层 AND 门

**备选方案**（按需切换）：
- 方案 A（纯严格）：`z_aneu = z_aneu_scevan & numbat_aneuploid` — 所有细胞都要求双重确认，无 Numbat 的细胞全部判 diploid
- 方案 B（宽松 OR）：`z_aneu = z_aneu_scevan | numbat_aneuploid` — 提高灵敏度，可能升 FP

### 3.7 `run_pipeline.sh` — 新步骤

```bash
# Phase 0
run_step python_phase0   python python/00_main.py

# Phase 0.5 (新增, 可与 Phase 1-2 并行)
run_step align           python python/05_alignment.py
run_step pileup          python python/06_pileup.py

# Phase 1
run_step bridge          Rscript R/01_bridge.R
run_step lineage         Rscript R/02_lineage_scoring.R
run_step references      Rscript R/03_fetch_references.R

# Phase 2
run_step pre_cnv         Rscript R/04_pre_cnv_profiling.R
run_step infercnv        Rscript R/05_run_infercnv.R
run_step infercnv_score  Rscript R/06_infercnv_scoring.R

# Phase 2.5 (新增)
run_step numbat          Rscript R/06b_numbat_cnv.R

# Phase 3-4
run_step aucell          Rscript R/07_run_aucell.R
run_step report          Rscript R/08_clinical_report.R
run_step pan_leuko       Rscript R/09_pan_leuko.R
```

### 3.8 `configs/run_config.yaml` — 新增配置块

```yaml
numbat:
  enabled: true
  # 参考文件
  snp_vcf: /path/to/references/numbat/snp_vcf/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz
  phasing_panel_dir: /path/to/references/numbat/1000G_hg38  # 解压后的 chr*.genotypes.bcf
  eagle2_binary: /path/to/references/numbat/eagle2/Eagle_v2.4.1/eagle
  genetic_map: /path/to/references/numbat/eagle2/Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz
  lambdas_ref: hca  # "hca" = Numbat 内置 HCA 参照; 或自建路径
  # 运行参数
  min_cells: 50
  ncores: 8
  max_iter: 2
  gamma: 20
  p_cnv_threshold: 0.5  # 后验概率阈值, 用于 R/08 z_aneu 双重确认
  # 嫌疑细胞筛选
  suspicious_z_threshold: 1.5  # CNV_Z_Score > 此值的细胞进入 Numbat
  include_scevan_confirmed: true
  include_override: true

alignment:
  enabled: true
  star_index: /path/to/raw-matrices/GRCh38-2020-A/STAR_reference
  # 每个 sample 的 fastq_r1/fastq_r2/bam_path 在 samples: 条目中配置
```

---

## 4. 前置依赖状态

| 依赖 | 状态 | 备注 |
|---|---|---|
| Numbat R 包 v1.5.2 | ✅ 已安装验证 | `run_numbat`/`get_bulk`/`aggregate_counts` 可用 |
| cellsnp-lite v1.2.3 | ✅ 已安装验证 | htslib 1.23.1 |
| Eagle2 v2.4.1 | ✅ 已安装验证 | `/path/to/references/numbat/eagle2/Eagle_v2.4.1/eagle` |
| SNP VCF (hg38) | ✅ 已下载验证 | 7,416,302 个 SNP，92MB |
| GRCh38 FASTA | ✅ 已下载 | 882MB gzip |
| STAR genome index | ✅ 已存在 | `/path/to/raw-matrices/GRCh38-2020-A/STAR_reference/`（STAR 2.7.4a） |
| data.table zlib 压缩 | ✅ 已修复 | 创建 zlib.pc + 编译器 PATH + 源码重装 |
| Numbat 端到端测试 | ✅ 通过 | 内置数据 173 cells → 85 normal + 88 tumor, 10.2s |
| **1000G phasing panel** | 🔄 下载中 | 9.6GB, curl 后台运行 (~75KB/s), 预计 2026-04-25 凌晨完成 |
| STAR binary | ❌ sc_env 未安装 | 仅 38 个无 BAM 的样本需要，11 个有 BAM 的不需要 |

---

## 5. 验证计划：6 样本 benchmark panel 回归（Rule #23 合规）

### 5.1 前置条件：6 样本 BAM 补齐

Rule #23 要求 **必须在 `docs/benchmark_panel.md` 定义的 6 个特定样本上回归**。当前 BAM 覆盖情况：

| 角色 | Sample_ID | 有 BAM? | 行动 |
|---|---|---|---|
| P1 | CTC-20260101-1 | ✅ | 直接跑 |
| P2 | CTC_20260103_1_xingeyuan | ❌ | **需从 FASTQ 重新比对**（需安装 STAR） |
| S1 | WBC-20250725-1 | ❌ | **需从 FASTQ 重新比对** |
| S2 | WBC-20251014-1 | ✅ | 直接跑 |
| N1 | WBC-20250616-2 | ❌ | **需从 FASTQ 重新比对** |
| N2 | WBC-20251124-1 | ❌ | **需从 FASTQ 重新比对** |

**阻塞项**：需要在 `sc_env` 中安装 STAR 并对 4 个缺失 BAM 的 benchmark 样本做 FASTQ→BAM 比对。STAR index 已存在（`/path/to/raw-matrices/GRCh38-2020-A/STAR_reference/`）。

### 5.2 两阶段验证

**阶段一：PoC（2 个有 BAM 的 benchmark 样本）**

目的：验证 Numbat 能正确区分真假 CNV，确认方案 C 可行性。

| 样本 | 类型 | 验证目标 |
|---|---|---|
| S2 WBC-20251014-1 | A549 spike | Numbat 确认真 CTC 的 `p_cnv > 0.5` 比例 ≥ 80% |
| P1 CTC-20260101-1 | 肺癌胸水 | Numbat 确认真 CTC 的召回率不低于 SCEVAN-only |

PoC 通过标准：
- S2 的 ctc_total 不低于现有基线（z_epi=6.0 后 ≥ 50）
- P1 的 ctc_total 不低于现有基线（≥ 20）

PoC 失败行动：
- 确认率 < 50% → 检查 BAM 质量 / 参照匹配 / 参数调优
- Numbat 产生额外 FP → 调高 `p_cnv_threshold`

**阶段二：6 样本 benchmark 正式回归（PoC 通过后）**

目的：满足 Rule #23 全部要求，附 `summary.md` 到 commit。

| 样本 | 验证重点 | 关键预期 |
|---|---|---|
| P1 CTC-20260101-1 | CTC 召回不降 | ctc_total ≥ 20 (Numbat 确认多数真 CTC) |
| P2 CTC_20260103_1_xingeyuan | CEC 通道不受影响 | cec_total ≥ 5 (CEC 不走 z_aneu 门，零回归) |
| S1 WBC-20250725-1 | Spike-in CTC 回收 | ctc_total ≥ 10 (HeLa 真 CTC 被 Numbat 确认) |
| S2 WBC-20251014-1 | Spike-in CTC 回收 | ctc_total ≥ 50 (A549 真 CTC 被 Numbat 确认) |
| **N1 WBC-20250616-2** | **健康 CTC 假阳消除** | **ctc_total ≤ 2**（Numbat 否决噪音 CNV → 双重确认拦截 FP） |
| **N2 WBC-20251124-1** | **健康 CTC 假阳消除** | **ctc_total ≤ 2**（同上） |

**零回归验证**（所有 6 个样本）：
- CEC/TEC 通道（走 z_dip/z_aneu + endo_evidence，Numbat 不影响内皮门）：计数必须与 V13 基线完全一致
- CAF/CF 通道（走 z_dip 铁锁，Numbat 不影响二倍体门）：计数必须与 V13 基线完全一致
- CAML/PLA 通道（走 z_dip，Numbat 不影响）：计数必须与 V13 基线完全一致
- pan_leuko（不受 CNV 门控影响）：计数必须与 V13 基线完全一致

### 5.3 新增审计字段（加入 R/08 `classification_complete`）

以下字段需同时注册到 `R/08_clinical_report.R` 的 audit block、`scripts/benchmark_summarize.py::_TRACKED_FIELDS`、`docs/benchmark_panel.md §3.3`：

| 字段 | 语义 |
|---|---|
| `numbat_enabled` | 本样本是否有 Numbat 数据 (bool) |
| `numbat_cells_tested` | 送入 Numbat 的嫌疑细胞数 |
| `numbat_confirmed_aneuploid` | Numbat `p_cnv > threshold` 确认为非整倍体的细胞数 |
| `numbat_vetoed_diploid` | 原 SCEVAN z_aneu=TRUE 但被 Numbat 否决为 diploid 的细胞数 |
| `numbat_p_cnv_threshold` | 本次运行使用的 p_cnv 阈值 |

### 5.4 benchmark_expectations 更新计划（同 commit）

```yaml
# 在 benchmark_expectations 每个样本中新增:
CTC-20260101-1:
  expected:
    numbat_cells_tested: {min: 20}         # 嫌疑细胞应足够多
    numbat_confirmed_aneuploid: {min: 15}  # 大部分真 CTC 应被确认
  warn:
    numbat_vetoed_diploid: {max: 50}       # 否决不应过多

WBC-20250616-2:  # 健康阴性
  expected:
    numbat_vetoed_diploid: {min: 0}        # 健康人的 SCEVAN FP 应被 Numbat 否决
  warn:
    numbat_confirmed_aneuploid: {max: 2}   # 健康人 Numbat 不应确认大量 aneuploid

# 类似逻辑应用于其余 4 个样本...
# 具体数值在 PoC 后根据实际结果校准
```

**注意**：`benchmark_expectations` 的精确数值在 PoC 阶段确定后填入，与代码修改**同一 commit** 提交（Rule #23）。

---

## 6. 策略文档更新计划（Rule #21 合规）

**不新建 V14**。Numbat 只在 CNV 证据层追加双重确认，不改变任何分类门控逻辑。

历史实施时修改的是 `docs/archive/strategy/rare_cell_strategy_v13.md`；当前变更应修改 `docs/rare_cell_strategy_v15.md`：
- 在 §2.2（InferCNV → GMM → SCEVAN 级联）之后新增 **§2.3 Numbat 等位基因频率验真（可选）**
- 内容：Numbat 的角色定位（补充而非替代）、方案 C 的 z_aneu 双重确认逻辑、graceful degradation 规则
- §2 "基因组大型染色体拷贝数推断" 的最终状态从 `z_aneu / z_dip` 两态增加说明：当 Numbat 可用时 `z_aneu` 需要 SCEVAN + Numbat 双重确认

修改 `docs/benchmark_panel.md`：
- §1 范围：新增 `R/06b_numbat_cnv.R` 到触发文件清单
- §3.3 新增 §3.3.x Numbat 审计字段段落
- §3.3.7 添加新字段流程：确认 Numbat 字段已注册

**以上 docs 修改与 `R/06b_numbat_cnv.R` + `R/08` 代码修改必须在同一 commit。**

---

## 7. 审计合规矩阵

| SKILL Rule | 要求 | 本设计合规方式 |
|---|---|---|
| **Rule 1** | 无硬编码阈值 | `p_cnv_threshold`、`suspicious_z_threshold` 全在 `configs/run_config.yaml` |
| **Rule 2** | 保守标记、不丢真细胞 | 方案 C graceful degradation：无 Numbat 数据退化到 SCEVAN-only，不会增加 FN |
| **Rule 3** | 健康人估计 FP | benchmark N1/N2 两个健康阴性对照验证 FP 下降 |
| **Rule 4** | Spike-in 估计 FN | benchmark S1/S2 两个 spike-in 验证 CTC 回收率不降 |
| **Rule 7** | 亚克隆推断 | Numbat 输出 `Numbat_Clone` 列，提供 CNV-backed 亚克隆结构 |
| **Rule 15** | Config 驱动 | `numbat:` 配置块 + `alignment:` 配置块 |
| **Rule 17** | 输出在 Git 外 | pileup / Numbat 输出写入 `{out_dir}/{sid}/` |
| **Rule 18** | 缓存昂贵产物 | pileup 和 Numbat 结果缓存，`--from numbat` 可跳过上游 |
| **Rule 20** | 策略变更审计 | 本文档 + `classification_complete` 新增 5 个 Numbat 审计字段 |
| **Rule 21** | docs/code 同步 | V13 §2.3 增补 + `benchmark_panel.md` 更新 + 代码修改 = **同一 commit** |
| **Rule 23** | 6 样本 benchmark 回归 | 阶段二正式回归，附 `summary.md`，expectations 同 commit 更新 |
