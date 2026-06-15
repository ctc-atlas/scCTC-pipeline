# Pipeline 三阶段拆分提案

> **状态**: 提案 (未实施)
> **创建**: 2026-04-25
> **修订**: 2026-04-25 — 修正 pileup barcode 来源：必须用 Phase 0 QC 后的 post-QC barcodes，
>   不能用平台 filtered matrix 的 barcodes（后者不含非线性挽救细胞、包含 QC 淘汰细胞）

---

## 问题

当前 pipeline 端到端耗时过长。重型计算步骤与下游策略逻辑耦合，策略迭代被上游瓶颈拖累：

| 步骤 | 典型耗时 | 瓶颈类型 | 依赖 |
|---|---|---|---|
| **BAM 生成** (STARsolo) | 30-120 min/样本 | CPU + disk IO | FASTQ |
| **CellBender** 脱污染 | 15-40 min/样本 | GPU | raw matrix |
| **Phase 0 QC** (动态阈值 + 非线性挽救 + doublet) | 2-5 min/样本 | CPU | CellBender h5 |
| **pileup** (cellsnp-lite) | 20-50 min/样本 | CPU + disk IO | BAM + **post-QC barcodes** |
| **phasing** (Eagle2) | 10-15 min/样本 | CPU | pileup |

修改 R/06-R/09 后，每次都要等这些步骤跑完才能看分类结果——这是策略迭代的主要瓶颈。

---

## 关键约束：pileup 必须用 post-QC barcodes

cellsnp-lite 的 `-b` 参数决定哪些细胞被计入 allele count。**必须**使用 Phase 0 QC
之后存活的细胞 barcodes（`bridge/barcodes.tsv.gz`），不能用平台 filtered matrix 的 barcodes：

| barcode 来源 | 问题 |
|---|---|
| raw matrix barcodes | 包含大量空滴，pileup 巨大且含噪 |
| filtered matrix barcodes (平台 cell calling) | 不含非线性挽救回来的凋亡态 CTC / 低转录粒细胞；包含被 pipeline QC 淘汰的细胞 |
| **bridge/barcodes.tsv.gz (post-QC)** | ✅ 精确匹配下游分析的细胞集合 |

这意味着 pileup **不能**与 CellBender/QC 并行——它依赖 QC 产出。依赖图如下：

```
                    ┌─────────────────────────────────────┐
    Phase A         │  产线 1 (CPU): FASTQ → BAM          │
    (并行，无依赖)  │  产线 2 (GPU): raw matrix → CB h5   │
                    └──────────┬──────────────┬───────────┘
                               │              │
                    ┌──────────▼──────────────▼───────────┐
    Phase B         │  B1: CB h5 → QC → rescue → doublet  │
    (QC + pileup)   │       → bridge (post-QC barcodes)   │
                    │  B2: BAM + bridge/barcodes.tsv.gz    │
                    │       → pileup → phasing             │
                    └──────────────────┬──────────────────┘
                                       │
                    ┌──────────────────▼──────────────────┐
    Phase C         │  R/01 bridge → R/02 lineage → ...   │
    (分析)          │  → R/06 Numbat → R/08 report → R/09 │
                    └─────────────────────────────────────┘
```

---

## 方案

### Phase A: `run_preprocess.sh` — 重型预处理（跑一次，后续复用）

两条独立产线并行，无依赖：

```
产线 1 (CPU):  FASTQ ──→ BAM (STARsolo) + BAM index (.bai)
产线 2 (GPU):  raw matrix ──→ CellBender h5
```

#### 现有组件复用

| 步骤 | 现有实现 | 复用方式 |
|---|---|---|
| BAM 生成 | `/path/to/starsolo_output/run_starsolo_batch.sh` | 直接调用，传入 `--max-parallel` / `--threads-per-job` |
| CellBender | `python/01_qc_ambient.py` 内 CellBender 段 | 拆出 `--cellbender-only` 入口，或独立函数调用 |

#### 输入驱动

统一从 `sample_data_map.tsv` 读取样本列表：
- `fastq_dir` 非空 → 触发 BAM 生成
- `matrix_raw` 非空 → 触发 CellBender

不再需要维护多份 manifest（`starsolo_batch/sample_manifest.tsv` vs `configs/sample_manifest.csv`）。

### Phase B: `run_qc_pileup.sh` — QC + pileup（依赖 Phase A）

两步串行，B2 依赖 B1 的 barcode 产出：

```
B1 (Python Phase 0):
    CellBender h5 ──→ 动态 QC ──→ 非线性挽救 ──→ doublet 打分 ──→ bridge 导出
    产物: bridge/barcodes.tsv.gz  (post-QC 细胞列表)
          bridge/matrix.mtx.gz    (counts)
          bridge/metadata.csv     (obs 元数据)

B2 (pileup + phasing, 可多样本并行):
    BAM + bridge/barcodes.tsv.gz ──→ cellsnp-lite ──→ Eagle2 phasing
    产物: pileup/cellSNP.base.vcf.gz
          pileup/phased/df_allele.tsv.gz
```

B1 和 B2 对同一样本是串行的（B2 需要 B1 的 barcodes），但**不同样本之间 B2 可并行**
（每个样本的 pileup 独立）。编排逻辑：

```bash
for sid in $SAMPLES; do
    # B1: QC (串行，因为 GPU CellBender 已在 Phase A 完成，这里只跑 CPU QC)
    run_phase0_qc "$sid"     # 产出 bridge/barcodes.tsv.gz

    # B2: pileup + phasing (可后台并行)
    run_pileup "$sid" &      # 用 bridge/barcodes.tsv.gz
done
wait
```

### Phase C: `run_pipeline.sh` — 分析流程（改策略后秒级启动）

入口增加 prerequisite check：

```bash
check_ready() {
    local sid="$1"
    local missing=""
    [ -f "$OUT_DIR/$sid/bridge/barcodes.tsv.gz" ] || missing+=" bridge"
    # pileup 是可选的 (Numbat fallback to expression-only)
    [ -f "$OUT_DIR/$sid/pileup/phased/df_allele.tsv.gz" ] || \
        echo "[WARN] $sid: no phased alleles, Numbat will use expression-only mode"
    [ -n "$missing" ] && { echo "[FATAL] $sid missing:$missing"; return 1; }
}
```

其余步骤不变（R/01-R/09），`--from` 断点续跑继续支持。

pileup/phasing 缺失时 R/06 自动 fallback 到 expression-only 模式（已实现，见
`R/06_infercnv_scoring.R:199`），因此 Phase C 对 pileup 是**软依赖**而非硬依赖。

### 一步到底（向后兼容）

```bash
bash run_preprocess.sh && bash run_qc_pileup.sh && bash run_pipeline.sh
```

行为等价于当前的完整流程。

---

## 产物与完整性标记

每个样本的产物放在已有目录结构中，完整性通过文件存在 + 大小判断：

| Phase | 产物 | 路径 | 完整性判据 |
|---|---|---|---|
| A | BAM | `starsolo_batch/output/{sid}/{sid}.Aligned.sortedByCoord.out.bam` | > 1GB + .bai 存在 |
| A | CellBender h5 | `{out_dir}/{sid}/cellbender/{sid}_out_filtered.h5` | > 1MB |
| B1 | bridge barcodes | `{out_dir}/{sid}/bridge/barcodes.tsv.gz` | 文件存在 + 行数 > 100 |
| B1 | bridge matrix | `{out_dir}/{sid}/bridge/matrix.mtx.gz` | > 100KB |
| B2 | pileup | `{out_dir}/{sid}/pileup/cellSNP.base.vcf.gz` | > 1KB |
| B2 | phased alleles | `{out_dir}/{sid}/pileup/phased/df_allele.tsv.gz` | 文件存在 |

支持 `--check` 模式：只验证产物完整性，不执行。

---

## 缓存失效

产物目录写入 `.params_hash` 文件，记录生成时的关键输入参数摘要：

| 步骤 | hash 包含 |
|---|---|
| BAM | STAR 版本 + genome index path + whitelist path |
| CellBender | FPR + epochs + model version |
| QC | CellBender h5 mtime + qc_thresholds 配置摘要 |
| pileup | SNP VCF path + cellsnp-lite 版本 + bridge/barcodes.tsv.gz mtime |
| phasing | Eagle2 版本 + genetic map path + pileup VCF mtime |

启动时对比 `.params_hash`，不一致则 WARN 并提示需要 `--force` 重跑。
QC hash 包含 CellBender h5 的 mtime：若 CellBender 重跑了，QC 和下游 pileup 自动失效。

---

## 实施步骤

1. **CellBender 拆分**：`python/01_qc_ambient.py` 中 CellBender 和后续 QC 已经是分步的（CellBender 写 h5 → QC 读 h5），加一个 `--cellbender-only` 早退即可。
2. **QC 独立入口**：加一个 `--qc-only`（跳过 CellBender，读已有 h5 → QC → bridge），供 Phase B1 调用。
3. **pileup barcode 来源修正**：`python/01_pileup.py` 的 `_find_barcodes()` 改为优先读 `bridge/barcodes.tsv.gz`（post-QC），fallback 时 WARN。
4. **phasing 模块化**：在 `python/01_pileup.py` 中加入 Eagle2 phasing 步骤（当前由手动脚本跑）。
5. **写 `run_preprocess.sh`**：编排 BAM + CellBender，并行两条产线。
6. **写 `run_qc_pileup.sh`**：编排 QC → pileup → phasing，per-sample 串行 B1→B2，跨样本并行 B2。
7. **`run_pipeline.sh` 入口检查**：加 `check_ready` 函数。
8. **统一 manifest**：合并 `starsolo_batch/sample_manifest.tsv` 信息到 `sample_data_map.tsv`。
9. **`.params_hash` 机制**：每步写入参数摘要，含上游产物 mtime 实现级联失效。

---

## 增量处理与全队列监控

### 背景

测序数据以硬盘形式每周返回，单次数据量大。需要：
1. 每周只处理新到的样本，不重跑已完成的
2. 所有样本（历史 + 新增）共享一个统一的 manifest
3. 定期生成全队列的细胞分选效果汇总，而不是只看当周的单样本报告

### 数据入库流程

每次收到新硬盘时执行：

```bash
bash scripts/ingest.sh /mnt/new_disk_2026wk18
```

`ingest.sh` 做三件事：
1. **扫描**: 递归查找新硬盘上的 FASTQ / matrix 目录，识别样本 ID 和平台类型
2. **注册**: 将新样本追加到 `sample_data_map.tsv`，标记 `status=new`
3. **索引**: 更新 `docs/raw_data_inventory.md` 和 `docs/matrix_inventory.md`

不做拷贝、不做计算——只注册元数据。原始数据留在硬盘原位或由用户手动迁移到长期存储。

### 增量处理

三阶段脚本天然支持增量——每个样本独立处理，产物按样本隔离：

```bash
# 只处理 status=new 的样本 (或指定批次)
bash run_preprocess.sh --batch 2026wk18        # Phase A: BAM + CellBender (仅新样本)
bash run_qc_pileup.sh  --batch 2026wk18        # Phase B: QC + pileup (仅新样本)
bash run_pipeline.sh   --batch 2026wk18        # Phase C: 分析 (仅新样本)
```

`--batch` 从 `sample_data_map.tsv` 筛选 `batch=2026wk18` 的样本。
处理完成后自动将 `status` 从 `new` 更新为 `complete`。

也支持手动指定样本列表：

```bash
bash run_preprocess.sh --samples CTC-20260501-1,CTC-20260502-1
```

已有产物的样本自动跳过（除非 `--force`）。

### 全队列汇总报告

独立于单样本分析的跨队列汇总脚本：

```bash
bash scripts/cohort_summary.sh
```

从所有 `status=complete` 样本的 `_strategy_audit/{sid}/strategy_change_audit.jsonl` 收集：

| 汇总维度 | 内容 |
|---|---|
| **细胞分选总览** | 每样本 total_cells / rare_cell_counts / per-type breakdown，按 batch/platform/disease 分组 |
| **QC 质量监控** | CellBender 脱污染率、MT%、rescue 细胞数、doublet 比例——趋势追踪 |
| **稀有细胞检出** | CTC/CAML/CHC/CEC/CAF 等各类型的跨样本检出率、每批次 yield |
| **阴性对照 FP 率** | 健康样本 / spike-in 的 false positive 趋势 |
| **Numbat CNV 覆盖** | 有 pileup 的样本比例、expression-only fallback 比例 |

产出物：
- `{out_dir}/cohort_reports/cohort_summary_{timestamp}.md` — 可读汇总
- `{out_dir}/cohort_reports/cohort_summary_{timestamp}.json` — 机器可读，供下游可视化

### sample_data_map.tsv 扩展字段

在现有字段基础上增加增量处理所需的列：

| 字段 | 说明 |
|---|---|
| `batch` | 入库批次标签（如 `2026wk18`），对应硬盘/返回时间 |
| `ingest_date` | 入库日期 (ISO 8601) |
| `status` | `new` → `preprocessing` → `qc_done` → `complete` → `failed` |
| `source_disk` | 原始硬盘标识 / 挂载路径（溯源用） |
| `notes` | 备注（如 "BAM CB tag 异常，需重跑 STARsolo"） |

现有字段（`sample_id`, `platform`, `matrix_raw`, `matrix_dir`, `bam_path`, `bam_type`, `disease`,
`patient_id`, `sample_class`, `spike_in` 等）保持不变。

---

## 实施步骤

1. **CellBender 拆分**：`python/01_qc_ambient.py` 中 CellBender 和后续 QC 已经是分步的（CellBender 写 h5 → QC 读 h5），加一个 `--cellbender-only` 早退即可。
2. **QC 独立入口**：加一个 `--qc-only`（跳过 CellBender，读已有 h5 → QC → bridge），供 Phase B1 调用。
3. **pileup barcode 来源修正**：`python/01_pileup.py` 的 `_find_barcodes()` 改为优先读 `bridge/barcodes.tsv.gz`（post-QC），fallback 时 WARN。
4. **phasing 模块化**：在 `python/01_pileup.py` 中加入 Eagle2 phasing 步骤（当前由手动脚本跑）。
5. **写 `run_preprocess.sh`**：编排 BAM + CellBender，并行两条产线。支持 `--batch` / `--samples` 筛选。
6. **写 `run_qc_pileup.sh`**：编排 QC → pileup → phasing，per-sample 串行 B1→B2，跨样本并行 B2。
7. **`run_pipeline.sh` 入口检查**：加 `check_ready` 函数。支持 `--batch` 筛选。
8. **统一 manifest**：合并 `starsolo_batch/sample_manifest.tsv` 信息到 `sample_data_map.tsv`，增加 batch/status/ingest_date 字段。
9. **`.params_hash` 机制**：每步写入参数摘要，含上游产物 mtime 实现级联失效。
10. **写 `scripts/ingest.sh`**：新硬盘扫描 → 样本注册 → inventory 更新。
11. **写 `scripts/cohort_summary.sh`**：全队列汇总报告生成。

---

## 优先级

高。当前 pileup 用错了 barcode 来源（filtered matrix 而非 post-QC），已产出的 pileup
结果需要在 Phase B 实现后全部用 post-QC barcodes 重跑。这不仅是架构优化，也是正确性修复。
增量处理是投产必备——没有它，每周的新数据只能手动处理，无法自动融入全队列监控。
