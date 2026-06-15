# 样本统一目录结构说明

**路径**: `/path/to/scRNA-samples/`  
**维护脚本**: `/path/to/scRNA-samples/build_symlinks.py`  
**样本清单**: `/path/to/scRNA-samples/sample_data_map.tsv`

---

## 1. 目录结构

每个样本在 `/path/to/scRNA-samples/<SID>/` 下建立统一的软链接树：

```
/path/to/scRNA-samples/<SID>/
├── fastq/
│   ├── <SID>_R1.fq.gz   → 原始 FASTQ（软链接）
│   └── <SID>_R2.fq.gz   → 原始 FASTQ（软链接）
├── matrix/
│   ├── filtered          → filtered matrix 目录（软链接）
│   └── raw               → raw matrix 目录（软链接，若存在）
├── bam/
│   ├── <SID>.bam         → BAM 文件（软链接）
│   └── <SID>.bam.bai     → BAM 索引（软链接，若存在）
└── pileup/               → /path/to/scRNA-results/<SID>/pileup/（软链接，若已生成）
```

所有条目均为软链接，不复制任何文件。

---

## 2. 数据来源

### 2.1 Matrix（计数矩阵）

从 `configs/run_config_full.yaml` 中每个样本的 `matrix_dir` 字段读取：

- `matrix/filtered` → `matrix_dir` 指向的路径
- `matrix/raw` → `matrix_dir` 的同级 `raw/` 目录（若存在）

### 2.2 BAM（比对文件）

按以下优先级查找，取第一个大小 > 0 的 BAM：

| 优先级 | 来源类型 | 路径模式 |
|--------|---------|---------|
| 1 | **STARsolo 批处理** | `/path/to/starsolo_output/output/<SID>/<SID>.Aligned.sortedByCoord.out.bam` |
| 2 | **Nextflow 原始输出** | 样本根目录 `work/` 子树内最大的 `.bam`，最多搜索 3 层 |
| 3 | **CeleScope 原始输出** | 样本根目录内（非 `work/`）最大的 `.bam` |

- WBC-20250618-1 的 STARsolo BAM 为 0 字节（FASTQ 损坏），已在脚本中跳过
- WBC-20250724-2 的 STARsolo BAM 也为 0 字节，已跳过；未找到备用 BAM

BAM 索引同时检查 `<name>.bam.bai` 和 `<name>.bai` 两种命名。

### 2.3 FASTQ

在样本根目录的顶层 2 层路径内搜索 `*.fq.gz` / `*.fastq.gz`，对每个文件在 `fastq/` 下创建软链接。不进入 Nextflow `work/` 目录（避免遍历数十万个文件）。

样本根目录：
- dapu（droplet）：`/path/to/raw-matrices/dapu/<SID>/`
- xingeyuan（microwell）：`/path/to/raw-matrices/xingeyuan/<SID>/`

### 2.4 Pileup（可选）

若 `/path/to/scRNA-results/<SID>/pileup/` 存在且非空，则创建 `pileup/` 软链接。

---

## 3. 样本清单 TSV

`/path/to/scRNA-samples/sample_data_map.tsv` 记录每个样本的完整数据来源路径：

| 列名 | 含义 |
|------|------|
| `SID` | 样本 ID |
| `platform` | `droplet`（dapu）或 `microwell`（xingeyuan） |
| `matrix_filtered` | filtered matrix 原始路径 |
| `matrix_raw` | raw matrix 原始路径（空 = 不存在） |
| `bam_source` | BAM 文件原始绝对路径 |
| `bam_type` | `starsolo` / `nextflow` / `celescope` / `none` |
| `fastq_dir` | 软链接目录路径 |
| `pileup_dir` | pileup 原始路径（空 = 不存在） |
| `notes` | 异常标记，如 `no_bam`、`no_fastq`、`bam_corrupted_fastq` |

---

## 4. 运行脚本

### 4.1 常规运行（首次或增量更新）

```bash
${HOME}/miniconda3/envs/sc_env/bin/python \
    /path/to/scRNA-samples/build_symlinks.py
```

脚本是**幂等的**：已正确存在的软链接不会重建；目标路径不存在的软链接会记录警告但不报错。

### 4.2 预演（不创建任何文件）

```bash
${HOME}/miniconda3/envs/sc_env/bin/python \
    /path/to/scRNA-samples/build_symlinks.py --dry-run
```

### 4.3 使用不同配置文件

```bash
${HOME}/miniconda3/envs/sc_env/bin/python \
    /path/to/scRNA-samples/build_symlinks.py \
    --config /path/to/other_config.yaml
```

日志追加写入 `/path/to/scRNA-samples/build_symlinks.log`。

---

## 5. 在新机器上重建

当原始数据路径保持一致（`/data/` 和 `/data2/` 挂载点相同）时，直接运行脚本即可：

```bash
# 1. 安装依赖（仅需 PyYAML）
conda activate sc_env

# 2. 重建所有软链接
python /path/to/scRNA-samples/build_symlinks.py \
    --config ./configs/run_config_full.yaml
```

### 5.1 原始路径不同时

若新机器的数据挂载点不同（例如原 `/path/to/raw-data/` 变为 `/mnt/nas/`），需要：

1. **更新 `run_config_full.yaml`** 中每个样本的 `matrix_dir`，或
2. **修改脚本常量**（位于脚本顶部 `Constants` 段）：

```python
DAPU_ROOTS     = [Path("/mnt/nas/gene/dapu")]
XINGEYUAN_ROOTS = [Path("/mnt/nas/gene/xingeyuan")]
STARSOLO_ROOT  = Path("/path/to/starsolo_output")
```

3. 同步更新 `sample_data_map.tsv` 以反映新路径（重新运行脚本会自动覆盖 TSV）。

### 5.2 跨机器迁移清单

| 检查项 | 命令 |
|--------|------|
| 确认原始 matrix 路径可访问 | `ls $(head -2 sample_data_map.tsv | tail -1 | cut -f3)` |
| 确认 STARsolo 输出路径可访问 | `ls /path/to/starsolo_output/output/ | head -5` |
| 执行预演确认无缺失目标 | `python build_symlinks.py --dry-run 2>&1 | grep -c "target_missing"` |
| 正式重建软链接 | `python build_symlinks.py` |
| 验证 filtered matrix 软链接全部有效 | 见下方验证命令 |

```bash
broken=0
for sid in $(ls /path/to/scRNA-samples/); do
    filt="/path/to/scRNA-samples/$sid/matrix/filtered"
    [ -L "$filt" ] && ! [ -e "$filt" ] && echo "BROKEN: $filt" && broken=$((broken+1))
done
echo "Broken symlinks: $broken"
```

---

## 6. 当前状态（2026-04-25）

| 统计项 | 数量 |
|--------|------|
| 总样本数 | 43 |
| BAM 已找到 | 42（STARsolo=31，Nextflow=8，CeleScope=3） |
| BAM 缺失 | 1（WBC-20250618-1，FASTQ 损坏） |
| 0 字节 BAM（跳过） | 2（WBC-20250618-1，WBC-20250724-2） |
| FASTQ 已找到 | 41 |
| FASTQ 缺失 | 2（WBC-20250725-1，WBC-20250725-2） |
| raw matrix 已链接 | 43 |
| pileup 已链接 | 11 |
