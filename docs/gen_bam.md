# FASTQ → BAM 比对指南（Dapu / Xingeyuan）

> **适用机器**: <analysis-server>（`/path/to/raw-matrices/` 挂载可用）
> **最后验证**: 2026-04-27；2026-05-25 文档整理时保留为当前 ops playbook
> **上游工具链**: Dapu = StarScope (Nextflow)；Xingeyuan = CeleScope (Singleron)
> **状态**: 当前 FASTQ→BAM / STARsolo 操作手册。不是 improvement backlog；
> 不归档到 `docs/archive/improvement/`。只有在 BAM/STARsolo 参数本身被替换时才移动或 sunset。

本文档记录如何在当前服务器上从 FASTQ 文件产出带有 CB/UB tag 的 BAM 文件，
供下游 cellsnp-lite pileup → Numbat phasing 使用。
参数全部从已有 BAM 的 `@PG` header 中反向提取，与原始流程完全一致。

> **不涉及的平台**: CTC-1106 和 CTC-1128 来自华大 DNBelab C4 平台，barcode scheme
> 与 Dapu/Xingeyuan 完全不同（需使用 DNBC4tools 或 DNBelab C4 专用 whitelist）。
> 这两个样本已有上游产出的 count matrix，本项目仅消费其 matrix，不需要从 FASTQ 重新比对。

---

## 1  工具与环境

| 工具 | 版本 | 路径 |
|---|---|---|
| STAR | 2.7.11b | `~/miniconda3/envs/sc_env/bin/STAR` |
| samtools | 1.23.1 | `~/miniconda3/envs/sc_env/bin/samtools` |

原始 BAM 由 STAR 2.7.11a 产出，2.7.11b 向后兼容，基因组索引可直接复用。

如需安装：

```bash
~/miniconda3/condabin/mamba install -n sc_env -y -c bioconda star
```

---

## 2  参考基因组索引

| 文件 | 路径 |
|---|---|
| STAR index 目录 | `/path/to/raw-matrices/GRCh38-2020-A/STAR_reference/` |
| GTF (已内嵌于索引) | `/path/to/raw-matrices/GRCh38-2020-A/genes.gtf` |

该索引由 CellRanger 参考包 GRCh38-2020-A 构建（STAR 2.7.4a, `sjdbOverhang=100`），
包含 `genome.fa` + `genes.gtf` 的 splice junction。
运行时 **不需要** 再传 `--sjdbGTFfile`（传了反而在 `--genomeLoad LoadAndKeep` 模式下会报错）。

---

## 3  Barcode Whitelist

两个平台均使用三段式组合 barcode（`CB_UMI_Complex`），whitelist 分三个文件。

### 3.1  Dapu（StarScope TB_v3）

达普现用 **TB_v3** 三段式 barcode，每段 9 bp，BC3 同样 96 条目（BC1×96 × BC2×96 × BC3×96 = 884,736 组合）。

| 文件 | 条目数 | 路径 |
|---|---|---|
| BC1 | 96 | `/path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC1.tsv` |
| BC2 | 96 | `/path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC2.tsv` |
| BC3 | 96 | `/path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC3.tsv` |

来源：从 Nextflow work 目录 `/path/to/raw-matrices/dapu/WBC-20251204-1/work/60/42c7cf5b…/` 拷贝。
原始位置 `/path/to/StarScope/whitelist/` 在本机不存在（属于 <origin-server>）。

也可从 GitHub 获取（文件名与 StarScope 官方仓库完全一致，经 2026-04-27 验证）：

```bash
for i in 1 2 3; do
  curl -sL "https://raw.githubusercontent.com/obenno/StarScope/main/whitelist/TB_v3_20240429.BC${i}.tsv" \
    -o "TB_v3_20240429.BC${i}.tsv"
done
```

**版本注意**：StarScope 仓库 `whitelist/` 目录还有一个 `V2_barcode_seq_210407_concat.txt.gz`，对应达普早期 **V1/V2 kit**（`CB_UMI_Simple` 模式，单段 29 bp barcode + 10 bp UMI）。目前所有在库的达普样本均为 V3 kit；若出现 V1/V2 kit 样本，需切换为 §5.4 所描述的参数。

### 3.2  Xingeyuan（CeleScope GEXSCOPE 两个 chemistry 版本）

新格元存在两个 chemistry 版本，**共用相同的 whitelist 文件**（CeleScope 官方 GitHub 已用 MD5 验证，GEXSCOPE-V2 与 GEXSCOPE-V3 的 bc1/bc2/bc3 完全一致）：

| 文件 | 条目数 | 路径 |
|---|---|---|
| bclist1 | 96 | `/path/to/references/starsolo_whitelists/xingeyuan/bclist1` |
| bclist2 | 96 | `/path/to/references/starsolo_whitelists/xingeyuan/bclist2` |
| bclist3 | 192 | `/path/to/references/starsolo_whitelists/xingeyuan/bclist3` |

两个版本使用不同的 **STARsolo 参数**（见 §4.2 和 §5.2/§5.3），但 whitelist 完全相同。

来源：从 PyPI 包 `celescope==2.11.4` 内 `celescope/data/chemistry/GEXSCOPE-V3/bc{1,2,3}.txt` 提取。

提取方法：

```bash
pip download celescope --no-deps -d /tmp/pkg
python3 -c "
import zipfile, os
zf = zipfile.ZipFile('/tmp/pkg/celescope-2.11.4-py3-none-any.whl')
for i, name in enumerate(['bc1.txt','bc2.txt','bc3.txt'], 1):
    data = zf.read(f'celescope/data/chemistry/GEXSCOPE-V3/{name}')
    with open(f'bclist{i}', 'wb') as f: f.write(data)
"
```

---

## 4  Read 结构

两个平台 FASTQ 均 150 bp paired-end。STARsolo `--readFilesIn` 始终传 **cDNA read 在前、barcode read 在后**。

### 4.1  Dapu

```
R1 (文件名含 _R1_ 或 _1.fq.gz):  barcode read
  ┌─ adapter pattern: NNNNNNNNNGTGANNNNNNNNNGACANNNNNNNNNNNNNNNNN
  │  BC1 [0:8]   linker  BC2 [13:21]  linker  BC3 [26:34]  UMI [35:42]
  │  9 bp               9 bp                  9 bp          8 bp
  └─ 位置用 anchor=2 (adapter start) 表达

R2 (文件名含 _R2_ 或 _2.fq.gz):  cDNA read
```

STARsolo 调用顺序：`--readFilesIn R2 R1`（cDNA 在前）。

### 4.2  Xingeyuan（两个 chemistry 版本）

**GEXSCOPE-V2**（旧款，2025 年以前多数样本）：
```
R1 barcode read，固定坐标，无起始 offset
  BC1 [0:8]   linker(16bp)   BC2 [25:33]   linker(16bp)   BC3 [50:58]   L1   UMI [60:71]
  9 bp                       9 bp                          9 bp               12 bp
  pattern: C9L16C9L16C9L1U12
  STARsolo 定位方式: anchor=0 (read start), 固定位置
```

**GEXSCOPE-V3**（新款，U4490 批次 / RM260316 等）：
```
R1 barcode read，开头有 0-3 bp 随机 offset（用于提高碱基多样性）
  [offset 0-3bp]   BC1 [9bp]   ACGATG(6bp)   BC2 [9bp]   CATAGT(6bp)   BC3 [9bp]   L1   UMI [12bp]
  pattern: C9L6C9L6C9L1U12，两个 linker 分别为 ACGATG 和 CATAGT
  STARsolo 定位方式: adapter 锚定（anchor=2 adapter start / anchor=3 adapter end）
```

两个版本 R2 均为 cDNA read，STARsolo 调用顺序均为 `--readFilesIn R2 R1`（cDNA 在前）。

---

## 5  完整 STARsolo 命令

### 5.1  Dapu 单样本

```bash
STAR=~/miniconda3/envs/sc_env/bin/STAR
SID="WBC-20250616-1"
CDNA="/path/to/R2.fq.gz"
BC="/path/to/R1.fq.gz"
OUTDIR="/path/to/starsolo_output/output/${SID}"
mkdir -p "$OUTDIR"

$STAR \
  --runThreadN 16 \
  --genomeDir /path/to/raw-matrices/GRCh38-2020-A/STAR_reference \
  --readFilesIn "$CDNA" "$BC" \
  --readFilesCommand zcat \
  --outFileNamePrefix "${OUTDIR}/${SID}." \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN gx gn sS sQ sM \
  --outSAMunmapped Within KeepPairs \
  --outBAMsortingBinsN 300 \
  --limitBAMsortRAM 0 \
  --outFilterScoreMin 30 \
  --clipAdapterType CellRanger4 \
  --soloType CB_UMI_Complex \
  --soloBarcodeReadLength 0 \
  --soloBarcodeMate 0 \
  --soloCBwhitelist \
    /path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC1.tsv \
    /path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC2.tsv \
    /path/to/references/starsolo_whitelists/dapu/TB_v3_20240429.BC3.tsv \
  --soloStrand Forward \
  --soloFeatures GeneFull \
  --soloUMIdedup 1MM_CR \
  --soloAdapterSequence NNNNNNNNNGTGANNNNNNNNNGACANNNNNNNNNNNNNNNNN \
  --soloAdapterMismatchesNmax 1 \
  --soloCBmatchWLtype 1MM \
  --soloCBposition 2_0_2_8 2_13_2_21 2_26_2_34 \
  --soloUMIposition 2_35_2_42 \
  --soloCellFilter EmptyDrops_CR \
  --soloUMIfiltering MultiGeneUMI_CR \
  --soloMultiMappers Unique \
  --soloCellReadStats Standard

~/miniconda3/envs/sc_env/bin/samtools index -@ 4 "${OUTDIR}/${SID}.Aligned.sortedByCoord.out.bam"
```

### 5.2  Xingeyuan 单样本（GEXSCOPE-V2，旧款）

适用于 2025 年及之前的多数新格元样本（`platform=microwell`）。

```bash
STAR=~/miniconda3/envs/sc_env/bin/STAR
SID="CTC-20250109-1"
CDNA="/path/to/R2.fastq.gz"
BC="/path/to/R1.fastq.gz"
OUTDIR="/path/to/starsolo_output/output/${SID}"
mkdir -p "$OUTDIR"

$STAR \
  --runThreadN 16 \
  --genomeDir /path/to/raw-matrices/GRCh38-2020-A/STAR_reference \
  --readFilesIn "$CDNA" "$BC" \
  --readFilesCommand zcat \
  --outFileNamePrefix "${OUTDIR}/${SID}." \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
  --outFilterMatchNmin 50 \
  --clip3pAdapterSeq AAAAAAAAAAAA \
  --soloType CB_UMI_Complex \
  --soloUMIlen 12 \
  --soloBarcodeReadLength 0 \
  --soloCBwhitelist \
    /path/to/references/starsolo_whitelists/xingeyuan/bclist1 \
    /path/to/references/starsolo_whitelists/xingeyuan/bclist2 \
    /path/to/references/starsolo_whitelists/xingeyuan/bclist3 \
  --soloCBmatchWLtype EditDist_2 \
  --soloCBposition 0_0_0_8 0_25_0_33 0_50_0_58 \
  --soloUMIposition 0_60_0_71 \
  --soloFeatures Gene GeneFull_Ex50pAS \
  --soloCellFilter EmptyDrops_CR 3000 0.99 10 45000 90000 500 0.01 20000 0.001 10000 \
  --soloCellReadStats Standard

~/miniconda3/envs/sc_env/bin/samtools index -@ 4 "${OUTDIR}/${SID}.Aligned.sortedByCoord.out.bam"
```

### 5.3  Xingeyuan 单样本（GEXSCOPE-V3，新款）

适用于 RM260316/0317/0318 系列及 CTC_20260103_1_xingeyuan（`platform=xingeyuan_v3`）。
参数来源：CeleScope 官方 [`starsolo.py`](https://github.com/singleron-RD/CeleScope/blob/master/celescope/tools/starsolo.py) `create_v3_pattern_args()`，经 2026-04-27 验证有效（valid barcode 率 84.5%）。

```bash
STAR=~/miniconda3/envs/sc_env/bin/STAR
SID="RM260316-2"
CDNA="/path/to/R2.fastq.gz"
BC="/path/to/R1.fastq.gz"
OUTDIR="/path/to/starsolo_output/output/${SID}"
mkdir -p "$OUTDIR"

$STAR \
  --runThreadN 16 \
  --genomeDir /path/to/raw-matrices/GRCh38-2020-A/STAR_reference \
  --readFilesIn "$CDNA" "$BC" \
  --readFilesCommand zcat \
  --outFileNamePrefix "${OUTDIR}/${SID}." \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
  --outFilterMatchNmin 50 \
  --clip3pAdapterSeq AAAAAAAAAAAA \
  --soloType CB_UMI_Complex \
  --soloUMIlen 12 \
  --soloBarcodeReadLength 0 \
  --soloCBwhitelist \
    /path/to/references/starsolo_whitelists/xingeyuan/bclist1 \
    /path/to/references/starsolo_whitelists/xingeyuan/bclist2 \
    /path/to/references/starsolo_whitelists/xingeyuan/bclist3 \
  --soloCBmatchWLtype EditDist_2 \
  --soloCBposition 2_0_2_8 2_15_2_23 3_1_3_9 \
  --soloUMIposition 3_10_3_21 \
  --soloAdapterSequence NNNNNNNNNACGATGNNNNNNNNNCATAGT \
  --soloAdapterMismatchesNmax 1 \
  --soloFeatures Gene GeneFull_Ex50pAS \
  --soloCellFilter EmptyDrops_CR 3000 0.99 10 45000 90000 500 0.01 20000 0.001 10000 \
  --soloCellReadStats Standard

~/miniconda3/envs/sc_env/bin/samtools index -@ 4 "${OUTDIR}/${SID}.Aligned.sortedByCoord.out.bam"
```

### 5.4  Dapu（V1/V2 kit，备用）

目前未出现此情况，仅作备案。若 valid barcode 率异常低，可尝试：

```bash
# V1/V2 kit: CB_UMI_Simple，单段 29 bp barcode + 10 bp UMI
$STAR \
  ...（公共参数同 §5.1）... \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 --soloCBlen 29 \
  --soloUMIstart 30 --soloUMIlen 10 \
  --soloCBwhitelist /path/to/V2_barcode_seq_210407_concat.txt \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts
```

V1/V2 whitelist 下载：`https://raw.githubusercontent.com/obenno/StarScope/main/whitelist/V2_barcode_seq_210407_concat.txt.gz`

---

## 6  关键参数差异对照

| 参数 | Dapu (TB_v3) | Xingeyuan V2 | Xingeyuan V3 |
|---|---|---|---|
| `platform` 标识 | `droplet` | `microwell` | `xingeyuan_v3` |
| `--soloType` | `CB_UMI_Complex` | `CB_UMI_Complex` | `CB_UMI_Complex` |
| `--soloCBposition` | `2_0_2_8 2_13_2_21 2_26_2_34` | `0_0_0_8 0_25_0_33 0_50_0_58` | `2_0_2_8 2_15_2_23 3_1_3_9` |
| `--soloUMIposition` | `2_35_2_42` (8 bp) | `0_60_0_71` (12 bp) | `3_10_3_21` (12 bp) |
| `--soloAdapterSequence` | `NNNNNNNNNGTGANNNNNNNNNGACA…` | 无 | `NNNNNNNNNACGATGNNNNNNNNNCATAGT` |
| `--soloAdapterMismatchesNmax` | `1` | 无 | `1` |
| `--soloCBmatchWLtype` | `1MM` | `EditDist_2` | `EditDist_2` |
| `--soloFeatures` | `GeneFull` | `Gene GeneFull_Ex50pAS` | `Gene GeneFull_Ex50pAS` |
| `--soloUMIfiltering` | `MultiGeneUMI_CR` | 未指定 | 未指定 |
| `--soloCellFilter` | `EmptyDrops_CR`（默认参数） | `EmptyDrops_CR 3000 0.99 …` | `EmptyDrops_CR 3000 0.99 …` |
| `--outFilterMatchNmin` | 无 | `50` | `50` |
| `--outFilterScoreMin` | `30` | 无 | 无 |
| `--clipAdapterType` | `CellRanger4` | 无 | 无 |
| `--clip3pAdapterSeq` | 无 | `AAAAAAAAAAAA` | `AAAAAAAAAAAA` |
| `--soloMultiMappers` | `Unique` | 未指定 | 未指定 |
| Barcode linker | GTGA / GACA（各 4 bp） | 固定间隔（16 bp） | ACGATG / CATAGT（各 6 bp） |
| UMI 长度 | 8 bp | 12 bp | 12 bp |

### 6.1  已知 Xingeyuan chemistry 版本分布

2026-04-27 扫描全部在库 Xingeyuan 样本前 5 万条 R1，结果如下：

| 样本 | barcode 主峰位置 | chemistry 判断 | 旧参数 valid_bc | V3 参数 valid_bc |
|---|---|---|---:|---:|
| CTC-20250109-1 | 0, 25, 50 | GEXSCOPE-V2 | 0.807 | — |
| CTC-20250210-1 | 0, 25, 50 | GEXSCOPE-V2 | 0.797 | — |
| CTC-20251220-1 | 0, 25, 50 | GEXSCOPE-V2 | 0.785 | — |
| WBC-20250623-1 | 0, 25, 50 | GEXSCOPE-V2 | 0.761 | — |
| CTC_20260103_1_xingeyuan | 0-3, 15-18, 30-33 | **GEXSCOPE-V3** | 0.003 | 待重跑 |
| RM260316-2 | 0-3, 15-18, 30-33 | **GEXSCOPE-V3** | 0.003 | ~0.845 (子集验证) |
| RM260317-2 | 0-3, 15-18, 30-33 | **GEXSCOPE-V3** | 0.003 | 重跑中 |
| RM260318-2 | 0-3, 15-18, 30-33 | **GEXSCOPE-V3** | 0.003 | 重跑中 |
| RM260318-4 | 0-3, 15-18, 30-33 | **GEXSCOPE-V3** | 0.003 | 重跑中 |

**规律**：`RM26` 和 `CTC_20260103` 等 2026 年初的新格元样本是 GEXSCOPE-V3；2025 年样本是 GEXSCOPE-V2。**新增样本时务必先检查 valid barcode 率**，若 < 5% 则很可能是 chemistry 版本识别错误。

### 6.2  新增样本时如何判断 chemistry 版本

**快速扫描方法**（用前 5 万条 R1）：

```python
import gzip, collections

def scan_bc_peaks(r1_gz, n=50000):
    """扫描 R1 前 n 条 read，统计三段 barcode 的主峰位置"""
    hits_v2 = 0   # 0,25,50 同时命中
    hits_v3 = 0   # 0-3,15-18,30-33 有任何组合命中
    with gzip.open(r1_gz, 'rt') as f:
        for i, line in enumerate(f):
            if i % 4 != 1: continue
            seq = line.strip()
            if len(seq) < 60: continue
            # V2: 固定位置
            if all(seq[p:p+9].count('N') == 0 for p in [0,25,50]):
                hits_v2 += 1
            # V3: 允许 0-3bp offset → 检测 barcode 后的 linker ACGATG
            for off in range(4):
                if seq[off+9:off+15] == 'ACGATG':
                    hits_v3 += 1
                    break
            if i // 4 >= n: break
    return hits_v2/n, hits_v3/n
```

| valid_bc in STARsolo | 诊断 |
|---|---|
| > 50% | 参数与 chemistry 版本匹配 |
| 10–50% | 参数可能次优，考虑切换 |
| < 5% | 参数与 chemistry 版本不匹配，必须切换 |

### 6.3  Dapu 参数与 StarScope 官方的对比验证

2026-04-27 对比 StarScope 官方仓库（[github.com/obenno/StarScope](https://github.com/obenno/StarScope)）：

**完全一致的参数（无需修改）：**
- `--soloCBposition 2_0_2_8 2_13_2_21 2_26_2_34` ✅
- `--soloUMIposition 2_35_2_42` ✅
- `--soloAdapterSequence NNNNNNNNNGTGANNNNNNNNNGACANNNNNNNNNNNNNNNNN` ✅
- `--soloCBmatchWLtype 1MM` ✅
- `--soloUMIdedup 1MM_CR`、`--soloUMIfiltering MultiGeneUMI_CR`、`--soloCellFilter EmptyDrops_CR` ✅
- `--soloFeatures GeneFull` ✅
- 白名单文件名 `TB_v3_20240429.BC1/2/3.tsv` 与官方仓库完全一致 ✅

**我们与 StarScope 的微小差异（均合理）：**
- `--soloAdapterMismatchesNmax 1`：我们额外加了，StarScope 未显式列出（STARsolo 默认 0）。更宽松，通常无害，保留。
- `--limitBAMsortRAM 50000000000`：我们显式限制 50 GB；StarScope 用 `limitBAMsortRAM = 0`（不限）。我们更保守，防止 OOM，合理。
- `--outFilterMatchNmin 50` vs `--outFilterScoreMin 30`：不同维度的比对质量过滤。功能近似，我们的参数来自原始配置文件。
- `--clip3pAdapterSeq AAAAAAAAAAAA` vs `--clipAdapterType CellRanger4`：polyA vs CellRanger4 adapter 裁切。两者都合理。

**结论**：当前达普 STARsolo 参数无需修改。

### 6.4  历史记录：RM260316-2 barcode layout 排查过程

2026-04-27 发现 RM260316 系列 valid barcode 率 ≈ 0.3%，排查过程：

1. 旧布局（`0,25,50 / UMI60-71`）将第二、三段 barcode 锚错，第三段落入 polyT 区
2. R1 扫描发现主峰在 `0,15,30`，早期抢救性试跑（位于 `output_fix/RM260316-2_pos01530/`）：

| 参数 | valid_bc | unique mapping | cells |
|---|---:|---:|---:|
| 旧布局 `0,25,50` | 0.003 | 0.003 | 497 |
| 固定 `0,15,30` (UMI 40-51) | 0.340 | 0.294 | 3087 |
| GEXSCOPE-V3 adapter 锚定 | **0.845** | **0.735** | **6661** |

3. 对比 CeleScope 官方源码确认为 GEXSCOPE-V3（`C9L6C9L6C9L1U12`，R1 开头 0-3 bp offset）
4. 在 `run_preprocess.sh` 添加 `xingeyuan_v3` 分支；5 个受影响样本 platform 改为 `xingeyuan_v3`

---

## 7  批量运行

批量脚本与样本清单（当前正式路径）：

| 文件 | 路径 |
|---|---|
| 批量脚本 | `run_preprocess.sh`（仓库根目录） |
| 样本 manifest | `/path/to/scRNA-samples/sample_data_map.tsv` |
| platform 字段含义 | `droplet`=Dapu，`microwell`=V2新格元，`xingeyuan_v3`=V3新格元 |
| BAM 输出目录 | `/path/to/starsolo_output/output/<SID>/` |
| 日志目录 | `/path/to/starsolo_output/preprocess_logs/bam_<SID>.log` |

### 7.1  样本清单格式

TSV 四列，无引号：

```
sample_id	platform	R1	R2
WBC-20250616-1	dapu	/path/to/raw-matrices/dapu/WBC-20250616-1/WBC-20250616_R1_001.fastq.gz	/path/to/raw-matrices/dapu/WBC-20250616-1/WBC-20250616_R2_001.fastq.gz
```

`R1` = barcode read，`R2` = cDNA read（脚本内部自动交换传给 `--readFilesIn`）。

### 7.2  启动

```bash
setsid bash /path/to/starsolo_output/run_starsolo_batch.sh \
  --max-parallel 4 --threads-per-job 16 \
  > /path/to/starsolo_output/batch_run.log 2>&1 < /dev/null &
echo $!
```

已完成的样本会自动跳过（检查 BAM + BAI 是否存在）。

### 7.3  监控

```bash
# STAR 进程数
ps aux | grep '[S]TAR' | wc -l

# 已完成的 BAM（>1 GB 表示非空）
find /path/to/starsolo_output/output/ -name "*.bam" -size +1G | wc -l

# 总输出大小
du -sh /path/to/starsolo_output/output/

# 单样本日志
tail -20 /path/to/starsolo_output/logs/WBC-20250616-1.log
```

---

## 8  产出

每个样本目录下：

```
<SID>/
├── <SID>.Aligned.sortedByCoord.out.bam      # 排序后的 BAM（含 CB/UB tag）
├── <SID>.Aligned.sortedByCoord.out.bam.bai   # BAM 索引
├── <SID>.Log.out                              # STAR 运行参数记录
├── <SID>.Log.progress.out                     # 进度日志
├── <SID>.Log.final.out                        # 最终统计（mapping rate 等）
├── <SID>.SJ.out.tab                           # Splice junction 表
└── <SID>.Solo.out/                            # STARsolo 细胞计数矩阵
    ├── Gene/                                  # (仅 xingeyuan)
    │   ├── filtered/                          # EmptyDrops_CR 过滤后矩阵
    │   └── raw/                               # 全 barcode 矩阵
    └── GeneFull/ 或 GeneFull_Ex50pAS/         # 全长基因计数
        ├── filtered/
        └── raw/
```

BAM 中关键 tag：

| Tag | 含义 |
|---|---|
| `CB` | 纠错后的 cell barcode（三段拼接） |
| `CR` | 原始 cell barcode |
| `UB` | 纠错后的 UMI |
| `UR` | 原始 UMI |
| `GX` / `GN` | 比对到的基因 ID / 名称 |

---

## 9  资源需求

| 指标 | 单样本 | 32 样本批量 (4 并行) |
|---|---|---|
| RAM | ~30 GB（基因组加载） | ~120 GB（4 实例各加载一份） |
| CPU | 16 线程 | 64 线程 |
| 磁盘 (临时) | ~100–200 GB（BAM 排序缓冲） | ~800 GB 峰值 |
| 磁盘 (最终 BAM) | ~25–50 GB | ~1–1.5 TB |
| 时间 | ~30–60 min | ~3–6 h |

如需减少临时磁盘占用，可降低 `--outBAMsortingBinsN`（默认 50，当前设为 300）。

---

## 9b  Chimeric junction（fusion detection 必需，单独步骤）

**重要**：STARsolo 命令**不含 `--chimOutType`**，因此 standard pipeline **不产生** chimeric.out.junction。STAR 2.7.11b 在 STARsolo + `--chimOutType WithinBAM` 或 `Junctions` 任何组合下都 segfault（2026-05-25 已验证），唯一可行的 workaround 是单独跑 plain STAR（无 `--soloType`）只比对 R2。

### 9b.1  何时需要

需要做 **fusion / 嵌合 junction 检测**（如 CD74-ROS1, EML4-ALK, KIF5B-RET 等 actionable NSCLC fusion）时，必须在 §3-§5 standard STARsolo 跑完之后，**再单独跑一遍** plain STAR chimeric。

### 9b.2  使用脚本

```bash
bash scripts/ops/run_chimeric_per_sample.sh <SID>
```

输出到 `/path/to/scRNA-results/_chimeric_audit/<SID>/<SID>.Chimeric.out.junction`（**写入 `/data` 非 `/data2`**，参考 [scripts/ops/tier_migrate.sh](../scripts/ops/tier_migrate.sh) 冷热分层规则）。

成本：~20 min/sample on 8 threads（vs 30-60 min for STARsolo），输出 2-12 GB junction 文件。脚本幂等，已完成则 skip。

### 9b.3  关键参数（与 STARsolo 主流程的差异）

| 参数 | STARsolo 主流程 | Plain STAR chimeric |
|------|----------------|---------------------|
| `--soloType` | `CB_UMI_Complex` | （不传 — segfault workaround）|
| `--readFilesIn` | R2 R1（cDNA + barcode）| 只 R2（cDNA）|
| `--outSAMtype` | `BAM SortedByCoordinate` | `None`（不写 BAM）|
| `--chimOutType` | （不传）| `Junctions` |
| `--chimSegmentMin` | — | 12 |
| `--chimJunctionOverhangMin` | — | 8 |
| `--chimMultimapNmax` | — | 5 |
| `--chimNonchimScoreDropMin` | — | 10 |

### 9b.4  局限与教训

- Plain STAR 输出**无 CB tag**（没跑 STARsolo）。若需 per-cell fusion 归属，必须将 Chimeric.out.junction 的 read names 与 §3-§5 产 BAM cross-ref 恢复 CB。
- Fusion caller 极易被 polyA / 重复区误对齐为 chimeric 误报，**必须**走 healthy-WBC blacklist + 低复杂度过滤（参见 [docs/lessons_learned.md §0.11](lessons_learned.md#011-候选--fusion-caller-任何候选必须先过-healthy-control-黑名单--低复杂度过滤)）。
- 健康对照可在**完全相同的 single-bp 断点** show 上千 reads（polyA artifact 表现 ≠ 真融合）。

### 9b.5  下游分析

参见 [R/13_clinical_genomics/](../R/13_clinical_genomics/)（Phase 2 fusion module 当前 deferred — 需 ≥3 cross-platform fusion+ 验证样本才可 ship；现已 confirmed N=1 即 CD74-ROS1 in CTC-20260101-1）。

---

## 10  FASTQ 命名规律

FASTQ 文件名在不同批次间**极不规则**，无法用 glob 自动发现。
完整的样本→FASTQ 路径映射见 `docs/raw_data_inventory.md` §2–§4。
批量运行所用的显式清单为 `/path/to/starsolo_output/sample_manifest.tsv`。

常见模式：

| 平台 | 时期 | R1 模式 | R2 模式 |
|---|---|---|---|
| dapu (早期 0616/0702) | 样本根目录 | `*_R1_001.fastq.gz` | `*_R2_001.fastq.gz` |
| dapu (0725+) | `日期_批次/RawData/` 或 nextflow `work/hash/` | `*_1.fq.gz` | `*_2.fq.gz` |
| xingeyuan (早期) | `日期/Rawdata/` | `*_R1.fastq.gz` 或 `*_R_1.fastq.gz` | `*_R2.fastq.gz` |
| xingeyuan (0227+) | 样本根目录 或 `00.mergeRawFq/` | `*_raw_1.fq.gz` | `*_raw_2.fq.gz` |
| xingeyuan V3 (RM260316+) | 样本根目录 | `<SID>_R1.fq.gz` 或 `*_1.fq.gz` | `<SID>_R2.fq.gz` 或 `*_2.fq.gz` |
