# Numbat 101 — 从零到 CNV 推断的完整部署与运行指南

> **版本**: 2026-04-25 初稿  
> **适用范围**: 本仓库 (`scRNA-ana`) 的 DLD-chip scRNA-seq 分析管线  
> **前置文档**: `docs/numbat_integration_design.md`（集成架构设计）
> **状态**: 当前 Numbat 环境部署、手工运行和排错手册。生产流水线优先使用
> `run_samples.sh` / `python/05_pileup_main.py` / `R/06_infercnv_scoring.R`；
> 本文中的手工命令用于环境验证、PoC 和 troubleshooting，不作为 improvement backlog 归档。

---

## 目录

1. [Numbat 是什么](#1-numbat-是什么)
2. [依赖总览](#2-依赖总览)
3. [本机运行指南（已有环境）](#3-本机运行指南已有环境)
4. [全新服务器部署指南（从零开始）](#4-全新服务器部署指南从零开始)
5. [数据准备](#5-数据准备)
6. [运行 Numbat](#6-运行-numbat)
7. [结果解读](#7-结果解读)
8. [常见问题与排错](#8-常见问题与排错)

---

## 1. Numbat 是什么

[Numbat](https://github.com/kharchenkolab/numbat)（**Nu**cleotide **m**utation and **b**-allele frequency–**a**ssisted **t**umor phylogeny）是一个 R 包，通过**三重信号**从 scRNA-seq 数据推断单细胞水平的拷贝数变异（CNV）：

1. **基因表达偏移** — 与 InferCNV/SCEVAN 类似
2. **B-allele frequency (BAF)** — 杂合 SNP 的等位基因频率偏移（真 CNV 会导致偏移，表达噪音不会）
3. **群体单倍型** — 利用 1000 Genomes 参考面板的连锁不平衡信息做 phasing

在本管线中 Numbat 用于**补充 InferCNV → SCEVAN 的纯表达 CNV 判定**，对嫌疑细胞提供等位基因频率级别的双重确认，降低健康样本的假阳性。

### 核心优势

- **特异度高**: BAF 信号不受基因表达波动干扰，纯健康样本中 InferCNV 的 Z=5-7 噪音尾部不会在 BAF 中产生对应偏移
- **亚克隆推断**: 内置 phylogenetic HMM + NJ tree 可以推断肿瘤亚克隆结构
- **LOH 检测**: 可以检测杂合性丢失（Loss of Heterozygosity），这是纯表达方法无法做到的

---

## 2. 依赖总览

### 软件依赖

| 组件 | 用途 | 版本要求 |
|---|---|---|
| **Numbat** R 包 | CNV 推断核心引擎 | ≥ 1.4.0（本机 1.5.2） |
| **cellsnp-lite** | 从 BAM 提取单细胞等位基因计数 | ≥ 1.2.0（本机 1.2.3） |
| **Eagle2** | 单倍型 phasing（将杂合 SNP 分配到两条染色体） | 2.4.1 |
| **R** + 常用包 | Seurat, Matrix, data.table, dplyr, vcfR, glue, stringr | R ≥ 4.2 |
| **STARsolo** (可选) | 从 FASTQ 生成 BAM（已有 BAM 可跳过） | ≥ 2.7.10 |

### 参考数据

| 数据 | 大小 | 来源 |
|---|---|---|
| **1000G phasing panel** (hg38) | ~9.3 GB (22 chr BCF + CSI) | [Harvard Dataverse](https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/NBAK89) → `1000G_hg38.zip` |
| **SNP VCF** (for `cellsnp-lite`) | ~84 MB | [SourceForge cellsnp](https://sourceforge.net/projects/cellsnp/files/SNPlist/) → `genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz`。上游文件由 liftOver 生成但 header 仍为 b37、未排序、无索引；本仓库使用 `scripts/fix_snp_vcf.sh` 修复后的 chr-prefixed 版本。 |
| **Eagle2 genetic map** | ~3 MB | Eagle2 发行包自带: `tables/genetic_map_hg38_withX.txt.gz` |
| **GRCh38 FASTA + faidx** (可选) | ~880 MB | Ensembl: `Homo_sapiens.GRCh38.dna.primary_assembly.fa` |
| **STAR genome index** (可选) | ~30 GB | 已有 BAM 可跳过 |

### 输入数据（per sample）

| 输入 | 来源 | 格式 |
|---|---|---|
| **BAM** | 原始比对或 STARsolo 产出 | 排序、含 CB/UB tag 的 BAM |
| **Cell barcodes** | CellBender/pipeline 过滤后的 barcode list | 一列文本文件 |
| **Count matrix** | Seurat 对象或 10x MTX 矩阵 | dgCMatrix (genes × cells) |

---

## 3. 本机运行指南（已有环境）

> 适用于本服务器（`sc_env` conda 环境已就绪，所有参考数据已下载）

### 3.1 已安装组件确认

```bash
# R + Numbat
~/miniconda3/envs/sc_env/bin/Rscript -e 'cat(as.character(packageVersion("numbat")), "\n")'
# 期望: 1.5.2

# cellsnp-lite
~/miniconda3/envs/sc_env/bin/cellsnp-lite --version
# 期望: 1.2.3

# Eagle2
/path/to/references/numbat/eagle2/Eagle_v2.4.1/eagle --help 2>&1 | head -1
# 期望: Eagle v2.4.1
```

### 3.2 参考数据路径

```
/path/to/references/numbat/
├── 1000G_hg38/1000G_hg38/           # chr1-22.genotypes.bcf + .csi
│   ├── chr1.genotypes.bcf            # 738M
│   ├── chr1.genotypes.bcf.csi
│   ├── ...
│   └── chr22.genotypes.bcf           # 132M
├── snp_vcf/
│   ├── genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz           # 89M (SourceForge 原始下载, b37 header, 未排序)
│   └── genome1K.phase3.SNP_AF5e2.chr1toX.hg38.chr_prefix.vcf.gz  # 84M (fix_snp_vcf.sh 修复版: GRCh38 header, chr 前缀, 已排序, 含 .tbi)
├── eagle2/Eagle_v2.4.1/
│   ├── eagle                         # 二进制
│   └── tables/
│       └── genetic_map_hg38_withX.txt.gz   # 3M
└── genome/
    ├── Homo_sapiens.GRCh38.dna.primary_assembly.fa      # 882M
    └── Homo_sapiens.GRCh38.dna.primary_assembly.fa.fai
```

### 3.3 快速运行单样本

假设已有 cellsnp-lite pileup 输出和 Seurat 对象：

```bash
# 以 WBC-20251204-2 (MDA-231 spike-in) 为例
~/miniconda3/envs/sc_env/bin/Rscript \
  /path/to/scRNA-results/WBC-20251204-2/numbat/run_numbat_poc.R
```

如果没有 pileup，先跑 cellsnp-lite（参见 [§5.1](#51-step-1-cellsnp-lite-pileup)）。

---

## 4. 全新服务器部署指南（从零开始）

### 4.1 安装 Conda 环境

```bash
# 1. 安装 Miniconda（如果没有）
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
source ~/.bashrc

# 2. 创建分析环境
conda create -n sc_env -c conda-forge -c bioconda \
  r-base=4.5 \
  r-seurat \
  r-matrix \
  r-data.table \
  r-dplyr \
  r-glue \
  r-stringr \
  r-optparse \
  r-vcfr \
  r-igraph \
  r-ape \
  cellsnp-lite \
  samtools \
  -y

conda activate sc_env
```

### 4.2 安装 Numbat R 包

```bash
conda activate sc_env

# 方法 A: 从 GitHub 安装（推荐，获取最新版）
Rscript -e 'install.packages("remotes"); remotes::install_github("kharchenkolab/numbat")'

# 方法 B: 如果 GitHub 网络不通，从 CRAN
Rscript -e 'install.packages("numbat")'
```

**验证安装**:

```bash
Rscript -e '
library(numbat)
cat("numbat version:", as.character(packageVersion("numbat")), "\n")
# 跑内置数据快速验证
data(count_mat_example, df_allele_example, package = "numbat")
cat("Built-in test data OK:", nrow(count_mat_example), "genes x",
    ncol(count_mat_example), "cells\n")
'
```

### 4.3 安装 Eagle2

Eagle2 是预编译的静态二进制，无需编译：

```bash
mkdir -p ~/references/numbat/eagle2
cd ~/references/numbat/eagle2

# 下载 Eagle2 v2.4.1
wget https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/Eagle_v2.4.1.tar.gz
tar -xzf Eagle_v2.4.1.tar.gz

# 验证
./Eagle_v2.4.1/eagle --help 2>&1 | head -3
# 应看到: Eagle v2.4.1

# genetic map 已包含在发行包内:
ls Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz
```

### 4.4 下载参考数据

#### 4.4.1 1000 Genomes phasing panel (hg38)

```bash
mkdir -p ~/references/numbat/1000G_hg38
cd ~/references/numbat/1000G_hg38

# 下载（~9 GB，Harvard Dataverse CDN 限速严重，建议用 aria2c 多线程）
conda install -c conda-forge aria2 -y  # 安装 aria2c（如果没有）

aria2c -x 16 -s 16 --max-tries=10 --retry-wait=30 \
  "https://dataverse.harvard.edu/api/access/datafile/6985399" \
  -o 1000G_hg38.zip

# 解压
python3 -c "
import zipfile
z = zipfile.ZipFile('1000G_hg38.zip')
z.extractall('.')
print('Done')
"

# 验证 22 条染色体 BCF
for i in $(seq 1 22); do
  f="1000G_hg38/chr${i}.genotypes.bcf"
  if [ -s "$f" ]; then
    echo "chr${i} OK ($(du -h "$f" | cut -f1))"
  else
    echo "chr${i} MISSING!"
  fi
done

# 清理 zip（释放 9GB）
rm 1000G_hg38.zip
```

> **注意**: Harvard Dataverse CDN 可能有 Incapsula 防护，直接 wget/curl 可能受限。
> 如果下载失败，可以：
> 1. 在浏览器中手动下载 zip 后 scp 上传
> 2. 用 cookie 绕过（`--header="Cookie: ..."` 从浏览器开发者工具获取）
> 3. 从同事的服务器 rsync 已有副本

#### 4.4.2 SNP VCF

```bash
mkdir -p ~/references/numbat/snp_vcf
cd ~/references/numbat/snp_vcf

# 从 Numbat GitHub 仓库的数据链接下载
wget https://sourceforge.net/projects/cellsnp/files/SNPlist/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz
```

#### 4.4.3 GRCh38 FASTA（可选，cellsnp-lite 可能需要）

```bash
mkdir -p ~/references/numbat/genome
cd ~/references/numbat/genome

wget https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz

# 建索引
samtools faidx Homo_sapiens.GRCh38.dna.primary_assembly.fa
```

### 4.5 安装 STARsolo（仅从 FASTQ 开始时需要）

```bash
conda activate sc_env
mamba install -c bioconda star=2.7.11b -y

# 验证
STAR --version
# 期望: 2.7.11b

# STAR genome index 需要另外生成或复制已有的（~30GB）
# 如果有现成的 10x-compatible STAR index, 直接指向即可
```

### 4.6 部署验证清单

```bash
conda activate sc_env

echo "=== Environment Check ==="

# R + Numbat
Rscript -e 'cat("numbat:", as.character(packageVersion("numbat")), "\n")'

# cellsnp-lite
cellsnp-lite --version 2>&1 | head -1

# Eagle2
~/references/numbat/eagle2/Eagle_v2.4.1/eagle --help 2>&1 | head -1

# 1000G panel
echo "1000G BCFs: $(ls ~/references/numbat/1000G_hg38/1000G_hg38/chr*.genotypes.bcf 2>/dev/null | wc -l) / 22"

# SNP VCF
ls -lh ~/references/numbat/snp_vcf/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz

# FASTA (optional)
ls -lh ~/references/numbat/genome/Homo_sapiens.GRCh38.dna.primary_assembly.fa 2>/dev/null || echo "FASTA: not present (optional)"

echo "=== All checks done ==="
```

---

## 5. 数据准备

Numbat 的输入链：`BAM → cellsnp-lite pileup → Eagle2 phasing → df_allele → run_numbat`

### 5.1 Step 1: cellsnp-lite pileup

从 BAM 中提取每个细胞在常见 SNP 位点的等位基因计数。

```bash
conda activate sc_env

SID="WBC-20251204-2"
BAM="/path/to/${SID}.bam"
BARCODES="/path/to/barcodes.tsv"  # CellBender 或 pipeline 过滤后的有效 barcode 列表
SNP_VCF="/path/to/references/numbat/snp_vcf/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz"
OUT_DIR="/path/to/output/${SID}/pileup"

mkdir -p "$OUT_DIR"

cellsnp-lite \
  -s "$BAM" \
  -b "$BARCODES" \
  -O "$OUT_DIR" \
  -R "$SNP_VCF" \
  -p 8 \
  --minMAF 0 \
  --minCOUNT 2 \
  --UMItag Auto \
  --cellTAG CB
```

**产出文件**:

```
pileup/
├── cellSNP.base.vcf       # 聚合 VCF（所有细胞合并的 SNP 信息）
├── cellSNP.samples.tsv    # cell barcode 列表
├── cellSNP.tag.AD.mtx     # 替代等位基因计数矩阵 (SNPs × cells)
├── cellSNP.tag.DP.mtx     # 总深度矩阵 (SNPs × cells)
└── cellSNP.tag.OTH.mtx    # 其他等位基因计数矩阵
```

**说明**:
- 对**全量 barcode** 做 pileup（不只是嫌疑细胞）。pileup 只做一次就缓存，后续分类策略变更不需要重跑
- `--minMAF 0 --minCOUNT 2` 是 Numbat 推荐设置，最大限度保留 SNP 信息
- 运行时间 ~20-30 min（取决于 BAM 大小和磁盘 IO）

### 5.2 Step 2: Eagle2 phasing

将 pileup 中的杂合 SNP 分配到两条单倍型（haplotype），使得同一条染色体上的 SNP 可以联合分析。

这一步在 Numbat 的 PoC 脚本中自动完成（见 [§6](#6-运行-numbat) 的 Step 1-2），但也可以手动运行：

```bash
# 需要先用 numbat:::genotype() 从 pileup VCF 生成 per-chr VCF
# 然后对每条染色体运行 Eagle2:

EAGLE="/path/to/references/numbat/eagle2/Eagle_v2.4.1/eagle"
PANEL="/path/to/references/numbat/1000G_hg38/1000G_hg38"
GMAP="/path/to/references/numbat/eagle2/Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz"
PHASE_DIR="/path/to/output/${SID}/numbat/phasing"

for chr in $(seq 1 22); do
  $EAGLE \
    --numThreads 8 \
    --vcfTarget ${PHASE_DIR}/${SID}_chr${chr}.vcf.gz \
    --vcfRef ${PANEL}/chr${chr}.genotypes.bcf \
    --geneticMapFile=${GMAP} \
    --outPrefix ${PHASE_DIR}/${SID}_chr${chr}.phased
done
```

**运行时间**: ~30-60s/chr, 共 22 条 → ~15-20 min

### 5.3 Step 3: 构建 df_allele

将 pileup 矩阵 + phased VCF + 基因注释 + 遗传图谱合并为 Numbat 所需的 allele dataframe。

这一步使用 Numbat 内部函数 `numbat:::preprocess_allele()`，在 PoC 脚本中自动完成。

**df_allele 格式** (必须包含以下 11 列):

| 列名 | 类型 | 说明 |
|---|---|---|
| `cell` | character | 细胞 barcode（必须与 count_mat 列名一致） |
| `snp_id` | character | 格式为 `CHROM_POS_REF_ALT` |
| `CHROM` | character | 染色体编号（`1`-`22`, `X` — **不带** `chr` 前缀） |
| `POS` | integer | 基因组位置 |
| `cM` | numeric | 遗传图谱距离（centiMorgans） |
| `REF` | character | 参考等位基因 |
| `ALT` | character | 替代等位基因 |
| `AD` | integer | 替代等位基因计数 |
| `DP` | integer | 总深度 |
| `GT` | character | phased 基因型（`"1|0"` 或 `"0|1"`） |
| `gene` | character | 重叠的基因名 |

**关键**: 只保留 `GT` 为 `"1|0"` 或 `"0|1"` 的杂合 SNP。

---

## 6. 运行 Numbat

### 6.1 完整 PoC 脚本（推荐入口）

参见 `/path/to/scRNA-results/WBC-20251204-2/numbat/run_numbat_poc.R`，该脚本包含 5 个步骤：

1. 读取 pileup VCF → 创建 per-chr VCF（`numbat:::genotype()`）
2. 逐染色体 Eagle2 phasing
3. 合并 phased VCF + pileup → `df_allele`（`numbat:::preprocess_allele()`）
4. 从 Seurat 对象提取 count_mat + lambdas_ref
5. `run_numbat()` 执行 CNV 推断

### 6.2 `run_numbat()` 关键参数

```r
nb <- run_numbat(
  count_mat   = count_mat,     # dgCMatrix: raw UMI counts (genes × cells)
  lambdas_ref = ref_hca,       # 参照表达谱 (genes × cell_types); 用内置 HCA 或自建
  df_allele   = df_allele,     # phased 等位基因 dataframe (见 §5.3)
  genome      = "hg38",        # 基因组版本
  out_dir     = out_dir,       # 输出目录
  t           = 1e-5,          # HMM 转移概率 (越小 → 越多断点; 默认 1e-5)
  gamma       = 20,            # allele 过离散参数 (10x 用 20; SMART-seq 用 5)
  min_cells   = 50,            # pseudobulk HMM 最少细胞数 (嫌疑细胞少时可降到 10-20)
  max_iter    = 2,             # 系统发育优化迭代次数 (2 通常足够)
  ncores      = 8,             # 并行线程数
  plot        = TRUE,          # 生成标准可视化
  verbose     = TRUE           # 详细日志
)
```

### 6.3 参照表达谱 `lambdas_ref` 选择

| 方案 | 适用场景 | 代码 |
|---|---|---|
| **HCA 内置参照**（推荐） | 通用场景，无需额外数据 | `lambdas_ref <- numbat::ref_hca` |
| **自建参照** | 有匹配的正常细胞时更准确 | 见下方代码 |

```r
# 自建参照（从同一数据集的已知正常细胞）
normal_annot <- data.frame(
  cell  = normal_barcodes,
  group = normal_cell_types  # e.g. "CD4+T", "Monocyte", etc.
)
lambdas_ref <- numbat::aggregate_counts(
  count_mat[, normal_annot$cell],
  normal_annot
)
```

---

## 7. 结果解读

### 7.1 输出文件

```
numbat/
├── bulk_clones_final.tsv.gz    # pseudobulk 克隆定义
├── clone_post_2.tsv            # per-cell 后验概率 (iteration 2)
├── segs_consensus_final.csv    # 共识 CNV 片段
├── gexp_roll_wide.tsv.gz       # 滚动平均表达矩阵
├── joint_post_2.tsv            # 联合后验
├── mut_graph_2.tsv             # 突变图
├── bulk_subtrees_2.tsv.gz      # 子树统计
├── numbat_obj.rds              # 完整 Numbat R6 对象（可重新加载分析）
├── *_allele_counts.tsv.gz      # df_allele 缓存
├── *_clone_post.csv            # per-cell 克隆分配 + p_cnv
└── phasing/                    # Eagle2 phasing 中间文件
    ├── *_chr1.phased.vcf.gz
    └── ...
```

### 7.2 关键字段

**`clone_post` (per-cell posteriors)**:

| 字段 | 含义 |
|---|---|
| `cell` | 细胞 barcode |
| `p_cnv` | 该细胞为非整倍体（aneuploid）的后验概率 (0-1) |
| `clone_opt` | 最优克隆分配 |
| `compartment` | `"tumor"` 或 `"normal"` |
| `compartment_opt` | 最优 compartment |

**在本管线中的使用**（方案 C 双重确认）:

```r
# p_cnv > 0.5 → Numbat 认为该细胞有真实 CNV
numbat_aneuploid <- meta$Numbat_p_cnv > 0.5

# 双重确认: SCEVAN 和 Numbat 都认为 aneuploid
z_aneu <- ifelse(
  has_numbat,
  scevan_aneuploid & numbat_aneuploid,   # 有 Numbat 数据: 要求双重确认
  scevan_aneuploid                        # 无 Numbat 数据: 退化到 SCEVAN-only
)
```

### 7.3 可视化

Numbat 自动生成的图（`plot = TRUE` 时）：

- **Consensus CNV heatmap**: 各克隆的共识 CNV landscape
- **Single-cell CNV heatmap**: 每个细胞的推断 CNV 谱
- **Phylogenetic tree**: 肿瘤亚克隆进化关系
- **Expression vs BAF profiles**: 表达和等位基因频率的联合展示

---

## 8. 常见问题与排错

### 8.1 染色体命名不一致

**症状**: Eagle2 报错 "no variants overlap"，或 `preprocess_allele` 返回空 dataframe。

**原因**: Numbat 内部统一使用 bare chromosome names (`1`, `2`, ..., `22`, `X`)，但某些工具输出带 `chr` 前缀。

**解决**: 在读入 VCF 后立即 strip `chr` 前缀:

```r
vcf@fix[, 1] <- gsub("^chr", "", vcf@fix[, 1])
```

### 8.2 Eagle2 phasing 失败

**症状**: `*.phased.vcf.gz` 文件不存在或为空。

**常见原因**:
1. **1000G panel 路径错误** — 确认 `paneldir` 指向的目录下有 `chr1.genotypes.bcf` 等文件
2. **VCF 中 SNP 数太少** — 某些染色体可能只有几个 SNP，Eagle2 会 skip
3. **内存不足** — Eagle2 对大型参考面板需要 ~2-4 GB RAM

**排查**:
```bash
# 查看 phasing 日志
cat /path/to/numbat/phasing.log | grep -E "ERROR|WARNING|variants"
```

### 8.3 `min_cells` 不足

**症状**: Numbat 警告 "Too few cells" 或结果不收敛。

**解决**: 如果嫌疑细胞 < 50，降低 `min_cells` 参数（可以降到 10-20，但结果噪声会增大）。对于本管线的 DLD-chip 稀有细胞场景，`min_cells = 10` 是合理的。

### 8.4 基因名不匹配

**症状**: Numbat 能运行但 expression-based CNV 信号很弱。

**原因**: count_mat 的 rownames 使用了 Ensembl ID (`ENSG...`) 而非 gene symbol。Numbat 的 GTF 和 lambdas_ref 都使用 gene symbol。

**解决**: 在传入 count_mat 前将 ENSG ID 转换为 gene symbol，或直接去掉无法映射的 ENSG 行:

```r
# 去掉无法映射到 Numbat GTF 的 ENSG 行
keep <- !grepl("^ENSG", rownames(count_mat))
count_mat <- count_mat[keep, ]
```

### 8.5 Harvard Dataverse 下载问题

1000G phasing panel 托管在 Harvard Dataverse，CDN 有 Incapsula 防护：

- **wget/curl 失败**: 尝试 `aria2c -x 16` 多线程下载
- **aria2c 也失败**: 从浏览器下载后 `scp` 上传
- **网络不通**: 从同事服务器 `rsync -avP` 复制

### 8.6 data.table 编译问题

Numbat 依赖 data.table，如果遇到 zlib 压缩相关报错：

```bash
# 确保 conda 环境有 zlib 开发包
conda install -c conda-forge zlib pkg-config -y

# 用 pkg-config 帮助 data.table 找到 zlib
export PKG_CONFIG_PATH=$CONDA_PREFIX/lib/pkgconfig:$PKG_CONFIG_PATH

# 重新编译安装 data.table
Rscript -e 'install.packages("data.table", type = "source")'
```

### 8.7 完整 Numbat 端到端验证（使用内置数据）

```r
library(numbat)

# 加载内置示例数据
data(count_mat_example, df_allele_example, ref_hca, package = "numbat")

out <- tempdir()
nb <- run_numbat(
  count_mat   = count_mat_example,
  lambdas_ref = ref_hca,
  df_allele   = df_allele_example,
  genome      = "hg38",
  out_dir     = out,
  ncores      = 4,
  plot        = FALSE,
  verbose     = TRUE
)

cat("Cells:", length(unique(nb$clone_post$cell)), "\n")
cat("Aneuploid:", sum(nb$clone_post$p_cnv > 0.5), "\n")
cat("Diploid:", sum(nb$clone_post$p_cnv <= 0.5), "\n")
# 期望: 173 cells, ~88 aneuploid, ~85 diploid
```

---

## 附录: 路径速查表（本机）

| 资源 | 路径 |
|---|---|
| Rscript | `~/miniconda3/envs/sc_env/bin/Rscript` |
| cellsnp-lite | `~/miniconda3/envs/sc_env/bin/cellsnp-lite` |
| Eagle2 | `/path/to/references/numbat/eagle2/Eagle_v2.4.1/eagle` |
| Genetic map | `/path/to/references/numbat/eagle2/Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz` |
| 1000G panel | `/path/to/references/numbat/1000G_hg38/1000G_hg38/` |
| SNP VCF | `/path/to/references/numbat/snp_vcf/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz` |
| GRCh38 FASTA | `/path/to/references/numbat/genome/Homo_sapiens.GRCh38.dna.primary_assembly.fa` |
| STAR index | `/path/to/raw-matrices/GRCh38-2020-A/STAR_reference/` |
| Pileup 输出 | `/path/to/scRNA-results/<SID>/pileup/` |
| Numbat 输出 | `/path/to/scRNA-results/<SID>/numbat/` |
| PoC 脚本 | `/path/to/scRNA-results/WBC-20251204-2/numbat/run_numbat_poc.R` |
