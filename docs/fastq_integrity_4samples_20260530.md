# Fastq 完整性问题 — 4 个样本无法重生成 STARsolo BAM (2026-05-30)

## 背景

在「matrix_raw/bam → STARsolo」provenance 清理中,这 4 个样本的 STARsolo BAM 缺失(被分层清理删除或从未生成),
需要从 fastq 重跑 STARsolo 补回。但 `run_preprocess.sh --samples` 全部失败 —— **根因是 fastq 数据本身损坏或不全**,
不是 pipeline 问题。在找回原始 fastq 之前,这 4 个样本已从**所有 config 中移除**(benchmark 中的 HeLa 用替代样本顶替)。

## 4 个样本的具体问题

| 样本 | 平台 | 问题 | 现存产物 | fastq 源路径(找原始数据用) |
|---|---|---|---|---|
| **WBC-20250725-1** | droplet (dapu) | **只有 R2(`_2`),缺 R1(`_1`)** — 10x 需 R1(barcode)+R2(cDNA),无法对齐 | Solo.out 矩阵尚存(GeneFull/raw, 340M, 04-25);05-03 的 pileup 缓存尚存 | `/path/to/raw-matrices/dapu/WBC-20250725-1/20250728_E250728002_U2797_RM-DP-2-0725/RawData/RM-DP-2-0725/`(只见到 `..._2.fq.gz`) |
| **WBC-20250725-2** | droplet (dapu) | **只有 R2,缺 R1** | Solo.out 矩阵尚存 | `/path/to/raw-matrices/dapu/WBC-20250725-2/20250728_E250728002_U2797_RM-DP-1-0725/RawData/RM-DP-1-0725/`(只见到 `..._2.fq.gz`) |
| **WBC-20250623-1** | microwell (xingeyuan) | **fastq 损坏**:`gzip: invalid compressed data--crc error / length error`;STAR 报 "quality string length ≠ sequence length" | 无有效 STARsolo 产物 | `/path/to/raw-matrices/xingeyuan/WBC-20250623-1/`(`E250708004_L01_sc-WBC-S5-20250623-2w_{1,2}.fq.gz` 两个都在但损坏) |
| **WBC-20250724-2** | microwell (xingeyuan) | **fastq 损坏**:`gzip crc error`;STAR 报 "wrong read ID line format"(read #152496970 处) | 无有效 STARsolo 产物 | `/path/to/raw-matrices/xingeyuan/WBC-20250724-2/`(`E250806005_L01_sc-WBC2-S5-hela-20250724-2.4w_{1,2}.fq.gz` 两个都在但损坏) |

> 注:droplet 两个样本的 fastq 是 142 字节 symlink,指向上面 mobile disk 路径,且只有 `_2`。需在源处找回 `_1`(R1)。
> microwell 两个的两端 fastq 都在,但解压 CRC 校验失败 —— 需要从原始备份/OSS 重新获取未损坏的副本。

## 这两类问题的修复方向(供找回原始数据)

- **WBC-20250725-1 / WBC-20250725-2(缺 R1)**:在 mobile disk 的 `RawData/RM-DP-{2,1}-0725/` 目录或更上游的测序交付里找 `..._1.fq.gz`。
  找回 R1 后 `bash run_preprocess.sh --samples WBC-20250725-1,WBC-20250725-2` 即可重生成 BAM。
  (这两个的 Solo.out 矩阵已存在,但 provenance 要求 BAM 也由同一次 STARsolo 产出,建议两端齐全后整体重跑。)
- **WBC-20250623-1 / WBC-20250724-2(fastq 损坏)**:从原始测序交付或 OSS 备份重新下载未损坏的 fastq(参考 `scripts/ops` 的 OSS 下载三件套),
  覆盖 `/path/to/raw-matrices/xingeyuan/<sid>/` 后重跑 preprocess。

## 已执行的临时处置(2026-05-30)

1. **从所有 config 移除这 4 个样本**(各 config 已备份 `*.bak.rm4`)。manifest 中保留这 4 行(标注问题),待 fastq 找回后重新纳入。
2. **benchmark_panel.yaml** 原含 `WBC-20250725-1`(role=`healthy_spike_hela`,健康 WBC + HeLa 1000 cells 阳性对照)。
   已用 **RM260402-1**(droplet,健康人10 + HeLa spike,**同为 HeLa 且已确认可检出 CTC**)替代,provenance 已验证 starsolo。expectations 已按干净 benchmark 跑标定:`ctc_total≥50`、`caf_total≤5`(该跑 RM260402-1 `ctc_total=147` PASS,见 `benchmark_runs/20260530T195430Z/`)。
3. 找回 fastq 并重跑 STARsolo + backfill manifest 后,可用 `scripts/ops/update_sample_data_map_starsolo.py <sid>` 把 manifest 指回 starsolo,
   并把样本重新加回相应 config(同 provenance 修复流程)。

## 关联

- provenance 清理整体见 memory `project_benchmark_audit_stale` 的「matrix_raw/bam → STARsolo 清理」节。
- STARsolo 入口:`bash run_preprocess.sh --samples <sid>`(canonical,见 memory `feedback_starsolo_v3_entry`)。
