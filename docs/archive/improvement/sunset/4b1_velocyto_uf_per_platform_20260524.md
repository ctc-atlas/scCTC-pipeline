# 4b-1 STARsolo Velocyto: 三平台 unspliced fraction 实测统计

> **🔔 2026-05-24 后续更新**:**Step 4b-2 校准已跑**(commit `ae7240d`,见 `configs/splice_calibration/v1_20260524.yaml` + `scripts/ops/archive/velocity_legacy/calibrate_splice_4b2.R`)。三平台 verdict **全部 `fail_keep_disabled`**(droplet AUROC 0.70 / microwell 0.64 / xingeyuan_v3 0.58,均 < pre-registered 阈值 0.80;且 IQR 全部重叠)。根因:panel L 选的是 constitutive identity markers(PTPRC/CD14/CD68/CD3D),稳态表达 → 已剪接成熟为主 → "intrinsic 转录 = 高 uf_L" 假设对这类基因不成立(global uf ~0.25 vs panel L uf ~0.03,差 ~10×)。**本文档对 4b-2 的「预期/指导」段(§4)已被 4b-2 实测覆盖;作为 4b-1 snapshot 数据档案仍有效**。

**日期:** 2026-05-24
**数据来源:** Step 4b-1 批量结果(commit `8e8c695`),86 BAM 候选样本中 84 个成功跑出 Velocyto 三矩阵(2 样本 `WBC-20250724-2` / `WBC-20250623-1` 源 FASTQ gzip 损坏 → 失败)
**关联:**
- [`claude_detector_splice_ambient_design_20260521.md`](./claude_detector_splice_ambient_design_20260521.md) §6 — 设计文档说"按芯片分层校准卡点"
- [`malignancy_detector_refactor_design_opencode_v1_20260521.md`](../implemented/malignancy_detector_refactor_design_opencode_v1_20260521.md) §9 — Step 4b-1 落地

---

## 0. TL;DR

跨 84 样本 / 3 平台,unspliced fraction `uf = U/(S+U)`(`ambiguous` 排除)实测:

| 平台 | n | mean uf | sd | CV | median | min | max | pool uf | ambiguous |
|---|---|---|---|---|---|---|---|---|---|
| **droplet (dapu)** | 37 | **0.355** | 0.085 | 24% | 0.378 | 0.170 | 0.473 | 0.352 | 7.2% |
| **microwell (xingeyuan V2)** | 17 | **0.158** | 0.077 | 49% | 0.134 | 0.055 | 0.323 | 0.134 | 10.0% |
| **xingeyuan_v3 (xingeyuan V3)** | 30 | **0.092** | 0.037 | 40% | 0.085 | 0.026 | 0.170 | 0.083 | 9.9% |

(`pool uf` = 全样本 reads 合并后按 reads 加权;`mean uf` = 按样本平均)

**结论:三平台 ±1σ 区间互不相交**(droplet [0.27, 0.44]、microwell [0.08, 0.24]、xingeyuan_v3 [0.05, 0.13]),splice 检测器必须按平台分层 —— 这是结构性的,不是统计上的微差。**坐实 splice 设计 §6 的设想**。

---

## 1. 视图

### 1.1 三平台总览(violin + box + jitter + ±1σ + |z|>2 outlier 标注)

![3-platform unspliced fraction](./4b1_velocyto_uf_3platform_20260524.png)

### 1.2 每平台样本逐一(按 uf 升序,均值与 ±1σ 标注)

![per-sample distribution](./4b1_velocyto_uf_per_sample_20260524.png)

---

## 2. 异常样本(|z|>2 per platform)

| 样本 | 平台 | uf | z | 说明 |
|---|---|---|---|---|
| `WBC-20250702-1` | droplet | 0.170 | **-2.19** | 平台最低,远离群,可能是 RNA 降解或低质量样本 |
| `CTC-20251220-1` | microwell | 0.317 | +2.06 | 平台最高,跟微孔簇隔开,可能 RNA 质量异常好 / 不同细胞类型构成 |
| `CTC_20250307_Liver` | microwell | 0.323 | +2.14 | 同上,liver-derived 样本 |
| `RM260424-1` | xingeyuan_v3 | 0.170 | +2.13 | 新格元 V3 平台最高的样本(几乎是中位数的 2 倍),原因不明,**值得单独查** |

---

## 3. 平台差异的结构性分析

### 3.1 droplet (dapu) — 最强内含子捕获

mean uf ~36%。dapu 化学 + GeneFull 模式(pre-mRNA 计数)+ `KeepPairs`(保留 unmapped reads) → 内含子读段被大量保留。**splice 信号最强,4b-2 校准最有希望成功**。

样本内差异 CV 24% 是最低的(三平台里) —— droplet 平台样本间相对稳定。但仍有疑似双峰倾向:WBC-2025xx 系列偏下(0.27-0.33),RM/CTC 偏上(0.34-0.47)。可能跟样本类型 / 测序批次相关,4b-2 校准前需要进一步细分。

### 3.2 microwell (xingeyuan V2,旧格元) — 中间地带

mean uf ~16%。CV 49% 是三平台最大的 —— 17 个样本内 uf 从 0.055 到 0.323 跨 5.9×。两个 outlier CTC-20251220-1 / CTC_20250307_Liver 拉高 mean。**校准时建议分簇分析**(可能 microwell 内部还有亚化学差异)。

### 3.3 xingeyuan_v3 (新格元 V3) — splice 信号微弱

mean uf ~9%。**绝大多数样本 uf 在 5-15% 区间**,意味着 V3 化学对 unspliced 转录本的捕获效率极低。这跟 V3 化学引入的 adapter-anchored 严格 3' 定位有关 —— 3' UTR 富集 read 跟内含子重叠度低。

**关键风险:此平台上 splice 检测器很可能不可用**。理由:
- 4b-2 校准要求"固有(intrinsic)WBC 转录" vs "ambient(spliced 主导)soup"两个分布**可分**
- 当样本内 uf 普遍 < 10%、噪声主导信号时,两个分布**大概率不可分**
- 设计文档 §6 已经写了:"分离性不可分 → 该芯片不可用 → `enabled_per_chip.xingeyuan_v3=false` 永久关"

建议 4b-2 阶段先在 xingeyuan_v3 上做分离性检验,**预期结果 = 不可分**。

---

## 4. 对 4b-2 校准的具体指导

| 决策 | 数值依据 | 建议 |
|---|---|---|
| 卡点要不要按平台分层 | ±1σ 区间互不相交 | **必须** |
| 卡点要不要 per-run / per-sample 自适应 | 同平台 CV 24-49%,跨样本差异大 | **必须**(用 aMAD 引擎或 GMM 寻波谷,沿用项目 v14c 风格) |
| droplet 上 4b-2 可行性 | 信号强(mean 0.36)+ CV 低(24%) | **高** |
| microwell 上 4b-2 可行性 | 信号中(mean 0.16)+ CV 高(49%) | **中**,需要看分离性能 |
| xingeyuan_v3 上 4b-2 可行性 | 信号弱(mean 0.09)+ CV 高(40%) | **低**,预期 enabled_per_chip 关闭 |
| outlier 样本是否纳入校准 | 4 个 |z|>2 样本 | **先排除,在 4b-2 robust 检验里单独评估** |

---

## 5. 数据档案

- **逐样本 TSV**:[`4b1_velocyto_uf_per_sample_20260524.tsv`](./4b1_velocyto_uf_per_sample_20260524.tsv)
  列:`sid, platform, S, U, A, uf, z (per-platform), is_outlier`,84 行,按 (platform, uf) 排序
- **生成脚本**:`/tmp/4b1_uf_analysis.R` (会话临时,需固化时迁到 `scripts/ops/`)
- **原始扫描**:`/tmp/4b1_uf_rows_final.tsv` (用 awk 对每样本 spliced.mtx + unspliced.mtx + ambiguous.mtx 求和得来,~20 min 扫完)

## 6. 后续不在本文档范围

- 2 个 FASTQ 损坏样本(`WBC-20250724-2`、`WBC-20250623-1`)的处理 — 等用户决定重拉/弃用
- 4b-2 校准探针(需健康对照 + spike-in,在 platform_comparison_0316 等配对批次基础上)
- splice 检测器 enabled_per_chip 配置的 yaml 落地(等 4b-2 决出每芯片可行性后)
