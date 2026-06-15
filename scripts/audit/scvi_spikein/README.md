# scVI / scANVI spike-in 验证 harness（探索性 / shadow）

**状态：探索性（exploratory）。** 这是一个 go/no-go 评估工具，用来回答“是否值得把 scVI/scANVI
正式接进稀有细胞分选 pipeline”。它**只读**已处理好的样本产物，把结果写到隔离目录，
**不改任何生产 detector / config，不重跑 pipeline**。因此本 harness **不触发**
`validation-framework.md` 里强制的六样本 benchmark panel 回归（那是生产策略变更才需要的）。

记忆参见 `memory/project_scvi_evaluation.md`：scVI/scANVI 的定位是 **身份 / 参考正常性层**
（anti-evidence / 分诊），**不是恶性分类器**；恶性的正向仲裁仍归 CNV/BAF。本 harness 验证的
正是这个定位的前提：*一个只见过良性细胞的参考映射模型，能否靠预测不确定度把 spike-in 细胞系
从良性 WBC 背景里分出来，同时不误伤良性 WBC？*

---

## 这个 gate 测什么、不测什么（务必先读）

spike-in 样本 = **健康供体 WBC 背景 + 已知细胞系**（HeLa / SW620 / SK-BR-3 / A549 / MDA-MB-231）。
因此单个 spike-in 样本里同时含阴性对照（WBC 背景）和阳性（细胞系）。

**OOD 信号 = latent 空间到最近 k 个参考细胞的距离**（query 由冻结 SCVI 编码器编码，无 scArches
surgery）。分类器 softmax 置信度是**错误**的 OOD 信号（实测会把 OOD 肿瘤细胞自信误判进某 WBC 类、
AUC 反转），仅作对照输出。有信息量的验证输出（都是**真结果**，不是二元 smoke）：

- **AUC / AUC(CNV+)**（阈值无关）：latent 距离把 spike-in 与良性分开的能力。
- **recall @ 固定 5% 良性 FP + 低 RNA 尾 recall**：可用特异度下能捞回多少肿瘤细胞。实测 well-powered
  样本 recall 跨度约 0.37–0.95、低 RNA 尾常常很低——这正是“**triage / anti-evidence 而非独立 caller**”
  的定量依据。**注意**：这不是“细胞系必然 ~100% 被 flag”的 sanity smoke，召回低**不等于** harness 坏，
  而是真实的失败模式证据。
- **良性 WBC 背景假阳率按 `PanLeuko_Class` 亚型拆分，单独点名单核 / 中性粒**：Q1“反应性细胞被误判”
  的廉价健康基线预警（实测单核/中性粒不确定度最低、B/T 反而超额）。
- **跨平台臂 ΔAUC**：错配平台参考时分离度掉多少（Q2）。
- **不确定度阈值标定**：spike-in 落在良性距离尾部何处、是否有干净阈值——就是将来用到患者样本的操作点。

**不测（必须在结论里写明）：** Q1 的核心担忧——*病人体内的反应性单核 / 中性粒*——**本 gate 不覆盖**。
spike-in 背景是**健康** WBC；反应性细胞属于框架 step 3（患者样本）。通过本 gate 是**必要非充分**；
AUC 高也只是排序好，recall@操作点 + 低 RNA 尾才是可用性的诚实读数。

---

## 后端（backend）

| backend     | 依赖             | 用途 |
|-------------|------------------|------|
| `scanvi`    | scvi-tools (GPU) | **真后端**。SCVI 参考 latent；query 用**冻结参考编码器**（`prepare_query_anndata` + `get_latent_representation`，**无 scArches surgery**）编码；OOD 分数 = 到最近 k 个参考细胞的平均距离。softmax 预测仅作“已证伪信号”对照输出。这是“算数”的那次运行。 |
| `celltypist`| celltypist       | **仅管路 smoke-test**。逻辑回归、无 batch-corrected latent、无参考映射不确定度——跳过了我们要评估的机制。它能平凡分开细胞系，**不能**替代 scANVI 回答 go/no-go。 |
| `stub`      | 仅 numpy         | **harness 自检**。产生确定性伪不确定度，只为在 `sc_env` 里端到端跑通 IO→真值→指标，**不是结果**。 |

> **不要把 scvi-tools 装进 `sc_env`。** 它会拉 lightning（可能还有 jax）并可能把 torch 从 2.11 挪走；
> `sc_env` 的 CellBender 依赖现有 torch/GPU。参见 `memory/project_samtools_env_drift.md`：
> 另一个工具的安装曾静默降级 `sc_env` 里的共享二进制。**用独立 env**（见 `envs/scvi-spikein.yml`）。

---

## 数据来源（全部已在盘上，只读）

- **参考队列**：`configs/wbc_similarity_training_samples.yaml` 的 31 个纯健康 WBC 供体
  （明确零 spike-in、零患者；天然满足泄漏检查）。细胞类型标签取各样本
  `processed/<sid>_infercnv_metadata.csv` 的 `PanLeuko_Class`（`Ref_*` → 类型；`Observation` → scANVI unlabeled）。
- **spike-in 名单 + 细胞系标签**：同一 yaml 的 `excluded.spike_in_wbc / spike_in_rm`
  （细胞系映射见 `cohorts.py:SPIKEIN_TABLE`）。
- **counts**：`<results_root>/<sid>/bridge/`（10x mtx，post-QC/post-doublet 的原始 counts；
  scVI 必须吃原始 counts）。
- **per-cell 真值素材**：`PanLeuko_Class`（亚型）、aucell `Identity`、`CNV_Evidence_Class`
  （`processed/` 三个 CSV，按 `Barcode` 关联）+ 直接从 counts 算的上皮 / 免疫 marker 分。

真值（`ground_truth.py`，共识法，cell line 极端可分故循环性可忽略，仅记录）：
- **spike_in（阳）**：上皮 marker 高 ∧ 免疫 marker 低 ∧（CNV 阳性或 CNV 缺失）。
- **benign_wbc（阴，带亚型）**：`PanLeuko_Class` 为 `Ref_*` 的置信良性细胞（最强阴性真值）。
- **ambiguous**：其余，排除出严格指标但计数上报。

---

## 运行

```bash
# 0) 一次性：建独立 env（不要污染 sc_env）
mamba env create -f envs/scvi-spikein.yml      # 或 conda
# 期间 GPU 由 scvi-tools 自带 torch 提供

# 1) 管路自检（在 sc_env 即可，无需新 env）——验证 IO/真值/指标端到端
~/miniconda3/envs/sc_env/bin/python scripts/audit/scvi_spikein/run_validation.py \
    --backend stub --samples WBC-20250725-1 WBC-20250616-1

# 2) 真跑（在 scvi-spikein env）
~/miniconda3/envs/scvi-spikein/bin/python scripts/audit/scvi_spikein/run_validation.py \
    --backend scanvi --ref-mode per_platform --cross-platform

# 3) 轻量 smoke（celltypist env，可选，只验管路不算结果）
... --backend celltypist

# 4) #2 机制检验：kNN 池按 cell_type 平衡（模型不重训，只重拟合 nn）
... --backend scanvi --ref-mode per_platform --balance-knn
```

输出隔离到 `<results_root>/_probes/scvi_spikein_validation_<UTC时间戳>/`：
- `summary.md`——按 `validation-framework.md` 的 “Required validation summary” 体例
- `per_cell_scores.csv`、`per_sample_metrics.csv`、`by_subtype_fp.csv`、`cross_platform.csv`
- `ground_truth_diagnostics.csv`、`run_manifest.json`

不写入任何 `<results_root>/<sid>/` 生产目录。

---

## #2 发现：B/T 良性过度 flag = 部分 kNN 池成分偏置 + 残余 latent 几何；平衡对 tumor 信号有混合影响（2026-05-29）

健康基线在固定 5% 操作点下 B 细胞 ~25% / T ~16% 被 flag，远高于单核 ~3.5% / 中性粒 ~2.9%。
假设是「单核主导参考 → B/T 同类邻居稀疏 → 距离偏大」的成分偏置。

`--balance-knn` 保持已训 scVI 模型不变，只把 kNN 参考池按 cell_type 每类封顶后重拟合 `nn`。
**严格单因子配对检验**（`diag_balance_knn_paired.py`：**同一训练模型、同一 query latent**，只切
full vs balanced 池 —— 避免“两次独立 scanvi 跑”的模型差异混淆，这是 review 001 BLOCKING-2 要求的
隔离方式）在 well-powered CNV+ 样本上的结论：

- **B/T 良性 FP 系统性下降**（配对均值 full→bal）：B 0.29→0.22、T 0.27→0.20、单核 ~不变(0.04)。
  → 过度 flag **部分是 kNN 池成分偏置**（平衡能降）；但 B 平衡后仍约为单核的 5 倍、**未抹平**
  → **残余是 latent 几何**（B/T 本就离参考流形更散）。两因素并存。
- **tumor 信号并非“不变”，是材料级混合影响**：配对 AUC(CNV+) Δ 中位 +0.009，但 |Δ| 中位 0.034、
  范围 [−0.046, +0.338]；recall |Δ| 中位 0.136、范围至 +0.63。方向：对分离差的 **droplet** 样本大幅
  改善（SW620 AUC 0.65→0.99、RM260325-1 0.68→0.98），对 **microwell** 轻微变差（RM260402-2/4
  AUC −0.02~−0.03、recall 下降）。

生产含义：① scVI 作 triage/anti-evidence 必须**文档化「B/T 良性特异度偏低」**这一 caveat —— 平衡只
缓解、不消除。② 平衡**并非无副作用**：净利于 droplet、轻微损 microwell tumor 召回，是真实权衡。
生产 detector 默认 `balance_knn=true`（缓解 B/T 特异度 + 净改善 droplet），但该权衡须随分数一并记录，
激活（weight>0）前重新评估。明细 `_probes/scvi_balance_knn_paired.csv`（早先“两次独立跑”的非配对
对比仅供参考，**不**作为单因子结论依据）。
