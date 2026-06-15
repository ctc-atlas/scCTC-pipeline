# `detector_splice` 设计文档 —— 基于 spliced/unspliced 的白细胞 ambient 判别

> ## ⚠️ STATUS: CLOSED 2026-05-24 — per-cell panel uf 范式物理不可行
>
> 本文档保留作历史设计依据 / 上下文，**不再作为施工指南**。
>
> **结案证据**：
> - `configs/splice_calibration/v1_20260524.yaml` — 老 panel L 三平台 AUROC < 0.80 全部 fail
> - `configs/splice_calibration/v2_heavy_20260524.yaml` — heavy panel × gate=12，soup 不足 → insufficient_n
> - `configs/splice_calibration/v2b_gate5_20260524.yaml` — heavy panel × gate=5，**clean fail AUROC 0.5082 ≈ random**
>
> **机制层根因**（v2b post_hoc_diagnostics.matched_umi_bin_finding）：panel uf 由基因体 intron 长度比例决定，soup 与 intrinsic 在相同 UMI 深度下 uf median 完全一致（[0,5] 0.80/0.80；(5,7] 0.71/0.71；(7,10] 0.75/0.75）。原假设 §3.2 中「ambient = 成熟 mRNA → uf ≈ 0」与 sampling 物理矛盾 —— 因为 ambient pool 也包含邻居细胞的 nascent pre-mRNA，按长度加权抽样后 uf 收敛到基因体 intron 比例，与 source 类型无关。
>
> **本文档的 §3.2 / §3.3 / §6 全部基于错误的 ambient 模型**。**不要据本文档重新尝试 panel 重设计 / gate 调整 / binomial 变种**，都已被 v2b 物理排除。若要救 splice 路径必须另起立项（per-intron specific retention / burst statistics / 多特征 ML），**不在 panel-uf 范式内**。
>
> Velocyto 矩阵生成（4b-1 接线）保留，作 RNA velocity / 未来 IR-detection 等独立分析的基础设施。R/detectors/detector_splice.R 与 tests/golden/verify_detector_splice.R 保留作 read() 路径基础设施，detector enabled=false 永久维持。

---

**日期：** 2026-05-21
**性质：** 设计文档（plan only），无代码改动。
**定位：** `claude_malignancy_detector_registry_refactor_plan_20260521.md` 中 step 4b 的细化子设计。
**后端决策：** STARsolo Velocyto 模式（用户 2026-05-21 选定）。kb-python / velocyto.py 为可替换备选后端——见 §3.1。

---

## 0. 目标与定位

DLD 芯片富集中性粒细胞，样本中存在大量白细胞来源的游离 mRNA（ambient soup）。一个可疑肿瘤细胞里检出的白细胞基因，可能是：

- **(a) 细胞固有转录**——真杂交细胞 / 双胞 / 被误判为可疑的白细胞；
- **(b) ambient 污染**——裂解白细胞漏出的成熟 mRNA 被同一液滴/微孔捕获。

`detector_splice` 用 **spliced / unspliced（成熟 / 新生）比值** 区分两者：

> **核心生物学假设**：ambient soup 以**成熟（spliced）** mRNA 为主——胞质成熟 mRNA 是裂解后漏出的主体；**新生（unspliced，含内含子）** 转录本是细胞核内、代表细胞**自身正在转录**的证据。
>
> 因此：可疑细胞的白细胞基因若为 **spliced 主导、几乎无 unspliced** → 该白细胞信号是 ambient → 应作为混杂因素排除；若带可观 **unspliced** 比例 → 白细胞基因是细胞固有转录。

该方向是**首要假设，须在对照上验证**（§6），不写死。检测器只产出测量值与归一分数；方向的最终采纳由对照校准确认。

`detector_splice` 是注册表里的 `kind: splice` 检测器——**不参与肿瘤判定融合投票**，只进 ambient / 反证总线（见 registry 文档 §2.1）。

---

## 1. 在注册表中的位置

| 项 | 值 |
|---|---|
| 注册表 key | `splice_ambient` |
| `kind` | `splice` |
| 默认 `enabled` | `false`（Velocyto 矩阵就绪前优雅降级） |
| 文件 | `R/detectors/detector_splice.R` |
| 运行方式 | `read(sample_dir)` —— 读 STARsolo Velocyto 矩阵，轻量，无重计算 |
| 消费总线 | ambient / 反证（**不进** `CNV_Evidence_Class` 融合） |

---

## 2. 数据来源与流水线位置

### 2.1 STARsolo Velocyto 矩阵

`run_preprocess.sh` 的 STARsolo 调用增加 `Velocyto` 到 `--soloFeatures`（dapu 与 xingeyuan 两套几何各自增加）。STARsolo Velocyto 产出：

```
{starsolo_out}/{sid}/Solo.out/Velocyto/raw/
  spliced.mtx   unspliced.mtx   ambiguous.mtx
  barcodes.tsv  features.tsv
```

三个矩阵共享 barcodes / features，且与现有 `GeneFull` 矩阵**同一条码几何**——与 Seurat 对象 `colnames` 的对齐是平凡的（仅需统一 `-1` 后缀、取交集）。这是选 STARsolo 后端的核心收益：零额外条码工程。

### 2.3 后端前提验证（4b-0 阻塞 gate）

「零条码工程」的收益建立在三个尚未实证的前提上，**必须在 4b-1 之前用 1 个样本跑 `--soloFeatures Gene GeneFull Velocyto` 核对**：

1. **三 feature 可并存**：STARsolo 允许 `Gene GeneFull Velocyto` 三者并行产出、互不破坏。注意 Velocyto 的 spliced/unspliced 是从 **`Gene`**（外显子/内含子定义）派生，**不从 `GeneFull` 派生**——因此必须把 `Gene` 也加回 `--soloFeatures`（dapu 当前只有 `GeneFull`）。
2. **barcodes 对齐**：`Velocyto/raw/barcodes.tsv` 与 `GeneFull/raw/barcodes.tsv` 在 raw 层是同一全集（理论应同，但不同 feature 的过滤器 / multi-mapper 处理可能产生差异）。
3. **计数语义**：核对 `spliced + unspliced + ambiguous` 与 `Gene` 矩阵的关系符合 STARsolo 文档。注意 `GeneFull` 把内含子记入 exonic，故 `spliced(Velocyto) ≠ GeneFull − unspliced(Velocyto)`——这不影响 `uf_L` 的内部一致性（§3.2 全在 Velocyto 矩阵内部计算），但 Part B 若要把 splice 信号与 Seurat 对象合并需明确边界（见 §3.3 注）。

同时记录 Velocyto 三个 mtx 的磁盘开销。**4b-0 失败 → STARsolo 后端的零工程前提不成立 → 回退权衡 velocyto.py（§3.1）。**

### 2.2 流水线接线

- **Phase A**（`run_preprocess.sh`）：STARsolo 增加 `Velocyto` feature → 每样本产出三矩阵。
- **检测器层**：`detector_splice.R::read()` 在 fusion 阶段读三矩阵（与其他检测器 `read` 同处），无重计算。
- **降级**：Velocyto 矩阵缺失（样本未重跑 BAM）→ 检测器对所有细胞返回 `in_scope=TRUE, call="not_evaluated", fallback_reason="velocyto_matrix_absent"`。

> **代价**：现有 68 样本需重跑 STARsolo BAM 步骤才能拿到 Velocyto 矩阵。建议按批次滚动重跑；检测器默认 `enabled: false` + 优雅降级，使未重跑样本不阻塞流水线。

---

## 3. 检测器逻辑（后端无关）

### 3.1 后端可替换性

`detector_splice.R` 的逻辑（panel、per-cell 指标、校准、schema 映射）对后端通用。后端只负责产出「每细胞 × 每基因的 spliced / unspliced 计数」：

| 后端 | 条码工程 | 备注 |
|---|---|---|
| **STARsolo Velocyto**（选定） | 零——复用已验证几何 | 现有样本需重跑 BAM |
| kb-python `--workflow nac` | 高——三段拼接条码需 FASTQ 重写 shim | 备选 |
| velocyto.py | 低——复用 BAM 的校正 CB/UB | 较慢、维护弱 |

后端切换只动 `detector_splice.R` 的 `read()` 输入解析，不动下游逻辑。

### 3.2 逐细胞指标

对可疑细胞 c、白细胞基因 panel **L**（精选多基因，§5）、细胞内对照 panel **C**：

- `U_L(c)` = panel L 上 unspliced UMI 之和；`S_L(c)` = spliced 之和。`ambiguous` 默认排除并记录其占比。
- `uf_L(c) = U_L / (U_L + S_L)` —— 白细胞 panel 的 unspliced 分数。
- `uf_C(c)` —— 细胞内对照 panel 的 unspliced 分数。C = 细胞自身的身份/恶性程序（上皮/NE 用于 epi-CTC；mCTC 用 housekeeping）。**作用**：归一掉该细胞整体的捕获效率与内含子保留率。
- `uf_global(c)` —— 全转录组 unspliced 分数，作为 C 计数不足时的细胞内基线 fallback。
- 对比量：`splice_delta(c) = uf_ref_within(c) − uf_L(c)`，其中 `uf_ref_within` = `uf_C` 若 C 计数足够、否则 `uf_global`。

**判读**（首要假设，对照验证）：

| 条件 | `call` |
|---|---|
| `uf_L(c)` 低、接近 soup 参照、`splice_delta` 大正 | `ambient_leuko`（白细胞信号为 ambient） |
| `uf_L(c)` 接近固有白细胞参照 | `intrinsic_leuko`（白细胞基因是细胞固有转录） |
| 介于两者之间 | `uncertain` |

### 3.3 守卫（rare cell 低计数稳健性）

- **最小 UMI**：`U_L + S_L >= min_leuko_umi`（结构参数，~10–15），否则 `call="not_evaluated", fallback_reason="insufficient_leuko_umi"`。
- **必须 panel 聚合，禁止单基因判读**（skill 规则 10）——稀有细胞白细胞基因低计数，单基因 unspliced 由抽样噪声主导。
- 无任何白细胞基因检出的细胞 → `call="not_evaluated", fallback_reason="no_leuko_signal"`（不是目标细胞）。
- per-cell 估计本质带噪 → `tier` 字段如实反映 UMI 支持度与分离置信度，不夸大。

### 3.4 故意读 raw Velocyto、不读 CellBender 输出

Seurat 对象的计数是 **CellBender 去 ambient 后**的；splice 检测器**故意读 raw Velocyto（含 ambient）**——因为它的本职就是在原始数据里检 ambient 信号本身。**后人不得把它「升级」成读 CellBender 输出**，那会抹掉它要测量的对象。

由此带来一个须自觉的偏置：§6 的「固有参照」用 `Ref_*` 白细胞的 `uf_L`，而这些 ref cell 在 raw Velocyto 里也含 ambient soup → 固有参照实际是「固有 + ambient 混合」，是真固有 `uf_L` 的**下界**。这不改变判读方向，但 ambient-vs-intrinsic 卡点的位置应据此理解（保守——会略微低估 ambient 判别力）。

---

## 4. 输出 schema 映射（`kind: splice`）

`detector_splice` 产出 registry 公共长表行，`kind="splice"`。splice 类的列语义：

| 列 | splice 类取值 |
|---|---|
| `call` | `ambient_leuko` / `intrinsic_leuko` / `uncertain` / `not_evaluated`（splice 专属枚举；`call` 列语义随 `kind` 变，见 registry 文档 §2.4） |
| `score` | `ambient_score` ∈ [0,1]，高 = 白细胞信号越像 ambient。由 `uf_L` 在 soup 参照与固有参照之间的位置校准得出。 |
| `tier` | `high/moderate/negative/missing`，按 UMI 支持度 + 分离置信度 |
| `n_segments` / `cnv_mb` / `clone_id` | `NA`（不适用） |
| `aux` | list：`U_L, S_L, uf_L, uf_C, uf_global, uf_L_soup, uf_L_ref, splice_delta, ambiguous_frac, panel_version` |
| `fallback_reason` | 降级时填写 |

splice 行去向：**(1)** 每样本人工复核 CSV（`{sid}_malignancy_detector_evidence.csv`）；**(2)** Part B 的 `Anti_Evidence_Score` / veto 消费（见 §7）。**不进** `CNV_Evidence_Class` 融合。

---

## 5. 白细胞 panel L

- 复用 `configs/run_config.yaml::identity_axes` 的 `Myeloid / Lymphoid / Neutrophil` 基因集，并入 `PTPRC`（CD45，泛白细胞）。
- DLD 芯片 soup 由中性粒细胞主导 → `Neutrophil` 子集（`S100A8/9` 等）权重需在校准中确认。
- panel 在 config `malignancy_detectors.splice_ambient.leuko_panel` 下**版本化**；`aux.panel_version` 随行记录。
- 细胞内对照 panel C 按细胞类型选择：epi-CTC → 上皮/NE 程序；mCTC → housekeeping。

---

## 6. 阈值与校准（control-first，skill 规则 1/3/4）

**不写死生物学阈值**。ambient-vs-intrinsic 的卡点由当批次自身的两组分布交叉/波谷确定（与全流水线 aMAD/GMM 哲学一致）：

1. **固有参照**：样本自身确认的 `Ref_*` 白细胞上的 `uf_L` 分布（它们确为白细胞 → 固有转录基线）。
2. **ambient 参照**：`uf_L(soup)` —— 来自空液滴 / CellBender soup 估计。
3. **分离性校验**：固有 vs ambient 两分布须可分。**若不可分 → splice 信号对该芯片不可用 → 记录并保持检测器 disabled**（这是 4b-2 的 gate）。校验**按芯片独立判定**——Q6 通过、Q115 不通过是可能结果（项目记忆：Q115 化学差异更大），用 `enabled_per_chip` 按芯片放行（§8）。
4. **spike-in 假阴/假阳检查**：HD + 细胞系 spike-in 中，带白细胞污染的细胞系细胞应被判 `ambient_leuko`；真白细胞不应被判 `ambient_leuko`。
5. **按芯片分层校准**：Q115 vs Q6 的 3′ 化学差异会影响内含子捕获 → `uf` 全局水平与噪声不同 → 分芯片定阈值（项目记忆：Q115 无法分辨淋巴细胞）。

config 只存结构参数（panel 基因、`min_leuko_umi`、ambiguous 处理），不存生物学卡点。

---

## 7. 与分类引擎的关系：Part A / Part B 切分

沿用 V14c「先纯审计层、后受控消费」模式（v14c §0 原则 6：连续分数是观测工具，不是分类依据）。

### Part A —— 结构层，属本次重构（step 4b）

- STARsolo `Velocyto` feature + `detector_splice.R` + 长表行 + 人工复核 CSV 列 + `classification_complete` 审计标量。
- **不消费进任何门控或评分**。对分类结果 benchmark 中性（仅新增审计字段）。
- 可在 registry 重构 step 4b 内交付。

### Part B —— 策略变更，独立 V14d 提案

- 把 `ambient_score` 消费进：
  - **`Anti_Evidence_Score`**（现 `R/08:2205`：`0.5*is_dbl + 0.3*has_hema_imprint + 0.5*is_immature_neu`）—— 当白细胞信号被判 ambient 时**下调 `has_hema_imprint` 的贡献**（其白细胞印记是混杂因素，不应作为抗恶性证据）。
  - **veto 注册表**—— ambient-leuko 证据是 B.3/B.5/B.6 的**逆向信号**：那三个 veto 把免疫印记细胞「打捞」回炎症单核细胞；ambient 证据则说明印记是污染，应**保护**该可疑细胞**不被**误打捞。
- 改 `Anti_Evidence_Score` 公式 / 门控交互 = classification-strategy 变更 → 按 skill 规则 23 **必须走 6 样本 benchmark + 同一变更更新 `configs/benchmark_panel.yaml::benchmark_expectations`**。
- 不在结构重构范围内；此处声明意图，实现延后到独立 V14d。

---

## 8. 配置块

`configs/run_config.yaml::malignancy_detectors` 下：

```yaml
malignancy_detectors:
  splice_ambient:
    enabled: false              # 总开关
    enabled_per_chip:           # 按芯片放行——§6 校准可能 Q6 通过、Q115 不通过
      Q6: false
      Q115: false
    kind: splice
    backend: starsolo_velocyto  # starsolo_velocyto | kb_nac | velocyto_py
    min_leuko_umi: 12           # 结构参数，非生物学阈值
    ambiguous_handling: exclude # exclude | split
    leuko_panel:
      version: v1_20260521
      genes_from_identity_axes: [Myeloid, Lymphoid, Neutrophil]
      extra: [PTPRC]
    control_panel:
      epi_ctc:  identity_axes:[Epithelial, Neuroendocrine]
      mctc:     housekeeping
```

---

## 9. 风险

| 风险 | 缓解 |
|---|---|
| 现有 68 样本需重跑 STARsolo BAM 才有 Velocyto 矩阵——4 路并行下墙钟时间按天计，磁盘随 Velocyto 三个 mtx 显著增加 | 新批次默认启用 `Velocyto` feature；老样本按批次滚动懒重跑。**注意**：4b-3 检测器开发完成前须至少有少量样本（含健康对照 Q6+Q115、spike-in）已带 Velocyto 矩阵，否则 4b-2 校准无数据可跑——重跑须先于或并行于检测器开发排期 |
| 微孔 3′ 化学内含子捕获少 → `uf` 全局偏低且噪声大 | 细胞内对照 `uf_C` 归一 + per-run 校准；§6 步骤 3 分离性 gate，不可分则放弃 |
| 稀有细胞低 UMI → per-cell 估计噪声大 | panel 聚合 + `min_leuko_umi` 守卫 + `tier` 如实标注 |
| `ambiguous` 读段归属不定 | 默认排除并记录 `ambiguous_frac`，校准时评估其影响 |
| 与 CellBender ambient 去除重复/冲突 | 二者互补：CellBender 在计数层统计去 ambient，splice 给每细胞机制读数；文档说明并行关系，不互相替代 |

---

## 10. 实施子步骤（细化 registry 文档 step 4b）

| 子步 | 内容 | gate |
|---|---|---|
| **4b-0** | **后端前提验证（阻塞）**：在 1 个样本上跑 `--soloFeatures Gene GeneFull Velocyto`，核对 §2.3 三项。**失败 → 「零条码工程」收益消失，回退权衡 velocyto.py，整套后端决策重审。** | 见 §2.3 |
| 4b-1 | `run_preprocess.sh` 的 STARsolo 调用对 dapu / xingeyuan 两套几何加 `Velocyto` feature；在 1–2 样本验证产物。 | 产物完整性 |
| 4b-2 | 校准探针：在健康对照（Q6+Q115）+ spike-in 上计算固有 vs soup 的 `uf_L`，确认两分布可分。 | **不可分则停**，检测器保持 disabled |
| 4b-3 | `detector_splice.R`：读三矩阵、panel 指标、per-run 自适应卡点、产长表行。默认 `enabled: false`。 | 单测 + schema 校验 |
| 4b-4 | 接入 fusion 长表 + 复核 CSV + `classification_complete` 审计标量。 | 分类 benchmark 逐字节一致（仅加审计字段） |
| 4b-5 | **（独立 V14d）** Part B 消费设计：`Anti_Evidence_Score` / veto 注册表。 | 策略变更级 6 样本 benchmark + `benchmark_expectations` 更新 |

4b-1 ~ 4b-4 属结构重构，可在 registry 重构内交付；4b-5 单独立项。
