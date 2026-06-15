# Reference 重构：可证伪设计假设（2026-06-03，评审后修订）

> 目标：探索能否用更合理/更完整/更匹配的 reference，在上游吸收掉**一部分** refute。
>
> ⚠️ **状态 = 一组可证伪的设计假设，不是已证方案、不是"第一性原理设计"。** 本文初版（同日早些时候）
> 把技术分层写成"现可建/收益最大/一定能吸收"、把 marker-set 写成"免疫于 CNV"、把 BAF 无失衡写成
> "最干净二倍体证据"、把"达普无中性粒"写成平台定律——经专家评审，这些**全部过度**，已逐条降级（见下）。
>
> **核心已知反例（必须先内化）**：仓库**已实测过** internal/stratified ref
> （`docs/archive/improvement/implemented/infercnv_reference_mismatch_probe_20260519.md`）：它整体降低
> expression artifact，**但不是安全修复**——`WBC-20250821-3` 的 `Verified_Tumor` 从 **70 反弹到 346**（5×）。
> 原文结论："In-sample InferCNV reference is not a blanket fix." 所以"换更匹配的 ref"是**优先假设、需逐样本
> probe 并监控健康反弹**，不是已证收益。

## 评审降级清单（措辞修正）

| 初版（错）| 修正后 |
|---|---|
| 技术分层"现可建/收益最大/一定能吸收" | ~~优先假设~~ → **2026-06-04 已实测验证**：跨平台 ref 抬高 InferCNV 健康假阳 2.23×(8/8 donor 一致)、零真阳损失；**深度占 60%(先做深度归一化)、平台 40%**。用同平台外部 donor ref(非纯 internal,故无反弹)。见 §2.1 |
| "BAF 无失衡 = 最干净二倍体证据" | BAF 只能在 **coverage-gated（足够 het-SNP 深度）**时作 veto/rescue；**缺失/NA ≠ 阴性**（很多 expression-only 细胞是 Not_Evaluated / p_cnv=NA）|
| "marker-set 免疫于 CNV" | marker-set **比全表达最近邻更受控，但不免疫**——marker 基因有染色体位置（FCGR3A chr1、MS4A7/CD3D chr11、LYZ chr12、NKG7/CD79A chr19），会落进 CNV/ambient/高表达簇；需屏蔽高风险 locus 或做负控 |
| "达普测不出中性粒 → ref 不含中性粒组" | **已验证**（用户 + 本次实测：达普健康 WBC 中性粒为个位数；ref 里 droplet 中性粒 ≥1648 多为患者异常细胞=污染）。专家"无 platform 字段无法从 ref 表读出"也对——故落地仍需 provenance 表把 droplet-异常中性粒从正常基线剔除 |
| "跨平台一致 = 非恶性" | **危险**——癌系 spike-in、常见瘤表达态、同患者 paired platform 都可能跨平台一致；跨平台复现只证"非单平台噪声"，**不证非恶性** |
| "bridge 缺口由 anti-evidence stack 亲手造" | **plausible 但需细胞级数据证**，不是代码直觉——须证这些边界细胞确实大量落进 Observation、确实是 CNV+ 假阳、加 bridge 后下降且不伤 spike-in |
| "激活程序永远只能 refute" | **默认 refute**（locus-masking 理由强），但**留口**：逐状态用数据复核，不写成永久定律 |

---

## 0. 脊柱：bias-variance（保留，这点对）

理想 per-cell reference 回答"如果这个细胞是二倍体，它该长什么样"。所以在**会移动二倍体基线的轴**上匹配、
其余轴池化。这是 bias-variance：粗全局 pooled ref = 高偏差（实测假阳）；无限细分 = 高方差 + 掩盖真 CNV +
（已证）某些样本反弹。**正解 = 在最移动基线的轴上匹配，其余池化——不是"什么都分层"。**

判据（什么倾向进 reference、什么倾向留 refute）——**是倾向，不是定律**：

| 偏离来源 | 倾向 | 关键约束 |
|---|---|---|
| 技术失配（平台/芯片/深度）| reference ✅**已实测**（2.23×，深度 60%+平台 40%，零真阳损失）| 见 §2.1 |
| 完整性缺口：跨谱系细胞、稀有**细胞类型** | reference（待 Phase B/C 验证）| 见 §3、§4 |
| 激活**程序**（IFN/inflammasome）| 默认 refute | locus-masking，见 §0.1 |

### 0.1 为什么激活程序*默认* refute（仍是强论据，但不写成永久定律）

ISG/inflammasome 基因成簇在 chr19/chr1q21/chr12q24。把强激活细胞放进 reference 会在这些区段抬高二倍体基线
——正是需检测真扩增处 → **吸收 IFN 假阳 = 同 locus 制造假阴**。refute 是外科手术（signature+谱系确认才 fire），
ref 吸收是粗暴基线平移。**故默认 refute；但若某激活态有数据证明"放进 ref 不掩盖该 locus 真 CNV"，可逐案复核。**

---

## 1. 第零步：confirmed-diploid 基础池（用户 req 5，非循环）——多模态、coverage-gated

任何 reference 组都从这个池取细胞。判据**必须非循环**（不得用旧 ref 的 expression CNV_Z），且**多模态、不靠单一证据**：

- **等位/BAF**：仅在 **coverage-gated（het-SNP 深度足够）**时作二倍体 veto；**p_cnv=NA / Not_Evaluated ≠ 阴性**
  （scRNA BAF 稀疏，"没看到失衡" ≠ "二倍体"）。
- **多 donor 复现**：同状态跨多个独立健康 donor 出现。
- **hard tumor marker 阴性**。
- **跨平台复现**：只用于排除"单平台噪声"，**不作非恶性证据**（癌系/瘤态也可能跨平台一致）。

→ 二倍体证据应落成一张**coverage-gated 表**（每细胞：BAF 是否 evaluable、imbalance 与否、donor 复现数、
hard-marker、跨平台），而不是拿 p_cnv NA 当阴性。

---

## 2. 技术分层（用户 req 1、2）：✅ 已实测验证（深度优先 + 平台分层净正）

> 这层的动机是修我们实测的 in-sample↔pooled 偏移（本质技术失配）。**但它不是 free win**：
> internal/stratified ref 实测能整体降 artifact，**却让 WBC-20250821-3 反弹 5×**。所以**先 probe、三方监控**
> （健康 FP / spike-in recall / patient CNV+），不是直接上线。

### 2.0 前置：当前 ref 没有 platform/chip provenance（落地第一步）

`pooled_wbc_annot.csv` 只有 barcode/orig_bc/group/**source_sid**；`build_params.yaml` 只有 lymph_only + 阈值
——**没有 platform/chip/cohort-role**。所以**第一步不是建 {平台}×{芯片}×{组} ref**，而是：

1. 由 `source_sid` join provenance snapshot（有 chip/platform/来源）→ 补一张 **platform × chip × group ×
   n_cells × n_donor** 表；
2. 看哪些格子真被填满、哪些为空/不足，**再**决定怎么分层。

### 2.1 平台分层（达普 droplet vs 新格元 microwell）——✅ 已实测验证（2026-06-04）

> **跨平台偏移实验**（`scripts/audit/xplatform_offset_*`，8 健康配对 microwell 测样,leave-one-donor-out,
> 真 InferCNV,结果 `_xplatform_offset/batch8/`）：同一批细胞对 A 同平台(microwell 健康) / B 跨平台(droplet 健康) /
> C 深度匹配(droplet↓到测样深度) 三参照打分。**8/8 donor 方向完全一致(B>C>A)**：
> - **跨平台参照让健康假阳 2.23×**（A=15644 → B=34882 / 101741 细胞）；
> - **深度占 60%**（B−C，深度归一化便宜地拿走六成）；
> - **平台生物学占 40%**（C−A，深度匹配后仍 1.50×）；
> - **零真阳损失**：spike-in 120 个癌细胞三臂 120/120 全保住（癌 CNV 太强,换哪个 WBC 参照都检出）。
> - 全是 `Expression_Only_CNV` —— **这是 InferCNV 表达轴现象**；Numbat BAF 半边 reference-light,跨平台稳。
>
> **杠杆优先级（实测定）**：① **深度归一化先做**（便宜、不需新 ref 架构；离线归因 ~60% 深度份额,但 in-pipeline
> 实装稳拿 ~41%,§2.3a）；② **平台匹配 ref 再做**（拿剩下的平台生物学份额、更贵）。⚠️ 这里的"平台匹配 ref"指**同平台外部 donor ref**（本实验用的就是它,8/8 净正、无反弹）；
> **不是纯 internal ref**——后者有文档化反弹（`infercnv_reference_mismatch_probe_20260519` WBC-20250821-3 70→346）。
> **量化了生产问题**：当前 pooled ref 多为 droplet,**microwell 患者样本被多算 ~2.2× 健康假阳**。

- 深度失配是偏移的**主**来源(实测 60%)；"一个 reference 内不混平台"已验证能降偏移。
- **达普中性粒**：**已验证 + 实测，关键变量是芯片**（`scripts/audit/pooled_ref_provenance_table.R`，
  platform×chip×group 表）：
  - 达普 **标准芯片（S5/Q6/ficoll）健康 WBC → 中性粒个位数**（WBC-20250616-2/-4=1/6、20251203-1=3、
    20251204-1=2…）= 用户前提成立，达普自然测不出中性粒。
  - 达普 **Q115（大细胞分选）→ 强制富集出成百中性粒**（RM260318-1=336、RM260324-1=251…，占该样本 ref 50–65%）。
    Q115 大细胞分选**就是用户说的"特别强制"机制**——逼出 size-selected 中性粒（且 Q115 分不出淋巴）。
  - ⚠️ 含义：reference 必须**按 platform × chip** 而非只按平台分。"达普无中性粒"成立于**达普×标准芯片**；
    达普×Q115 的中性粒是**强制分选、size-biased** 的，是否该进"正常中性粒基线"存疑，须单独判。
  - 覆盖率：本次解析 62% cells（38% 多为不在 snapshot 的患者 CTC 样本）→ 完整归因待补 snapshot/config。
- 达普更深 → **可能**解析更细亚群（待验证）。

### 2.2 芯片分层（Q6 vs Q115）——较稳的部分

- Q6 能分所有白细胞；Q115 只分大细胞、**淋巴分不出** → Q115 淋巴 reference 不可信（与现有 lymph_only_samples
  逻辑一致，build_params 已列 Q115/淋巴受限样本）。
- 落地：Q115 样本的淋巴 CNV 判定**降级**（不出 或 借 Q6 淋巴 ref 并标记跨芯片失配）。**网格诚实稀疏，不假装填满。**

### 2.3 深度归一化具体方案（原始设计——**实装契约以 §2.3a 为准**）

> ⚠️ **本节是实装前的原始设计稿。实际落地见 §2.3a**：只下采样**比测样深的 ref 细胞**、**test 永不动**、
> target=**测样 full-UMI 中位**、in-pipeline 稳拿 **~41%（不是 60%）**。下文残留的旧措辞（"拿 60%"/"ref 与
> test 都做"/"target=min(...)"）已被 §2.3a 取代，**勿当产线契约**。

**机理**：InferCNV 已做逐细胞总量归一化（step 03），但**修不了深度造成的 dropout/检出差异**——深细胞检出
更多基因、浅细胞更多零。参照(深)与测样(浅)的逐基因均值因此系统性偏移，按染色体平滑后变假 CNV。**把参照
下采样到测样深度，让两者 dropout 结构可比**。⚠️ 离线 8/8 donor 把 ~60% 跨平台惩罚归给深度，但 **in-pipeline
这杠杆稳拿的是 ~41%**（§2.3a；60% 是离线归因上限/未解 gap，非产线承诺）。

**做法（下采样——实验已验证的机制）**：
- **位置**：`R/05_run_infercnv.R` 参照注入后（L100 cbind 之后）、`CreateInfercnvObject` 之前。
- **目标深度**（旧设计 = `min(median(测样), median(参照))`；**实装改为测样 full-UMI 中位**，§2.3a）。
- **下采样**（旧设计写 "ref 与 test 都做"；**实装只下采样比测样深的 ref 细胞、test 永不动**——实测下采样 test
  会加噪抵消收益，§2.3a）。`set.seed(config$seed)` 保确定性。
- **配置**：`thresholds.infercnv.depth_match: true` + `depth_match_target: test_median | <fixed>`。

**为什么现在就值得做（不依赖平台分层、不依赖那三张表）**：当前生产 pooled ref 是**混合深度**（droplet 深 +
microwell/patient 浅）。对任意测样，把混合 ref 下采样到测样深度**立刻** recover 一块假阳，**不需要新 ref 架构**。
这就是"先做深度"的具体落地（in-pipeline 稳拿 ~41%，§2.3a；60% 是离线归因上限）。

**与平台分层的关系（别重复劳动）**：
- 用**同平台 ref** → 深度天然可比 → 深度归一化基本冗余（留作安全网无害）；
- 用**混合/跨平台 ref（现状）** → 深度归一化 in-pipeline 拿 ~41%（离线归因 60%），**平台生物学那块仍需平台分层**。
- 故 **深度归一化 = 现状混合 ref 的即时便宜修复 + 平台分层下的安全网**。

**风险 / caveat**：
1. **方向不对称**：测样比 ref 深时（深 droplet 测样 vs 浅 microwell ref），没法把 ref 上采样 → 只能下采样测样
   （掉测样灵敏度）或跳过。平台分层后此情形少。
2. 下采样 ref 损失些信号，但 ref 是多细胞聚合、均值仍稳，低风险。
3. **必须验真阳**：深度匹配 ref 须保住 spike-in recall（实验已示 C 臂癌细胞 120/120，但生产上线前按标准三方
   gate 再验：健康 FP↓ / spike-in recall 不掉 / patient CNV+ 可解释）。
4. 只修**表达轴（InferCNV）**；Numbat BAF 本就跨平台稳，不需要（实验里 Numbat 全程未出数=无影响）。
5. **进阶替代（未验证）**：不下采样，改解析式校正逐基因均值的 detection-rate 差异——不丢数据但复杂，作未来
   refine；先用下采样（已验证）。

### 2.3a 实装状态（2026-06-05）：✅ 已实装，安全拿 ~41%（不是 60%）

- **已实装**：`R/05_run_infercnv.R` 加 `infercnv.depth_match`（默认 off，probe 开）。用**全 UMI 总量（mask 前）**
  算 target=测样全 UMI 中位 + binomial-thin 概率，**只下采样比测样深的 ref 细胞、test 不碰**，按样本自动通用。
  暂存 `full_tot_sample`/`full_tot_pooled`。
- **验证**（RM260318-2 + 跨平台 droplet ref）：FP 2570 → **1826**，稳拿跨平台惩罚的 **~41%**，TP 安全。
- ⚠️ **"拉满到 60%" 没做到，且不该硬追**：honest 按样本 target（=测样自己的深度，masked 或 full-UMI 都一样）
  只拿 ~41%（1820/1826）；扫描显示**更低 target（低于测样深度）能拿更多**（2200→1612），但那是**过度下采样**
  ——把 ref 压得比测样还浅、靠"搞噪 ref"压 FP，**sample-specific（对浅样本变欠匹配）+ 有 TP 风险，不通用，不采纳**。
  离线 8 对实验的 60% 用 honest target 拿到了，但 in-R 复现不出，**gap 根因未查清**（不是 count 空间——full-UMI
  修复无改善；疑似 rmultinom vs rbinom 或 InferCNV 子聚类 run 变异）。**结论：接受 ~41% 安全收益；剩余深度 +
  40% 平台生物学交给平台分层 ref。** 教训：别把"调一次参就拉满"当然——实测打脸，over-tuning 是过度下采样陷阱。

---

## 3. 生物流形分区（用户 req 3）：marker-set 代数，需 Phase B/C，且 marker 不免疫于 CNV

### 3.1 marker-set 比全表达相似度受控，但**不免疫于 CNV**

用 **marker-set** 而非全表达最近邻定义分区，确实**更受控**（全表达 NN 会把基线拉向肿瘤=掩盖陷阱）。**但 marker
基因本身有染色体位置**（FCGR3A chr1、MS4A7/MS4A1/CD3D/E chr11、KLRF1/LYZ chr12、NKG7/CD79A chr19）——它们
照样可能落进 CNV / ambient / 高表达簇区。**故 marker panel 必须屏蔽高风险 locus 或配负控**，不能假设安全。

### 3.2 集合代数构造（用户核心想法，作假设）

对每个亚群从 confirmed-diploid 池定义典型 marker 集，算 private / pairwise-shared / triple-shared，据此分区：
private 占优→纯谱系组；shared 占优无强 private→**跨谱系候选组**（NK∩ncMono、NK∩T-cytotoxic、Mono∩cDC2、
ncMono∩DC、B→Plasma 过渡）。这些边界正是你们 config 注释点名的陷阱。

### 3.3 "bridge 缺口由 anti-evidence 造"——是假设，须细胞级数据证

机制（`NK−0.6×ncMono−0.8×Tcell` 把居中细胞压进 Observation→出 ref→判 CNV+）**plausible，但目前只是代码直觉**。
落地前必须用实际细胞证明：① 这些 NK/ncMono/T 边界细胞**确实大量落进 Observation**；② 它们**确实是 CNV+ 假阳**；
③ 加入对应 bridge 组后假阳**下降且不伤 spike-in**。否则只是一个故事。（注：我先前那次 identity-margin 跨谱系
试测**无效**，说明这正需要更好的证据，不是已证。）

### 3.4 组合爆炸是真约束

8 谱系→28 pairwise、56 triple ×2 平台 ×2 芯片，不可能每个都建（Numbat ~50/组、InferCNV ~10/组）。
**只建被填满的区域；硬 min-cell 下限；细胞不足时沿"最不移动基线的轴"池化。**

---

## 4. 用户 req 4 拆成两半（保留，这点对）

- 稀有细胞**类型**（嗜酸/嗜碱粒、plasmablast——过敏/炎症扩增的**真谱系**）→ 倾向 **reference**（完整性缺口）。
- 激活**程序**（IFN/inflammasome 瞬态程序）→ **默认 refute**（§0.1），逐状态留数据复核口，不写成永久定律。

---

## 5. 安全网：BAF 作正交仲裁——但 coverage-gated

完整表达 ref + **BAF/等位通道（reference-light）仲裁真 CNV**。但 BAF **只在覆盖足够时**可信，**缺失不能当阴性**
（§1）。这也是激活程序默认留 refute 的原因：吸进表达基线会掩盖 chr19/1/12 的表达信号，而 BAF 稀疏不一定能救。

---

## 6. 唯一真正未决、只能靠实验回答的事（保留）

对每一个**候选跨谱系组 / 新增稀有类型组 / 技术分层方案**：

> **加上它/换成它，能否降低健康假阳，且不掩盖 spike-in 真阳、不让 patient CNV+ 大规模丢失？**

只能靠 **Phase B/C 重打分三方 diff**（健康 FP / spike-in recall / patient CNV+）。本文**提出**这些方案，
**不能证明**它们有用；每个都是可证伪假设，且已有反例（WBC-20250821-3 反弹）说明必须逐样本监控。

---

## 7. 下一步：先补三张表，再谈建 ref

1. **provenance 表**：`source_sid` join snapshot → platform × chip × group × n_cells × n_donor。
   （没有它，平台/芯片分层无从谈起。）
2. **coverage-gated 二倍体证据表**：每细胞 BAF evaluable / imbalance / donor 复现数 / hard-marker / 跨平台
   ——**不拿 p_cnv NA 当阴性**。
3. **internal/stratified ref probe 三方 delta 表**：健康 FP、spike-in recall、patient CNV+ 的 delta，
   逐样本（含 WBC-20250821-3 这类已知反弹样本）。

## 8. 分层（按置信度，评审后）

| 组件 | 置信度 | 行动 |
|---|---|---|
| bias-variance 框架；type vs program 拆分；逐组 Phase B/C diff | **方向稳** | 作设计原则保留 |
| confirmed-diploid 基础（多模态、coverage-gated、非循环）| 现可建，但须按 §1 严格做 | 第零步 |
| provenance / coverage-gated 二倍体 / probe-delta **三张表** | 现可做 | **真正的第一步** |
| **深度归一化**（跨平台偏移的 60%）| ✅ **已实测、最高 ROI** | **现可起设计** —— InferCNV 表达基线按测样深度归一化，不需新 ref 架构 |
| 平台匹配 ref（同平台外部 donor，剩 40%）| ✅ **已实测净正、无反弹** | 深度归一化之后做；用同平台外部 donor，**非纯 internal**（internal 有反弹反例）|
| 跨谱系 marker-set 区组 | 假设，需细胞级证据 + Phase B/C | marker 须屏蔽高风险 locus |
| 激活程序 | 默认 refute | 逐状态留复核口 |

**一句话（2026-06-04 更新）**：技术分层那一层**已从"假设"升级为"实测验证"**——跨平台 ref 抬高 InferCNV 健康假阳
2.23×(8/8 donor 一致、零真阳损失)，**深度占 60%(先做、便宜)、平台占 40%(再做、用同平台外部 donor ref)**。
注意区分：**同平台外部 donor ref = 净正(本实验)**；**纯 internal ref = 有反弹**（WBC-20250821-3 5×）——两者不是一回事。
跨谱系组与激活程序归属仍需 Phase B/C 实测。confirmed-diploid 基础 + 三张表仍是动手前的第零/第一步。
