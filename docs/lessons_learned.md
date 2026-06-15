# Lessons Learned — 项目教训沉淀

> **性质**：跨项目方法论文档。收录已经发生过的判断失误案例 + 抽象出来的通用戒律。
> **目标读者**：未来做 detector 设计、benchmark 验收、可行性评估的工程师 / AI agent。
> **使用方式**：每次新增 detector 或大型评估前先读 §0 戒律清单。新教训积累后追加 §case-study，并把可迁移的 rule 抽到 §0。
> **维护节奏**：每个 SUNSET / 大型判断翻车后必须追加一节。

---

## 0. 戒律清单（核心方法论沉淀）

按"踩坑代价"排序，越靠前的代价越大。

### 0.1 不要用单样本下 SUNSET / GO-NO-GO 结论

**规则**：任何会让一整条研究路径关闭的判断（SUNSET、"该方法物理不可行"、"该 detector 不适用"），必须基于至少 **3 个样本 × 2 个平台** 的实测数据。

**为什么**：本项目有 dapu / singleron / xingeyuan_v3 三平台 × 健康捐献者 / 患者样本两个维度。任一维度上的单样本都可能是 outlier。

**触发条件**：当你准备写 "X 不可行 → SUNSET" 时，先问自己 "我有几个样本的数据？"。
- 1 个样本 → 必须扩到至少 3 个再下结论
- 2 个样本相同平台 → 必须再加 1 个不同平台样本
- 3+ 个样本跨平台一致失败 → 可以 SUNSET

**真实代价案例**：
- TRUST4 SUNSET (2026-05-24)：第一轮用 1 个样本（RM260316-1）判定 SUNSET，理由是 "3' chemistry 物理封死 V-J reads"。多样本扩测后发现 RM260316-1 是 T-recovery 低的 outlier（145 vs 标准 500 T cells），其他 6 个样本都能给 110-180 in-frame CDR3。**SUNSET 结论本身没错，但失败机制被错判**，原因和补救方向都被误导。详见 [§5.2](#52-trust4-sunset-2026-05-24) 案例。

### 0.2 Per-cell 测试必带 Ref_Monocyte 对照量化 ambient 污染

**规则**：任何 single-cell 维度的 detector / 评估测试，必须同时取 Ref_Monocyte（或类似的 "明确不应该出现该信号" 的对照）barcode 群体，量化 ambient 假阳性率。

**为什么**：droplet / microwell 3' chemistry 的 ambient mRNA 污染是结构性的。高表达基因（特别是 B 细胞 BCR 的 IGK 轻链）会漏入所有 cell barcode。仅看 T_Cell vs. CTC candidate 的对比无法分清 "信号" 与 "污染基线"。

**判断准则**：
- 若 sensitivity (target_class) ≈ FPR (Mono control) → 你看到的不是信号，是污染
- 若 sensitivity > 5× FPR → 有真信号，可量化其特异性
- 若 sensitivity < 2× FPR → 信号被 ambient 噪声淹没

**真实代价案例**：
- TRUST4 第三轮 per-cell `--barcode CB` 测试如果没带 Ref_Monocyte 对照，会看到 "T_Cell 31% 检出率" 误以为有用。带了 Mono 对照后才看到 **Mono 也有 36% 检出率** → 整个信号是 ambient B-BCR 污染。详见 [§5.2](#52-trust4-sunset-2026-05-24)。

### 0.3 CSV 字段引号格式跨样本可能不一致 — awk 必须双向兼容

**规则**：项目内不同样本的 metadata CSV 可能由不同 R/Python 脚本生成，引号策略不同。任何提取脚本必须假设字段可能加引号也可能不加。

**模板**：
```bash
# 不要这样：
awk -F, 'NR>1 && $2=="Ref_T_Cell"{print $1}' meta.csv  # ❌ quoted 时静默失败

# 要这样：
awk -F, 'NR>1{gsub(/"/,"",$1); gsub(/"/,"",$2); if($2=="Ref_T_Cell") print $1}' meta.csv  # ✓ 双向兼容
```

**为什么静默失败更危险**：脚本不报错，只是返回 0 个 barcode → 下游 BAM subset 出空 BAM → TRUST4 跑出全 0 → 你以为是平台失败，实际是 awk bug。

**触发条件**：写任何 CSV 提取 awk 时检查至少 2 个不同来源样本的 CSV head，确认引号一致性。不一致就用 gsub 模板。

### 0.4 第一直觉的失败机制可能错 — 数据反例出现要敢推翻自己

**规则**：当你已经下了 "X 不可行因为 Y" 的判断，后续如果出现 not-Y 的数据，**必须主动重新审视 Y 假设是否成立**，不能用 "可能是 noise" / "outlier" 直接驳回反例数据。

**实操**：每次发现反例就调用 advisor 一次，把已经收集的证据 + 反例并列让它独立评估。

**真实代价案例**：
- TRUST4 SUNSET 翻车（2026-05-24）：第一轮判 "3' chemistry 物理封死 V-J reads"，第二轮多样本数据出现 110-180 CDR3 反例，需要用户主动要求 "测更多样本" 才发现问题。advisor 在第一轮就提示要做 pooled-T 测试区分单细胞稀疏 vs 平台不兼容，但没扩展到多样本 → 整个失败机制被错认。

### 0.5 加入新指标时同时跑老 benchmark — 不放过 ROI 估算

**规则**：任何新加 detector / 输出列，正式集成前要回答：
1. 它对现有 anti-evidence 体系有多少**增量信息**（vs. 现有矩阵层 AUCell / CNV / WBC similarity）？
2. 它的 sensitivity × specificity 在标准 6/6 benchmark 上表现如何？
3. 它的 operational ROI（命中的真实 candidate 数 / 月）是多少？

**为什么**：splice ambient / TRUST4 的失败教训都指向同一点 —— 我们花了大量工时跑技术细节，但最初没仔细估算 "如果工作了，它能解决项目当前最痛的多少？"。如果 ROI estimate 是 "每月命中 1 个新 candidate"，那再 elegant 的方法都不值得集成。

### 0.6 候选 — 3' chemistry × 位点覆盖性必须用 GTF cumulative exonic distance 算

**规则**：任何依赖 specific 基因组位点 read coverage 的工具（cellsnp-lite / 类似 mutation calling），feasibility 评估前必须用 GENCODE GTF 算 **cumulative exonic distance to polyA**，不能用基因组距离 / exon 编号粗估。

**触发条件**：动手装工具前，先做位点距离审计。可参考 `/path/to/scRNA-results/_cellsnp_audit/compute_polyA_distance.py`。

**为什么**：a priori 估算大多严重错误。case study 里 EGFR L858R 我猜 "exon 21 of 28，~600 bp"，实际是 7071 bp（误差 11.8×）。原因：3' UTR 长度 + 中间 exons 累加。光看 exon 编号或 codon CDS 位置完全没用。

**真实代价案例**：[§5.3 cellsnp-lite 案例](#53-cellsnp-lite--癌种-hot-spot-panel-no-go-2026-05-24)。

### 0.7 候选 — Mutation detection 失败 + ground truth + 充分 coverage → 先考虑 biology 不是工具

**规则**：当 mutation detection 失败（0 mutant reads）但满足以下条件，**先考虑 biological divergence 而不是工具问题**：
1. Ground truth 已知（如 tissue NGS 报告）
2. Coverage 充分（≥10 effective base reads at the position）
3. 位点不在 splice junction（base reads / 总 depth > 50%）

**为什么**：传统直觉是 "tool 不工作"。但这次 cellsnp 评估意外揭示了一个潜在临床信号 —— tissue biopsy 和 circulating tumor 可能来自不同 subclone。如果 stick to "tool failure" 解释，会错过真实 biology。**§0.1 多样本戒律的真实价值不仅是 avoid false negative verdict，也是 capture incidental findings**。

**重要警告**：仅当满足条件 3（位点不在 splice junction）时才适用。若 base reads / 总 depth < 30%，position 本身就 unfindable，不能区分 biology vs tool。见 §0.8。

**真实代价案例**：
- 正例：[§5.3](#53-cellsnp-lite--癌种-hot-spot-panel-no-go-2026-05-24) — EGFR L858R 在 CTC-20260101-1 上 39 base reads / 0 mutant，提示 tissue-CTC divergence
- 反例：[§5.4](#54-spike-in-validation-failure-2026-05-24) — TP53 R175H / KRAS G12 表面 depth 高，但实际 100% intron skip，不满足条件 3，所以 0 mutant 不能 conclude 任何东西

### 0.8 候选 — 任何 mutation calling 位点必须先验证 position visibility（base reads vs intron skip 比例）

**规则**：在任何位点做 mutation calling 前，必须用 `samtools mpileup` 先看该位点的 **base reads / intron skip 比例**。规则：
- base / 总 depth > 70% → position visible，可做 mutation calling
- 30-70% → marginal，需要更多 reads
- < 30% → position **invisible**（剪接位点 artifact / 替代剪接），任何 0 mutant 结论都是 garbage

**触发条件**：cellsnp-lite / 任何基于 mpileup 的 mutation calling 工具，feasibility check 必做一步。

**为什么**：mRNA distance to polyA 只告诉你 read **能不能落到附近**，不告诉你 **bases 在不在这个具体位置**。3' chemistry 数据上很多 hot-spots 是 splice junction / 替代剪接位点，**所有 reads 用 N (intron skip) CIGAR 跨过该位点**，看起来 depth 高但 base reads = 0。`samtools mpileup` 输出的 `<>` 字符是这个信号。

**真实代价案例**：[§5.4 spike-in validation](#54-spike-in-validation-failure-2026-05-24) — 同一 KRAS G12 codon 在 3 个 spike-in 样本（SK-BR-3 / SW620 / A549）上都 100% intron skip，**完全不可测**。TP53 R175H 在 SK-BR-3 上 42/42 intron / 0 base 但在 A549 上 11/54 base reads — **同位点跨样本不一致**。

**实操命令模板**：
```python
def parse_pileup_bases(bases_str, alt_base):
    """Returns (intron_skip, ref, alt, other) counts."""
    intron = ref = alt = other = 0
    i = 0
    while i < len(bases_str):
        c = bases_str[i]
        if c == '^': i += 2; continue
        if c == '$': i += 1; continue
        if c in '+-':  # indel
            i += 1; n = ''
            while i < len(bases_str) and bases_str[i].isdigit(): n += bases_str[i]; i += 1
            i += int(n) if n else 0
            continue
        if c in '<>': intron += 1
        elif c in '.,': ref += 1
        elif c.upper() == alt_base: alt += 1
        elif c.upper() in 'ACGTN*': other += 1
        i += 1
    return intron, ref, alt, other
# Pre-check: position visibility = (ref+alt+other) / (intron+ref+alt+other)
```

### 0.10 候选 — PDF / 报告类 refactor 必须查 PDF 页数，不能仅靠 CSV golden

**规则**：当 refactor 触及 PDF 报告（build_report_pdf 拆页 / report layout 改动 / 等等），必须在每个 commit 后跑 `pdfinfo` 检查 PDF 页数与 baseline 一致。CSV 写入发生在 `build_report_pdf` 调用之前，PDF 静默丢页 golden 6/6 不会触发。

**为什么**：Step 7 page3_4_phenotype 抽出时漏带 `hallmark_desc` 常量（原定义在 build.R Page 2 Hallmarks 块），函数 scope 隔离后 `object not found` 抛错。错误中断 `build_report_pdf` 后续 print() 调用 → PDF 从 11 页降为 4 页。但 golden 6/6 PASS（因为 cls 已经写到 CSV，refactor 只影响 PDF render）。差点把"5 个 page extract 加 1 个 phenotype extract"的 commit 推到 master。

**实操**：
```bash
# After each refactor commit:
for sid in <golden 6 samples>; do
  latest=$(ls -t /path/to/scRNA-results/$sid/reports/*.pdf | head -1)
  pages=$(pdfinfo $latest | awk '/Pages:/{print $2}')
  # baseline expected: ~11 for tumor-rich samples, ~4-9 for healthy/empty
  echo "$sid $pages pages"
done
```

页数变小 ≥3 几乎一定是 refactor bug；变大才需要看是否有意添加。

### 0.9 候选 — 矩阵层 detector stack 已是强 baseline，新方向必须先 ROI redundancy check

**规则**：在本项目动手任何新 detector 前，必须先用现有矩阵层 stack（12 hallmark + 三源 CNV + WBC similarity + AUCell pan-leukocyte）算 ConfCNV vs Ref_Monocyte 的 baseline discrimination AUC。然后估算新 detector 能带的 marginal AUC gain。

**判断准则**：
- Baseline AUC < 0.85 → 新 detector 有真实空间，可以尝试（rare on this project）
- Baseline AUC 0.85-0.95 → 新 detector 需提供 ≥3% marginal gain 才值得
- Baseline AUC > 0.95 → 新 detector 必须提供 ≥1% gain on **at least 2 different sample types**（不只 healthy donor FP-CNV）
- Marginal gain < 0.5% → 直接 SUNSET，不要尝试集成

**为什么**：项目已积累的矩阵层 stack 极强（WBC-20250821-3 上 hallmark glycolysis 单指标 AUC=0.989）。每个新 BAM 层 detector 都有 hidden cost（工程时间、维护负担、benchmark 复杂度），如果只是提供 +0.5% AUC，整合不划算。

**实操**：从现有 `{sid}_Verified_Rare_Cells_R.csv` 拿 hallmark 分数 + 现有 `_final_malignant_barcodes.csv` 拿 ConfCNV 标签 + `_infercnv_metadata.csv` 拿 Mono 标签 → sklearn 跑 ROC AUC，30 分钟内有答案。

**真实代价案例**：[§5.5 batch SUNSET (Sierra/scTE redundancy)](#55-sierra--virome--scte-三方向-batch-sunset--bam-层-forensic-mining-整体关闭-2026-05-24)。这条戒律救场了 ~10-15h 工程投资。

### 0.14 候选 — Track B (lineage / SV readout) 必须先做 data-substrate sufficiency check

**规则**：任何 Track B 方向（不能用 §0.9 AUC gate 评估的 lineage / 结构变异 readout）在做 specificity test 之前，必须先验证数据 substrate 是否充分：
- mtDNA heteroplasmy：per-cell × per-position chrM depth 在 13 个 mt-mRNA 3' end 区域必须 ≥200x（mgatk 阈值）
- XCI on cellsnp pileup：per-cell chrX het SNP 数（DP≥1）必须 ≥5；het SNP 在 panel 中（pop_DP≥100, 0.2<AF<0.8）必须 ≥几百
- ecDNA back-splice：per-sample back-splice cluster count 分布跨样本必须在 10× 内，否则绝对 read count 阈值无效

**为什么**：Track B 方向的成功标准是 direction-specific 的（mtDNA shared SNV count、XCI AF entropy、ecDNA reads count vs healthy bg），但这些 metric 都假设 substrate 数据存在。Substrate failure 会被误判为 biology failure，导致错误的 SUNSET 解读（"该信号不存在"而不是"该数据测不出该信号"）。

**真实代价案例**：
- mtDNA 2026-05-26：3 个跨平台样本 per-cell 3' end depth 1.6-18.2x → substrate insufficient，但容易误读为"mtDNA heteroplasmy 在 CTC 上不存在"
- XCI 2026-05-26：1000G phasing panel 在 chrX 上只给 124/253k SNPs 有 pop_DP≥100，per-cell 中位 1-4 SNPs → substrate insufficient

详见 [§5.9 BAM dark matter 5-direction revisit 全 SUNSET](#59-bam-dark-matter-5-direction-revisit-2026-05-26)。

### 0.15 候选 — Spike-in 样本是 ecDNA / fusion / mutation caller 的强 ground truth，但 cell line 选择要慎重

**规则**：任何位点型 / 结构变异 caller 必须把 spike-in 样本作为 explicit ground-truth 测试。**首选简洁、染色体结构 well-characterized 的 cell line**：

| Cell line | 应检出 | 不应检出 | 适用 |
|---|---|---|---|
| **A549** | KRAS G12S | ERBB2 / CDK4 / MDM2 amp | ecDNA / fusion FP test |
| **SK-BR-3** | ERBB2 amp | KRAS | ERBB2 amp validation |
| **SW620** | KRAS G12V, TP53 R273H, APC trunc | — | mutation panel validation |
| **MDA-MB-231** | KRAS G13D, TP53 R280K | — | mutation panel validation |

**避免作为 ecDNA / structural variant ground truth**：
- **HeLa**: HPV+ 病毒整合 + 染色体复杂 + 多年传代 drift → spike 检测到 fusion / back-splice / chimeric reads 不能区分"方法假阳性"和"HeLa-specific 真生物学"

任何 caller 在 spike 上的 false positive rate 必须接近 0%。

**真实代价案例**：2026-05-26 ecDNA back-splice SUNSET 的 #1 决定性证据是 **A549 spike (KRAS-only) "检出" ERBB2 + CDK4 + MDM2 三个不相关 driver**。如果只用 HeLa（含 HPV 整合）作 negative control，结论可能被混淆。

### 0.16 候选 — Cross-sample 比较 caller 必须先看 per-sample noise 分布

**规则**：任何 cross-sample 比较的 caller（fusion / chimeric / back-splice / TE expression / mutation），cohort-level 跑完后必须先看 per-sample noise (raw call count) 分布：
- 跨样本 noise 跨度 < 10× → 绝对 read count 阈值可用
- 跨度 10-100× → 需 sample-normalized 阈值（per-sample background rate × N）
- 跨度 > 100× → 单看绝对值的任何 conclusion 都是 garbage，必须 sample-noise 归一化

**为什么**：高 noise 样本会在任何位点 caller 里堆积 false positive。本次 ecDNA back-splice per-sample cluster count 跨 800x（230 → 187k），WBC_20250305_Ficol 单样本 187k clusters 中很大部分是 sample-level technical noise。同样的，TRUST4 ambient B-BCR 的 per-cell call rate 也跨样本变化大（§5.2）。

**触发条件**：写新 cross-sample caller 时，第一步永远是 dump 每样本 raw call count + sort + 看分布。

**真实代价案例**：
- [§5.9 BAM dark matter 5-direction revisit](#59-bam-dark-matter-5-direction-revisit-2026-05-26)：ecDNA back-splice 800x noise variation 直接 invalidate 绝对 threshold
- **应用警告 → 已验证 (2026-05-28, A.1)**：该戒律对 **现有 Phase 2 fusion caller** 检验完成（`docs/archive/improvement/implemented/phase2_fusion_per_sample_noise_check_results_20260528.md`）。结论:noise 混杂在 **raw `>=3 reads` gate** 上确实存在(rho≈+0.23 vs 全基因组 chimeric 负荷 / 测序深度,p<0.05),但已合并的三个位置级过滤(§3.1 UMI / §3.2 BCR panel / §3.3 repeat)把它完全吸收 —— filtered passing-fusion 数在 78/79 样本上为 0(只剩已验证的 CD74-ROS1),与任何 noise proxy 不相关,无需叠加 sample-normalized 阈值。
- **方法论补充**:噪声跨度要看 **caller 实际消费的 metric**,不能用代理。本例全基因组 back-splice cluster 跨 812×,但 panel-region noise (`in_panel_reads`) 只跨 103×;back-splice 噪声冠军 `WBC_20250305_Ficol` 反而是 panel noise 最低之一。用错 metric 会把 103× 误读成 800×。

### 0.11 候选 — Fusion caller 任何候选必须先过 healthy-control 黑名单 + 低复杂度过滤

**规则**：基于 chimeric junction 的 fusion detection，**clustered breakpoint ≥3 reads 这个 threshold 远远不够特异性**。任何候选必须满足：
1. **不在 healthy WBC blacklist 中**：先对 ≥3 个独立 healthy WBC 样本跑 chimeric，把所有 clustered breakpoint 收集为黑名单
2. **断点附近不是低复杂度序列**：用 `samtools faidx` 取 ±20bp，检查 polyA/polyT/repeat content
3. **跨样本同一断点 reads 数稳定** → artifact；**真融合**通常单样本特异

**为什么**：2026-05-25 跑 89-sample chimeric audit，发现 4/4 健康 WBC 在完全相同的 EML4-ALK 断点 (chr2:42350510↔chr2:29452360) 都有 7-11 reads。验证：
- ALK 端 chr2:29452360 FASTA = `TTTTTTTTTTTT...` — **12 个连续 T (polyT tract)**
- 同一条 read 被 STAR 报告为同时 chimeric 到 chr1/chr4/chr16 等多个染色体 → multi-mapping artifact
- EML4 / ALK 都在 chr2 同条染色体，~12 Mb 内，有 paralog 序列

BCR-ABL1 健康 WBC 假阳性也 100% 落在 SINE/Alu repeat 或 polyA 尾巴附近。

**实操命令**：
```python
# Build healthy blacklist
for hwbc in healthy_samples:
    for line in chimeric.out.junction:
        clust[(cA, pA//10*10, cB, pB//10*10)] += 1
    BLACKLIST.update(k for k, v in clust.items() if v >= 3)

# Filter candidates
patient_calls = [c for c in candidates if (c['cA'], c['pA']//10*10, c['cB'], c['pB']//10*10) not in BLACKLIST]
```

**真实代价案例**：[§5.7 fusion caller 健康对照黑名单发现 (2026-05-25)](#57-fusion-caller-healthy-control-blacklist-2026-05-25)。CTC-20260101 CD74-ROS1 是 1 个真融合，但 healthy WBC 中 6+ 假阳性会污染任何不带黑名单的 caller。

**进一步发现（同日 89-sample batch 后）**：polyA artifact 可以在**患者样本中高 reads count 出现**（最高 82 reads, single bp clustering），并**跨平台一致**（droplet + xingeyuan_v3 同断点）。看起来像真融合，但 healthy 对照在**完全相同位点**有 2240 reads / 21 samples — 系统性 multi-mapping artifact。
- 教训：**high read count + cross-platform reproducibility 都不能证伪 artifact**
- 关键验证：healthy 对照在**完全相同 bin** 的 reads 总量（≥10 reads in ≥3 controls = 系统性 artifact）
- polyA tract 在 NRG1 / 任何长基因 3' UTR 都常见，cDNA polyA 尾巴会多映射过去

### 0.17 候选 — 用 identity 轴 / detector 的定义基因去验证它自己 = 循环论证

**规则**：验证一个 identity 轴 / detector 的特异性时，**不能用构成该轴的定义基因**。用轴内基因证明"该轴召出的细胞表达这些基因"是同义反复——argmax 已经强制了这个结果，不构成独立证据。必须用**轴外的 canonical marker** 做验证。

**为什么**：identity 轴 = 一组基因的 UCell 打分；argmax 把高分细胞判给该轴。再去查这些细胞是否表达这组基因，结论被 argmax 机制本身强制为真。这与 §0.2「per-cell 测试必带对照」同源：没有独立维度就分不清"信号"与"机制自洽"。

**判断准则**：
- 验证基因 ∈ 轴定义基因 → 循环，无效（哪怕跨样本一致也无效，因为一致性也是机制强制的）
- 验证基因 ∉ 任一相关轴 且是教科书 canonical marker → 独立，有效
- 跨混淆轴判别（如 cDC2 vs 单核）：DC 端优先用轴外 **FLT3**（可辅以 ZBTB46 / FCGR2B，但不单独承重），单核端可查看 MNDA / CSF1R / SERPINA1；**不要**用轴内 CD1C / FCER1A / CLEC10A（cDC2 轴）或 CD14 / S100A8 / S100A9（Classical_Mono 轴）当独立验证

**触发条件**：写任何"该轴 / detector 召出的细胞确实是 X"的验证时，先列出 验证基因 ∩ 轴定义基因；交集非空就换轴外 marker 再下结论。

**真实代价案例**：P8 cDC2↔单核 feasibility（2026-06-07）。pass-1 用 CD1C/FCER1A/CLEC10A（= cDC2 轴定义基因）vs CD14/S100A8（= Classical_Mono 轴定义基因）"证明" cDC2-called 是 CD14-阴/CD1C-阳——被 advisor 当场识破为循环（CD14-高细胞会让 Classical_Mono 赢 argmax，本就不可能被判 cDC2）。pass-2 改用**轴外** FLT3（cDC-vs-mono 经典标记），cDC2-called 26–80% vs Ref_Monocyte 2.7–9.9%（5–19× 跨 3 平台一致）才是真独立证据，GO 判定据此成立。详见 `docs/improvement/todo/cdc2_subtyping_feasibility_20260607.md` §2 / §6。

---

### 0.18 确认"候选细胞群是真恶性/真信号"用可伪造性阶梯，别停在表达层

**规则**：判定一群（InferCNV / SCEVAN / 聚类召出的）候选是真恶性，而非中性粒 / 激活态 / ambient 伪影时，必须沿"可伪造性阶梯"往上爬，直到拿到一条**最像的那个良性混淆者在原理上造不出**的证据，并用同管线阳性对照 + 样本内负对照校准。单一检测、或纯表达层证据，永不充分。

**可伪造性阶梯**（越往下混淆者越难伪造；至少爬到"中/强"层才下结论）：
1. **表达聚成连贯克隆** — 任何共享状态（激活中性粒 / IFN 应答）都能伪造 → 单独无效
2. **表达层 CNV**（InferCNV Z / SCEVAN tumor）— 染色体成簇的高表达基因即可伪造（中性粒 S100A 簇在 chr1q21 → 假"chr1q 扩增"）→ 单独无效
3. **谱系基因反查**（候选是否在表达"嫌疑混淆者"的谱系基因，用基因本身、非分类标签 → §0.17）— 激活只改表达**水平**、关不掉谱系基因，较难伪造 → 接近充分
4. **等位失衡**（非平衡 amp / del / LOH 段的 BAF 偏离 0.5）— 二倍体细胞原理上造不出（任何激活态都是二倍体，BAF≈0.5）→ 信号足时可单独定性

**三个必配对照**：
1. **阳性对照**（spike-in 已知细胞系）走**同一管线 + 同一提取** → 校准"真信号长什么样"、解清工具指标语义。任何指标只相对"已知真 / 已知假走同一路径"的结果解读，不在真空里读。
2. **样本内负对照**（同样本正常细胞）→ 堵 mapping bias / 参考偏倚等样本级伪影。比"候选 vs 同样本正常"，**不是**"候选 vs 理论 0.5"。
3. **命名混淆者** → 别测"是不是肿瘤"这种泛零假设，测"会不会是[最像的那个良性群体]"，据此设计判别基因（与 §0.2「per-cell 测试必带 ambient 对照」同源）。

**四个反指标陷阱**：
- 平衡扩增（bamp / WGD）等位静默 → "无等位信号"≠"无 CNV"
- 候选细胞整体高表达 → 所有段 BAF 系统性偏移；正确比法是"非平衡段差距是否**超出**平衡段差距带"，不是"偏离 0.5"
- 用分类标签 / 轴定义基因验证身份 = 循环（→ §0.17）
- 一个标记在**每个**群体都"开"（如 CD45 ambient 96–99%）= soup，不携带身份信息

**判断准则**：恶性结论 = **失效机制不同**的多轴汇聚；两个表达层方法一致（InferCNV + SCEVAN）是**弱**证据（共享盲点）。至少要有一条独立证据爬到"中"或"强"层。

**触发条件**：写任何"这群细胞是真恶性 / 真 CTC"前，先问"最像的良性混淆者是谁、它怎么伪造出这个信号"，并证明你测过堵死它的那条路；下强结论前先写出"它最可能怎么是个伪影"（§0.4 敢推翻自己）。

**真实代价案例**：SCLC CTC 恶性确认（2026-06-08）。一度拿"Numbat 连贯克隆"当恶性证据（= 阶梯最弱层）被 maintainer 当场质疑"会不会是激活中性粒"；爬阶梯后靠 谱系反查（10× 低于本样本真中性粒）+ SCEVAN 定"非中性粒、恶性"。等位(BAF)"强"层踩两坑：没扣全局偏移 over-claim；更致命是**读了 Numbat 初轮 allele_post**（chr11 缺失终轮消失，该样本实为纯 WGD）。**强层已操作化**为 `baf_imbalance.R`：裁决用 Numbat 终轮 `segs_consensus` 统计场组合拳（`LLR_y`+`n_snps≥100`+`seg_length≥15Mb`+排除 chr19；`allele_post` 仅展示 BAF）→ 进 Page 7d 阶梯（`ALLELE_CONFIRMED` 强 / `ALLELE_SUPPORTED` 弱，内嵌 Numbat 图）。注意 `Confident_CNV`("表达+克隆后验"，含 WGD)**不是焦点等位失衡**，不能据此判"等位确认"。

---

## 1-4. （案例索引按时间顺序，下面 §5 开始）

---

## 5. 案例库

### 5.1 splice ambient SUNSET (2026-05-21 ~ 2026-05-24)

**事件**：Step 4b-2 splice_ambient detector 设计了 v1/v2/v2b 三个版本试图基于 panel 内的 unspliced fraction (uf) per-cell 偏离量来分辨真 CNV 与转录爆发的免疫细胞。SUNSET 在 commit `90b79a8`。

**关键文档**：
- 实测验证：commit `3adc6cc`（feat ops Step 4b-2 v2/v2b）
- 三平台 84 样本 uf 实测：commit `fa51e21`（4b-1 splice fraction 统计存档）
- SUNSET 设计文档：`docs/archive/improvement/sunset/claude_detector_splice_ambient_design_20260521.md`

**失败机制**：
- panel-level uf 在样本间方差大、在 cell-type 内方差也大
- per-cell uf signal-to-noise ratio 太低（panel 大小受限于 high-confidence cancer gene set，固定 ~50-200 基因）
- 三平台都失败（dapu / singleron / xingeyuan_v3）

**学到了什么 → §0 戒律提取**：
- §0.5 ROI 估算戒律：实际 panel uf 即使工作也只能给二分类增量 ~3-5% AUC，不值得集成 detector
- 多样本验证：三平台 84 样本是合理的样本数（远超 1）→ 这次没踩 §0.1 坑

---

### 5.2 TRUST4 SUNSET (2026-05-24)

**事件**：评估 TRUST4 (V(D)J 拼装) 作为 CTC candidate 的 "免疫细胞一票否决" anti-evidence。

**关键文档**：
- 完整规划 + §5.bis 多轮验收：`docs/archive/improvement/sunset/ctc_bam_forensic_mining_plan_20260524.md`
- 实测数据：`/path/to/scRNA-results/_trust4_multisample/`（summary.tsv + per_cell_RM260424-2/）
- SUNSET commits：`04b0d4f`（第一轮）→ `d4aca81`（多样本订正）

**失败演化轨迹**：

| 阶段 | 数据范围 | 当时结论 | 反思 |
|---|---|---|---|
| 第一轮 | 1 样本 RM260316-1（145 T cells）| "3' chemistry 物理封死 V-J reads → SUNSET" | 过度泛化；RM260316-1 是 T-recovery 偏低的 outlier |
| 第二轮（用户要求扩样本）| 7 样本 × 3 平台 pool-T | 三平台都给 110-180 in-frame CDR3（健康），30-130 CDR3（患者）| 推翻第一轮的 "物理封死" 假设；TRUST4 pool 模式可用 |
| 第三轮（per-cell `--barcode CB --UMI UB`）| RM260424-2 (500 T + 500 Mono + 18 ConfCNV) | **Monocyte FPR 36.3% ≥ T-cell sensitivity 31.0%** | 真正失败机制：**ambient B-cell BCR (IGK/IGL/IGH) 污染**漏入所有 barcode |

**SUNSET 最终理由（订正版）**：
- TRUST4 pool 模式技术上可用
- Per-cell 模式被 ambient B-cell BCR 污染主导（Mono 上挂 BCR 175 个 > T cell 120 个 ← smoking gun）
- 唯一有特异性的 TRA/TRB/TRG-only 救场：T 7.4% sens / Mono 1.2% FPR (LR=6.2×)，但 18 个 ConfCNV 命中 0 个
- 所有 abundance 阈值（≥1 到 ≥50）都无法分离 ambient 与真信号

**学到了什么 → §0 戒律提取**：
- §0.1 不要单样本 SUNSET：第一轮翻车的根因
- §0.2 必带 Ref_Monocyte 对照：第三轮才发现 Mono 也有 36% 检出率，否则会把 ambient 污染当真信号
- §0.3 CSV 引号兼容：第二轮 batch 第一个样本 (WBC-20250821-3) 静默返回 0 个 barcode → 误以为 dapu 平台失败 → 实际是 awk bug
- §0.4 数据反例要敢推翻自己：多样本数据出现 110-180 CDR3 后第一时间应该重新审视 "V-J 物理封死" 假设，而不是用 "单样本结果同质" 的偷懒推论

**spillover 教训给 §7 其余路径**：
任何 per-cell 测试（Sierra / scTE / cellsnp-lite 即将开跑）必须：
1. 同时取 T_Cell / Monocyte / Confident_CNV 三类 barcode 跑
2. 量化 ambient 污染基线
3. 计算 sensitivity / FPR / LR，不要只看 "candidate 上有没有信号"

---

### 5.3 cellsnp-lite + 癌种 hot-spot panel NO-GO (2026-05-24)

**事件**：TRUST4 SUNSET 后用户提议用 cancer-type 常见驱动突变 panel + cellsnp-lite 代替缺失的患者原发灶 VCF。在投入安装/工程之前做了 30 分钟 coverage feasibility audit，得到 NO-GO 结论。

**关键文档**：`docs/archive/improvement/sunset/cellsnp_lite_hotspot_feasibility_20260524.md`

**核心数据**：
- 25 hot-spots × 8 基因（SCLC/NSCLC/BC/HCC）；用 GENCODE v32 GTF 算 mRNA 距 polyA
- EGFR L858R / KRAS G12 / BRAF V600E / PIK3CA H1047R / CTNNB1 → 4000-7400 bp（BAD）
- TP53 hot-spots 1545-1865 bp（MARGINAL，唯一有覆盖的）
- 实测 BAM 在 EGFR L858R / ALK L1196M 上 dapu 样本 **0 reads**（depth = 0），符合预测
- 决定性测试：18 个 Confident_CNV 候选 cell 在 KRAS G12D 和 TP53 R282W **0/18 命中**

**学到了什么 → §0 戒律提取**：
- **§0.5 ROI 戒律的范例性成功**：动手前的 30 分钟 audit 阻止了 3-5 小时的 cellsnp-lite 安装 + 调试 + 实跑投资。这是戒律 §0.5 第一次显性救场。
- **新戒律候选 §0.6**：**"3' chemistry 距 polyA 距离必须用 GTF cumulative exonic distance 算，绝不要用基因组距离 / exon 编号估"**。我 a priori 估计 EGFR L858R "~600 bp 距 polyA"，实际 7071 bp。误差 11.8×。原因：EGFR 3' UTR 长 ~3kb + 中段 exons 累加。光看 "exon 21 of 28" 完全没用。**待第二个案例验证后提升到 §0 正式戒律。**
- **§0.2 持续生效**：per-cell 测试再次用 Ref_Monocyte 作 ambient 对照，证明 ConfCNV 在 hot-spots 上 0/18 命中确实是物理失败，不是数据/工具问题。

**对项目策略的影响**：BAM 层正向证据只剩 Sierra (APA) 一条路。如果 Sierra 也 NO-GO，整条 BAM 法医挖掘方向 SUNSET，回矩阵层做更精细的 lineage scoring。

**2026-05-24 后续 — 用户要求扩样本测试触发的 incidental 发现（但 §5.4 spike-in 验证后判定为 UNCONFIRMED）**：

按照 §0.1 戒律的精神（不要单样本下 verdict），扩到 11 SCLC + 2 NSCLC PE 样本测试时，意外发现 **CTC-20260101-1（NSCLC PE，735 ConfCNV）覆盖率充足，但 EGFR L858R 在 ConfCNV cells 上 0/19 mutant**（全 BAM 0/51 mutant）。患者组织 NGS 已知 L858R+。

→ 患者循环 tumor clone ≠ tissue NGS clone（tissue-CTC clonal divergence）。详见 [`docs/archive/improvement/sunset/tissue_ctc_clonal_divergence_finding_20260524.md`](./archive/improvement/sunset/tissue_ctc_clonal_divergence_finding_20260524.md)。

**新教训（§0 候选戒律）**：
- **§0.7 候选**：mutation detection 失败时，不要只问 "工具能不能 detect"，还要问 "mutation 本身在不在"。但要严格满足 §0.8 的 position visibility 条件才能 conclude（见 §5.4 反例）。
- **§0.8 候选**：mpileup 的 base reads / intron skip 比例必须 > 70% 才能 trust 0 mutant 结论。R175H 在 SK-BR-3 spike-in 上 42/42 intron 完全不可用 — §5.4 中详细记录。

**Status update (2026-05-24)**: tissue-CTC divergence finding 在 §5.4 spike-in 验证后 **降级为 UNCONFIRMED**（缺乏 EGFR L858R+ cell line spike-in 做 positive control）。`docs/archive/improvement/sunset/tissue_ctc_clonal_divergence_finding_20260524.md` 保留作研究方向记录，但**不进入 production assay**。

---

### 5.4 Spike-in cellsnp validation failure — divergence finding UNCONFIRMED (2026-05-24)

**事件**：§5.3 cellsnp 二次验证里 CTC-20260101-1 出现 "tissue NGS = L858R+ 但 CTC scRNA = 0/51 mutant" 现象，提出 tissue-CTC clonal divergence 假设。为 validate 这个假设，找队列中 spike-in samples（WBC + 已知 mutation 的 cell line）做 positive control 测试。**3 个 spike-in 测试后**，validation **失败但揭示了新的位点级 splice-junction artifact**。

**测试样本与预期**：
| Sample | Cell line | 预期 mutation | n_ConfCNV |
|---|---|---|---|
| WBC-20251202-2 | SK-BR-3 | TP53 R175H | 671 |
| WBC-20250616-1 | SW620 | KRAS G12V + TP53 R273H | 36 |
| WBC-20251014-1 | A549 | KRAS G12S | 141 |

**实测结果（mpileup 在 ConfCNV-only mini-BAM）**：

| Sample/位点 | depth | intron-skip | base reads | ALT reads | 该 detect 吗 |
|---|---|---|---|---|---|
| SK-BR-3 / TP53 R175H | 40 | **40 (100%)** | **0** | 0 | YES — 但 0 base 不可测 |
| SW620 / KRAS G12V | 1 | 1 | 0 | 0 | YES — 但 ConfCNV 太少 |
| SW620 / TP53 R273H | 2 | 2 | 0 | 0 | YES — 但 ConfCNV 太少 |
| A549 / KRAS G12S | 2 | **2 (100%)** | **0** | 0 | YES — 但 0 base 不可测 |

**三层失败**：

1. **KRAS G12 codon (chr12:25245350-25245351) 在 3 个 spike-in samples 都 100% intron skip** —— 系统性 splice junction artifact，与 cell line / 样本无关。**KRAS exon 2 codon 12 位置对 3' chemistry 数据完全 invisible**。这是一个全新发现 → 沉淀为 §0.8 候选戒律。

2. **TP53 R175H 跨样本不一致** —— SK-BR-3 spike (671 ConfCNV) 42/42 intron / 0 base；A549 spike (141 ConfCNV) 43/54 intron / 11 base reads。**同一 hot-spot 在不同样本上 visibility 完全不同**，原因可能是不同 cell line / 样本制备的 alternative splicing 用法差异。

3. **SW620 ConfCNV 分类失败** —— 只 36/6580 cells 被分类为 ConfCNV，远低于预期的 spike 比例。可能是 SW620 cells 表达谱与 InferCNV reference 差距大导致分类失败。Spike-in samples **不能假设 spike cell 都被正确 ConfCNV-classified**。

**对 tissue-CTC divergence 假设的影响**：

CTC-20260101-1 EGFR L858R 数据回看：
- 39 effective base reads（不是 intron）
- 0 mutant
- Position 满足 §0.8 visibility 条件（base/total > 70%）
- **数据本身仍然 statistically very significant** (P=1.9×10⁻¹² if MAF=50%)

**但是**：项目队列里**没有 EGFR L858R+ 的 cell line spike-in**（H1975/H3255/NCI-H1650 等不在队列）。所以**没法独立验证 cellsnp 能在 L858R 位点 detect mutation when present**。

→ 结论：tissue-CTC divergence finding **降级为 UNCONFIRMED HYPOTHESIS**。数据是真的，统计是 significant 的，但缺乏 positive control 验证，**不能进入 production assay**。

**Cellsnp-lite 整体 verdict**（含 §5.3 + 本节）：

| 用途 | Verdict |
|---|---|
| Per-CTC genotype confirmation | ❌ NO-GO (大多位点 splice artifact 或 distance) |
| Subclonal heterogeneity report | ❌ NO-GO (技术噪声 > 信号) |
| Tissue-CTC divergence detection | ⚠️ UNCONFIRMED (有趣假设但无独立验证) |
| 任何 production 集成 | ❌ 全 SUNSET |

**学到了什么 → §0 戒律提取**：

- **§0.8 候选戒律**（新增）：mutation calling 位点必须先用 mpileup 验证 **base/intron 比例 > 70%**。否则 0 mutant 是 garbage 结论。
- **§0.7 修正**：原 "mutation detection 失败 + ground truth → consider biology" 戒律必须加 §0.8 前置条件（position visibility）。没满足 §0.8 的位点上做这个推断会 over-claim biology。
- **元教训 — validation chain fragility**：一个 finding 如果需要多步连续 follow-up 来证实（initial test → secondary → spike-in validation），validation chain 任何一环失败都会让整个 finding 降级。**不要在中间任何一环就 commit 文档为 "confirmed finding"**。本次 docs/archive/improvement/sunset/tissue_ctc_clonal_divergence_finding_20260524.md 写早了，应该等 §5.4 验证完成后再写。
- **元教训 — spike-in 不是完美 ground truth**：spike-in cells 可能 (a) 不被 ConfCNV 正确分类（SW620 案例）；(b) 实际 cell line 已 drift 与文献描述不同；(c) 表达水平与原代 CTC 差异巨大。Spike-in validation 要预期这些 confounders。

**对项目策略的最终影响**：
- BAM 层正向证据**只剩 Sierra (APA) 一条路**了，且必须严格 follow §0.5 ROI estimate 戒律先验证 incremental 价值
- 如果 Sierra 不能跑出 > 5% LR vs 现有 hallmark signatures，整条 BAM 法医方向 SUNSET，回矩阵层做精细 lineage scoring

---

### 5.5 Sierra / Virome / scTE 三方向 batch SUNSET — BAM 层 forensic mining 整体关闭 (2026-05-24)

**事件**：TRUST4 (§5.2) 和 cellsnp (§5.3+§5.4) SUNSET 后，§7 原 5 大方向剩 3 个未测。应用 §0.5 ROI estimate 戒律，对 Sierra / Virome / scTE 各做 30 分钟 cheap check，**全部 SUNSET**。

**关键文档**：[ctc_bam_forensic_mining_plan §7 + §7.bis + §7.ter](./archive/improvement/sunset/ctc_bam_forensic_mining_plan_20260524.md)

#### Sierra (APA) — Hallmark redundancy
WBC-20250821-3 (219 Mono + 86 ConfCNV in VRC) 上算现有 12 hallmark signatures 的 ConfCNV vs Mono discrimination：
- Hallmark_glycolysis alone AUC = 0.989
- Top-5 hallmark linear classifier AUC = 0.994
- 90% sensitivity 时 FPR = 0%

→ 现有矩阵层已几乎完美分离，Sierra 添值空间近 0。**§0.5 戒律生效救场**。

#### Virome — 结构性不可测
HCC (项目唯一可能 HBV+ 的子集) 4 个样本：CTC_20250304/0307/0311_Liver + CTC-20251220-1，**全部 ConfCNV = 0**。manifest 无任何 viral status metadata（搜 88 样本 0 命中）。

→ §0.2 戒律的 per-cell 对照原则不能满足，**结构性不可测**。

#### scTE — Multi-mapper redundancy
WBC-20250821-3 上 per-cell multi-mapper (NH:i>1) fraction：
- mm_frac AUC ConfCNV vs Mono = 0.973
- 与 hallmark 相关性 r=0.4-0.6
- glycolysis + mm_frac 组合 AUC 0.995 vs glycolysis alone 0.989
- **Marginal AUC gain = +0.007 (0.7%)**

→ 远低 ROI threshold (≥2%)，**redundant**。

**学到了什么 → §0 戒律提取**：

- **元教训：cheap ROI check 救场了 3 个方向**。原本 Sierra 至少 6-10h 工程量、scTE 也要 3-4h、Virome 1h。三个加起来 ~10-15h 投资被 90 分钟 redundancy/structural check 干掉了。**§0.5 戒律的累积代价回报极高**。

- **新候选戒律 §0.9 — 矩阵层 detector stack 已是强 baseline，新方向必须先做 redundancy check**：项目现有 (12 hallmark + 三源 CNV fusion + WBC similarity + AUCell pan-leukocyte panel) 已经覆盖了 scRNA-seq 可提取信息的绝大部分。任何新 detector 在动手前必须先验证 marginal AUC gain >2% on 至少 1 个 ConfCNV vs Mono balanced sample。否则 → 不要动手。

### 5.6 BAM 层 forensic mining 整体 SUNSET — Meta-pattern (2026-05-24)

经过 §5.1 - §5.5 五大方向全 SUNSET 后浮现的深层 pattern：

**两类失败模式 cover 所有方向**：
1. **技术不可行**：TRUST4 ambient B-BCR / cellsnp splice junction artifact
2. **冗余于矩阵层**：Sierra hallmark / scTE multi-mapper
3. **结构性不可测**：Virome 无候选 cells

**核心 finding**：**现有矩阵层 detector stack 已经把 single-cell scRNA 数据中的 anti-evidence / pro-evidence 信息几乎榨干**。任何 BAM 层方法要么把同样信号换个角度算（→ redundant），要么遇到 3' chemistry + ambient + splice 的物理墙（→ unworkable）。

**对未来研究方向的指导**：
- ❌ 不要在本项目数据上启动新的 BAM 层 detector（除非有突破性新工具且明确证明 orthogonal）
- ✅ Pivot 到矩阵层精细化（grey-zone cases / cross-patient pattern / doublet detection / subclonal CNV reporting）
- ✅ 现有 detector stack 出 borderline 错误时，问题大概率在 stack 内的 fusion 逻辑，不在 missing detector

**最大教训**：研究路径选择应从 "新工具能加什么" 思考转向 "现有 stack 漏掉什么" 思考。后者会发现要么是 (a) detector 之间的 fusion 逻辑问题（可解），要么是 (b) data 本身的物理墙（不可解，应接受）。这条 meta-pattern 也是 §0.9 候选戒律的延伸。

### 5.7 Phase 1 mutation panel — spike-in samples 反向 validate pipeline 正确性 (2026-05-26)

**Context**：Phase 1 clinical genomics module 全 89-sample 跑完后，初看有 5 个"WBC-* healthy" 样本检出 driver mutations（KRAS G12V/G13D, PIK3CA H1047L），看起来全是假阳性。

**深查 disease 字段后真相**：这些"WBC"样本实际是 **healthy WBC + cancer cell line spike-in** 阳性对照样本，cell line 已知突变：

| Sample | Spike cell line | 已知突变 | 我们检出 |
|--------|-----------------|---------|----------|
| WBC-20250616-1 | **SW620** (CRC) | KRAS G12V | ✓ 70% MAF (197/282 reads) |
| WBC-20251203-2 | **MDA-MB-231** (TNBC) | KRAS G13D | ✓ 25% MAF |
| WBC-20251204-2 | MDA-MB-231 | KRAS G13D | ✓ 50% MAF |
| WBC-20251215-H1-2 | MDA-MB-231 | KRAS G13D | 1/11 reads（正确低于阈值，未 call）|
| WBC-20250724-1 | HeLa | PIK3CA（rare subline）| ⚠ 5.6% MAF 临界 |

**这是 pipeline 正确性的强 validation**：
- 100% 已知 spike-in 阳性对照都被检出（在合理 MAF）
- 100% 已知 spike-in 阴性（如 WBC-20250616-4 无 spike）正确未 call
- 完全没人工 false positive；之前的"可疑"其实全是真信号

**学到了什么**：

1. **Sample disease/metadata 字段比 sample_class 更可靠** —— `sample_class=unspecified` 但 `disease` 明确写了 "Healthy Donor (WBC + SW620 Spike)"。任何 sample-level 自动判断必须读 disease，不光 class。

2. **Spike-in samples 是项目内置的 positive control library** —— 之前没有意识到。任何新 mutation/CNV caller 应该把 spike-in 样本作为已知阳性对照测试集（free validation）：
   - SW620: KRAS G12V, TP53 R273H, APC truncation
   - MDA-MB-231: KRAS G13D, TP53 R280K, BRAF G464V
   - HeLa: PIK3CA E545K (some sublines have H1047 variants), HPV+
   - SK-BR-3: ERBB2 amplification, TP53 R175H
   - A549: KRAS G12S, CDKN2A loss, STK11 loss

3. **对比 §5.4（spike-in cellsnp 失败）**：cellsnp 在 spike-in 样本上没能检出 KRAS — 因为 KRAS G12 在 3' 化学是 100% intron skip，不可测（§0.8）。Phase 1 mutation panel 在同样 spike-in 样本上**成功**检出 KRAS G12V/G13D — 因为：
   - 用 CIGAR walk 直接看 base reads，跳过 intron skip
   - 位置 visibility 检查（≥30%）保证 base reads 充分
   - 同位点 KRAS G12 在 microwell/droplet 上**都可测**（base/total 比例足够）

4. **跨平台一致性是真信号的强 marker** —— RM260421-1 (xingeyuan_v3, 6.2%) 和 RM260421-2 (microwell, 3.4%) 同患者两个平台都检出 JAK2 V617F，~CHIP 信号可信。

**新候选戒律提取（§0.12？）**：**任何新 mutation/fusion caller 的 production validation 必须显式跑现有 spike-in 阳性对照样本**。本项目 spike-in 样本（命名为 "WBC-*"，disease 字段含 "Spike"）已有 SW620/MDA-MB-231/HeLa/SK-BR-3/A549 多种 cell line，覆盖 KRAS/PIK3CA/TP53/ERBB2 等主要 hotspot — 这是 free reference truth。


### 5.8 STARsolo V3 chemistry 配错踩坑 — 词表 drift (2026-05-26)

**Context**：RM260420-4 + RM260422-1（两个 RM26\* xingeyuan_v3 新样本）下载完后跑外部 `/path/to/starsolo_output/run_starsolo_batch.sh`，得到 `valid_bc = 0.36% / 0.41%`（健康基线应 ~85%）。本可能直接 corrupt 整个下游 pipeline，幸好 Phase 0 验证撞红线 (`< 0.05` 阈值 per `dld-sample-registration` skill) 才被发现。

**根因——两套词表不同步**：

| 位置 | platform 词表 | V3 支持 |
|------|------------|---------|
| `configs/batch/*.yaml`（skill 教的） | `xingeyuan_v3` | ✓ 正确反映 V3 |
| `run_preprocess.sh:478-506`（repo 内） | `xingeyuan_v3` | ✓ V3 invocation 正确 |
| 外部 `run_starsolo_batch.sh` xingeyuan 分支 | `xingeyuan` only | ❌ **V2 fixed-position（无 `--soloAdapterSequence`）** |
| 外部 `sample_manifest.tsv` | 只有 `xingeyuan` / `dapu` | — |

外部脚本是 V3 切换（2026-03 RM260316）之前写的，之后所有 V3 样本是用 `run_preprocess.sh` 或手写 STAR 命令绕开它跑的。脚本本身**从没补上 V3 分支**——documentation gap + infrastructure drift。

我（agent）选择性失明的链路：
1. skill 教了 batch yaml 里写 `xingeyuan_v3` ✓ 写对了
2. 跑外部脚本时扫了一眼现有词表，看到只有 `xingeyuan` → 直接套，**没问"这个 xingeyuan 是不是 V3-aware"**
3. STARsolo 跑完没显眼报错，跑完才看 valid_bc 才发现

**修复（2026-05-26）**：

1. 外部脚本加 `xingeyuan_v3` 分支（移植 `run_preprocess.sh:478-506` 的 V3 invocation）
2. `xingeyuan` 分支加 fail-fast guard：SID 匹配 `^RM26` 直接报错+ exit
3. 加 `else` 分支拒绝未知 platform（之前会静默不跑 STAR）
4. 新 repo helper [scripts/ops/run_starsolo_v3.sh](scripts/ops/run_starsolo_v3.sh) 专跑 V3
5. skill `dld-sample-registration` 加 "STARsolo 比对入口（词表陷阱）" 一节，明确三个入口的 V3 支持
6. memory `feedback_starsolo_v3_entry.md` 警告下次 session 别再栽

**Meta-lesson**：

- **跨脚本/跨 repo 的相同语义字段（platform / chemistry）可能在不同位置有不同词表**，且其中一套常常停在旧版本。skill 教的是 "你该写什么"，不一定能保证"你下游用的工具也认这个词"
- **外部基础设施不在 git 监管下，drift 几乎是必然**。任何"我看到现有词表里没我要的，那就用现有的"是危险快捷方式
- **Chemistry/protocol misconfig 几乎都是静默失败**（STAR 不会因为 barcode 没匹配就 abort，只会 valid_bc 趴在地上）——任何走 sequencing parameter 的步骤都必须在 PIPELINE 完成后立即看 KPI 红线，不能等下游报错才回查
- **修复 drift 时同时改 5 处**：脚本本身、manifest 数据、skill、lessons、memory。否则下次 session 的 agent 只看到部分修复，还是会栽坑。

**新候选戒律提取（§0.13？）**：**任何走外部脚本 / 外部 manifest 的操作，必须先 grep 关键能力字段（这里是 `--soloAdapterSequence`）确认它的语义跟 in-repo doc 一致。不要假设"看起来词差不多"就 = "行为一致"**。

### 5.9 BAM dark matter 5-direction revisit (2026-05-26)

**事件**：2026-05-26 外部专家提议 5 个"BAM 层完美契合 3' chemistry 的暗物质特征"（mtDNA heteroplasmy / scTE per-family / XCI skewing / A-to-I editing / ecDNA back-splice）。提案先经 advisor 两轮迭代成 `docs/improvement/todo/bam_dark_matter_5_treasures_revisit_20260526.md`（双轨评估框架 Track A discrimination / Track B lineage·SV value），然后跑 cheap audit（~3.5h）→ 全 5 方向 SUNSET。

**关键文档**：
- 提案文档：`docs/archive/improvement/sunset/bam_dark_matter_5_treasures_revisit_20260526.md`
- Audit 详细结果 + 意外发现 + follow-up：`docs/archive/improvement/sunset/bam_dark_matter_5_treasures_audit_results_20260526.md`
- 数据盘 cache 副本：`/path/to/scRNA-results/_bam_dark_matter_audit_20260526/AUDIT_RESULTS.md`
- 脚本：`scripts/audit/bam_dark_matter/{01_sex_inference.py, 02_xci_skewing_pilot.py, 03_ecdna_backsplice_pilot.py, 04_mtdna_depth_audit.sh}`

**各方向 SUNSET 理由**：

| 方向 | Track | 失败原因 |
|---|---|---|
| mtDNA Heteroplasmy | B | per-cell 3' end depth 1.6-18.2x（exact: RM260417-1=1.64x, WBC-20250724-1=2.88x, CTC-20260101-1=18.21x）跨 3 平台一致 << 200x mgatk 要求 |
| ecDNA back-splice | B | A549 spike (KRAS-only) "检出" ERBB2+CDK4+MDM2 假阳性；per-sample noise 800× 跨度 invalidate 绝对阈值；BRAF 区域 gene-region multi-mapping artifact |
| XCI Skewing | B | (a) chrX 1000G panel 在 3' UTR 上覆盖稀疏 (per-cell 中位 1-4 SNPs)；(b) metric 在 HeLa monoclonal 阳性对照上无法检出 skewing |
| scTE per-family | A | gate-closed by P1+P2 SUNSET；§5.5 NH:i fraction 已饱和 |
| A-to-I editing | A | gate-closed by P1+P2 SUNSET；与 scTE 同 hypomethylation cascade |

**Two failure modes account for all 8 SUNSET 方向**（§5.1-5.5 五个 + 本次三个新增）：
1. **物理 / 数据 substrate failure**: cellsnp hot-spot panel / mtDNA per-cell depth / XCI chrX SNP 在 3' UTR 上覆盖
2. **Artifact / blacklist failure**: TRUST4 B-BCR ambient / ecDNA gene-region multi-mapping / scTE NH:i fraction

**学到了什么 → §0 戒律提取**（详见 §0.14-§0.16）：

- **§0.14 候选**：Track B 方向必须先做 data substrate sufficiency check，不能只跑 specificity test
- **§0.15 候选**：Spike-in 是强 ground truth，但 cell line 选择要慎重（A549 / SK-BR-3 干净；HeLa HPV+ 复杂不适合 ecDNA test）
- **§0.16 候选**：cross-sample 比较 caller 跑完后必须先看 per-sample noise 分布；本次 800× 跨度直接 invalidate 绝对阈值

**意外正向 by-product**：93 样本 sex inference 已 cache 在 `01_sex_inference.tsv`，含 50 个确认 female 样本。可用于：
- L858R F>M skew 解读 context（PT_RM260417 确认 female 与 cross-platform L858R 6× power finding 一致）
- Sex-stratified pan-leuko 分析
- 患者临床 metadata 缺 sex 时的 sanity check
- Sex-biased chrX 表达归一化

**元教训 (再次)**：§5.6 BAM 层 forensic mining 整体关闭的结论再次得到确认。即使用 advisor 反复打磨过的双轨评估框架（specifically 给 Track B 矩阵结构性空白方向留 fair chance）、即使加入对 §0.7-§0.8 lessons 的 cheap audit 前置 check，**5 个新方向全部 SUNSET**。3' single-cell RNA 数据上的可挖掘空间已被矩阵层 (12 hallmark + 3-source CNV + WBC similarity + AUCell) 几乎榨干。**未来研究方向应进一步 pivot 到矩阵层精细化、跨样本 cohort-level analysis、临床整合**，不应再启动新的 BAM 层 detector。

---

## 附录 — 快速决策清单

每次新加 detector / 跑大型评估前过一遍：

- [ ] 我有 ≥3 个样本 × ≥2 个平台的数据吗？（§0.1）
- [ ] 我的 per-cell 测试有 Ref_Monocyte 对照吗？（§0.2）
- [ ] 我的 CSV 提取 awk 对引号双向兼容了吗？（§0.3）
- [ ] 我估算过 ROI（vs 现有矩阵层评分的增量信息）了吗？（§0.5）
- [ ] 如果我已经下过判断、现在看到反例，我是否已经把证据 + 反例并列让 advisor 重新评估？（§0.4）
- [ ] 如果涉及 3' chemistry × 位点覆盖（cellsnp-lite / 类似工具），我是否用 GTF cumulative exonic distance 验过 mRNA 距 polyA？（候选戒律 §0.6 / 见 §5.3）
- [ ] 当 mutation detection 失败但 coverage 充分（已知 ground truth），我是否考虑过"mutation 本身可能不在"（biological divergence）而不只是工具问题？（候选戒律 §0.7 / 见 §5.3）
- [ ] 在任何 mutation calling 位点上做结论前，我是否用 mpileup 验过 base reads vs intron-skip 比例 > 70%？（候选戒律 §0.8 / 见 §5.4）
- [ ] 我的 finding 是基于多步 validation chain 的吗？如果是，每一环都 confirmed 了才能写"confirmed"，否则只能写 "unconfirmed hypothesis"。（§5.4 元教训）
- [ ] Spike-in samples 我有没有验证 spike cells 真被正确 ConfCNV-classified？（§5.4 元教训）
- [ ] 我估算过新 detector 相对现有矩阵层 stack 的 marginal AUC gain 了吗？≥1% 才值得，<0.5% 直接 SUNSET。（候选戒律 §0.9 / 见 §5.5）
- [ ] 我有没有先问 "现有 stack 漏掉什么" 而不是 "新工具能加什么"？（§5.6 meta-pattern）
- [ ] PDF / 报告类 refactor — 我是否检查了 **PDF 页数 vs baseline**，而不是只看 CSV golden？CSV 在 PDF render 前已写入，PDF 静默丢页 golden 不会发现。（候选戒律 §0.10）
- [ ] 我判一群细胞"恶性 / 真信号"时，爬到了可伪造性阶梯的"中 / 强"层吗？有同管线阳性对照 + 样本内负对照吗？命名了最像的良性混淆者、并测过堵它的那条路吗？（§0.18 /）

---

**文档维护**：
- 每个 SUNSET / 大型判断翻车后追加 §case-study
- 案例累积到 ≥5 个时，重新审视 §0 戒律是否需要重构 / 添加新条目
- 跨多个项目能复现的戒律才进 §0，单次教训只进 §case-study
