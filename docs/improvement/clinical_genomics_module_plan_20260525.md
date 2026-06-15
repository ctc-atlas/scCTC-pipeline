# Clinical Genomics Module — Pipeline 集成计划（2026-05-25）

> **Advisor 审查后修订**（见 §10）：scope 收缩到 Phase 1 only（mutation panel）；Phase 2 (fusion) 因 N=1 positive case 不符 §0.1，**推迟**到验证 N≥3 跨平台 fusion+ 样本之后。

## 1. 目标与 scope

把今天验证过的两条 BAM 层临床基因组学分析正式 wire 进 pipeline：

**A. NSCLC mutation panel**（已在 PT_RM260417 / CTC-20260101 双向验证）
- 每位点 base 解析（CIGAR walk）：REF / ALT / DEL counts
- Position visibility（base / 总 depth，§0.8）
- Binomial significance vs 1% 测序错误率

**B. Actionable fusion detection**（CD74-ROS1 在 CTC-20260101-1 11 reads 单 bp 验证）
- 跑 plain STAR (R2-only, --chimOutType Junctions) — workaround STARsolo+chim segfault
- 按 fusion partner 区域 scan + 单 bp 聚集（≥3 reads / 10bp bin）

**C. Patient-level pooling**（PT_RM260417 4 samples → 54 reads 6× single-sample power）
- 当 patient_id 跨多 sample，自动 pool BAM reads on each position

## 2. Pipeline 插入位置（核对 actual code）

实际 R/ 目录现状（advisor #6 → 查 actual orchestrator）：
```
R/01_bridge.R
R/02_lineage_scoring.R
R/03_fetch_references.R
R/04_pre_cnv_profiling.R
R/05_run_infercnv.R
R/06_infercnv_scoring.R
R/07_run_aucell.R
R/08_clinical_report.R          ← 现有 PDF 报告（已 refactor）
R/09_pan_leuko.R
R/10_build_pooled_wbc_ref.R
R/11_joint_numbat_patient.R     ← 患者联合 Numbat
R/12_patient_joint_clinical_addendum.R  ← 患者级 addendum PDF
```

**Step 13 是下一个可用编号**。新模块结构：
```
R/13_clinical_genomics/
  panel_loader.R              # YAML + FASTA-derived REF
  mutation_panel.R            # samtools-based scan
  fusion_caller.R             # PHASE 2 deferred — 占位
  patient_pool.R              # mixed-platform aware

R/report/clinical_genomics/
  page1_mutation_panel.R      # Per-sample PDF page
  page2_summary.R             # Per-sample summary page

configs/clinical_panels/
  nsclc_panel.yaml
  (future: breast_panel.yaml, pan_cancer_panel.yaml)
```

Patient-level：可以借现有 `R/12_patient_joint_clinical_addendum.R` 的 patient PDF 框架追加 clinical genomics 页（保持现有 patient-pdf 单文件结构），或独立 `<patient>_clinical_genomics.pdf`。**advisor #2 倾向于独立 PDF**（separation of concerns），所以最终方案：单独 `<patient>_clinical_genomics.pdf`，跟 step 12 PDF 并行不混杂。

## 3. 模块设计

### 3.1 R/08_clinical_genomics/01_panel_config.R

YAML-driven panel config — **REF base 不在 YAML 里，启动时从 `genome.fa.fai` 自动派生**（防 MET 式手误）：

```yaml
# configs/clinical_panels/nsclc_panel.yaml
mutations:
  - { gene: EGFR, name: L858R,  chrom: chr7,  pos: 55191822, alt: G, exon: 21 }
  - { gene: EGFR, name: T790M,  chrom: chr7,  pos: 55181378, alt: T, exon: 20 }
  - { gene: EGFR, name: C797S,  chrom: chr7,  pos: 55198717, alt: C, exon: 20 }
  - { gene: EGFR, name: G719A,  chrom: chr7,  pos: 55174014, alt: C, exon: 18 }
  - { gene: KRAS, name: G12C,   chrom: chr12, pos: 25245350, alt: A }
  - { gene: KRAS, name: G12D,   chrom: chr12, pos: 25245350, alt: T }
  - { gene: BRAF, name: V600E,  chrom: chr7,  pos: 140753336, alt: T }
  - { gene: TP53, name: R175H,  chrom: chr17, pos: 7675088,   alt: A }
```

Panel loader：每位点开始 calling 前 `samtools faidx genome.fa chrom:pos-pos` 查出 ref，缓存为 panel `ref` 字段。**如果 panel 中预填了 ref 但和 FASTA 冲突 → 启动错误**（不只是 warning）。这把 MET 式 hand-coord 错误从"CI 兜底"变成"结构上不可能"。

fusions:
  - name: CD74-ROS1
    partner_A: { chrom: chr5, start: 149780000, end: 149800000 }
    partner_B: { chrom: chr6, start: 117288000, end: 117425000 }
  - name: EML4-ALK
    partner_A: { chrom: chr2, start: 42271000, end: 42400000 }
    partner_B: { chrom: chr2, start: 29190000, end: 29920000 }
  # ... 11 个 NSCLC actionable
```

未来扩展：`breast_panel.yaml`, `crc_panel.yaml`, `pan_cancer_panel.yaml`。

### 3.2 R/08_clinical_genomics/02_mutation_panel.R

Inputs:
- `bam_path` (existing pipeline output)
- `panel_yaml` (clinical_panels/nsclc_panel.yaml)
- `confcnv_bcs_csv` (optional, for ConfCNV pool restriction)

Outputs:
- `<sid>_mutation_panel.csv` — per-position result
- `<sid>_mutation_calls.csv` — calls passing threshold

Schema:
| gene | name | chrom | pos | ref | alt | n_base | n_ref | n_alt | n_indel | n_intron | visibility | maf | p_value | call | confcnv_n_alt |

Call logic (conservative)，使用 per-base Phred 加权而不是固定 1% 错误率：
- `call = "DETECTED"` if all of:
  - n_base ≥ 5
  - visibility ≥ 30% (per §0.8)
  - n_alt ≥ 3 reads with Phred ≥ 20
  - maf > 5%
  - p_value < 1e-3（使用 per-read Phred error rate 算 likelihood，不用固定 1%）
- `call = "Not testable on this platform — re-run on microwell (xingeyuan) for full panel"` if visibility < 30%
- `call = "Insufficient coverage"` if n_base < 5
- `call = "Wild-type"` otherwise

显示给用户的字符串避免 jargon（advisor #4）：用 "Not testable on this platform"、"Insufficient coverage"、"Wild-type"、"Detected"。CSV 里可以同时存 `call_code`（机器可读，POSITION_INVISIBLE / WT / DETECTED）和 `call_display`（自然语言）。

### 3.3 R/08_clinical_genomics/03_fusion_caller.R

Inputs:
- `r2_fastq` (resolved from sample config)
- `panel_yaml`
- `tmp_dir` (for STAR scratch)

Steps:
1. Check chimeric file exists; if not, run plain STAR chimeric (~20 min, 8 threads, ~25G RAM)
2. Parse junction file:
   - Tag each junction by fusion partner pair (or NONE)
   - Cluster: bin coords to 10bp, count reads per (cA_bin, cB_bin)
3. Apply threshold ≥3 reads at same 10bp bin → fusion+

Outputs:
- `<sid>_chimeric_junctions.bed` (compressed, per-fusion-evidence reads)
- `<sid>_fusion_calls.csv` — per-fusion result

Schema:
| fusion_name | n_reads | n_clusters | top_cluster_reads | top_breakpoint_A | top_breakpoint_B | call |

Call logic:
- `call = "DETECTED"` if any cluster ≥ 3 reads
- `call = "INSUFFICIENT_EVIDENCE"` if n_reads ≥ 1 but no cluster ≥3
- `call = "NOT_DETECTED"` if 0 reads

Optional follow-up (Phase 2): cross-ref chimeric read names with STARsolo BAM to recover CB tags → fusion+ cells list.

### 3.4 R/08_clinical_genomics/04_patient_pool.R

Triggered when batch ends. For each `patient_id` with ≥2 samples:
- Load `<sid>_mutation_panel.csv` from each sample
- Aggregate: sum n_base, n_ref, n_alt per position
- Re-call with same thresholds on pooled counts
- Output: `<patient_id>_pooled_mutation_panel.csv` / `<patient_id>_pooled_fusion.csv`

Patient-level call is the AUTHORITATIVE one for clinical reporting if multi-sample available.

## 4. 报告集成

> **重要**（advisor #2）：临床基因组学**独立 PDF**，**不嵌入** Step 7 PDF。原因：
> - Step 7 PDF 是 operational diagnostics（细胞标注、CNV）— 给 bioinfo team
> - Clinical Genomics PDF 是 actionable findings — 可能直接送临床
> - §0.10 已经证明 PDF refactor 静默丢页是真实风险，临床页不能跟操作页同文件
> - 文件命名让 audit trail 清晰：`<sid>_clinical_genomics.pdf` 单独 archived
>
> 所有页面带 banner：`RESEARCH USE ONLY — NOT FOR DIAGNOSTIC USE`

### 4.1 Per-sample `<sid>_clinical_genomics.pdf`

**Page 8: Clinical Mutation Panel**

```
┌──────────────────────────────────────────────┐
│ Clinical Mutation Panel — <sid>              │
├──────────────────────────────────────────────┤
│                                              │
│ ⚠️ Platform: droplet (dapu)                   │
│   Note: 4 positions invisible on this        │
│   platform (C797S, BRAF V600, PIK3CA, ...).  │
│   Consider microwell (xingeyuan) for full    │
│   panel coverage.                            │
│                                              │
│ Gene  Variant  Coord       Base  ALT  MAF    │
│       Visibility  Call                       │
│ ────  ───────  ─────────   ────  ───  ───    │
│ EGFR  L858R    chr7:5519…   9    4    44%   │
│       45%      DETECTED                      │
│ EGFR  T790M    chr7:5518…  27    0     0%   │
│       71%      WT                            │
│ EGFR  C797S    chr7:5519…   1    0     0%   │
│       9%       POSITION_INVISIBLE            │
│ ...                                          │
│                                              │
│ Summary:                                     │
│   Detected: EGFR L858R                       │
│   Wild-type: EGFR T790M, KRAS, BRAF, ...     │
│   Not testable on this platform: 4 positions │
└──────────────────────────────────────────────┘
```

**Page 9: Actionable Fusion Panel**

```
┌──────────────────────────────────────────────┐
│ Actionable Fusion Panel — <sid>              │
├──────────────────────────────────────────────┤
│                                              │
│ Fusion         Reads  Cluster  Top Bkp  Call │
│ ─────────      ─────  ───────  ───────  ───  │
│ CD74-ROS1        11    1       chr5:…   ✓ DET│
│ EML4-ALK          1    0         —      WT   │
│ KIF5B-RET         0    0         —      WT   │
│ ...                                          │
│                                              │
│ Summary:                                     │
│   Detected: CD74-ROS1 (11 reads @ chr5:…)   │
│   Other actionable fusions: NOT DETECTED     │
│                                              │
│ Clinical note:                               │
│   CD74-ROS1 fusion detected — refer to       │
│   molecular tumor board.                     │
│                                              │
│   ⚠ RESEARCH USE ONLY                        │
│   NOT FOR DIAGNOSTIC USE                     │
└──────────────────────────────────────────────┘
```

**报告内容禁止处方建议**（advisor #3）：流水线只 *标记* 发现，不写具体药物名（crizotinib/osimertinib 等）。任何"哪种 TKI 对应"的判断属于临床决策支持，需要医学作者把关，不该由 pipeline 输出。

### 4.2 Per-patient 单独 PDF

`PT_RM260417_clinical_summary.pdf` — 仅当 patient 有 ≥2 sample 时生成。

```
┌──────────────────────────────────────────────┐
│ Patient Clinical Genomics Summary            │
│ Patient ID: PT_RM260417                      │
│ Disease: 非小细胞肺癌（胸水）                │
│ Samples: 4 (2 droplet/dapu, 2 microwell/xy) │
├──────────────────────────────────────────────┤
│                                              │
│ Mutation panel (pooled):                     │
│ ────────────────────────────                 │
│   EGFR L858R: DETECTED (10/54, MAF 18.5%,    │
│                P=3.6e-10) ★ actionable       │
│   EGFR T790M: WT (1/95)                      │
│   KRAS G12: WT                               │
│   BRAF V600: WT                              │
│                                              │
│ Fusion panel (pooled):                       │
│ ────────────────────────────                 │
│   No actionable fusion detected              │
│                                              │
│ Per-sample breakdown:                        │
│ ────────────────────────────                 │
│   RM260417-1 (dapu): L858R 4/9 (44%)         │
│   RM260417-2 (xy):   L858R 3/14 (21%)        │
│   RM260417-3 (dapu): L858R 0/4 (low cov)     │
│   RM260417-4 (xy):   L858R 3/27 (11%)        │
│                                              │
│ Clinical interpretation:                     │
│ ────────────────────────────                 │
│   Driver mutation: EGFR L858R                │
│   T790M: not detected                        │
│   No fusion-driven subclone detected         │
│                                              │
│   → Refer to molecular tumor board for       │
│     therapeutic decisions.                   │
│                                              │
│   ⚠ RESEARCH USE ONLY                        │
│   NOT FOR DIAGNOSTIC USE                     │
└──────────────────────────────────────────────┘
```

## 5. 计算 / 存储成本

| 步骤 | 单样本 cost | 89 sample batch |
|------|-------------|-----------------|
| 8a Mutation panel | <1 min, <1MB | ~1.5 hr, ~100 MB |
| 8b Fusion detection (STAR) | 20 min, 2-4 GB | **~30 hr (single-thread)**, **~250 GB** |
| 8c Patient pool | <1 sec | <1 min |

Fusion detection 是主要 cost。可优化：
- 并行 4 路 STAR（已实测 4 个同时跑不爆）→ 89 / 4 = 22 个串行批 × 20 min = ~7.5 小时
- 或仅对 sample_class=patient & target_tumor_type∈{nsclc,breast,...} 跑 → ~50 samples × 20 min / 4 路 = ~4 小时

## 6. Validation / Golden tests

测试样本（已实测确认）：
- **Positive controls**:
  - PT_RM260417 pool: EGFR L858R+ (10/54, MAF 18.5%, P=3.6e-10)
  - CTC-20260101-1: CD74-ROS1+ (11 reads single bp)
- **Negative controls**:
  - WBC-20251202-2 (microwell): all WT, no fusion
  - WBC-20250821-3 (microwell): all WT, no fusion
  - RM260417-2/-4 pool: T790M-, KRAS-, BRAF- 都符合预期

CI/golden test 必须复现这些 calls，不允许漂移。

## 7. Open questions（讨论用）

1. **Scope**：先做 NSCLC，后扩 breast/CRC/pan-cancer？还是一开始就铺 pan-cancer panel？
2. **Fusion detection on/off by default**：
   - 选项 A：opt-in（per-sample config `enable_fusion: true`）— 节省 30 hr/batch
   - 选项 B：always on for `target_tumor_type ∈ {nsclc, sarcoma, ...}`
   - 选项 C：always on, accept 30 hr overhead
3. **报告位置**：
   - 选项 A：嵌入 Step 7 PDF (Page 8/9) — 单文件简洁
   - 选项 B：独立 `<sid>_clinical_genomics.pdf` — 临床可单发
   - 选项 C：两者都做
4. **Cell-level breakdown 是否第一版做**：
   - Phase 1 (sample-level): 简单，基本 actionable
   - Phase 2 (cell-level): 哪些 ConfCNV 细胞携带 L858R / CD74-ROS1
   - Phase 2 需要 chimeric read name → STARsolo BAM CB cross-ref（已有 prototype）
5. **平台告警是否在报告中显式**：droplet/dapu 4 个位点不可测，要不要 prominent warning？
6. **Production fusion caller 是单独 step 还是 STARsolo step 内集成**：
   - 集成 STARsolo 单跑两遍（一次 normal + 一次 chimeric）— 简单但要重写 Step 4b
   - 独立 Step 8b — 不污染现有 Step 4b，但要再跑一遍 alignment
7. **Patient_id 缺失处理**：当前 89 samples 有些 patient_id 缺失，pool 触发条件是 `patient_id != NA && n_samples >= 2`，缺失 sample 仅做 sample-level

## 8. Phasing roadmap（advisor 后修订）

**Phase 1（1-2 day）— SHIP NOW with "Experimental" labeling**：Sample-level mutation panel
- 实现 02_mutation_panel.R + 01_panel_config.R + NSCLC YAML
- REF auto-derive from genome.fa.fai（防 MET 式 bug）
- Per-base Phred weighted error model（替代固定 1%）
- 独立 `<sid>_clinical_genomics.pdf` (RUO banner)
- Platform-aware "Not testable on this platform" messaging
- Golden test: PT_RM260417 4 samples 全 reproduce L858R+，WBC negatives reproduce no calls

**Phase 2（DEFERRED until validation N≥3 cross-platform fusion+ samples）**：Sample-level fusion detection
- 当前只有 N=1 fusion+ case（CTC-20260101 CD74-ROS1），违反 §0.1 戒律
- 在做 Phase 2 代码前必须先 scan 现有 89 sample chimeric output（或廉价 generate）找其他 clustered NSCLC fusion，or source 已知 fusion+ 外部样本
- N 满足前 Phase 2 不上 production，**不可与 Phase 1 同一 PR**

**Phase 3（after Phase 1 ships）**：Patient-level pooling
- 04_patient_pool.R
- 处理 mixed-platform 情况（advisor #6）：每位点 per-sample visibility 检查后才 pool，or 分平台 pool 两份
- 独立 `<patient>_clinical_summary.pdf`
- Golden test: PT_RM260417 pool 反演到 L858R MAF 18.5%

**Phase 4（future, scope TBD）**：
- Cell-level breakdown
- 多 panel 支持（breast, CRC, ...）
- Cosmic CSV 升级

## 9. 风险与缓解

| 风险 | 缓解 |
|------|------|
| Position annotation 错（如 MET exon14 false positive） | 每个位点 panel CI 必跑 `samtools faidx` 验证 ref base |
| 平台敏感性差异引起 false negative | 报告显式标注 platform + position visibility |
| 测序错误 false positive | Binomial P-val < 1e-3 + n_alt ≥ 3 + visibility ≥ 30% 三重 gate |
| STAR chimeric 长跑被 kill | Resume logic + 检查 .Chimeric.out.junction 是否完整 |
| 89 sample fusion 跑 30 hr 占满磁盘 | 仅对 patient samples 跑；compressed junction format |
| Fusion 真假难辨（chr2 EML4/ALK 自融合 noise） | ≥3 reads 单 10bp bin clustering + 单 bp 重复 |

---

## 10. Advisor 审查 takeaways（汇总）

强 advisor 反馈，要求 ship 前修订：

1. ✅ **REF auto-derive from FASTA** — YAML 不带 ref base，启动时 samtools faidx 派生；防 MET 式 hand-coord bug
2. ✅ **独立 `<sid>_clinical_genomics.pdf`** — 不嵌入 Step 7 PDF；每页 RUO banner
3. ✅ **报告不开具体药物处方** — "refer to molecular tumor board" 替代 crizotinib/osimertinib 等具体药名
4. ✅ **Phase 2 (fusion) deferred** — N=1 不符 §0.1 跨样本验证规则；先收集 N≥3 fusion+ 跨平台样本
5. ✅ **用户友好 call label** — "Not testable on this platform" 替代 "POSITION_INVISIBLE"
6. ⏳ **Verify pipeline step numbering** — 实现前读 actual orchestrator code 确认 step 编号
7. ✅ **Mixed-platform pool guard** — per-sample visibility 检查后才 pool
8. ✅ **Per-base Phred weighted P-value** — 替代固定 1% error rate

## 11. 待用户确认 / 讨论问题（修订版）

1. **Phase 1 ship 后立即开发 Phase 3 (patient pool)，还是先收集更多 fusion+ 样本启 Phase 2？**
2. **Fusion-positive 第二/第三个样本怎么找？**
   - 选项 a：跑现有 89 sample 全部 chimeric STAR（~7 hr 4-thread parallel），看有没有意外 fusion+
   - 选项 b：从公开数据集（如 TCGA fusion+ LUAD case）下载 fastq 作 in silico spike-in 验证
   - 选项 c：等真实 fusion+ 临床样本进入数据流
3. **Phase 1 panel scope**：先只 NSCLC 还是同时铺 pan-cancer？
4. **Clinical PDF 谁是 audience？**：bioinfo team 自审 vs 直接送临床团队？影响 RUO banner 强度 + 报告语言。

## 附：技术验证状态

| 模块 | 实测验证 | 状态 |
|------|---------|------|
| 8a Mutation panel | PT_RM260417 + CTC-20260101 | ✓ Working |
| 8b Fusion (STAR plain) | CTC-20260101 CD74-ROS1, WBC negatives | ✓ Working |
| 8c Patient pool | PT_RM260417 4-sample L858R MAF 18.5% | ✓ Working |
| Position visibility check | 多位点 droplet/microwell 对比 | ✓ Validated |
