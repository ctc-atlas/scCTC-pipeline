# Microwell platform false negatives: candidate CTCs silently dropped to `Not_Evaluated`

**Date**: 2026-06-06
**Status**: investigation complete — sample-level false-negative established (mutation-confirmed
+ paired-platform + root cause traced); cell-level (single-cell mutation link) confirmation blocked by documented scRNA
allele sparsity. **No code change in this PR — findings + reproducible audit scripts only.**

## Question

The reference-reconstruction line (separate PR, merged) studied **false positives** (healthy WBC
→ cancer) and concluded refute is necessary and sufficient there. This investigation flips to the
inverse, clinically heavier risk: **is the pipeline missing real CTCs (false negatives)?** Many
patient samples report `Verified_Tumor = 0` (VT=0).

## Method (advisor's sequence — independent ground truth, not funnel counts)

A VT=0 sample's `suspect → refuted → VT=0` funnel looks identical whether it is a true negative or
a false negative; the refuted count alone cannot indicate a miss. Only independent signal
discriminates. Sequence: (1) platform/depth split, (2) paired-platform spike-in truth,
(3) root-cause the verification status, (4) mutation/BAM capstone.

## Finding 1 — VT detection is strongly platform-skewed

47 patient samples (computed against current `master`, which includes the paired-healthy provenance
fix `a7e5b85` — that fix moved 8 previously-mislabelled microwell-healthy donors out of the patient
bucket, so the earlier 55/27% figures are superseded): VT>0 = 18, VT=0 = 29.

| platform | VT>0 | VT=0 | detection rate |
|---|---|---|---|
| droplet | 10 | 4 | 71% |
| microwell | 8 | 25 | **24%** |

VT=0 samples are **not** signal-free: their `max CNV_Z` is essentially the same as VT>0 samples
(median 11.3 vs 11.7); many VT=0 microwell samples carry cells at CNV_Z 20–45. So the question is
not "no strong cells" but "strong cells exist yet none get Verified."

## Finding 2 — paired-platform spike-in truth (decisive)

EPCAM is unreliable here (spiked lines may be EPCAM-negative, e.g. MDA-MB-231; a droplet aliquot
detected 405 tumor with 0 EPCAM+ cells). The clean free-truth is **the same spiked donor split
across platforms**:

RM260402 (one spike-in donor, CNV_Z>8 candidate cells and their fate):

| sample | platform | Z>8 cells | their CNV_Verify_Status | VT |
|---|---|---|---|---|
| RM260402-1 | droplet | 46 | **44 Verified_Tumor**, 2 refuted | 244 |
| RM260402-3 | droplet | 48 | **46 Verified_Tumor**, 2 refuted | 405 |
| RM260402-2 | microwell | 27 | **all 27 Not_Evaluated** | **0** |
| RM260402-4 | microwell | 22 | **all 22 Not_Evaluated** | **0** |

Same cancer, same donor: droplet verifies its strong-CNV cells as tumor; microwell leaves them all
`Not_Evaluated` → VT=0. The miss is **not refute over-reach** (those would be `Refuted_Artifact`);
it is the verification step never confirming the candidates.

## Root cause (causal chain, code + config + data)

1. **Microwell loses both orthogonal CNV verifiers** (platform-systematic):
   - Numbat: **clone_post produced on 0/7 microwell samples** vs **5/5 droplet** (with tumor cells).
   - SCEVAN: candidate cells **25/27, 117/120 `SCEVAN_Evaluable = FALSE`**. The few evaluable are
     called tumor — i.e. where orthogonal evidence exists, it confirms cancer.
2. → microwell candidates get `Numbat_p_cnv = NA`, `BAF_CNV_Evidence = missing` → classified
   **`Expression_Only_CNV`** (`compute_cnv_evidence_class`, `R/06_infercnv_scoring.R`).
3. `Expression_Only_CNV` is Verified only if `expr_only_strong`, which requires
   `thresholds.cnv_evidence.allow_expr_only_concordant_strong_labels = TRUE` (`R/06` ~L230).
4. **That flag was `true` in earlier configs (e.g. `run_config_all_samples_20260505/0511.yaml`) but
   is `false` in current production** (`run_config_all_samples_20260526.yaml`,
   `run_config_all_samples_20260602.yaml`) — very likely tightened to suppress the
   expression-only false positives studied in the sister line. → microwell strong-expression real
   tumor falls to the `Not_Evaluated` catch-all → VT=0.

**Nature (not a simple bug, a catch-22)**: verification mandates orthogonal (BAF/SCEVAN)
confirmation; microwell structurally cannot supply it; and the expression-only fallback was
disabled to control false positives. So microwell real tumor has no path to confirmation. The
false-positive tightening became false negatives on microwell.

## Root-root cause — is it "microwell sequencing insufficiency"?

**Not simply "too shallow."** RM260402-2 (microwell) vs RM260402-3 (droplet):

| metric | microwell | droplet | ratio |
|---|---|---|---|
| UMI median / cell | 3426 | 4616 | 1.35× |
| genes median / cell | 1464 | 2201 | 1.50× |
| **het-SNP covered / cell** (cellSNP DP nnz / cells) | **~748** | **~1926** | **2.6×** |

Microwell overall depth is adequate and its **expression layer does see the tumor** (CNV_Z>8). But
its **per-cell het-SNP / allele coverage is ~2.6× sparser — disproportionate to the 1.35× UMI gap**.
This is a microwell **library characteristic** (consistent with stronger 3′ bias / lower complexity
concentrating reads at fewer genome-wide positions; the 3′-bias mechanism is inferred, not directly
measured). The BAF-based verifier (Numbat) needs genome-wide het-SNPs; microwell starves it.

**So the deficiency is the allele/BAF information dimension, not total sequencing.** It is a
mismatch between microwell's data profile and a droplet-tuned, BAF-mandatory verification step —
**fixable**, not a sequencing dead end.

## Capstone (EGFR L858R) — sample-level confirmed, cell-level blocked

Patient RM260417 carries EGFR **L858R** (clinically known; pooled cross-platform 10/54 ALT, MAF
18.5%, P=1.6e-10). BAM = hg38, L858R = **chr7:55191822 T>G**; tool
`~/miniconda3/envs/bam_tools/bin/samtools` 1.23 with `mpileup --output-extra CB`.

- **Bulk L858R is detectable in the microwell tumor samples** (counts from
  `microwell_fn_l858r_capstone.sh`): RM260417-2 ALT(G)=2/REF(T)=11; RM260417-4 ALT=3/REF=24
  (droplet -1 ALT=4/REF=5 with 2/4 ALT barcoded; -3 ALT=0/REF=4). → the L858R+ clone **is present**
  in the microwell samples.
- ⚠️ **The ALT reads are all unbarcoded (CB = `-`)** → cannot be attributed to a specific
  `Not_Evaluated` cell. This is the documented scRNA allele-sparsity / cellsnp-sunset limitation,
  not an analysis error. The cell-level statement "this Not_Evaluated cell carries L858R" cannot be
  established at single-cell resolution.

**What stands (sample-level false negative, multiply confirmed)**: RM260417 L858R+ tumor; droplet
aliquots detect it (VT 185/197), microwell aliquots — same patient, same tumor — detect 0 (VT=0);
bulk L858R confirms tumor present in microwell; root cause = microwell losing both orthogonal
verifiers. Clinically meaningful false negative. The cell-resolution link is beyond
what scRNA single-point-mutation coverage supports.

## Conclusion

**Microwell platform false negatives are real, mechanistically clear, and clinically important**
(missing CTCs is worse than a few false positives). Root: microwell's intrinsic allele/BAF sparsity
starves the BAF-mandatory verification, and the expression-only fallback is disabled (to control
the sister line's false positives) → strong-expression real tumor → `Not_Evaluated` → VT=0.

## Fix directions (not implemented; trade-offs)

1. **Platform-aware verification**: on microwell (where Numbat/SCEVAN can't confirm), use a
   verifier that fits microwell's data — targeted driver mutations (microwell BAM has good targeted
   coverage, 3–40×) and/or platform-calibrated expression-CNV thresholds — instead of mandating
   genome-wide BAF.
2. **Re-enable `allow_expr_only_concordant_strong_labels` for microwell only** — recovers the
   `expression=="high"` cells, but (a) reintroduces expression-only false positives and (b) only
   rescues `high` (RM260402-2: 2/27; 25 `moderate` still missed). Partial, with a FP cost; the
   sister line shows microwell expression-only is noisy, which is exactly why BAF was mandated.

Any fix must be benchmarked on both axes (microwell recall vs healthy-negative false positives) —
the two are coupled through the same `allow_expr_only` lever.

## Boundaries (what is NOT proven)

- N small; cleanest paired case is RM260402 / RM260417. RM260325 droplet also VT=0 (sample
  specificity exists; not purely platform).
- Microwell Z>8 candidates may include some microwell expression artifacts (microwell false-positive
  rate is high); the paired-droplet verified count (44–46) is a lower bound on real tumor.
- The 3′-bias mechanism behind the allele sparsity is inferred from the disproportionate het-SNP
  gap, not from a directly measured gene-body coverage profile.
- Cell-resolution mutation confirmation is blocked by scRNA sparsity (documented), not delivered.
