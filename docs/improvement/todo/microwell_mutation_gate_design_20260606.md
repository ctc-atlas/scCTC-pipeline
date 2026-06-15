# Design: mutation/BAM orthogonal verifier for microwell CNV (recover false negatives)

**Date**: 2026-06-06
**Status**: **Tier 1 IMPLEMENTED** (`R/13_clinical_genomics/cnv_fn_flag.R`, see §Tier 1); **Tier 2
remains design / benchmark-gated** (not implemented). Fix for the false negatives documented in
`microwell_false_negative_findings_20260606.md`.

## Problem (recap)

Microwell loses both orthogonal CNV verifiers (Numbat `clone_post` 0/7; SCEVAN mostly
not-evaluable) because its genome-wide het-SNP/allele coverage is ~2.6× sparser than droplet.
Strong-expression real tumor cells therefore become `Expression_Only_CNV` → `Not_Evaluated`
(`allow_expr_only_concordant_strong_labels=FALSE` in current prod) → `Verified_Tumor=0`.

## The orthogonal signal already exists — and is genuinely orthogonal

`R/13_clinical_genomics/mutation_panel.R` + `patient_pool.R` scan the BAM at curated driver
hot-spots (13 genes: EGFR/KRAS/NRAS/BRAF/PIK3CA/TP53/AKT1/ESR1/CTNNB1/IDH1/IDH2/JAK2/FLT3),
apply a conservative call (`n_alt_q30 ≥ 3`, `visibility ≥ 30%`, Poisson-significant), and
emit per-sample / per-patient calls (`Detected` / `Wild-type` / `Insufficient` / `Position_invisible`).

**Orthogonality verified** (advisor make-or-break check): `visibility = n_base / n_total_at_pos`
in `scripts/clinical_genomics/bam_scan_panel.py` is the fraction of reads at the locus that carry
an actual base call (vs intron-skip) — a **raw-BAM coverage property, independent of
InferCNV/Numbat/expression-CNV**. A single targeted locus is not subject to the genome-wide
het-SNP sparsity that sinks Numbat (e.g. PT_RM260417 L858R visibility = 0.72). So the panel
confirms tumor where the BAF verifier cannot.

**Worked example**: `PT_RM260417` pool → EGFR **L858R Detected** (n_base 54, n_alt 10, MAF 0.185),
while the microwell samples RM260417-2/-4 report `Verified_Tumor=0`. The orthogonal evidence says
tumor; the CNV pipeline says none.

## Reach (honest — measured, not assumed)

Of 30 "VT=0 microwell patient" samples (provenance-labelled), **only 6 belong to a patient whose
mutation pool is `Detected`** (RM260417-2/-4, RM260423-1/-2/-3/-4):

- **RM260423-1/-2/-3/-4 are a microwell-only patient and still reach `Detected`** → the gate does
  NOT depend on a droplet sibling (a single targeted locus has enough microwell coverage even
  though genome-wide het-SNPs do not). Good.
- The remaining cancer patients (CTC_Xingeyuan_* CRC/HCC/BC) have **no mutation pool generated** —
  the panel is a separate manual step today. Expanding reach = run the pool for every patient.
- Several "VT=0 microwell patient" samples (`HD_RM260317-2`, `HD_RM260318-2/-4`, `HD_RM260323-*`)
  are **healthy donors mislabelled as patient** by the resolver (known bug). The gate is
  **self-protecting**: healthy samples carry no Detected driver, so it never fires on them →
  no false positives from the labelling bug. (This also means the findings-doc Finding-1 aggregate
  rate is mildly inflated by these; the core paired-sample findings are unaffected.)

**So the realistic immediate reach is small (≈6 samples) and gated on the pool having been run.**
Frame this as "partial rescue for patients with a Detected panel driver," not "microwell FN fix."

## Design — two tiers, lead conservative

### Tier 1 — ✅ IMPLEMENTED (2026-06-06): discordance flag

**Code**: `R/13_clinical_genomics/cnv_fn_flag.R` (standalone post-hoc; reads
`*_final_malignant_barcodes.csv` + `*_infercnv_metadata.csv` + the patient `*_mutation_pool*.csv` /
sample `*_mutation_calls*.csv`). Wired into `scripts/ops/run_clinical_genomics.sh` after all patient
pools are built (cohort scan; `|| true`, never breaks the runner). **Changes no cell's
`CNV_Verify_Status`** — emits `<out>/_cnv_fn_flags/cnv_fn_flags_<ts>.csv` only.
Defaults `--z-bar 8 --min-candidates 3` (both configurable). Run standalone:
`Rscript R/13_clinical_genomics/cnv_fn_flag.R --config <cfg> [--sample SID|--all]`.
**Cohort test**: flags RM260417-2 (32 candidates, EGFR L858R), RM260417-4 (8), RM260423-3
(3, ESR1 Y537S MAF 0.43); does NOT fire on droplet, VT>0, or mislabelled-healthy (no Detected driver).


**Trigger**: microwell sample + `Verified_Tumor=0` + N strong-expression candidates
(`Expression_Only_CNV`, CNV_Z > a microwell-calibrated bar) + the patient/sample mutation pool
reports a `Detected` driver.
**Action**: emit a sample-level **review flag / status** — e.g. `CNV_FN_SUSPECT_MUTATION_POSITIVE`
— in the report: "orthogonal mutation evidence (gene/variant, MAF) indicates tumor present, but CNV
verification returned 0; N candidate cells at CNV_Z>X are Not_Evaluated; likely platform-driven
false negative — manual review." **Does NOT change any cell's `CNV_Verify_Status`.**
**Why first**: captures the clinical miss (the real harm is silently reporting VT=0 when tumor is
confirmed) at zero false-positive cost. Post-hoc reconciliation step; no R/06 ordering change.

### Tier 2 (benchmark-gated; higher recall, bounded/labelled FP): conditional expression rescue
**Trigger**: same as Tier 1.
**Action**: reclassify the strongest expression-only candidates (CNV_Z above a high
microwell-calibrated threshold, and/or `expression=="high"`) from `Not_Evaluated` to a **distinct
status** `Mutation_Gated_Expression_Tumor` — **never silently `Verified_Tumor`**, so provenance and
downstream review stay clear.
**Risk**: microwell expression CNV is known-noisy (the sister false-positive line) — this re-opens
the exact door `allow_expr_only=FALSE` closed, now under a "tumor confirmed" license. Mitigations:
(a) strict CNV_Z bar; (b) distinct label, not Verified_Tumor; (c) only in mutation-Detected samples
(clinical-risk asymmetry: in a confirmed-tumor sample, missing CTCs > a few labelled FPs).
**Gate**: must pass the 6-sample benchmark on **both** axes — microwell recall up AND
healthy-negative false positives not up — before enabling. The two are coupled through the same
expression-only lever.

### Per-cell note (why not a per-cell mutation verifier)
The panel tracks `uniq_cb_alt` (barcoded ALT cells; PT_RM260417 = 5). But microwell ALT reads are
largely **unbarcoded** (capstone: 0/2–3 with CB), so per-cell mutation attribution recovers only a
sparse handful and not on the platform that needs it. The barcoded ALT cells that DO exist can be
verified directly (irrefutable, sparse); the bulk of the rescue must be the sample-level gate above.

## Integration / ordering

- The mutation panel currently runs as a separate manual step (`run_clinical_genomics.sh`), not in
  the main pipeline. Tier 1/2 are cleanest as a **post-hoc reconciliation** that reads the existing
  `*_clinical_mutation_calls.csv` / `*_mutation_pool.csv` + the `*_final_malignant_barcodes.csv` and
  emits the flag (Tier 1) or the relabelled status (Tier 2). No change to R/06 ordering.
- To raise reach, the panel must be run for every patient (ops change), and patient pooling must be
  available for single-sample microwell patients.

## Risks / limits

- **Reach is small now** (≈6 samples) and depends on the pool being generated + a panel driver
  present; tumors without a panel-covered driver are not gated.
- **Tier 2 trades FN for FP** through the noisy microwell expression axis — benchmark-gated, labelled.
- **Per-cell precision is not recoverable** on microwell (unbarcoded ALT) — the gate is sample-level.
- **Panel sensitivity**: `n_alt_q30 ≥ 3` may miss low-MAF tumors; tuning thresholds trades FN/FP at
  the mutation layer too.

## Validation plan

1. Tier 1 on the 6 Detected-pool microwell samples: confirm the flag fires where expected
   (RM260417-2/-4, RM260423-*) and does NOT fire on the mislabelled-healthy HD_* samples.
2. Tier 2 behind the 6-sample benchmark: microwell recall (spike-in / paired-droplet truth) up,
   healthy-negative FP flat. Do not enable in production until both hold.
