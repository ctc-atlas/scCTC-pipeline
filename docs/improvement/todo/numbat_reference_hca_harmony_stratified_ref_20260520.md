# Numbat Reference Follow-Up: HCA, Harmony, and Stratified Pooled Ref

## Background

The matched Numbat reference probe in
`docs/archive/improvement/implemented/numbat_reference_probe_20260519.md` showed that the current
single pooled WBC `lambdas_ref` increased `Verified_Tumor` calls in healthy
controls, reduced calls in the HeLa spike-in sample, and left the patient sample
nearly unchanged. This note records the next design considerations before
changing the Numbat default.

## Question 1: Would Numbat's Default HCA Ref Improve Results?

Treat HCA as a third probe arm, not as an assumed improvement.

Potential benefit:

- HCA is an external normal-cell reference and may help when a patient sample
  has too few clean internal reference cells or when the sample's own reference
  pool is contaminated by tumor-like cells.

Main risks in this DLD-chip setting:

- HCA may not match DLD-chip enrichment, white-cell activation, neutrophil
  abundance, ambient RNA, dropout, sequencing depth, or platform chemistry.
- Numbat's `lambdas_ref` influences gene- and cell-type-level expected
  expression. A reference that is biologically normal but technically mismatched
  can still shift `p_cnv` and clone inference.
- Because the current pooled WBC reference already increased healthy-control
  false positives, a more distant HCA reference could reproduce or worsen this
  mismatch.

Recommended test design:

- Compare three matched arms on the same upstream InferCNV and pileup outputs:
  internal/sample-adaptive reference, current pooled WBC `lambdas_ref`, and
  Numbat `ref_hca`.
- Evaluate healthy-control false positives first, then spike-in sensitivity,
  then patient sensitivity.
- Do not promote HCA as a default unless it lowers healthy `Verified_Tumor`
  calls without losing spike-in or patient signal.

Working conclusion:

- HCA should remain a fallback or explicit probe option unless benchmarked
  evidence shows that it improves both specificity and sensitivity.

## Question 2: Would Harmony Before Pooled Ref Improve Results?

Do not use Harmony-corrected expression as direct CNV input or as the numerical
source for Numbat `lambdas_ref`.

Reasoning:

- CNV methods depend on chromosome-scale expression dosage and allele/expression
  relationships. Harmony-like correction is designed for low-dimensional
  integration, clustering, and annotation, not for preserving copy-number
  dosage.
- Batch correction can remove real tumor CNV dosage, compress true spike-in
  signal, or introduce artificial structure that looks like CNV.
- Corrected embeddings are useful for comparing cell states, but corrected
  expression should not replace raw or normalized counts for InferCNV/Numbat
  modeling.

Safe use of Harmony or similar integration:

- Use it only to help select comparable reference cells across samples.
- Keep original uncorrected counts as the source for InferCNV input and Numbat
  `lambdas_ref`.
- Use integrated embeddings to identify outlier reference cells, platform
  strata, activation-state strata, and samples that should not share a pooled
  reference.

Working conclusion:

- Harmony can help choose reference cells, but should not rewrite the CNV
  evidence matrix.

## Preferred Next Direction: Stratified Pooled Ref

Instead of one global pooled WBC reference, build or test stratified references:

- separate droplet and microwell platforms;
- separate healthy WBC, spike-in donor WBC, and patient-derived WBC contexts;
- keep neutrophil subtypes separate from B/T/NK/Mono references;
- keep resting, DLD-activated, and immature neutrophil states separate when
  enough cells exist;
- select the reference stratum closest to each target sample before running
  Numbat.

This approach preserves the biological meaning of CNV evidence better than
direct batch-corrected counts, while still addressing the reference mismatch
seen with a single global pooled WBC `lambdas_ref`.

## Promotion Requirement

Any change to Numbat reference defaults is a CNV verification strategy change.
Before promotion, run the six-sample benchmark panel and document:

- healthy negative-control `Verified_Tumor` deltas;
- spike-in sensitivity deltas;
- patient sensitivity deltas;
- Numbat clone and CNV segment changes;
- any intentional expectation-bound updates.
