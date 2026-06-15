# Numbat Reference Probe 2026-05-19

## Purpose

This probe isolates Numbat reference behavior from InferCNV reference behavior.
Both arms reuse the same upstream processed, pileup, and InferCNV outputs from
the current `/path/to/scRNA-results` sample directories. Only
`thresholds.numbat.lambdas_ref_path` differs:

- internal arm: `configs/probe_numbat_internal_ref_20260519.yaml`
- pooled arm: `configs/probe_numbat_pooled_ref_20260519.yaml`

Operational launchers:

- `scripts/ops/run_numbat_internal_ref_probe.sh`
- `scripts/ops/run_numbat_pooled_ref_probe.sh`
- matching `check_*` scripts in `scripts/ops/`

The sample set intentionally covers healthy false-positive pressure,
spike-in sensitivity, and patient sensitivity:

- `WBC-20250702-1`
- `WBC-20250821-3`
- `WBC_20250305_Ficol`
- `WBC-20250725-1`
- `CTC-20260101-1`

## Matched R/06 Results

Counts below are from each arm's `processed/*_final_malignant_barcodes.csv`.
They should be interpreted as a strategy probe, not a production release
decision; downstream R/08 hard-negative logic and the benchmark panel still
need to be run before promotion.

| sample | role | internal Verified_Tumor | pooled Verified_Tumor | pooled minus internal | internal Refuted_Artifact | pooled Refuted_Artifact | internal Not_Evaluated | pooled Not_Evaluated |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `WBC-20250702-1` | healthy | 429 | 881 | +452 | 8306 | 7854 | 2275 | 2275 |
| `WBC-20250821-3` | healthy | 489 | 541 | +52 | 21266 | 21214 | 2360 | 2360 |
| `WBC_20250305_Ficol` | healthy | 81 | 673 | +592 | 13802 | 14135 | 5282 | 4357 |
| `WBC-20250725-1` | spike-in | 319 | 134 | -185 | 1535 | 1720 | 626 | 626 |
| `CTC-20260101-1` | patient | 1407 | 1401 | -6 | 2985 | 2991 | 1072 | 1072 |

## Interpretation

In this matched probe, external pooled WBC `lambdas_ref` did not improve
healthy-control specificity. It increased `Verified_Tumor` calls in all three
healthy controls, with the largest increases in `WBC-20250702-1` and
`WBC_20250305_Ficol`.

The pooled arm also reduced `Verified_Tumor` calls in the HeLa spike-in sample
(`WBC-20250725-1`: 319 to 134), while the patient sample was essentially
stable (`CTC-20260101-1`: 1407 to 1401). This pattern argues against switching
Numbat globally to the current pooled lambdas reference.

The current safer working conclusion is:

1. Keep internal/sample-adaptive Numbat reference behavior as the default for
   now.
2. Do not discard the pooled reference concept; rebuild or stratify it only if
   a future probe can lower healthy false positives without losing spike-in or
   patient sensitivity.
3. Treat Numbat reference choice as separate from InferCNV reference choice.
   The earlier InferCNV internal-reference probe did not answer this question.

## Follow-Up Before Promotion

- Run the six-sample benchmark panel after the R/08 classification-consumption
  changes are finalized.
- Include healthy negative-control deltas, spike-in sensitivity, and patient
  sensitivity in the release note.
- If pooled lambdas is revisited, test stratified references rather than the
  current single pooled WBC reference.
