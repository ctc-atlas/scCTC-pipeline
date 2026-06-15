# InferCNV Reference Mismatch Probe, 2026-05-19

> Status: diagnostic result / strategy input  
> Scope: pooled WBC reference vs in-sample/internal reference behavior  
> Related outputs:
> - pooled-after-mask diagnostic: `/path/to/scRNA-results/_diagnostics/infercnv_artifacts_20260519T014043Z/`
> - internal-ref probe: `/path/to/scRNA-results/_probes/infercnv_internal_ref_20260519/`
> - internal-ref diagnostic: `/path/to/scRNA-results/_probes/infercnv_internal_ref_20260519/_diagnostics/infercnv_artifacts_20260519T033709Z/`

## 1. Probe Design

Three high-artifact healthy WBC samples were selected:

- `WBC-20250702-1`: chr19-dominant healthy false-positive sentinel.
- `WBC-20250821-3`: large post-mask expression-only increase.
- `WBC_20250305_Ficol`: high expression-only burden and microwell / Ficoll background.

The probe config was `configs/probe_infercnv_internal_ref_20260519.yaml`.
Outputs were isolated under `/path/to/scRNA-results/_probes/` and did not
overwrite canonical sample directories.

The probe disabled both:

- `thresholds.infercnv.pooled_wbc_ref_path`
- `thresholds.numbat.lambdas_ref_path`

Important correction: the comparator config
`configs/run_config_all_samples_20260505.yaml` already had
`thresholds.numbat.lambdas_ref_path: null`. Therefore the direct contrast here
primarily isolates **InferCNV pooled WBC replace mode versus in-sample InferCNV
reference mode**. Numbat was internal-reference mode in both comparator and
probe runs.

## 2. Main Result

Compared with the pooled-after-mask targeted rerun, internal reference reduced
expression-CNV artifact burden in the three healthy samples:

| Metric | pooled-after-mask | internal-after-mask | Direction |
|---|---:|---:|---|
| `InferCNV_Evidence == high` | 1,304 | 551 | lower |
| `InferCNV_Evidence == moderate` | 10,751 | 7,192 | lower |
| `Expression_Only_CNV` | 11,248 | 6,376 | lower |
| `SCEVAN_Status == tumor` | 1,034 | 329 | lower |
| `ref_like_expr_pos_n` | 1,556 | 0 | lower |
| `Verified_Tumor` | 564 | 374 | lower overall |

This supports the interpretation that pooled reference replace mode can amplify
expression-level healthy WBC artifacts after noisy-gene masking, especially for
Ref-like cells that are moved into the observation universe.

## 3. Important Caveat

In-sample InferCNV reference is not a blanket fix. `WBC-20250821-3` showed
increased `Verified_Tumor` under the internal probe:

| Sample | pooled-after-mask `Verified_Tumor` | internal-after-mask `Verified_Tumor` |
|---|---:|---:|
| `WBC-20250702-1` | 409 | 15 |
| `WBC-20250821-3` | 70 | 346 |
| `WBC_20250305_Ficol` | 85 | 13 |

Because Numbat was internal-reference mode in both runs, the
`WBC-20250821-3` increase should not be attributed to a Numbat reference switch.
It more likely reflects how the in-sample InferCNV reference changes the
candidate/evidence stack consumed by downstream verification and reporting.

## 4. Interpretation

The evidence supports a split strategy:

1. Do not use current pooled-reference replace mode as an unqualified default
   for healthy WBC / canonical immune cells.
2. Do not globally switch InferCNV to in-sample reference without a downstream
   evidence-consumption guard, because at least one healthy WBC sample gained
   `Verified_Tumor` calls.
3. A separate future control may test pooled Numbat `lambdas_ref`, but this
   probe does not answer that question.
4. Canonical neutrophil-like cells should be handled by dropout/ambient-aware
   hard-negative logic rather than by relying on CNV reference mode alone.

## 5. Recommended Strategy Direction

For production consideration, prefer a hybrid reference and evidence-consumption
strategy:

- use B / Mono / T / NK as the main InferCNV baseline;
- exclude high-confidence canonical neutrophils from both CNV reference and
  malignant CNV observation universe;
- keep probable neutrophil / myeloid-state cells visible in diagnostics, but
  prevent CNV-only evidence from producing a strong malignant label;
- evaluate pooled Numbat `lambdas_ref` separately if BAF-only healthy-control
  artifacts remain problematic;
- use chr19 / lineage / BAF context as a downstream artifact veto rather than
  broad whole-chromosome or large ZNF-family blacklisting.

## 6. Follow-up Probe

Run one more small control before changing production defaults:

- keep InferCNV in-sample reference;
- add dropout/ambient-aware canonical neutrophil hard-negative isolation;
- keep `Expression_Only_CNV` out of strong labels;
- optionally test pooled Numbat `lambdas_ref` as a separate axis.

This will determine whether the `WBC-20250821-3` verified-cell rebound can be
controlled by evidence consumption and neutrophil isolation rather than by
reference mode alone.
