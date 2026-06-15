# Hierarchical CNV Evidence Model: Improvement Plan

> Status: proposal / implementation plan  
> Date: 2026-05-02  
> Scope: InferCNV, SCEVAN, Numbat, rare-cell CNV evidence integration, `CNV_Verify_Status`, CTC / LP-CTC / unresolved tumor-like gating  
> Related strategy docs: `docs/rare_cell_strategy_v14a.md`, `docs/numbat_integration_design.md`, `docs/benchmark_panel.md`  
> Proposed implementation files: `R/06_infercnv_scoring.R`, `R/08_clinical_report.R`, `configs/run_config.yaml`, `scripts/benchmark_summarize.py`

## 1. Motivation

V14a currently uses InferCNV expression-CNV scoring followed by Numbat BAF-assisted CNV verification. This design improves specificity relative to the older InferCNV -> SCEVAN expression-only workflow, but it has two practical limitations in DLD-chip rare-cell samples:

1. Very rare malignant cells may have insufficient allele coverage or unstable clone structure, causing Numbat to be missing or underpowered.
2. InferCNV and Numbat discordance is currently collapsed into a small number of status labels, limiting downstream audit interpretability.

SCEVAN was previously used as a lightweight expression-CNV secondary check, but it was removed from the active code path after Numbat integration. Reintroducing SCEVAN can be useful if it is not treated as an equal third independent evidence source. InferCNV and SCEVAN both operate in the expression-CNV evidence domain, while Numbat provides a partially independent BAF-supported evidence domain.

The goal is therefore not a simple three-tool majority vote. The goal is a hierarchical CNV evidence model:

- Layer 1: expression-CNV evidence, combining InferCNV and SCEVAN.
- Layer 2: allelic/BAF CNV evidence from Numbat.
- Layer 3: classification-specific consumption of confident, supported, and unresolved-visible CNV states.

## 2. Design Principles

1. InferCNV and SCEVAN are not independent votes. They should be combined into one expression-CNV tier.
2. Numbat should remain the preferred orthogonal CNV confirmation layer when evaluable.
3. Numbat missing is not the same as Numbat negative.
4. Numbat refutation should not be casually overridden by expression-CNV evidence.
5. Strong malignant labels should require stronger CNV support than unresolved-visible candidate pools.
6. Every degradation path must be explicit in logs, final metadata, and benchmark audit fields.
7. Healthy controls and spike-in controls must calibrate any new status boundary before promotion.

## 3. Evidence Vocabulary

### 3.1 InferCNV Evidence

InferCNV remains the first-pass expression-CNV screen.

Recommended per-cell fields:

```text
CNV_Z_Score
InferCNV_Evidence
InferCNV_Adaptive_Z
```

Recommended value mapping:

```r
infercnv_aneu <- !is.na(meta$CNV_Z_Score) &
  meta$CNV_Z_Score > adaptive_z

infercnv_high <- !is.na(meta$CNV_Z_Score) &
  meta$CNV_Z_Score >= cnv_strong_z
```

Initial configurable defaults:

```yaml
thresholds:
  hierarchical_cnv:
    infercnv_strong_z: 6.0
```

The exact value must be benchmark-calibrated and may reuse existing override thresholds where appropriate.

### 3.2 SCEVAN Evidence

SCEVAN should run only on a restricted bundle:

- InferCNV candidate cells.
- A balanced internal reference pool of low-CNV WBC reference cells.
- Optional spike-in positive cells when explicitly labeled.

SCEVAN should not run as a full-sample broad scan by default.

Recommended per-cell fields:

```text
SCEVAN_Status
SCEVAN_Class
SCEVAN_Clone
SCEVAN_CNV_Score
SCEVAN_Evaluable
SCEVAN_Fallback_Reason
```

Recommended positive state:

```r
scevan_aneu <- meta$SCEVAN_Status %in% c("Aneuploid", "Tumor", "Verified_Tumor")
```

Missing, failed, and skipped SCEVAN should be represented as explicit states, not as negative calls.

### 3.3 Expression-CNV Composite Evidence

InferCNV and SCEVAN should be fused into one expression-CNV tier:

```r
expr_cnv_evidence <- dplyr::case_when(
  infercnv_aneu & scevan_aneu ~ "high",
  infercnv_aneu | scevan_aneu ~ "moderate",
  infercnv_evaluable | scevan_evaluable ~ "negative",
  TRUE ~ "missing"
)
```

Interpretation:

| Value | Meaning |
|---|---|
| `high` | InferCNV and SCEVAN both support expression-CNV abnormality |
| `moderate` | One expression-CNV tool supports abnormality |
| `negative` | Expression-CNV tools were evaluable and did not support abnormality |
| `missing` | Expression-CNV tier could not be evaluated |

Expression-CNV disagreement is itself a quality-control signal:

```r
expr_cnv_disagreement <- infercnv_evaluable & scevan_evaluable &
  xor(infercnv_aneu, scevan_aneu)
```

High disagreement suggests reference mismatch, segmentation instability, batch effects, low-complexity artifacts, or cell-cycle/stress-driven expression distortion.

### 3.4 Numbat BAF Evidence

Numbat should be converted into an allelic-CNV tier with a separate missing state:

```r
baf_cnv_evidence <- dplyr::case_when(
  !numbat_evaluable ~ "missing",
  meta$Numbat_p_cnv > 0.9 ~ "high",
  meta$Numbat_p_cnv > 0.5 ~ "moderate",
  TRUE ~ "negative"
)
```

Recommended fields:

```text
Numbat_Evaluable
Numbat_p_cnv
Numbat_Compartment
Numbat_Clone
BAF_CNV_Evidence
BAF_CNV_Missing_Reason
```

Important distinction:

- `negative`: Numbat evaluated the cell and did not support aneuploidy.
- `missing`: Numbat did not evaluate the cell or did not have enough usable evidence.

## 4. Joint CNV States

The final model should produce explicit per-cell CNV support states instead of one binary `z_aneu`.

Recommended booleans:

```r
z_aneu_confident <- expr_cnv_evidence == "high" &
  baf_cnv_evidence %in% c("high", "moderate")

z_aneu_supported <- expr_cnv_evidence %in% c("high", "moderate") &
  baf_cnv_evidence %in% c("high", "moderate")

z_aneu_expr_only <- expr_cnv_evidence == "high" &
  baf_cnv_evidence == "missing"

z_aneu_baf_only <- expr_cnv_evidence %in% c("negative", "missing") &
  baf_cnv_evidence %in% c("high", "moderate")

z_aneu_refuted <- expr_cnv_evidence %in% c("high", "moderate") &
  baf_cnv_evidence == "negative"

z_aneu_lenient <- expr_cnv_evidence %in% c("high", "moderate") |
  baf_cnv_evidence %in% c("high", "moderate")
```

Recommended categorical field:

```text
CNV_Evidence_Class
```

Recommended values:

| Class | Definition | Downstream meaning |
|---|---|---|
| `Confident_CNV` | Expression-CNV high and BAF non-negative | Strongest malignant CNV support |
| `Supported_CNV` | Any expression-CNV positive and BAF non-negative | Supported malignant CNV evidence |
| `Expression_Only_CNV` | Expression-CNV high, BAF missing | Visible suspicious candidate, not strong enough alone |
| `BAF_Only_CNV` | BAF positive, expression-CNV negative or missing | Needs lineage and clone-context review |
| `BAF_Refuted_Expression_CNV` | Expression-CNV positive, Numbat negative | Demote by default; quality-control signal |
| `No_CNV_Evidence` | Evaluable tiers negative | Background / diploid-compatible |
| `CNV_Not_Evaluable` | Both tiers missing | Preserve as missing, not negative |

## 5. Classification Consumption Rules

### 5.1 Classic CTC / CTM

Classic CTC and CTM should consume the strongest CNV states:

```r
z_aneu_for_classic_ctc <- z_aneu_confident | z_aneu_supported
```

`Expression_Only_CNV` should not enter classic CTC / CTM by default unless an explicitly audited rescue rule applies, such as:

- known spike-in positive cell line label;
- extreme InferCNV Z with strong tumor identity;
- pre-registered disease-specific configuration with benchmark support.

Any rescue must write an explicit override reason.

### 5.2 LP-CTC

LP-CTC should not be driven by single-cell CNV evidence alone. It should continue to require Numbat clone context and V14a LP-CTC safety gates:

```r
is_lp_ctc <- lp_candidate_base &
  z_aneu_lenient &
  has_anchor_malignant_clone &
  !is_immature_neu
```

The `has_anchor_malignant_clone` term must retain:

- `Numbat_Clone` present;
- same clone contains classic CTC / CTM anchors;
- clone anchor count passes `thresholds.lp_ctc.clone_min_count`;
- clone anchor purity passes `thresholds.lp_ctc.clone_min_purity`.

This preserves LP-CTC as a clone-context category rather than an expression-only weak CNV category.

### 5.3 Unresolved Tumor-Like Pools

`z_aneu_lenient` may be used to keep biologically important cells visible:

- `unresolved tumor-like`;
- `unresolved leukocyte-lineage CNV-like`;
- `unresolved LP-like candidate without clone assignment`;
- manual review export tables.

These pools must remain separate from strong malignant rare-cell categories.

### 5.4 Numbat-Refuted Expression-CNV Cells

Cells with `BAF_Refuted_Expression_CNV` should be demoted by default:

```r
z_aneu_for_strong_labels <- FALSE
```

They should remain visible in audit and quality-control figures because they can reveal expression-CNV artifact modes.

Potential interpretation:

- low-complexity neutrophil-like artifact;
- mismatched InferCNV reference;
- segmentation instability;
- cell-cycle or stress-driven expression structure;
- ambient RNA or DLD-chip handling effect.

## 6. Proposed Configuration

Add a dedicated block:

```yaml
thresholds:
  hierarchical_cnv:
    enabled: true
    run_scevan: true
    infercnv_strong_z: 6.0
    scevan_min_candidate_cells: 10
    scevan_ref_pool_size: 500
    scevan_min_ref_cells: 100
    numbat_p_cnv_moderate: 0.5
    numbat_p_cnv_high: 0.9
    allow_expr_only_strong_labels: false
    allow_baf_only_strong_labels: false
```

SCEVAN should remain optional and gracefully skipped when unavailable:

```text
SCEVAN_Status = "Not_Evaluated"
SCEVAN_Fallback_Reason = "package_missing" / "too_few_candidates" / "too_few_reference_cells" / "execution_failed"
```

## 7. Implementation Plan

### Phase A: Documentation and Interface Contract

1. Add this improvement plan.
2. Update `docs/rare_cell_strategy_v14a.md` only after implementation is accepted.
3. Add planned audit fields to `docs/benchmark_panel.md` when code is ready.

### Phase B: SCEVAN Module Reintroduction

Implement a small SCEVAN wrapper in `R/06_infercnv_scoring.R` or a dedicated helper script sourced by R/06.

Responsibilities:

1. Build candidate cell set from InferCNV candidates plus configured rescue cells.
2. Build balanced WBC reference pool from low-CNV InferCNV reference cells.
3. Run SCEVAN only when enough candidates and references exist.
4. Catch package absence and runtime failures explicitly.
5. Write per-cell SCEVAN fields to `{sample_dir}/processed/{sid}_final_malignant_barcodes.csv`.
6. Cache SCEVAN outputs under `{sample_dir}/scevan/`.

Suggested output files:

```text
{sample_dir}/scevan/scevan_cell_calls.csv
{sample_dir}/scevan/scevan_run_metadata.json
{sample_dir}/processed/{sid}_final_malignant_barcodes.csv
```

### Phase C: Hierarchical Evidence Fusion

In `R/06_infercnv_scoring.R`, compute:

```text
InferCNV_Evidence
SCEVAN_Evidence
Expression_CNV_Evidence
BAF_CNV_Evidence
CNV_Evidence_Class
```

Do not collapse these immediately into only `Verified_Tumor` / `Refuted_Artifact`. Keep both the old compatibility field and the richer evidence fields.

Compatibility mapping:

| `CNV_Evidence_Class` | Compatibility `CNV_Verify_Status` |
|---|---|
| `Confident_CNV` | `Verified_Tumor` |
| `Supported_CNV` | `Verified_Tumor` |
| `Expression_Only_CNV` | `Not_Evaluated` or `Suspicious_Expression_CNV` if allowed |
| `BAF_Only_CNV` | `Not_Evaluated` or `Suspicious_BAF_CNV` if allowed |
| `BAF_Refuted_Expression_CNV` | `Refuted_Artifact` |
| `No_CNV_Evidence` | `Refuted_Artifact` when previously suspicious, otherwise `Not_Evaluated` |
| `CNV_Not_Evaluable` | `Not_Evaluated` |

If new status values are introduced, update all downstream consumers first. Otherwise preserve the existing three-state `CNV_Verify_Status` and place nuance in new fields.

### Phase D: R/08 Classification Consumption

In `R/08_clinical_report.R`, replace direct use of `CNV_Verify_Status == "Verified_Tumor"` with classification-specific CNV masks:

```text
z_aneu_for_classic_ctc
z_aneu_for_lp_ctc
z_aneu_for_unresolved
z_aneu_refuted
```

Initial recommended mapping:

```r
z_aneu_for_classic_ctc <- CNV_Evidence_Class %in% c("Confident_CNV", "Supported_CNV")
z_aneu_for_lp_ctc <- z_aneu_lenient & has_anchor_malignant_clone
z_aneu_for_unresolved <- z_aneu_lenient
```

Do not allow `Expression_Only_CNV` to become classic CTC / CTM by default.

### Phase E: Audit and Benchmark Integration

Add fields to `classification_complete` and `scripts/benchmark_summarize.py::_TRACKED_FIELDS`:

```text
z_aneu_confident_total
z_aneu_supported_total
z_aneu_expr_only_total
z_aneu_baf_only_total
z_aneu_refuted_total
expr_cnv_high_total
expr_cnv_moderate_total
expr_cnv_disagreement_total
baf_missing_expr_high_total
baf_refuted_expr_high_total
scevan_evaluable_total
scevan_positive_total
scevan_failed_total
scevan_skipped_total
```

Optional detailed fields:

```text
infercnv_positive_total
scevan_only_positive_total
infercnv_only_positive_total
numbat_high_total
numbat_moderate_total
numbat_negative_total
numbat_missing_total
```

## 8. Benchmark Criteria

This is a classification-strategy change. It requires the six-sample benchmark panel.

Minimum release criteria:

1. No unexplained FAIL samples.
2. Healthy negative controls must not gain classic CTC / CTM / LP-CTC calls.
3. `baf_refuted_expr_high_total` in healthy controls must be tracked and explained if nonzero.
4. Spike-in samples must not lose expected broad CTC recovery unless the loss is explicitly explained as prior false positive behavior.
5. Patient samples may shift unresolved pools, but any decrease in strong malignant classes must be explained by evidence-class deltas.
6. Any expectation-bound changes in `configs/benchmark_panel.yaml` must be committed with the strategy change.

Recommended specific warnings:

```yaml
benchmark_expectations:
  warning_fields:
    expr_cnv_disagreement_total:
      max_fraction_of_cells: 0.05
    baf_refuted_expr_high_total:
      healthy_negative_max: 0
    z_aneu_expr_only_total:
      healthy_negative_warn_max: 0
```

Exact thresholds should be calibrated from benchmark outputs rather than fixed before first run.

## 9. Failure and Degradation Rules

| Failure mode | Required behavior |
|---|---|
| SCEVAN package missing | Skip SCEVAN, set explicit fallback reason |
| SCEVAN too few candidates | Skip, preserve InferCNV + Numbat model |
| SCEVAN too few references | Skip, preserve InferCNV + Numbat model |
| SCEVAN execution failed | Log warning, write failure reason, do not silently mark negative |
| Numbat pileup missing | Set BAF evidence to `missing`, not `negative` |
| Numbat evaluated and p_cnv low | Set BAF evidence to `negative` |
| InferCNV/SCEVAN high but BAF negative | Demote strong malignant labels, expose as quality-control signal |

## 10. Report Language

Use restrained wording:

- "expression-CNV-supported"
- "BAF-supported"
- "not BAF-supported"
- "CNV evidence not evaluable"
- "visible unresolved CNV-like candidate"

Avoid implying that expression-only evidence is equivalent to orthogonal CNV confirmation.

Recommended descriptions:

| Evidence class | Report wording |
|---|---|
| `Confident_CNV` | CNV evidence supported by expression-CNV concordance and BAF signal |
| `Supported_CNV` | CNV evidence supported by at least one expression-CNV method and BAF signal |
| `Expression_Only_CNV` | expression-CNV signal without evaluable BAF support |
| `BAF_Only_CNV` | BAF CNV signal without expression-CNV concordance; requires lineage/context review |
| `BAF_Refuted_Expression_CNV` | expression-CNV signal not confirmed by BAF; treated as non-malignant for strong labels |

## 11. Open Questions

1. Should SCEVAN be implemented inside `R/06_infercnv_scoring.R` or as `R/06a_scevan_cnv.R`?
2. Which SCEVAN output field is most stable across package versions for per-cell tumor/diploid state?
3. Should `BAF_Only_CNV` ever rescue a strong label, or remain unresolved-visible until validated?
4. Should `Expression_Only_CNV` be allowed for spike-in recovery only, or also for disease-specific configurations?
5. How should clone-level LP-CTC behavior handle cells with BAF missing but expression-CNV high and strong tumor identity?

## 12. Initial Recommendation

Start conservatively:

1. Reintroduce SCEVAN only as an expression-CNV companion to InferCNV.
2. Add evidence-class fields without changing strong classification gates in the first probe run.
3. Run the benchmark and inspect:
   - `expr_cnv_disagreement_total`
   - `baf_refuted_expr_high_total`
   - `z_aneu_expr_only_total`
   - strong CTC / CTM / LP-CTC deltas
4. Only after benchmark review, decide whether `Expression_Only_CNV` or `BAF_Only_CNV` can influence any non-unresolved category.

This preserves the current Numbat-centered specificity while recovering SCEVAN's diagnostic value for expression-CNV concordance and failure-mode visibility.
