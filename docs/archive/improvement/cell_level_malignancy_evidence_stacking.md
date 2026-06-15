# Cell-Level Malignancy Evidence Stacking: Improvement Plan

> Status: proposal / implementation plan  
> Date: 2026-05-02  
> Scope: rare-cell malignancy evidence integration, LP-CTC sensitivity, unresolved tumor-like candidate ranking, V14a follow-up strategy  
> Related strategy docs: `docs/rare_cell_strategy_v14a.md`, `docs/archive/v14_plans/v14a_codex_plan.md`, `docs/archive/improvement/hierarchical_cnv_evidence_model.md`, `docs/numbat_integration_design.md`, `docs/benchmark_panel.md`  
> Proposed implementation files: `R/06_infercnv_scoring.R`, `R/08_clinical_report.R`, `configs/run_config.yaml`, `scripts/benchmark_summarize.py`

## 1. Motivation

V14a improves rare-cell specificity by repairing LP-CTC gate behavior and by adding stricter SCLC-P / immature-neutrophil identity handling. This is necessary because DLD-chip blood samples contain many activated, immature, low-complexity, or lineage-ambiguous leukocytes that can resemble tumor candidates under a single evidence layer.

However, using Numbat clone assignment as the main route to recover lineage-plastic malignant cells has limited sensitivity in very rare-cell settings:

1. Numbat may not evaluate every suspicious cell because pileup, allele coverage, or candidate bundle size is insufficient.
2. Very rare malignant cells may not form a stable clone structure, especially when only one or a few cells are present.
3. A clone-based LP-CTC rule asks whether candidate cells share a clone with classic CTC / CTM anchors, but some true tumor-like cells may have strong cell-intrinsic evidence without a usable clone anchor.
4. Numbat negative, Numbat missing, and Numbat low-confidence should not be collapsed into one downstream interpretation.

The proposed improvement is to shift part of the sensitivity problem from a clone-based question:

> Do these CTC-like cells share a Numbat clone?

to a cell-level evidence-stacking question:

> How strong is this individual cell's multi-dimensional malignant evidence stack?

This does not mean relaxing CTC labels immediately. The first goal is to produce a calibrated continuous or ordinal score that ranks suspicious cells, explains unresolved tumor-like pools, and highlights no-clone high-evidence candidates for review.

## 2. Design Principles

1. Keep V14a hard gates as the high-specificity classification layer.
2. Add a graded cell-level malignancy score as an evidence layer, not as an immediate replacement for `Final_Subtype`.
3. Treat CNV, identity, lineage distance, and anti-evidence as separate evidence families.
4. Use continuous values wherever possible rather than converting every tool into an early binary pass/fail.
5. Distinguish missing evidence from negative evidence.
6. Preserve healthy-control and spike-in calibration as release blockers for any score-to-label promotion.
7. Do not let a high score bypass strong blood-lineage anti-evidence unless the override rule is explicit, audited, and benchmarked.

## 3. Relationship To V14a

This proposal should be implemented after, or in parallel with, V14a as a non-label-changing audit layer.

V14a remains responsible for:

- strict classic CTC / CTM / mCTC gates;
- LP-CTC clone anchor count and clone purity requirements;
- `Immature_Neu` exclusion from LP-CTC;
- SCLC-P identity handling;
- exploratory clone-context immature-neutrophil audit.

The cell-level evidence score adds:

- ranking of no-clone or Numbat-missing suspicious cells;
- a continuous malignancy support summary for every rare-cell candidate;
- a safer explanation layer for `Tumor-like unresolved` and LP-like unresolved cells;
- a bridge from CNV-only reasoning toward multi-layer evidence.

Recommended initial consumption:

| Existing V14a category | Score use |
|---|---|
| Classic CTC / CTM | Report score as support, do not require it initially |
| LP-CTC | Use score for audit and sensitivity review, keep clone anchor rule initially |
| Tumor-like unresolved | Stratify into high / intermediate / low evidence |
| No-clone LP-like candidates | Keep unresolved, but rank by score |
| Immature-neutrophil-like / activated lymphocyte-like cells | Apply anti-evidence penalty or veto before any promotion |

## 4. Evidence Families

### 4.1 CNV Evidence

CNV should contribute as continuous support, not only as `z_aneu`.

Recommended inputs:

```text
CNV_Z_Score
CNV_Burden
InferCNV_Evidence_Class
Numbat_p_cnv
Numbat_Compartment
Numbat_Evaluable
SCEVAN_Aneu_Confidence
SCEVAN_Evaluable
CNV_Evidence_Class
```

`docs/archive/improvement/hierarchical_cnv_evidence_model.md` should define the upstream CNV vocabulary. This plan consumes that vocabulary and converts it into cell-level evidence.

Initial score components:

| Component | Direction | Notes |
|---|---:|---|
| InferCNV deviation magnitude | positive | Use robustly scaled continuous `CNV_Z_Score` or expression-CNV class |
| Numbat `p_cnv` | positive when high | Missing is neutral / reduced confidence, not negative |
| SCEVAN aneuploid confidence | positive when high | Expression-CNV tier; not fully independent from InferCNV |
| Numbat refutation | strong negative | If evaluated and negative, should down-weight expression-only CNV |

### 4.2 Tumor Identity Evidence

Identity evidence asks whether the cell carries a plausible solid-tumor program.

Recommended inputs:

```text
Identity_Epithelial
Identity_Neuroendocrine
Identity_SCLC_P
AUCell_SCLC_A
AUCell_SCLC_N
AUCell_SCLC_P
AUCell_SCLC_Y
Tumor_Identity_aMAD
```

Potential components:

| Component | Direction | Notes |
|---|---:|---|
| Epithelial identity aMAD distance | positive | Strong for classic CTC |
| NE identity aMAD distance | positive | Important for SCLC / NE-CTC |
| SCLC-P identity aMAD distance | positive | Strict identity axis in V14a |
| SCLC subtype AUCell scores | supportive | Phenotype-level only unless validated |
| Tumor identity diversity | weak positive | Multiple tumor-compatible axes can strengthen review priority |

SCLC-Y should remain phenotype-level in V14a because of healthy WBC background risk. If it is used in the score, it should be a weak supportive component with endothelial / stromal / activated-myeloid anti-evidence safeguards.

### 4.3 Blood-Lineage Distance Evidence

This layer asks whether the candidate is far from known blood-lineage anchors, not whether it shares a lineage with other CTCs.

Recommended inputs:

```text
Identity_Myeloid
Identity_Lymphoid
Identity_Neutrophil
Identity_B
Identity_T
Identity_NK
Identity_Megakaryocyte
Identity_Endothelial
mtDNA_Blood_Lineage_Distance
Blood_Anchor_Distance
```

Design notes:

- The preferred question is: "Is this cell far from known blood-lineage anchor distributions?"
- Do not use "shared lineage with other CTCs" as a requirement.
- Low RNA complexity can create artificial distance from all anchors, so distance evidence must be conditioned on QC capacity.
- mtDNA distance should start as optional support. Missing or low-coverage mtDNA evidence should not be treated as benign evidence.

### 4.4 Anti-Evidence

Anti-evidence is essential because DLD-chip samples contain many leukocyte states that can look tumor-like under one layer.

Recommended inputs:

```text
Hema_Imprint_Strength
Identity_Immature_Neu
Activated_Lymphocyte_Score
DLD_Activated_Neutrophil_like
Platelet_MGK_Score
Doublet_Score
Ambient_Risk
Low_Complexity_Risk
```

Potential anti-evidence:

| Component | Direction | Notes |
|---|---:|---|
| Hema imprint strength | negative | Especially when tumor identity is weak |
| Immature-neutrophil score | strong negative / veto | Protects LP-CTC specificity |
| Activated lymphocyte score | negative | Prevents activated T/NK/B states entering tumor-like pools |
| Platelet / MGK dominance | negative | Protects MGK and platelet-rich artifacts |
| High doublet score | context-dependent | Can support CTM / CHC but weakens single-cell identity |
| Low-complexity / ambient risk | negative | Especially for expression-CNV-only candidates |

Activated lymphocyte anti-evidence should be added explicitly because activated lymphocytes can carry stress, interferon, cytotoxic, and adhesion programs that overlap with tumor inflammation signatures.

## 5. Proposed Score Structure

### 5.1 Raw Subscores

Create four robustly scaled subscores per candidate cell:

```text
CNV_Evidence_Score
Tumor_Identity_Score
Blood_Distance_Score
Anti_Evidence_Score
```

All subscores should be calculated relative to within-run or control-derived backgrounds:

- aMAD distance from anchor distributions;
- percentile or rank within healthy WBC background;
- calibrated spike-in recovery distributions;
- explicit missingness indicators.

Do not use hard-coded biological thresholds as the final source of truth.

### 5.2 Composite Score

Initial composite:

```text
Cell_Level_Malignancy_Score =
  w_cnv      * CNV_Evidence_Score +
  w_identity * Tumor_Identity_Score +
  w_distance * Blood_Distance_Score -
  w_anti     * Anti_Evidence_Score
```

Recommended starting posture:

- CNV and tumor identity should carry the largest positive weights.
- Blood-lineage distance should be supportive but not decisive alone.
- Anti-evidence should be allowed to strongly downgrade the final score.
- Numbat missing should reduce confidence but should not zero out the score.
- Numbat refuted should apply a strong penalty unless there is a pre-registered rescue reason.

The first implementation can avoid fixed numeric clinical thresholds by emitting score percentiles and ordinal bins:

```text
Malignancy_Evidence_Tier:
  High
  Intermediate
  Low
  Blood-lineage favored
  Not evaluable
```

### 5.3 Candidate Universe

Do not score every background WBC by default in the first implementation. Start with an audit candidate universe:

- classic CTC / CTM / mCTC;
- LP-CTC;
- tumor-like unresolved cells;
- Numbat tumor-compartment residual cells;
- no-clone LP-like candidates;
- high tumor identity but CNV-missing cells;
- high CNV but lineage-ambiguous cells.

After performance is acceptable, the score can be expanded to all cells for quality-control plots.

## 6. Classification Consumption Rules

### 6.1 Initial Non-Label-Changing Mode

In the first release, the score should not change `Final_Subtype`.

It should only add:

```text
Cell_Level_Malignancy_Score
Malignancy_Evidence_Tier
CNV_Evidence_Score
Tumor_Identity_Score
Blood_Distance_Score
Anti_Evidence_Score
Malignancy_Score_Missingness
Malignancy_Score_Audit
```

Report usage:

- show score distribution for CTC-family and unresolved tumor-like candidates;
- rank unresolved candidates by evidence tier;
- explain no-clone LP-like sensitivity limitations;
- flag high anti-evidence cells separately.

### 6.2 Future Label-Changing Mode

Only after benchmark and cohort validation should score thresholds affect labels.

Possible future additions:

| Proposed label / pool | Requirement |
|---|---|
| `High-evidence tumor-like unresolved` | High score, no strong blood-lineage veto, insufficient for CTC label |
| `No-clone LP-like high evidence` | High score + hema imprint + tumor/CNV evidence, Numbat clone missing |
| `Score-supported LP-CTC` | Requires separate validation before replacing clone anchor rule |

Do not promote a score-high cell to CTC / LP-CTC solely because the composite score is high. Promotion requires a documented rule, healthy-control false-positive review, spike-in sensitivity review, benchmark audit fields, and matching strategy-doc updates.

## 7. Required Audit Fields

Add summary fields to `classification_complete` before any benchmark comparison:

```text
malignancy_score_evaluable_total
malignancy_score_high_total
malignancy_score_intermediate_total
malignancy_score_low_total
malignancy_score_blood_favored_total
malignancy_score_not_evaluable_total
unresolved_high_malignancy_score_total
lp_like_no_clone_high_score_total
anti_evidence_high_total
numbat_missing_high_score_total
numbat_refuted_high_score_total
```

Optional distribution fields:

```text
malignancy_score_median_ctc_family
malignancy_score_median_unresolved
malignancy_score_p95_background_wbc
malignancy_score_max_healthy_background
```

These fields should be added to:

- `R/08_clinical_report.R::classification_complete`;
- `scripts/benchmark_summarize.py::_TRACKED_FIELDS`;
- `docs/benchmark_panel.md`;
- `configs/benchmark_panel.yaml::benchmark_expectations` once calibration bounds are available.

## 8. Validation Plan

### 8.1 Healthy Controls

Primary question:

> How many healthy-control WBCs enter high or intermediate malignancy evidence tiers?

Release expectations:

- high-tier healthy WBC count should be near zero or explicitly explained;
- immature-neutrophil, activated lymphocyte, and platelet/MGK anti-evidence should suppress common false-positive modes;
- Numbat-missing high-score cells in healthy controls require manual review before promotion.

### 8.2 Spike-In Controls

Primary question:

> Does the score rank known spike-in tumor cells above healthy WBC background even when one evidence layer is missing?

Use spike-in controls to tune:

- CNV missing penalty;
- identity/CNV weights;
- score tier boundaries;
- no-clone high-evidence behavior.

Spike-in validation should report false-negative risk separately for:

- epithelial-positive tumor cells;
- NE/SCLC-like tumor cells if available;
- low epithelial / lineage-plastic tumor-like cells if available.

### 8.3 Patient Samples

Primary question:

> Does the score explain existing CTC / LP-CTC / unresolved pools without inflating clinical claims?

Patient review should focus on:

- high-score unresolved cells;
- high-score no-clone LP-like candidates;
- score-high but anti-evidence-high cells;
- score-high Numbat-refuted cells;
- concordance with CNV segment burden and tumor identity axes.

## 9. Implementation Phases

### Phase 1: Non-Label-Changing Audit Layer

1. Define evidence input fields and missingness states.
2. Compute four subscores in `R/08_clinical_report.R`.
3. Add per-cell metadata fields and audit summary counts.
4. Add benchmark tracking fields without enforcing strict bounds.
5. Add report table / supplemental CSV for high-score unresolved candidates.

### Phase 2: Benchmark Calibration

1. Run six-sample benchmark.
2. Compare healthy control high-score counts.
3. Compare spike-in score distributions against known tumor labels.
4. Review patient unresolved candidates manually.
5. Add warn bounds to `configs/benchmark_panel.yaml`.

### Phase 3: Controlled Consumption

Only if Phase 1/2 pass:

1. Add `High-evidence tumor-like unresolved` as a visible but restrained category.
2. Keep it separate from CTC counts.
3. Add report language that states it is tumor-like evidence, not definitive CTC.
4. Re-run benchmark and update `docs/rare_cell_strategy_v14a.md` in the same change.

### Phase 4: Potential LP-CTC Sensitivity Extension

Only after additional validation:

1. Evaluate whether no-clone high-score LP-like candidates can enter a distinct LP-like suspicious category.
2. Do not merge this with canonical LP-CTC unless false-positive risk is controlled in healthy samples.
3. Require explicit audit fields for every score-based promotion.

## 10. Reporting Language

Recommended language:

- "cell-level evidence score"
- "graded malignant-evidence support"
- "tumor-like unresolved candidate"
- "not sufficient for CTC classification"
- "Numbat missing, not Numbat negative"
- "blood-lineage anti-evidence present"

Avoid language that implies definitive malignant origin from the score alone.

Example interpretation:

> This cell has high tumor-like evidence by CNV and SCLC-P identity, but lacks evaluable Numbat clone support and retains moderate hema imprint. It should be retained as high-evidence tumor-like unresolved rather than counted as LP-CTC.

## 11. Open Questions

1. Should the first score be a simple weighted sum, an ordinal rule table, or a calibrated logistic model trained on healthy/spike-in labels?
2. What is the minimum QC capacity required before blood-lineage distance is interpretable?
3. Should mtDNA distance be implemented immediately or deferred until coverage reliability is audited?
4. Should activated lymphocyte anti-evidence be a new UCell identity axis or an AUCell phenotype module?
5. What patient-sample manual review table is sufficient before score-based categories become report-visible?

## 12. Recommended Next Step

Implement Phase 1 as an audit-only extension after the V14a gate repairs are stable. This gives the pipeline a sensitivity-oriented evidence layer without weakening the current specificity contract.
