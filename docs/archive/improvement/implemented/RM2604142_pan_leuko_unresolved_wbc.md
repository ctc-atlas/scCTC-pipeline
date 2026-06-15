# RM260414-2 Pan-Leuko Unresolved WBC: Observation And Improvement Plan

> Status: investigation note / improvement proposal  
> Date: 2026-05-02  
> Scope: `R/09_pan_leuko.R`, pan-leukocyte composition denominator, unresolved WBC-like cells, DLD-activated neutrophil-like overlay  
> Trigger sample: `RM260414-2`  
> Related strategy docs: `docs/pan_leuko_strategy_v5.md`, `docs/rare_cell_strategy_v15.md`, `docs/archive/improvement/DLD_activated_neutrophil_like_cells.md`

## 1. Background

`RM260414-2` is a small-cell lung cancer patient sample processed through the RM260414 V14a workflow. The sample has:

- CellBender detected cell barcodes: 23,292
- cells exported through bridge / present in the Seurat object: 21,955
- final rare-cell report background WBC count: 20,530
- latest pan-leuko interpreted WBC count: 9,919

The latest pan-leuko table is:

`/path/to/scRNA-results/RM260414-2/clinical_metrics/PT_RM260414_RM260414-2_Pan_Leuko_Metrics_R.csv`

In that table, the neutrophil-like layer is no longer collapsed to the old mature `Ref_Neutrophil` count. V14a rescue reports:

- `Neutrophils`: 1,023 / 9,919 WBC (10.31%)
- `Immature Neutrophil-like`: 938 / 1,023 neutrophil-like cells
- `PMN-MDSC`: 190 / 1,023 neutrophil-like cells
- `DLD-Activated Neutrophil-like`: 331 / 1,023 neutrophil-like cells

This fixes the earlier misleading impression that RM260414-2 had only 88 neutrophils. However, the pan-leuko interpreted WBC denominator is still much smaller than the final report background WBC count.

## 2. Main Observation

The current pan-leuko composition layer explains only part of the WBC-like background:

| Quantity | Count | Fraction of 21,955 analyzed cells |
|---|---:|---:|
| Total analyzed cells | 21,955 | 100.0% |
| Latest pan-leuko interpreted WBC | 9,919 | 45.2% |
| Not included in pan-leuko WBC composition | 12,036 | 54.8% |

The 12,036 cells outside the pan-leuko WBC denominator split into two major sources when applying the current `R/09_pan_leuko.R` logic:

| Source | Count | Interpretation |
|---|---:|---|
| Absent from `RM260414-2_infercnv_metadata.csv` | 7,933 | Not available to the pan-leuko reference/observation metadata layer |
| Present in metadata but not classified as T/B/NK/monocyte/neutrophil reference | 4,103 | Mostly `Observation` / low-confidence background |

This means the large unresolved fraction is not mainly caused by rare-cell calls. It is mostly a pan-leuko input/labeling denominator issue.

## 3. What The Unresolved Cells Look Like

The unresolved cells do not look like a large non-WBC epithelial tumor population. Marker summaries support a WBC-like, mostly myeloid/low-confidence background:

- `PTPRC` remains present in unresolved cells.
- `LYZ`, `LST1`, `FCN1`, and `MS4A7` are present, supporting myeloid/monocyte-like or leukocyte-like identity.
- epithelial markers such as `EPCAM` and `KRT8` are near zero on average.
- erythroid markers such as `HBA1` and `HBB` are low.
- mature neutrophil markers such as `FCGR3B`, `CXCR2`, `MPO`, and `ELANE` are not uniformly high.

Median QC/identity behavior from the exploratory check:

| Group | Count | Median nCount | Median nFeature | Median myeloid identity | Median neutrophil identity |
|---|---:|---:|---:|---:|---:|
| pan-leuko WBC | 9,919 | 2,843 | 1,308 | 0.545 | 0.455 |
| not in pan-leuko WBC | 12,036 | 3,382 | 1,436 | 0.539 | 0.405 |
| absent from inferCNV metadata | 7,933 | 3,759 | 1,542 | 0.554 | 0.446 |
| metadata observation / not WBC reference | 4,103 | 2,724 | 1,235 | 0.506 | 0.335 |

These values suggest that many unresolved cells are not poor-quality debris. They are often WBC-like and myeloid-like, but not assigned to an interpretable pan-leuko compartment.

## 4. DLD-Activated Neutrophil-like Signal

The formal current count should remain:

| Scope | Count |
|---|---:|
| Strict `DLD-Activated Neutrophil-like` in formal neutrophil-like pool | 331 |
| Formal neutrophil-like pool | 1,023 |
| Fraction within neutrophil-like pool | 32.36% |

This strict call is appropriate because the current overlay is designed to run only within the neutrophil-like pool. It should not be interpreted as all DLD-activation-like signal present in the sample.

An exploratory calculation on the 12,036 cells outside pan-leuko WBC found:

| Exploratory rule | Count | Interpretation |
|---|---:|---|
| Apply neutrophil-like-pool DLD activation thresholds directly to unresolved cells | 6,911 | Very broad DLD-activation-like signal; too permissive for formal neutrophil calls |
| Recalibrate DLD activation thresholds within unresolved cells themselves | 46 | High outlier subset within unresolved background |

The large difference between 6,911 and 46 is important. It means many unresolved cells share inflammatory/stress/degranulation/adhesion signal relative to the strict neutrophil-like reference, but the unresolved pool has its own high background. Therefore, these cells should not be bulk-labeled as DLD-activated neutrophils without an entry gate that first establishes WBC-like and neutrophil/myeloid-like identity.

## 5. Working Interpretation

The current best interpretation is:

> RM260414-2 contains a large WBC-like, mostly myeloid/activated background that is under-described by the current pan-leuko composition denominator. The formal DLD-activated neutrophil-like count is 331, but additional unresolved WBC-like cells carry DLD-activation-compatible signal and need a separate candidate/audit layer rather than immediate promotion into strict neutrophil calls.

This interpretation is more restrained than saying the sample has thousands of DLD-activated neutrophils. It is also more accurate than saying the sample has only 9,919 WBC or only 331 activated neutrophil-like cells.

## 6. Why This Matters

The current output can mislead downstream interpretation in three ways:

1. **WBC denominator shrinkage**  
   `Total WBC = 9,919` in pan-leuko may be read as the total WBC-like cell count, even though the rare-cell report has `background_wbc = 20,530`.

2. **Myeloid composition distortion**  
   Many WBC-like cells with myeloid/neutrophil-compatible signal are outside the composition layer. This can bias monocyte, DC, neutrophil, and PMN-MDSC fractions.

3. **DLD activation under-reporting or over-expansion risk**  
   The strict overlay reports 331 cells. Directly expanding the overlay to unresolved cells would report thousands, but that would mix activated myeloid, low-confidence leukocyte, and possible neutrophil-like biology. A controlled intermediate layer is needed.

## 7. Proposed Optimization

### 7.1 Use full Seurat cells as the pan-leuko audit denominator

`R/09_pan_leuko.R` should treat all cells in `processed/<sid>_normalized.rds` as the starting audit universe. `processed/<sid>_infercnv_metadata.csv` should provide reference labels where available, but should not be the only source of cells eligible for WBC-like audit categories.

Recommended output denominators:

- `total_analyzed_cells`
- `rare_report_background_wbc`
- `pan_leuko_interpreted_wbc`
- `unresolved_wbc_like`
- `unresolved_myeloid_like`
- `non_wbc_rare_or_artifact`

### 7.2 Add explicit unresolved WBC-like categories

Cells not assigned to T/B/NK/monocyte/neutrophil reference compartments should be audited into explicit categories instead of disappearing from the pan-leuko denominator.

Suggested categories:

- `Unresolved WBC-like`
- `Unresolved Myeloid-like`
- `Unresolved Activated Myeloid/Neutrophil-like`
- `Unresolved non-WBC / artifact-risk`

Candidate `Unresolved WBC-like` entry evidence:

- positive `PTPRC` or `Identity_Hema_Imprint`
- or myeloid markers such as `LYZ`, `LST1`, `FCN1`, `S100A8`, `S100A9`, `MS4A7`
- low competing epithelial/endothelial/stromal/erythroid/artifact signal
- doublet score below the configured soft threshold

### 7.3 Split DLD activation into strict and expanded audit layers

Keep the current strict overlay:

- `DLD-Activated Neutrophil-like, strict`
- applies only within the formal neutrophil-like pool
- current RM260414-2 count: 331

Add a separate exploratory/audit category:

- `DLD-Activated Myeloid/Neutrophil-like candidate`
- applies within `Unresolved WBC-like` or `Unresolved Myeloid-like`
- requires DLD activation axis support plus myeloid/neutrophil-like identity support
- must not be counted as formal neutrophils or PMN-MDSC unless additional lineage gates pass

This gives the report a place to show the large DLD-activation-compatible signal without overcalling it.

### 7.4 Build a myeloid-first hierarchy

For RM260414-2-like samples, a direct `Ref_Monocyte` versus `Ref_Neutrophil` split is too brittle. A more stable hierarchy would be:

1. establish `WBC-like`
2. establish `Myeloid-like total`
3. split into mature neutrophil, immature neutrophil-like, monocyte-like, DC-like, and unresolved activated myeloid/neutrophil-like
4. overlay PMN-MDSC, M-MDSC, TAM-like, antigen-presentation-low, and DLD-activated programs

This avoids forcing mixed or activated myeloid states into a single reference label too early.

### 7.5 Report interpretation coverage

The pan-leuko report should include an interpretation coverage block:

| Field | Meaning |
|---|---|
| `total_analyzed_cells` | full Seurat object cell count |
| `pan_leuko_interpreted_wbc` | cells assigned to current interpretable immune compartments |
| `unresolved_wbc_like` | WBC-like cells not assigned to detailed compartments |
| `unresolved_myeloid_like` | myeloid-like unresolved subset |
| `dld_activated_neutrophil_like_strict` | current formal strict count |
| `dld_activated_myeloid_neutrophil_like_candidate` | expanded candidate/audit count |

This makes it clear when a sample has a high unresolved fraction and prevents the WBC denominator from being misunderstood.

## 8. Validation Plan

Because this is a classification strategy change, validation should follow benchmark discipline.

Minimum validation:

1. Parse check `R/09_pan_leuko.R`.
2. Rerun `pan_leuko` for `RM260414-2`, `RM260414-3`, and `RM260414-4`.
3. Confirm RM260414-2 reports:
   - formal strict DLD-activated neutrophil-like count separately from expanded candidates
   - a much lower invisible/unaccounted fraction
   - explicit unresolved WBC-like and unresolved myeloid-like counts
4. Confirm RM260414-4 remains consistent with prior DLD-neutrophil artifact-risk interpretation.
5. Run the six-sample benchmark panel before promotion.

Specific false-positive checks:

- Healthy unspiked samples should not acquire large strict DLD-activated neutrophil-like counts.
- Expanded candidate counts may exist, but must be labeled as candidates and should not alter malignant or rare-cell counts.
- The expanded candidate layer must not change InferCNV reference selection unless a separate, benchmarked reference strategy change is proposed.

## 9. Current Recommended Reporting Language

Recommended wording for RM260414-2 before implementation:

> RM260414-2 has 331 strictly defined DLD-activated neutrophil-like cells within the current neutrophil-like pool. A much larger set of unresolved WBC-like/myeloid-like cells carries DLD-activation-compatible inflammatory/stress/degranulation/adhesion signal, but these cells should currently be reported as unresolved activated myeloid/neutrophil-like candidates rather than formal DLD-activated neutrophils.

Avoid saying:

- "RM260414-2 has only 331 DLD-activated neutrophils" without mentioning the unresolved candidate pool.
- "RM260414-2 has 6,911 DLD-activated neutrophils" without a lineage entry gate.
- "Half the sample is non-WBC" based only on the pan-leuko denominator.

## 10. Open Questions

1. Should `Unresolved WBC-like` be included in the pan-leuko `Total WBC` denominator, or shown as a sibling denominator?
2. Should `Unresolved Myeloid-like` contribute to absolute proxy calculations, or only to audit coverage?
3. Which healthy DLD-chip controls define acceptable expanded DLD-activation candidate background?
4. Should the strict DLD-activated neutrophil-like threshold continue to be calibrated only within `pmn_cells`, or should it be calibrated against a broader myeloid-like background?
5. Can the metadata generation step be changed so `infercnv_metadata.csv` preserves all cells with explicit labels, instead of leaving 7,933 cells absent from the pan-leuko metadata universe?
