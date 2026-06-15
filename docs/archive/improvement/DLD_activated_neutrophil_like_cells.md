# DLD-Activated Neutrophil-like Cells: Improvement Plan

> Status: proposal / investigation plan  
> Date: 2026-05-01  
> Scope: pan-leukocyte immune stratification, neutrophil reference selection, InferCNV/Numbat false-positive control  
> Trigger sample: `RM260414-4`  
> Related strategy docs: `docs/pan_leukocyte_strategy_v4.md`, `docs/rare_cell_strategy_v14a.md`, `docs/numbat_integration_design.md`

## 1. Motivation

During V14a review of `RM260414-4`, a large group of cells previously interpreted as a Numbat clone with chromosome 19 loss changed behavior after CNV-reference changes. The earlier run called these cells as:

- Numbat `clone_opt = 2`
- genotype/state `GT_opt = 19a`
- `compartment_opt = tumor`
- `p_cnv > 0.5`
- consensus segment: chromosome 19, approximately 58.3 Mb, `del`

This produced 790 old `chr19-del` tumor-compartment cells. In the current final labeling, the same group is mostly no longer supported as malignant:

- 612 of the 790 cells are present in the current final CNV/label audit.
- 611 / 612 are `CNV_Verify_Status = Refuted_Artifact`.
- 610 / 612 are classified as `Observation / Diploid Baseline`.
- Only 1 cell is retained by an extreme-Z override, not by clone-level support.

The expression identity profile suggests these are not tumor cells but neutrophil-like cells:

- `Identity_Neutrophil > 0.1`: 765 / 790
- `Identity_Myeloid > 0.1`: 785 / 790
- `Identity_Immature_Neu > 0.05`: 81 / 790
- clean V14a `Immature_Neu` subset: 69 / 790
- approximate PMN-MDSC program score > 0.1: 313 / 790

The complexity profile is also compatible with neutrophil-like cells that are fragile or partially degraded:

- median `nCount_RNA`: 566.5 in the old chr19 group versus 1510.0 in all cells
- median `nFeature_RNA`: 364.5 in the old chr19 group versus 745.0 in all cells

This pattern raises a practical concern: a DLD-chip-enriched or DLD-chip-activated neutrophil-like state may be generating expression-CNV artifacts that look like broad chromosome-level copy-number changes.

## 2. Working Hypothesis

The old `chr19-del` group is best treated as:

> CNV-refuted neutrophil-like cells, enriched for PMN-MDSC-like and DLD-activation-compatible programs, with a smaller immature-neutrophil-like subset.

This is deliberately restrained. The data support a neutrophil-like background population, but do not yet prove a unique, biologically distinct DLD-chip activation state.

The plausible mechanism is:

1. DLD-chip handling enriches neutrophils and can activate or stress them.
2. Activated neutrophils have strong lineage-specific transcription, adhesion/degranulation/inflammatory programs, and often low RNA complexity.
3. InferCNV is expression-based, so low-complexity and lineage-skewed cells can show broad chromosome-window expression deviations relative to a mixed WBC reference.
4. Numbat can inherit or amplify this expression-CNV candidate set when BAF support is weak, reference choice is mismatched, or the candidate group is transcriptionally coherent.
5. The apparent chromosome 19 deletion is therefore likely an expression-state artifact unless supported by orthogonal DNA/BAF evidence.

## 3. Why InferCNV Was High

The high InferCNV score does not appear to be a clean tumor-like whole-genome CNV profile. In the old chr19 group:

- Median InferCNV burden is much higher than reference cells.
- The average chromosome 19 expression in the InferCNV matrix is lower than the reference mean, but only modestly.
- Chromosome 19 is not the dominant contributor to total InferCNV burden; chromosomes 1, 2, 17, 12, 6, 3, and 5 contribute more by median per-chromosome burden.
- Chromosome 19 median burden contributes only a minority of total burden in most cells.

Interpretation:

- The group has a broad expression-baseline mismatch rather than one clean malignant CNV event.
- The chr19 segment was a visible focus of the old Numbat solution, but the underlying problem is more general: neutrophil-like low-complexity expression structure can mimic CNV.

## 4. Proposed Terminology

Use the following term for the exploratory immune-background state:

- Internal key: `DLD_Activated_Neutrophil_like`
- Display label: `DLD-Activated Neutrophil-like`
- Chinese label: `DLD芯片激活中性粒样细胞`

This label must remain in the pan-leukocyte / background reference layer. It must not be added as a malignant rare-cell class.

Recommended report wording:

- "consistent with a DLD-chip activation-compatible neutrophil-like state"
- "CNV-refuted neutrophil-like background cells"
- "not sufficient to support malignant clone membership"
- "requires healthy DLD-chip control calibration"

Avoid stronger wording such as:

- "tumor-associated neutrophils" unless validated against patient/control context
- "malignant neutrophils"
- "clone-associated neutrophils" unless there is orthogonal CNV/BAF support
- "PMN-MDSC" for the whole group; PMN-MDSC should remain a functional subset call

## 5. Proposed Classification Layer

Add `DLD_Activated_Neutrophil_like` as a pan-leuko overlay, not as a mutually exclusive root lineage.

### 5.1 Candidate Entry Gate

A cell can enter the candidate pool when it has neutrophil-like identity:

- `Identity_Neutrophil` high by configured identity threshold, or
- `PanLeuko_Class == Ref_Neutrophil`, or
- clean V14a `Identity_Immature_Neu` positive, or
- high neutrophil marker program with low competing lineage signals.

Candidate neutrophil markers:

- mature / broad neutrophil: `FCGR3B`, `CSF3R`, `CXCR2`, `S100A8`, `S100A9`
- immature / primary granule subset: `MPO`, `ELANE`, `PRTN3`, `AZU1`, `CAMP`, `DEFA4`

### 5.2 Exclusion Gate

Exclude cells with strong evidence for another identity:

- epithelial-high
- endothelial-high
- stromal/CAF-high
- strong T/B/NK identity where neutrophil markers are likely ambient
- artifact-high
- high doublet score, unless explicitly reported as a doublet/aggregate state

The purpose is to prevent platelet-neutrophil aggregates, CTC-WBC clusters, or ambient RNA from being flattened into this category.

### 5.3 Activation-Compatible Evidence

A candidate should require activation/stress/degranulation evidence above within-sample background. Do not use a fixed universal marker threshold.

Candidate activation axes:

- inflammatory / NF-kB response: `CXCL8`, `IL1B`, `NFKBIA`, `TNFAIP3`
- immediate early / handling stress: `FOS`, `JUN`, `DUSP1`, `IER3`
- degranulation / antimicrobial program: `MMP9`, `LTF`, `LCN2`, `MPO`, `ELANE`
- adhesion / chip-contact compatible program: `ITGAM`, `ITGB2`

Platelet-contact markers can be recorded as context but should not be sufficient:

- platelet burden: `PPBP`, `PF4`, `ITGA2B`, `GP9`, `SELP`, `GP1BA`

Rationale: DLD-chip handling may induce adhesion/activation and platelet contact, but platelet RNA is also a common ambient and aggregate signal.

### 5.4 Complexity / CNV Artifact Risk Annotation

Record low-complexity risk separately:

- low `nCount_RNA`
- low `nFeature_RNA`
- high InferCNV burden but CNV-refuted by Numbat or BAF
- broad expression-CNV deviations across multiple chromosomes

This should produce an audit flag such as:

- `dld_activated_neu_cnv_artifact_risk_total`
- `dld_activated_neu_low_complexity_total`
- `dld_activated_neu_refuted_cnv_total`

## 6. Proposed Reference Layer

The more important improvement is not only a report label; it is a better reference design for expression-CNV workflows.

### 6.1 Reference Types

Split neutrophil references into separate groups where enough cells exist:

- `Ref_Neutrophil_Resting`
- `Ref_Neutrophil_DLD_Activated`
- `Ref_Neutrophil_Immature`

This is preferable to a single `Ref_Neutrophil` pool because activated neutrophils can have systematic chromosome-window expression deviations relative to mature resting neutrophils.

### 6.2 Control-Derived Reference Priority

Build the reference in this priority order:

1. Healthy DLD-chip WBC controls processed through the same pipeline.
2. Healthy donor plus spike-in controls, excluding spike-in and tumor-like cells.
3. Patient-internal low-risk cells only as a fallback.

Patient-internal fallback must be conservative:

- low CNV Z
- Numbat normal when available
- no tumor identity
- no epithelial/stromal/endothelial signal
- not in the suspicious CNV candidate set being evaluated
- not rescued by override rules

Rationale: using patient-internal activated neutrophils as reference can reduce false positives, but using the same suspect group as its own reference would hide real signals and create circular reasoning.

### 6.3 InferCNV Integration

Potential implementation points:

- `R/03_fetch_references.R`: assign `PanLeuko_Class` and `InferCNV_Reference` subtypes for resting, activated, and immature neutrophil-like cells.
- `R/05_run_infercnv.R`: include the new reference groups when they pass `thresholds.infercnv.min_ref_per_group`.
- `R/06_infercnv_scoring.R`: record whether a suspect cell's high CNV burden is dominated by DLD-activated neutrophil-like artifact risk.
- `R/08_clinical_report.R`: do not classify CNV-refuted activated neutrophil-like cells as tumor-like unresolved unless additional tumor identity exists.
- `R/09_pan_leuko.R`: report `DLD_Activated_Neutrophil_like` as an overlay and track it longitudinally.

## 7. Validation Plan

### 7.1 Discovery Panel

Start with samples that cover the observed phenomenon and negative controls:

- `RM260414-4`: observed old chr19-del / neutrophil-like artifact group
- `RM260414-2`: low mature neutrophil count but V14a neutrophil-like rescue signal
- healthy DLD-chip WBC samples with high neutrophil content
- spike-in controls with cancer cells, to make sure tumor recovery is not suppressed

### 7.2 What To Measure

For each sample, record:

- total `DLD_Activated_Neutrophil_like`
- fraction within neutrophil-like cells
- overlap with `Immature Neutrophil-like`
- overlap with PMN-MDSC-like score
- overlap with InferCNV high candidates
- overlap with Numbat-refuted candidates
- overlap with current CTC/CTM/LP-CTC candidates
- changes to CTC false positives in healthy controls
- changes to spike-in tumor recovery

### 7.3 Success Criteria

A useful implementation should:

- reduce neutrophil-driven InferCNV/Numbat false positives in healthy and patient backgrounds
- preserve known spike-in tumor calls
- avoid demoting true epithelial/NE/SCLC-P CTCs
- avoid inflating PMN-MDSC by labeling all activated neutrophils as suppressive
- make `RM260414-4` chr19-del-like cells visible as a CNV-refuted neutrophil-like artifact-risk population

### 7.4 Failure Criteria

Do not promote the strategy if:

- healthy controls gain tumor-like labels
- spike-in recovery drops without a clear reason
- patient tumor candidates are demoted solely because they share stress genes
- `DLD_Activated_Neutrophil_like` becomes a catch-all for low-quality cells
- benchmark expectations are relaxed after the fact

## 8. Benchmark Obligations

This proposal affects classification/reference behavior and therefore requires benchmark regression before promotion.

Minimum benchmark requirements:

- run the six-sample benchmark panel after implementation
- update `scripts/benchmark_summarize.py` tracked fields if new audit metrics are counted
- update `configs/benchmark_panel.yaml::benchmark_expectations` only in the same change and only with written justification
- attach `summary.md` Status matrix and Deltas-vs-previous to the change description
- treat unexplained regressions in healthy negative controls as release blockers

Because this may change InferCNV reference composition, validation should include:

- pre/post CNV candidate counts
- Numbat tumor/normal counts
- CTC/CTM/LP-CTC counts
- PMN-MDSC and neutrophil-like composition metrics

## 9. Implementation Sketch

### Phase A: Audit-Only Overlay

Add an audit-only `DLD_Activated_Neutrophil_like` score and count in `R/09_pan_leuko.R`.

No changes to InferCNV references yet.

Deliverables:

- count in pan-leuko metrics
- checkpoint surveillance row
- report table row when nonzero
- no effect on rare-cell calls

### Phase B: CNV Artifact-Risk Annotation

Add flags to `R/06_infercnv_scoring.R` or `R/08_clinical_report.R`:

- high InferCNV burden
- neutrophil-like identity
- DLD-activation-compatible score
- Numbat refuted or no BAF support

Deliverables:

- audit fields explaining why a candidate was demoted
- report note for CNV-refuted neutrophil-like groups

### Phase C: Reference Split

Split neutrophil references in `R/03_fetch_references.R` and allow InferCNV to consume:

- resting neutrophil reference
- DLD-activated neutrophil-like reference
- immature neutrophil-like reference

Deliverables:

- reference group counts
- minimum-cell safeguards
- benchmark comparison of InferCNV candidate shifts

### Phase D: Promotion or Rejection

Promote only if benchmark and control validation show reduced false positives without meaningful loss of tumor sensitivity.

If validation fails, keep the overlay as audit-only and do not use it for reference selection.

## 10. Current Interpretation For RM260414-4

Current best interpretation of the old chr19-del group:

- Mostly CNV-refuted neutrophil-like background cells.
- Strong broad neutrophil identity.
- Low RNA complexity relative to the full sample.
- PMN-MDSC-like program in a substantial subset.
- V14a `Immature_Neu` signal in a smaller subset.
- The old chromosome 19 loss is likely an expression-CNV artifact rather than a malignant clone.

Recommended wording:

> The previously observed chr19-loss-like cell group is most consistent with a CNV-refuted neutrophil-like population, enriched for activation/PMN-MDSC-compatible programs and low-complexity expression structure. A smaller subset shows immature-neutrophil-like features. This group should be modeled as a DLD-chip activation-compatible neutrophil background candidate rather than as a malignant clone unless supported by orthogonal BAF/DNA evidence.

