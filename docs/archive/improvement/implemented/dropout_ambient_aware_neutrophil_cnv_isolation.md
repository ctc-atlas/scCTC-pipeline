# Dropout / Ambient-aware Neutrophil CNV Isolation Plan

> Status: design note / implementation candidate  
> Date: 2026-05-19  
> Scope: InferCNV / Numbat false-positive control for neutrophil-like cells  
> Related: `docs/rare_cell_strategy_v15.md`, `docs/archive/improvement/implemented/chr19_systematic_cnv_false_positive.md`

## 1. Motivation

The 68-sample InferCNV diagnostic and the 12-sample targeted rerun showed that
the noisy-gene mask (`IG/TR/HLA/S100A/RP/MT`) is active, but expression-CNV
burden in healthy WBC controls remains high. The remaining signal is consistent
with cell-state and reference mismatch amplification, especially in
neutrophil-like / myeloid compartments and chr19-dominant residuals.

The next repair should avoid two failure modes:

1. Calling canonical host neutrophils malignant because of InferCNV / Numbat
   state artifacts.
2. Losing rare tumor / hybrid cells because epithelial markers drop out or are
   obscured by ambient immune RNA.

Therefore, neutrophil exclusion must be positive-evidence based and
dropout/ambient-aware.

## 2. Core Principle

Do not use absence of tumor markers as strong anti-tumor evidence.

`EPCAM`, `KRT*`, `MUC*`, `CEACAM5`, `ERBB2`, neuroendocrine markers, or other
tumor anchors can drop out in scRNA-seq. A cell should not be excluded from
malignancy review merely because those markers are not detected.

Instead, high-confidence neutrophil exclusion should require strong positive
neutrophil evidence plus lack of coherent tumor evidence:

- multiple canonical neutrophil genes are detected as a coordinated program;
- the signal is not driven only by ambient-prone inflammatory genes;
- tumor evidence, if present, is weak, isolated, or ambient-like rather than a
  coherent tumor lineage program.

## 3. Marker Evidence Design

### 3.1 Avoid Single-gene Decisions

Do not classify a cell as canonical neutrophil based on one marker. Use
module/rank evidence or multi-marker burden.

Recommended canonical neutrophil hard-negative evidence:

- receptor / membrane axis: `CSF3R`, `FCGR3B`, `CXCR2`, `CXCR1`, `CEACAM8`,
  `VNN2`;
- granulocyte program support: `MPO`, `ELANE`, `LTF`, `LCN2`, `AZU1`, `PRTN3`,
  `MMP8`, `MMP9`;
- existing pan-leukocyte labels: `Ref_Neutrophil`,
  `Ref_Neutrophil_DLD_Activated`, `Ref_Neutrophil_Immature`,
  `Ref_Neutrophil_Resting`.

`S100A8`, `S100A9`, `LYZ`, and related inflammatory genes are useful support
but should not be sufficient alone. They are prone to ambient RNA and shared
myeloid/inflammatory state effects.

### 3.2 Tumor Escape Hatch

Neutrophil-like cells must remain eligible for hybrid / doublet / ambiguous
review if any of the following are present:

- coherent epithelial or cancer-type anchor program across multiple genes;
- cancer-lineage signature score that is high relative to sample background;
- multiple chromosomes with BAF-supported CNV, not limited to chr19 or known
  artifact-prone regions;
- explicit doublet / aggregate evidence compatible with CTC-neutrophil
  interaction;
- prior report class such as CTC-cloaked, LP-CTC, CHC, CAML-like, or other
  rare-cell categories with independent tumor-supporting evidence.

These cells should not be directly marked as normal neutrophils. They should be
kept in an ambiguous/hybrid review pool with visible audit fields.

## 4. Proposed CNV Universe Handling

Split neutrophil-like cells into three operational classes before CNV evidence
is consumed for strong malignancy labels.

| Class | Definition | CNV handling |
|---|---|---|
| High-confidence canonical neutrophil | Strong multi-marker neutrophil program, `Ref_Neutrophil*` label, no coherent tumor escape signal | Exclude from InferCNV / Numbat reference and malignant observation universe; mark CNV as not evaluated for malignant calling |
| Probable neutrophil / myeloid-state artifact risk | Neutrophil or myeloid evidence present, but not enough for hard exclusion | Allow diagnostic CNV audit, but CNV-only evidence cannot produce strong malignant label |
| Neutrophil-like with tumor escape signal | Neutrophil evidence plus coherent tumor / hybrid / multi-chromosome CNV evidence | Keep as observation; route to hybrid / ambiguous review rather than automatic exclusion |

The key distinction is that canonical neutrophils are removed from malignant CNV
interpretation because they are positively identified as host immune cells, not
because tumor markers are absent.

## 5. BAF / Numbat Interpretation

BAF evidence should be used as orthogonal support, not as an unconditional
one-vote rule.

Strong artifact pattern:

- expression-CNV shows chr19 or another known artifact-prone region;
- BAF remains near 0.5 without convincing allelic imbalance;
- lineage evidence is canonical neutrophil / myeloid;
- tumor anchors are absent or isolated and ambient-like.

This pattern should downweight or refute expression-only CNV in downstream
classification.

Do not assume BAF near 0.5 proves normality in every context. scRNA BAF is
sparse, ASE/GC/mapping effects can distort chr19, and some real CNV events may
not show clean BAF separation. BAF must be interpreted with lineage and segment
context.

## 6. Implementation Candidates

1. Add a pre-CNV or R/06 helper that computes:
   - canonical neutrophil positive-evidence score;
   - ambient-prone inflammatory burden;
   - tumor-anchor coherence score;
   - hybrid / doublet escape flags.
2. Add explicit audit columns, for example:
   - `Canonical_Neutrophil_Hard_Negative`;
   - `Neutrophil_CNV_Artifact_Risk`;
   - `Neutrophil_Tumor_Escape_Flag`;
   - `CNV_Not_Evaluated_Canonical_Neutrophil`.
3. Modify InferCNV/Numbat candidate universe only for the hard-negative class:
   - exclude from reference;
   - exclude from malignant observation;
   - keep counts in audit/report summaries.
4. Keep probable and escape classes visible in CNV diagnostics, but prevent
   CNV-only evidence from directly creating a strong malignant label.
5. Validate in this order:
   - healthy WBC controls;
   - WBC + cancer-cell-line spike-ins;
   - patient samples;
   - six-sample benchmark panel.

## 7. Acceptance Criteria

- Healthy WBC `Verified_Tumor` and `Expression_Only_CNV` strong-label
  consumption decrease without hiding the residual audit burden.
- Spike-in cancer cell recovery does not drop unexpectedly.
- Patient samples retain cells with coherent tumor anchors or multi-chromosome
  BAF-supported CNV.
- Benchmark summary has no unexplained FAIL samples.
- Strategy docs and code stay synchronized in the same change.
