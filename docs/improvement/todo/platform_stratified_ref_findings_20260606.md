# Platform-stratified reference: investigation findings (NO-GO for production)

**Date**: 2026-06-06
**Branch**: `pr/platform-stratified-ref-20260605`
**Status**: investigation complete — strong-form hypothesis **refuted**; default-off infra landed, not wired to production.

## Hypothesis under test

The repo's `refute` layer (B.3 IFN / B.5 inflammasome / B.6 ref-confirmed-leuko vetoes +
Numbat ploidy verification) is elaborate. Could a **more rational, platform-matched
reference** make the CNV output clean enough upstream that refute becomes **largely
unnecessary** (pipeline simplification)?

Two forms:
- **Strong**: a better ref can *replace* refute (drive refute-off false positives ~0).
- **Weak**: a better ref can *reduce refute's burden* (fewer FP for refute to process).

## What was built (correct artifacts, default-off)

- `R/05_run_infercnv.R`: `infercnv.pooled_wbc_ref_by_platform: {droplet, microwell}` selector
  (platform-normalized droplet/microwell/xingeyuan_v3; default-off; rule-#9 no silent degrade).
- `R/10_build_pooled_wbc_ref.R`: `platform` column on `pooled_wbc_annot.csv`.
- `scripts/audit/build_platform_refs_curate.R`: provenance-driven healthy-donor curation
  (fixes 3 resolver traps: multi-valued platform, NA-source≠healthy, paired-microwell mislabel).
- Two healthy platform refs built. Notably the **microwell ref now carries lymphocytes**
  (T/NK/B from RM260506 Q6) — the production v3 mixed ref's microwell subset had **zero** lymph.

## How it was tested (and the methodological trap, hit 4×)

The conclusion hinges entirely on the **baseline** you compare against. Wrong baseline → wrong conclusion:

| Round | Comparison | Trap | Result |
|---|---|---|---|
| 1 | micro vs **v3-mixed** | baseline too *strong* (v3 big/tuned, already mixed) | false negative |
| 2–3 | micro vs **pure-droplet** (LOO, post-refute) | droplet is a *strawman* (90 generic neutrophils, no subtypes → missing-lineage garbage) | false positive (150 escapers) |
| — | suspect count "ref-independent" | artifact of R/06 **GMM adaptive threshold** absorbing the ref shift | overclaim |
| 4 | "optimal" ref (chip+cap+depth_match) | **3 changes at once; depth_match *hurt*** (Z>8 3→9, Z>3 37→120) | confounded |

The conclusion does **not** rest on any single (often confounded) run. It rests on two independent legs:

### Leg 1 — Biology (root cause)
The residual false positives are **activation-driven immune-imprinted cells**
(Hema_Imprint 96.9%; IFN / inflammasome programs). A **resting-WBC reference cannot
subtract an activation program that is present in the test cell but absent from the
reference.** This is why no baseline-subtraction reference can zero them — independent of
any single experiment.

### Leg 2 — The floor across the whole arc
Every reference tried — micro, mixed, optimal — leaves **~100–470 healthy WBC at CNV_Z>3**.
The **optimal** ref met the flip bar (Z>3<50 & Z>5<10) on **0/3** samples. Across all 9
(sid×arm), the only cell that qualifies is **RM260324-2 × microwell** (37/4) — but that sample
is intrinsically clean (low FP under *every* ref) and the "optimal" ref made it **worse**
(120/27), so it is not a "better ref → flip" result. On the two non-trivial samples the best
Z>3 anywhere is **136** (RM260323-2 optimal), still ~3× the bar, reached by no ref. At a strict
threshold (Z>8) all refs already give ~0–9 FP, so the hundreds are all weak-signal (Z>3–5)
activation cells.

## Conclusion

| Form | Conclusion |
|---|---|
| **Strong (ref replaces refute)** | **No.** Refute removes an activation-driven residual no reference can subtract. And with refute on, the production mixed ref already yields **0 final FP** → refute is necessary *and* sufficient. |
| **Weak (ref reduces refute's burden)** | **Inconsistent, not bankable.** One sample improved ~5×, one got worse. Not reliable enough to act on. |

**→ Keep refute. The reference-reconstruction line does not simplify the pipeline.**

## What this PR leaves

- **Default-off infrastructure** (`pooled_wbc_ref_by_platform` selector + `platform` annot column):
  correct, low-risk, no production config enables it. Kept as plumbing + investigation record.
- **The one banked win of the broader arc is `depth_match`** (already merged to master,
  separate PR). ⚠️ **Follow-up flag**: this investigation's data hints depth_match can push
  cells to *higher* CNV_Z (manufacture strong FP). It is default-off, so not urgent, but it is
  in the tree and warrants a focused check later.

## Boundary (do not over-generalize)

Tested on N=3 held-out healthy **Q115-microwell** (myeloid; no resolvable lymph). The lymph
side is constrained to 1 donor (RM260506) and was not independently tested. The conclusion is
"no evidence a better ref replaces refute, with a sound biological reason it can't" — not a
proof for every possible cohort.
