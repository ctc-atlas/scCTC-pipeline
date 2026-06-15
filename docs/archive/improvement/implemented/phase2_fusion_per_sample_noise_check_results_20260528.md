# Phase 2 fusion caller — per-sample noise distribution check (A.1 results)

**Date**: 2026-05-28
**Status**: A.1 RESOLVED — per-sample noise confounder confirmed in the RAW gate,
fully absorbed by the already-merged position-level filters; **no sample-normalized
threshold needed before GA**.
**Task**: A.1 of `docs/improvement/todo/phase2_fusion_per_sample_noise_check.md`
**Scope**: GA pre-check for the Phase 2 fusion caller. Does NOT block current
EXPERIMENTAL use. A.2 (caller is still N=1 validated — only CTC-20260101-1
CD74-ROS1) is a data-layer problem out of scope here.

## 1. Question

`scripts/clinical_genomics/chimeric_scan_panel.py` calls panel fusions from
`Chimeric.out.junction` using an absolute threshold (`>=3 reads`, or `>=3
molecules` when a STARsolo BAM is supplied) on the highest-read 10bp bin per
fusion. The 2026-05-26 back-splice audit found **800× per-sample variation** in
raw back-splice cluster count across this cohort. Lessons §0.16 warns that any
cross-sample caller with >100× noise spread cannot trust an absolute threshold.

A.1 asks: **is the per-sample passing-fusion count correlated with sample-level
chimeric noise (or sequencing depth)?** If yes, the absolute threshold carries a
per-sample confounder and a sample-normalized gate is warranted.

## 2. Reframing vs the original spec

The 2026-05-26 spec worried that a high-noise sample "cumulatively emits more
fusion candidates than expected". That framing does not map to the caller as
shipped: `chimeric_scan_panel.py` emits **exactly one row per panel fusion** (the
single highest-read bin; `for name in sorted(fusions)` at line 372), so per-sample
row count is structurally capped at the panel size (13) and cannot pile up.

The noise-relevant metric is therefore **how many of those 13 top bins clear the
gate**, not how many rows are emitted. This check measures two such counts per
sample:

- `n_topbin_ge3_raw`: top bin >= 3 reads (raw gate only)
- `n_topbin_ge3_filtered`: top bin >= 3 reads AND not blacklisted, not
  low-complexity (homopolymer >=8bp in ±20bp), not interspersed-repeat
  (SINE/LINE/LTR/DNA in ±5bp) — i.e. the three position-level filters now merged
  (§3.1 UMI, §3.2 BCR panel, §3.3 repeat; commits 584f0af / 5687d85 / af0c196)
  plus the §0.11 low-complexity filter.

`n_topbin_ge3_filtered` reproduces the caller's `passes_filter` byte-for-byte
(the gate functions are imported from `chimeric_scan_panel.py`, not
reimplemented) **minus the UMI molecule-dedup gate (§3.1)**. The UMI gate can
only LOWER the passing count, so `n_topbin_ge3_filtered` is an **upper bound** on
the real GA caller's per-sample passing-fusion count.

## 3. Method

- Cohort: **79 / 93** samples that currently have a `Chimeric.out.junction`
  (`/path/to/scRNA-results/_chimeric_audit/<sid>/`). The 14 `NO_CHIMERIC`
  samples need STARsolo `--chimOutType Junctions` backfill (TODO §3.6) — see §6
  caveat.
- Scanner: `scripts/audit/fusion_noise/per_sample_noise_scan.py`. An awk pass
  (C-speed over 304 GB) filters reads landing in any of the 13 fusion partner-pair
  windows (both orientations, mirroring `in_region()`), bins them to 10bp, and
  emits the per-sample junction-record total. Python aggregates the top bin per
  fusion and applies the imported gate functions (~13 faidx + ~13 tabix calls
  per sample). 79 samples, 8 workers, ~20 min wall.
- Noise proxies (measuring different things):
  - `junction_records`: total `Chimeric.out.junction` records — genome-wide
    chimeric burden the caller iterates (correlates with library depth)
  - `backsplice_clusters`: from the 2026-05-26 back-splice audit summary —
    genome-wide back-splice-specific clustering (50bp–2Mb, same-chr)
  - `in_panel_reads`: chimeric reads in >=1 fusion partner window — the
    **panel-specific** noise, directly relevant to fusion-caller behavior
  - `n_input_reads`: STAR `Log.final.out` library size — depth confounder
- Analysis: `scripts/audit/fusion_noise/analyze_noise_correlation.py` (Spearman).
- Per-sample TSV (committed copy):
  `docs/archive/improvement/implemented/phase2_fusion_per_sample_noise_20260528.tsv`
  (run-time copy at `/path/to/scRNA-results/_fusion_noise_check_20260528/per_sample_fusion_noise.tsv`)

## 4. Results

### 4.1 Per-sample spread (fold range, positive values only)

| Metric | min | max | fold |
|---|---|---|---|
| junction_records (genome-wide chimeric) | 454,907 | 95,232,648 | **209×** |
| backsplice_clusters (genome-wide back-splice) | 230 | 186,842 | **812×** |
| in_panel_reads (PANEL-specific noise) | 4 | 413 | **103×** |
| n_input_reads (sequencing depth) | 3,363,624 | 477,496,881 | **142×** |

### 4.2 Candidate-count distribution

| Metric | min | max | mean | samples with >0 |
|---|---|---|---|---|
| n_topbin_ge3_raw | 0 | 3 | 1.11 | 77 / 79 |
| n_topbin_ge3_filtered | 0 | 1 | 0.01 | **1 / 79** |

Raw breakdown: 0 candidates → 2 samples, 1 → 68, 2 → 7, 3 → 2. The single
`filtered > 0` sample is **CTC-20260101-1** (the validated CD74-ROS1 true
positive); all other 78 samples drop to 0 after the position filters.

### 4.3 Spearman correlations (rho, p, n)

| candidate metric | vs proxy | rho | p | n |
|---|---|---|---|---|
| n_topbin_ge3_raw | junction_records | +0.226 | 0.046 \* | 79 |
| n_topbin_ge3_raw | backsplice_clusters | +0.137 | 0.229 | 79 |
| n_topbin_ge3_raw | in_panel_reads | +0.221 | 0.051 | 79 |
| n_topbin_ge3_raw | n_input_reads (depth) | +0.239 | 0.035 \* | 78 |
| n_topbin_ge3_filtered | junction_records | −0.079 | 0.486 | 79 |
| n_topbin_ge3_filtered | backsplice_clusters | −0.010 | 0.931 | 79 |
| n_topbin_ge3_filtered | in_panel_reads | −0.047 | 0.680 | 79 |
| n_topbin_ge3_filtered | n_input_reads (depth) | undefined (near-constant) | — | 78 |

\* p < 0.05.

### 4.4 §0.16 classification

Keyed on the decision-relevant metric — panel-specific noise spread
(`in_panel_reads` = **103×**), NOT the genome-wide back-splice 812× spread.
103× lands in the §0.16 **">100× → normalization required"** band **for a
caller that relied on the raw gate alone**. The shipped caller does not (see §5).

## 5. Conclusion & recommendation

1. **The §0.16 confounder is real at the RAW gate.** `n_topbin_ge3_raw` rises
   weakly but significantly with genome-wide chimeric burden (rho=+0.226,
   p=0.046) and sequencing depth (rho=+0.239, p=0.035); the panel-specific
   correlation is borderline (rho=+0.221, p=0.051). An absolute-only caller
   would carry a per-sample noise/depth bias — exactly the §0.16 prediction.

2. **The merged position-level filters fully absorb it.** `n_topbin_ge3_filtered`
   is 0 for 78/79 samples (only the validated CD74-ROS1 survives) and is
   uncorrelated with every noise proxy. The suppression is mechanistic, not an
   absence of candidates — confirmed by running `chimeric_scan_panel.py` directly
   on three samples that each exercise a different filter path, all matching the
   scanner's raw/filtered counts exactly:

   | Sample | scanner raw/filt | real caller passing | raw candidate(s) and why removed |
   |---|---|---|---|
   | CTC-20260101-1 | 2 / 1 | 1 (CD74-ROS1) | CD74-NRG1 (3 reads) removed by **low-complexity**; CD74-ROS1 (12 reads) passes |
   | WBC-20250702-1 | 2 / 0 | 0 | EML4-ALK (9 reads) — **blacklist** hit (`in_blacklist=1`, low_complexity=0); CD74-NRG1 (259 reads) — blacklist + repeat + low-complexity |
   | RM260420-3 | 1 / 0 | 0 | CD74-NRG1 (31 reads) removed by low-complexity; **BCR-ABL1 has n_reads=0** — the original 2026-05-27 artifact at chr22:23445317 is now excluded at the *window* level by §3.2 (127kb past the tightened BCR gene body), so it never becomes a candidate (blacklist entry is now belt-and-suspenders) |

   The WBC-20250702-1 EML4-ALK row is the clean positive for the **blacklist**
   path: low_complexity=0 there, so the blacklist (and the repeat filter) is what
   removes it. Together the three samples cover all three merged filters plus the
   §3.2 window tightening, and the parent audit's BCR-ABL1 artifact
   (`rm260420_3_bcr_abl1_artifact_20260527.md`) is demonstrably suppressed.

3. **No sample-normalized threshold is needed before GA.** Because
   `n_topbin_ge3_filtered` is an upper bound on the real caller's passing count
   (UMI gate omitted only makes it stricter), and that upper bound is already
   ~0 cohort-wide and noise-uncorrelated, the position-level filters already
   perform the function a §0.16 sample-normalization would. Adding a normalized
   gate on top would solve an already-solved problem and risk suppressing the
   single confirmed real signal.

4. **The 800× headline overstates the panel-specific risk.** Genome-wide
   back-splice noise (812× spread) does NOT predict panel-region noise (103×
   spread): the back-splice champion `WBC_20250305_Ficol` (186,842 clusters)
   has among the **lowest** `in_panel_reads` (16). `backsplice_clusters` is not
   a valid proxy for panel fusion noise (rho=+0.137, n.s.) — for fusion-caller
   purposes the relevant metric is `in_panel_reads`, and it is bounded at 103×,
   not 800×.

**Recommendation**: close A.1 as "no normalization fix required". The fusion
caller's existing position-level filters are sufficient to remove the per-sample
noise confounder. Remaining GA pre-conditions are unaffected by A.1: §3.6 (14
`NO_CHIMERIC` samples need backfill for complete cohort coverage) and A.2 (N=1
validation — needs new clinical samples / spike-in).

## 6. Things to distrust

- **`n_topbin_ge3_filtered` has only one non-zero point (n>0 = 1/79).** The
  "uncorrelated with noise" statement is therefore really "the filters suppress
  candidates to ~0 cohort-wide, so there is no residual false-positive population
  for sample noise to inflate" — not "we measured a rich filtered distribution
  and found no correlation". The load-bearing evidence is the RAW correlation
  (which IS measurable and significant) combined with the mechanistic
  suppression in §5.2, not a filtered-distribution correlation.
- `n_topbin_ge3_filtered` omits the UMI molecule gate (upper bound; see §2). The
  real caller passes <= this. A near-zero result on the upper bound is
  conservative-safe.
- **n=79, not 93.** The 14 `NO_CHIMERIC` samples (TODO §3.6) are excluded; the
  spec explicitly authorizes proceeding with 79. They contribute zero fusion
  candidates by construction, so they can only dilute a confounder, not create
  one — but a platform that systematically produces no chimeric output is a
  separate coverage gap (§3.6), not a noise question.
- `in_panel_reads` counts a read once per matched line via the awk `P` marker, so
  a read in two overlapping panel windows is not double-counted in the proxy;
  per-fusion binning still tallies it under each matching fusion, mirroring the
  caller.
- Spearman (rank) is robust to the heavy right skew of read counts but cannot
  separate "high noise rate" from "high depth"; the depth column is reported
  alongside, and raw correlates with both, so the raw confounder is partly a
  depth effect.

## 7. Related

- `docs/improvement/todo/phase2_fusion_per_sample_noise_check.md` (task spec)
- `docs/lessons_learned.md` §0.16 (cross-sample noise distribution), §0.14
  (data-substrate sufficiency)
- `docs/archive/improvement/sunset/rm260420_3_bcr_abl1_artifact_20260527.md`
  (source audit; §3.1–§3.3 the merged position-level filters)
- `docs/archive/improvement/sunset/bam_dark_matter_5_treasures_audit_results_20260526.md`
  (parent audit, 800× back-splice spread)
- Scanner: `scripts/audit/fusion_noise/per_sample_noise_scan.py`
- Analysis: `scripts/audit/fusion_noise/analyze_noise_correlation.py`

## 8. 93-sample refresh (2026-05-29)

§1–§7 above are the original point-in-time **79-sample** audit (the 14
`NO_CHIMERIC` samples lacked junctions then). After the §3.6 backfill produced
junctions for all 14 (commit `6ff4405`, → 93/93 coverage), the same scanner +
analysis were re-run on the **full 93-sample cohort**. Per-sample TSV:
`docs/archive/improvement/implemented/phase2_fusion_per_sample_noise_93_20260529.tsv`.

**The conclusion holds and the raw confounder is clearer at n=93.**

| Metric | 79-sample | 93-sample |
|---|---|---|
| `filtered>0` samples | 1 (CTC-20260101-1) | **1 (CTC-20260101-1)** — unchanged; none of the 14 new samples broke through |
| `n_topbin_ge3_raw` mean / max / n>0 | 1.11 / 3 / 77 | 1.17 / 3 / 91 |
| RAW vs junction_records | rho=+0.226, p=0.046 | **rho=+0.277, p=0.0073** |
| RAW vs depth | rho=+0.239, p=0.035 | **rho=+0.314, p=0.0023** |
| RAW vs in_panel_reads | rho=+0.221, p=0.051 | rho=+0.186, p=0.075 |
| FILTERED vs all proxies | ≈0, n.s. | ≈0, n.s. (\|rho\|≤0.09) |
| `in_panel_reads` spread | 103× | **103× (unchanged)** — new samples fell within 4–413 |
| `junction_records` spread | 209× | 248× (a new sample extended the genome-wide max) |
| §0.16 band (on in_panel_reads) | >100× | >100× (unchanged) |

Notes:
- The 14 backfilled samples (7 xingeyuan CTC, 3 dapu WBC, vendor-delivered RM) added
  **zero** filtered candidates. The lone survivor across all 93 remains the one
  validated real fusion.
- The raw correlation against the **genome-wide** proxies strengthened into
  p<0.01 (junction_records +0.226→+0.277 p=0.0073; depth +0.239→+0.314
  p=0.0023) — the §0.16 mechanism on the unfiltered gate is, if anything, more
  clearly real at n=93. But the raw correlation against `in_panel_reads`
  **weakened** (+0.221 p=0.051 → +0.186 p=0.075, now clearly non-significant).
  This asymmetry is consistent with the conclusion, not against it: the
  panel-specific noise that the fusion caller actually sees is bounded (spread
  unchanged at 103×, and now not even significantly correlated with raw
  candidate count), which is precisely why the position filters can absorb it.
- **Platform stress test (unintentional but informative)**: the new genome-wide
  noise maximum — `CTC-20251220-1` with **112,972,371** junction records, the
  single highest chimeric burden in the entire 93-cohort — is one of the 7
  backfilled xingeyuan (microwell) CTC, a structurally higher-chimeric-burden
  platform. It (and the other 6 xingeyuan CTC) extended the genome-wide spread
  209×→248×, yet produced `in_panel_reads`=8, raw=1, **filtered=0**. The noisiest
  sample in the cohort did not break through the filters.
- `backsplice_clusters` correlation is still n=79: the 2026-05-26 back-splice
  summary predates the backfill, so the 14 new samples carry `backsplice=-1`
  (excluded by the correlation's `>=0` filter). The decision metric
  (`in_panel_reads`) and the primary proxies (`junction_records`, depth) are
  complete for all 93, so this gap does not affect the conclusion. Refreshing the
  back-splice scan on the 14 is optional and out of scope.
- **No change to the recommendation**: no sample-normalized threshold needed
  before GA; the existing position-level filters are sufficient on the full
  cohort. A.2 (N=1 validation) remains the open GA blocker, unaffected by this.
