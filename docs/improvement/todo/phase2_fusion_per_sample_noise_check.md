# Phase 2 Fusion Caller — Per-Sample Noise Distribution Check (2026-05-26 TODO)

## Status (2026-05-28 update)

- **A.1 (this check) RESOLVED — no normalization fix required.** Full results:
  `docs/archive/improvement/implemented/phase2_fusion_per_sample_noise_check_results_20260528.md`.
  Verified on the 79 currently-available samples: the per-sample noise/depth
  confounder is real in the RAW `>=3 reads` gate (Spearman rho≈+0.23 vs
  genome-wide chimeric burden and depth, p<0.05), but the three merged
  position-level filters absorb it completely — filtered passing-fusion count is
  0 for 78/79 samples (only the validated CD74-ROS1 in CTC-20260101-1 survives)
  and uncorrelated with any noise proxy. Panel-specific noise spread is **103×**
  (`in_panel_reads`), NOT the 800× genome-wide back-splice headline — the
  back-splice champion `WBC_20250305_Ficol` has among the lowest panel noise.
- **Three position-level filters since merged** (post-dated the 2026-05-26 spec
  below): §3.1 UMI-aware molecule counting (commit 584f0af), §3.2 BCR partner
  window tightened to the gene body (5687d85), §3.3 RepeatMasker
  interspersed-repeat pre-filter (af0c196). These are what A.1 found sufficient.
- **§3.6 DONE (2026-05-29):** all 14 `NO_CHIMERIC` samples backfilled via
  `scripts/ops/run_chimeric_per_sample.sh` (STARsolo `--chimOutType Junctions`),
  → **93/93 cohort coverage**. 7 of the 14 (xingeyuan CTC) required an R2-glob
  fix to the runner (`*_R2.fastq.gz` / `*_R_2.fastq.gz`); the other 7 (3 dapu
  WBC, vendor-delivered RM) used the existing globs. All 14 produced valid 21-column
  junctions (3.4–14 GB), no failures. Junction data lives under
  `/path/to/scRNA-results/_chimeric_audit/<SID>/` (not committed).
- **A.1-on-93 refresh DONE (2026-05-29):** re-ran the A.1 scanner + analysis on
  the full 93-sample cohort; the 79-sample conclusion holds (filtered passing
  count still 1 — only CD74-ROS1; raw noise/depth confounder now p<0.01;
  `in_panel_reads` spread unchanged at 103×). See §8 of the results doc. No
  sample-normalized threshold needed before GA.
- **Still open:** A.2 — the caller remains N=1 validated (only CD74-ROS1), a
  data-layer gap needing new clinical samples / spike-in, out of scope here.

The verification spec below is retained as written on 2026-05-26 for context.

## Background

2026-05-26 BAM dark matter audit (`docs/archive/improvement/sunset/bam_dark_matter_5_treasures_revisit_20260526.md`) on same-gene back-splice detection found **800× per-sample noise variation** in raw back-splice cluster count across the 93-sample cohort (230 → 187,000 clusters per sample, see audit script `scripts/audit/bam_dark_matter/03_ecdna_backsplice_pilot.py`).

This led to new lessons-learned candidate §0.16 (cross-sample comparison caller must check per-sample noise distribution before applying absolute thresholds).

## Why this applies to Phase 2 fusion caller

`R/13_clinical_genomics/fusion_caller.R` + `scripts/clinical_genomics/chimeric_scan_panel.py` (commit 67c9108) use the **same** `Chimeric.out.junction` input as the back-splice scan. The same per-sample noise variation likely distorts existing inter-gene fusion call specificity:

- High-noise samples (e.g., WBC_20250305_Ficol with 187k back-splice clusters) likely also have inflated inter-gene chimeric counts in any panel partner region
- Current fusion caller uses absolute threshold `≥3 reads / 10bp bin` + healthy blacklist + low-complexity filter (§0.11)
- Healthy blacklist catches **specific position-level** artifacts (polyT tracts, paralog regions); does NOT catch **sample-level technical noise**

Concrete worry: a sample-level high-noise sample could pass current fusion gates because each individual position is below blacklist threshold, but cumulatively still emits more "fusion candidates" than expected from biology.

## Suggested verification

1. For each of the **79 cohort samples that currently have `Chimeric.out.junction`**
   (out of 93 total — see audit results § 3.6 for the 14 NO_CHIMERIC samples),
   dump:
   - Total `Chimeric.out.junction` reads
   - Number of reads landing in any panel partner_A / partner_B region
   - Number of fusion candidates emitted (current logic)
2. Plot per-sample fusion candidate count distribution
3. If candidate count is strongly correlated with sample total chimeric reads (or total back-splice cluster count from current audit) — there's a per-sample noise confounder
4. Consider adding sample-normalized threshold (per-sample background fraction × N) on top of existing absolute threshold

## Effort

- Verification: ~30 min using the **79 currently available
  `Chimeric.out.junction` files** (3 healthy + 7 patient CTC + 4 RM patient
  samples need STARsolo backfill with `--chimOutType Junctions` before complete
  cohort coverage — see audit results § 3.6 + § 4 P2 (c))
- Fix (if needed): per-sample noise normalization in `chimeric_scan_panel.py` — modest change

## Priority

**Medium-high**. Phase 2 fusion is currently labeled EXPERIMENTAL with N=1 validated case (CD74-ROS1 in CTC-20260101-1). Before promoting Phase 2 fusion to GA, this noise check should run. Not blocking current EXPERIMENTAL use.

## Related

- `docs/lessons_learned.md` §0.16 (candidate)
- `docs/lessons_learned.md` §5.9 (parent audit)
- `docs/archive/improvement/sunset/bam_dark_matter_5_treasures_revisit_20260526.md`
- `scripts/audit/bam_dark_matter/03_ecdna_backsplice_pilot.py` (cohort scan code reusable)
