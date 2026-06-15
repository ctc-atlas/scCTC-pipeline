#!/usr/bin/env python3
"""analyze_noise_correlation.py — A.1 correlation + §0.16 classification.

Reads per_sample_fusion_noise.tsv (from per_sample_noise_scan.py) and answers:
does the per-sample passing-fusion count correlate with sample-level chimeric
noise / sequencing depth? Reports Spearman correlations and the per-sample
spread (fold range) used to classify against docs/lessons_learned.md §0.16:
  <10x      -> absolute read-count threshold is fine
  10-100x   -> sample-normalized threshold warranted
  >100x     -> absolute-only conclusions are unreliable; normalization required

Spread is reported on BOTH the genome-wide chimeric burden (junction_records,
backsplice_clusters) and the panel-specific burden (in_panel_reads) — the latter
is the metric directly relevant to fusion-caller behavior.
"""
import os
import argparse
import csv
import sys

from scipy.stats import spearmanr


def fold_range(vals):
    pos = [v for v in vals if v > 0]
    if not pos:
        return float("nan"), float("nan"), float("nan")
    lo, hi = min(pos), max(pos)
    return lo, hi, (hi / lo if lo else float("inf"))


def corr(x, y):
    """Spearman over rows where both values are present (>=0)."""
    pairs = [(a, b) for a, b in zip(x, y) if a is not None and b is not None and a >= 0 and b >= 0]
    if len(pairs) < 5:
        return float("nan"), float("nan"), len(pairs)
    xs, ys = zip(*pairs)
    rho, p = spearmanr(xs, ys)
    return rho, p, len(pairs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", default=os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_fusion_noise_check_20260528/per_sample_fusion_noise.tsv")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.tsv), delimiter="\t"))
    n = len(rows)
    icol = lambda c: [int(r[c]) for r in rows]
    junction = icol("junction_records")
    backsplice = icol("backsplice_clusters")
    depth = icol("n_input_reads")
    in_panel = icol("in_panel_reads")
    raw = icol("n_topbin_ge3_raw")
    filt = icol("n_topbin_ge3_filtered")

    print(f"Samples: {n}\n")

    print("== Per-sample spread (fold range, positive values only) ==")
    for label, vals in [("junction_records (genome-wide chimeric)", junction),
                        ("backsplice_clusters (genome-wide back-splice)", backsplice),
                        ("in_panel_reads (PANEL-specific noise)", in_panel),
                        ("n_input_reads (sequencing depth)", depth)]:
        lo, hi, fold = fold_range(vals)
        print(f"  {label:48s} min={lo:>12.0f} max={hi:>12.0f} fold={fold:>10.1f}x")

    print("\n== Candidate-count distribution ==")
    for label, vals in [("n_topbin_ge3_raw", raw), ("n_topbin_ge3_filtered", filt)]:
        print(f"  {label:24s} min={min(vals)} max={max(vals)} mean={sum(vals)/len(vals):.2f} "
              f"n>0={sum(1 for v in vals if v>0)}")

    print("\n== Spearman correlations (rho, p, n) ==")
    proxies = [("junction_records", junction), ("backsplice_clusters", backsplice),
               ("in_panel_reads", in_panel), ("n_input_reads(depth)", depth)]
    for metric_label, metric in [("n_topbin_ge3_raw", raw), ("n_topbin_ge3_filtered", filt)]:
        print(f"  -- {metric_label} vs --")
        for plabel, pvals in proxies:
            rho, p, nn = corr(metric, pvals)
            flag = " *" if (p == p and p < 0.05) else ""
            print(f"     {plabel:24s} rho={rho:+.3f} p={p:.2e} n={nn}{flag}")

    # §0.16 classification keyed on the decision-relevant metric: panel-specific
    # noise spread (in_panel_reads), since that is what the fusion caller sees.
    _, _, panel_fold = fold_range(in_panel)
    print("\n== §0.16 classification (keyed on in_panel_reads fold range) ==")
    if panel_fold != panel_fold:  # nan
        band = "UNDETERMINED (no positive in_panel_reads)"
    elif panel_fold < 10:
        band = "<10x -> absolute threshold OK"
    elif panel_fold <= 100:
        band = "10-100x -> sample-normalized threshold warranted"
    else:
        band = ">100x -> absolute-only conclusions unreliable; normalization required"
    print(f"  in_panel_reads fold range = {panel_fold:.1f}x -> {band}")


if __name__ == "__main__":
    main()
