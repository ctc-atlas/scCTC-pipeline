#!/usr/bin/env python3
"""02_xci_skewing_pilot.py — XCI skewing cheap audit.

Track B (lineage readout) cheap audit for the XCI direction. Reuses
existing cellsnp-lite pileup output (no new computation needed).

Per §1.4 + §4.1:
- Female ConfCNV cells (CTC) should show extreme X-chr het SNP AF distribution
  (bimodal at 0 / 1 = single X active = monoclonal)
- Female Ref_Monocyte should show ~50:50 distribution (heterogeneous pop)
- Male ConfCNV should show NO skewing (negative control: only one X)

Per-cell skewing score (XCI Skew Index = XSI):
  For each cell, for each chrX het SNP with DP >= min_dp:
    binary vote: ref if AD/DP < ref_thresh, alt if AD/DP > alt_thresh, else mixed
  XSI = |n_ref - n_alt| / (n_ref + n_alt)
  XSI ≈ 1: extreme skewing (one X active) → monoclonal signature
  XSI ≈ 0: balanced (both X active) → polyclonal

Per §4.1 threshold:
  female CTC mean XSI / female Mono mean XSI < 0.5 (??? actually inverse —
  CTC skewing HIGHER means MORE skewed; so CTC/Mono ratio of (1 - XSI) < 0.5,
  i.e., CTC residual balance is at most half Mono residual balance)

Reformulated cleaner: pass if CTC mean XSI > 1.5 × Mono mean XSI, AND male
negative control CTC XSI ~= Mono XSI (no skewing).

Usage:
  ~/miniconda3/envs/sc_env/bin/python scripts/audit/bam_dark_matter/02_xci_skewing_pilot.py \
      --female-sids WBC-20250724-1 CTC_20260102_1_dapu \
      --male-sids WBC-20250821-3
"""
import os
import argparse
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.io
import scipy.sparse


def load_classes(sid, base_dir):
    """Return dict[barcode] -> class label ('Tumor', 'Mono', 'T')."""
    classes = {}
    # Verified_Tumor from final_malignant_barcodes
    p = Path(base_dir) / sid / "processed" / f"{sid}_final_malignant_barcodes.csv"
    if p.exists():
        with open(p) as f:
            reader = csv.DictReader(f)
            for row in reader:
                bc = (row["Barcode"] or "").strip().strip('"')
                if (row.get("CNV_Verify_Status", "") or "").strip().strip('"') == "Verified_Tumor":
                    classes[bc] = "Tumor"
    # Ref_Mono, Ref_T_Cell from infercnv_metadata (over-write only if not already Tumor)
    p = Path(base_dir) / sid / "processed" / f"{sid}_infercnv_metadata.csv"
    if p.exists():
        with open(p) as f:
            reader = csv.DictReader(f)
            for row in reader:
                bc = (row.get("", "") or "").strip().strip('"')
                if not bc:
                    # try alternative field names
                    keys = list(row.keys())
                    bc = (row.get(keys[0], "") or "").strip().strip('"')
                cls = (row.get("Class", "") or "").strip().strip('"')
                if bc in classes:
                    continue  # don't overwrite Tumor
                if cls == "Ref_Monocyte":
                    classes[bc] = "Mono"
                elif cls == "Ref_T_Cell":
                    classes[bc] = "T"
    return classes


def load_chrX_pileup(sid, base_dir):
    """Load cellsnp AD/DP matrices restricted to chrX SNPs.

    Returns (chrX_snp_indices, cell_barcodes, AD_chrX, DP_chrX) as sparse matrices.
    """
    pdir = Path(base_dir) / sid / "pileup"
    samples = [line.strip() for line in open(pdir / "cellSNP.samples.tsv") if line.strip()]
    # Find chrX SNP indices from base VCF
    chrx_idx = []
    chrx_pos = []
    with gzip.open(pdir / "cellSNP.base.vcf.gz", "rt") as f:
        line_no = -1
        for line in f:
            if line.startswith("#"):
                continue
            line_no += 1
            parts = line.split("\t")
            if parts[0] in ("chrX", "X"):
                chrx_idx.append(line_no)
                chrx_pos.append(int(parts[1]))
    print(f"  {sid}: chrX SNPs in panel = {len(chrx_idx):,}; cells = {len(samples):,}",
          file=sys.stderr)
    AD = scipy.io.mmread(str(pdir / "cellSNP.tag.AD.mtx")).tocsr()
    DP = scipy.io.mmread(str(pdir / "cellSNP.tag.DP.mtx")).tocsr()
    print(f"  {sid}: AD shape = {AD.shape}; DP shape = {DP.shape}", file=sys.stderr)
    # Take chrX rows
    AD_x = AD[chrx_idx, :].tocsc()
    DP_x = DP[chrx_idx, :].tocsc()
    return chrx_idx, chrx_pos, samples, AD_x, DP_x


def compute_per_cell_xsi(AD_x, DP_x, het_mask, min_dp_per_snp=1, min_snps_per_cell=5,
                        ref_thresh=0.2, alt_thresh=0.8):
    """For each cell, compute XCI Skew Index across het chrX SNPs.

    Returns: per_cell_xsi array (np.nan for cells with too few het SNPs)
             per_cell_nsnps array
    """
    n_snps, n_cells = AD_x.shape
    # Subset to het SNPs
    AD_h = AD_x[het_mask, :].toarray()  # may be large; ok for ~1k-10k het SNPs
    DP_h = DP_x[het_mask, :].toarray()
    # Compute per-position AF; mask DP < min_dp
    with np.errstate(divide="ignore", invalid="ignore"):
        AF = np.where(DP_h >= min_dp_per_snp, AD_h / np.maximum(DP_h, 1), np.nan)
    # Per-cell binary vote
    is_ref = (AF <= ref_thresh) & ~np.isnan(AF)
    is_alt = (AF >= alt_thresh) & ~np.isnan(AF)
    n_ref = is_ref.sum(axis=0)
    n_alt = is_alt.sum(axis=0)
    n_total = n_ref + n_alt
    xsi = np.where(n_total >= min_snps_per_cell,
                   np.abs(n_ref - n_alt) / np.maximum(n_total, 1),
                   np.nan)
    return xsi, n_total


def audit_one_sample(sid, base_dir, min_pop_af=0.20, max_pop_af=0.80,
                     min_pop_dp=100, min_dp_per_snp=1, min_snps_per_cell=5):
    """Run XCI audit on one sample. Return dict with per-class statistics."""
    classes = load_classes(sid, base_dir)
    n_tumor = sum(1 for v in classes.values() if v == "Tumor")
    n_mono = sum(1 for v in classes.values() if v == "Mono")
    n_t = sum(1 for v in classes.values() if v == "T")
    print(f"  {sid}: classes loaded — Tumor={n_tumor}, Mono={n_mono}, T={n_t}",
          file=sys.stderr)

    chrx_idx, chrx_pos, samples, AD_x, DP_x = load_chrX_pileup(sid, base_dir)
    # Compute population-level AF on chrX SNPs (across all cells)
    ad_pop = np.asarray(AD_x.sum(axis=1)).flatten()
    dp_pop = np.asarray(DP_x.sum(axis=1)).flatten()
    with np.errstate(divide="ignore", invalid="ignore"):
        pop_af = np.where(dp_pop >= min_pop_dp, ad_pop / np.maximum(dp_pop, 1), np.nan)
    het_mask = (pop_af >= min_pop_af) & (pop_af <= max_pop_af)
    n_het = het_mask.sum()
    print(f"  {sid}: chrX SNPs with pop_DP>={min_pop_dp}: {(dp_pop >= min_pop_dp).sum():,}; "
          f"het ({min_pop_af}-{max_pop_af} AF): {n_het:,}", file=sys.stderr)
    if n_het < 50:
        return {"sid": sid, "n_het_snps": int(n_het), "status": "INSUFFICIENT_HET_SNPS"}

    # Compute XSI per cell
    xsi, n_used = compute_per_cell_xsi(AD_x, DP_x, het_mask,
                                       min_dp_per_snp=min_dp_per_snp,
                                       min_snps_per_cell=min_snps_per_cell)

    # Aggregate per class
    bc_to_idx = {bc: i for i, bc in enumerate(samples)}
    per_class = {}
    for cls in ("Tumor", "Mono", "T"):
        idxs = [bc_to_idx[bc] for bc, c in classes.items() if c == cls and bc in bc_to_idx]
        cls_xsi = xsi[idxs]
        cls_n_used = n_used[idxs]
        valid = ~np.isnan(cls_xsi)
        per_class[cls] = {
            "n_cells_class": len(idxs),
            "n_cells_with_xsi": int(valid.sum()),
            "mean_n_used": float(np.mean(cls_n_used)),
            "median_n_used": int(np.median(cls_n_used)),
            "mean_xsi": float(np.nanmean(cls_xsi)) if valid.any() else None,
            "median_xsi": float(np.nanmedian(cls_xsi)) if valid.any() else None,
            "frac_xsi_gt_0.8": float((cls_xsi[valid] > 0.8).mean()) if valid.any() else None,
            "frac_xsi_gt_0.5": float((cls_xsi[valid] > 0.5).mean()) if valid.any() else None,
        }
    return {
        "sid": sid,
        "n_het_snps": int(n_het),
        "status": "OK",
        "per_class": per_class,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--female-sids", nargs="+", required=True)
    ap.add_argument("--male-sids", nargs="*", default=[])
    ap.add_argument("--base-dir", default=os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"))
    ap.add_argument("--out-root", default=os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_bam_dark_matter_audit_20260526/02_xci_skewing")
    ap.add_argument("--min-pop-dp", type=int, default=100)
    ap.add_argument("--min-pop-af", type=float, default=0.20)
    ap.add_argument("--max-pop-af", type=float, default=0.80)
    ap.add_argument("--min-dp-per-snp", type=int, default=1)
    ap.add_argument("--min-snps-per-cell", type=int, default=5)
    args = ap.parse_args()

    out_root = Path(args.out_root)
    out_root.mkdir(parents=True, exist_ok=True)

    results = []
    for sid in args.female_sids:
        print(f"\n=== [Female] {sid} ===", file=sys.stderr)
        r = audit_one_sample(sid, args.base_dir,
                             min_pop_af=args.min_pop_af,
                             max_pop_af=args.max_pop_af,
                             min_pop_dp=args.min_pop_dp,
                             min_dp_per_snp=args.min_dp_per_snp,
                             min_snps_per_cell=args.min_snps_per_cell)
        r["sex"] = "F"
        results.append(r)
    for sid in args.male_sids:
        print(f"\n=== [Male (negative control)] {sid} ===", file=sys.stderr)
        r = audit_one_sample(sid, args.base_dir,
                             min_pop_af=args.min_pop_af,
                             max_pop_af=args.max_pop_af,
                             min_pop_dp=args.min_pop_dp,
                             min_dp_per_snp=args.min_dp_per_snp,
                             min_snps_per_cell=args.min_snps_per_cell)
        r["sex"] = "M"
        results.append(r)

    import json
    with open(out_root / "xci_results.json", "w") as f:
        json.dump(results, f, indent=2)

    # Report
    print("\n\n=== XCI Skewing Audit — Summary ===\n", file=sys.stderr)
    print(f"{'Sample':25s}  {'Sex':3s}  {'het_SNPs':>9s}  {'Class':6s}  {'n_cells':>7s}  {'n_used':>7s}  {'mean_xsi':>8s}  {'frac>0.8':>8s}",
          file=sys.stderr)
    for r in results:
        if r["status"] != "OK":
            print(f"{r['sid']:25s}  {r['sex']:3s}  {r['status']}", file=sys.stderr)
            continue
        for cls in ("Tumor", "Mono", "T"):
            c = r["per_class"][cls]
            xsi_str = f"{c['mean_xsi']:.3f}" if c['mean_xsi'] is not None else "  N/A"
            f08_str = f"{c['frac_xsi_gt_0.8']:.3f}" if c['frac_xsi_gt_0.8'] is not None else "  N/A"
            print(f"{r['sid']:25s}  {r['sex']:3s}  {r['n_het_snps']:>9d}  {cls:6s}  {c['n_cells_class']:>7d}  {c['median_n_used']:>7d}  {xsi_str:>8s}  {f08_str:>8s}",
                  file=sys.stderr)

    # Decision per §4.1
    print("\n=== DECISION per §4.1 (female CTC mean_xsi should be ≥1.5× Mono; male should show no skewing) ===\n", file=sys.stderr)
    for r in results:
        if r["status"] != "OK":
            continue
        t_xsi = r["per_class"]["Tumor"]["mean_xsi"]
        m_xsi = r["per_class"]["Mono"]["mean_xsi"]
        if t_xsi is None or m_xsi is None:
            print(f"{r['sid']} ({r['sex']}): insufficient cells with XSI", file=sys.stderr)
            continue
        ratio = t_xsi / m_xsi if m_xsi > 0 else float("inf")
        verdict = ""
        if r["sex"] == "F":
            if ratio >= 1.5:
                verdict = "PASS — CTC shows skewing ≥1.5× Mono (per §4.1)"
            else:
                verdict = "FAIL — CTC skewing not significantly above Mono"
        else:
            # male: expect XSI to be ~equal between CTC and Mono (both have one X, hemizygous → may be near 1.0)
            if abs(t_xsi - m_xsi) < 0.1:
                verdict = "EXPECTED (male) — CTC ≈ Mono, no skewing differential"
            else:
                verdict = f"UNEXPECTED (male) — CTC vs Mono XSI differs by {abs(t_xsi - m_xsi):.3f}"
        print(f"{r['sid']} ({r['sex']}): CTC mean_xsi={t_xsi:.3f}, Mono mean_xsi={m_xsi:.3f}, ratio={ratio:.2f} → {verdict}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
