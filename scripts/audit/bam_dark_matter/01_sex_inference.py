#!/usr/bin/env python3
"""01_sex_inference.py — sex inference across the 93-sample cohort.

XCI pilot prereq: identify female ConfCNV-rich candidate samples.

Strategy:
- Read each sample's bridge matrix (genes x cells)
- Compute chrY gene set total counts + fraction of cells with any chrY expr
- Compute XIST/TSIX total counts + fraction of cells with XIST expr
- Note: XIST absence from features.tsv after CellBender is itself a strong male
  signal (CellBender drops zero-count genes)

Sex inference heuristic (multi-rule, conservative):
- 'M_strong': XIST gene absent from features AND chrY pos cells > 0
- 'M':        chry_pos_frac > 0.10 AND xist_pos_frac < 0.05
- 'F':        xist_pos_frac > 0.10 AND chry_pos_frac < 0.05
- 'M_weak':   chry_pos_frac >= xist_pos_frac * 2
- 'F_weak':   xist_pos_frac >= chry_pos_frac * 2
- 'ambiguous': otherwise

Also pulls per-sample ConfCNV count from
`{sid}_final_malignant_barcodes.csv` to identify XCI-suitable candidates
(female + ConfCNV >= 30).

Usage:
    ~/miniconda3/envs/sc_env/bin/python scripts/audit/bam_dark_matter/01_sex_inference.py \
        --config configs/run_config_all_samples_20260526.yaml \
        --out /path/to/scRNA-results/_bam_dark_matter_audit_20260526/01_sex_inference.tsv
"""
import os
import argparse
import csv
import gzip
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.io import mmread

CHRY_GENES = {
    "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "USP9Y", "EIF1AY",
    "NLGN4Y", "ZFY", "TMSB4Y", "PRKY", "AMELY", "TBL1Y",
}
XIST_GENES = {"XIST", "TSIX"}


def load_features(features_path):
    feats = []
    with gzip.open(features_path, "rt") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            feats.append(parts[1] if len(parts) >= 2 else parts[0])
    return feats


def stats_one_sample(sid, base_dir):
    bridge = Path(base_dir) / sid / "bridge"
    if not (bridge / "matrix.mtx.gz").exists():
        return {"status": "NO_BRIDGE"}
    feats = load_features(bridge / "features.tsv.gz")
    chry_idx = [i for i, g in enumerate(feats) if g in CHRY_GENES]
    xist_idx = [i for i, g in enumerate(feats) if g in XIST_GENES]
    M = mmread(str(bridge / "matrix.mtx.gz")).tocsr()
    n_cells = M.shape[1]
    if n_cells == 0:
        return {"status": "EMPTY"}
    chry_cells = chry_sum = 0
    xist_cells = xist_sum = 0
    if chry_idx:
        chry_block = M[chry_idx, :]
        chry_sum = int(chry_block.sum())
        chry_cells = int((np.asarray(chry_block.sum(axis=0)) > 0).sum())
    if xist_idx:
        xist_block = M[xist_idx, :]
        xist_sum = int(xist_block.sum())
        xist_cells = int((np.asarray(xist_block.sum(axis=0)) > 0).sum())
    return {
        "status": "OK",
        "n_cells": n_cells,
        "chry_genes_in_features": len(chry_idx),
        "xist_genes_in_features": len(xist_idx),
        "chry_total_counts": chry_sum,
        "xist_total_counts": xist_sum,
        "chry_pos_cells": chry_cells,
        "xist_pos_cells": xist_cells,
        "chry_pos_frac": round(chry_cells / n_cells, 4),
        "xist_pos_frac": round(xist_cells / n_cells, 4),
    }


def infer_sex(s):
    if s.get("status") != "OK":
        return "NO_DATA"
    xf = s["xist_pos_frac"]
    yf = s["chry_pos_frac"]
    # XIST absent from features → CellBender dropped it = 0 in all cells
    if s["xist_genes_in_features"] == 0 and s["chry_pos_cells"] > 0:
        return "M_strong"
    if yf > 0.10 and xf < 0.05:
        return "M"
    if xf > 0.10 and yf < 0.05:
        return "F"
    if yf >= xf * 2 and yf > 0.02:
        return "M_weak"
    if xf >= yf * 2 and xf > 0.02:
        return "F_weak"
    return "ambiguous"


def get_confcnv_count(sid, base_dir):
    """Count Verified_Tumor barcodes (true ConfCNV) from _final_malignant_barcodes.csv."""
    csv_path = Path(base_dir) / sid / "processed" / f"{sid}_final_malignant_barcodes.csv"
    if not csv_path.exists():
        return 0
    n = 0
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            v = (row.get("CNV_Verify_Status", "") or "").strip().strip('"')
            if v == "Verified_Tumor":
                n += 1
    return n


def get_ref_counts(sid, base_dir):
    """Return dict with counts of each Ref_* class from _infercnv_metadata.csv."""
    csv_path = Path(base_dir) / sid / "processed" / f"{sid}_infercnv_metadata.csv"
    out = {"ref_mono": 0, "ref_t": 0, "ref_nk": 0, "ref_b": 0, "ref_neut": 0, "observation": 0}
    if not csv_path.exists():
        return out
    label_map = {
        "Ref_Monocyte": "ref_mono",
        "Ref_T_Cell": "ref_t",
        "Ref_NK_Cell": "ref_nk",
        "Ref_B_Cell": "ref_b",
        "Ref_Neutrophil": "ref_neut",
        "Observation": "observation",
    }
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            cls = (row.get("Class", "") or "").strip().strip('"')
            key = label_map.get(cls)
            if key:
                out[key] += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--base-dir", default=os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"))
    args = ap.parse_args()

    cfg = yaml.safe_load(open(args.config))
    samples = cfg.get("samples", [])
    rows = []
    for i, sample in enumerate(samples, 1):
        sid = sample["id"]
        s = stats_one_sample(sid, args.base_dir)
        sex = infer_sex(s)
        confcnv = get_confcnv_count(sid, args.base_dir)
        refs = get_ref_counts(sid, args.base_dir)
        row = {
            "sid": sid,
            "platform": sample.get("platform", ""),
            "disease": sample.get("disease", ""),
            "patient_id": sample.get("patient_id", ""),
            "target_tumor_type": sample.get("target_tumor_type", ""),
            "inferred_sex": sex,
            "confcnv_count": confcnv,
            "ref_mono_count": refs["ref_mono"],
            "ref_t_count": refs["ref_t"],
            "ref_nk_count": refs["ref_nk"],
            "ref_b_count": refs["ref_b"],
            "ref_neut_count": refs["ref_neut"],
            "observation_count": refs["observation"],
        }
        for k in ("status", "n_cells", "chry_genes_in_features", "xist_genes_in_features",
                  "chry_total_counts", "xist_total_counts",
                  "chry_pos_cells", "xist_pos_cells",
                  "chry_pos_frac", "xist_pos_frac"):
            row[k] = s.get(k, "")
        rows.append(row)
        print(f"[{i}/{len(samples)}] {sid:35s} sex={sex:10s} chry_frac={s.get('chry_pos_frac', '-'):>6} xist_frac={s.get('xist_pos_frac', '-'):>6} VerifiedTumor={confcnv:>4} Mono={refs['ref_mono']:>4} T={refs['ref_t']:>4}",
              file=sys.stderr, flush=True)

    cols = list(rows[0].keys()) if rows else []
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {len(rows)} rows to {args.out}", file=sys.stderr)

    # Quick summary
    from collections import Counter
    sex_counts = Counter(r["inferred_sex"] for r in rows)
    print("\n=== Sex inference summary ===", file=sys.stderr)
    for s, n in sorted(sex_counts.items(), key=lambda x: -x[1]):
        print(f"  {s}: {n}", file=sys.stderr)

    # Female + Verified_Tumor-rich + Mono-available candidates
    female_rich = [r for r in rows
                   if r["inferred_sex"] in ("F", "F_weak")
                   and r["confcnv_count"] >= 20
                   and r["ref_mono_count"] >= 50]
    print(f"\n=== Female + Verified_Tumor>=20 + Mono>=50 (XCI pilot candidates) ===", file=sys.stderr)
    for r in sorted(female_rich, key=lambda x: -x["confcnv_count"])[:25]:
        print(f"  {r['sid']:35s} sex={r['inferred_sex']:8s} VerTumor={r['confcnv_count']:4d} Mono={r['ref_mono_count']:4d} T={r['ref_t_count']:4d} disease={r['disease'][:35]}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
