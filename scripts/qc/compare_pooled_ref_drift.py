#!/usr/bin/env python3
"""Compare 6-sample rare-cell counts after pooled_ref v2 swap vs baseline."""
import os
import csv, json, os, sys
from collections import Counter

baseline = json.load(open(os.environ.get("SCRNA_ANA_OUT_DIR","/path/to/scRNA-results") + '/.run_logs/pooled_ref_rebuild_baseline_20260516.json'))
samples = list(baseline.keys())

print(f"{'Sample':<32} {'Baseline':>10} {'After':>10} {'Δ':>8} {'Δ%':>8}  Pass")
print("-"*82)

all_ok = True
for sid in samples:
    vr = os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + f"/{sid}/processed/{sid}_Verified_Rare_Cells_R.csv"
    if not os.path.exists(vr):
        print(f"{sid:<32} {'?':>10} {'MISSING':>10}")
        all_ok = False
        continue
    new_total = 0
    new_subtypes = Counter()
    with open(vr) as fh:
        for r in csv.DictReader(fh):
            new_total += 1
            new_subtypes[r.get('Final_Subtype') or 'Unknown'] += 1
    bl_total = baseline[sid].get('_total', 0)
    if bl_total == 0:
        drift_pct = 0
    else:
        drift_pct = 100.0 * (new_total - bl_total) / bl_total
    pass_drift = abs(drift_pct) <= 5.0
    if not pass_drift: all_ok = False
    print(f"{sid:<32} {bl_total:>10d} {new_total:>10d} {new_total-bl_total:+8d} {drift_pct:+7.1f}%  {'OK' if pass_drift else 'FAIL'}")
    # Subtype-level diff for tumor-relevant categories
    bl_st = baseline[sid].get('subtypes', {})
    interesting = {'CTC (Circulating Tumor Cell)','LP-CTC (Lineage-Plasticity)',
                   'CTC-Cloaked (Platelet-Armored CTC)',
                   'CEC (Circulating Endothelial Cell)','CAML (Phagocytic Macrophage)',
                   'mCTC (Mesenchymal CTC)','TEC (Tumor-derived Endothelial Cell)'}
    all_keys = set(bl_st) | set(new_subtypes)
    for st in sorted(all_keys & interesting):
        bo = bl_st.get(st, 0)
        nn = new_subtypes.get(st, 0)
        d = nn - bo
        if d != 0:
            print(f"    {st:<60} {bo:>5d} → {nn:>5d}  ({d:+d})")

print()
if all_ok:
    print("RESULT: drift ≤ 5% on all samples — pooled_ref v2 ACCEPTED")
else:
    print("RESULT: at least one sample exceeded 5% drift — REVIEW")
    sys.exit(1)
