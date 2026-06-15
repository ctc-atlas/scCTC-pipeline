#!/usr/bin/env python3
"""Scan all sample directories and find filtered matrix paths."""
import os

base_dapu = '/path/to/raw-matrices/dapu'
base_xing = '/path/to/raw-matrices/xingeyuan'
out_file = '/tmp/matrix_scan_results.tsv'

results = {}

def scan_base(base, platform):
    for d in sorted(os.listdir(base)):
        full = os.path.join(base, d)
        if not os.path.isdir(full):
            continue
        for root, dirs, files in os.walk(full):
            if os.path.basename(root) == 'filtered':
                if 'matrix.mtx.gz' in files or 'matrix.mtx' in files:
                    key = (d, platform)
                    if key not in results or len(root) < len(results[key]):
                        results[key] = root

scan_base(base_dapu, 'droplet')
scan_base(base_xing, 'microwell')

with open(out_file, 'w') as f:
    for (sid, platform) in sorted(results.keys()):
        f.write(f"{sid}\t{platform}\t{results[(sid, platform)]}\n")

print(f"Wrote {len(results)} entries to {out_file}")
