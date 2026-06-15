#!/usr/bin/env python3
"""Build healthy-WBC fusion blacklist from pre-filtered chimeric data.

Single-pass: iterates each healthy sample's pre-filtered chimeric TSV once,
counts per-(sample, fusion, bin) reads, then derives blacklist bins
(any bin with >=3 reads in any single healthy sample).

Why pre-filtered: raw Chimeric.out.junction is 2-12 GB per sample (3 billion
lines total across 43 healthy samples). Pre-filtered TSV (chr-pair filter
matching panel) is ~250 MB per sample. 14x smaller, 1-pass through filtered
is ~5x faster than 2-pass through raw.

Usage:
    python3 scripts/clinical_genomics/build_healthy_blacklist.py \\
        --panel configs/clinical_panels/pan_cancer_panel.yaml \\
        --samples-config configs/run_config_all_samples_20260524.yaml \\
        --filtered-root /tmp/chimeric_filtered \\
        --out configs/clinical_panels/healthy_wbc_fusion_blacklist.tsv

If --filtered-root is not provided, falls back to raw chimeric scan (slow).

Output TSV columns:
    fusion_name   bin_cA   bin_pA   bin_cB   bin_pB   n_total_reads   n_samples   sample_list
"""
import argparse
import collections
import glob
import os
import sys
import yaml


def in_region(chrom, pos, region):
    return chrom == region[0] and region[1] <= pos <= region[2]


def scan_sample(path, fusions, bin_size):
    """Return dict[fusion_name][bin_key] = read_count for one sample."""
    sample_bins = collections.defaultdict(lambda: collections.defaultdict(int))
    with open(path) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 5:
                continue
            cA, cB = cols[0], cols[3]
            # Skip header
            if cA == "chr_donorA":
                continue
            try:
                pA = int(cols[1])
                pB = int(cols[4])
            except ValueError:
                continue
            for name, regs in fusions.items():
                if (in_region(cA, pA, regs["A"]) and in_region(cB, pB, regs["B"])) or \
                   (in_region(cA, pA, regs["B"]) and in_region(cB, pB, regs["A"])):
                    bin_key = (cA, pA // bin_size * bin_size,
                               cB, pB // bin_size * bin_size)
                    sample_bins[name][bin_key] += 1
    return sample_bins


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", required=True)
    ap.add_argument("--samples-config", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--filtered-root", default="/tmp/chimeric_filtered",
                    help="Dir of pre-filtered chimeric TSVs (name: <SID>.filtered.tsv)")
    ap.add_argument("--chimeric-root", default=os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_chimeric_audit",
                    help="Fallback: raw chimeric audit dir (slow)")
    ap.add_argument("--min-cluster-reads", type=int, default=3)
    ap.add_argument("--bin-size", type=int, default=10)
    args = ap.parse_args()

    with open(args.panel) as f:
        panel = yaml.safe_load(f)
    fusions = {fu["name"]: {
        "A": (fu["partner_A"]["chrom"], fu["partner_A"]["start"], fu["partner_A"]["end"]),
        "B": (fu["partner_B"]["chrom"], fu["partner_B"]["start"], fu["partner_B"]["end"]),
    } for fu in panel.get("fusions", [])}
    print(f"Loaded {len(fusions)} fusions", file=sys.stderr)

    with open(args.samples_config) as f:
        cfg = yaml.safe_load(f)
    healthy_sids = []
    for s in cfg.get("samples", []):
        sid = s["id"]
        cls = (s.get("sample_class") or "unspecified").lower()
        if sid.startswith("WBC-") or "healthy" in cls:
            healthy_sids.append(sid)
    print(f"Identified {len(healthy_sids)} healthy/spike samples", file=sys.stderr)

    # blacklist[fusion_name][bin_key] = total reads (across samples meeting threshold)
    bin_total_reads = collections.defaultdict(lambda: collections.defaultdict(int))
    # samples_per_bin[fusion_name][bin_key] = list of (sid, n_reads)
    samples_per_bin = collections.defaultdict(lambda: collections.defaultdict(list))

    n_scanned = 0
    for i, sid in enumerate(healthy_sids):
        filtered = f"{args.filtered_root}/{sid}.filtered.tsv"
        raw = f"{args.chimeric_root}/{sid}/{sid}.Chimeric.out.junction"
        path = filtered if os.path.exists(filtered) and os.path.getsize(filtered) > 100 else raw
        if not os.path.exists(path) or os.path.getsize(path) < 100:
            continue
        n_scanned += 1
        sample_bins = scan_sample(path, fusions, args.bin_size)
        for name, bins in sample_bins.items():
            for bin_key, n in bins.items():
                # Track ALL bins this sample contributed to (for transparency)
                samples_per_bin[name][bin_key].append((sid, n))
                # Add to blacklist only if this sample's bin count >= threshold
                if n >= args.min_cluster_reads:
                    bin_total_reads[name][bin_key] += n
        print(f"  [{i+1}/{len(healthy_sids)}] {sid}: {sum(len(b) for b in sample_bins.values())} fusion bins",
              file=sys.stderr)

    print(f"Scanned {n_scanned} healthy samples", file=sys.stderr)
    print(f"Blacklist: {sum(len(b) for b in bin_total_reads.values())} bins across "
          f"{len(bin_total_reads)} fusion types", file=sys.stderr)

    with open(args.out, "w") as out:
        out.write("fusion_name\tbin_cA\tbin_pA\tbin_cB\tbin_pB\tn_total_reads\tn_samples\tsample_list\n")
        for name in sorted(bin_total_reads):
            for bin_key, n_total in sorted(bin_total_reads[name].items(), key=lambda x: -x[1]):
                samples = sorted(samples_per_bin[name][bin_key], key=lambda x: -x[1])
                sample_str = ";".join(f"{s}:{n}" for s, n in samples)
                cA, pA, cB, pB = bin_key
                out.write(f"{name}\t{cA}\t{pA}\t{cB}\t{pB}\t{n_total}\t{len(samples)}\t{sample_str}\n")

    print(f"Wrote blacklist to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
