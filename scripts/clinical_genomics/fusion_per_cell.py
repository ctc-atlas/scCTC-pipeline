#!/usr/bin/env python3
"""fusion_per_cell.py — Per-cell fusion analysis.

For a DETECTED fusion, cross-references chimeric read names with the
STARsolo BAM (which has CB tags) to identify cells carrying fusion-
supporting reads. Then cross-references with the malignancy CSV (ConfCNV
vs lower-tier vs outside) to compute compartment-specific fractions.

IMPORTANT — 3' chemistry sensitivity ceiling:
  Per-cell fusion detection from 3'-biased reads is LOW (~5%) because most
  reads sit in 3' UTR, not at the fusion breakpoint. Observed cell count is
  a LOWER BOUND. True fusion+ tumor fraction may be 5-30× higher.

Inputs:
  --sample-id        Sample ID
  --chimeric         Chimeric.out.junction path
  --starsolo-bam     STARsolo BAM (has CB tags)
  --malig-csv        Malignancy tier CSV (Barcode + CNV_Evidence_Class columns)
                     (optional — without it, only fusion+ cell count reported)
  --fusion-name      Fusion name (e.g. CD74-ROS1)
  --chrom-A          Partner A chromosome
  --start-A          Partner A region start
  --end-A            Partner A region end
  --chrom-B          Partner B chromosome
  --start-B          Partner B region start
  --end-B            Partner B region end
  --out              Output TSV path

Output TSV: one row per fusion+ cell
  sample_id  fusion_name  cb  n_chimeric_reads  malignancy_tier
where malignancy_tier ∈ {ConfCNV, malig_other, outside, unknown}
"""
import argparse
import collections
import csv
import os
import re
import subprocess
import sys

SAMTOOLS = "${HOME}/miniconda3/envs/bam_tools/bin/samtools"


def in_region(c, p, r):
    return c == r[0] and r[1] <= p <= r[2]


def collect_fusion_read_names(chimeric_path, region_A, region_B):
    """Read names supporting partner_A↔partner_B fusion."""
    reads = set()
    with open(chimeric_path) as f:
        f.readline()  # header
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 10:
                continue
            try:
                cA, pA = cols[0], int(cols[1])
                cB, pB = cols[3], int(cols[4])
            except ValueError:
                continue
            if (in_region(cA, pA, region_A) and in_region(cB, pB, region_B)) or \
               (in_region(cA, pA, region_B) and in_region(cB, pB, region_A)):
                reads.add(cols[9])  # read_name
    return reads


class SamtoolsError(RuntimeError):
    """samtools view returned nonzero — surface as helper failure, not silent zero."""


class MaligCsvError(RuntimeError):
    """malig CSV path was provided but unreadable / empty / wrong schema.

    An empty-string --malig-csv is the explicit "skip tier classification"
    signal and is NOT a MaligCsvError. Anything else that yields zero
    barcodes is — silently treating it as "no candidate cells exist"
    would let the page-3 stanza print Specificity: 0% as if it were
    biology.
    """


def scan_bam_for_cbs(bam_path, fusion_reads, regions):
    """Scan STARsolo BAM in fusion regions; return dict[CB] = n_chimeric_reads.

    Raises SamtoolsError if any samtools view invocation returns nonzero (bad
    BAM, missing index, unknown contig). The helper must not silently turn a
    failed scan into an empty / zero-cell result — that would suppress the
    per-cell PDF stanza on exactly the samples where it should appear.
    """
    cb_counts = collections.defaultdict(int)
    for chrom, start, end in regions:
        cmd = [SAMTOOLS, "view", bam_path, f"{chrom}:{start}-{end}"]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True)
        for line in proc.stdout:
            cols = line.split("\t")
            if len(cols) < 11:
                continue
            if cols[0] not in fusion_reads:
                continue
            for t in cols[11:]:
                if t.startswith("CB:Z:"):
                    cb = t[5:].strip()
                    if cb and cb != "-":
                        cb_counts[cb] += 1
                    break
        _stdout_rest, stderr_text = proc.communicate()
        if proc.returncode != 0:
            raise SamtoolsError(
                f"samtools view {chrom}:{start}-{end} on {bam_path} "
                f"returned {proc.returncode}; stderr: "
                f"{(stderr_text or '').strip()[:500]}"
            )
    return dict(cb_counts)


def load_malig_csv(path):
    """Return (confcnv_cells, all_malig_cells) sets.

    Empty-string path = explicit skip (caller opted out of tier classification);
    returns empty sets silently. Any other failure path (file missing, header
    missing, required columns absent, zero barcodes parsed) raises
    MaligCsvError so it cannot be confused with a real "no candidate cells"
    biological result.
    """
    confcnv = set()
    all_malig = set()
    if not path:
        return confcnv, all_malig
    if not os.path.exists(path):
        raise MaligCsvError(f"--malig-csv {path} does not exist")
    with open(path) as f:
        r = csv.DictReader(f)
        fieldnames = r.fieldnames or []
        missing = [c for c in ("Barcode", "CNV_Evidence_Class") if c not in fieldnames]
        if missing:
            raise MaligCsvError(
                f"--malig-csv {path} missing required column(s) {missing}; "
                f"header was {fieldnames}"
            )
        for row in r:
            cb = (row.get("Barcode") or "").strip()
            if not cb:
                continue
            all_malig.add(cb)
            if row.get("CNV_Evidence_Class") == "Confident_CNV":
                confcnv.add(cb)
    if not all_malig:
        raise MaligCsvError(
            f"--malig-csv {path} has the right header but parsed 0 barcodes — "
            f"likely empty or corrupt"
        )
    return confcnv, all_malig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--chimeric", required=True)
    ap.add_argument("--starsolo-bam", required=True)
    ap.add_argument("--malig-csv", default="")
    ap.add_argument("--fusion-name", required=True)
    ap.add_argument("--chrom-A", required=True)
    ap.add_argument("--start-A", type=int, required=True)
    ap.add_argument("--end-A", type=int, required=True)
    ap.add_argument("--chrom-B", required=True)
    ap.add_argument("--start-B", type=int, required=True)
    ap.add_argument("--end-B", type=int, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    region_A = (args.chrom_A, args.start_A, args.end_A)
    region_B = (args.chrom_B, args.start_B, args.end_B)

    print(f"[{args.sample_id}/{args.fusion_name}] step 1: chimeric reads...", file=sys.stderr)
    fusion_reads = collect_fusion_read_names(args.chimeric, region_A, region_B)
    print(f"  {len(fusion_reads)} reads support {args.fusion_name}", file=sys.stderr)

    print(f"[{args.sample_id}/{args.fusion_name}] step 2: STARsolo BAM scan...", file=sys.stderr)
    try:
        cb_counts = scan_bam_for_cbs(args.starsolo_bam, fusion_reads, [region_A, region_B])
    except SamtoolsError as e:
        print(f"[{args.sample_id}/{args.fusion_name}] ERROR: {e}", file=sys.stderr)
        sys.exit(2)
    print(f"  {len(cb_counts)} unique CBs with ≥1 fusion read", file=sys.stderr)

    try:
        confcnv, all_malig = load_malig_csv(args.malig_csv)
    except MaligCsvError as e:
        print(f"[{args.sample_id}/{args.fusion_name}] ERROR: {e}", file=sys.stderr)
        sys.exit(3)
    if all_malig:
        print(f"  Malignancy CSV: {len(all_malig)} candidate cells "
              f"({len(confcnv)} ConfCNV)", file=sys.stderr)

    def tier(cb):
        if cb in confcnv:
            return "ConfCNV"
        if cb in all_malig:
            return "malig_other"
        if all_malig:
            return "outside"
        return "unknown"

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as out:
        out.write("sample_id\tfusion_name\tcb\tn_chimeric_reads\tmalignancy_tier\n")
        for cb, n in sorted(cb_counts.items(), key=lambda x: -x[1]):
            out.write(f"{args.sample_id}\t{args.fusion_name}\t{cb}\t{n}\t{tier(cb)}\n")
    print(f"Wrote {len(cb_counts)} cells to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
