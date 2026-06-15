#!/usr/bin/env python3
"""per_sample_noise_scan.py — A.1 per-sample fusion noise distribution check.

Question (task A.1, docs/improvement/todo/phase2_fusion_per_sample_noise_check.md):
is the number of panel fusions whose top 10bp bin clears the caller's read-count
gate correlated with sample-level chimeric noise / sequencing depth? If so, the
absolute `>=3 reads/molecules` threshold in chimeric_scan_panel.py carries a
per-sample confounder and a sample-normalized threshold is warranted
(docs/lessons_learned.md §0.16).

Reframing vs the 2026-05-26 spec: chimeric_scan_panel.py emits exactly ONE row
per panel fusion (the single highest-read 10bp bin), so per-sample "candidate
count" is structurally capped at the panel size (13) and cannot pile up. The
noise-relevant metric is therefore HOW MANY of those top bins clear the gate,
not how many rows are emitted.

Per sample, emits one TSV row:
  sid
  total_chimeric_reads   STAR Log.final.out "Number of chimeric reads"
  n_input_reads          STAR Log.final.out "Number of input reads" (depth)
  uniquely_mapped        STAR Log.final.out "Uniquely mapped reads number"
  backsplice_clusters    03_ecdna_backsplice 01_per_sample_summary.tsv (2nd proxy)
  in_panel_reads         chimeric reads landing in >=1 fusion partner-pair window
  n_topbin_ge3_raw       # fusions whose top bin has >= min_cluster reads
  n_topbin_ge3_filtered  same, but top bin additionally NOT blacklisted / not
                         low-complexity / not interspersed-repeat

The filtered metric reproduces chimeric_scan_panel.py's passes_filter EXACTLY
(same gate functions, imported below) MINUS the UMI molecule-dedup gate (§3.1).
The GA caller's UMI gate can only LOWER the passing count, so filtered here is
an UPPER BOUND on the real caller's per-sample passing-fusion count: if even
this upper bound shows no noise correlation, the GA caller is safe.

Environment: python under ~/miniconda3/envs/sc_env/bin; samtools/tabix under
~/miniconda3/envs/bam_tools/bin (resolved inside the imported scanner module).
"""
import argparse
import csv
import os
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import yaml

# Import the production caller's gate functions so the "filtered" metric is
# byte-for-byte the same logic the clinical pipeline applies (no reimplementation
# drift). chimeric_scan_panel.py lives in scripts/clinical_genomics/.
_REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(_REPO_ROOT / "scripts" / "clinical_genomics"))
from chimeric_scan_panel import (  # noqa: E402
    load_blacklist,
    low_complexity,
    interspersed_repeat,
    validate_repeats_bed,
    TabixError,
)

CHIMERIC_ROOT_DEFAULT = os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_chimeric_audit"
BACKSPLICE_SUMMARY_DEFAULT = (
    os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_bam_dark_matter_audit_20260526/"
    "03_ecdna_backsplice/01_per_sample_summary.tsv"
)
GENOME_FA_DEFAULT = "/path/to/raw-matrices/GRCh38-2020-A/genome.fa"
REPEATS_BED_DEFAULT = "/path/to/references/repeats/hg38_rmsk_interspersed.bed.gz"
OUT_ROOT_DEFAULT = os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_fusion_noise_check_20260528"


def load_fusions(panel_path):
    """Return dict[name] -> (A_region, B_region) with regions as (chrom,start,end)."""
    with open(panel_path) as f:
        panel = yaml.safe_load(f)
    fusions = {}
    for fu in panel.get("fusions", []):
        fusions[fu["name"]] = (
            (fu["partner_A"]["chrom"], fu["partner_A"]["start"], fu["partner_A"]["end"]),
            (fu["partner_B"]["chrom"], fu["partner_B"]["start"], fu["partner_B"]["end"]),
        )
    return fusions


def build_awk(fusions, bin_size):
    """Generate an awk program that, per junction data row, prints one
    'F<TAB>name<TAB>cA<TAB>binA<TAB>cB<TAB>binB' line per matching fusion (both
    orientations, mirroring chimeric_scan_panel.py in_region()), and one 'P'
    line if the row matched >=1 fusion (counts in-panel reads without
    double-counting a read that hits two overlapping panels).

    Binning uses donorA ($1/$2) and acceptorB ($4/$5) as-is, identical to the
    caller's bin_key = (cA, pA//bin*bin, cB, pB//bin*bin).
    """
    tests = []
    for name, (A, B) in fusions.items():
        (ca, sa, ea), (cb, sb, eb) = A, B
        # orientation 1: donor in A, acceptor in B; orientation 2: donor in B, acceptor in A
        o1 = (f'(cA=="{ca}"&&pA>={sa}&&pA<={ea}&&cB=="{cb}"&&pB>={sb}&&pB<={eb})')
        o2 = (f'(cA=="{cb}"&&pA>={sb}&&pA<={eb}&&cB=="{ca}"&&pB>={sa}&&pB<={ea})')
        tests.append(
            f'if ({o1}||{o2}) {{ print "F\\t{name}\\t"cA"\\t"binA"\\t"cB"\\t"binB; m=1 }}'
        )
    body = " ".join(tests)
    return (
        f'NR>1 && NF>=10 {{'
        f'  cA=$1; pA=$2; cB=$4; pB=$5;'
        f'  binA=int(pA/{bin_size})*{bin_size}; binB=int(pB/{bin_size})*{bin_size};'
        f'  m=0; {body}'
        f'  if (m) print "P";'
        f'}}'
        f'END {{ print "T\\t" (NR>0 ? NR-1 : 0) }}'  # junction-record count (minus header)
    )


def read_log_final(path):
    """Parse the three STAR Log.final.out integer fields. Returns dict; missing
    fields become -1 so they are visibly absent rather than silently 0."""
    want = {
        "Number of chimeric reads": "total_chimeric_reads",
        "Number of input reads": "n_input_reads",
        "Uniquely mapped reads number": "uniquely_mapped",
    }
    out = {v: -1 for v in want.values()}
    if not os.path.exists(path):
        return out
    with open(path) as f:
        for line in f:
            if "|" not in line:
                continue
            label, val = line.split("|", 1)
            key = want.get(label.strip())
            if key:
                val = val.strip()
                out[key] = int(val) if val.isdigit() else -1
    return out


def scan_one_sample(sid, chim_path, awk_program, fusions, blacklist,
                    genome_fa, repeats_bed, repeats_active, min_cluster, bin_size):
    """awk-filter the junction file, aggregate per-fusion top bin, apply gates.

    Returns dict of per-sample metrics. The expensive part (awk over the whole
    junction file) is C-speed; only ~len(fusions) faidx/tabix calls follow.
    """
    counts = defaultdict(lambda: defaultdict(int))  # name -> bin_key -> reads
    in_panel_reads = 0
    junction_records = -1
    proc = subprocess.Popen(
        ["awk", "-F", "\t", awk_program, str(chim_path)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in proc.stdout:
        if line[0] == "P":
            in_panel_reads += 1
            continue
        if line[0] == "T":
            junction_records = int(line.rstrip("\n").split("\t")[1])
            continue
        # "F\tname\tcA\tbinA\tcB\tbinB"
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 6:
            continue
        _, name, cA, binA, cB, binB = parts
        counts[name][(cA, int(binA), cB, int(binB))] += 1
    _out, err = proc.communicate()
    if proc.returncode != 0:
        raise RuntimeError(f"awk failed on {chim_path}: {(err or '').strip()[:300]}")

    n_raw = 0
    n_filtered = 0
    for name, (A, B) in fusions.items():
        bins = counts.get(name)
        if not bins:
            continue
        best_bin, best_n = max(bins.items(), key=lambda kv: kv[1])
        if best_n < min_cluster:
            continue
        n_raw += 1
        cA, binA, cB, binB = best_bin
        in_bl = best_bin in blacklist.get(name, set())
        lc = (low_complexity(cA, binA + 5, genome_fa) or
              low_complexity(cB, binB + 5, genome_fa))
        ir_blocks = False
        if repeats_active:
            try:
                ir_blocks = (interspersed_repeat(cA, binA + 5, repeats_bed) or
                             interspersed_repeat(cB, binB + 5, repeats_bed))
            except TabixError as e:
                print(f"WARN: {sid} {name} repeat lookup failed, treated as "
                      f"not-in-repeat: {e}", file=sys.stderr)
                ir_blocks = False
        if not (in_bl or lc or ir_blocks):
            n_filtered += 1

    return {
        "sid": sid,
        "junction_records": junction_records,
        "in_panel_reads": in_panel_reads,
        "n_topbin_ge3_raw": n_raw,
        "n_topbin_ge3_filtered": n_filtered,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chimeric-root", default=CHIMERIC_ROOT_DEFAULT)
    ap.add_argument("--panel", default=str(_REPO_ROOT / "configs/clinical_panels/pan_cancer_panel.yaml"))
    ap.add_argument("--blacklist", default=str(_REPO_ROOT / "configs/clinical_panels/healthy_wbc_fusion_blacklist.tsv"))
    ap.add_argument("--backsplice-summary", default=BACKSPLICE_SUMMARY_DEFAULT)
    ap.add_argument("--genome-fa", default=GENOME_FA_DEFAULT)
    ap.add_argument("--repeats-bed", default=REPEATS_BED_DEFAULT)
    ap.add_argument("--out-root", default=OUT_ROOT_DEFAULT)
    ap.add_argument("--bin-size", type=int, default=10)
    ap.add_argument("--min-cluster", type=int, default=3)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--limit", type=int, default=0, help="process only first N samples (smoke test)")
    args = ap.parse_args()

    out_root = Path(args.out_root)
    out_root.mkdir(parents=True, exist_ok=True)

    fusions = load_fusions(args.panel)
    blacklist = load_blacklist(args.blacklist)
    awk_program = build_awk(fusions, args.bin_size)
    repeats_active = bool(args.repeats_bed) and validate_repeats_bed(args.repeats_bed)
    print(f"{len(fusions)} fusions; blacklist {sum(len(b) for b in blacklist.values())} bins; "
          f"repeat gate {'ACTIVE' if repeats_active else 'DISABLED'}", file=sys.stderr)

    # back-splice cluster count (2nd noise proxy)
    backsplice = {}
    if os.path.exists(args.backsplice_summary):
        with open(args.backsplice_summary) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("status") == "OK":
                    backsplice[r["sid"]] = int(r["n_clusters"])

    # discover samples
    samples = []
    for d in sorted(Path(args.chimeric_root).iterdir()):
        if not d.is_dir():
            continue
        sid = d.name
        chim = d / f"{sid}.Chimeric.out.junction"
        if chim.exists():
            samples.append((sid, chim))
    if args.limit:
        samples = samples[:args.limit]
    print(f"Scanning {len(samples)} samples with {args.workers} workers", file=sys.stderr)

    rows = {}

    def work(sid, chim):
        m = scan_one_sample(sid, chim, awk_program, fusions, blacklist,
                            args.genome_fa, args.repeats_bed, repeats_active,
                            args.min_cluster, args.bin_size)
        log = read_log_final(str(chim.parent / f"{sid}.Log.final.out"))
        m.update(log)
        m["backsplice_clusters"] = backsplice.get(sid, -1)
        return m

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(work, sid, chim): sid for sid, chim in samples}
        done = 0
        for fut in as_completed(futs):
            sid = futs[fut]
            try:
                m = fut.result()
                rows[sid] = m
                done += 1
                print(f"[{done}/{len(samples)}] {sid:32s} recs={m['junction_records']:>12d} "
                      f"in_panel={m['in_panel_reads']:>6d} raw={m['n_topbin_ge3_raw']:>2d} "
                      f"filt={m['n_topbin_ge3_filtered']:>2d}", file=sys.stderr, flush=True)
            except Exception as e:
                print(f"ERR {sid}: {e}", file=sys.stderr, flush=True)

    cols = ["sid", "junction_records", "total_chimeric_reads", "n_input_reads",
            "uniquely_mapped", "backsplice_clusters", "in_panel_reads",
            "n_topbin_ge3_raw", "n_topbin_ge3_filtered"]
    out_tsv = out_root / "per_sample_fusion_noise.tsv"
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for sid in sorted(rows):
            w.writerow({c: rows[sid][c] for c in cols})
    print(f"\nWrote {len(rows)} rows -> {out_tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
