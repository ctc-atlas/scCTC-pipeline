#!/usr/bin/env python3
"""03_ecdna_backsplice_pilot.py — same-gene back-splice scan for ecDNA-like signature.

Phase 2 fusion caller (R/13_clinical_genomics/fusion_caller.R) covers
**panel inter-gene fusions only** (EML4-ALK / CD74-ROS1 / etc.). It does NOT
scan same-gene back-splice junctions. This script reuses the same
Chimeric.out.junction inputs to fill that gap as cheap P1 audit.

Back-splice criterion (per STAR Chimeric.out.junction spec):
  - chr_donorA == chr_acceptorB
  - strand_donorA == strand_acceptorB
  - "+" strand: brkpt_donorA > brkpt_acceptorB  (downstream → upstream = circular)
  - "-" strand: brkpt_donorA < brkpt_acceptorB  (mirror of above)
  - 50 bp <= distance <= 2 Mb (filter out adjacent noise & gigantic events)

Three phases:
  --phase per_sample : per-sample scan → write per-sample cluster TSV
  --phase blacklist  : pool healthy WBC samples → write blacklist TSV
  --phase annotate   : annotate per-sample clusters with blacklist + ecDNA target gene

Output root: /path/to/scRNA-results/_bam_dark_matter_audit_20260526/03_ecdna_backsplice/
"""
import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path

import yaml

# ecDNA / oncogene amplification hot regions (GRCh38). Padded by 50 kb either side.
ECDNA_TARGETS = {
    "EGFR":   ("chr7",  55019032, 55211628),
    "MYC":    ("chr8",  127735434, 127741434),
    "CCND1":  ("chr11", 69641087, 69654474),
    "MDM2":   ("chr12", 68808172, 68850686),
    "CDK4":   ("chr12", 57747727, 57756069),
    "CCNE1":  ("chr19", 30302805, 30315215),
    "FGFR2":  ("chr10", 121478341, 121598458),
    "KRAS":   ("chr12", 25204789, 25250936),
    "MET":    ("chr7",  116672196, 116798386),
    "TERT":   ("chr5",  1253261, 1295184),
    "PDGFRA": ("chr4",  54229098, 54298247),
    "ERBB2":  ("chr17", 39688094, 39730426),
    "PIK3CA": ("chr3",  179148114, 179240093),
    "AR":     ("chrX",  67544022, 67730619),
    "BRAF":   ("chr7",  140719327, 140924928),
}
TARGET_PAD = 50000


def target_for_bin(chrom, pos):
    """Return target gene name if pos falls in any annotated ecDNA region."""
    for name, (c, s, e) in ECDNA_TARGETS.items():
        if chrom == c and (s - TARGET_PAD) <= pos <= (e + TARGET_PAD):
            return name
    return ""


def scan_one_sample(sid, chimeric_path, min_dist=50, max_dist=2_000_000, bin_size=10):
    """Stream-scan one sample using awk for speed; return dict[(chrom, donor_bin, acceptor_bin, strand)] -> read count.

    Uses awk to filter + bin (single C-implemented pass over 3-12 GB file), then
    Python aggregates the much smaller cluster output.
    """
    import subprocess
    awk_script = (
        f'NR > 1 && $1 == $4 && $3 == $6 {{'
        f'  d = $2 - $5;'
        f'  if (d < 0) d = -d;'
        f'  if (d < {min_dist} || d > {max_dist}) next;'
        f'  if ($3 == "+" && $2 <= $5) next;'
        f'  if ($3 == "-" && $2 >= $5) next;'
        f'  db = int($2 / {bin_size}) * {bin_size};'
        f'  ab = int($5 / {bin_size}) * {bin_size};'
        f'  print $1 "\\t" db "\\t" ab "\\t" $3;'
        f'}}'
    )
    proc = subprocess.Popen(["awk", "-F", "\t", awk_script, str(chimeric_path)],
                            stdout=subprocess.PIPE, text=True, bufsize=1 << 16)
    clusters = defaultdict(int)
    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 4:
            continue
        key = (parts[0], int(parts[1]), int(parts[2]), parts[3])
        clusters[key] += 1
    proc.wait()
    return clusters


def write_clusters(clusters, out_path, sid, min_reads=2):
    """Write clusters with read count >= min_reads to TSV."""
    rows = []
    for (chrom, donor_bin, acceptor_bin, strand), n in clusters.items():
        if n < min_reads:
            continue
        target = target_for_bin(chrom, donor_bin) or target_for_bin(chrom, acceptor_bin)
        rows.append({
            "sid": sid,
            "chrom": chrom,
            "donor_bin": donor_bin,
            "acceptor_bin": acceptor_bin,
            "strand": strand,
            "distance": abs(donor_bin - acceptor_bin),
            "n_reads": n,
            "target_gene": target,
        })
    rows.sort(key=lambda r: (-r["n_reads"], r["chrom"], r["donor_bin"]))
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else
                           ["sid", "chrom", "donor_bin", "acceptor_bin", "strand",
                            "distance", "n_reads", "target_gene"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def per_sample_phase(args):
    cfg = yaml.safe_load(open(args.config))
    out_root = Path(args.out_root)
    per_sample_dir = out_root / "per_sample"
    per_sample_dir.mkdir(parents=True, exist_ok=True)
    samples = cfg.get("samples", [])
    summary = []
    for i, sample in enumerate(samples, 1):
        sid = sample["id"]
        chim = Path(args.chimeric_root) / sid / f"{sid}.Chimeric.out.junction"
        if not chim.exists():
            print(f"[{i}/{len(samples)}] {sid:35s} NO_CHIMERIC", file=sys.stderr, flush=True)
            summary.append({"sid": sid, "status": "NO_CHIMERIC", "n_clusters": 0})
            continue
        out_tsv = per_sample_dir / f"{sid}.backsplice.tsv"
        # Skip if up to date
        if out_tsv.exists() and not args.force and out_tsv.stat().st_mtime > chim.stat().st_mtime:
            n = sum(1 for _ in open(out_tsv)) - 1
            print(f"[{i}/{len(samples)}] {sid:35s} cached n_clusters={n}", file=sys.stderr, flush=True)
            summary.append({"sid": sid, "status": "CACHED", "n_clusters": n})
            continue
        clusters = scan_one_sample(sid, chim,
                                   min_dist=args.min_dist,
                                   max_dist=args.max_dist,
                                   bin_size=args.bin_size)
        n_written = write_clusters(clusters, out_tsv, sid, min_reads=args.min_reads)
        print(f"[{i}/{len(samples)}] {sid:35s} {len(clusters):>8d} raw clusters → {n_written:>6d} with ≥{args.min_reads} reads",
              file=sys.stderr, flush=True)
        summary.append({"sid": sid, "status": "OK", "n_clusters": n_written})

    summary_path = out_root / "01_per_sample_summary.tsv"
    with open(summary_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sid", "status", "n_clusters"], delimiter="\t")
        w.writeheader()
        w.writerows(summary)
    print(f"\nPer-sample summary: {summary_path}", file=sys.stderr)


def blacklist_phase(args):
    """Build healthy WBC blacklist from a designated set of healthy WBC samples."""
    per_sample_dir = Path(args.out_root) / "per_sample"
    blacklist_path = Path(args.out_root) / "02_healthy_blacklist.tsv"

    healthy_sids = args.healthy_sids
    print(f"Building blacklist from {len(healthy_sids)} healthy samples:", file=sys.stderr)
    for sid in healthy_sids:
        print(f"  - {sid}", file=sys.stderr)

    sample_counts = defaultdict(lambda: defaultdict(int))  # cluster_key -> {sid: reads}
    for sid in healthy_sids:
        p = per_sample_dir / f"{sid}.backsplice.tsv"
        if not p.exists():
            print(f"  WARN: missing {p}", file=sys.stderr)
            continue
        with open(p) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                key = (row["chrom"], int(row["donor_bin"]), int(row["acceptor_bin"]), row["strand"])
                sample_counts[key][sid] = int(row["n_reads"])

    rows = []
    for key, sd in sample_counts.items():
        n_samples = len(sd)
        max_reads = max(sd.values())
        total_reads = sum(sd.values())
        if n_samples >= args.bl_min_samples or total_reads >= args.bl_min_reads_total:
            rows.append({
                "chrom": key[0],
                "donor_bin": key[1],
                "acceptor_bin": key[2],
                "strand": key[3],
                "n_healthy_samples": n_samples,
                "max_reads_in_one_healthy": max_reads,
                "total_reads_across_healthy": total_reads,
                "target_gene": target_for_bin(key[0], key[1]) or target_for_bin(key[0], key[2]),
            })
    rows.sort(key=lambda r: (-r["total_reads_across_healthy"], r["chrom"], r["donor_bin"]))
    with open(blacklist_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else
                           ["chrom", "donor_bin", "acceptor_bin", "strand",
                            "n_healthy_samples", "max_reads_in_one_healthy",
                            "total_reads_across_healthy", "target_gene"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\nBlacklist with {len(rows)} entries: {blacklist_path}", file=sys.stderr)


def annotate_phase(args):
    """Annotate per-sample clusters with blacklist + target hits, generate report."""
    out_root = Path(args.out_root)
    per_sample_dir = out_root / "per_sample"
    blacklist_path = out_root / "02_healthy_blacklist.tsv"
    out_path = out_root / "03_candidates_annotated.tsv"
    report_path = out_root / "03_candidates_report.md"

    # Load blacklist
    blacklist = {}
    with open(blacklist_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["chrom"], int(row["donor_bin"]), int(row["acceptor_bin"]), row["strand"])
            blacklist[key] = {
                "n_healthy_samples": int(row["n_healthy_samples"]),
                "max_reads_in_one_healthy": int(row["max_reads_in_one_healthy"]),
                "total_reads_across_healthy": int(row["total_reads_across_healthy"]),
            }
    print(f"Loaded blacklist with {len(blacklist)} entries", file=sys.stderr)

    cfg = yaml.safe_load(open(args.config))
    sample_meta = {s["id"]: s for s in cfg.get("samples", [])}

    rows = []
    for p in sorted(per_sample_dir.glob("*.backsplice.tsv")):
        sid = p.stem.replace(".backsplice", "")
        meta = sample_meta.get(sid, {})
        if sid in args.healthy_sids:
            continue  # skip healthy samples as candidates
        with open(p) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                key = (r["chrom"], int(r["donor_bin"]), int(r["acceptor_bin"]), r["strand"])
                n_reads = int(r["n_reads"])
                bl = blacklist.get(key)
                healthy_max = bl["max_reads_in_one_healthy"] if bl else 0
                healthy_total = bl["total_reads_across_healthy"] if bl else 0
                healthy_samples = bl["n_healthy_samples"] if bl else 0
                target = r.get("target_gene", "")
                # Track B specificity gate per §4.1:
                #   ≥5 reads absolute AND ≥3× max healthy baseline
                passes_specificity = (n_reads >= args.min_reads_call and
                                      n_reads >= 3 * max(healthy_max, 1))
                # Only emit candidates that hit target ecDNA region OR pass specificity gate
                if not target and n_reads < args.min_reads_emit:
                    continue
                rows.append({
                    "sid": sid,
                    "disease": meta.get("disease", ""),
                    "target_tumor_type": meta.get("target_tumor_type", ""),
                    "chrom": r["chrom"],
                    "donor_bin": r["donor_bin"],
                    "acceptor_bin": r["acceptor_bin"],
                    "strand": r["strand"],
                    "distance": r["distance"],
                    "n_reads": n_reads,
                    "target_gene": target,
                    "healthy_max_reads": healthy_max,
                    "healthy_total_reads": healthy_total,
                    "n_healthy_samples_with_reads": healthy_samples,
                    "passes_specificity": int(passes_specificity),
                })
    rows.sort(key=lambda r: (-int(r["passes_specificity"]), r["target_gene"] or "zzz", -r["n_reads"]))
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else [],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\nAnnotated candidates: {out_path} ({len(rows)} rows)", file=sys.stderr)

    # Markdown report — focus on target-gene candidates passing specificity
    passing = [r for r in rows if r["target_gene"] and r["passes_specificity"]]
    nsclc = [r for r in passing if "non_small_cell" in r["target_tumor_type"].lower()]
    sclc = [r for r in passing if "small_cell_lung" in r["target_tumor_type"].lower() and "non_" not in r["target_tumor_type"].lower()]
    other = [r for r in passing if r not in nsclc + sclc]

    with open(report_path, "w") as f:
        f.write(f"# ecDNA back-splice cheap audit — report\n\n")
        f.write(f"- Per-sample clusters scanned: see `01_per_sample_summary.tsv`\n")
        f.write(f"- Healthy blacklist size: {len(blacklist)}\n")
        f.write(f"- Total annotated candidates: {len(rows)}\n")
        f.write(f"- Passing §4.1 specificity (≥{args.min_reads_call} reads + ≥3× max healthy): {len(passing)}\n")
        f.write(f"  - NSCLC: {len(nsclc)}\n  - SCLC: {len(sclc)}\n  - Other: {len(other)}\n\n")
        for label, subset in (("NSCLC", nsclc), ("SCLC", sclc), ("Other tumor types", other)):
            if not subset:
                continue
            f.write(f"## {label} candidates passing specificity gate\n\n")
            f.write("| Sample | Gene | chr | donor_bin | acceptor_bin | dist | reads | healthy_max | passes |\n")
            f.write("|---|---|---|---|---|---|---|---|---|\n")
            for r in subset[:30]:
                f.write(f"| {r['sid']} | {r['target_gene']} | {r['chrom']} | {r['donor_bin']} | {r['acceptor_bin']} | {r['distance']} | {r['n_reads']} | {r['healthy_max_reads']} | {'✅' if r['passes_specificity'] else '⚠️'} |\n")
            f.write("\n")
    print(f"Report: {report_path}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True, choices=["per_sample", "blacklist", "annotate", "all"])
    ap.add_argument("--config", default="configs/run_config_all_samples_20260526.yaml")
    ap.add_argument("--chimeric-root", default=os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_chimeric_audit")
    ap.add_argument("--out-root", default=os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_bam_dark_matter_audit_20260526/03_ecdna_backsplice")
    ap.add_argument("--bin-size", type=int, default=10)
    ap.add_argument("--min-dist", type=int, default=50)
    ap.add_argument("--max-dist", type=int, default=2_000_000)
    ap.add_argument("--min-reads", type=int, default=2,
                    help="min reads to include a cluster in per-sample TSV")
    ap.add_argument("--min-reads-emit", type=int, default=3,
                    help="min reads to emit non-target candidates")
    ap.add_argument("--min-reads-call", type=int, default=5,
                    help="min reads for §4.1 specificity call")
    ap.add_argument("--force", action="store_true", help="rerun per-sample even if cached")
    ap.add_argument("--bl-min-samples", type=int, default=3,
                    help="cluster in ≥N healthy samples → blacklist")
    ap.add_argument("--bl-min-reads-total", type=int, default=10,
                    help="cluster with ≥N total reads across healthy → blacklist")
    ap.add_argument("--healthy-sids", nargs="*",
                    default=[
                        # Female healthy WBC (no spike) — for matched controls
                        "WBC-20250702-1", "WBC-20251105-1", "WBC-20251124-1",
                        "WBC-20251105-2", "WBC-20251204-1", "WBC-20251215-H2-1",
                        # Male healthy WBC (no spike)
                        "WBC-20250821-2", "WBC-20250821-3", "RM260316-1",
                    ],
                    help="healthy WBC SIDs to pool for blacklist")
    args = ap.parse_args()

    Path(args.out_root).mkdir(parents=True, exist_ok=True)

    if args.phase in ("per_sample", "all"):
        per_sample_phase(args)
    if args.phase in ("blacklist", "all"):
        blacklist_phase(args)
    if args.phase in ("annotate", "all"):
        annotate_phase(args)


if __name__ == "__main__":
    main()
