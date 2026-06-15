#!/usr/bin/env python3
"""chimeric_scan_panel.py — per-sample fusion scan with blacklist + low-complexity + interspersed-repeat filters.

Inputs:
  --junction       Chimeric.out.junction (STAR plain chimeric output)
  --panel          Resolved panel YAML (with fusion partner regions)
  --blacklist      Healthy-WBC fusion blacklist TSV (from build_healthy_blacklist.py)
  --out            Output TSV (per-fusion candidates)
  --genome-fa      (optional) genome.fa for low-complexity check (default GRCh38-2020-A)
  --starsolo-bam   (optional) STARsolo BAM with CB+UB tags. When provided, bins
                   passing the raw read-count threshold get a unique-molecule
                   count via CB-grouped UMI 1MM collapse; n_molecules then
                   replaces n_reads as the threshold input. Without this flag
                   the scanner falls back to the legacy read-count threshold
                   (preserves pre-§3.1 behavior).
  --repeats-bed    (optional) tabix-indexed BED of interspersed-repeat features
                   (SINE/LINE/LTR/DNA). When provided, the in_repeat column is
                   populated by querying ±5bp around each candidate top
                   breakpoint on both partner sides. Default produced by
                   scripts/ops/build_repeats_bed.sh from UCSC's RepeatMasker
                   track (per §3.3 of the RM260420-3 audit). Without this flag,
                   the in_repeat column is empty and the gate is disabled
                   (legacy behavior preserved).

Output TSV columns (one row per fusion candidate cluster found):
  fusion_name      gene_pair name
  chrom_A pos_A    breakpoint A center (10bp bin)
  chrom_B pos_B    breakpoint B center
  n_reads          total reads in this 10bp bin (pre-dedup)
  n_molecules      unique (CB, UB-after-1MM-collapse) molecules from BAM lookup,
                   computed only when --starsolo-bam supplied AND raw n_reads
                   >= min_cluster (early-exit otherwise). Empty string means
                   "not computed" (no BAM, or pruned by early-exit).
  in_blacklist     1 if breakpoint is in healthy-WBC blacklist
  low_complexity   1 if ±20bp at either breakpoint has homopolymer >=8bp
  in_repeat        1 if ±5bp at either breakpoint overlaps any
                   SINE/LINE/LTR/DNA feature in --repeats-bed. "0" = checked,
                   no overlap. Empty string = NOT checked (no --repeats-bed, or
                   the repeat resource failed validation / a tabix query
                   errored — never reported as "0").
  passes_filter    1 if threshold_input >= min_cluster AND not blacklisted AND
                   not low-complexity AND not in_repeat. threshold_input =
                   n_molecules when BAM provided, else n_reads.
  top_breakpoint   exact bp pair of the most-frequent (pA, pB) within the bin
"""
import argparse
import collections
import os
import subprocess
import sys
import yaml
import re

SAMTOOLS = "${HOME}/miniconda3/envs/bam_tools/bin/samtools"
TABIX    = "${HOME}/miniconda3/envs/bam_tools/bin/tabix"
GENOME_FA_DEFAULT = "/path/to/raw-matrices/GRCh38-2020-A/genome.fa"
REPEATS_BED_DEFAULT = "/path/to/references/repeats/hg38_rmsk_interspersed.bed.gz"


def in_region(chrom, pos, region):
    return chrom == region[0] and region[1] <= pos <= region[2]


def low_complexity(chrom, pos, genome_fa, window=20):
    """True if a homopolymer run >=8 bp exists in ±window around pos."""
    try:
        out = subprocess.run(
            [SAMTOOLS, "faidx", genome_fa, f"{chrom}:{pos - window}-{pos + window}"],
            capture_output=True, text=True, check=True)
        seq = "".join(out.stdout.split("\n")[1:]).upper()
        if re.search(r"A{8,}|T{8,}|G{8,}|C{8,}", seq):
            return True
        for b in "ACGT":
            if seq.count(b) > 0.55 * len(seq):
                return True
        return False
    except Exception:
        return False


class TabixError(RuntimeError):
    """tabix query failed — surface, don't silently treat as in_repeat=0."""


def interspersed_repeat(chrom, pos, repeats_bed, window=5):
    """True if ±window bp around pos overlaps any interspersed-repeat feature
    (SINE/LINE/LTR/DNA) in the tabix-indexed BED at repeats_bed.

    Used as an additional pre-filter on top of the existing low_complexity()
    homopolymer check. Catches Alu/L1/LTR-mediated chimeric misalignments that
    are not adjacent to a homopolymer run (the RM260420-3 BCR-ABL1 audit case:
    chr9:130852503 in AluSx3, chr22:23445317 in L1ME1 — both invisible to
    low_complexity but obvious in RepeatMasker annotation).

    Window of ±5bp (NOT the ±20bp used by low_complexity): repeat-mediated
    artifacts sit DEEP inside a repeat element (Alu ~300bp, L1 up to 6kb), so a
    tiny window catches them regardless. The ±5 just covers the offset between
    the 10bp-bin-center query point (pos = bin_start + 5) and the true
    breakpoint. A tight window minimizes the risk of wrongly suppressing a real
    fusion whose breakpoint happens to lie just outside a repeat — empirically
    the one confirmed real fusion in the cohort (CTC-20260101-1 CD74-ROS1,
    chr5:150404679) is ~460bp from its nearest repeat, far outside any plausible
    window, but the principle protects future real fusions with repeat-proximal
    breakpoints.

    Failure mode policy: raises TabixError on any tabix subprocess failure
    (broken index, non-bgzipped BED, missing tabix binary, malformed region,
    timeout). The caller MUST distinguish "queried OK, no hit" (in_repeat=0)
    from "could not query" (in_repeat left empty) — silently returning False
    on failure would emit in_repeat=0 for an unchecked breakpoint, which is
    the no-silent-fallback violation flagged in review 001. A successful query
    on an unknown contig legitimately returns no rows (tabix exits 0), which is
    a real no-hit, not a failure.
    """
    try:
        out = subprocess.run(
            [TABIX, repeats_bed, f"{chrom}:{pos - window}-{pos + window}"],
            capture_output=True, text=True, check=True, timeout=5)
        return bool(out.stdout.strip())  # any feature returned = hit
    except subprocess.CalledProcessError as e:
        raise TabixError(
            f"tabix {chrom}:{pos - window}-{pos + window} on {repeats_bed} "
            f"returned {e.returncode}; stderr: {(e.stderr or '').strip()[:300]}")
    except (subprocess.TimeoutExpired, FileNotFoundError, OSError) as e:
        raise TabixError(f"tabix query failed on {repeats_bed}: {e}")


def validate_repeats_bed(repeats_bed):
    """Probe the repeat resource once before enabling the gate. Returns True if
    usable; otherwise prints an explicit WARN and returns False so the caller
    leaves in_repeat empty (gate disabled) rather than emitting a misleading 0.

    Checks: BED exists, .tbi index exists, and a probe tabix query succeeds.
    """
    if not os.path.exists(repeats_bed):
        print(f"WARN: --repeats-bed {repeats_bed} does not exist — "
              f"interspersed-repeat gate DISABLED (in_repeat left empty)",
              file=sys.stderr)
        return False
    if not os.path.exists(repeats_bed + ".tbi"):
        print(f"WARN: tabix index {repeats_bed}.tbi missing — "
              f"interspersed-repeat gate DISABLED (in_repeat left empty)",
              file=sys.stderr)
        return False
    try:
        interspersed_repeat("chr1", 1_000_000, repeats_bed)  # probe
        return True
    except TabixError as e:
        print(f"WARN: repeat-BED probe query failed — interspersed-repeat gate "
              f"DISABLED (in_repeat left empty): {e}", file=sys.stderr)
        return False


class SamtoolsError(RuntimeError):
    """samtools view returned nonzero during molecule lookup — surface, don't silent-zero."""


def collapse_umis_simple_1mm(umis):
    """Count unique molecules among UMIs by symmetric 1-base-mismatch collapse.

    Builds an undirected graph where edges connect UMIs of equal length differing
    by exactly one base; returns the number of connected components. Discards
    empty / missing-UMI entries (caller decides how to count those).

    NOTE: not exactly STARsolo's directional `1MM_CR` algorithm — that one only
    collapses a child UMI into a parent when parent_count >= 2 * child_count.
    The simple symmetric version may over-collapse a head-to-head pair that CR
    would keep separate, giving a LOWER bound on the unique-molecule count.
    For the artifact-vs-real-fusion threshold gate this scanner implements,
    a lower bound is the conservative direction (fewer molecules = stricter
    filter = harder for borderline real fusions to pass, but the threshold
    is recalibrate-able if needed).
    """
    valid = [u for u in umis if u and u != "-"]
    if not valid:
        return 0
    n = len(valid)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj

    for i in range(n):
        for j in range(i + 1, n):
            if len(valid[i]) != len(valid[j]):
                continue
            diff = sum(1 for a, b in zip(valid[i], valid[j]) if a != b)
            if diff <= 1:
                union(i, j)
    return len({find(i) for i in range(n)})


def count_molecules(bam_path, read_names, regions):
    """Look up CB+UB tags for the given read_names by scanning the partner BAM
    regions; return total unique molecules (sum over CBs of UMI-collapsed counts).

    read_names: set of chimeric read names recorded by STAR for this bin
    regions: iterable of (chrom, start, end) — typically the two partner regions

    Reads with valid CB but missing/'-' UB are counted as **+1 molecule each**
    regardless of whether the CB also has valid-UMI reads. Rationale: without
    a resolved UMI we cannot decide whether two missing-UMI reads are PCR
    duplicates of one template or distinct molecules; the conservative-for-
    real-fusions direction is to treat each as a distinct observation. This
    biases the gate toward NOT suppressing borderline real signals at the
    cost of being slightly more permissive on samples with many failed UMI
    calls (uncommon — usually a few percent at most).

    KNOWN UNDERCOUNT in the OPPOSITE direction: a chimeric read's primary
    alignment can fall outside the queried partner regions (observed on
    RM260420-3 BCR-ABL1: 1 of 9 reads not retrieved from the two partner-
    region queries). The returned count is a LOWER bound on the true unique-
    molecule support — sufficient for artifact suppression (lower-bound still
    well below threshold), but can in principle false-negative-suppress
    borderline real fusions. Future improvement: `samtools view -N <name-list>`
    whole-BAM scan at higher I/O cost.
    """
    by_cb_umis = collections.defaultdict(list)
    # Missing-UB reads are tracked by (CB, read_name) — a single chimeric read
    # can appear once per partner-region scan, so counting raw alignment records
    # would double-count it. Deduping by read name within CB enforces "+1 per
    # unique read with missing UMI" as the docstring promises.
    missing_umi_reads_per_cb = collections.defaultdict(set)
    for chrom, start, end in regions:
        cmd = [SAMTOOLS, "view", bam_path, f"{chrom}:{start}-{end}"]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True)
        for line in proc.stdout:
            cols = line.split("\t")
            if len(cols) < 11 or cols[0] not in read_names:
                continue
            read_name = cols[0]
            cb, ub = "", ""
            for t in cols[11:]:
                if t.startswith("CB:Z:"):
                    cb = t[5:].strip()
                elif t.startswith("UB:Z:"):
                    ub = t[5:].strip()
            if not cb or cb == "-":
                continue
            if ub and ub != "-":
                by_cb_umis[cb].append(ub)
            else:
                missing_umi_reads_per_cb[cb].add(read_name)
        _stdout_rest, stderr_text = proc.communicate()
        if proc.returncode != 0:
            raise SamtoolsError(
                f"samtools view {chrom}:{start}-{end} on {bam_path} returned "
                f"{proc.returncode}; stderr: {(stderr_text or '').strip()[:500]}"
            )
    total = 0
    for cb, umis in by_cb_umis.items():
        # Dedup duplicate same-UMI records first (a read can appear twice if it
        # has both partner-region alignments hit by the two samtools view calls),
        # then 1MM-collapse what remains.
        total += collapse_umis_simple_1mm(set(umis))
    # +1 per unique (CB, read_name) with missing UB — see docstring.
    for cb, read_names_set in missing_umi_reads_per_cb.items():
        total += len(read_names_set)
    return total


def load_blacklist(path):
    """Returns dict[fusion_name] -> set of (cA, pA_bin, cB, pB_bin) tuples."""
    blacklist = collections.defaultdict(set)
    if not path or not os.path.exists(path):
        return blacklist
    with open(path) as f:
        header = f.readline()  # skip
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            name, cA, pA, cB, pB = parts[0], parts[1], int(parts[2]), parts[3], int(parts[4])
            blacklist[name].add((cA, pA, cB, pB))
    return blacklist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--junction", required=True)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--blacklist", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--genome-fa", default=GENOME_FA_DEFAULT)
    ap.add_argument("--bin-size", type=int, default=10)
    ap.add_argument("--min-cluster", type=int, default=3,
                    help="Min reads (or molecules, if --starsolo-bam given) at "
                         "same 10bp bin to pass the threshold")
    ap.add_argument("--starsolo-bam", default="",
                    help="STARsolo BAM with CB+UB tags. When provided, the "
                         "threshold gate uses unique-molecule count (CB-grouped, "
                         "UMI 1MM-collapsed) instead of raw read count. Bins "
                         "below raw min-cluster are early-exited and get an "
                         "empty n_molecules.")
    ap.add_argument("--repeats-bed", default="",
                    help="Tabix-indexed BED of interspersed repeats (SINE/LINE/"
                         "LTR/DNA, from scripts/ops/build_repeats_bed.sh). When "
                         "provided AND validated at startup, candidates whose "
                         "top breakpoint (either partner side) overlaps ±5bp "
                         "with any repeat feature get in_repeat=1 and fail "
                         "passes_filter. If the resource fails validation the "
                         "gate is disabled with a WARN and in_repeat is left "
                         f"empty. Suggested default path: {REPEATS_BED_DEFAULT}.")
    args = ap.parse_args()

    # Validate the repeat resource ONCE up front. repeats_active gates whether
    # in_repeat is computed at all — when False, the column is left empty
    # ("not checked") rather than "0" (checked, no hit). A broken resource
    # WARNs and disables the gate; it does not halt fusion calling, since the
    # repeat filter is additive on top of blacklist / low-complexity / UMI.
    repeats_active = bool(args.repeats_bed) and validate_repeats_bed(args.repeats_bed)
    if args.repeats_bed and repeats_active:
        print(f"Interspersed-repeat gate ACTIVE: {args.repeats_bed}", file=sys.stderr)

    with open(args.panel) as f:
        panel = yaml.safe_load(f)
    fusions = {}
    for fu in panel.get("fusions", []):
        fusions[fu["name"]] = {
            "A": (fu["partner_A"]["chrom"], fu["partner_A"]["start"], fu["partner_A"]["end"]),
            "B": (fu["partner_B"]["chrom"], fu["partner_B"]["start"], fu["partner_B"]["end"]),
            "indication": fu.get("indication", ""),
        }

    blacklist = load_blacklist(args.blacklist)
    print(f"Loaded {len(fusions)} fusions, blacklist: "
          f"{sum(len(b) for b in blacklist.values())} bins", file=sys.stderr)

    # Pass 1: cluster all reads per fusion
    candidates = collections.defaultdict(lambda: collections.defaultdict(list))
    # candidates[fusion_name][bin_key] = [(exact_pA, exact_pB, read_name), ...]
    if not os.path.exists(args.junction) or os.path.getsize(args.junction) < 1000:
        print(f"WARNING: junction file empty or missing: {args.junction}", file=sys.stderr)
        # Write empty output with header (includes n_molecules + in_repeat columns)
        with open(args.out, "w") as out:
            out.write("fusion_name\tindication\tchrom_A\tpos_A\tchrom_B\tpos_B\t"
                      "n_reads\tn_molecules\tin_blacklist\tlow_complexity\t"
                      "in_repeat\tpasses_filter\ttop_breakpoint\n")
        return

    with open(args.junction) as f:
        f.readline()  # header
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 10:
                continue
            cA, pA = cols[0], int(cols[1])
            cB, pB = cols[3], int(cols[4])
            read_name = cols[9]
            for name, regs in fusions.items():
                if (in_region(cA, pA, regs["A"]) and in_region(cB, pB, regs["B"])) or \
                   (in_region(cA, pA, regs["B"]) and in_region(cB, pB, regs["A"])):
                    bin_key = (cA, pA // args.bin_size * args.bin_size,
                               cB, pB // args.bin_size * args.bin_size)
                    candidates[name][bin_key].append((pA, pB, read_name))

    # Pass 2: emit per-cluster rows
    with open(args.out, "w") as out:
        out.write("fusion_name\tindication\tchrom_A\tpos_A\tchrom_B\tpos_B\t"
                  "n_reads\tn_molecules\tin_blacklist\tlow_complexity\t"
                  "in_repeat\tpasses_filter\ttop_breakpoint\n")
        # Always emit one summary row per fusion (even if empty) so report sees all panel fusions
        for name in sorted(fusions):
            bins = candidates.get(name, {})
            # Find best (highest n_reads) bin
            best_bin = None
            best_n = 0
            for bin_key, reads in bins.items():
                if len(reads) > best_n:
                    best_n = len(reads)
                    best_bin = bin_key
            if best_bin is None:
                # No reads at all
                out.write(f"{name}\t{fusions[name]['indication']}\t-\t0\t-\t0\t"
                          f"0\t\t0\t0\t\t0\t-\n")
                continue
            cA, pA, cB, pB = best_bin
            n = best_n
            in_bl = 1 if best_bin in blacklist.get(name, set()) else 0
            lc = 1 if (low_complexity(cA, pA + 5, args.genome_fa) or
                       low_complexity(cB, pB + 5, args.genome_fa)) else 0

            # Interspersed-repeat filter (only when the gate validated OK at
            # startup). Empty string = "not checked" (no/broken BED) and does
            # NOT contribute to passes_filter. A per-row tabix failure (rare
            # after the startup probe) also leaves it empty + WARNs — never
            # emits "0" for an unchecked breakpoint.
            ir_str = ""
            ir_blocks = False
            if repeats_active:
                try:
                    ir = 1 if (interspersed_repeat(cA, pA + 5, args.repeats_bed) or
                               interspersed_repeat(cB, pB + 5, args.repeats_bed)) else 0
                    ir_str = str(ir)
                    ir_blocks = bool(ir)
                except TabixError as e:
                    print(f"WARN: repeat lookup failed for {name} "
                          f"({cA}:{pA}/{cB}:{pB}) — in_repeat left empty: {e}",
                          file=sys.stderr)
                    ir_str = ""
                    ir_blocks = False

            # Molecule count via UMI dedup (only when BAM provided AND bin
            # has enough raw reads to potentially pass — early-exit avoids
            # samtools I/O on bins that can't pass either threshold anyway).
            n_mol_str = ""  # empty = not computed
            threshold_input = n  # legacy default
            if args.starsolo_bam and n >= args.min_cluster:
                read_names = {r[2] for r in bins[best_bin]}
                regs = fusions[name]
                n_mol = count_molecules(
                    args.starsolo_bam, read_names,
                    [(regs["A"][0], regs["A"][1], regs["A"][2]),
                     (regs["B"][0], regs["B"][1], regs["B"][2])])
                n_mol_str = str(n_mol)
                threshold_input = n_mol

            passes = 1 if (threshold_input >= args.min_cluster
                           and not in_bl and not lc and not ir_blocks) else 0
            # exact breakpoint = most frequent (pA, pB) within bin
            pos_pairs = [(r[0], r[1]) for r in bins[best_bin]]
            top_exact = collections.Counter(pos_pairs).most_common(1)[0][0]
            top_str = f"{cA}:{top_exact[0]}<->{cB}:{top_exact[1]}"
            out.write(f"{name}\t{fusions[name]['indication']}\t{cA}\t{pA}\t{cB}\t{pB}\t"
                      f"{n}\t{n_mol_str}\t{in_bl}\t{lc}\t{ir_str}\t{passes}\t{top_str}\n")

    n_pass = sum(1 for line in open(args.out) if line.rstrip().split("\t")[-2] == "1")
    print(f"Wrote {len(fusions)} fusion rows to {args.out}; {n_pass} pass filter",
          file=sys.stderr)


if __name__ == "__main__":
    main()
