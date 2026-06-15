#!/usr/bin/env python3
"""bam_scan_panel.py — scan a BAM at panel positions, write per-position counts.

Inputs:
  --bam        BAM file (indexed, sorted)
  --panel      Resolved panel YAML (REF must be present, validated by validate_clinical_panel.py)
  --out        Output TSV (per-position counts)
  --cb-list    Optional file with cell barcodes (one per line); restrict counts to these CBs

Output TSV columns (one row per panel mutation entry):
  gene name chrom pos ref alt
  n_total_at_pos  n_base  n_intron_skip  n_indel
  n_ref n_alt n_other
  n_alt_q30   # ALT reads with Phred>=30 at the position
  visibility  # n_base / n_total_at_pos
  uniq_cb_total uniq_cb_alt  # # unique cell barcodes (only if reads have CB tag)
"""
import argparse, subprocess, re, collections, sys
import yaml

SAMTOOLS = "${HOME}/miniconda3/envs/bam_tools/bin/samtools"

def parse_pos(bam, chrom, pos, allowed_cbs=None):
    """Parse all reads at chrom:pos, walk CIGAR to extract base at pos.

    Returns dict with counts.
    """
    cmd = [SAMTOOLS, 'view', bam, f'{chrom}:{pos}-{pos}']
    proc = subprocess.run(cmd, capture_output=True, text=True)
    bases = collections.Counter()
    n_base = 0
    n_intron = 0
    n_indel = 0
    n_total = 0
    by_cb = collections.defaultdict(collections.Counter)  # cb -> base counter
    phred_by_base = collections.defaultdict(list)  # base -> [Phreds]
    for line in proc.stdout.split('\n'):
        if not line:
            continue
        cols = line.split('\t')
        if len(cols) < 11:
            continue
        flag = int(cols[1])
        # Skip unmapped/secondary/supplementary
        if flag & 0x4 or flag & 0x100 or flag & 0x800:
            continue
        n_total += 1
        ref_pos = int(cols[3])
        cigar = cols[5]
        seq = cols[9]
        qual = cols[10]
        cb = None
        for t in cols[11:]:
            if t.startswith('CB:Z:'):
                cb = t[5:]
                break
        if allowed_cbs is not None and (cb is None or cb not in allowed_cbs):
            continue
        ops = re.findall(r'(\d+)([MIDNSHP=X])', cigar)
        sp, cr = 0, ref_pos
        base = None
        phred = None
        hit_intron = False
        hit_indel = False
        for length, op in ops:
            length = int(length)
            if op in 'M=X':
                if cr <= pos < cr + length:
                    seq_idx = sp + (pos - cr)
                    base = seq[seq_idx].upper()
                    phred = ord(qual[seq_idx]) - 33
                    break
                cr += length
                sp += length
            elif op == 'D':
                if cr <= pos < cr + length:
                    hit_indel = True
                    break
                cr += length
            elif op == 'N':
                if cr <= pos < cr + length:
                    hit_intron = True
                    break
                cr += length
            elif op in 'IS':
                sp += length
            # H, P: no change
        if hit_intron:
            n_intron += 1
        elif hit_indel:
            n_indel += 1
            bases['DEL'] += 1
        elif base is not None:
            n_base += 1
            bases[base] += 1
            phred_by_base[base].append(phred)
            if cb:
                by_cb[cb][base] += 1
    return {
        'n_total_at_pos': n_total,
        'n_base': n_base,
        'n_intron_skip': n_intron,
        'n_indel': n_indel,
        'bases': dict(bases),
        'by_cb': {cb: dict(c) for cb, c in by_cb.items()},
        'phred_by_base': {b: list(ps) for b, ps in phred_by_base.items()},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--panel", required=True, help="Resolved panel YAML (with REF filled)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cb-list", default=None)
    args = ap.parse_args()

    with open(args.panel) as f:
        panel = yaml.safe_load(f)
    mutations = panel.get("mutations", [])

    allowed_cbs = None
    if args.cb_list:
        with open(args.cb_list) as f:
            allowed_cbs = set(line.strip() for line in f if line.strip())

    cols = ["gene","name","chrom","pos","ref","alt","exon","indication","notes",
            "n_total_at_pos","n_base","n_intron_skip","n_indel",
            "n_ref","n_alt","n_other",
            "n_alt_q30","visibility",
            "uniq_cb_total","uniq_cb_alt"]
    with open(args.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for m in mutations:
            gene = m.get("gene", "")
            name = m.get("name", "")
            chrom = m["chrom"]
            pos = m["pos"]
            ref = m.get("ref", "")
            alt = m.get("alt", "")
            exon = str(m.get("exon", ""))
            indication = m.get("indication", "")
            notes = m.get("notes", "")
            if not ref:
                print(f"ERROR: REF missing for {gene} {name} — use validate_clinical_panel.py first", file=sys.stderr)
                sys.exit(2)
            r = parse_pos(args.bam, chrom, pos, allowed_cbs)
            n_ref = r["bases"].get(ref, 0)
            n_alt = r["bases"].get(alt, 0)
            n_indel = r["bases"].get("DEL", 0)
            n_other = r["n_base"] - n_ref - n_alt - n_indel
            alt_phreds = r["phred_by_base"].get(alt, [])
            n_alt_q30 = sum(1 for p in alt_phreds if p >= 30)
            vis = r["n_base"] / r["n_total_at_pos"] if r["n_total_at_pos"] > 0 else 0
            uniq_cb_total = len(r["by_cb"])
            uniq_cb_alt = sum(1 for cb, c in r["by_cb"].items() if c.get(alt, 0) > 0)
            row = [gene, name, chrom, str(pos), ref, alt, exon, indication, notes,
                   str(r["n_total_at_pos"]), str(r["n_base"]),
                   str(r["n_intron_skip"]), str(n_indel),
                   str(n_ref), str(n_alt), str(n_other),
                   str(n_alt_q30), f"{vis:.4f}",
                   str(uniq_cb_total), str(uniq_cb_alt)]
            out.write("\t".join(row) + "\n")
    print(f"Wrote {len(mutations)} positions to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
