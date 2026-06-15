#!/usr/bin/env python3
"""Validate clinical panel YAML by deriving REF base from genome.fa for every position.

Usage:
    python3 scripts/validate_clinical_panel.py configs/clinical_panels/pan_cancer_panel.yaml

For each mutation entry, queries `samtools faidx genome.fa chrom:pos-pos` to derive
the REF base, then:
  - If YAML has no `ref` field: fills it in (writes to .resolved.yaml)
  - If YAML has `ref` matching FASTA: OK
  - If YAML has `ref` conflicting with FASTA: ERROR EXIT

This prevents MET-style hand-coord bugs: panel positions are always validated
against the actual reference.
"""
import yaml, subprocess, sys, os, json

GENOME_FA = "/path/to/raw-matrices/GRCh38-2020-A/genome.fa"
SAMTOOLS = "${HOME}/miniconda3/envs/bam_tools/bin/samtools"

def get_ref(chrom, pos):
    """Returns single-base REF allele at chrom:pos via samtools faidx."""
    cmd = [SAMTOOLS, "faidx", GENOME_FA, f"{chrom}:{pos}-{pos}"]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    lines = proc.stdout.strip().split('\n')
    if len(lines) < 2:
        raise RuntimeError(f"samtools faidx returned empty for {chrom}:{pos}")
    return lines[1].strip().upper()

def main(panel_path):
    with open(panel_path) as f:
        panel = yaml.safe_load(f)
    mutations = panel.get("mutations", [])
    fusions = panel.get("fusions", [])
    print(f"Loaded panel: {len(mutations)} mutations, {len(fusions)} fusions")
    print(f"Reference: {GENOME_FA}")
    print()
    errors = []
    resolved = []
    print(f"{'Gene':<8} {'Name':<10} {'Coord':<25} {'YAML_ref':<8} {'FASTA_ref':<10} {'Alt':<5} {'Status'}")
    print("-" * 90)
    for m in mutations:
        gene = m.get('gene', '?')
        name = m.get('name', '?')
        chrom = m['chrom']
        pos = m['pos']
        alt = m['alt']
        yaml_ref = m.get('ref', '')
        try:
            fasta_ref = get_ref(chrom, pos)
        except Exception as e:
            errors.append(f"{gene} {name} {chrom}:{pos}: FASTA lookup failed: {e}")
            print(f"{gene:<8} {name:<10} {chrom}:{pos:<14} {yaml_ref:<8} ERROR      {alt:<5} ✗ FASTA_LOOKUP_FAIL")
            continue
        status = "OK"
        symbol = "✓"
        if yaml_ref and yaml_ref.upper() != fasta_ref:
            errors.append(f"{gene} {name} {chrom}:{pos}: YAML ref={yaml_ref} but FASTA ref={fasta_ref}")
            status = "CONFLICT"
            symbol = "✗"
        if alt and alt not in 'ACGTN-X' and len(alt) != 1:
            errors.append(f"{gene} {name}: alt={alt} is not a valid single base")
            status = "BAD_ALT"
            symbol = "✗"
        if alt == fasta_ref:
            errors.append(f"{gene} {name}: alt={alt} equals FASTA ref — this isn't a mutation!")
            status = "ALT_EQUALS_REF"
            symbol = "✗"
        print(f"{gene:<8} {name:<10} {chrom}:{pos:<14} {yaml_ref:<8} {fasta_ref:<10} {alt:<5} {symbol} {status}")
        # Build resolved entry
        m2 = dict(m)
        m2['ref'] = fasta_ref
        resolved.append(m2)
    print()
    if errors:
        print(f"ERRORS ({len(errors)}):")
        for e in errors:
            print(f"  - {e}")
        print("\nValidation FAILED. Fix the YAML and retry.")
        sys.exit(1)
    print(f"All {len(mutations)} mutation positions validated against FASTA.")
    # Optionally write resolved YAML
    out = panel_path.replace(".yaml", ".resolved.yaml")
    panel["mutations"] = resolved
    with open(out, "w") as f:
        yaml.safe_dump(panel, f, sort_keys=False, default_flow_style=None)
    print(f"Resolved panel (REF filled) written to: {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
