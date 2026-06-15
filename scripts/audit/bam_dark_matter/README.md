# BAM Dark Matter Audit (2026-05-26)

Cheap audit scripts for the 5-direction revisit proposal in
`docs/improvement/todo/bam_dark_matter_5_treasures_revisit_20260526.md`.

**Status**: P1 phase — XCI prereq sex inference + XCI pilot + ecDNA back-splice
scan + mtDNA Phase A depth audit.

**Run order** (each script self-contained, `--help` for flags):

```
01_sex_inference.py          # XCI prereq — runs across 93 samples
03_ecdna_backsplice_pilot.py # ecDNA back-splice — runs across 93 samples
04_mtdna_depth_audit.sh      # mtDNA Phase A — runs on one ConfCNV-rich sample
02_xci_skewing_pilot.R       # XCI pilot — runs on female ConfCNV-rich sample (depends on 01 output)
```

**Output root**: `/path/to/scRNA-results/_bam_dark_matter_audit_20260526/`

**Decision criteria**: see §4.1 of the proposal doc.
