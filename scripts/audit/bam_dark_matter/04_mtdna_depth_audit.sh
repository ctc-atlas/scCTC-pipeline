#!/bin/bash
# 04_mtdna_depth_audit.sh — Phase A chrM coverage profiling per cell class.
#
# Per-direction cheap audit for mtDNA heteroplasmy direction (Track B).
# Tests whether per-cell chrM coverage at the 13 mt-mRNA 3' end regions is
# sufficient to call heteroplasmy (mgatk requires ~200x). Decision:
#   - 3' end P50 cell coverage < 50x → NO-GO, skip Phase B (mgatk install)
#   - 3' end P50 cell coverage ≥ 100x → conditional GO, install mgatk + run
#
# Also extracts Ref_T_Cell barcodes for the §1.2 risk #5 sanity check
# (clonal T-cell expansion can confound mtDNA lineage tracing).
#
# Usage:
#   bash scripts/audit/bam_dark_matter/04_mtdna_depth_audit.sh SID [BAM_PATH]
#
# Output: /path/to/scRNA-results/_bam_dark_matter_audit_20260526/04_mtdna_depth/{SID}/

set -euo pipefail

SID="${1:?usage: $0 SID [BAM_PATH]}"
BAM="${2:-/path/to/scRNA-samples/${SID}/bam/${SID}.bam}"

SAMTOOLS=${HOME}/miniconda3/envs/bam_tools/bin/samtools
RESULTS=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}
OUT=${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}/_bam_dark_matter_audit_20260526/04_mtdna_depth/${SID}
mkdir -p "$OUT"

VRC_CSV="${RESULTS}/${SID}/processed/${SID}_final_malignant_barcodes.csv"
META_CSV="${RESULTS}/${SID}/processed/${SID}_infercnv_metadata.csv"

[[ -e "$BAM" ]] || { echo "ERR: BAM not found: $BAM" >&2; exit 1; }
[[ -e "$VRC_CSV" ]] || { echo "ERR: VRC CSV not found: $VRC_CSV" >&2; exit 1; }
[[ -e "$META_CSV" ]] || { echo "ERR: metadata CSV not found: $META_CSV" >&2; exit 1; }

# Auto-detect chrM contig name (MT vs chrM)
MT_CONTIG=$("$SAMTOOLS" view -H "$BAM" | awk -F'\t' '/^@SQ/ {for(i=1;i<=NF;i++) if($i=="SN:MT" || $i=="SN:chrM") {sub("SN:","",$i); print $i; exit}}')
[[ -n "$MT_CONTIG" ]] || { echo "ERR: no MT/chrM contig found in $BAM" >&2; exit 1; }
echo "[$(date +%H:%M:%S)] Using contig: $MT_CONTIG"

# Extract barcodes per class
echo "[$(date +%H:%M:%S)] Extracting barcodes..."
awk -F, 'NR>1{
  bc=$1; gsub(/"/,"",bc);
  status=$4; gsub(/"/,"",status);
  if(status=="Verified_Tumor") print bc
}' "$VRC_CSV" > "$OUT/verified_tumor_bc.txt"

awk -F, 'NR>1{
  bc=$1; gsub(/"/,"",bc);
  cls=$2; gsub(/"/,"",cls);
  if(cls=="Ref_Monocyte") print bc
}' "$META_CSV" > "$OUT/ref_mono_bc.txt"

awk -F, 'NR>1{
  bc=$1; gsub(/"/,"",bc);
  cls=$2; gsub(/"/,"",cls);
  if(cls=="Ref_T_Cell") print bc
}' "$META_CSV" > "$OUT/ref_t_bc.txt"

n_tumor=$(wc -l < "$OUT/verified_tumor_bc.txt")
n_mono=$(wc -l < "$OUT/ref_mono_bc.txt")
n_t=$(wc -l < "$OUT/ref_t_bc.txt")
echo "[$(date +%H:%M:%S)] Verified_Tumor: $n_tumor; Ref_Mono: $n_mono; Ref_T_Cell: $n_t"

# Extract chrM region once (small file: ~5% of total reads in WBC, ~5-15% in CTC)
echo "[$(date +%H:%M:%S)] Extracting chrM region BAM..."
"$SAMTOOLS" view -b "$BAM" "$MT_CONTIG" > "$OUT/chrM.bam"
"$SAMTOOLS" index "$OUT/chrM.bam"
chrM_reads=$("$SAMTOOLS" view -c "$OUT/chrM.bam")
echo "[$(date +%H:%M:%S)] chrM total reads: $chrM_reads"

# Split chrM BAM by cell class using CB tag
split_bam() {
  local class="$1" bc_file="$2"
  if [[ ! -s "$bc_file" ]]; then
    echo "[$(date +%H:%M:%S)]  skip $class (no barcodes)"
    return
  fi
  echo "[$(date +%H:%M:%S)]  filtering $class..."
  "$SAMTOOLS" view -h "$OUT/chrM.bam" | awk -v F="$bc_file" '
    BEGIN { while ((getline line < F) > 0) bc[line]=1 }
    /^@/ { print; next }
    {
      for (i=12; i<=NF; i++) if ($i ~ /^CB:Z:/) { cb=substr($i,6); break }
      if (cb in bc) print
    }
  ' | "$SAMTOOLS" view -b -o "$OUT/chrM.${class}.bam"
  "$SAMTOOLS" index "$OUT/chrM.${class}.bam"
}

split_bam tumor "$OUT/verified_tumor_bc.txt"
split_bam mono "$OUT/ref_mono_bc.txt"
split_bam t "$OUT/ref_t_bc.txt"

# Per-position depth on chrM for each class
echo "[$(date +%H:%M:%S)] Computing per-position depth..."
for cls in tumor mono t; do
  if [[ -e "$OUT/chrM.${cls}.bam" ]]; then
    "$SAMTOOLS" depth -a -r "$MT_CONTIG" "$OUT/chrM.${cls}.bam" > "$OUT/depth.${cls}.tsv"
  fi
done

# Per-cell per-position depth (compute via mpileup, per-cell aggregate)
# For phase A, we just need PER-POSITION aggregate first; per-cell is heavy.
# So we estimate per-cell coverage as: total depth / n_cells (rough mean)
# A more accurate per-cell stat would require splitting BAM per-cell which is
# too expensive for the cheap audit. Phase B (mgatk) does this properly.

# Summary stats — Python pass over the small depth.{cls}.tsv files
~/miniconda3/envs/sc_env/bin/python - << PYEOF
import os, statistics, json
out = "$OUT"

# 13 mt-mRNA gene 3' end windows on hg38 mtDNA (16569 bp)
# Window: 3' end ± 200 bp
MT_GENES = {
    "MT-ND1":  (3307, 4262),
    "MT-ND2":  (4470, 5511),
    "MT-CO1":  (5904, 7445),
    "MT-CO2":  (7586, 8269),
    "MT-ATP8": (8366, 8572),
    "MT-ATP6": (8527, 9207),
    "MT-CO3":  (9207, 9990),
    "MT-ND3":  (10059, 10404),
    "MT-ND4L": (10470, 10766),
    "MT-ND4":  (10760, 12137),
    "MT-ND5":  (12337, 14148),
    "MT-ND6":  (14149, 14673),  # minus strand
    "MT-CYTB": (14747, 15887),
}

def stats_for_class(cls, n_cells):
    p = os.path.join(out, f"depth.{cls}.tsv")
    if not os.path.exists(p) or n_cells == 0:
        return None
    pos_depth = {}
    with open(p) as f:
        for line in f:
            chrom, pos, d = line.rstrip("\n").split("\t")
            pos_depth[int(pos)] = int(d)
    all_depths = list(pos_depth.values()) + [0] * (16569 - len(pos_depth))
    # 3'-end windows per gene (last 200 bp of gene)
    per_gene = {}
    for g, (s, e) in MT_GENES.items():
        window_start = max(1, e - 200)
        window_end = min(16569, e + 50)
        depths_3end = [pos_depth.get(p, 0) for p in range(window_start, window_end + 1)]
        depths_full = [pos_depth.get(p, 0) for p in range(s, e + 1)]
        per_gene[g] = {
            "window_3end": (window_start, window_end),
            "mean_depth_3end": round(statistics.mean(depths_3end), 1),
            "median_depth_3end": int(statistics.median(depths_3end)) if depths_3end else 0,
            "mean_depth_full": round(statistics.mean(depths_full), 1),
            "mean_per_cell_3end": round(statistics.mean(depths_3end) / max(n_cells, 1), 2),
            "mean_per_cell_full": round(statistics.mean(depths_full) / max(n_cells, 1), 2),
        }
    overall = {
        "class": cls,
        "n_cells": n_cells,
        "chrM_covered_positions": len(pos_depth),
        "chrM_total_pos": 16569,
        "chrM_coverage_frac": round(len(pos_depth) / 16569, 3),
        "agg_mean_depth": round(statistics.mean(all_depths), 1),
        "agg_median_depth": int(statistics.median(all_depths)),
        "agg_p95_depth": int(sorted(all_depths)[int(len(all_depths) * 0.95)]),
        "mean_per_cell_overall": round(statistics.mean(all_depths) / max(n_cells, 1), 2),
        "per_gene_3end": per_gene,
    }
    return overall

n_tumor = int(open(os.path.join(out, "verified_tumor_bc.txt")).read().count("\n"))
n_mono = int(open(os.path.join(out, "ref_mono_bc.txt")).read().count("\n"))
n_t = int(open(os.path.join(out, "ref_t_bc.txt")).read().count("\n"))

result = {
    "sid": "$SID",
    "contig": "$MT_CONTIG",
    "classes": {}
}
for cls, n in [("tumor", n_tumor), ("mono", n_mono), ("t", n_t)]:
    s = stats_for_class(cls, n)
    if s:
        result["classes"][cls] = s

with open(os.path.join(out, "summary.json"), "w") as f:
    json.dump(result, f, indent=2)

# Human-readable verdict
print("\n=== mtDNA Phase A depth audit — verdict ===")
print(f"SID: $SID")
print(f"Contig: $MT_CONTIG")
print()
for cls in ("tumor", "mono", "t"):
    if cls not in result["classes"]:
        continue
    r = result["classes"][cls]
    print(f"[{cls}]  n_cells={r['n_cells']:5d}  chrM_cov_frac={r['chrM_coverage_frac']}  "
          f"agg_mean={r['agg_mean_depth']:7.1f}  per-cell_mean={r['mean_per_cell_overall']:5.2f}")
    # 13-gene 3' end medians
    g3_means = [(g, r['per_gene_3end'][g]['mean_per_cell_3end']) for g in r['per_gene_3end']]
    print(f"  3'-end per-cell mean depth (top 5): " +
          ", ".join(f"{g}={v:.2f}" for g, v in sorted(g3_means, key=lambda x: -x[1])[:5]))
    print(f"  3'-end per-cell mean depth (bot 3): " +
          ", ".join(f"{g}={v:.2f}" for g, v in sorted(g3_means, key=lambda x: x[1])[:3]))

# Phase A decision per §1.2 cheap audit
tumor_3end_means = [v for _, v in g3_means] if "tumor" in result["classes"] else []
if tumor_3end_means:
    tumor = result["classes"]["tumor"]
    means_3end = [tumor['per_gene_3end'][g]['mean_per_cell_3end'] for g in tumor['per_gene_3end']]
    med_3end = sorted(means_3end)[len(means_3end) // 2]
    print()
    print(f"=== DECISION (per §1.2 doc) ===")
    print(f"Verified_Tumor median per-cell mean depth at 13 mt-mRNA 3' ends: {med_3end:.2f}x")
    if med_3end < 50:
        print(f"VERDICT: NO-GO mtDNA — coverage <50x at 3' ends, mgatk requires ≥200x")
    elif med_3end < 100:
        print(f"VERDICT: MARGINAL — between 50x and 100x; consider deeper sequencing or pool patient samples")
    else:
        print(f"VERDICT: PHASE B GO — install mgatk and run heteroplasmy calling")
PYEOF

echo ""
echo "[$(date +%H:%M:%S)] Done. Output: $OUT/"
ls -la "$OUT/"
