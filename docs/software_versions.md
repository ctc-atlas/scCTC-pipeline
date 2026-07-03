# Software Version Inventory

This document records the software stack used by the current `scRNA-ana`
workflow. It is intended for reproducibility review and for collaborators who
need to recreate the analysis environment before running the public pipeline.

Snapshot provenance:

- Repository snapshot checked: `scRNA-ana-public` commit `0b91047`
- Inventory date: 2026-07-02
- Reference host: Ubuntu Linux x86_64, kernel `6.8.0-106-generic`
- Conda frontend: `conda 26.1.1`

The workflow uses two conda environments:

- `sc_env`: main preprocessing, CNV, reporting, and command-line tool
  environment.
- `scvi-spikein`: isolated scVI/scANVI environment used only by the optional
  scVI OOD shadow detector and spike-in validation scripts.

## Pipeline Components

| Pipeline area | Software | Version in reference environment | Notes |
| --- | --- | --- | --- |
| Workflow shell | Bash | system Bash | Used by `run_pipeline.sh`, `run_batch.sh`, `run_samples.sh`, and preprocessing wrappers. |
| Environment manager | conda | 26.1.1 | Use a locked or exported environment for exact reruns. |
| Main Python | Python | 3.10.20 | `$HOME/miniconda3/envs/sc_env/bin/python`. |
| Main R | R / Rscript | 4.5.3 | `$HOME/miniconda3/envs/sc_env/bin/Rscript`. |
| FASTQ to matrix/BAM | STAR / STARsolo | 2.7.11b | Used by `run_preprocess.sh`; STARsolo output feeds raw matrix, BAM, and Velocyto-style layers. |
| BAM operations | samtools | 1.23.1 in `bam_tools`; 0.1.19 in `sc_env` | Use `bam_tools` samtools for modern BAM operations. `sc_env` contains old samtools because TRUST4 pins it. |
| Ambient RNA removal | CellBender | 0.3.0 | Used by Python Phase 0 when `skip_cellbender: false`. |
| Single-cell pileup | cellsnp-lite | 1.2.3 | Built against htslib 1.23.1. |
| VCF compression/indexing | bgzip / tabix | htslib 1.23.1 | Used by SNP VCF preparation and tabix-indexed repeat queries. |
| Allele phasing | Eagle2 | 2.4.1 expected | Path is configured by `phasing.eagle_bin` when allele-aware CNV is enabled. |
| TCR/BCR assembly audit | TRUST4 | 1.1.9 | Auxiliary/audit capability; not part of the default rare-cell classification path. |
| Expression CNV | inferCNV | 1.26.0 | Bioconductor package used by `R/05_run_infercnv.R`. |
| Expression CNV support | SCEVAN | 1.0.3 | Optional expression-CNV support called from scoring code when available. |
| Allele-aware CNV | Numbat | not installed in reference `sc_env` | Required only when Numbat allele-aware CNV is enabled. Install and record the exact Numbat version before enabling this branch. |
| scVI OOD detector | scvi-tools | 1.4.2 in `scvi-spikein` | Optional shadow detector; see `docs/scvi_model_artifacts.md`. |

## Main Python Packages (`sc_env`)

| Package | Version |
| --- | --- |
| scanpy | 1.11.5 |
| anndata | 0.11.4 |
| numpy | 2.2.6 |
| pandas | 2.3.3 |
| scipy | 1.15.2 |
| scikit-learn | 1.7.2 |
| scrublet | 0.2.3 |
| torch | 2.11.0+cu130 |
| cellbender | 0.3.0 |
| infercnvpy | 0.6.1 |

## Main R / Bioconductor Packages (`sc_env`)

| Package | Version |
| --- | --- |
| Seurat | 5.4.0 |
| SeuratObject | 5.4.0 |
| infercnv | 1.26.0 |
| AUCell | 1.32.0 |
| SingleCellExperiment | 1.32.0 |
| DropletUtils | 1.30.0 |
| scran | 1.38.0 |
| scater | 1.38.0 |
| scuttle | 1.20.0 |
| ComplexHeatmap | 2.26.1 |
| SCEVAN | 1.0.3 |
| data.table | 1.18.2.1 |
| yaml | 2.3.12 |
| ggplot2 | 4.0.2 |
| patchwork | 1.3.2 |
| Matrix | 1.7-5 |

## scVI / Spike-In Environment (`scvi-spikein`)

| Package | Version |
| --- | --- |
| Python | 3.11.15 |
| scvi-tools | 1.4.2 |
| scanpy | 1.11.5 |
| anndata | 0.12.16 |
| numpy | 2.4.6 |
| pandas | 2.3.3 |
| scipy | 1.17.1 |
| scikit-learn | 1.8.0 |
| scikit-misc | 0.5.2 |
| celltypist | 1.7.1 |
| torch | 2.12.0 |
| lightning | 2.6.5 |
| pytorch-lightning | 2.6.5 |
| PyYAML | 6.0.3 |

## Version Capture Commands

For exact reruns, capture the full resolved package set on the target machine:

```bash
conda list -p "$HOME/miniconda3/envs/sc_env" > software_versions.sc_env.conda-list.txt
conda list -p "$HOME/miniconda3/envs/scvi-spikein" > software_versions.scvi-spikein.conda-list.txt
```

Before publishing or comparing results across machines, also record:

```bash
git rev-parse HEAD
"$HOME/miniconda3/envs/sc_env/bin/STAR" --version
"$HOME/miniconda3/envs/bam_tools/bin/samtools" --version
"$HOME/miniconda3/envs/sc_env/bin/cellsnp-lite" 2>&1 | head
"$HOME/miniconda3/envs/sc_env/bin/Rscript" --version
"$HOME/miniconda3/envs/sc_env/bin/python" --version
```

## Reproducibility Notes

- Results can shift across STARsolo, CellBender, Scanpy, Seurat, inferCNV,
  SCEVAN, Numbat, and scVI version changes. Record the exact package set for
  every promoted analysis run.
- SCEVAN and some CNV routines may not be byte-for-byte deterministic under
  parallel execution; the pipeline caches expensive outputs and records
  fallback states when a detector is unavailable.
- Numbat requires external SNP/phase resources and an installed Numbat R
  package. The reference `sc_env` snapshot used for this inventory did not have
  Numbat installed, so allele-aware Numbat results must cite the separate
  environment used to generate them.
