# scRNA CTC / Malignancy Analysis Pipeline

A single-cell RNA-seq analysis pipeline for detecting and characterizing rare
malignant cells — circulating tumor cells (CTCs) and tumor-like populations —
from blood, effusion, and tissue samples, with an automated clinical-style PDF
report.

> **Research use only.** This is a research pipeline, not a diagnostic device,
> and is not validated for clinical decision-making. **No patient data is
> included in this repository** — all sample manifests and clinical metadata
> have been removed; the configs here are synthetic examples.

## What it does

Given STARsolo count matrices (and optionally BAMs), the pipeline runs:

1. **Preprocessing** — STARsolo → CellBender ambient removal → QC (`python/`,
   `run_preprocess.sh`).
2. **Lineage & reference building** — cell-type assignment and per-sample
   healthy reference construction.
3. **CNV inference** — three orthogonal callers: **InferCNV** (expression),
   **Numbat** (allele/BAF + expression), **SCEVAN** (independent expression),
   reconciled into a per-cell CNV evidence class.
4. **Rare-cell / malignancy classification** — a multi-axis classifier
   (`R/08_clinical_report.R`, `R/report/classify/`) that calls CTC subtypes,
   tumor-like-unresolved populations, and leukocyte artifacts, with an
   anti-evidence layer.
5. **Shadow / anti-evidence detectors** (`R/detectors/`) — pan-leukocyte
   whole-transcriptome classifier, **scVI out-of-distribution** scoring
   (`python/03c_scvi_ood.py`), splice/ambient, and fusion checks. Shadow
   detectors run at weight 0 (advisory, surfaced in the report, never alter
   the call).
6. **Clinical genomics** (`R/13_clinical_genomics/`) — orthogonal raw-BAM
   mutation/fusion calling as an independent cross-check.
7. **Reporting** — a multi-page PDF per sample (`R/report/pdf/`).

## Layout

```
R/                 R pipeline: detectors, classification, reporting
python/            preprocessing + scVI OOD sidecar
scripts/           analysis / ops helpers
configs/           example_run_config.yaml (synthetic schema example)
references/        GENCODE gene positions (for InferCNV ordering)
data/references/   how to obtain third-party gene sets (not redistributed)
envs/              conda environment specs
assets/fonts/      Noto Sans SC (report rendering)
docs/              method, strategy, and lessons documentation
```

## Quickstart

```bash
# 1. Create the analysis environment(s) (see envs/ and docs/)
conda env create -f envs/scvi-spikein.yml      # scVI OOD detector env
# (the main R/python analysis env is described in docs/)

# 2. Copy the example config and point it at your data
cp configs/example_run_config.yaml configs/my_run.yaml
#    edit out_dir + sample entries

# 3. Run
bash run_pipeline.sh --config configs/my_run.yaml
```

See `docs/` for the method contracts (rare-cell strategy, pan-leuko strategy),
`docs/lessons_learned.md` for accumulated methodology, and
`R/report/shared_thresholds.R` for the authoritative threshold defaults.

## Configuration (paths via environment variables)

Paths are not hardcoded to a machine — they come from the YAML config and a
small set of environment variables (with sensible fallbacks). Copy
[`.env.example`](.env.example) to `.env` and edit:

```bash
cp .env.example .env && set -a && . ./.env && set +a
```

| Variable | Purpose |
|---|---|
| `SCRNA_ANA_OUT_DIR` | output / results root (per-sample results land here) |
| `SCRNA_SAMPLES_ROOT` | input sample root (matrices / BAMs) |
| `STARSOLO_OUT_DIR` | STARsolo alignment output root |
| `SAMPLE_DATA_MAP` | optional sample-manifest TSV |
| `SCRNA_CONFIG_PATH` | pipeline config file |

The config loader resolves the output root as
`config output.root_dir` > `$SCRNA_ANA_OUT_DIR` > `config out_dir` >
`<repo>/../<repo>-results`. A few standalone audit/analysis scripts under
`scripts/` still carry literal `/path/to/...` placeholders for less-common
paths — override them via the matching env var or edit in place.

## Third-party tools

The pipeline orchestrates external tools (each under its own license):
STARsolo, CellBender, Seurat, InferCNV, Numbat, SCEVAN, scvi-tools, plus
standard R/Bioconductor and Python scientific stacks. They are invoked as
external programs — none of their source is vendored here. See `NOTICE`.

## License

Licensed under the **Apache License, Version 2.0** — see [`LICENSE`](LICENSE)
and [`NOTICE`](NOTICE).
