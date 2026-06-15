# Scripts Directory

This directory is for reusable repository operations. Heavy outputs, logs, and
one-off local launchers should stay outside git or under ignored ops scratch
folders.

## Current Core Entry Points

Keep these as stable, documented interfaces:

- `run_benchmark.sh` + `benchmark_summarize.py` — classification regression panel.
- `run_pan_leuko_benchmark.sh` + `pan_leuko_benchmark_summarize.py` — pan-leuko regression panel.
- `manifest_to_config.py`, `sync_manifest.py`, `ingest.sh` — sample manifest/config flow.
- `init_pipeline.R`, `logger_utils.R` — shared R pipeline helpers.
- `fix_snp_vcf.sh` — Numbat/cellsnp SNP VCF preparation.
- `cohort_summary.py`, `cohort_summary.sh` — cohort-level reporting helper.

## Ops Layer

Long-running operator tasks live in `ops/`. Prefer the generic job-spec flow for
new run_samples-based jobs:

```bash
cp scripts/ops/templates/run_samples_job.env scripts/ops/jobs/<name>.env
bash scripts/ops/run_job.sh scripts/ops/jobs/<name>.env
bash scripts/ops/check_job.sh scripts/ops/jobs/<name>.env
```

Frequent OSS downloads use their own public spec plus private keys launcher:

```bash
cp scripts/ops/templates/oss_download_job.env scripts/ops/jobs/download_<batch>.env
# private root launcher exports keys, then calls scripts/ops/oss_download.sh
bash run_download_<batch>_with_keys.sh
bash scripts/ops/check_oss_download.sh scripts/ops/jobs/download_<batch>.env
```

Normal pipeline batches should use `ops/jobs/pipeline_*.env` with the generic
job runner. Dedicated `ops/run_*.sh` + `ops/check_*.sh` pairs are reserved for
workflows with custom pre/post processing, non-OSS external tools, complex
orchestration, or audit recipes that need to remain reproducible. Historical
preprocess wrappers live under `ops/archive/preprocess_legacy/`.

## Cleanup Candidates

These files are retained for now but should be reviewed before further use:

- `gen_full_config.py` — superseded by `manifest_to_config.py`.
- `build_manifest.py` — older manifest builder; keep only if a current ingest
  path still depends on it.
- `scan_matrices.py` — hard-coded matrix scan helper; move to diagnostics or
  archive if no longer used.
- `format_hallmark.py` — one-off reference formatting helper.
- `post_starsolo_v3.sh` — legacy post-STARsolo launcher; current batches should
  prefer manifest-driven `run_samples.sh` flow.
- `run_benchmark_pileup.sh` and `run_delayed_qc_pileup.py` — specialized pileup
  helpers; fold into the standard pileup/run_samples contract if still needed.

Do not delete cleanup candidates until their current doc/skill references have
been removed or redirected.
