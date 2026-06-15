# Contributing

Thanks for your interest in improving this pipeline. It is research software
for single-cell RNA-seq rare-cell / malignancy analysis.

## 🔴 No patient data, ever

This project processes clinical samples, so the single most important rule is:

**Never commit patient-identifying information or machine-specific data.**

Do not add, in code, configs, docs, comments, commit messages, or test
fixtures:

- patient names or any personal identifiers;
- real sample manifests, clinical-metadata tables, or roster/inventory files
  that link sample IDs to people;
- machine-specific absolute paths (`/home/<user>/…`, `/data2/<user>/…`),
  internal IP addresses, or other-host mounts — use environment variables /
  config instead (see `.env.example`);
- credentials, API keys, or tokens of any kind.

De-identified sample accession codes (e.g. `RM######-#`, `CTC-########`) are
acceptable. Example configs must use synthetic placeholder samples.

Run the gate before every push:

```bash
bash scripts/ci/phi_secret_scan.sh
```

CI runs the same check and will fail the build on any hard violation. If you
ever do commit something sensitive, tell a maintainer immediately — it may need
history rewriting, not just a follow-up commit.

## Development setup

```bash
# scVI OOD detector env
conda env create -f envs/scvi-spikein.yml
# The main R / Python analysis env is described in docs/.
cp .env.example .env   # then edit paths
```

Paths come from environment variables (with fallbacks) — see the README
"Configuration" section. Don't hardcode absolute paths in new code; read the
relevant env var, e.g. in R `Sys.getenv("SCRNA_ANA_OUT_DIR", default)` and in
Python `os.environ.get("SCRNA_ANA_OUT_DIR", default)`.

## Code conventions

- **R** lives under `R/`; **Python** under `python/` and `scripts/`; shell
  entry points are `run_*.sh`. Match the style of the file you are editing.
- Keep detector / classification changes behind the existing contracts in
  `R/detectors/` and `R/report/classify/`; shadow detectors run at weight 0
  and must not silently change a call.
- Thresholds live in `R/report/shared_thresholds.R` — change them there, not
  inline.

## Checks (what CI runs)

CI does **syntax + lint + the PHI/secret gate**, not full pipeline integration
(the heavy bioinformatics stack is not installed in CI). Locally you can run:

```bash
bash scripts/ci/phi_secret_scan.sh                       # PHI / secret / path gate
python -m py_compile $(git ls-files '*.py')              # Python syntax
for f in $(git ls-files '*.sh'); do bash -n "$f"; done   # shell syntax
for f in $(git ls-files '*.R'); do Rscript -e "invisible(parse('$f'))"; done  # R syntax
```

## Pull requests

- Branch from `main`, keep PRs focused.
- Use conventional-commit-style subjects: `feat(...)`, `fix(...)`,
  `docs(...)`, `chore(...)`.
- Sign off your commits (Developer Certificate of Origin):
  `git commit -s`. By signing off you certify the
  [DCO](https://developercertificate.org/).
- Describe what changed, why, and how you verified it.

## License

By contributing, you agree that your contributions are licensed under the
project's **Apache License, Version 2.0** (see `LICENSE` and `NOTICE`).
