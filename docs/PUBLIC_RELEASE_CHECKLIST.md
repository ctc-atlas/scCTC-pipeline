# Public Release Checklist

This repository is a sanitized, fresh-history export of an internal clinical
scRNA-seq pipeline. Before making it public (or before each significant
re-publish), work through this list. The automated gates catch the mechanical
issues; the **human gates** are mandatory and cannot be automated away.

## 1. Automated gates (must pass)

```bash
# PHI / secrets / machine paths
bash scripts/ci/phi_secret_scan.sh

# syntax
python -m py_compile $(git ls-files '*.py')
for f in $(git ls-files '*.sh'); do bash -n "$f"; done
for f in $(git ls-files '*.R'); do Rscript -e "invisible(parse('$f'))"; done
```

- [ ] `phi_secret_scan.sh` → `RESULT: PASS`, and every `⚠` warning reviewed.
- [ ] All syntax checks pass.
- [ ] `git remote -v` is empty until you intend to publish (no accidental push).

## 2. Human gates (mandatory — not automatable)

- [ ] **Data governance / IRB / ethics sign-off.** Confirm with whoever owns
      the data-use agreement that publishing this code — and treating sample
      accession codes as de-identified — is permitted. This is a compliance
      decision, not an engineering one.
- [ ] **Manual PHI review.** The scanner uses fixed patterns; a human should
      skim `docs/` (especially `docs/archive/`) and any data-adjacent files for
      identifiers the regex would miss (unusual name forms, free-text clinical
      notes, screenshots, embedded tables).
- [ ] **No real data files.** Confirm no `.rds`, real `.csv`/`.tsv` matrices,
      sample manifests, roster/inventory tables, or result artifacts are
      tracked. Example configs use synthetic samples only.
- [ ] **Third-party licenses.** `NOTICE` accounts for bundled assets (fonts,
      gene-position files); restricted datasets (e.g. MSigDB) are referenced,
      not redistributed (`data/references/README.md`).
- [ ] **History is clean.** This export starts from a single
      "Initial public release" commit — verify with `git log --oneline` that no
      pre-sanitization history was carried over.
- [ ] **Author/committer identity** on commits is what you want publicly
      visible (`git log --format='%an <%ae>'`).

## 3. Publish

```bash
git branch -M main
git remote add origin <your-public-repo-url>
git push -u origin main
```

## 4. Post-publish hardening (on the hosting platform)

- [ ] Enable **secret scanning** and **push protection**.
- [ ] Enable **private vulnerability reporting** (referenced by `SECURITY.md`).
- [ ] Require the **CI** workflow to pass on PRs; protect `main`
      (no force-push, require review).
- [ ] Fill in `<maintainer-email>` in `SECURITY.md` (or rely on GitHub private
      advisories).
- [ ] Add repository topics / description; confirm `LICENSE` is detected as
      Apache-2.0.
