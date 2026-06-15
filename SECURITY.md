# Security Policy

This is research software. It is **not** a medical device and is not validated
for clinical or diagnostic use.

## Reporting a vulnerability

Please report security issues **privately** — do not open a public issue.

- Preferred: use GitHub's **private vulnerability reporting**
  (repository → *Security* → *Report a vulnerability*).
- Or email the maintainers at `<maintainer-email>`.

Include what you found, how to reproduce it, and the affected
files/commit. We aim to acknowledge reports within a few business days.

## Reporting accidental data exposure (PHI)

This project processes clinical samples, so a leak of patient-identifying
information is treated as a security incident. If you discover, anywhere in the
repository **or its git history**:

- patient names or other personal identifiers,
- real sample manifests / clinical-metadata tables linking sample IDs to
  people,
- credentials, internal IP addresses, or machine-specific data paths,

**report it privately via the channels above and do not redistribute it.**
Such content typically requires git history rewriting (not just a follow-up
commit) and possibly a coordinated takedown, which maintainers will handle.

The CI gate `scripts/ci/phi_secret_scan.sh` is meant to catch these before they
land; please run it locally before pushing.

## Supported versions

This is provided on a best-effort basis from the `main` branch. There is no
long-term-support guarantee for older tags.
