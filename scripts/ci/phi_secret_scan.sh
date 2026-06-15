#!/usr/bin/env bash
# =============================================================================
# scripts/ci/phi_secret_scan.sh — pre-commit / CI gate against PHI, secrets, and
# machine-specific absolute paths. Run locally before pushing; CI runs it too.
#
#   bash scripts/ci/phi_secret_scan.sh        # scan tracked text files
#
# Exit non-zero if a HARD violation is found. Sample accession codes
# (e.g. RM######-#, CTC-########) are PERMITTED as de-identified identifiers
# and are intentionally NOT flagged.
# =============================================================================
set -uo pipefail
cd "$(git rev-parse --show-toplevel 2>/dev/null || echo .)"

INCLUDE=(--include='*.R' --include='*.py' --include='*.sh' --include='*.yaml'
         --include='*.yml' --include='*.md' --include='*.txt' --include='*.csv'
         --include='*.tsv' --include='*.json' --include='*.Rmd')
# Never scan our own scanner (it contains the patterns) or VCS internals.
EXCLUDE=(--exclude-dir='.git' --exclude='phi_secret_scan.sh')

rg_or_grep() { grep -rInE "$1" . "${INCLUDE[@]}" "${EXCLUDE[@]}" 2>/dev/null; }

hard=0
report() { # label regex
  local hits; hits=$(rg_or_grep "$2")
  local n; n=$(printf '%s' "$hits" | grep -c . )
  if [ "$n" -gt 0 ]; then
    echo "✗ $1: $n hit(s)"
    printf '%s\n' "$hits" | sed 's/^/    /' | head -30
    hard=1
  else
    echo "✓ $1: clean"
  fi
}
warn() { # label regex
  local hits; hits=$(rg_or_grep "$2")
  local n; n=$(printf '%s' "$hits" | grep -c . )
  [ "$n" -gt 0 ] && { echo "⚠ $1: $n hit(s) — review"; printf '%s\n' "$hits" | sed 's/^/    /' | head -15; } \
                 || echo "✓ $1: clean"
}

echo "== PHI / secret / path scan =="

# HARD: machine-specific absolute paths (use env vars / config instead).
# Anchored on a boundary so package-relative paths like celescope/data/ don't match.
report "machine-absolute-paths" '(^|[^A-Za-z0-9_])/(home|data[0-9]?)/[a-z][a-z0-9_-]+/'

# HARD: internal/private network addresses.
report "internal-ip" '\b(10\.[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}|192\.168\.[0-9]{1,3}\.[0-9]{1,3}|172\.(1[6-9]|2[0-9]|3[01])\.[0-9]{1,3}\.[0-9]{1,3})\b'

# HARD: credentials / private keys / tokens.
report "credentials" 'LTAI[A-Za-z0-9]{12,}|AKIA[0-9A-Z]{12,}|gh[pousr]_[A-Za-z0-9]{20,}|xox[baprs]-[A-Za-z0-9-]{10,}|sk-[A-Za-z0-9]{20,}|eyJ[A-Za-z0-9_-]{12,}\.[A-Za-z0-9_-]{12,}|-----BEGIN [A-Z ]*PRIVATE KEY-----|://[^/[:space:]:@]+:[^/[:space:]:@]+@|(password|secret_key|access_key_id|secret_access_key)[[:space:]]*[:=][[:space:]]*["'"'"'][^"'"'"']{6,}'

# HARD: Chinese mobile numbers and national ID cards.
report "cn-mobile" '(^|[^0-9])1[3-9][0-9]{9}([^0-9]|$)'
report "cn-id-card" '[1-9][0-9]{5}(19|20)[0-9]{2}(0[1-9]|1[0-2])(0[1-9]|[12][0-9]|3[01])[0-9]{3}[0-9Xx]'

# WARN: Chinese personal-name-style labels (e.g. 患者（X）where X is a name, not a count).
warn "cjk-name-labels" '患者（[一-龥][一-龥_]{0,3}）'

echo
if [ "$hard" -ne 0 ]; then
  echo "RESULT: FAIL — remove the hard violations above before committing."
  exit 1
fi
echo "RESULT: PASS (review any ⚠ warnings manually)."
