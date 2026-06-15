#!/usr/bin/env python3
"""
bigger_benchmark_check.py

Reads classification_complete audit records for all samples in
configs/bigger_benchmark.yaml, evaluates them against per-role
expectations, and writes a Markdown summary to docs/snapshots/.

Usage:
    python scripts/bigger_benchmark_check.py
    python scripts/bigger_benchmark_check.py --out path/to/output.md
    python scripts/bigger_benchmark_check.py --audit-dir /custom/audit/root
"""

import argparse
import json
import os
import statistics
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).parent.parent
AUDIT_ROOT = Path(os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results") + "/_strategy_audit")
CONFIG_PATH = REPO_ROOT / "configs" / "bigger_benchmark.yaml"
SNAPSHOT_DIR = REPO_ROOT / "docs" / "snapshots"

PASS = "PASS"
WARN = "WARN"
FAIL = "FAIL"
MISSING = "MISSING"


def load_config(path: Path) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


def load_latest_classification(sid: str, audit_root: Path) -> dict | None:
    jsonl = audit_root / sid / "strategy_change_audit.jsonl"
    if not jsonl.exists():
        return None
    result = None
    with open(jsonl) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            if rec.get("stage") == "classification_complete":
                result = rec.get("details", {})
    return result


def merge_template(role: str, sample_cfg: dict, templates: dict) -> dict:
    expect = {}
    if role in templates:
        expect.update(templates[role])
    for k, v in sample_cfg.get("overrides", {}).items():
        expect[k] = v
    return expect


def evaluate(actual: dict, expect: dict) -> list[tuple[str, str, str, str]]:
    """Returns list of (field, expected_str, actual_str, status)."""
    checks = []

    ctc_chc_caml = (
        actual.get("ctc_total", 0)
        + actual.get("chc_total", 0)
        + actual.get("caml_total", 0)
    )

    field_map = {
        "ctc_chc_caml_max": (ctc_chc_caml, "ctc+chc+caml", False),
        "ctc_chc_caml_min": (ctc_chc_caml, "ctc+chc+caml", False),
        "ctc_chc_caml_min_warn": (ctc_chc_caml, "ctc+chc+caml", True),
        "mctc_max": (actual.get("mctc_total", 0), "mctc", False),
        "caf_max": (actual.get("caf_total", 0), "caf", False),
        "unresolved_tumor_max": (actual.get("unresolved_tumor_total", 0), "unresolved", False),
        "unresolved_tumor_max_warn": (actual.get("unresolved_tumor_total", 0), "unresolved", True),
        "cec_max_warn": (actual.get("cec_total", 0), "cec", True),
    }

    for key, threshold in expect.items():
        if key not in field_map:
            continue
        value, label, is_warn = field_map[key]

        if key.endswith("_max") or key.endswith("_max_warn"):
            violated = value > threshold
            expected_str = f"≤ {threshold}"
        else:
            violated = value < threshold
            expected_str = f"≥ {threshold}"

        actual_str = str(value)

        if not violated:
            status = PASS
        elif is_warn:
            status = WARN
        else:
            status = FAIL

        checks.append((label, expected_str, actual_str, status))

    return checks


def status_emoji(status: str) -> str:
    return {"PASS": "✅", "WARN": "⚠️", "FAIL": "❌", "MISSING": "🔴"}.get(status, "?")


def build_report(cfg: dict, audit_root: Path) -> str:
    templates = cfg.get("role_templates", {})
    samples = cfg.get("samples", {})

    healthy_cec_vals = []
    for sid, sc in samples.items():
        if sc.get("role") != "healthy_negative":
            continue
        d = load_latest_classification(sid, audit_root)
        if d is not None:
            healthy_cec_vals.append(d.get("cec_total", 0))
    healthy_cec_median = statistics.median(healthy_cec_vals) if healthy_cec_vals else None

    rows = []
    summary = {PASS: 0, WARN: 0, FAIL: 0, MISSING: 0}

    for sid, sample_cfg in samples.items():
        role = sample_cfg.get("role", "unknown")
        label = sample_cfg.get("label", "")
        spike = sample_cfg.get("spike_line", "")
        cancer = sample_cfg.get("cancer_type", "")
        collection = sample_cfg.get("collection", "blood")

        actual = load_latest_classification(sid, audit_root)

        if actual is None:
            summary[MISSING] += 1
            rows.append({
                "sid": sid, "role": role, "label": label,
                "status": MISSING, "checks": [],
                "ctc_chc_caml": "—", "cec": "—", "unresolved": "—",
                "spike": spike, "cancer": cancer,
            })
            continue

        if role == "unknown":
            ctc_chc_caml = actual.get("ctc_total", 0) + actual.get("chc_total", 0) + actual.get("caml_total", 0)
            summary[PASS] += 1
            rows.append({
                "sid": sid, "role": role, "label": label,
                "status": PASS, "checks": [],
                "ctc_chc_caml": str(ctc_chc_caml),
                "cec": str(actual.get("cec_total", 0)),
                "unresolved": str(actual.get("unresolved_tumor_total", 0)),
                "spike": spike, "cancer": cancer,
            })
            continue

        expect = merge_template(role, sample_cfg, templates)
        checks = evaluate(actual, expect)

        ctc_chc_caml = (
            actual.get("ctc_total", 0)
            + actual.get("chc_total", 0)
            + actual.get("caml_total", 0)
        )

        cec_total = actual.get("cec_total", 0)
        ucell_only = actual.get("cec_by_ucell_only", 0)
        ucell_pct = round(100 * ucell_only / cec_total) if cec_total > 0 else 0
        cec_fold_str = "—"
        if role == "patient" and healthy_cec_median is not None and healthy_cec_median > 0:
            fold = cec_total / healthy_cec_median
            cec_fold_str = f"{fold:.1f}×"
            if fold > 5.0 and ucell_pct > 60:
                checks.append(("cec_quality", "fold≤5× or ucell≤60%",
                                f"fold={fold:.1f}× ucell={ucell_pct}%", WARN))

        if any(c[3] == FAIL for c in checks):
            overall = FAIL
        elif any(c[3] == WARN for c in checks):
            overall = WARN
        else:
            overall = PASS

        summary[overall] += 1
        rows.append({
            "sid": sid, "role": role, "label": label,
            "status": overall, "checks": checks,
            "ctc_chc_caml": str(ctc_chc_caml),
            "cec": str(cec_total),
            "ucell_pct": f"{ucell_pct}%",
            "cec_fold": cec_fold_str,
            "unresolved": str(actual.get("unresolved_tumor_total", 0)),
            "spike": spike, "cancer": cancer,
            "ctc": actual.get("ctc_total", 0),
            "chc": actual.get("chc_total", 0),
            "caml": actual.get("caml_total", 0),
            "mctc": actual.get("mctc_total", 0),
            "caf": actual.get("caf_total", 0),
        })

    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lines = [
        f"# Bigger Benchmark — {datetime.now().strftime('%Y-%m-%d')}",
        f"",
        f"> Generated: {now}  ",
        f"> Config: `configs/bigger_benchmark.yaml`  ",
        f"> Audit root: `{audit_root}`",
        f"",
        f"## Summary",
        f"",
        f"| Status | Count |",
        f"|---|---|",
        f"| ✅ PASS | {summary[PASS]} |",
        f"| ⚠️ WARN | {summary[WARN]} |",
        f"| ❌ FAIL | {summary[FAIL]} |",
        f"| 🔴 MISSING (no audit) | {summary[MISSING]} |",
        f"| **Total** | **{sum(summary.values())}** |",
        f"",
        f"---",
        f"",
        f"## Results by Sample",
        f"",
        f"| Sample | Role | ctc+chc+caml | cec | ucell% | fold/健康 | unresolved | Status | Notes |",
        f"|---|---|---:|---:|---:|---:|---:|---|---|",
    ]

    for r in rows:
        emoji = status_emoji(r["status"])
        role_short = {
            "healthy_negative": "N",
            "healthy_spike": f"S({r['spike']})" if r["spike"] else "S",
            "patient": f"P({r['cancer']})" if r["cancer"] else "P",
            "unknown": "?",
        }.get(r["role"], r["role"])

        lines.append(
            f"| {r['sid']} | {role_short} | {r['ctc_chc_caml']} | {r['cec']} "
            f"| {r.get('ucell_pct', '—')} | {r.get('cec_fold', '—')} "
            f"| {r['unresolved']} | {emoji} {r['status']} | {r['label'][:50]} |"
        )

    fail_warn = [r for r in rows if r["status"] in (FAIL, WARN, MISSING)]
    if fail_warn:
        lines += [
            f"",
            f"---",
            f"",
            f"## Anomalies (FAIL / WARN / MISSING)",
            f"",
        ]
        for r in fail_warn:
            lines.append(f"### {status_emoji(r['status'])} {r['sid']} ({r['status']})")
            lines.append(f"")
            lines.append(f"**Role**: {r['role']}  **Label**: {r['label']}")
            lines.append(f"")
            if r["status"] == MISSING:
                lines.append(f"- No `classification_complete` audit record found.")
            else:
                lines.append(f"| Field | Expected | Actual | Status |")
                lines.append(f"|---|---|---|---|")
                for field, exp, act, st in r.get("checks", []):
                    lines.append(f"| {field} | {exp} | {act} | {status_emoji(st)} {st} |")
            lines.append(f"")

    lines += [
        f"---",
        f"",
        f"## Raw Counts (all samples)",
        f"",
        f"| Sample | ctc | chc | caml | ctc+chc+caml | mctc | caf | cec | unresolved |",
        f"|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]

    for r in rows:
        if r["status"] == MISSING:
            lines.append(f"| {r['sid']} | — | — | — | — | — | — | — | — |")
        else:
            lines.append(
                f"| {r['sid']} | {r.get('ctc','—')} | {r.get('chc','—')} "
                f"| {r.get('caml','—')} | {r['ctc_chc_caml']} "
                f"| {r.get('mctc','—')} | {r.get('caf','—')} "
                f"| {r['cec']} | {r['unresolved']} |"
            )

    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", help="Output markdown path (default: docs/snapshots/)")
    parser.add_argument("--audit-dir", default=str(AUDIT_ROOT))
    parser.add_argument("--config", default=str(CONFIG_PATH))
    args = parser.parse_args()

    cfg = load_config(Path(args.config))
    audit_root = Path(args.audit_dir)

    report = build_report(cfg, audit_root)

    if args.out:
        out_path = Path(args.out)
    else:
        SNAPSHOT_DIR.mkdir(parents=True, exist_ok=True)
        date_str = datetime.now().strftime("%Y%m%d")
        out_path = SNAPSHOT_DIR / f"bigger_benchmark_{date_str}.md"

    out_path.write_text(report, encoding="utf-8")
    print(f"Written: {out_path}")

    n_fail = report.count("❌ FAIL")
    n_warn = report.count("⚠️ WARN")
    sys.exit(1 if n_fail > 0 else 0)


if __name__ == "__main__":
    main()
