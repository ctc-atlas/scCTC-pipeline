#!/usr/bin/env python3
"""Pan-leuko benchmark summarizer.

Reads pan_leuko_metrics from strategy_change_audit.jsonl for each sample,
compares against pan_leuko_expectations in the benchmark config,
and emits a summary.md + summary.json.
"""
import argparse, json, os, sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "python"))
from config_utils import load_config


def load_latest_metrics(audit_dir: Path, sid: str) -> dict | None:
    jsonl = audit_dir / sid / "strategy_change_audit.jsonl"
    if not jsonl.exists():
        return None
    best = None
    with open(jsonl) as fh:
        for line in fh:
            try:
                rec = json.loads(line)
                if rec.get("stage") == "pan_leuko_metrics":
                    best = rec.get("details", {})
            except Exception:
                pass
    return best


def check_sample(sid: str, metrics: dict, expectation: dict) -> dict:
    checks = expectation.get("checks", [])
    results = []
    overall = "PASS"
    for chk in checks:
        field = chk["field"]
        severity = chk.get("severity", "warn")
        bound = chk.get("bound", {})
        observed = metrics.get(field)
        status = "PASS"
        note = ""
        if observed is None:
            status = "MISSING"
            note = f"field '{field}' not in audit"
        else:
            if "min" in bound and observed < bound["min"]:
                status = "FAIL" if severity == "expected" else "WARN"
                note = f"observed {observed} outside bound >={bound['min']}"
            if "max" in bound and observed > bound["max"]:
                status = "FAIL" if severity == "expected" else "WARN"
                note = f"observed {observed} outside bound <={bound['max']}"
        if status in ("FAIL", "MISSING"):
            overall = "FAIL"
        elif status == "WARN" and overall == "PASS":
            overall = "WARN"
        results.append({"field": field, "severity": severity,
                         "bound": bound, "observed": observed,
                         "status": status, "note": note})
    return {"sid": sid, "overall": overall, "checks": results}


def render_md(cfg: dict, sample_results: list, label: str, run_ts: str) -> str:
    overall = "PASS"
    for r in sample_results:
        if r["overall"] == "FAIL":
            overall = "FAIL"
            break
        if r["overall"] == "WARN":
            overall = "WARN"

    lines = [
        f"# Pan-leuko Benchmark — {overall}",
        "",
        f"- run_timestamp: `{run_ts}`",
        f"- label: `{label}`",
        f"- config: `{cfg.get('_source_path', 'pan_leuko_benchmark.yaml')}`",
        f"- n_samples: {len(sample_results)}",
        "",
        "## Status matrix",
        "",
        "| Sample | Role | Status | CD4+ | CD8+ | Other T | Total WBC |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for r in sample_results:
        exp = cfg.get("pan_leuko_expectations", {}).get(r["sid"], {})
        m = r.get("_metrics", {})
        lines.append(
            f"| {r['sid']} | {exp.get('role', '-')} | {r['overall']} "
            f"| {m.get('cd4_t', '?')} | {m.get('cd8_t', '?')} "
            f"| {m.get('other_t', '?')} | {m.get('total_wbc', '?')} |"
        )

    lines += ["", "## Per-sample checks", ""]
    for r in sample_results:
        exp = cfg.get("pan_leuko_expectations", {}).get(r["sid"], {})
        lines += [
            f"### {r['sid']} — {r['overall']}",
            f"- role: `{exp.get('role', '-')}`",
            f"- description: {exp.get('description', '-')}",
            "",
            "| Field | Severity | Bound | Observed | Status | Note |",
            "|---|---|---|---:|---|---|",
        ]
        for chk in r["checks"]:
            bound_str = json.dumps(chk["bound"])
            lines.append(
                f"| `{chk['field']}` | {chk['severity']} | `{bound_str}` "
                f"| {chk['observed']} | {chk['status']} | {chk.get('note', '-')} |"
            )
        lines.append("")

    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config",      required=True)
    ap.add_argument("--run-dir",     required=True)
    ap.add_argument("--label",       default="unlabeled")
    ap.add_argument("--audit-root",  required=True)
    args = ap.parse_args()

    cfg = load_config(args.config)
    audit_root = Path(args.audit_root)
    run_dir = Path(args.run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    run_ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")

    expectations = cfg.get("pan_leuko_expectations", {})
    sample_results = []

    for sample in cfg.get("samples", []):
        sid = sample["id"]
        metrics = load_latest_metrics(audit_root, sid)
        if metrics is None:
            print(f"[WARN] No pan_leuko_metrics audit found for {sid}", file=sys.stderr)
            result = {"sid": sid, "overall": "MISSING", "checks": [], "_metrics": {}}
        else:
            exp = expectations.get(sid, {})
            result = check_sample(sid, metrics, exp)
            result["_metrics"] = metrics
        sample_results.append(result)

    md = render_md(cfg, sample_results, args.label, run_ts)
    summary_md = run_dir / "summary.md"
    summary_json = run_dir / "summary.json"

    summary_md.write_text(md)

    summary_data = {
        "run_timestamp": run_ts,
        "label": args.label,
        "overall": "FAIL" if any(r["overall"] == "FAIL" for r in sample_results)
                   else "WARN" if any(r["overall"] == "WARN" for r in sample_results)
                   else "PASS",
        "samples": [{k: v for k, v in r.items() if k != "_metrics"}
                    for r in sample_results],
    }
    summary_json.write_text(json.dumps(summary_data, indent=2, ensure_ascii=False))

    overall = summary_data["overall"]
    print(f"[BENCHMARK] overall={overall}")
    print(f"[BENCHMARK]   md   = {summary_md}")
    print(f"[BENCHMARK]   json = {summary_json}")
    warn_sids = [r["sid"] for r in sample_results if r["overall"] != "PASS"]
    if warn_sids:
        print(f"[BENCHMARK] WARN/FAIL samples: {', '.join(warn_sids)}")


if __name__ == "__main__":
    main()
