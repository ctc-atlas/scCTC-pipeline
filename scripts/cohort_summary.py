#!${HOME}/miniconda3/envs/sc_env/bin/python
"""全队列汇总报告：从所有样本的 strategy_change_audit.jsonl 聚合分类结果。

输出:
  {out_dir}/cohort_reports/cohort_summary_{timestamp}.md
  {out_dir}/cohort_reports/cohort_summary_{timestamp}.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
from config_utils import load_config


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="全队列汇总报告生成器")
    p.add_argument("--config", default=None)
    p.add_argument("--out-dir", default=None, help="覆盖 config 中的 out_dir")
    p.add_argument("--manifest", default=os.environ.get("SCRNA_SAMPLES_ROOT", "/path/to/scRNA-samples") + "/sample_data_map.tsv",
                   help="sample_data_map.tsv 路径")
    return p.parse_args()


def read_manifest(tsv_path: str) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    if not os.path.exists(tsv_path):
        return rows
    with open(tsv_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            vals = line.rstrip("\n").split("\t")
            row = dict(zip(header, vals))
            sid = row.get("SID", "")
            if sid:
                rows[sid] = row
    return rows


def load_audit_events(audit_jsonl: Path) -> list[dict]:
    events = []
    if not audit_jsonl.exists():
        return events
    with open(audit_jsonl) as f:
        for line in f:
            line = line.strip()
            if line:
                try:
                    events.append(json.loads(line))
                except json.JSONDecodeError:
                    pass
    return events


def extract_sample_summary(sid: str, out_dir: Path) -> dict:
    audit_jsonl = out_dir / "_strategy_audit" / sid / "strategy_change_audit.jsonl"
    events = load_audit_events(audit_jsonl)

    summary: dict = {
        "sid": sid,
        "total_cells": None,
        "retained_cells": None,
        "classification_complete": False,
        "cell_counts": {},
        "qc_info": {},
        "pileup_available": (out_dir / sid / "pileup" / "phased" / "df_allele.tsv.gz").exists(),
        "phase_mode": "unknown",
        "last_event_ts": None,
    }

    for ev in events:
        event_type = ev.get("event_type", "")
        details = ev.get("details", {})
        ts = ev.get("timestamp", "")
        if ts:
            summary["last_event_ts"] = ts

        if "phase_mode" in details:
            summary["phase_mode"] = details["phase_mode"]

        if event_type in ("phase0_complete", "qc_complete"):
            summary["retained_cells"] = details.get("retained_cells")

        if event_type == "classification_complete":
            summary["classification_complete"] = True
            summary["total_cells"] = details.get("total_cells")
            summary["cell_counts"] = {
                k: v for k, v in details.items()
                if k not in ("total_cells",) and isinstance(v, (int, float))
            }

        if event_type in ("phase0_start", "qc_start"):
            summary["qc_info"] = {
                "matrix_dir": details.get("matrix_dir", ""),
            }

    return summary


def build_report(summaries: list[dict], manifest: dict[str, dict]) -> tuple[str, dict]:
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")

    cell_types: list[str] = []
    for s in summaries:
        for ct in s.get("cell_counts", {}):
            if ct not in cell_types:
                cell_types.append(ct)
    cell_types = sorted(cell_types)

    md_lines = [
        f"# 全队列汇总报告",
        f"",
        f"生成时间: {ts}",
        f"样本数: {len(summaries)}",
        f"",
        f"## 细胞分类概览",
        f"",
    ]

    header_cols = ["样本", "总细胞", "QC后", "pileup", "phase_mode"] + cell_types
    md_lines.append("| " + " | ".join(header_cols) + " |")
    md_lines.append("| " + " | ".join(["---"] * len(header_cols)) + " |")

    json_rows = []
    for s in sorted(summaries, key=lambda x: x["sid"]):
        sid = s["sid"]
        meta = manifest.get(sid, {})
        total = s["total_cells"] if s["total_cells"] is not None else "—"
        retained = s["retained_cells"] if s["retained_cells"] is not None else "—"
        pileup = "✓" if s["pileup_available"] else "✗"
        phase_mode = s["phase_mode"]
        ct_vals = [str(s["cell_counts"].get(ct, 0)) for ct in cell_types]
        row = [sid, str(total), str(retained), pileup, phase_mode] + ct_vals
        md_lines.append("| " + " | ".join(row) + " |")
        json_rows.append({
            "sid": sid,
            "batch": meta.get("batch", ""),
            "sample_class": meta.get("sample_class", ""),
            "disease": meta.get("disease", ""),
            "total_cells": s["total_cells"],
            "retained_cells": s["retained_cells"],
            "pileup_available": s["pileup_available"],
            "phase_mode": phase_mode,
            "classification_complete": s["classification_complete"],
            "cell_counts": s["cell_counts"],
        })

    md_lines += [
        "",
        "## QC 质量概览",
        "",
        "| 样本 | batch | sample_class | QC后细胞 | pileup |",
        "| --- | --- | --- | --- | --- |",
    ]
    for s in sorted(summaries, key=lambda x: x["sid"]):
        sid = s["sid"]
        meta = manifest.get(sid, {})
        md_lines.append(
            f"| {sid} | {meta.get('batch','')} | {meta.get('sample_class','')} "
            f"| {s['retained_cells'] or '—'} | {'✓' if s['pileup_available'] else '✗'} |"
        )

    json_out = {
        "generated_at": ts,
        "n_samples": len(summaries),
        "samples": json_rows,
    }

    return "\n".join(md_lines) + "\n", json_out


def main() -> int:
    args = parse_args()
    cfg = load_config(args.config)
    out_dir = Path(args.out_dir or cfg["out_dir"])
    manifest = read_manifest(args.manifest)

    audit_root = out_dir / "_strategy_audit"
    if not audit_root.exists():
        print(f"[WARN] 未找到 _strategy_audit 目录: {audit_root}")

    sids = sorted({d.name for d in audit_root.iterdir() if d.is_dir()} if audit_root.exists() else [])
    if not sids:
        print("[WARN] 没有找到任何样本的 audit 记录，报告为空。")

    summaries = [extract_sample_summary(sid, out_dir) for sid in sids]

    report_dir = out_dir / "cohort_reports"
    report_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")

    md_text, json_out = build_report(summaries, manifest)

    md_path = report_dir / f"cohort_summary_{ts}.md"
    json_path = report_dir / f"cohort_summary_{ts}.json"

    md_path.write_text(md_text, encoding="utf-8")
    json_path.write_text(json.dumps(json_out, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"[DONE] 报告已写入:")
    print(f"  {md_path}")
    print(f"  {json_path}")
    print(f"  样本数: {len(summaries)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
