#!/usr/bin/env python3
"""
Cross-sample benchmark summarizer for the current classification panel.

Reads the latest ``classification_complete`` record from each sample's
``_strategy_audit/{sid}/strategy_change_audit.jsonl`` and compares observed
cell counts against the ``benchmark_expectations`` block in the benchmark
config YAML. Emits benchmark artifacts under
``{benchmark.output_dir}/benchmark_runs/<timestamp>/``:

  summary.md   — human-readable report (table + per-sample detail + deltas)
  summary.json — machine-readable structure (for downstream tooling / CI)
  history.jsonl — appended at ``{benchmark.output_dir}/benchmark_runs/history.jsonl`` to
                  track run-to-run regressions over time.
  strategy_audit/ — per-run snapshot of the sample audit JSONL/MD files used
                    for this summary.

PASS / WARN / FAIL semantics
----------------------------
- ``expected`` bounds → violation is FAIL (blocks promotion).
- ``warn`` bounds     → violation is WARN (review required, non-blocking).
- Audit field missing → FAIL with explanatory note.

Usage
-----
    python3 scripts/benchmark_summarize.py \\
            --config configs/benchmark_panel.yaml \\
            [--out-dir /custom/benchmark/path] \\
            [--label my-iteration-tag]

By default ``--config`` is ``configs/benchmark_panel.yaml`` and the sample
output root is derived via python/config_utils.load_config. Benchmark summary
artifacts are written to ``benchmark.output_dir`` when configured, otherwise
to the sample output root for backward compatibility.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "python"))

from config_utils import load_config  # noqa: E402


# ---- Status vocabulary ----
STATUS_PASS = "PASS"
STATUS_WARN = "WARN"
STATUS_FAIL = "FAIL"
STATUS_ORDER = {STATUS_PASS: 0, STATUS_WARN: 1, STATUS_FAIL: 2}


@dataclass
class CheckResult:
    sample_id: str
    field_name: str
    bound_type: str            # "min" | "max" | "between"
    bound: Any
    observed: Any
    status: str
    severity: str              # "expected" | "warn"
    note: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class SampleSummary:
    sample_id: str
    role: str
    description: str
    audit_file: Optional[str]
    audit_source_file: Optional[str]
    audit_timestamp: Optional[str]
    observed: Dict[str, Any]
    checks: List[CheckResult] = field(default_factory=list)
    status: str = STATUS_PASS

    def recompute_status(self) -> None:
        worst = STATUS_PASS
        for chk in self.checks:
            if STATUS_ORDER[chk.status] > STATUS_ORDER[worst]:
                worst = chk.status
        self.status = worst

    def to_dict(self) -> Dict[str, Any]:
        return {
            "sample_id": self.sample_id,
            "role": self.role,
            "description": self.description,
            "audit_file": self.audit_file,
            "audit_source_file": self.audit_source_file,
            "audit_timestamp": self.audit_timestamp,
            "status": self.status,
            "observed": self.observed,
            "checks": [c.to_dict() for c in self.checks],
        }


# ---- Audit file I/O ----

def _read_latest_classification_audit(audit_dir: Path, sid: str) -> Optional[Dict[str, Any]]:
    """Return the most recent classification_complete record for ``sid``.

    The audit JSONL is append-only; multiple runs stack up. We scan in
    reverse to pick up the freshest ``classification_complete`` entry.
    """
    jsonl = audit_dir / sid / "strategy_change_audit.jsonl"
    if not jsonl.exists():
        return None
    last_record: Optional[Dict[str, Any]] = None
    with jsonl.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            if record.get("stage") == "classification_complete":
                last_record = record
    return last_record


# ---- Expectation checking ----

def _evaluate_bound(observed: Any, bound: Dict[str, Any]) -> tuple[bool, str]:
    """Return (passed, human_readable_bound_text)."""
    if "between" in bound:
        lo, hi = bound["between"]
        text = f"{lo}..{hi}"
        if observed is None:
            return False, text
        return bool(lo <= observed <= hi), text
    if "min" in bound and "max" in bound:
        lo, hi = bound["min"], bound["max"]
        text = f">={lo} & <={hi}"
        if observed is None:
            return False, text
        return bool(lo <= observed <= hi), text
    if "min" in bound:
        lo = bound["min"]
        text = f">={lo}"
        if observed is None:
            return False, text
        return bool(observed >= lo), text
    if "max" in bound:
        hi = bound["max"]
        text = f"<={hi}"
        if observed is None:
            return False, text
        return bool(observed <= hi), text
    return False, f"<unrecognized bound: {bound}>"


def _bound_type_of(bound: Dict[str, Any]) -> str:
    if "between" in bound:
        return "between"
    if "min" in bound and "max" in bound:
        return "min_max"
    if "min" in bound:
        return "min"
    if "max" in bound:
        return "max"
    return "unknown"


def _check_sample(
    sid: str,
    expectations: Dict[str, Any],
    observed: Dict[str, Any],
) -> SampleSummary:
    role = expectations.get("role", "unspecified")
    description = expectations.get("description", "")
    summary = SampleSummary(
        sample_id=sid,
        role=role,
        description=description,
        audit_file=None,
        audit_source_file=None,
        audit_timestamp=None,
        observed=observed,
    )

    for severity_key, severity_tag in (("expected", "expected"), ("warn", "warn")):
        bounds_map = expectations.get(severity_key) or {}
        for field_name, bound in bounds_map.items():
            obs_val = observed.get(field_name)
            passed, text = _evaluate_bound(obs_val, bound)
            if passed:
                status = STATUS_PASS
                note = ""
            elif obs_val is None:
                status = STATUS_FAIL if severity_tag == "expected" else STATUS_WARN
                note = f"audit field '{field_name}' missing"
            else:
                status = STATUS_FAIL if severity_tag == "expected" else STATUS_WARN
                note = f"observed {obs_val} outside bound {text}"
            summary.checks.append(
                CheckResult(
                    sample_id=sid,
                    field_name=field_name,
                    bound_type=_bound_type_of(bound),
                    bound=bound,
                    observed=obs_val,
                    status=status,
                    severity=severity_tag,
                    note=note,
                )
            )
    summary.recompute_status()
    return summary


# ---- Delta vs previous run ----

_TRACKED_FIELDS = [
    "ctc_total", "ctc_naked", "ctc_cloaked", "ctm_total", "mctc_total",
    # V14 LP-CTC + NE 轴诊断
    "lp_ctc_total", "i_ne_total",
    "unresolved_tumor_total", "unresolved_immune_imprinted_total",
    "unresolved_leukocyte_lineage_total", "unresolved_numbat_residual_total",
    "unresolved_guard_blocked_by_any_leuko", "unresolved_guard_visible_by_any_leuko",
    "unresolved_guard_trimmed",
    # V12.7 §3.8 双层免疫神盾拆分审计 — 幻觉与污染监控雷达
    "unresolved_guard_trimmed_by_any_leuko",
    "unresolved_guard_trimmed_by_hema_imprint",
    "chc_total", "tic_total", "caml_total", "pla_total",
    "caf_total", "cf_total", "cec_total", "tec_total",
    "mgk_total", "m_mdsc_total", "pmn_mdsc_total",
    "background_wbc", "retained_cells",
    "dyn_thr_epi", "dyn_thr_mye", "dyn_thr_caf",
    "dyn_thr_endo_gold", "dyn_thr_stroma_burden",
    # V13 §3 正交界碑 — 4 种正交嵌合总数 + PLA burden 锁诊断
    "chimera_epi_mye_total", "chimera_epi_neu_total",
    "chimera_epi_lym_total", "chimera_pla_leuko_pre_burden_total",
    "chimera_pla_leuko_total", "chimera_pla_leuko_burden_vetoed",
    "pla_burden_positive_total",
    # V13 非对称 aMAD — epi / plt 分离，plt burden 天花板需纵向追踪
    "mads_chimera", "mads_plt_chimera",
    "dyn_thr_epi_chimera", "dyn_thr_plt_chimera", "dyn_thr_plt_burden",
    # V12.5c CHC/TIC 双支构架 — 单体 (post-fusion) 救援分支
    "chimera_epi_hema_single_total",
    "chc_double_total", "chc_single_total",
    "tic_double_total", "tic_single_total",
    # V12.5d L2 Hema_Imprint 诊断 — 1-UMI 雾霾风险追踪
    "hema_imprint_positive_total",
    "hema_imprint_dist_0", "hema_imprint_dist_1", "hema_imprint_dist_2",
    "hema_imprint_dist_3", "hema_imprint_dist_4", "hema_imprint_dist_5",
    "hema_imprint_single_gene_trigger",
    "chimera_single_core_single_gene_trigger",
    # V12.6 T1 L2+ 扩展: 单基因触发按基因拆解 (纯审计, 零运行时回归)
    "hema_single_trigger_global_PTPRC",
    "hema_single_trigger_global_CD34",
    "hema_single_trigger_global_CD14",
    "hema_single_trigger_global_ITGAM",
    "hema_single_trigger_global_CXCR4",
    "chimera_single_core_single_trigger_PTPRC",
    "chimera_single_core_single_trigger_CD34",
    "chimera_single_core_single_trigger_CD14",
    "chimera_single_core_single_trigger_ITGAM",
    "chimera_single_core_single_trigger_CXCR4",
    # V12.5f L2 CAF_Imprint 诊断 — anchor-aMAD 硬物理锚追踪
    "dyn_thr_caf_imprint",
    "caf_imprint_positive_total",
    "caf_imprint_dist_0", "caf_imprint_dist_1", "caf_imprint_dist_2",
    "caf_imprint_dist_3", "caf_imprint_dist_4", "caf_imprint_dist_5",
    "caf_imprint_dist_6",
    "caf_imprint_single_gene_trigger",
    "caf_single_gene_trigger_in_caf",
    # Numbat CNV 正交验证指标 (观测性, 不影响分类逻辑; loh/amp/del 分项仅在 PDF 展示)
    "numbat_cells_evaluated", "numbat_tumor_cells_n", "numbat_normal_cells_n",
    "numbat_clone_count", "numbat_mean_p_cnv_tumor",
    "numbat_cnv_seg_n", "numbat_cnv_mb_total", "numbat_cnv_chrom_n",
    "numbat_iterations",
    # V14a Part A: LP-CTC 修复审计字段
    "lp_ctc_im_neu_vetoed",
    "lp_ctc_purity_gated_candidates",
    "i_immature_neu_total",
    "canonical_neutrophil_positive_total",
    "canonical_neutrophil_hard_negative_total",
    "neutrophil_tumor_escape_total",
    "cnv_not_evaluated_canonical_neutrophil_total",
    "im_neu_anchor_median",
    "im_neu_anchor_mad",
    "i_ery_total",
    "immature_neu_clone_context_total",
    "anchor_clone_count_total",
    "anchor_clone_count_pass",
    "lp_ctc_candidate_no_clone_total",
    "lp_ctc_anchor_clone_size_median",
    "lp_ctc_anchor_clone_size_max",
    "pct_immature_neu",
    # V14a Part B: SCLC-P/Y 身份轴审计字段
    "i_sclc_p_total",
    "i_sclc_y_total",
    "sclc_y_end_high_total",
    "sclc_y_str_high_total",
    "sclc_y_mye_high_total",
    "sclc_y_plt_chimera_total",
    # V14b: 分层 CNV 证据模型审计字段
    "infercnv_evidence_high_n", "infercnv_evidence_moderate_n",
    "scevan_tumor_n", "scevan_evaluable_n", "scevan_missing_n",
    "expression_cnv_high_n",
    "baf_cnv_high_n", "baf_cnv_missing_n",
    "cnv_class_confident_n", "cnv_class_supported_n",
    "cnv_class_confident_malignant_n", "cnv_class_supported_malignant_n",
    "cnv_class_expr_only_n", "cnv_class_expr_only_high_n",
    "cnv_class_baf_only_n", "cnv_class_baf_refuted_n",
    "cnv_class_no_cnv_n",
    "z_aneu_classic_ctc_n", "z_aneu_unresolved_n",
    # Phase 1 Cell-Level Malignancy Evidence Stack — audit counts
    "malignancy_score_evaluable_total",
    "malignancy_score_high_total",
    "malignancy_score_intermediate_total",
    "malignancy_score_low_total",
    "malignancy_score_minimal_total",
    "malignancy_score_blood_favored_total",
    "unresolved_high_malignancy_score_total",
]


def _compute_deltas(
    current: Dict[str, SampleSummary],
    history_path: Path,
) -> Dict[str, Dict[str, Any]]:
    """Diff tracked fields for each sample against the most recent history entry."""
    if not history_path.exists():
        return {}
    last_entry = _read_last_jsonl_entry(history_path)
    if not last_entry:
        return {}

    prev_samples = {s["sample_id"]: s for s in last_entry.get("samples", [])}
    deltas: Dict[str, Dict[str, Any]] = {}
    for sid, curr in current.items():
        prev = prev_samples.get(sid)
        if not prev:
            continue
        diff: Dict[str, Any] = {}
        prev_obs = prev.get("observed", {})
        for fname in _TRACKED_FIELDS:
            cur_v = curr.observed.get(fname)
            pv_v = prev_obs.get(fname)
            if cur_v is None and pv_v is None:
                continue
            if cur_v == pv_v:
                continue
            diff[fname] = {"prev": pv_v, "curr": cur_v}
        if diff:
            deltas[sid] = diff
    return deltas


def _read_last_jsonl_entry(path: Path) -> Optional[Dict[str, Any]]:
    """Return the last valid JSON object without reading a growing history file."""
    with path.open("rb") as handle:
        handle.seek(0, os.SEEK_END)
        pos = handle.tell()
        buffer = b""
        while pos > 0:
            step = min(8192, pos)
            pos -= step
            handle.seek(pos)
            buffer = handle.read(step) + buffer
            lines = buffer.splitlines()
            if pos > 0 and lines:
                lines = lines[1:]
            for raw_line in reversed(lines):
                line = raw_line.strip()
                if not line:
                    continue
                try:
                    parsed = json.loads(line.decode("utf-8"))
                except (UnicodeDecodeError, json.JSONDecodeError):
                    continue
                if isinstance(parsed, dict):
                    return parsed
    return None


def _snapshot_audit_files(audit_dir: Path, sid: str, snapshot_root: Path) -> Optional[Path]:
    """Copy the audit files used by this run into the benchmark run directory."""
    source_dir = audit_dir / sid
    source_jsonl = source_dir / "strategy_change_audit.jsonl"
    if not source_jsonl.exists():
        return None

    dest_dir = snapshot_root / sid
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest_jsonl = dest_dir / "strategy_change_audit.jsonl"
    shutil.copy2(source_jsonl, dest_jsonl)

    source_md = source_dir / "strategy_change_audit.md"
    if source_md.exists():
        shutil.copy2(source_md, dest_dir / "strategy_change_audit.md")

    return dest_jsonl


# ---- Renderers ----

def _render_markdown(
    timestamp: str,
    cfg_path: Path,
    sample_out_dir: Path,
    benchmark_out_dir: Path,
    summaries: Dict[str, SampleSummary],
    deltas: Dict[str, Dict[str, Any]],
    label: Optional[str],
) -> str:
    overall = STATUS_PASS
    for s in summaries.values():
        if STATUS_ORDER[s.status] > STATUS_ORDER[overall]:
            overall = s.status

    lines: List[str] = []
    lines.append(f"# Classification Benchmark — {overall}")
    lines.append("")
    lines.append(f"- run_timestamp: `{timestamp}`")
    if label:
        lines.append(f"- label: `{label}`")
    lines.append(f"- config: `{cfg_path}`")
    lines.append(f"- sample_out_dir: `{sample_out_dir}`")
    lines.append(f"- benchmark_out_dir: `{benchmark_out_dir}`")
    lines.append(f"- n_samples: {len(summaries)}")
    lines.append("")

    # ---- Overall status matrix ----
    lines.append("## Status matrix")
    lines.append("")
    lines.append("| Sample | Role | Status | CTC | CHC | CAML | CEC | TEC | CAF | mCTC | Unres | Imm-Unres | Leuko-Unres | QC-Unres | Background |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for sid, s in summaries.items():
        obs = s.observed
        lines.append(
            "| {sid} | {role} | {status} | {ctc} | {chc} | {caml} | {cec} | {tec} | {caf} | {mctc} | {unres} | {imm_unres} | {leuko_unres} | {qc_unres} | {bg} |".format(
                sid=sid,
                role=s.role,
                status=s.status,
                ctc=obs.get("ctc_total", "-"),
                chc=obs.get("chc_total", "-"),
                caml=obs.get("caml_total", "-"),
                cec=obs.get("cec_total", "-"),
                tec=obs.get("tec_total", "-"),
                caf=obs.get("caf_total", "-"),
                mctc=obs.get("mctc_total", "-"),
                unres=obs.get("unresolved_tumor_total", "-"),
                imm_unres=obs.get("unresolved_immune_imprinted_total", "-"),
                leuko_unres=obs.get("unresolved_leukocyte_lineage_total", "-"),
                qc_unres=obs.get("unresolved_numbat_residual_total", "-"),
                bg=obs.get("background_wbc", "-"),
            )
        )
    lines.append("")

    # ---- Per-sample check detail ----
    lines.append("## Per-sample checks")
    lines.append("")
    for sid, s in summaries.items():
        lines.append(f"### {sid} — {s.status}")
        lines.append(f"- role: `{s.role}`")
        lines.append(f"- description: {s.description}")
        if s.audit_timestamp:
            lines.append(f"- audit_timestamp: `{s.audit_timestamp}`")
        if s.audit_source_file:
            lines.append(f"- audit_source_file: `{s.audit_source_file}`")
        if s.audit_file:
            lines.append(f"- audit_snapshot_file: `{s.audit_file}`")
        if not s.checks:
            lines.append("- (no expectations configured)")
            lines.append("")
            continue
        lines.append("")
        lines.append("| Field | Severity | Bound | Observed | Status | Note |")
        lines.append("|---|---|---|---:|---|---|")
        for c in s.checks:
            bound_text = json.dumps(c.bound, ensure_ascii=False)
            lines.append(
                f"| `{c.field_name}` | {c.severity} | `{bound_text}` | {c.observed} | {c.status} | {c.note or '-'} |"
            )
        lines.append("")

    # ---- Deltas vs previous run ----
    if deltas:
        lines.append("## Deltas vs previous benchmark run")
        lines.append("")
        for sid, diff in deltas.items():
            lines.append(f"### {sid}")
            lines.append("")
            lines.append("| Field | Previous | Current | Δ |")
            lines.append("|---|---:|---:|---:|")
            for fname, d in diff.items():
                prev_v, curr_v = d.get("prev"), d.get("curr")
                if isinstance(prev_v, (int, float)) and isinstance(curr_v, (int, float)):
                    delta = curr_v - prev_v
                    delta_text = f"{delta:+g}" if isinstance(delta, float) else f"{delta:+d}"
                else:
                    delta_text = "-"
                lines.append(f"| `{fname}` | {prev_v} | {curr_v} | {delta_text} |")
            lines.append("")
    else:
        lines.append("## Deltas vs previous benchmark run")
        lines.append("")
        lines.append("_(no prior benchmark run on record)_")
        lines.append("")

    lines.append("---")
    lines.append("")
    lines.append("Rule 14 (canonical category ordering) is enforced at report time; "
                 "zero-count categories are omitted from the per-sample PDF, "
                 "but this benchmark summary deliberately retains them as '0' to "
                 "surface regressions where a class that used to fire suddenly vanishes.")

    return "\n".join(lines) + "\n"


# ---- Main ----

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default="configs/benchmark_panel.yaml")
    parser.add_argument("--out-dir", default=None,
                        help="Override benchmark artifact root (default: config benchmark.output_dir or out_dir).")
    parser.add_argument("--label", default=None,
                        help="Optional free-form label written into history (e.g. git SHA or feature tag).")
    args = parser.parse_args()

    cfg_path = Path(args.config)
    if not cfg_path.is_absolute():
        cfg_path = (REPO_ROOT / cfg_path).resolve()

    os.environ["SCRNA_CONFIG_PATH"] = str(cfg_path)
    config = load_config(cfg_path)

    sample_out_dir = Path(config["out_dir"]).resolve()
    benchmark_cfg = config.get("benchmark") or {}
    benchmark_out_dir = Path(
        args.out_dir
        or benchmark_cfg.get("output_dir")
        or sample_out_dir
    ).resolve()
    audit_dir = Path(config["output"]["audit_dir"])
    expectations = config.get("benchmark_expectations") or {}
    if not expectations:
        print(f"[WARN] No 'benchmark_expectations' block found in {cfg_path}; nothing to check.",
              file=sys.stderr)

    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    runs_root = benchmark_out_dir / "benchmark_runs"
    history_path = runs_root / "history.jsonl"
    run_dir = runs_root / timestamp
    run_dir.mkdir(parents=True, exist_ok=True)
    audit_snapshot_root = run_dir / "strategy_audit"

    # Collect observed counts per sample
    summaries: Dict[str, SampleSummary] = {}
    for sample in config["samples"]:
        sid = sample["id"]
        record = _read_latest_classification_audit(audit_dir, sid)
        exp = expectations.get(sid, {})
        observed = (record or {}).get("details") or {}
        s = _check_sample(sid, exp, observed)
        if record is not None:
            source_audit_file = audit_dir / sid / "strategy_change_audit.jsonl"
            s.audit_source_file = str(source_audit_file)
            snapshot_path = _snapshot_audit_files(audit_dir, sid, audit_snapshot_root)
            s.audit_file = str(snapshot_path) if snapshot_path else None
            s.audit_timestamp = record.get("timestamp_utc")
        elif exp:
            s.checks.append(CheckResult(
                sample_id=sid, field_name="_audit_present", bound_type="presence",
                bound={"required": True}, observed=None, status=STATUS_FAIL,
                severity="expected",
                note=f"strategy_change_audit.jsonl missing for {sid}; pipeline never completed classification.",
            ))
            s.recompute_status()
        summaries[sid] = s

    deltas = _compute_deltas(summaries, history_path)

    # Write markdown
    md_path = run_dir / "summary.md"
    md_path.write_text(
        _render_markdown(
            timestamp, cfg_path, sample_out_dir, benchmark_out_dir,
            summaries, deltas, args.label
        ),
        encoding="utf-8"
    )

    # Write JSON
    overall = STATUS_PASS
    for s in summaries.values():
        if STATUS_ORDER[s.status] > STATUS_ORDER[overall]:
            overall = s.status
    json_payload = {
        "timestamp_utc": timestamp,
        "label": args.label,
        "config": str(cfg_path),
        "out_dir": str(benchmark_out_dir),
        "sample_out_dir": str(sample_out_dir),
        "benchmark_out_dir": str(benchmark_out_dir),
        "overall_status": overall,
        "n_samples": len(summaries),
        "samples": [s.to_dict() for s in summaries.values()],
        "deltas_vs_previous": deltas,
    }
    (run_dir / "summary.json").write_text(
        json.dumps(json_payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    # Append to history.jsonl (atomic-ish: write + rename temp)
    history_path.parent.mkdir(parents=True, exist_ok=True)
    with history_path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(json_payload, ensure_ascii=False) + "\n")

    # Console footer
    fail_samples = [s.sample_id for s in summaries.values() if s.status == STATUS_FAIL]
    warn_samples = [s.sample_id for s in summaries.values() if s.status == STATUS_WARN]
    print(f"[BENCHMARK] overall={overall} | run_dir={run_dir}")
    print(f"[BENCHMARK]   md   = {md_path}")
    print(f"[BENCHMARK]   json = {run_dir / 'summary.json'}")
    print(f"[BENCHMARK]   history appended to {history_path}")
    if fail_samples:
        print(f"[BENCHMARK] FAIL samples: {', '.join(fail_samples)}")
    if warn_samples:
        print(f"[BENCHMARK] WARN samples: {', '.join(warn_samples)}")

    # Exit status: 0 on PASS, 1 on any FAIL (for CI / loop).
    # WARN does not change exit status (non-blocking by design).
    return 1 if overall == STATUS_FAIL else 0


if __name__ == "__main__":
    raise SystemExit(main())
