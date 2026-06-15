"""Runtime config normalization for the DLD scRNA pipeline."""
from __future__ import annotations

import copy
import csv
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List

import yaml


REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG_PATH = REPO_ROOT / "configs" / "run_config.yaml"
DEFAULT_OUT_ROOT = REPO_ROOT.parent / f"{REPO_ROOT.name}-results"
DEFAULT_DOCS = [
    "docs/rare_cell_strategy_v12.md",
    "docs/pan_leukocyte_strategy_v4.md",
]


def _is_relative_to(path: Path, parent: Path) -> bool:
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def _resolve_path(path_value: str | None, base_dir: Path) -> Path | None:
    if not path_value:
        return None
    path = Path(os.path.expandvars(os.path.expanduser(str(path_value))))
    if not path.is_absolute():
        path = (base_dir / path).resolve()
    return path


def _load_yaml(path: Path) -> Dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def _deep_merge(parent: Dict[str, Any], child: Dict[str, Any]) -> Dict[str, Any]:
    """Deep-merge ``child`` into ``parent``; child keys win on conflicts.

    Scalars and lists in ``child`` fully replace the parent value (no list
    concatenation, which would be surprising for overrides like ``samples``).
    Only nested dicts are recursively merged.
    """
    merged = copy.deepcopy(parent)
    for key, value in (child or {}).items():
        if (
            key in merged
            and isinstance(merged[key], dict)
            and isinstance(value, dict)
        ):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = copy.deepcopy(value)
    return merged


def _load_yaml_with_extends(
    path: Path,
    _seen: set[Path] | None = None,
) -> Dict[str, Any]:
    """Load a YAML config and resolve ``extends:`` chains via deep-merge.

    ``extends:`` may be a single path or a list of paths (later entries
    override earlier ones; the current file overrides all parents).
    Paths are resolved relative to the config file being loaded.
    Circular chains raise ``ValueError``.
    """
    path = path.resolve()
    seen = _seen or set()
    if path in seen:
        raise ValueError(f"Circular extends chain detected involving {path}")
    seen = seen | {path}

    raw = _load_yaml(path)
    extends = raw.pop("extends", None)
    if not extends:
        return raw

    if isinstance(extends, (str, os.PathLike)):
        extends = [extends]
    elif not isinstance(extends, list):
        raise ValueError(
            f"'extends' in {path} must be a string or a list of strings, got {type(extends).__name__}"
        )

    merged: Dict[str, Any] = {}
    for parent_ref in extends:
        parent_path = _resolve_path(str(parent_ref), path.parent)
        if parent_path is None or not parent_path.exists():
            raise FileNotFoundError(
                f"Parent config referenced by extends in {path} not found: {parent_ref}"
            )
        parent_cfg = _load_yaml_with_extends(parent_path, seen)
        merged = _deep_merge(merged, parent_cfg)

    return _deep_merge(merged, raw)


def _canonical_sample_key(sample_id: str) -> str:
    return re.sub(r"[^a-z0-9]", "", sample_id.lower())


def _infer_platform(raw_platform: str) -> str:
    platform = (raw_platform or "").lower()
    if "dapu" in platform or "droplet" in platform:
        return "droplet"
    if "xingeyuan" in platform or "singleron" in platform or "microwell" in platform:
        return "microwell"
    return "unknown"


def _infer_tumor_type(disease: str, is_spike: bool) -> str:
    text = (disease or "").lower()
    if "colorectal" in text or "结直肠" in text or "crc" in text:
        return "colorectal_cancer"
    if "breast" in text or "乳腺" in text:
        return "breast_cancer"
    if "sclc" in text or "小细胞" in text:
        return "small_cell_lung_cancer"
    if "lung" in text or "肺" in text or "a549" in text:
        return "non_small_cell_lung_cancer"
    if "liver" in text or "肝" in text or "hcc" in text:
        return "liver_cancer"
    if "pancre" in text or "胰" in text:
        return "pancreatic_cancer"
    return "unknown"


def _manifest_candidate_paths(config: Dict[str, Any], config_path: Path) -> List[Path]:
    base_dir = config_path.parent
    discovery = config.get("sample_discovery", {})
    manifest_paths = discovery.get("manifest_paths") or [
        "configs/sample_manifest.csv",
        "configs/sample_manifest_raw.csv",
    ]
    return [
        _resolve_path(path_value, base_dir) for path_value in manifest_paths
        if _resolve_path(path_value, base_dir) is not None
    ]


def _discover_samples_from_manifest(config: Dict[str, Any], config_path: Path) -> List[Dict[str, Any]]:
    for manifest_path in _manifest_candidate_paths(config, config_path):
        if not manifest_path.exists():
            continue

        discovered = []
        with manifest_path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                raw_path = (row.get("Raw_Matrix_Path") or "").strip()
                sample_id = (row.get("Sample_ID") or "").strip()
                if not sample_id or not raw_path:
                    continue

                matrix_dir = str(Path(raw_path).expanduser().resolve().parent)
                disease = (row.get("Disease") or "").strip()
                is_patient = (row.get("Is_Patient") or "").strip().lower() == "yes"
                is_spike = (row.get("Spiked_Cancer_Cell") or "").strip().lower() == "yes"
                platform = _infer_platform(row.get("Platform") or "")

                discovered.append({
                    "id": sample_id,
                    "platform": platform,
                    "matrix_dir": matrix_dir,
                    "disease": disease or ("Patient" if is_patient else "Healthy Donor"),
                    "target_tumor_type": _infer_tumor_type(disease, is_spike),
                    "patient_id": f"{'PT' if is_patient else 'HD'}_{sample_id}",
                    "sample_source": f"manifest:{manifest_path}",
                    "sample_class": "patient" if is_patient else "healthy_spike" if is_spike else "healthy",
                    "spike_in": is_spike,
                })
        if discovered:
            return discovered
    return []


def _normalize_samples(config: Dict[str, Any], config_path: Path) -> List[Dict[str, Any]]:
    samples = copy.deepcopy(config.get("samples") or [])
    if not samples:
        samples = _discover_samples_from_manifest(config, config_path)

    if not samples:
        raise ValueError(
            "No samples configured and no discoverable sample manifest rows with matrix paths were found."
        )

    normalized = []
    seen = set()
    for sample in samples:
        sid = sample.get("id")
        matrix_dir = sample.get("matrix_dir")
        if not sid or not matrix_dir:
            continue
        key = _canonical_sample_key(sid)
        if key in seen:
            continue
        seen.add(key)
        sample = copy.deepcopy(sample)
        sample["id"] = sid
        sample["matrix_dir"] = str(Path(os.path.expanduser(str(matrix_dir))).resolve())
        sample["platform"] = sample.get("platform") or "unknown"
        normalized.append(sample)

    if not normalized:
        raise ValueError("Resolved sample list is empty after filtering entries without usable matrix paths.")

    return normalized


def _normalize_out_dir(config: Dict[str, Any], config_path: Path) -> Dict[str, Any]:
    base_dir = config_path.parent
    output_cfg = copy.deepcopy(config.get("output") or {})
    requested = (
        output_cfg.get("root_dir")
        or os.environ.get("SCRNA_ANA_OUT_DIR")
        or config.get("out_dir")
    )
    resolved = _resolve_path(requested, base_dir) or DEFAULT_OUT_ROOT
    notes = []

    if _is_relative_to(resolved, REPO_ROOT):
        fallback = DEFAULT_OUT_ROOT
        notes.append(
            f"Configured out_dir {resolved} was inside the Git worktree; rerouted to external output root {fallback}."
        )
        resolved = fallback

    explicit_audit_dir = output_cfg.get("audit_dir")
    audit_dir = _resolve_path(str(explicit_audit_dir), base_dir) if explicit_audit_dir else None
    if audit_dir is None:
        audit_dir = resolved / "_strategy_audit"
    elif _is_relative_to(audit_dir, REPO_ROOT):
        fallback = resolved / "_strategy_audit"
        notes.append(
            f"Configured audit_dir {audit_dir} was inside the Git worktree; rerouted to external audit root {fallback}."
        )
        audit_dir = fallback
    output_cfg["root_dir"] = str(resolved)
    output_cfg["audit_dir"] = str(audit_dir)
    output_cfg["reports_dirname"] = output_cfg.get("reports_dirname", "reports")
    output_cfg["processed_dirname"] = output_cfg.get("processed_dirname", "processed")
    output_cfg["metrics_dirname"] = output_cfg.get("metrics_dirname", "clinical_metrics")
    config["output"] = output_cfg
    config["out_dir"] = str(resolved)
    config.setdefault("runtime_notes", [])
    config["runtime_notes"].extend(notes)
    return config


def _normalize_strategy_contract(config: Dict[str, Any]) -> Dict[str, Any]:
    docs_contract = copy.deepcopy(config.get("docs_contract") or {})
    docs_contract["strategy_docs"] = docs_contract.get("strategy_docs") or DEFAULT_DOCS
    docs_contract["require_sync"] = docs_contract.get("require_sync", True)
    config["docs_contract"] = docs_contract

    strategy_audit = copy.deepcopy(config.get("strategy_audit") or {})
    strategy_audit["enabled"] = strategy_audit.get("enabled", True)
    strategy_audit["change_id"] = strategy_audit.get("change_id", "runtime_sync_20260416")
    strategy_audit["summary"] = strategy_audit.get(
        "summary",
        "Synchronize runtime config, sample discovery, external output routing, and classification strategy audit.",
    )
    strategy_audit["rationale"] = strategy_audit.get(
        "rationale",
        "Reduce docs/code drift and make strategy changes traceable at runtime instead of leaving them implicit.",
    )
    strategy_audit["theoretical_benefit"] = strategy_audit.get(
        "theoretical_benefit",
        "Improves reproducibility, prevents silent output misplacement, and preserves calibration history for FP/FN review.",
    )
    strategy_audit["tests"] = strategy_audit.get("tests") or ["targeted unit tests", "sample-level dry run"]
    strategy_audit["docs"] = strategy_audit.get("docs") or docs_contract["strategy_docs"]
    config["strategy_audit"] = strategy_audit
    return config


def normalize_config(raw_config: Dict[str, Any], config_path: str | os.PathLike[str] | None = None) -> Dict[str, Any]:
    config_path = Path(config_path).resolve() if config_path else DEFAULT_CONFIG_PATH
    config = copy.deepcopy(raw_config or {})
    config["config_path"] = str(config_path)
    config["repo_root"] = str(REPO_ROOT)
    config = _normalize_out_dir(config, config_path)
    config = _normalize_strategy_contract(config)
    config["samples"] = _normalize_samples(config, config_path)
    return config


def load_config(config_path: str | os.PathLike[str] | None = None) -> Dict[str, Any]:
    # SCRNA_CONFIG_PATH is the new preferred env var; V10_CONFIG_PATH is kept
    # as a backward-compatible alias for existing scripts/operators.
    env_path = os.environ.get("SCRNA_CONFIG_PATH") or os.environ.get("V10_CONFIG_PATH")
    path = Path(env_path or config_path or DEFAULT_CONFIG_PATH)
    if not path.is_absolute():
        path = (REPO_ROOT / path).resolve()
    if not path.exists():
        raise FileNotFoundError(f"Configuration file not found at: {path}")
    return normalize_config(_load_yaml_with_extends(path), path)


def prepare_sample_dir(config: Dict[str, Any], sample_id: str) -> str:
    sample_dir = Path(config["out_dir"]) / sample_id
    sample_dir.mkdir(parents=True, exist_ok=True)
    for dirname in (
        config["output"]["processed_dirname"],
        config["output"]["reports_dirname"],
        config["output"]["metrics_dirname"],
    ):
        (sample_dir / dirname).mkdir(parents=True, exist_ok=True)
    return str(sample_dir)


def append_strategy_audit(
    config: Dict[str, Any],
    sample_id: str,
    module_name: str,
    stage: str,
    details: Dict[str, Any] | None = None,
) -> Dict[str, Any]:
    strategy_audit = config.get("strategy_audit", {})
    if not strategy_audit.get("enabled", True):
        return {}

    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    sample_audit_dir = Path(config["output"]["audit_dir"]) / sample_id
    sample_audit_dir.mkdir(parents=True, exist_ok=True)
    record = {
        "timestamp_utc": timestamp,
        "sample_id": sample_id,
        "module": module_name,
        "stage": stage,
        "change_id": strategy_audit.get("change_id"),
        "summary": strategy_audit.get("summary"),
        "rationale": strategy_audit.get("rationale"),
        "theoretical_benefit": strategy_audit.get("theoretical_benefit"),
        "tests": strategy_audit.get("tests", []),
        "docs": strategy_audit.get("docs", []),
        "details": details or {},
    }

    jsonl_path = sample_audit_dir / "strategy_change_audit.jsonl"
    with jsonl_path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, ensure_ascii=False) + "\n")

    markdown_path = sample_audit_dir / "strategy_change_audit.md"
    lines = [
        f"## {timestamp} | {module_name} | {stage}",
        f"- change_id: {record['change_id']}",
        f"- summary: {record['summary']}",
        f"- rationale: {record['rationale']}",
        f"- theoretical_benefit: {record['theoretical_benefit']}",
        f"- tests: {', '.join(record['tests']) if record['tests'] else 'pending'}",
        f"- docs: {', '.join(record['docs']) if record['docs'] else 'none'}",
    ]
    if details:
        for key, value in details.items():
            if isinstance(value, (list, tuple, set)):
                rendered = ", ".join(map(str, value))
            elif isinstance(value, dict):
                rendered = json.dumps(value, ensure_ascii=False, sort_keys=True)
            else:
                rendered = str(value)
            lines.append(f"- {key}: {rendered}")
    with markdown_path.open("a", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n\n")

    return record
