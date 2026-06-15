#!${HOME}/miniconda3/envs/sc_env/bin/python
"""Batch delayed-QC pileup/phasing runner.

Uses bridge/post-QC barcodes as the primary barcode source and reuses the
existing python/01_pileup.py implementation for cellsnp-lite + Eagle2 phasing.
"""

from __future__ import annotations

import argparse
import copy
import importlib.util
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
SC_ENV_BIN = Path("${HOME}/miniconda3/envs/sc_env/bin")
if SC_ENV_BIN.is_dir():
    os.environ["PATH"] = f"{SC_ENV_BIN}:{os.environ.get('PATH', '')}"
sys.path.insert(0, str(REPO_ROOT / "python"))

from config_utils import load_config, prepare_sample_dir  # noqa: E402
from logger_utils import get_v10_logger  # noqa: E402


def import_mod(path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


pileup_mod = import_mod(str(REPO_ROOT / "python" / "01_pileup.py"), "pileup_mod")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run delayed-QC-aware pileup/phasing for configured samples."
    )
    parser.add_argument(
        "--config",
        default=None,
        help="Config path (defaults to SCRNA_CONFIG_PATH/V10_CONFIG_PATH/configs/run_config.yaml).",
    )
    parser.add_argument(
        "--samples",
        default="",
        help="Comma-separated sample IDs. Default: all samples in config.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Delete existing pileup/ directory before rerunning each selected sample.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Only report readiness; do not execute pileup/phasing.",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="Number of samples to run in parallel. Default: 1.",
    )
    parser.add_argument(
        "--pileup-ncores",
        type=int,
        default=None,
        help="Override config pileup/phasing ncores per sample.",
    )
    return parser.parse_args()


def resolve_sample(sample: dict, config: dict) -> tuple[dict, str, Path, list[str]]:
    sample = copy.deepcopy(sample)
    sid = sample["id"]
    sample_dir = prepare_sample_dir(config, sid)
    bridge_bc = Path(sample_dir) / "bridge" / "barcodes.tsv.gz"
    bam_path = sample.get("bam_path", "")
    if not bam_path:
        default_bam_dir = Path(os.environ.get("SCRNA_SAMPLES_ROOT", "/path/to/scRNA-samples") + f"/{sid}/bam")
        bam_candidates = sorted(default_bam_dir.glob("*.bam"))
        bam_path = str(bam_candidates[0]) if bam_candidates else ""

    reasons: list[str] = []
    matrix_raw = sample.get("matrix_raw") or ""
    if not matrix_raw or not Path(matrix_raw).exists():
        candidate = Path(os.environ.get("SCRNA_SAMPLES_ROOT", "/path/to/scRNA-samples") + f"/{sid}/matrix/raw")
        if candidate.exists():
            sample["matrix_raw"] = str(candidate.resolve())
        else:
            reasons.append("no_raw")

    if not bam_path or not Path(bam_path).is_file() or Path(bam_path).stat().st_size == 0:
        reasons.append("no_bam")
    else:
        sample["bam_path"] = bam_path

    if not bridge_bc.exists() or bridge_bc.stat().st_size == 0:
        reasons.append("no_bridge")

    return sample, sample_dir, bridge_bc, reasons


def run_one(sample: dict, config: dict, force: bool) -> tuple[str, str]:
    sid = sample["id"]
    sample_dir = prepare_sample_dir(config, sid)
    pileup_dir = Path(sample_dir) / "pileup"
    if force and pileup_dir.exists():
        shutil.rmtree(pileup_dir)

    logger = get_v10_logger(sid, "Pileup_Phase", sample_dir)
    result = pileup_mod.run_pileup(sid, sample, config, logger, sample_dir)
    return sid, result or ""


def main() -> int:
    args = parse_args()
    config = load_config(args.config)
    if args.pileup_ncores is not None:
        config.setdefault("pileup", {})
        config["pileup"]["ncores"] = args.pileup_ncores

    selected = {sid.strip() for sid in args.samples.split(",") if sid.strip()}
    samples = config["samples"]
    if selected:
        samples = [s for s in samples if s["id"] in selected]

    if not samples:
        print("[FATAL] No samples selected.")
        return 2

    ready: list[tuple[dict, str, Path]] = []
    skipped = 0
    for sample in samples:
        resolved_sample, sample_dir, bridge_bc, reasons = resolve_sample(sample, config)
        sid = resolved_sample["id"]
        if reasons:
            print(f"[SKIP] {sid}: {';'.join(reasons)}")
            skipped += 1
            continue
        if args.dry_run:
            print(f"[READY] {sid}: bam={resolved_sample['bam_path']} bridge={bridge_bc}")
            continue
        ready.append((resolved_sample, sample_dir, bridge_bc))

    if args.dry_run:
        print(f"[SUMMARY] done={len(samples) - skipped} skipped={skipped} failed=0")
        return 0

    print(
        f"[PLAN] launching {len(ready)} samples with jobs={args.jobs} "
        f"and pileup_ncores={config.get('pileup', {}).get('ncores', 8)}"
    )

    ok = 0
    failed = 0
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        future_map = {
            pool.submit(run_one, sample, config, args.force): sample["id"]
            for sample, _sample_dir, _bridge_bc in ready
        }
        for future in as_completed(future_map):
            sid = future_map[future]
            try:
                _sid, result = future.result()
            except Exception as exc:  # pragma: no cover - safety net for long runs
                print(f"[FAIL] {sid}: {exc}")
                failed += 1
                continue
            if result:
                print(f"[DONE] {sid}: {result}")
                ok += 1
            else:
                print(f"[FAIL] {sid}")
                failed += 1

    print(f"[SUMMARY] done={ok} skipped={skipped} failed={failed}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
