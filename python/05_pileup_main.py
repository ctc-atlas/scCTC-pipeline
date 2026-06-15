#!/usr/bin/env python3
"""CLI wrapper for cellsnp-lite pileup + Eagle2 phasing."""
from __future__ import annotations

import argparse
import importlib.util
import os
import sys
from pathlib import Path

from config_utils import load_config, prepare_sample_dir
from logger_utils import get_v10_logger, close_v10_logger


SC_ENV_BIN = Path("${HOME}/miniconda3/envs/sc_env/bin")
if SC_ENV_BIN.is_dir():
    os.environ["PATH"] = f"{SC_ENV_BIN}:{os.environ.get('PATH', '')}"


def import_mod(path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


pileup_mod = import_mod("python/01_pileup.py", "pileup_mod")


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run cellsnp-lite pileup + Eagle2 phasing for configured samples."
    )
    parser.add_argument(
        "--sample-id",
        default=None,
        metavar="SID",
        help="Only run pileup for this sample from the active config.",
    )
    return parser.parse_args()


def main() -> int:
    args = _parse_args()
    config = load_config()
    samples = config.get("samples", [])
    if args.sample_id:
        samples = [sample for sample in samples if sample.get("id") == args.sample_id]
        if not samples:
            print(f"[FATAL] sample-id '{args.sample_id}' not found in config", file=sys.stderr)
            return 2

    failed_samples = []
    for sample in samples:
        sid = sample["id"]
        sample_dir = prepare_sample_dir(config, sid)
        log = get_v10_logger(sid, "Pileup_PhaseC", sample_dir)
        result = None
        try:
            result = pileup_mod.run_pileup(sid, sample, config, log, sample_dir)
        except Exception as exc:
            log.error(f"[pileup] Unhandled error for {sid}: {exc}")
            print(f"[pileup] ERROR: {sid}: {exc}", file=sys.stderr)
            failed_samples.append(sid)
            continue
        finally:
            close_v10_logger(sid, "Pileup_PhaseC")
        if result:
            print(f"[pileup] DONE: {sid} -> {result}")
        else:
            print(f"[pileup] FAIL: {sid}", file=sys.stderr)
            failed_samples.append(sid)
    if failed_samples:
        print(
            f"[pileup] FATAL: {len(failed_samples)} sample(s) failed: {', '.join(failed_samples)}",
            file=sys.stderr,
        )
    return 1 if failed_samples else 0


if __name__ == "__main__":
    raise SystemExit(main())
