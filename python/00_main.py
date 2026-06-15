import argparse
import os
import importlib.util
import sys
from pathlib import Path
from logger_utils import get_v10_logger, close_v10_logger
from config_utils import load_config, prepare_sample_dir, append_strategy_audit

PYTHON_DIR = Path(__file__).resolve().parent


def import_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


qc_mod = import_mod(PYTHON_DIR / "01_qc_ambient.py", "qc_amb")
dbl_mod = import_mod(PYTHON_DIR / "02_doublet_rescue.py", "dbl_resc")
norm_mod = import_mod(PYTHON_DIR / "03_normalization.py", "norm_dim")
wbc_sim_mod = import_mod(PYTHON_DIR / "03b_wbc_similarity.py", "wbc_sim")
bridge_mod = import_mod(PYTHON_DIR / "04_bridge.py", "bridge")


def _score_wbc_similarity_safe(adata, config, v10_log, sample_dir):
    """Step 6a：Phase 0 WBC similarity 打分（shadow）。失败只记日志，绝不中断
    Phase 0 —— 与 R/06 检测器块同样的 shadow 容错语义。"""
    try:
        return wbc_sim_mod.score_wbc_similarity(adata, config, v10_log, sample_dir)
    except Exception as e:  # noqa: BLE001 — shadow 步骤，任何失败都不应中断主流程
        v10_log.warning(f"[03b] WBC similarity 打分失败（非致命，shadow no-op）: {e}")
        return adata


def run_pipeline(sample_info, config):
    sid = sample_info['id']
    sample_dir = prepare_sample_dir(config, sid)
    v10_log = get_v10_logger(sid, "Python_Phase0", sample_dir)
    append_strategy_audit(
        config,
        sid,
        "Python_Phase0",
        "phase0_start",
        details={
            "phase_mode": "unified",
            "sample_source": sample_info.get("sample_source", "explicit_config"),
            "matrix_dir": sample_info.get("matrix_dir"),
            "out_dir": config.get("out_dir"),
            "runtime_notes": config.get("runtime_notes", []),
        },
    )

    adata = qc_mod.run_cellbender_or_fallback(sid, sample_info, config, v10_log, sample_dir)
    adata = dbl_mod.doublet_rescue(adata, config, v10_log)
    adata = norm_mod.normalize_and_dimred(adata, config, v10_log)
    adata = _score_wbc_similarity_safe(adata, config, v10_log, sample_dir)
    bridge_mod.write_bridge(sid, adata, config, v10_log, sample_dir)
    append_strategy_audit(
        config,
        sid,
        "Python_Phase0",
        "phase0_complete",
        details={
            "phase_mode": "unified",
            "retained_cells": int(adata.n_obs),
            "retained_genes": int(adata.n_vars),
        },
    )


def run_cellbender_pipeline(sample_info, config):
    sid = sample_info['id']
    sample_dir = prepare_sample_dir(config, sid)
    v10_log = get_v10_logger(sid, "CellBender_PhaseA", sample_dir)
    h5_path = qc_mod.run_cellbender_only(sid, sample_info, config, v10_log, sample_dir)
    if h5_path:
        v10_log.info(f"[PhaseA] CellBender 完成: {h5_path}")
    else:
        v10_log.error("[PhaseA] CellBender 失败，无 filtered h5 产出。")
    return h5_path


def run_qc_pipeline(sample_info, config):
    sid = sample_info['id']
    sample_dir = prepare_sample_dir(config, sid)
    v10_log = get_v10_logger(sid, "QC_PhaseB1", sample_dir)
    append_strategy_audit(
        config, sid, "QC_PhaseB1", "qc_start",
        details={
            "phase_mode": "split",
            "matrix_dir": sample_info.get("matrix_dir"),
            "out_dir": config.get("out_dir"),
        },
    )
    adata = qc_mod.run_qc_from_h5(sid, sample_info, config, v10_log, sample_dir)
    adata = dbl_mod.doublet_rescue(adata, config, v10_log)
    adata = norm_mod.normalize_and_dimred(adata, config, v10_log)
    adata = _score_wbc_similarity_safe(adata, config, v10_log, sample_dir)
    bridge_mod.write_bridge(sid, adata, config, v10_log, sample_dir)
    append_strategy_audit(
        config, sid, "QC_PhaseB1", "qc_complete",
        details={
            "phase_mode": "split",
            "retained_cells": int(adata.n_obs),
            "retained_genes": int(adata.n_vars),
        },
    )


def _parse_args():
    parser = argparse.ArgumentParser(description="scRNA-seq Python Phase 0 pipeline")
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--cellbender-only",
        action="store_true",
        help="Phase A: 仅运行 CellBender，写出 filtered h5，不做 QC（供 run_preprocess.sh 调用）",
    )
    group.add_argument(
        "--qc-only",
        action="store_true",
        help="Phase B1: 跳过 CellBender，从已有 h5 运行 QC → doublet → bridge（供 run_qc_pileup.sh 调用）",
    )
    parser.add_argument(
        "--sample-id",
        default=None,
        metavar="SID",
        help="只处理 config 中该 ID 的样本（省去生成 temp YAML 的需要）",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = _parse_args()
    conf = load_config()
    samples = conf['samples']
    if args.sample_id:
        samples = [s for s in samples if s['id'] == args.sample_id]
        if not samples:
            print(f"[FATAL] sample-id '{args.sample_id}' 在 config 中未找到", file=sys.stderr)
            sys.exit(1)
    failures = []
    for s in samples:
        sid = s.get("id", "<unknown>")
        try:
            if args.cellbender_only:
                run_cellbender_pipeline(s, conf)
            elif args.qc_only:
                run_qc_pipeline(s, conf)
            else:
                run_pipeline(s, conf)
        except Exception as exc:
            failures.append(sid)
            sample_dir = prepare_sample_dir(conf, sid)
            v10_log = get_v10_logger(sid, "Python_Phase0", sample_dir)
            v10_log.error(f"Unhandled Python Phase 0 error for {sid}: {exc}")
            print(f"[ERROR] {sid}: {exc}", file=sys.stderr)
        finally:
            close_v10_logger(sid)
    if failures:
        print(f"[FATAL] Python Phase 0 failed for {len(failures)} sample(s): {', '.join(failures)}", file=sys.stderr)
        sys.exit(1)
