#!${HOME}/miniconda3/envs/sc_env/bin/python
"""manifest_to_config.py — 从 sample_data_map.tsv 生成 YAML config。

替代硬编码的 scripts/gen_full_config.py，支持按 batch / status 过滤，
输出使用 extends: configs/run_config.yaml 继承全局阈值与基因集。

用法:
  # 生成批次专属 YAML（Phase C 并行用）
  python scripts/manifest_to_config.py --batch 2026wk18 \\
      --output configs/batch_2026wk18.yaml

  # 追加到全量 config（去重，不覆盖已有样本）
  python scripts/manifest_to_config.py --batch 2026wk18 --append

  # 只处理 status=new 的样本
  python scripts/manifest_to_config.py --status new --append

  # 全量重建（替代 gen_full_config.py）
  python scripts/manifest_to_config.py --all \\
      --output configs/run_config_full.yaml
"""
from __future__ import annotations
import os

import argparse
import csv
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml


REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_TSV = Path(os.environ.get("SCRNA_SAMPLES_ROOT", "/path/to/scRNA-samples") + "/sample_data_map.tsv")
DEFAULT_OUTPUT = REPO_ROOT / "configs" / "run_config_full.yaml"
BASE_CONFIG = str(REPO_ROOT / "configs" / "run_config.yaml")
OUT_DIR = os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
sys.path.insert(0, str(REPO_ROOT / "python"))
from config_utils import _infer_tumor_type

PLATFORM_ALIASES = {
    "droplet": "droplet", "dapu": "droplet", "10x": "droplet",
    "microwell": "microwell", "xingeyuan": "microwell", "singleron": "microwell",
    # GEXSCOPE-V3 必须保留为独立 platform 值——run_preprocess.sh 用它走
    # adapter-anchored STARsolo 分支 (ACGATG/CATAGT linker)。曾经被错误
    # 拍平为 "microwell"，导致 V3 样本走 V2 参数, valid_bc≈0.3%.
    "xingeyuan_v3": "xingeyuan_v3",
}


def _normalize_platform(raw: str) -> str:
    key = (raw or "").strip().lower()
    return PLATFORM_ALIASES.get(key, key or "unknown")


def _tsv_row_to_sample(row: dict) -> dict:
    sid = row.get("SID", "").strip()
    platform = _normalize_platform(row.get("platform", ""))
    matrix_filtered = row.get("matrix_filtered", "").strip()
    matrix_raw = row.get("matrix_raw", "").strip()
    bam_source = row.get("bam_source", "").strip()
    disease = row.get("disease", "").strip()
    sample_class = row.get("sample_class", "").strip()
    rm_id = row.get("rm_id", "").strip()

    is_spike = "spike" in sample_class.lower()
    is_patient = sample_class == "patient"
    target_tumor_type = _infer_tumor_type(disease, is_spike)
    patient_id = f"{'PT' if is_patient else 'HD'}_{rm_id or sid}"

    matrix_dir = matrix_filtered or matrix_raw
    if not matrix_dir:
        return {}

    entry: dict = {"id": sid, "platform": platform}
    entry["matrix_dir"] = matrix_dir
    if matrix_raw and matrix_raw != matrix_dir:
        entry["matrix_raw"] = matrix_raw
    if bam_source:
        entry["bam_path"] = bam_source
    entry["disease"] = disease or "Unknown"
    entry["target_tumor_type"] = target_tumor_type
    entry["patient_id"] = patient_id
    if sample_class:
        entry["sample_class"] = sample_class
    return entry


def read_manifest(tsv_path: Path, batch: str | None, status: str | None) -> list[dict]:
    if not tsv_path.exists():
        print(f"[FATAL] Manifest not found: {tsv_path}", file=sys.stderr)
        sys.exit(2)

    rows = []
    with open(tsv_path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sid = row.get("SID", "").strip()
            if not sid:
                continue
            if batch is not None and row.get("batch", "").strip() != batch:
                continue
            if status is not None and row.get("status", "").strip() != status:
                continue
            rows.append(row)
    return rows


def validate_paths(samples: list[dict]) -> list[str]:
    missing = []
    for s in samples:
        md = s.get("matrix_dir", "")
        if md and not Path(md).is_dir():
            missing.append(f"  {s['id']}: matrix_dir={md}")
    return missing


def backup_existing(output: Path) -> None:
    if output.exists():
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        bak = output.with_suffix(f".yaml.bak.{ts}")
        shutil.copy2(output, bak)
        print(f"[BACKUP] {output.name} → {bak.name}")


def write_yaml(samples: list[dict], output: Path, use_extends: bool) -> None:
    if use_extends:
        cfg: dict = {
            "extends": BASE_CONFIG,
            "out_dir": OUT_DIR,
            "pipeline_flags": {
                "run_pileup_before_r": True,
            },
            "samples": samples,
        }
    else:
        base_path = REPO_ROOT / BASE_CONFIG
        with open(base_path) as f:
            cfg = yaml.safe_load(f) or {}
        cfg["samples"] = samples
        cfg["out_dir"] = OUT_DIR
        cfg.setdefault("pipeline_flags", {})["run_pileup_before_r"] = True

    with open(output, "w") as f:
        yaml.dump(cfg, f, default_flow_style=False, allow_unicode=True,
                  sort_keys=False, width=120)


def append_to_existing(new_samples: list[dict], output: Path) -> tuple[int, int]:
    existing_sids: set[str] = set()
    existing_samples: list[dict] = []

    if output.exists():
        with open(output) as f:
            cfg = yaml.safe_load(f) or {}
        existing_samples = cfg.get("samples") or []
        existing_sids = {s.get("id", "") for s in existing_samples}
    else:
        base_path = REPO_ROOT / BASE_CONFIG
        with open(base_path) as f:
            cfg = yaml.safe_load(f) or {}
        cfg["out_dir"] = OUT_DIR

    added = 0
    skipped = 0
    for s in new_samples:
        if s["id"] in existing_sids:
            print(f"[SKIP] {s['id']} already in config, skipping (use --all to rebuild)")
            skipped += 1
        else:
            existing_samples.append(s)
            added += 1

    cfg.setdefault("pipeline_flags", {})["run_pileup_before_r"] = True
    cfg["samples"] = existing_samples
    with open(output, "w") as f:
        yaml.dump(cfg, f, default_flow_style=False, allow_unicode=True,
                  sort_keys=False, width=120)

    return added, skipped


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="从 sample_data_map.tsv 生成 YAML config")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--batch", metavar="TAG", help="只处理该批次的样本（如 2026wk18）")
    mode.add_argument("--status", metavar="STATUS", help="只处理该状态的样本（如 new）")
    mode.add_argument("--all", action="store_true", dest="all_samples",
                      help="处理所有样本（全量重建，替代 gen_full_config.py）")
    p.add_argument("--append", action="store_true",
                   help="追加模式：新样本追加到现有 config，重复 SID 跳过")
    p.add_argument("--output", type=Path, default=None,
                   help=f"输出路径（默认 {DEFAULT_OUTPUT}）")
    p.add_argument("--manifest", type=Path, default=MANIFEST_TSV,
                   help=f"sample_data_map.tsv 路径（默认 {MANIFEST_TSV}）")
    p.add_argument("--dry-run", action="store_true",
                   help="只打印会生成的样本，不写文件")
    return p.parse_args()


def main() -> int:
    args = parse_args()

    batch = args.batch if args.batch else None
    status = args.status if args.status else None
    output = args.output or DEFAULT_OUTPUT

    rows = read_manifest(args.manifest, batch, status)
    if not rows:
        filter_desc = f"batch={batch}" if batch else f"status={status}" if status else "all"
        print(f"[WARN] Manifest 中没有匹配 {filter_desc} 的样本。检查 batch/status 字段。")
        return 1

    all_entries = [_tsv_row_to_sample(r) for r in rows]
    samples = [s for s in all_entries if s]
    skipped_no_matrix = len(all_entries) - len(samples)
    if skipped_no_matrix:
        print(f"[WARN] {skipped_no_matrix} 个样本无 matrix 路径（TSV 中 matrix_filtered 和 matrix_raw 均为空），已跳过。")

    print(f"[INFO] 匹配样本: {len(samples)} 个")
    for s in samples:
        print(f"  {s['id']}  platform={s['platform']}  tumor={s['target_tumor_type']}")

    if args.dry_run:
        print("[DRY-RUN] 不写文件。")
        return 0

    missing = validate_paths(samples)
    if missing:
        print(f"[WARN] {len(missing)} 个样本的 matrix_dir 路径不存在:")
        for m in missing:
            print(m)

    backup_existing(output)
    output.parent.mkdir(parents=True, exist_ok=True)

    if args.append:
        added, skipped = append_to_existing(samples, output)
        print(f"[DONE] 追加完成: +{added} 个新样本，{skipped} 个已跳过 → {output}")
    else:
        use_extends = not args.all_samples
        write_yaml(samples, output, use_extends=use_extends)
        print(f"[DONE] 写入 {len(samples)} 个样本 → {output}")

    if missing:
        print(f"[WARN] 上述 {len(missing)} 个路径缺失，请确认数据是否已挂载。")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
