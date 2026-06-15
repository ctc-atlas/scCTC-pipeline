"""
cohorts.py — 参考队列（31 纯健康 WBC）与 spike-in 名单（含细胞系 / 平台 / 芯片）。

两个名单都源自 configs/wbc_similarity_training_samples.yaml：
  - training_samples.{wbc,rm}  → 参考供体（明确零 spike-in、零患者 → 泄漏检查天然满足）
  - excluded.spike_in_{wbc,rm} → spike-in 样本

细胞系 / 平台标签：该 yaml 把细胞系写在行内注释里（safe_load 读不到），平台未记录。
因此在 SPIKEIN_TABLE 显式编码，便于审计；platform/chip 标 'unknown' 的需对照
configs/sample_manifest.csv / run_config_all_samples_*.yaml 再确认，跨平台臂会自动跳过 unknown。
"""
from __future__ import annotations

import os
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[3]
REF_COHORT_YAML = REPO_ROOT / "configs" / "wbc_similarity_training_samples.yaml"

# spike-in 样本 → (cell_line, platform, chip)。
# 来源：wbc_similarity_training_samples.yaml 行内注释 + configs/sample_manifest.csv 平台列。
# platform ∈ {droplet, microwell, unknown}；unknown 不进跨平台臂。
SPIKEIN_TABLE = {
    "WBC-20250616-1":     ("SW620",       "droplet",  "S5"),
    "WBC-20250725-1":     ("HeLa",        "droplet",  "S5"),
    "WBC-20250725-2":     ("HeLa",        "droplet",  "S5"),
    "WBC-20250724-1":     ("HeLa",        "microwell","S5"),        # = manifest sc-WBC1-S5+hela-20250724（Singleron/新格元）；run_config 全快照 platform=microwell
    "WBC-20251014-1":     ("A549",        "droplet",  "Q115"),
    "WBC-20251202-1":     ("SK-BR-3",     "droplet",  "unknown"),
    "WBC-20251202-2":     ("SK-BR-3",     "droplet",  "unknown"),
    "WBC-20251203-2":     ("MDA-MB-231",  "droplet",  "unknown"),
    "WBC-20251204-2":     ("MDA-MB-231",  "droplet",  "unknown"),
    "WBC-20251215-H1-2":  ("MDA-MB-231",  "droplet",  "Q115-V5"),
    "WBC-20251215-H2-2":  ("MDA-MB-231",  "droplet",  "Q115-V5"),
    "RM260325-1":         ("Unknown_line", "droplet",  "Q115-V5"),
    "RM260325-2":         ("Unknown_line", "microwell","unknown"),
    "RM260402-1":         ("Unknown_line", "droplet",  "Q115-V5"),
    "RM260402-2":         ("Unknown_line", "microwell","unknown"),
    "RM260402-3":         ("Unknown_line", "droplet",  "Q115-V5"),
    "RM260402-4":         ("Unknown_line", "microwell","unknown"),
}


def _load_yaml(path=REF_COHORT_YAML):
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def reference_donors(yaml_path=REF_COHORT_YAML):
    """返回参考供体列表 [{id, chip, source}]。source ∈ {wbc, rm}。"""
    man = _load_yaml(yaml_path)
    ts = man.get("training_samples", {})
    out = []
    for src in ("wbc", "rm"):
        for s in ts.get(src, []):
            out.append({"id": s["id"], "chip": s.get("chip", "unknown"), "source": src})
    return out


def spikein_samples():
    """返回 spike-in 列表 [{id, cell_line, platform, chip}]。"""
    return [
        {"id": sid, "cell_line": cl, "platform": plat, "chip": chip}
        for sid, (cl, plat, chip) in SPIKEIN_TABLE.items()
    ]


def assert_no_leakage(yaml_path=REF_COHORT_YAML):
    """断言参考供体里没有任何 spike-in 样本（防细胞系细胞泄漏进参考）。"""
    ref_ids = {d["id"] for d in reference_donors(yaml_path)}
    spike_ids = set(SPIKEIN_TABLE)
    # yaml 自带的 excluded 名单也并入检查
    man = _load_yaml(yaml_path)
    exc = man.get("excluded", {}) or {}
    for key in ("spike_in_wbc", "spike_in_rm"):
        spike_ids.update(exc.get(key, []) or [])
    leak = ref_ids & spike_ids
    if leak:
        raise AssertionError(f"参考队列泄漏：以下 spike-in 出现在参考供体中 → {sorted(leak)}")
    return True


def filter_on_disk(samples, results_root, need=("bridge", "processed")):
    """只保留磁盘上确实有产物的样本（need 为需存在的子目录）。samples 为 dict 列表，含 'id'。"""
    root = Path(results_root)
    kept, missing = [], []
    for s in samples:
        sdir = root / s["id"]
        if all((sdir / sub).is_dir() for sub in need):
            kept.append(s)
        else:
            missing.append(s["id"])
    return kept, missing
