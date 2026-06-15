#!/usr/bin/env python
"""
run_validation.py — scVI/scANVI spike-in 验证 harness 编排入口（只读，写隔离目录）。

流程：泄漏检查 → 建良性参考（31 健康 WBC，PanLeuko_Class 打标签）→ 逐 spike-in 样本
读 counts/元数据 → 共识真值 → backend 打分 → 指标 → 写 <results_root>/_probes/...。

用法见 README.md。backend ∈ {scanvi(真), celltypist(smoke), stub(自检)}。
"""
from __future__ import annotations

import argparse
import sys
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohorts          # noqa: E402
import data as dio      # noqa: E402
import ground_truth as gt   # noqa: E402
import metrics as M     # noqa: E402
from scorers import get_scorer, LABEL_KEY, UNLABELED  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[3]


# --------------------------------------------------------------------------
# 参考供体平台解析：从 run_config 的 samples[].platform 取（canonical id 为键）。
# sample_manifest.csv 的 ID 与 canonical 对不齐（曾导致全 unknown），故改用 run config。
# 先用 training yaml 的 source_config，再用其余 all-samples 快照填补缺口。
# --------------------------------------------------------------------------
def _platform_lookup():
    candidates = []
    try:
        man = yaml.safe_load(open(cohorts.REF_COHORT_YAML, encoding="utf-8"))
        src = man.get("source_config")
        if src:
            candidates.append(REPO_ROOT / src if not Path(src).is_absolute() else Path(src))
    except Exception:
        pass
    candidates += sorted((REPO_ROOT / "configs").glob("run_config_all_samples_*.yaml"),
                         reverse=True)
    out = {}
    for cfg in candidates:
        if not Path(cfg).exists():
            continue
        try:
            d = yaml.safe_load(open(cfg, encoding="utf-8"))
        except Exception:
            continue
        for s in (d.get("samples") or []):
            if isinstance(s, dict) and s.get("id") and s["id"] not in out:
                plat = str(s.get("platform", "unknown"))
                out[s["id"]] = plat if plat in ("droplet", "microwell") else "unknown"
    return out


def resolve_platform(sid, lut):
    return lut.get(sid, "unknown")


# --------------------------------------------------------------------------
# 建参考
# --------------------------------------------------------------------------
def build_reference(donors, results_root, subsample_per_donor=1500, log=print):
    """读 donors（[{id,chip,...}]）→ 拼成带 cell_type/donor 的参考 AnnData（counts）。"""
    lut = _platform_lookup()
    parts = []
    for d in donors:
        sid = d["id"]
        try:
            adata = dio.read_counts(sid, results_root)
        except Exception as e:
            log(f"[ref] 跳过 {sid}（读 counts 失败：{e}）")
            continue
        adata = dio.attach_metadata(adata, sid, results_root)
        pan = adata.obs.get("PanLeuko_Class")
        if pan is None:
            log(f"[ref] 跳过 {sid}（无 PanLeuko_Class）")
            continue
        ct = pan.astype(str).str.replace("^Ref_", "", regex=True)
        ct = ct.where(pan.astype(str).str.startswith("Ref_"), UNLABELED)
        ct = ct.replace({"Observation": UNLABELED, "nan": UNLABELED, "": UNLABELED})
        adata.obs[LABEL_KEY] = ct.values
        adata.obs["donor"] = sid
        adata.obs["platform"] = resolve_platform(sid, lut)
        adata.obs["chip"] = d.get("chip", "unknown")
        if subsample_per_donor and adata.n_obs > subsample_per_donor:
            import scanpy as sc
            sc.pp.subsample(adata, n_obs=subsample_per_donor, random_state=0)
        parts.append(adata)
        log(f"[ref] {sid}: {adata.n_obs} cells, "
            f"labeled={(adata.obs[LABEL_KEY] != UNLABELED).sum()}, "
            f"platform={adata.obs['platform'].iloc[0]}")
    if not parts:
        raise RuntimeError("无可用参考供体")
    ref = ad.concat(parts, join="inner", label="batch_donor", index_unique="-")
    ref.layers["counts"] = ref.X.copy()
    log(f"[ref] 合并参考：{ref.n_obs} cells × {ref.n_vars} genes, "
        f"labeled={(ref.obs[LABEL_KEY] != UNLABELED).sum()}, "
        f"类别={sorted(set(ref.obs[LABEL_KEY]) - {UNLABELED})}")
    return ref


def _subset_platform(ref, platform):
    sub = ref[ref.obs["platform"] == platform].copy()
    return sub


# --------------------------------------------------------------------------
# 主流程
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="scVI/scANVI spike-in 验证 harness")
    ap.add_argument("--backend", choices=["scanvi", "celltypist", "stub"], default="stub")
    ap.add_argument("--results-root", default=dio.DEFAULT_RESULTS_ROOT)
    ap.add_argument("--out-dir", default=None, help="默认 <results_root>/_probes/scvi_spikein_validation_<ts>")
    ap.add_argument("--samples", nargs="*", default=None, help="只跑这些 spike-in 样本（默认全部在盘的）")
    ap.add_argument("--ref-mode", choices=["pooled", "per_platform"], default="pooled")
    ap.add_argument("--cross-platform", action="store_true", help="启用跨平台臂（Q2 压力测试）")
    ap.add_argument("--subsample-per-donor", type=int, default=1500)
    ap.add_argument("--ref-donors-limit", type=int, default=None, help="只用前 N 个参考供体（调试/加速）")
    ap.add_argument("--max-epochs", type=int, default=200)
    ap.add_argument("--balance-knn", action="store_true",
                    help="#2 机制检验：kNN 参考池按 cell_type 平衡（模型不重训），检验 B/T 过度 flag 是否成分偏置")
    args = ap.parse_args()

    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_dir = Path(args.out_dir) if args.out_dir else \
        Path(args.results_root) / "_probes" / f"scvi_spikein_validation_{run_id}"

    def log(m):
        print(m, flush=True)

    # 0) 泄漏检查
    cohorts.assert_no_leakage()
    log("[ok] 泄漏检查通过：参考队列无 spike-in")

    # 1) 参考供体（在盘过滤）
    donors = cohorts.reference_donors()
    if args.ref_donors_limit:
        donors = donors[: args.ref_donors_limit]
    donors, miss_d = cohorts.filter_on_disk(donors, args.results_root, need=("bridge", "processed"))
    if miss_d:
        log(f"[ref] 缺产物跳过 {len(miss_d)}: {miss_d}")

    # 2) spike-in 样本（在盘过滤；可 --samples 子集）
    spikes = cohorts.spikein_samples()
    if args.samples:
        spikes = [s for s in spikes if s["id"] in set(args.samples)]
    spikes, miss_s = cohorts.filter_on_disk(spikes, args.results_root, need=("bridge", "processed"))
    if miss_s:
        log(f"[spike] 缺产物跳过 {len(miss_s)}: {miss_s}")
    if not spikes:
        log("[err] 无可用 spike-in 样本，退出")
        sys.exit(1)

    # 3) 建参考（按模式）
    ref_full = build_reference(donors, args.results_root,
                               subsample_per_donor=args.subsample_per_donor, log=log)

    def fit_scorer(ref_adata):
        sc_ = get_scorer(args.backend, max_epochs_ref=args.max_epochs,
                         balance_knn=args.balance_knn) \
            if args.backend == "scanvi" else get_scorer(args.backend)
        sc_.fit(ref_adata)
        return sc_

    scorer_pooled = fit_scorer(ref_full)
    scorer_by_plat = {}
    if args.ref_mode == "per_platform":
        for plat in ("droplet", "microwell"):
            sub = _subset_platform(ref_full, plat)
            n_lab = int((sub.obs[LABEL_KEY] != UNLABELED).sum()) if sub.n_obs else 0
            if sub.n_obs >= 200 and n_lab >= 50:
                log(f"[ref] per_platform={plat}: {sub.n_obs} cells → fit")
                scorer_by_plat[plat] = fit_scorer(sub)
            else:
                log(f"[ref] per_platform={plat}: 供体不足（cells={sub.n_obs}, labeled={n_lab}）→ 回退 pooled")

    # 4) 逐样本：真值 + 打分 + 指标
    per_cell, per_sample, by_subtype, gt_diag, cross_rows = [], [], [], [], []
    for s in spikes:
        sid = s["id"]
        log(f"\n[spike] === {sid} ({s['cell_line']}, {s['platform']}) ===")
        adata = dio.read_counts(sid, args.results_root)
        adata = dio.attach_metadata(adata, sid, args.results_root)
        gt_df, diag = gt.label_sample(adata)
        diag["sample_id"] = sid
        diag["benign_subtypes"] = str(diag.get("benign_subtypes"))
        gt_diag.append(diag)
        log(f"[gt] spike_in={diag['n_spike_in']}, benign_wbc={diag['n_benign_wbc']}, "
            f"ambiguous={diag['n_ambiguous']}, spike∧CNV={diag['n_spike_in_with_cnv']}")
        if diag["n_benign_wbc"] < 20 or diag["n_spike_in"] < 5:
            log("[gt] WARN 真值样本量偏低，该样本指标仅供参考")

        # 同平台优先
        scorer = scorer_by_plat.get(s["platform"], scorer_pooled) \
            if args.ref_mode == "per_platform" else scorer_pooled
        score_df = scorer.score(adata)

        # 把 QC（total_counts）并进 gt 供低 RNA 尾
        if "total_counts" in adata.obs:
            gt_df = gt_df.join(adata.obs[["total_counts"]])
        row, by_sub, pc = M.per_sample_metrics(sid, s, gt_df, score_df)
        per_sample.append(row)
        by_subtype.extend(by_sub)
        per_cell.append(pc.assign(backend=args.backend))

        # 跨平台臂：用「另一平台」参考打分良性 FP
        if args.cross_platform and args.ref_mode == "per_platform" and s["platform"] in ("droplet", "microwell"):
            other = "microwell" if s["platform"] == "droplet" else "droplet"
            if other in scorer_by_plat:
                sd2 = scorer_by_plat[other].score(adata)
                r2, _, _ = M.per_sample_metrics(sid, s, gt_df, sd2)
                cross_rows.append({
                    "sample_id": sid, "query_platform": s["platform"], "ref_platform": other,
                    "within_auc_cnvOnly": row["auc_uncertainty_cnvOnly"],
                    "cross_auc_cnvOnly": r2["auc_uncertainty_cnvOnly"],
                    "within_auc": row["auc_uncertainty"],
                    "cross_auc": r2["auc_uncertainty"],
                    "within_recall": row["recall_spike_in"],
                    "cross_recall": r2["recall_spike_in"],
                })

    manifest = {
        "run_id": run_id, "backend": args.backend, "ref_mode": args.ref_mode,
        "cross_platform": args.cross_platform,
        "n_ref_donors": len(donors), "n_spike_in_samples": len(spikes),
        "results_root": str(args.results_root),
        "spike_in_samples": [s["id"] for s in spikes],
        "subsample_per_donor": args.subsample_per_donor,
        "balance_knn": bool(args.balance_knn),
        "note": ("non-go/no-go" if args.backend != "scanvi" else "go/no-go(scanvi)"),
    }
    out = M.write_outputs(out_dir, args.backend, per_cell, per_sample, by_subtype,
                          M.cross_platform_arm(cross_rows), gt_diag, manifest)
    log(f"\n[done] 输出 → {out}")
    log(f"[done] 摘要 → {out / 'summary.md'}")


if __name__ == "__main__":
    main()
