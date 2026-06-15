#!/usr/bin/env python
"""
diag_balance_knn_paired.py — #2 的严格单因子（配对）检验：full vs balanced kNN 池。

回应 review 001-codex 的 BLOCKING 2：先前 full/balanced 对比用的是两次**独立** scanvi
跑（各自训了 SCVI），无法把 per-sample 波动归因于 kNN 池本身 vs 模型差异。本诊断在
**同一训练模型、同一 query latent** 下，只切换 kNN 参考池（full vs 按 cell_type 平衡），
做配对对比 —— 这是干净的单因子隔离。

每平台：build_reference → 训 SCVI 一次 → ref_lat + cell_type → 拟合 nn_full / nn_bal；
对每个 well-powered 样本：冻结编码 q_lat 一次 → dist_full / dist_bal → 复用 ground_truth +
metrics 算 recall@5%FP / AUC(CNV+) / 按亚型良性 FP，full vs bal 配对成表。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[2]))  # repo root（run_validation 需要）
import cohorts          # noqa: E402
import data as dio      # noqa: E402
import ground_truth as gt   # noqa: E402
import metrics as M     # noqa: E402

RESULTS_ROOT = dio.DEFAULT_RESULTS_ROOT
N_HVG, N_LATENT, K_NN, MAX_EPOCHS, SEED = 2000, 30, 15, 150, 0
KNN_CAP_MULT, KNN_MIN_PER_TYPE = 10, 50
SUBSAMPLE_PER_DONOR = 800

# well-powered（CNV+ 多）样本，按平台
SAMPLES = {
    "droplet":   ["WBC-20251014-1", "RM260402-1", "RM260402-3", "RM260325-1", "WBC-20250616-1"],
    "microwell": ["RM260325-2", "RM260402-2", "RM260402-4", "WBC-20250724-1"],
}


def _balanced_idx(labels, k_nn, cap_mult, min_per_type, seed):
    cap = max(min_per_type, cap_mult * k_nn)
    rng = np.random.default_rng(seed)
    keep = []
    for t in np.unique(labels):
        idx = np.where(labels == t)[0]
        if idx.size > cap:
            idx = rng.choice(idx, cap, replace=False)
        keep.append(idx)
    return np.sort(np.concatenate(keep))


def main():
    import scvi
    import scanpy as sc
    from sklearn.neighbors import NearestNeighbors
    from run_validation import build_reference, _subset_platform  # noqa: E402

    scvi.settings.seed = SEED
    donors = cohorts.reference_donors()
    donors, _ = cohorts.filter_on_disk(donors, RESULTS_ROOT, need=("bridge", "processed"))
    ref_full = build_reference(donors, RESULTS_ROOT, subsample_per_donor=SUBSAMPLE_PER_DONOR,
                               log=lambda m: None)

    rows = []
    for platform, sids in SAMPLES.items():
        ref = _subset_platform(ref_full, platform)
        if ref.n_obs < 200:
            print(f"[{platform}] 参考不足，跳过"); continue
        ref.X = ref.layers["counts"].copy()
        sc.pp.highly_variable_genes(ref, n_top_genes=N_HVG, flavor="seurat_v3", subset=True)
        scvi.model.SCVI.setup_anndata(ref, layer="counts")
        vae = scvi.model.SCVI(ref, n_latent=N_LATENT)
        vae.train(max_epochs=MAX_EPOCHS)               # 训练一次（两池共用）
        ref_lat = vae.get_latent_representation()
        labels = ref.obs["cell_type"].astype(str).to_numpy()
        nn_full = NearestNeighbors(n_neighbors=K_NN).fit(ref_lat)
        bidx = _balanced_idx(labels, K_NN, KNN_CAP_MULT, KNN_MIN_PER_TYPE, SEED)
        nn_bal = NearestNeighbors(n_neighbors=K_NN).fit(ref_lat[bidx])
        print(f"[{platform}] ref {ref.n_obs} cells；full 池 {ref_lat.shape[0]} / bal 池 {bidx.size}")

        for sid in sids:
            try:
                q = dio.read_counts(sid, RESULTS_ROOT)
            except Exception as e:
                print(f"  {sid}: 读取失败 {e}"); continue
            q = dio.attach_metadata(q, sid, RESULTS_ROOT)
            gt_df, _ = gt.label_sample(q)
            if "total_counts" in q.obs:
                gt_df = gt_df.join(q.obs[["total_counts"]])
            qq = q.copy(); qq.X = qq.layers["counts"].copy()
            qq.obs["cell_type"] = "Unknown"
            scvi.model.SCVI.prepare_query_anndata(qq, vae)
            q_lat = vae.get_latent_representation(qq)   # 编码一次，两池共用
            for tag, nn in (("full", nn_full), ("bal", nn_bal)):
                dist = nn.kneighbors(q_lat, return_distance=True)[0].mean(axis=1)
                sdf = pd.DataFrame({"uncertainty": dist.astype(np.float32)}, index=q.obs_names)
                r, by_sub, _ = M.per_sample_metrics(sid, {"cell_line": "", "platform": platform}, gt_df, sdf)
                bt = {x["wbc_subtype"]: x["fp_rate"] for x in by_sub}
                rows.append({
                    "sample": sid, "platform": platform, "pool": tag,
                    "recall": r["recall_spike_in"], "auc_cnv": r["auc_uncertainty_cnvOnly"],
                    "fp_B": bt.get("B_Cell", np.nan), "fp_T": bt.get("T_Cell", np.nan),
                    "fp_Mono": bt.get("Monocyte", np.nan),
                })

    df = pd.DataFrame(rows)
    out = Path(RESULTS_ROOT) / "_probes" / "scvi_balance_knn_paired.csv"
    df.to_csv(out, index=False)
    print("\n=== 配对对比（同模型/同 query latent，仅切 kNN 池）===")
    piv = df.pivot_table(index=["platform", "sample"], columns="pool",
                         values=["recall", "auc_cnv", "fp_B", "fp_T"])
    print(piv.round(3).to_string())
    # 按亚型 FP 的配对均值（B/T 是否系统性下降）
    print("\n=== 亚型良性 FP（配对均值，full→bal）===")
    for col in ["fp_B", "fp_T", "fp_Mono"]:
        f = df[df.pool == "full"][col].mean(); b = df[df.pool == "bal"][col].mean()
        print(f"  {col}: {f:.3f} → {b:.3f}  (Δ {b-f:+.3f})")
    # tumor 信号配对稳定性
    print("\n=== tumor 信号配对变化（|Δ| 衡量是否'不变'）===")
    for col in ["auc_cnv", "recall"]:
        m = df.pivot_table(index=["platform", "sample"], columns="pool", values=col)
        if {"full", "bal"}.issubset(m.columns):
            d = (m["bal"] - m["full"]).dropna()
            print(f"  {col}: 配对 Δ 中位={d.median():+.3f}  |Δ|中位={d.abs().median():.3f}  "
                  f"范围=[{d.min():+.3f},{d.max():+.3f}]")
    print(f"\n[diag] 明细 → {out}")


if __name__ == "__main__":
    main()
