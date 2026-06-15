#!/usr/bin/env python
"""
diag_latent_separability.py — World A vs World B 判别诊断（在投入改 OOD 指标 + 重跑前的廉价探针）。

背景：首跑发现 `1-max_softmax_prob` 做 OOD 失败——scANVI 分类器把上皮肿瘤细胞自信误判进
某 WBC 类(prob=1.0)。softmax 远离数据时会饱和自信，故这**不能**说明肿瘤细胞在 latent 空间里
离 WBC 远。两种世界都与该现象相容：
  World A：肿瘤细胞在 latent 里远离任何 WBC → latent 距离/kNN OOD 分数可行(一个指标即解)。
  World B：仅用 WBC 训练的 scVI latent 没有“上皮”轴 → 把肿瘤细胞塌缩到最近 WBC 簇 →
           latent-kNN / 加权 kNN / 重构误差**全都**失效。

本探针：建单平台(droplet)参考、训 SCVI，把失败的 query 用**冻结参考编码器**(不做 scArches
surgery——surgery 会把 OOD 拉上流形，污染判别)编码，比较 spike-in vs 良性的「到最近 k 个参考
细胞的距离」分布 + AUC。AUC 高(>~0.8)=World A；≈0.5=World B。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohorts          # noqa: E402
import data as dio      # noqa: E402
import ground_truth as gt   # noqa: E402

RESULTS_ROOT = dio.DEFAULT_RESULTS_ROOT
N_HVG = 2000
N_LATENT = 30
MAX_EPOCHS = 120
K_NN = 15


def build_droplet_reference(n_donors=12, subsample=500, log=print):
    import scanpy as sc
    import anndata as ad
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))  # repo root for run config
    from run_validation import _platform_lookup  # 复用平台解析
    lut = _platform_lookup()
    donors = [d for d in cohorts.reference_donors() if lut.get(d["id"]) == "droplet"]
    donors, _ = cohorts.filter_on_disk(donors, RESULTS_ROOT, need=("bridge", "processed"))
    donors = donors[:n_donors]
    parts = []
    for d in donors:
        a = dio.read_counts(d["id"], RESULTS_ROOT)
        a = dio.attach_metadata(a, d["id"], RESULTS_ROOT)
        pan = a.obs.get("PanLeuko_Class")
        if pan is None:
            continue
        ct = pan.astype(str).str.replace("^Ref_", "", regex=True)
        ct = ct.where(pan.astype(str).str.startswith("Ref_"), "Unknown")
        a.obs["cell_type"] = ct.values
        if a.n_obs > subsample:
            sc.pp.subsample(a, n_obs=subsample, random_state=0)
        parts.append(a)
        log(f"[ref] {d['id']}: {a.n_obs} cells")
    ref = ad.concat(parts, join="inner", index_unique="-")
    ref.layers["counts"] = ref.X.copy()
    log(f"[ref] droplet 参考合并：{ref.n_obs} cells × {ref.n_vars} genes")
    return ref


def main():
    import scvi
    import scanpy as sc
    from sklearn.neighbors import NearestNeighbors
    from sklearn.metrics import roc_auc_score

    scvi.settings.seed = 0
    ref = build_droplet_reference()
    ref.X = ref.layers["counts"].copy()
    sc.pp.highly_variable_genes(ref, n_top_genes=N_HVG, flavor="seurat_v3", subset=True)

    # 不设 batch_key：单平台 + 简化冻结编码（避免 surgery / batch 混淆）
    scvi.model.SCVI.setup_anndata(ref, layer="counts")
    vae = scvi.model.SCVI(ref, n_latent=N_LATENT)
    vae.train(max_epochs=MAX_EPOCHS)
    ref_lat = vae.get_latent_representation()
    print(f"[diag] 参考 latent: {ref_lat.shape}")

    nn = NearestNeighbors(n_neighbors=K_NN).fit(ref_lat)

    # 失败的 droplet query（同平台，干净判别 World A/B）
    queries = ["WBC-20250616-1", "RM260402-1", "RM260402-3"]
    rows = []
    for sid in queries:
        q = dio.read_counts(sid, RESULTS_ROOT)
        q = dio.attach_metadata(q, sid, RESULTS_ROOT)
        gt_df, diag = gt.label_sample(q)

        qq = q.copy()
        qq.X = qq.layers["counts"].copy()
        # 冻结参考编码器：仅对齐基因，不做 load_query_data 的 surgery 训练
        scvi.model.SCVI.prepare_query_anndata(qq, vae)
        try:
            q_lat = vae.get_latent_representation(qq)
        except Exception as e:
            print(f"[diag] {sid} 直接编码失败({e})，回退 load_query_data(不训练)")
            qm = scvi.model.SCVI.load_query_data(qq, vae)
            q_lat = qm.get_latent_representation()

        dist = nn.kneighbors(q_lat, return_distance=True)[0].mean(axis=1)  # 到最近 K 个的平均距离
        s = pd.Series(dist, index=q.obs_names)
        cls = gt_df["gt_class"].reindex(q.obs_names)
        cnvp = gt_df["cnv_pos"].reindex(q.obs_names)
        d_sp = s[cls == "spike_in"].values
        d_sp_cnv = s[(cls == "spike_in") & (cnvp == 1)].values   # 仅 CNV+ 的最干净真值
        d_bn = s[cls == "benign_wbc"].values

        def _auc(dpos):
            if len(dpos) >= 5 and len(d_bn) >= 20:
                y = np.r_[np.ones(len(dpos)), np.zeros(len(d_bn))]
                return float(roc_auc_score(y, np.r_[dpos, d_bn]))
            return np.nan
        auc, auc_cnv = _auc(d_sp), _auc(d_sp_cnv)
        rows.append({
            "sample": sid, "n_spike": int(len(d_sp)), "n_spike_cnv": int(len(d_sp_cnv)),
            "n_benign": int(len(d_bn)),
            "dist_spike_median": float(np.median(d_sp)) if len(d_sp) else np.nan,
            "dist_spike_cnv_median": float(np.median(d_sp_cnv)) if len(d_sp_cnv) else np.nan,
            "dist_benign_median": float(np.median(d_bn)) if len(d_bn) else np.nan,
            "dist_benign_p95": float(np.percentile(d_bn, 95)) if len(d_bn) else np.nan,
            "knn_dist_AUC": auc, "knn_dist_AUC_cnvOnly": auc_cnv,
        })
        print(f"[diag] {sid}: n_spike={len(d_sp)}(CNV+={len(d_sp_cnv)}) n_benign={len(d_bn)}  "
              f"dist spike_med={np.median(d_sp):.3f} (CNV+ {np.median(d_sp_cnv) if len(d_sp_cnv) else float('nan'):.3f}) "
              f"benign_med={np.median(d_bn):.3f}  AUC(all)={auc:.3f}  AUC(CNV+)={auc_cnv:.3f}")

    res = pd.DataFrame(rows)
    print("\n=== 结论（用 CNV+ 最干净真值）===")
    aucs = res["knn_dist_AUC_cnvOnly"].dropna()
    if len(aucs):
        m = aucs.mean()
        verdict = ("World A：肿瘤细胞在 latent 里离 WBC 远 → latent 距离/kNN OOD 路线可行"
                   if m >= 0.8 else
                   "World B：肿瘤细胞被塌缩到 WBC 簇 → latent-OOD 路线也会失效（scVI 仅用 WBC 训练、无上皮轴）"
                   if m <= 0.6 else
                   "中间区：latent 有部分分离但不强，需谨慎（可能要 query 也进 HVG / 重构误差对比）")
        print(f"kNN-dist 平均 AUC = {m:.3f} → {verdict}")
    out = Path(RESULTS_ROOT) / "_probes" / "scvi_latent_separability_diag.csv"
    res.to_csv(out, index=False)
    print(f"[diag] 明细 → {out}")


if __name__ == "__main__":
    main()
