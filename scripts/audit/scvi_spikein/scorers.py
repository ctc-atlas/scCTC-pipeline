"""
scorers.py — 可插拔打分后端。

统一接口 Scorer：
  fit(ref_adata)              用带标签的良性参考训练（ref_adata.obs['cell_type']，counts 在 layers['counts']）
  score(query_adata) -> df    对 query 打分，返回 index=barcode 的 DataFrame，列：
                              uncertainty(主 OOD 分数，越大越像 OOD)，及对照列
                              pred_label / max_prob / softmax_uncertainty / entropy

三个后端：
  ScanviScorer     真后端（scvi-tools，GPU）。SCVI 参考 latent + **冻结参考编码器**
                   （prepare_query_anndata + get_latent_representation，无 scArches surgery）编码
                   query；OOD 分数 = 到最近 k 个参考细胞的平均距离。softmax 置信度已实测证伪
                   （把 OOD 肿瘤细胞自信误判、AUC 反转），仅作对照列输出。
  CelltypistScorer 仅管路 smoke（celltypist 逻辑回归 + prob_match）。非 go/no-go 证据。
  StubScorer       harness 自检（仅 numpy，确定性伪分数）。非结果。

uncertainty 约定：越大 = 越不像任何已知良性类（= 稀有细胞候选）；scanvi 后端是原始 latent-kNN
距离（非 [0,1]），指标层用分位操作点 + AUC（皆 rank-based）。is_unknown 由 run_validation 用样本内
阈值赋值；各后端先给连续 uncertainty。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

LABEL_KEY = "cell_type"
UNLABELED = "Unknown"


def _entropy(prob_matrix):
    p = np.clip(np.asarray(prob_matrix, dtype=np.float64), 1e-12, 1.0)
    return (-(p * np.log(p)).sum(axis=1)).astype(np.float32)


class Scorer:
    name = "base"

    def fit(self, ref_adata):
        raise NotImplementedError

    def score(self, query_adata):
        raise NotImplementedError


# ---------------------------------------------------------------------------
# 真后端：scVI 参考 latent + 冻结编码器 latent-kNN（无 scArches surgery）
# ---------------------------------------------------------------------------
class ScanviScorer(Scorer):
    """
    OOD 信号 = **latent 空间到最近 k 个参考细胞的距离**（不是 softmax 置信度）。

    依据 2026-05-29 诊断：softmax 置信度会把 OOD 肿瘤细胞自信误判（AUC 反转到 0.14），
    而冻结 SCVI 编码器下的 latent-kNN 距离在干净 CNV+ 真值上 AUC≈0.85。两条关键设计：
      - query 用**冻结参考编码器**编码（prepare_query_anndata + get_latent_representation，
        不做 scArches surgery）——surgery 会把 OOD 拉上流形、污染距离。
      - **不加 batch_key**：per_platform 已处理平台批次；donor 级残差经诊断不会淹没肿瘤信号，
        且未见批次的 query 在冻结编码器下无 surgery 无法获得 batch embedding（加了反而更糟）。
    softmax 列（max_prob/softmax_uncertainty）仍输出，仅作“已证伪信号”的对照记录。

    uncertainty = 原始 kNN 距离（非 [0,1]）；指标层用分位操作点 + AUC，皆 rank-based，无需归一化。
    """
    name = "scanvi"

    def __init__(self, n_latent=30, max_epochs_ref=200, n_hvg=2000, k_nn=15, seed=0,
                 balance_knn=False, knn_cap_mult=10, knn_min_per_type=50, **_ignore):
        self.n_latent = n_latent
        self.max_epochs_ref = max_epochs_ref
        self.n_hvg = n_hvg
        self.k_nn = k_nn
        self.seed = seed
        # #2 机制检验：kNN 参考池按 cell_type 平衡（模型不重训，只改 self.nn 的池）。
        # 单核主导参考 → B/T 同类邻居稀疏 → 距离偏大 → 健康 B/T 被过度 flag。
        self.balance_knn = balance_knn
        self.knn_cap_mult = knn_cap_mult        # 每类封顶 = max(min_per_type, cap_mult·k_nn)
        self.knn_min_per_type = knn_min_per_type
        self.vae = None
        self.scanvae = None
        self.nn = None
        self.ref_genes = None

    def fit(self, ref_adata):
        import scvi
        import scanpy as sc
        from sklearn.neighbors import NearestNeighbors

        scvi.settings.seed = self.seed
        ref = ref_adata.copy()
        ref.X = ref.layers["counts"].copy()
        sc.pp.highly_variable_genes(ref, n_top_genes=self.n_hvg, flavor="seurat_v3", subset=True)
        self.ref_genes = ref.var_names.tolist()

        # 无 batch_key；labels_key 供 SCANVI（ref 里 'Unknown' 已是一个标签类）
        scvi.model.SCVI.setup_anndata(ref, layer="counts", labels_key=LABEL_KEY)
        self.vae = scvi.model.SCVI(ref, n_latent=self.n_latent)
        self.vae.train(max_epochs=self.max_epochs_ref)

        ref_lat = self.vae.get_latent_representation()
        # kNN 参考池：默认用全部参考；balance_knn 时按 cell_type 每类封顶（模型不重训）
        pool_idx = np.arange(ref_lat.shape[0])
        if self.balance_knn:
            labels = ref.obs[LABEL_KEY].astype(str).to_numpy()
            cap = max(self.knn_min_per_type, self.knn_cap_mult * self.k_nn)
            rng = np.random.default_rng(self.seed)
            keep = []
            for t in np.unique(labels):
                idx_t = np.where(labels == t)[0]
                if idx_t.size > cap:
                    idx_t = rng.choice(idx_t, cap, replace=False)
                keep.append(idx_t)
            pool_idx = np.sort(np.concatenate(keep))
        self.nn = NearestNeighbors(n_neighbors=self.k_nn).fit(ref_lat[pool_idx])
        self._knn_pool_size = int(pool_idx.size)

        # SCANVI 仅为输出对照标签（已证伪，不用于 OOD 分数）
        self.scanvae = scvi.model.SCANVI.from_scvi_model(self.vae, unlabeled_category=UNLABELED)
        self.scanvae.train(max_epochs=self.max_epochs_ref)
        return self

    def score(self, query_adata):
        import scvi

        # --- OOD 信号：冻结 SCVI 编码器 latent + kNN 距离 ---
        q = query_adata.copy()
        q.X = q.layers["counts"].copy()
        q.obs[LABEL_KEY] = UNLABELED
        scvi.model.SCVI.prepare_query_anndata(q, self.vae)      # 仅对齐基因，不 surgery
        q_lat = self.vae.get_latent_representation(q)           # 冻结编码器
        dist = self.nn.kneighbors(q_lat, return_distance=True)[0].mean(axis=1)
        uncertainty = pd.Series(dist.astype(np.float32), index=query_adata.obs_names)

        out = pd.DataFrame({"uncertainty": uncertainty}, index=query_adata.obs_names)

        # --- 对照：softmax 标签/置信度（已证伪，仅记录）---
        try:
            q2 = query_adata.copy()
            q2.X = q2.layers["counts"].copy()
            q2.obs[LABEL_KEY] = UNLABELED
            scvi.model.SCANVI.prepare_query_anndata(q2, self.scanvae)
            soft = self.scanvae.predict(q2, soft=True).reindex(query_adata.obs_names)
            classes = list(soft.columns)
            probs = soft.to_numpy()
            out["pred_label"] = np.array(classes)[probs.argmax(axis=1)]
            out["max_prob"] = probs.max(axis=1).astype(np.float32)
            out["softmax_uncertainty"] = (1.0 - probs.max(axis=1)).astype(np.float32)
            out["entropy"] = _entropy(probs)
        except Exception as e:  # 标签是对照信息，失败不阻断主 OOD 分数
            out["pred_label"] = "NA"
            out["max_prob"] = np.nan
            out["softmax_uncertainty"] = np.nan
            out["entropy"] = np.nan
        return out


# ---------------------------------------------------------------------------
# 管路 smoke：CellTypist（非 go/no-go 证据）
# ---------------------------------------------------------------------------
class CelltypistScorer(Scorer):
    name = "celltypist"

    def __init__(self, n_hvg=2000, seed=0):
        self.n_hvg = n_hvg
        self.seed = seed
        self.model = None

    def fit(self, ref_adata):
        import celltypist
        import scanpy as sc

        ref = ref_adata[ref_adata.obs[LABEL_KEY] != UNLABELED].copy()  # 监督式：丢未标记
        ref.X = ref.layers["counts"].copy()
        sc.pp.normalize_total(ref, target_sum=1e4)
        sc.pp.log1p(ref)
        self.model = celltypist.train(
            ref, labels=LABEL_KEY, n_jobs=-1, feature_selection=True,
            top_genes=self.n_hvg, use_SGD=True,
        )
        return self

    def score(self, query_adata):
        import celltypist
        import scanpy as sc

        q = query_adata.copy()
        q.X = q.layers["counts"].copy()
        sc.pp.normalize_total(q, target_sum=1e4)
        sc.pp.log1p(q)
        pred = celltypist.annotate(q, model=self.model, majority_voting=False)
        prob = pred.probability_matrix.reindex(query_adata.obs_names)
        classes = list(prob.columns)
        probs = prob.to_numpy()
        max_prob = probs.max(axis=1)
        pred_label = np.array(classes)[probs.argmax(axis=1)]
        return pd.DataFrame(
            {
                "pred_label": pred_label,
                "max_prob": max_prob.astype(np.float32),
                "entropy": _entropy(probs / probs.sum(axis=1, keepdims=True).clip(1e-12)),
                "uncertainty": (1.0 - max_prob).astype(np.float32),
            },
            index=query_adata.obs_names,
        )


# ---------------------------------------------------------------------------
# harness 自检：Stub（仅 numpy；非结果）
# ---------------------------------------------------------------------------
class StubScorer(Scorer):
    """
    确定性伪打分：uncertainty = 1 - cosine 相似度(query 细胞, 参考类质心) 的最大值，
    在 log-norm 的共享基因上算。无外部 ML 依赖，仅为在 sc_env 端到端跑通
    IO→真值→指标。绝非 go/no-go 结果。
    """
    name = "stub"

    def __init__(self, n_hvg=2000):
        self.n_hvg = n_hvg
        self.centroids = None
        self.genes = None
        self.labels = None

    def _lognorm(self, adata):
        import scanpy as sc
        a = adata.copy()
        a.X = a.layers["counts"].copy()
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        return a

    def fit(self, ref_adata):
        a = self._lognorm(ref_adata[ref_adata.obs[LABEL_KEY] != UNLABELED])  # 丢未标记
        X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
        # 顶方差选基因（numpy，避免 skmisc 依赖；stub 仅自检用）
        var = X.var(axis=0)
        top = np.argsort(var)[::-1][: self.n_hvg]
        a = a[:, top].copy()
        X = X[:, top]
        self.genes = a.var_names.tolist()
        lab = a.obs[LABEL_KEY].astype(str).values
        cents, names = [], []
        for cl in sorted(set(lab)):
            cents.append(X[lab == cl].mean(axis=0))
            names.append(cl)
        self.centroids = np.vstack(cents).astype(np.float32)
        self.labels = names
        return self

    def score(self, query_adata):
        a = self._lognorm(query_adata)
        idx = {g: i for i, g in enumerate(a.var_names)}
        cols = [idx.get(g) for g in self.genes]
        n = a.n_obs
        Xa = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
        Q = np.zeros((n, len(self.genes)), dtype=np.float32)
        for j, c in enumerate(cols):
            if c is not None:
                Q[:, j] = Xa[:, c]
        # cosine 相似度
        qn = Q / (np.linalg.norm(Q, axis=1, keepdims=True) + 1e-9)
        cn = self.centroids / (np.linalg.norm(self.centroids, axis=1, keepdims=True) + 1e-9)
        sim = qn @ cn.T                       # n × n_classes
        max_sim = sim.max(axis=1)
        pred = np.array(self.labels)[sim.argmax(axis=1)]
        soft = np.exp(sim) / np.exp(sim).sum(axis=1, keepdims=True)
        return pd.DataFrame(
            {
                "pred_label": pred,
                "max_prob": soft.max(axis=1).astype(np.float32),
                "entropy": _entropy(soft),
                "uncertainty": (1.0 - np.clip(max_sim, 0, 1)).astype(np.float32),
            },
            index=query_adata.obs_names,
        )


def get_scorer(backend, **kw):
    return {"scanvi": ScanviScorer, "celltypist": CelltypistScorer, "stub": StubScorer}[backend](**kw)
