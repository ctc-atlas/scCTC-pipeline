"""
标准 scanpy 归一化与降维（log1p、HVG、回归 MT、scale、PCA、neighbor、UMAP、Leiden）。

V12 文档未对此步附加罕见细胞特例；与 §0–§2 正交的基础表达空间构建。
"""
import scanpy as sc


def normalize_and_dimred(adata, config, v10_log):
    """Total-count normalize → log1p → HVG → regress MT% → scale → PCA/UMAP/Leiden。"""
    v10_log.info("V12: standard scanpy normalization + PCA/UMAP/Leiden (no extra V12-specific rules)...")
    norm_cfg = config.get('normalization', {})
    random_seed = norm_cfg.get('random_seed', 42)

    # 保留 raw counts 供 §2 bridge 与后续 CNV/对照分析
    adata.layers["counts"] = adata.X.copy()

    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    if 'pct_counts_mt' not in adata.obs:
        sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["data"] = adata.X.copy()

    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5, n_top_genes=norm_cfg.get('nfeatures', 3000))

    sc.pp.regress_out(adata, ['pct_counts_mt'])
    sc.pp.scale(adata, max_value=10)

    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=norm_cfg.get('pcs', 30))
    sc.tl.umap(adata, random_state=random_seed)

    # scanpy 新版默认需 igraph backend，避免 leiden 实现差异导致不可复现
    sc.tl.leiden(adata, resolution=norm_cfg.get('resolution', 0.8), flavor="igraph", n_iterations=2, random_state=random_seed)
    return adata
