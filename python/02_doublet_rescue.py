"""
V12 §0.4：双胞检测仅作软标记。

算法写入 Doublet_Score / Doublet_Flag，不删除任何细胞，高分数细胞全量进入下游终端模块。
"""
import scrublet as scr
import numpy as np


def doublet_rescue(adata, config, v10_log):
    """
    V12 §0.4：Scrublet 估计双胞概率；失败时分数置零，仍保留全部细胞。

    阈值仅用于 Flag 字符串，不改变 obs 行数。
    """
    v10_log.info("V12 §0.4: Scrublet doublet scoring (soft-flag only, no cell removal)...")
    try:
        expected_rate = config.get('doublet_rescue', {}).get('expected_doublet_rate', 0.05)
        scrub = scr.Scrublet(adata.X, expected_doublet_rate=expected_rate)
        doublet_scores, predicted_doublets = scrub.scrub_doublets(min_counts=2, min_cells=3, min_gene_variability_pctl=85, n_prin_comps=30)
    except Exception as e:
        v10_log.warning(f"Scrublet error: {e}. Defaulting to zero scoring (V12 §0.4: cells still retained).")
        doublet_scores = np.zeros(len(adata), dtype=float)

    adata.obs['Doublet_Score'] = doublet_scores

    threshold = config.get('doublet_rescue', {}).get('threshold_score', 0.25)

    # §0.4：predicted_doublets 不使用；仅保留连续分数 + 阈值标签供 R/InferCNV 等下游决策
    adata.obs['Doublet_Flag'] = (adata.obs['Doublet_Score'] > threshold).astype(str)
    num_doublets = (adata.obs['Doublet_Score'] > threshold).sum()
    v10_log.info(f"V12 §0.4: soft-flagged {num_doublets} cells above Doublet_Score threshold {threshold} (none removed).")
    return adata
