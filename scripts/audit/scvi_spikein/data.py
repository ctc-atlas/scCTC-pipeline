"""
data.py — 只读 IO：bridge counts + per-cell 元数据（按 Barcode 关联）。

counts：<results_root>/<sid>/bridge/（10x mtx，post-QC/post-doublet 原始 counts）。
        scVI 必须吃原始 counts → 同时放进 adata.X 和 adata.layers['counts']。
元数据：processed/<sid>_infercnv_metadata.csv  → PanLeuko_Class（亚型真值素材）
        processed/<sid>_aucell_identities.csv   → Identity（aucell argmax）
        processed/<sid>_final_malignant_barcodes.csv → CNV_Evidence_Class
        bridge/metadata.csv                      → QC（total_counts, n_genes_by_counts...）
注意 bridge 细胞数 ≥ processed 细胞数（R 端会再 subset）；按 barcode 做 left-join，
缺标签的细胞在带标签指标里被排除，但仍参与打分。
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

DEFAULT_RESULTS_ROOT = os.environ.get("SCRNA_RESULTS_ROOT", os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results"))


def sample_dir(sid, results_root=DEFAULT_RESULTS_ROOT):
    return Path(results_root) / sid


def read_counts(sid, results_root=DEFAULT_RESULTS_ROOT):
    """读 bridge/ → AnnData（原始 counts 同时存 .X 与 layers['counts']）。失败抛异常。"""
    bridge = sample_dir(sid, results_root) / "bridge"
    if not bridge.is_dir():
        raise FileNotFoundError(f"{sid}: 缺 bridge/ 目录 ({bridge})")
    adata = sc.read_10x_mtx(str(bridge), var_names="gene_symbols")
    adata.var_names_make_unique()
    adata.layers["counts"] = adata.X.copy()
    adata.obs["sample_id"] = sid
    return adata


def _read_csv_barcode_indexed(path, barcode_col=None):
    """读 CSV → 以 barcode 为 index 的 DataFrame。barcode_col=None 时用第一列（unnamed index）。"""
    if not Path(path).exists():
        return None
    if barcode_col is None:
        df = pd.read_csv(path, index_col=0)
        df.index = df.index.astype(str)
        return df
    df = pd.read_csv(path)
    df[barcode_col] = df[barcode_col].astype(str)
    return df.set_index(barcode_col)


def load_cell_metadata(sid, results_root=DEFAULT_RESULTS_ROOT):
    """
    汇总 per-cell 元数据 → DataFrame（index=barcode），列尽量含：
      PanLeuko_Class, Class, Identity, CNV_Evidence_Class, CNV_Z_Score,
      total_counts, n_genes_by_counts, pct_counts_mt
    某文件缺失时对应列填 NA（harness 仍可运行，相关指标自动降级）。
    """
    proc = sample_dir(sid, results_root) / "processed"
    bridge = sample_dir(sid, results_root) / "bridge"

    frames = []

    im = _read_csv_barcode_indexed(proc / f"{sid}_infercnv_metadata.csv")
    if im is not None:
        frames.append(im[[c for c in ("Class", "PanLeuko_Class") if c in im.columns]])

    ai = _read_csv_barcode_indexed(proc / f"{sid}_aucell_identities.csv", barcode_col="Barcode")
    if ai is not None and "Identity" in ai.columns:
        frames.append(ai[["Identity"]])

    fb = _read_csv_barcode_indexed(proc / f"{sid}_final_malignant_barcodes.csv", barcode_col="Barcode")
    if fb is not None:
        keep = [c for c in ("CNV_Evidence_Class", "CNV_Z_Score", "Numbat_p_cnv") if c in fb.columns]
        if keep:
            frames.append(fb[keep])

    bm = _read_csv_barcode_indexed(bridge / "metadata.csv")
    if bm is not None:
        keep = [c for c in ("total_counts", "n_genes_by_counts", "pct_counts_mt", "Doublet_Score")
                if c in bm.columns]
        if keep:
            frames.append(bm[keep])

    if not frames:
        return pd.DataFrame()

    meta = pd.concat(frames, axis=1)
    meta = meta[~meta.index.duplicated(keep="first")]
    return meta


def attach_metadata(adata, sid, results_root=DEFAULT_RESULTS_ROOT):
    """把 load_cell_metadata 的列 left-join 进 adata.obs（按 barcode 对齐，缺失填 NA）。"""
    meta = load_cell_metadata(sid, results_root)
    if meta.empty:
        return adata
    aligned = meta.reindex(adata.obs_names)
    for col in aligned.columns:
        adata.obs[col] = aligned[col].values
    return adata
