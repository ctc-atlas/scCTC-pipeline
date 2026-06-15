"""
ground_truth.py — spike-in 样本的 per-cell 真值（共识法）。

为什么用共识而非现成标签：aucell Identity 只覆盖部分细胞、且无干净的“tumor”类；
PanLeuko_Class 的 Ref_* 只标了置信良性 WBC。细胞系细胞在不同样本里被弱标记。
故 spike-in 阳性靠“上皮 marker 高 ∧ 免疫 marker 低 ∧（CNV 阳或缺）”共识；
良性阴性靠 Ref_* 置信标签（最强阴性真值）。细胞系极端可分，真值与 scANVI 同源
（皆表达派生）的循环性在此可忽略，仅记录在案。

阈值用样本内 robust 统计（median + k·MAD），符合 validation-framework 的
“rank/percentile-within-control + median/MAD”偏好。
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc

# 上皮 / 肿瘤上皮 marker（细胞系为上皮系）
EPI_MARKERS = ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "KRT17", "CDH1", "ELF3", "CLDN4", "KRT15"]
# 免疫 / 白细胞 marker（良性 WBC 高表达）
IMM_MARKERS = ["PTPRC", "CD3D", "CD3E", "CD2", "LYZ", "CD14", "FCGR3B", "CSF3R",
               "MS4A1", "CD79A", "NKG7", "GNLY", "LCK", "CD52"]

# CNV 阳性 tier（与 R 端 CNV_Evidence_Class 取值对齐；保守起见把任何带 CNV 的都算阳）
CNV_POSITIVE_TIERS = {
    "Confident_CNV", "Supported_CNV", "BAF_Only_CNV", "Expression_Only_CNV",
    "Confident", "Supported", "BAF_Only", "Expression_Only",
}
CNV_NEGATIVE_TIERS = {"No_CNV_Evidence", "None", "Refuted", ""}


def _lognorm_copy(adata):
    a = adata.copy()
    if "counts" in a.layers:
        a.X = a.layers["counts"].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    return a


def _marker_score(adata_log, markers):
    """样本内 marker 平均 log-norm 表达（缺失的 marker 跳过）。返回 (score[n], n_present)。"""
    present = [g for g in markers if g in adata_log.var_names]
    if not present:
        return np.zeros(adata_log.n_obs, dtype=np.float32), 0
    X = adata_log[:, present].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    return X.mean(axis=1).astype(np.float32).ravel(), len(present)


def _mad_threshold(values, k=3.0, side="upper"):
    """median + k·(1.4826·MAD)。side='upper' 返回上界，'lower' 返回下界。"""
    v = np.asarray(values, dtype=np.float64)
    med = np.median(v)
    mad = np.median(np.abs(v - med)) * 1.4826
    if mad <= 0:
        mad = (np.std(v) or 1e-9)
    return med + k * mad if side == "upper" else med - k * mad


def label_sample(adata, epi_k=3.0, imm_low_pct=40.0):
    """
    对一个 spike-in 样本的 adata（含 obs: PanLeuko_Class, CNV_Evidence_Class）打真值。

    返回 (gt_df, diag)：
      gt_df  index=barcode，列 gt_class ∈ {spike_in, benign_wbc, ambiguous},
             wbc_subtype（benign_wbc 才有，去掉 'Ref_' 前缀）, epi_score, imm_score,
             cnv_pos(bool/NA)
      diag   该样本真值诊断（各类计数、阈值、marker 命中数）
    """
    log = _lognorm_copy(adata)
    epi, n_epi = _marker_score(log, EPI_MARKERS)
    imm, n_imm = _marker_score(log, IMM_MARKERS)

    obs = adata.obs
    pan = obs.get("PanLeuko_Class", pd.Series(index=obs.index, dtype=object)).astype(object)
    cnv = obs.get("CNV_Evidence_Class", pd.Series(index=obs.index, dtype=object)).astype(object)

    epi_hi_thr = _mad_threshold(epi, k=epi_k, side="upper")
    imm_lo_thr = np.percentile(imm, imm_low_pct)

    epi_high = epi >= epi_hi_thr
    imm_low = imm <= imm_lo_thr
    cnv_s = cnv.fillna("").astype(str)
    cnv_pos = cnv_s.isin(CNV_POSITIVE_TIERS).to_numpy()
    cnv_known = cnv_s.isin(CNV_POSITIVE_TIERS | CNV_NEGATIVE_TIERS).to_numpy()

    pan_s = pan.fillna("").astype(str)
    is_ref = pan_s.str.startswith("Ref_").to_numpy()

    n = adata.n_obs
    gt = np.full(n, "ambiguous", dtype=object)

    # 阳性：上皮高 ∧ 免疫低 ∧（CNV 阳 或 CNV 未知）；非置信良性 WBC
    pos = epi_high & imm_low & (cnv_pos | ~cnv_known) & ~is_ref
    # 阴性：置信良性 WBC（Ref_*），且非上皮高（排除被误标为 Ref 的上皮细胞，极少）
    neg = is_ref & ~epi_high
    gt[pos] = "spike_in"
    gt[neg] = "benign_wbc"

    subtype = np.where(neg, pan_s.str.replace("^Ref_", "", regex=True).to_numpy(), "")

    gt_df = pd.DataFrame(
        {
            "gt_class": gt,
            "wbc_subtype": subtype,
            "epi_score": epi,
            "imm_score": imm,
            "cnv_pos": np.where(cnv_known, cnv_pos, np.nan),
        },
        index=adata.obs_names,
    )

    diag = {
        "n_cells": int(n),
        "n_spike_in": int((gt == "spike_in").sum()),
        "n_benign_wbc": int((gt == "benign_wbc").sum()),
        "n_ambiguous": int((gt == "ambiguous").sum()),
        "n_spike_in_with_cnv": int((pos & cnv_pos).sum()),
        "epi_markers_present": n_epi,
        "imm_markers_present": n_imm,
        "epi_high_thr": float(epi_hi_thr),
        "imm_low_thr": float(imm_lo_thr),
        "benign_subtypes": {
            k: int(v) for k, v in pd.Series(subtype[neg]).value_counts().items()
        },
    }
    return gt_df, diag
