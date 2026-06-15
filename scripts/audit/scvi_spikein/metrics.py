"""
metrics.py — 指标与报告。

Headline = 良性 WBC 背景的假阳率，按 PanLeuko 亚型拆分（单核 / 中性粒单独点名）。
辅助 = spike-in 召回（sanity floor）+ 低 RNA 尾召回；不确定度分离 AUC；样本内阈值标定。
阈值取“良性 WBC 不确定度的 median + k·MAD”——这正是将来用到患者样本上的那个阈值。
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from sklearn.metrics import roc_auc_score
except Exception:                       # pragma: no cover
    roc_auc_score = None

# 重点关注的亚型（Q1：反应性单核 / 中性粒）
SPOTLIGHT_SUBTYPES = ["Monocyte", "Neutrophil"]
LOW_RNA_PCT = 25.0                       # spike-in 内 total_counts 最低 25% 视为低 RNA 尾


def _mad_upper(values, k=3.0):
    v = np.asarray(values, dtype=np.float64)
    if v.size == 0:
        return np.nan
    med = np.median(v)
    mad = np.median(np.abs(v - med)) * 1.4826
    if mad <= 0:
        mad = (np.std(v) or 1e-9)
    return float(med + k * mad)


def per_sample_metrics(sid, sample_meta, gt_df, score_df, target_benign_fp=0.05):
    """
    单样本指标。返回 (row, by_subtype_rows, per_cell_df)。

    阈值用**固定特异度操作点**：阈值 = 良性不确定度的 (1 - target_benign_fp) 分位，
    使整体良性 FP ≈ target（受控），recall 即“受控特异度下的灵敏度”，
    而按亚型 FP 反映被 flag 的那 target% 良性细胞在各亚型间的分布（★ 单核/中性粒是否超额）。
    （早先的 median+k·MAD 在单核主导的多峰良性分布下会塌到近 0、把少数淋巴系全判 FP，已弃用。）
    """
    df = gt_df.join(score_df, how="inner")
    benign_unc = df.loc[df["gt_class"] == "benign_wbc", "uncertainty"].values
    thr = float(np.quantile(benign_unc, 1.0 - target_benign_fp)) if len(benign_unc) else np.nan
    df["is_flagged"] = (df["uncertainty"] > thr) if np.isfinite(thr) else False
    benign = df[df["gt_class"] == "benign_wbc"]
    spike = df[df["gt_class"] == "spike_in"]

    # AUC：不确定度区分 spike_in(1) vs benign(0)。另算仅 CNV+ spike 的最干净 AUC。
    def _auc(pos_df):
        if roc_auc_score is None or len(pos_df) < 5 or len(benign) < 20:
            return np.nan
        y = np.r_[np.ones(len(pos_df)), np.zeros(len(benign))]
        s = np.r_[pos_df["uncertainty"].values, benign["uncertainty"].values]
        try:
            return float(roc_auc_score(y, s))
        except Exception:
            return np.nan

    auc = _auc(spike)
    spike_cnv = spike[spike.get("cnv_pos") == 1] if "cnv_pos" in spike.columns else spike.iloc[:0]
    auc_cnv = _auc(spike_cnv)

    fp_overall = float((df.loc[df["gt_class"] == "benign_wbc", "is_flagged"]).mean()) if len(benign) else np.nan
    recall = float((df.loc[df["gt_class"] == "spike_in", "is_flagged"]).mean()) if len(spike) else np.nan

    # 低 RNA 尾召回（spike-in 内 total_counts 最低分位）
    recall_lowrna = np.nan
    if len(spike) and "total_counts" in spike.columns and spike["total_counts"].notna().any():
        cut = np.nanpercentile(spike["total_counts"].astype(float), LOW_RNA_PCT)
        tail = spike[spike["total_counts"].astype(float) <= cut]
        if len(tail):
            recall_lowrna = float(tail["is_flagged"].mean())

    row = {
        "sample_id": sid,
        "cell_line": sample_meta.get("cell_line"),
        "platform": sample_meta.get("platform"),
        "chip": sample_meta.get("chip"),
        "n_benign_wbc": int(len(benign)),
        "n_spike_in": int(len(spike)),
        "target_benign_fp": target_benign_fp,
        "uncertainty_threshold": thr,
        "fp_rate_benign_overall": fp_overall,
        "recall_spike_in": recall,
        "recall_spike_in_lowRNA_tail": recall_lowrna,
        "auc_uncertainty": auc,
        "auc_uncertainty_cnvOnly": auc_cnv,
        "n_spike_cnv": int(len(spike_cnv)),
        "benign_uncertainty_median": float(np.median(benign["uncertainty"])) if len(benign) else np.nan,
        "spike_uncertainty_median": float(np.median(spike["uncertainty"])) if len(spike) else np.nan,
    }

    # 按亚型 FP（headline）
    by_sub = []
    for sub, g in benign.groupby("wbc_subtype"):
        if not sub:
            continue
        by_sub.append({
            "sample_id": sid, "platform": sample_meta.get("platform"),
            "wbc_subtype": sub, "n": int(len(g)),
            "fp_rate": float(g["is_flagged"].mean()),
            "uncertainty_median": float(np.median(g["uncertainty"])),
            "spotlight": sub in SPOTLIGHT_SUBTYPES,
        })
    return row, by_sub, df.assign(sample_id=sid)


def cross_platform_arm(rows_cross):
    """汇总跨平台臂：rows_cross 每行已含 ref_platform / query_platform / fp_rate_benign_overall。"""
    if not rows_cross:
        return pd.DataFrame()
    return pd.DataFrame(rows_cross)


def write_outputs(out_dir, backend, per_cell, per_sample, by_subtype, cross_df, gt_diag, manifest):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    pc = pd.concat(per_cell, axis=0) if per_cell else pd.DataFrame()
    ps = pd.DataFrame(per_sample)
    bs = pd.DataFrame(by_subtype)
    gd = pd.DataFrame(gt_diag)

    pc.to_csv(out / "per_cell_scores.csv")
    ps.to_csv(out / "per_sample_metrics.csv", index=False)
    bs.to_csv(out / "by_subtype_fp.csv", index=False)
    gd.to_csv(out / "ground_truth_diagnostics.csv", index=False)
    if not cross_df.empty:
        cross_df.to_csv(out / "cross_platform.csv", index=False)
    with open(out / "run_manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)

    _write_summary_md(out / "summary.md", backend, ps, bs, cross_df, manifest)
    return out


def _fmt(x, p=3):
    return "NA" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{p}f}"


def _write_summary_md(path, backend, ps, bs, cross_df, manifest):
    L = []
    L.append(f"# scVI/scANVI spike-in 验证 — backend=`{backend}`\n")
    L.append(f"run: {manifest.get('run_id')}　|　参考供体 {manifest.get('n_ref_donors')}　"
             f"|　spike-in 样本 {len(ps)}\n")
    if backend != "scanvi":
        L.append(f"> ⚠️ backend=`{backend}` **非 go/no-go 证据**"
                 f"（{'仅管路 smoke' if backend=='celltypist' else 'harness 自检 stub'}）。"
                 f"算数的运行是 `--backend scanvi`。\n")

    L.append("\n## 这个 gate 不测什么\n")
    L.append("- spike-in 背景是**健康** WBC；Q1 的核心担忧——**患者体内反应性单核 / 中性粒**——"
             "属于框架 step 3，**本 gate 不覆盖**。通过本 gate 是必要非充分。\n")
    L.append("- 细胞系是极端 OOD，高召回是 sanity floor，不证明 scANVI 是对的工具。"
             "有信息量的是下面的**良性亚型假阳**与**阈值标定**。\n")

    # Headline：按亚型 FP（重点亚型置顶）
    L.append("\n## Headline — 良性 WBC 背景假阳率（按 PanLeuko 亚型）\n")
    if not bs.empty:
        agg = (bs.groupby(["wbc_subtype", "spotlight"])
                 .apply(lambda g: pd.Series({
                     "n_cells": int(g["n"].sum()),
                     "fp_rate_weighted": float(np.average(g["fp_rate"], weights=g["n"])),
                     "uncertainty_median": float(g["uncertainty_median"].median()),
                     "n_samples": int(g["sample_id"].nunique()),
                 }), include_groups=False)
                 .reset_index()
                 .sort_values(["spotlight", "fp_rate_weighted"], ascending=[False, False]))
        L.append("| 亚型 | 重点 | 细胞数 | 加权FP率 | 不确定度中位 | 样本数 |")
        L.append("|---|---|---:|---:|---:|---:|")
        for _, r in agg.iterrows():
            star = "★" if r["spotlight"] else ""
            L.append(f"| {r['wbc_subtype']} | {star} | {int(r['n_cells'])} | "
                     f"{_fmt(r['fp_rate_weighted'])} | {_fmt(r['uncertainty_median'])} | {int(r['n_samples'])} |")
        L.append("\n★ = Q1 重点关注（反应性单核 / 中性粒的健康对照基线）。"
                 "若这两行健康基线 FP 已偏高，即为反应性细胞误判风险的早期预警。\n")
        L.append("> ⚠️ 阈值=**固定特异度操作点**（良性整体 FP 钉在 target，见每样本表 target 列），故"
                 "**整体良性 FP 近乎常数、不是看点**。看点是：(a) 阈值无关的 **AUC**；"
                 "(b) 被 flag 的那 target% 良性里**各亚型是否超额**（★ 单核/中性粒——上表 FP 列即“该亚型"
                 "落在 flagged 内的比例”，明显高于 target=超额）；(c) 各亚型 `uncertainty_median` 相对高低。\n")
    else:
        L.append("（无亚型数据）\n")

    # 每样本（OOD 信号 = latent-kNN 距离；AUC 阈值无关，是主看点；CNV+ 列为最干净真值）
    L.append("\n## 每样本（OOD=latent-kNN 距离；recall=固定 5% 特异度下的灵敏度，sanity floor）\n")
    L.append("| 样本 | 细胞系 | 平台 | 良性n | spike(CNV+) | 召回 | 低RNA召回 | **AUC** | **AUC(CNV+)** |")
    L.append("|---|---|---|---:|---:|---:|---:|---:|---:|")
    for _, r in ps.iterrows():
        ncnv = int(r["n_spike_cnv"]) if "n_spike_cnv" in r and np.isfinite(r["n_spike_cnv"]) else 0
        L.append(f"| {r['sample_id']} | {r['cell_line']} | {r['platform']} | "
                 f"{int(r['n_benign_wbc'])} | {int(r['n_spike_in'])}({ncnv}) | "
                 f"{_fmt(r['recall_spike_in'])} | {_fmt(r['recall_spike_in_lowRNA_tail'])} | "
                 f"{_fmt(r['auc_uncertainty'])} | {_fmt(r.get('auc_uncertainty_cnvOnly'))} |")

    # 跨平台臂（比 AUC 而非 FP——FP 被操作点钉死=target，无信息）
    L.append("\n## 跨平台臂（Q2 压力测试：同平台 vs 错配平台参考，比 AUC(CNV+)）\n")
    if cross_df is not None and not cross_df.empty:
        L.append("| query 样本 | query 平台 | 错配参考 | 同平台 AUC(CNV+) | 跨平台 AUC(CNV+) | ΔAUC |")
        L.append("|---|---|---|---:|---:|---:|")
        for _, r in cross_df.iterrows():
            w, c = r.get("within_auc_cnvOnly"), r.get("cross_auc_cnvOnly")
            d = (c - w) if (isinstance(w, (int, float)) and isinstance(c, (int, float))
                            and np.isfinite(w) and np.isfinite(c)) else float("nan")
            L.append(f"| {r.get('sample_id')} | {r.get('query_platform')} | {r.get('ref_platform')} | "
                     f"{_fmt(w)} | {_fmt(c)} | {_fmt(d)} |")
        L.append("\nΔAUC 明显为负 = 用错配平台参考时分离度下降 = scVI 跨平台批次敏感（Q2：建议每平台独立参考）。\n")
    else:
        L.append("（未运行；加 `--cross-platform` 启用）\n")

    # Required validation summary（框架体例）
    L.append("\n## Required validation summary（框架体例）\n")
    L.append("- **健康对照假阳行为**：见 Headline 亚型表（重点看 ★ 单核/中性粒）。\n")
    L.append("- **spike-in 假阴行为**：见每样本召回 + 低 RNA 尾召回。\n")
    L.append("- **已知失败模式**：本 gate 不测患者反应性细胞（Q1）；真值与 scANVI 同为表达派生"
             "（细胞系极端可分故循环性可忽略，已记录）；platform=unknown 的样本不进跨平台臂。\n")
    L.append("- **状态**：exploratory（探索性 / shadow），不触发六样本 benchmark panel。\n")

    Path(path).write_text("\n".join(L) + "\n", encoding="utf-8")
