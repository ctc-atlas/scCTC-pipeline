"""
python/03b_wbc_similarity.py — WBC Similarity Detector（31-WBC IsolationForest ensemble）

设计文档：docs/improvement/malignancy_detector_refactor_design_opencode_v1_20260521.md
          §2.3 / §0c / §9 Step 6a

用途（§2.3）：对可疑恶性细胞评估它与健康 WBC 的转录组相似性 —— 这是**反证/排除
工具**，相似性高意味着该候选可能是误捕的 WBC。31 个健康纯 WBC 样本各 fit 一个
IsolationForest，ensemble 打分。

两种模式：

  --mode train   （= Step 0c，预训练，单独运行一次）
      读 configs/wbc_similarity_training_samples.yaml 列出的 31 个健康 WBC 样本，
      从各自 bridge/ 的 counts 重建表达，构建高频 HVG 基因集（训练队列驱动 ——
      scCAD remain_degs_list 不存在，用户 2026-05-22 决定改用高频 HVG，且 31 样本
      不按芯片分层混训），对每个样本 fit IsolationForest，缓存到
      .wbc_similarity_ref/<version_tag>/。

  --mode score   （Phase 0 集成，每个分析样本跑一次）
      00_main.py 在 normalize_and_dimred 与 write_bridge 之间调用
      score_wbc_similarity()：加载 .wbc_similarity_ref/latest，对当前 adata 所有
      细胞打分，把 WBC_Similarity_Score / WBC_Outlier_Consensus /
      WBC_Similarity_GeneSet_Hash 写入 adata.obs。这些列经 04_bridge → metadata.csv
      → R 端 detector_wbc_similarity.R 消费。

shadow 语义（§12）：V14c 阶段输出列 weight=0，绝不进 Anti_Evidence_Score 公式、
不影响 Final_Subtype。参考目录缺失时 score 模式优雅跳过（不写列），R 端检测器
随之 no-op。

训练/打分特征一致性：训练读 bridge counts（= adata.layers['counts']，post-QC/
post-doublet）做 normalize_total(1e4)+log1p，复刻 03_normalization.py 写入的
adata.layers['data']；打分直接用 adata.layers['data']。两侧都按固定基因集
subset+对齐，缺失基因补 0。
"""
import argparse
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import yaml

SCORE_COL = "WBC_Similarity_Score"
CONSENSUS_COL = "WBC_Outlier_Consensus"
HASH_COL = "WBC_Similarity_GeneSet_Hash"

NORM_TARGET_SUM = 1e4          # 与 03_normalization.py 的 normalize_total 一致
SCORE_LAYER = "data"           # 打分用 adata.layers['data']（log-norm，pre-scale）


# ---------------------------------------------------------------------------
# 公共：基因集、特征矩阵
# ---------------------------------------------------------------------------
def gene_set_hash(genes):
    """固定基因集 → MD5（invalidation / provenance）。对排序后清单求哈希。"""
    return hashlib.md5("\n".join(sorted(genes)).encode("utf-8")).hexdigest()


def _lognorm_inplace(adata):
    """counts → normalize_total(1e4) → log1p，写回 adata.X。复刻 03_normalization。"""
    sc.pp.normalize_total(adata, target_sum=NORM_TARGET_SUM)
    sc.pp.log1p(adata)


def _feature_matrix(values, var_names, gene_set):
    """
    把表达矩阵对齐到固定基因集：按 gene_set 顺序取列，缺失基因补 0 列。

    values     — cells × genes 表达（np.ndarray 或 scipy sparse）
    var_names  — values 的基因名（与列一一对应）
    gene_set   — 固定基因清单（已排序）
    返回       — cells × len(gene_set) 的 dense float32 ndarray
    """
    idx = {g: i for i, g in enumerate(var_names)}
    n_cells = values.shape[0]
    out = np.zeros((n_cells, len(gene_set)), dtype=np.float32)
    if hasattr(values, "toarray"):
        for j, g in enumerate(gene_set):
            i = idx.get(g)
            if i is not None:
                out[:, j] = np.asarray(values[:, i].todense()).ravel()
    else:
        for j, g in enumerate(gene_set):
            i = idx.get(g)
            if i is not None:
                out[:, j] = values[:, i]
    return out


# ---------------------------------------------------------------------------
# train 模式（Step 0c）
# ---------------------------------------------------------------------------
def _load_training_sample_ids(manifest_path):
    """从 configs/wbc_similarity_training_samples.yaml 取 31 个样本 id + version_tag。"""
    with open(manifest_path, "r", encoding="utf-8") as f:
        man = yaml.safe_load(f)
    ts = man.get("training_samples", {})
    ids = [s["id"] for s in ts.get("wbc", [])] + [s["id"] for s in ts.get("rm", [])]
    return ids, man.get("version_tag", "v_untagged")


def _read_bridge_lognorm(bridge_dir):
    """读 bridge/（10x mtx）→ AnnData，counts → log-norm 写回 .X。失败返回 None。"""
    if not os.path.isdir(bridge_dir):
        return None
    try:
        adata = sc.read_10x_mtx(bridge_dir, var_names="gene_symbols")
    except Exception:
        return None
    adata.var_names_make_unique()
    _lognorm_inplace(adata)
    return adata


def train(config, log=print, hvg_n_top=3000, hvg_min_sample_frac=0.5,
          n_estimators=100, random_state=42):
    """
    Step 0c：训练 31-WBC IsolationForest ensemble + 高频 HVG 基因集。

    返回写入的 version 目录路径。
    """
    from sklearn.ensemble import IsolationForest
    import joblib

    det_cfg = (config.get("malignancy_detectors") or {}).get("wbc_similarity") or {}
    manifest_path = det_cfg.get("training_sample_manifest",
                                "configs/wbc_similarity_training_samples.yaml")
    reference_dir = det_cfg.get("reference_dir")
    if not reference_dir:
        raise ValueError("config malignancy_detectors.wbc_similarity.reference_dir 未配置")
    out_root = Path(config["out_dir"])

    sids, version_tag = _load_training_sample_ids(manifest_path)
    log(f"[03b:train] 训练样本清单 {manifest_path}: {len(sids)} 个样本, "
        f"version_tag={version_tag}")

    # ---- pass 1：读每个样本 + 计算 HVG ----
    per_sample = {}          # sid -> AnnData(log-norm)
    hvg_counter = {}         # gene -> 出现为 HVG 的样本数
    for sid in sids:
        bridge_dir = out_root / sid / "bridge"
        adata = _read_bridge_lognorm(str(bridge_dir))
        if adata is None or adata.n_obs == 0:
            log(f"[03b:train] WARN 样本 {sid} bridge 缺失/为空 — 跳过")
            continue
        sc.pp.highly_variable_genes(adata, n_top_genes=hvg_n_top)
        hvg = adata.var_names[adata.var["highly_variable"].to_numpy()].tolist()
        for g in hvg:
            hvg_counter[g] = hvg_counter.get(g, 0) + 1
        per_sample[sid] = adata
        log(f"[03b:train] {sid}: {adata.n_obs} cells, {len(hvg)} HVG")

    n_used = len(per_sample)
    if n_used == 0:
        raise RuntimeError("[03b:train] 无可用训练样本 — 终止")

    # ---- 高频 HVG 基因集：出现频次 >= ceil(frac × n_used) ----
    min_count = int(np.ceil(hvg_min_sample_frac * n_used))
    gene_set = sorted(g for g, c in hvg_counter.items() if c >= min_count)
    if len(gene_set) == 0:
        raise RuntimeError("[03b:train] 高频 HVG 基因集为空 — 调低 hvg_min_sample_frac")
    g_hash = gene_set_hash(gene_set)
    log(f"[03b:train] 高频 HVG 基因集: {len(gene_set)} 基因 "
        f"(频次阈值 >= {min_count}/{n_used} 样本), hash={g_hash}")

    # ---- pass 2：每样本 fit IsolationForest + 记录分数标定 ----
    version_dir = Path(reference_dir).parent / version_tag
    models_dir = version_dir / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    calib_rows = []
    for sid, adata in per_sample.items():
        X = _feature_matrix(adata.X, adata.var_names.tolist(), gene_set)
        n_present = int(sum(g in set(adata.var_names) for g in gene_set))
        model = IsolationForest(n_estimators=n_estimators, n_jobs=-1,
                                random_state=random_state)
        model.fit(X)
        train_scores = model.score_samples(X)            # 越高越像 inlier(WBC)
        p1, p99 = np.percentile(train_scores, [1, 99])
        joblib.dump(
            {"model": model, "sid": sid, "p1": float(p1), "p99": float(p99),
             "n_genes_present": n_present},
            models_dir / f"{sid}.joblib")
        calib_rows.append({
            "sid": sid, "n_cells": int(adata.n_obs),
            "n_genes_present": n_present, "n_genes_total": len(gene_set),
            "score_p1": float(p1), "score_p99": float(p99),
            "score_mean": float(np.mean(train_scores)),
        })
        log(f"[03b:train] {sid}: IsolationForest fit done "
            f"(genes_present={n_present}/{len(gene_set)}, p1={p1:.4f}, p99={p99:.4f})")

    # ---- 落盘参考目录 ----
    (version_dir / "gene_set.txt").write_text("\n".join(gene_set) + "\n", encoding="utf-8")
    (version_dir / "gene_set_hash.txt").write_text(g_hash + "\n", encoding="utf-8")
    pd.DataFrame(calib_rows).to_csv(version_dir / "calibration_summary.csv", index=False)

    import sklearn
    manifest = {
        "version_tag": version_tag,
        "created": datetime.now(timezone.utc).isoformat(),
        "n_models": len(calib_rows),
        "training_sample_ids": list(per_sample.keys()),
        "gene_set_size": len(gene_set),
        "gene_set_hash": g_hash,
        "hvg_n_top": hvg_n_top,
        "hvg_min_sample_frac": hvg_min_sample_frac,
        "hvg_min_sample_count": min_count,
        "isolation_forest": {"n_estimators": n_estimators,
                             "random_state": random_state},
        "normalize_target_sum": NORM_TARGET_SUM,
        "score_layer": SCORE_LAYER,
        "score_direction": "higher = more similar to healthy WBC (inlier)",
        "sklearn_version": sklearn.__version__,
        "scanpy_version": sc.__version__,
        "chip_stratified": False,           # 用户决定：31 样本混训，不按芯片分层
    }
    with open(version_dir / "manifest.yaml", "w", encoding="utf-8") as f:
        yaml.safe_dump(manifest, f, allow_unicode=True, sort_keys=False)

    # ---- 更新 latest 软链 ----
    latest = Path(reference_dir)
    if latest.is_symlink() or latest.exists():
        try:
            latest.unlink()
        except OSError:
            pass
    try:
        latest.symlink_to(version_tag)
    except OSError as e:
        log(f"[03b:train] WARN latest 软链创建失败 ({e}); "
            f"请手动指向 {version_dir}")
    log(f"[03b:train] 完成 — 参考目录 {version_dir}, latest -> {version_tag}")
    return str(version_dir)


# ---------------------------------------------------------------------------
# score 模式（Phase 0 集成）
# ---------------------------------------------------------------------------
def _load_reference(reference_dir):
    """加载参考目录：gene_set + 各 IsolationForest 模型。缺失返回 None。"""
    import joblib
    ref = Path(reference_dir)
    gs_file = ref / "gene_set.txt"
    models_dir = ref / "models"
    if not gs_file.exists() or not models_dir.is_dir():
        return None
    gene_set = [g for g in gs_file.read_text(encoding="utf-8").splitlines() if g]
    hash_file = ref / "gene_set_hash.txt"
    g_hash = (hash_file.read_text(encoding="utf-8").strip()
              if hash_file.exists() else gene_set_hash(gene_set))
    models = []
    for mf in sorted(models_dir.glob("*.joblib")):
        try:
            models.append(joblib.load(mf))
        except Exception:
            continue
    if not models:
        return None
    return {"gene_set": gene_set, "gene_set_hash": g_hash, "models": models}


def score_wbc_similarity(adata, config, v10_log, sample_dir=None):
    """
    Phase 0 集成入口：00_main.py 在 normalize_and_dimred 与 write_bridge 之间调用。

    加载 .wbc_similarity_ref/latest，对 adata 所有细胞打分，写 3 个 obs 列：
      WBC_Similarity_Score          [0,1]，31 模型 per-model 标定分均值，越高越像 WBC
      WBC_Outlier_Consensus         bool，多数模型判该细胞相对健康 WBC 离群
      WBC_Similarity_GeneSet_Hash   固定基因集 MD5（provenance）

    参考目录缺失（Step 0c 未跑）→ 记日志、不写列、原样返回 adata（shadow no-op）。
    """
    def _log(msg):
        if v10_log is not None:
            v10_log.info(msg)
        else:
            print(msg)

    det_cfg = (config.get("malignancy_detectors") or {}).get("wbc_similarity") or {}
    if not det_cfg.get("enabled", False):
        _log("[03b:score] wbc_similarity 检测器未启用 — 跳过")
        return adata
    reference_dir = det_cfg.get("reference_dir")
    if not reference_dir:
        _log("[03b:score] reference_dir 未配置 — 跳过 WBC similarity 打分")
        return adata

    ref = _load_reference(reference_dir)
    if ref is None:
        _log(f"[03b:score] 参考目录 {reference_dir} 缺失/为空（Step 0c 未跑）"
             f" — shadow no-op，不写 WBC_Similarity_* 列")
        return adata

    gene_set = ref["gene_set"]
    if SCORE_LAYER in adata.layers:
        values = adata.layers[SCORE_LAYER]
    else:
        _log(f"[03b:score] WARN adata 无 layers['{SCORE_LAYER}'] — 用 adata.X")
        values = adata.X
    X = _feature_matrix(values, adata.var_names.tolist(), gene_set)
    n_present = int(sum(g in set(adata.var_names) for g in gene_set))

    # 每模型：per-model [0,1] 相似度（按训练分位 p1/p99 线性标定）+ 离群预测。
    sims = np.zeros((adata.n_obs, len(ref["models"])), dtype=np.float32)
    outliers = np.zeros((adata.n_obs, len(ref["models"])), dtype=np.int8)
    for k, m in enumerate(ref["models"]):
        raw = m["model"].score_samples(X)
        denom = max(m["p99"] - m["p1"], 1e-9)
        sims[:, k] = np.clip((raw - m["p1"]) / denom, 0.0, 1.0)
        outliers[:, k] = (m["model"].predict(X) == -1).astype(np.int8)

    adata.obs[SCORE_COL] = sims.mean(axis=1)
    adata.obs[CONSENSUS_COL] = (outliers.mean(axis=1) >= 0.5)
    adata.obs[HASH_COL] = ref["gene_set_hash"]
    _log(f"[03b:score] WBC similarity: {len(ref['models'])} 模型 ensemble, "
         f"基因集 {len(gene_set)} (本样本命中 {n_present}), "
         f"Score 均值={float(np.mean(adata.obs[SCORE_COL])):.4f}, "
         f"离群共识 {int(np.sum(adata.obs[CONSENSUS_COL]))}/{adata.n_obs}")
    return adata


# ---------------------------------------------------------------------------
# CLI（train 模式）
# ---------------------------------------------------------------------------
def _main():
    parser = argparse.ArgumentParser(
        description="WBC Similarity Detector — 训练 / 打分（见模块 docstring）")
    parser.add_argument("--mode", choices=["train"], required=True,
                        help="train = Step 0c 预训练（score 模式由 00_main.py 内部调用）")
    parser.add_argument("--config", default="configs/run_config.yaml",
                        help="管线 config（取 out_dir + malignancy_detectors.wbc_similarity）")
    parser.add_argument("--hvg-n-top", type=int, default=3000,
                        help="每样本 HVG 数（默认 3000，与 03_normalization 一致）")
    parser.add_argument("--hvg-min-sample-frac", type=float, default=0.5,
                        help="基因入选阈值：须在 >= 该比例的训练样本里为 HVG（默认 0.5）")
    parser.add_argument("--n-estimators", type=int, default=100)
    parser.add_argument("--random-state", type=int, default=42)
    args = parser.parse_args()

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from config_utils import load_config

    config = load_config(args.config)
    train(config, log=print,
          hvg_n_top=args.hvg_n_top,
          hvg_min_sample_frac=args.hvg_min_sample_frac,
          n_estimators=args.n_estimators,
          random_state=args.random_state)


if __name__ == "__main__":
    _main()
