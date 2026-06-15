"""
python/03c_scvi_ood.py — scVI OOD anti-evidence 检测器（生产 shadow）。

★ 只在 scvi-spikein conda env 跑（import scvi-tools）。run_pipeline.sh 在 python_phase0
与 R 之间用 $SCVI_PYTHON 调 `--mode score`；sc_env 的 import 图保持无 scvi-tools（见
memory/project_samtools_env_drift.md：勿污染 sc_env）。

依据 2026-05-29 验证（scripts/audit/scvi_spikein/，已并入 master bfc3387）：
  - OOD 信号 = **冻结参考编码器 latent 到最近 k 个参考细胞的距离**；分类器 softmax 置信度
    已证伪（把 OOD 肿瘤细胞自信误判、AUC 反转），**不用**。
  - **每平台独立参考强制**：microwell query 对 droplet 参考 AUC 崩到 ~0.05（距离反转）。
    平台未知 / 无匹配平台参考 → 跳过、不写 sidecar（R 端 detector 自然降级为空）。
  - B/T 良性特异度偏低 = 部分 kNN 池成分偏置 + 残余 latent 几何（配对检验：平衡系统性降 B/T FP
    但未抹平）。kNN 池平衡对 tumor 信号有**混合影响**（净利 droplet、微损 microwell 召回），非无害；
    默认开（缓解 B/T 特异度 + 净改善 droplet），属 shadow 权衡，激活前需重评。详见 PR scvi-balanced-knn-check。

两种模式：
  --mode train   一次性：从 configs/scvi_ood_training_samples.yaml 的健康 WBC 供体，
                 按平台各训一个 SCVI，缓存 model + ref latent + cell_type 到
                 <out_dir>/.scvi_ood_ref/<version>/<platform>/，更新 latest 软链。
  --mode score   每次 pipeline：遍历 config 样本，按 run_config 的 platform 配对参考，
                 冻结编码 bridge/ counts，算 latent-kNN 距离 → sidecar
                 <sid>/scvi_ood/scores.csv{barcode,ScVI_OOD_Score,ref_version,platform}。
                 **shadow 安全：捕获一切异常、始终 exit 0**，绝不拖垮 pipeline。

OOD 分数语义：越大 = 越不像参考良性流形（= 稀有细胞候选）。weight=0 时 R 端 detector
仅产出 cell_evidence_long 行（audit 可见），不进 Final_Subtype。
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

SCORE_COL = "ScVI_OOD_Score"
N_HVG = 2000
N_LATENT = 30
K_NN = 15
MAX_EPOCHS = 200
SEED = 0
# kNN 池按 cell_type 平衡（#2 配对检验：系统性降 B/T 假阳，但对 tumor 信号有混合影响——
# 净利 droplet、微损 microwell；非无害的权衡，shadow 默认开，激活前需重评）。每类封顶 = max(min, mult·k)。
BALANCE_KNN = True
KNN_CAP_MULT = 10
KNN_MIN_PER_TYPE = 50

TRAIN_MANIFEST_DEFAULT = "configs/scvi_ood_training_samples.yaml"


# ---------------------------------------------------------------------------
# 公共
# ---------------------------------------------------------------------------
def _load_config(config_path):
    from config_utils import load_config
    return load_config(config_path)


def _platform_of(sample_entry):
    """从 run_config 的样本块取 platform（authoritative）；归一化到 droplet/microwell/unknown。"""
    p = str((sample_entry or {}).get("platform", "")).lower()
    if "droplet" in p:
        return "droplet"
    if "microwell" in p:
        return "microwell"
    return p if p in ("droplet", "microwell") else "unknown"


def _platform_lookup_all(config):
    """id→platform：先扫 run_config_all_samples_* 快照（canonical id 键，覆盖全部历史样本），
    再用当前 config 补缺。train 模式的供体多在 all-samples 快照、不在精简 run_config，故必须如此。"""
    out = {}
    for cfg_path in sorted((REPO_ROOT / "configs").glob("run_config_all_samples_*.yaml"), reverse=True):
        try:
            d = yaml.safe_load(open(cfg_path, encoding="utf-8"))
        except Exception:
            continue
        for s in (d.get("samples") or []):
            if isinstance(s, dict) and s.get("id") and s["id"] not in out:
                out[s["id"]] = _platform_of(s)
    for s in (config.get("samples") or []):
        if isinstance(s, dict) and s.get("id") and s["id"] not in out:
            out[s["id"]] = _platform_of(s)
    return out


def _read_bridge_counts(sample_dir):
    """读 <sample_dir>/bridge/（10x mtx，原始 counts）→ AnnData（counts 在 .X 与 layers）。失败 None。"""
    import scanpy as sc
    bridge = Path(sample_dir) / "bridge"
    if not (bridge / "matrix.mtx.gz").exists():
        return None
    adata = sc.read_10x_mtx(str(bridge), var_names="gene_symbols")
    adata.var_names_make_unique()
    adata.layers["counts"] = adata.X.copy()
    return adata


def _panleuko_celltype(sample_dir, sid, barcodes):
    """读 processed/<sid>_infercnv_metadata.csv 的 PanLeuko_Class → cell_type（Ref_* 去前缀；其余 Unknown）。"""
    f = Path(sample_dir) / "processed" / f"{sid}_infercnv_metadata.csv"
    ct = pd.Series("Unknown", index=barcodes, dtype=object)
    if not f.exists():
        return ct
    im = pd.read_csv(f, index_col=0)
    if "PanLeuko_Class" not in im.columns:
        return ct
    pan = im["PanLeuko_Class"].astype(str)
    lab = pan.where(pan.str.startswith("Ref_"), "Unknown").str.replace("^Ref_", "", regex=True)
    lab = lab.replace({"Observation": "Unknown", "nan": "Unknown", "": "Unknown"})
    return lab.reindex(barcodes).fillna("Unknown")


def _balanced_pool_idx(labels, k_nn, cap_mult, min_per_type, seed):
    """按 cell_type 每类封顶的索引（用于平衡 kNN 池）。"""
    cap = max(min_per_type, cap_mult * k_nn)
    rng = np.random.default_rng(seed)
    keep = []
    for t in np.unique(labels):
        idx_t = np.where(labels == t)[0]
        if idx_t.size > cap:
            idx_t = rng.choice(idx_t, cap, replace=False)
        keep.append(idx_t)
    return np.sort(np.concatenate(keep))


def _ref_root(config, det_cfg):
    """参考根目录：det_cfg.reference_dir（含 latest 软链），否则 <out_dir>/.scvi_ood_ref/latest。"""
    rd = det_cfg.get("reference_dir")
    if rd:
        return Path(rd)
    return Path(config["out_dir"]) / ".scvi_ood_ref" / "latest"


# ---------------------------------------------------------------------------
# train 模式（一次性）
# ---------------------------------------------------------------------------
def train(config, manifest_path, log=print):
    import scvi
    import scanpy as sc
    import anndata as ad

    with open(manifest_path, "r", encoding="utf-8") as f:
        man = yaml.safe_load(f)
    version_tag = man.get("version_tag", "v_untagged")
    ts = man.get("training_samples", {})
    donor_ids = [s["id"] for grp in ts.values() for s in (grp or [])]

    # 平台映射：从 run_config_all_samples_* 快照解析（供体多不在精简 run_config）
    plat_of = _platform_lookup_all(config)
    out_root = Path(config["out_dir"])
    det_cfg = (config.get("malignancy_detectors") or {}).get("scvi_ood") or {}
    ref_root = det_cfg.get("reference_dir") or str(out_root / ".scvi_ood_ref" / "latest")
    version_dir = Path(ref_root).parent / version_tag

    # 按平台分组读供体
    by_plat = {"droplet": [], "microwell": []}
    for sid in donor_ids:
        plat = plat_of.get(sid, "unknown")
        if plat not in by_plat:
            log(f"[03c:train] {sid} 平台 {plat} 非 droplet/microwell — 跳过")
            continue
        adata = _read_bridge_counts(out_root / sid)
        if adata is None or adata.n_obs == 0:
            log(f"[03c:train] {sid} bridge 缺失/空 — 跳过")
            continue
        adata.obs["cell_type"] = _panleuko_celltype(out_root / sid, sid, adata.obs_names).values
        adata.obs["donor"] = sid
        by_plat[plat].append(adata)
        log(f"[03c:train] {sid}: {adata.n_obs} cells, platform={plat}")

    scvi.settings.seed = SEED
    for plat, parts in by_plat.items():
        if not parts:
            log(f"[03c:train] 平台 {plat} 无供体 — 跳过")
            continue
        ref = ad.concat(parts, join="inner", index_unique="-")
        ref.layers["counts"] = ref.X.copy()
        ref.X = ref.layers["counts"].copy()
        sc.pp.highly_variable_genes(ref, n_top_genes=N_HVG, flavor="seurat_v3", subset=True)
        scvi.model.SCVI.setup_anndata(ref, layer="counts")
        vae = scvi.model.SCVI(ref, n_latent=N_LATENT)
        vae.train(max_epochs=MAX_EPOCHS)
        ref_lat = vae.get_latent_representation()

        pdir = version_dir / plat
        pdir.mkdir(parents=True, exist_ok=True)
        vae.save(str(pdir / "model"), save_anndata=True, overwrite=True)
        np.save(pdir / "ref_latent.npy", ref_lat.astype(np.float32))
        np.save(pdir / "ref_celltype.npy", ref.obs["cell_type"].astype(str).to_numpy())
        with open(pdir / "manifest.yaml", "w", encoding="utf-8") as f:
            yaml.safe_dump({
                "version_tag": version_tag, "platform": plat,
                "n_ref_cells": int(ref.n_obs), "n_hvg": int(ref.n_vars),
                "n_latent": N_LATENT, "k_nn": K_NN, "max_epochs": MAX_EPOCHS, "seed": SEED,
                "balance_knn": BALANCE_KNN, "knn_cap_mult": KNN_CAP_MULT,
                "knn_min_per_type": KNN_MIN_PER_TYPE,
                "n_donors": len(parts),
                "scvi_version": scvi.__version__,
            }, f, allow_unicode=True, sort_keys=False)
        log(f"[03c:train] 平台 {plat}: {ref.n_obs} cells × {ref.n_vars} genes → {pdir}")

    # latest 软链
    latest = Path(ref_root)
    latest.parent.mkdir(parents=True, exist_ok=True)
    if latest.is_symlink() or latest.exists():
        try:
            latest.unlink()
        except OSError:
            pass
    try:
        latest.symlink_to(version_tag)
        log(f"[03c:train] latest -> {version_tag}")
    except OSError as e:
        log(f"[03c:train] WARN latest 软链失败({e})；请手动指向 {version_dir}")
    return str(version_dir)


# ---------------------------------------------------------------------------
# score 模式（每次 pipeline；shadow 安全）
# ---------------------------------------------------------------------------
def _load_platform_ref(ref_root, platform):
    """加载某平台参考 → (vae, kNN, ref_version)。缺失/失败返回 None。"""
    import scvi
    from sklearn.neighbors import NearestNeighbors
    pdir = Path(ref_root) / platform
    if not (pdir / "model").is_dir() or not (pdir / "ref_latent.npy").exists():
        return None
    man = {}
    if (pdir / "manifest.yaml").exists():
        man = yaml.safe_load(open(pdir / "manifest.yaml", encoding="utf-8")) or {}
    vae = scvi.model.SCVI.load(str(pdir / "model"))
    ref_lat = np.load(pdir / "ref_latent.npy")
    pool_idx = np.arange(ref_lat.shape[0])
    if man.get("balance_knn", BALANCE_KNN) and (pdir / "ref_celltype.npy").exists():
        labels = np.load(pdir / "ref_celltype.npy", allow_pickle=True).astype(str)
        pool_idx = _balanced_pool_idx(labels, man.get("k_nn", K_NN),
                                      man.get("knn_cap_mult", KNN_CAP_MULT),
                                      man.get("knn_min_per_type", KNN_MIN_PER_TYPE), SEED)
    nn = NearestNeighbors(n_neighbors=man.get("k_nn", K_NN)).fit(ref_lat[pool_idx])
    return vae, nn, man.get("version_tag", "unknown")


def score_one(sid, sample_entry, config, ref_root, ref_cache, log=print):
    """
    对单样本打分并写 sidecar。任何问题 → 不写、log、返回 False。

    **陈旧 sidecar 安全（review B1）**：进入即删除任何已存在的 scvi_ood/scores.csv，
    且只在成功时原子写（temp + os.replace）。故"跳过/失败"绝不留下上一次的陈旧 sidecar，
    R 端不会消费一个本次 run 已主动跳过的产物。
    """
    out_root = Path(config["out_dir"])
    sample_dir = out_root / sid
    out_path = sample_dir / "scvi_ood" / "scores.csv"

    # 进入即清除陈旧 sidecar（任何后续 return False 都保证无残留）
    if out_path.exists():
        try:
            out_path.unlink()
        except OSError:
            pass

    platform = _platform_of(sample_entry)
    if platform not in ("droplet", "microwell"):
        log(f"[03c:score] {sid} 平台未知({platform}) — 跳过（清除陈旧 sidecar、不写新）")
        return False
    if platform not in ref_cache:
        ref_cache[platform] = _load_platform_ref(ref_root, platform)
    ref = ref_cache[platform]
    if ref is None:
        log(f"[03c:score] {sid}: 平台 {platform} 无匹配参考（{ref_root}）— 跳过（绝不跨平台打分）")
        return False
    vae, nn, ref_version = ref

    adata = _read_bridge_counts(sample_dir)
    if adata is None or adata.n_obs == 0:
        log(f"[03c:score] {sid}: bridge 缺失/空 — 跳过")
        return False
    adata.X = adata.layers["counts"].copy()
    import scvi
    scvi.model.SCVI.prepare_query_anndata(adata, vae)        # 仅对齐基因，无 surgery
    q_lat = vae.get_latent_representation(adata)             # 冻结编码器
    dist = nn.kneighbors(q_lat, return_distance=True)[0].mean(axis=1)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(".csv.tmp")
    pd.DataFrame({
        "barcode": adata.obs_names,
        SCORE_COL: dist.astype(np.float32),
        "ref_version": ref_version,
        "platform": platform,
    }).to_csv(tmp, index=False)
    os.replace(tmp, out_path)                                 # 原子落盘
    log(f"[03c:score] {sid}: {adata.n_obs} cells, platform={platform}, "
        f"ref={ref_version}, dist[min/med/max]="
        f"{dist.min():.2f}/{np.median(dist):.2f}/{dist.max():.2f} → scvi_ood/scores.csv")
    return True


def score(config, log=print):
    """遍历 config 样本打分。shadow 安全：每样本独立 try，整体不抛。"""
    det_cfg = (config.get("malignancy_detectors") or {}).get("scvi_ood") or {}
    if not det_cfg.get("enabled", False):
        log("[03c:score] scvi_ood 检测器未启用 — 跳过")
        return
    ref_root = _ref_root(config, det_cfg)
    if not Path(ref_root).exists():
        log(f"[03c:score] 参考目录 {ref_root} 不存在（--mode train 未跑）— 全部跳过，shadow no-op")
        return
    ref_cache = {}
    n_ok = 0
    for s in (config.get("samples") or []):
        sid = s.get("id")
        if not sid:
            continue
        try:
            n_ok += int(score_one(sid, s, config, ref_root, ref_cache, log=log))
        except Exception as e:
            log(f"[03c:score] {sid}: 打分失败（非致命，shadow no-op）: {e}")
    log(f"[03c:score] 完成 — {n_ok} 个样本写出 scvi_ood/scores.csv")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _main():
    ap = argparse.ArgumentParser(description="scVI OOD 检测器（train/score；见模块 docstring）")
    ap.add_argument("--mode", choices=["train", "score"], required=True)
    ap.add_argument("--config", default=None, help="管线 config（默认走 config_utils 的 env/默认）")
    ap.add_argument("--manifest", default=TRAIN_MANIFEST_DEFAULT, help="train 模式的供体清单 yaml")
    args = ap.parse_args()

    if args.mode == "train":
        config = _load_config(args.config)
        train(config, args.manifest, log=print)
        sys.exit(0)
    # score：shadow 安全，连 config 加载在内的任何异常都 exit 0，绝不拖垮 pipeline（set -e）
    try:
        config = _load_config(args.config)
        score(config, log=print)
    except Exception as e:
        print(f"[03c:score] 顶层失败（非致命，shadow no-op）: {e}")
    sys.exit(0)


if __name__ == "__main__":
    _main()
