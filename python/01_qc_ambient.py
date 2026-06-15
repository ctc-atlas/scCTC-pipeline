"""
V12 §0：质控与 ambient 相关步骤（rare_cell_strategy_v12.md）。

- §0.1：CellBender 主路径（GPU→CPU→raw 三级降级）；CellBender 两级失败
        后加载原始矩阵并告警。DecontX 当前未实现（future-work 候选，详见
        docs/rare_cell_strategy_v12.md §0.1 的说明块）。
- §0.2：线粒体比例与基因检出数阈值过滤。
- §0.3：非线性挽救 — 高 MT + 上皮/CTC 标记豁免；低基因数 + 中性粒标记豁免（不受最低基因数限制）。
"""
import os
import subprocess
import numpy as np
import scanpy as sc
import warnings
from pathlib import Path
from scipy.sparse import issparse


def _robust_upper(values, n_mads=3, min_floor=0.0, max_cap=None):
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return min_floor
    med = float(np.median(finite))
    mad = float(np.median(np.abs(finite - med))) * 1.4826
    threshold = max(min_floor, med + (n_mads * mad))
    if max_cap is not None:
        threshold = min(threshold, max_cap)
    return threshold


def _robust_lower(values, n_mads=3, min_floor=0.0, hard_ceiling=None):
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return min_floor
    med = float(np.median(finite))
    mad = float(np.median(np.abs(finite - med))) * 1.4826
    threshold = max(min_floor, med - (n_mads * mad))
    if hard_ceiling is not None:
        threshold = min(threshold, hard_ceiling)
    return threshold


def _prepare_cellbender_input(cb_input_dir: str, staging_dir: str) -> str:
    # CellBender 0.3.0 版本检测只认 features.tsv.gz（v3）；STARsolo 输出未压缩的
    # features.tsv，导致 CB 误判为 v2 并找不存在的 genes.tsv。
    # 在 staging_dir 创建 symlink 将 features.tsv 暴露为 genes.tsv；CB v2 parser
    # 用 np.genfromtxt 只取前两列，第三列 feature_type 被忽略，数据无损失。
    # 已有 genes.tsv（v2 原生）或 features.tsv.gz（v3 压缩）时直接用原目录。
    features_path    = os.path.join(cb_input_dir, "features.tsv")
    features_gz_path = os.path.join(cb_input_dir, "features.tsv.gz")
    genes_path       = os.path.join(cb_input_dir, "genes.tsv")

    if not os.path.isfile(features_path) or os.path.isfile(genes_path) or os.path.isfile(features_gz_path):
        return cb_input_dir

    os.makedirs(staging_dir, exist_ok=True)
    for src_name, dst_name in [
        ("matrix.mtx",   "matrix.mtx"),
        ("barcodes.tsv", "barcodes.tsv"),
        ("features.tsv", "genes.tsv"),
    ]:
        src = os.path.join(cb_input_dir, src_name)
        dst = os.path.join(staging_dir, dst_name)
        if os.path.isfile(src) and not os.path.exists(dst):
            os.symlink(os.path.abspath(src), dst)

    return staging_dir


def _raw_matrix_dir(matrix_dir: str) -> str:
    path = Path(matrix_dir)
    if path.name == "filtered":
        return str(path.with_name("raw"))
    return str(path)


def _run_logged_subprocess(cmd, v10_log, label):
    result = subprocess.run(cmd, check=False, capture_output=True, text=True)
    for stream_name, text in (("stdout", result.stdout), ("stderr", result.stderr)):
        lines = [line for line in (text or "").splitlines() if line.strip()]
        for line in lines[-20:]:
            v10_log.info(f"[{label} {stream_name}] {line}")
    return result


def _run_cellbender(cb_input_dir, cb_h5_base, cb_h5_filtered, staging_dir, config, v10_log):
    """Run CellBender GPU first, then CPU fallback; return True when filtered H5 exists."""
    os.makedirs(os.path.dirname(cb_h5_base), exist_ok=True)
    if os.path.exists(cb_h5_filtered):
        v10_log.info(f"[CellBender] output already exists, skipping retraining: {cb_h5_filtered}")
        return True

    prepared_input_dir = _prepare_cellbender_input(cb_input_dir, staging_dir)
    v10_log.info(f"[CellBender] input dir: {prepared_input_dir}")

    cb_cfg = config.get('thresholds', {}).get('cellbender', {})
    fpr = cb_cfg.get('fpr', 0.01)
    epochs_gpu = cb_cfg.get('epochs_gpu', 150)
    epochs_cpu = cb_cfg.get('epochs_cpu', 100)

    cmd_gpu = [
        "cellbender", "remove-background", "--input", prepared_input_dir,
        "--output", cb_h5_base, "--cuda", "--fpr", str(fpr), "--epochs", str(epochs_gpu),
    ]
    v10_log.info(f"[CellBender] GPU run: {' '.join(cmd_gpu)}")
    result = _run_logged_subprocess(cmd_gpu, v10_log, "CellBender GPU")

    if result.returncode == 0 and os.path.exists(cb_h5_filtered):
        v10_log.info("[CellBender] GPU successful.")
        return True

    v10_log.warning("[CellBender] GPU failed. Activating CPU fallback...")
    cmd_cpu = [
        "cellbender", "remove-background", "--input", prepared_input_dir,
        "--output", cb_h5_base, "--fpr", str(fpr), "--epochs", str(epochs_cpu),
    ]
    result_cpu = _run_logged_subprocess(cmd_cpu, v10_log, "CellBender CPU")
    if result_cpu.returncode == 0 and os.path.exists(cb_h5_filtered):
        v10_log.info("[CellBender] CPU mode succeeded.")
        return True

    v10_log.error("[CellBender] GPU + CPU both failed; no filtered H5 produced.")
    return False


def run_cellbender_only(sid, sample_info, config, v10_log, out_dir):
    """
    V12 §0.1 Phase A：仅运行 CellBender，写出 filtered h5，不做 QC。

    供 run_preprocess.sh 的 `--cellbender-only` 模式调用。

    返回值：
      - 成功：filtered h5 路径（str）
      - 失败/跳过：None
    """
    skip = config.get('pipeline_flags', {}).get('skip_cellbender', False)
    if skip:
        v10_log.warning("[CellBender] skip_cellbender=true — 跳过 CellBender 步骤。")
        return None

    # CellBender 需要 raw feature-barcode matrix
    cb_input_dir = sample_info.get('matrix_raw') or sample_info.get('matrix_dir', '')
    cb_input_dir = _raw_matrix_dir(cb_input_dir)

    cb_h5_base = os.path.join(out_dir, "cellbender", f"{sid}_out.h5")
    cb_h5_filtered = os.path.join(out_dir, "cellbender", f"{sid}_out_filtered.h5")
    staging_dir = os.path.join(out_dir, "cellbender", f"{sid}_staging")
    if not _run_cellbender(cb_input_dir, cb_h5_base, cb_h5_filtered, staging_dir, config, v10_log):
        return None

    return cb_h5_filtered


def run_qc_from_h5(sid, sample_info, config, v10_log, out_dir):
    """
    V12 §0.2–§0.3 Phase B1：从已有 CellBender h5 加载，运行 QC + 挽救，返回 adata。

    供 run_qc_pileup.sh 的 `--qc-only` 模式调用（跳过 CellBender）。

    skip_cellbender=false 时 h5 必须存在；缺失则 raise FileNotFoundError（不 fallback）。
    skip_cellbender=true 时直接读 raw matrix（有意跳过 CellBender 的配置）。
    """
    cb_h5_filtered = os.path.join(out_dir, "cellbender", f"{sid}_out_filtered.h5")
    skip_cb = config.get('pipeline_flags', {}).get('skip_cellbender', False)

    if skip_cb:
        matrix_dir = _raw_matrix_dir(sample_info.get('matrix_raw') or sample_info.get('matrix_dir', ''))
        v10_log.warning(
            f"[QC] skip_cellbender=true — 直接加载 raw matrix: {matrix_dir}"
        )
        adata = sc.read_10x_mtx(matrix_dir, var_names='gene_symbols', cache=True)
        adata.var_names_make_unique()
    elif not os.path.exists(cb_h5_filtered):
        raise FileNotFoundError(
            f"[QC] CellBender h5 不存在: {cb_h5_filtered}\n"
            f"  --qc-only 模式要求 Phase A 已完成。请先运行 run_preprocess.sh。"
        )
    else:
        import h5py
        try:
            with h5py.File(cb_h5_filtered, 'r'):
                pass
        except Exception as exc:
            raise OSError(
                f"[QC] CellBender h5 无法读取（可能写入不完整）: {cb_h5_filtered}\n"
                f"  原因: {exc}\n"
                f"  请删除该文件并重新运行 run_preprocess.sh。"
            ) from exc
        v10_log.info(f"[QC] 加载 CellBender h5: {cb_h5_filtered}")
        adata = _read_cellbender_h5(cb_h5_filtered, v10_log)
        adata.var_names_make_unique()

    qc_config = dict(config)
    qc_config['current_platform'] = sample_info.get('platform', 'unknown')
    adata = _run_standard_qc_with_rescue(adata, qc_config, v10_log)
    return adata


def run_cellbender_or_fallback(sid, sample_info, config, v10_log, out_dir):
    """
    V12 §0.1 ambient RNA 脱污染 —— CellBender 主路径（完整模式：CellBender + QC）。

    降级顺序：CellBender GPU (``--cuda --epochs=<epochs_gpu>``)
             → CellBender CPU (``--epochs=<epochs_cpu>``)
             → 加载未脱污染的 raw 矩阵并 WARN.

    DecontX 当前**未实现**；若前两级 CellBender 均失败，不再尝试第二种
    脱污染方案，直接落回 raw 矩阵并打 WARNING。这与
    ``docs/rare_cell_strategy_v12.md §0.1`` 的描述一致。

    随后调用 §0.2–§0.3 的 QC 与挽救逻辑。

    拆分版本参见：
      - run_cellbender_only()  — 仅 CellBender（Phase A）
      - run_qc_from_h5()       — 仅 QC（Phase B1）
    """
    skip = config.get('pipeline_flags', {}).get('skip_cellbender', False)
    cb_input_dir = sample_info.get('matrix_raw') or sample_info.get('matrix_dir', '')
    cb_input_dir = _raw_matrix_dir(cb_input_dir)

    cb_h5_base = os.path.join(out_dir, "cellbender", f"{sid}_out.h5")
    cb_h5_filtered = os.path.join(out_dir, "cellbender", f"{sid}_out_filtered.h5")

    if not skip:
        staging_dir = os.path.join(out_dir, "cellbender", f"{sid}_staging")
        _run_cellbender(cb_input_dir, cb_h5_base, cb_h5_filtered, staging_dir, config, v10_log)

    if not skip and os.path.exists(cb_h5_filtered):
        v10_log.info(f"Loading heavily-denoised CellBender matrix: {cb_h5_filtered}")
        adata = _read_cellbender_h5(cb_h5_filtered, v10_log)
        adata.var_names_make_unique()
    else:
        v10_log.warning("DECONTAMINATION SKIPPED — CellBender GPU/CPU both failed (V12 doc §0.1 "
                        "mandates CellBender; DecontX path is future-work and not implemented). "
                        "Results may contain ambient RNA contamination. Loading raw matrix.")
        fallback_dir = cb_input_dir or sample_info['matrix_dir']
        v10_log.warning(f"[CellBender] fallback matrix dir: {fallback_dir}")
        adata = sc.read_10x_mtx(fallback_dir, var_names='gene_symbols', cache=True)
        adata.var_names_make_unique()

    qc_config = dict(config)
    qc_config['current_platform'] = sample_info.get('platform', 'unknown')
    adata = _run_standard_qc_with_rescue(adata, qc_config, v10_log)
    return adata


def _run_standard_qc_with_rescue(adata, config, v10_log):
    """
    V12 §0.2–§0.3：常规 MT/基因数 QC，并对凋亡态 CTC 与低转录中性粒细胞做并集保留（非线性挽救）。
    """
    qc_cfg = config.get('qc_thresholds', {})
    dyn_cfg = qc_cfg.get('adaptive', {})
    platform = config.get('platform_params', {}).get(config.get('current_platform', ''), {})
    platform_gene_floor = platform.get('min.features', 200)
    base_max_mt = qc_cfg.get('max_mt_percent', 10)
    base_min_nfeature = qc_cfg.get('min_nfeature', 500)
    rescue_cfg = qc_cfg.get('rescue', {})
    rescue_max_mt = rescue_cfg.get('rescue_max_mt', 25)
    rescue_min_nfeature = rescue_cfg.get('rescue_min_nfeature', 200)

    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

    thr = config.get('thresholds', {})
    min_cells_gene = thr.get('filter_genes_min_cells', 3)

    n_before = adata.n_obs
    sc.pp.filter_genes(adata, min_cells=min_cells_gene)

    # Log markers that were configured but absent from this matrix so that
    # silently-degraded rescue gates (0 score vectors) don't get missed.
    configured_epi = list(rescue_cfg.get('ctc_epithelial_markers', []) or [])
    configured_neu = list(rescue_cfg.get('neutrophil_markers', []) or [])
    configured_ne  = list(rescue_cfg.get('ne_ctc_markers', []) or [])
    epi_markers = [g for g in configured_epi if g in adata.var_names]
    neu_markers = [g for g in configured_neu if g in adata.var_names]
    ne_markers  = [g for g in configured_ne  if g in adata.var_names]
    missing_epi = sorted(set(configured_epi) - set(epi_markers))
    missing_neu = sorted(set(configured_neu) - set(neu_markers))
    missing_ne  = sorted(set(configured_ne)  - set(ne_markers))
    if configured_epi and not epi_markers:
        v10_log.warning(
            "[Rescue] None of the configured CTC epithelial markers are present in the matrix "
            f"(configured={configured_epi}); epithelial rescue gate is effectively disabled."
        )
    elif missing_epi:
        v10_log.warning(f"[Rescue] Missing CTC epithelial markers ignored: {missing_epi}")
    if configured_neu and not neu_markers:
        v10_log.warning(
            "[Rescue] None of the configured neutrophil markers are present in the matrix "
            f"(configured={configured_neu}); neutrophil rescue gate is effectively disabled."
        )
    elif missing_neu:
        v10_log.warning(f"[Rescue] Missing neutrophil markers ignored: {missing_neu}")
    if configured_ne and not ne_markers:
        v10_log.warning(
            "[Rescue] None of the configured NE CTC markers are present in the matrix "
            f"(configured={configured_ne}); NE rescue gate is effectively disabled."
        )
    elif missing_ne:
        v10_log.warning(f"[Rescue] Missing NE CTC markers ignored: {missing_ne}")

    row_sums = adata.X.sum(axis=1)
    row_sums = np.asarray(row_sums).flatten()
    row_sums[row_sums == 0] = 1

    def _raw_mean_score(genes):
        """用 raw-like 每万分子表达均值近似 EpCAM/Neutrophil 轴，便于在 log 归一化前做挽救门控。"""
        if not genes:
            return np.zeros(adata.n_obs)
        mat = adata[:, genes].X
        if issparse(mat):
            mat = mat.toarray()
        return (mat.sum(axis=1) / row_sums) * 1e4

    epi_score = _raw_mean_score(epi_markers)
    neu_score = _raw_mean_score(neu_markers)
    ne_score  = _raw_mean_score(ne_markers)

    mt_pct = adata.obs['pct_counts_mt'].values
    n_genes = adata.obs['n_genes_by_counts'].values

    min_nfeature = _robust_lower(
        n_genes,
        n_mads=dyn_cfg.get('gene_floor_n_mads', 3),
        min_floor=platform_gene_floor,
        hard_ceiling=base_min_nfeature,
    )
    max_mt = _robust_upper(
        mt_pct,
        n_mads=dyn_cfg.get('mt_ceiling_n_mads', 3),
        min_floor=base_max_mt,
        max_cap=rescue_max_mt,
    )
    rescue_score_floor = thr.get('rescue_score_floor', thr.get('rescue_score', 0.5) / 4.0)
    epi_rescue_score = _robust_upper(
        epi_score,
        n_mads=dyn_cfg.get('rescue_score_n_mads', 4),
        min_floor=rescue_score_floor,
    )
    neu_rescue_score = _robust_upper(
        neu_score,
        n_mads=dyn_cfg.get('rescue_score_n_mads', 4),
        min_floor=rescue_score_floor,
    )
    ne_rescue_score = _robust_upper(
        ne_score,
        n_mads=dyn_cfg.get('rescue_score_n_mads', 4),
        min_floor=rescue_score_floor,
    )
    rescue_min_nfeature_eff = _robust_lower(
        n_genes,
        n_mads=dyn_cfg.get('rescue_gene_floor_n_mads', 4),
        min_floor=min(platform_gene_floor, rescue_min_nfeature),
        hard_ceiling=rescue_min_nfeature,
    )

    standard_pass = (mt_pct <= max_mt) & (n_genes >= min_nfeature)

    # §0.3：高 MT 但上皮强，或 NE 强（SCLC 凋亡态）→ 凋亡 CTC 通道，允许超过全局 max_mt
    high_mt = (mt_pct > max_mt) & (mt_pct <= rescue_max_mt)
    ctc_rescue = high_mt & ((epi_score > epi_rescue_score) | (ne_score > ne_rescue_score))
    # §0.3：基因数低于 floor 但中性粒轴强 → 低转录粒细胞豁免
    neu_rescue = (n_genes < min_nfeature) & (n_genes >= rescue_min_nfeature_eff) & (neu_score > neu_rescue_score)

    keep = standard_pass | ctc_rescue | neu_rescue

    n_ctc_rescued = int(ctc_rescue.sum()) - int((ctc_rescue & standard_pass).sum())
    n_neu_rescued = int(neu_rescue.sum()) - int((neu_rescue & standard_pass).sum())
    ne_only_rescued = high_mt & (ne_score > ne_rescue_score) & ~(epi_score > epi_rescue_score)
    n_ne_rescued = int(ne_only_rescued.sum()) - int((ne_only_rescued & standard_pass).sum())

    v10_log.info(
        f"Standard QC pass: {int(standard_pass.sum())} cells "
        f"(MT<={max_mt:.2f}%, genes>={min_nfeature:.0f}; dynamic from current run)"
    )
    v10_log.info(
        f"Apoptotic CTC rescue: {n_ctc_rescued} cells "
        f"(high-MT but epithelial rescue score>{epi_rescue_score:.3f}, cap {rescue_max_mt:.2f}%)"
    )
    v10_log.info(
        f"Apoptotic NE-CTC rescue: {n_ne_rescued} cells "
        f"(high-MT but NE rescue score>{ne_rescue_score:.3f}, cap {rescue_max_mt:.2f}%)"
    )
    v10_log.info(
        f"Low-transcript neutrophil rescue: {n_neu_rescued} cells "
        f"(genes>={rescue_min_nfeature_eff:.0f}, neutrophil rescue score>{neu_rescue_score:.3f})"
    )

    adata = adata[keep].copy()
    v10_log.info(f"Post-QC+Rescue: {adata.n_obs} cells retained (from {n_before})")
    return adata


def _read_cellbender_h5(filepath, v10_log):
    """
    CellBender H5 多版本兼容读取：先 scanpy，再 h5py 直读（不同 genome key）。

    与 V12 章节无关，属于 IO 鲁棒性。
    """
    import h5py
    import scipy.sparse as sp
    import pandas as pd
    import anndata as ad
    import numpy as np

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            adata = sc.read_10x_h5(filepath, gex_only=False)
        if adata.n_vars > 0:
            v10_log.info(f"CellBender H5 loaded via read_10x_h5: {adata.shape}")
            return adata
    except Exception as e:
        v10_log.warning(f"read_10x_h5 failed: {e}")

    v10_log.info("Falling back to direct h5py read for CellBender format...")
    with h5py.File(filepath, 'r') as f:
        top_keys = list(f.keys())
        v10_log.info(f"H5 top-level keys: {top_keys}")

        matrix_key = 'matrix' if 'matrix' in top_keys else top_keys[0]
        mat = f[matrix_key]

        data   = mat['data'][:]
        indices = mat['indices'][:]
        indptr  = mat['indptr'][:]
        shape   = tuple(mat['shape'][:])  # (genes, barcodes) in 10x format

        X = sp.csr_matrix((data, indices, indptr), shape=(shape[1], shape[0]))

        barcodes = [b.decode() if isinstance(b, bytes) else b
                    for b in mat['barcodes'][:]]

        feat = mat['features'] if 'features' in mat else mat.get('gene_names', None)
        if feat is not None and hasattr(feat, 'keys') and 'name' in feat:
            gene_names = [g.decode() if isinstance(g, bytes) else g for g in feat['name'][:]]
        elif feat is not None and hasattr(feat, 'keys') and 'id' in feat:
            gene_names = [g.decode() if isinstance(g, bytes) else g for g in feat['id'][:]]
        else:
            gene_names = [str(g.decode() if isinstance(g, bytes) else g)
                         for g in (feat[:] if feat is not None else [])]

    obs = pd.DataFrame(index=barcodes)
    var = pd.DataFrame(index=gene_names)
    adata = ad.AnnData(X=X, obs=obs, var=var)
    v10_log.info(f"CellBender H5 loaded via h5py fallback: {adata.shape}")
    return adata
