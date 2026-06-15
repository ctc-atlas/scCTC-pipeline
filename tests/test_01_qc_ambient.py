import os
import json
import yaml
import scanpy as sc
import pandas as pd
import numpy as np
from sklearn.metrics import confusion_matrix

sc.settings.verbosity = 0


def robust_upper(values, n_mads=3, min_floor=0.0, max_cap=None):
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


def robust_lower(values, n_mads=3, min_floor=0.0, hard_ceiling=None):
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

def load_config(config_path="configs/run_config.yaml"):
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)

def run_rec_test_for_sample(sample_info, config):
    sid = sample_info['id']
    platform = sample_info.get('platform', 'droplet')
    
    unfilt_dir = os.path.join("data", "processed", sid, "unfiltered_clean_matrix")
    meta_path = os.path.join(unfilt_dir, "metadata.csv")
    
    if not os.path.exists(unfilt_dir) or not os.path.exists(meta_path):
        print(f"Skipping {sid}: Run R pipeline first to generate unfiltered matrices.")
        return None

    print(f"--- Running QC Reconciliation Test for {sid} ---")
    adata = sc.read_10x_mtx(unfilt_dir, var_names='gene_symbols', cache=True)
    adata.var_names_make_unique()
    
    mt_pattern = config['platform_params'][platform]['mt.pattern'].replace('^', '')
    adata.var['mt'] = adata.var_names.str.startswith(mt_pattern)
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
    
    adata_temp = adata.copy()
    sc.pp.normalize_total(adata_temp, target_sum=1e4)
    sc.pp.log1p(adata_temp)
    
    neut_markers = config['qc_thresholds']['rescue']['neutrophil_markers']
    ctc_markers = config['qc_thresholds']['rescue']['ctc_epithelial_markers']
    
    valid_neut = [g for g in neut_markers if g in adata_temp.var_names]
    valid_ctc = [g for g in ctc_markers if g in adata_temp.var_names]
    
    def calc_mean_score(adata_t, genes):
        if not genes: return np.zeros(adata_t.n_obs)
        return adata_t[:, genes].X.mean(axis=1).A1 if hasattr(adata_t[:, genes].X, "A1") else adata_t[:, genes].X.mean(axis=1)

    adata.obs['Neutrophil_Score_Py'] = calc_mean_score(adata_temp, valid_neut)
    adata.obs['EpCAM_Score_Py'] = calc_mean_score(adata_temp, valid_ctc)
    
    dyn_cfg = config['qc_thresholds'].get('adaptive', {})
    platform_gene_floor = config['platform_params'][platform]['min.features']
    base_max_mt = config['qc_thresholds']['max_mt_percent']
    base_min_feat = config['qc_thresholds']['min_nfeature']
    rescue_max_mt = config['qc_thresholds']['rescue']['rescue_max_mt']
    rescue_min_feat = config['qc_thresholds']['rescue']['rescue_min_nfeature']
    min_feat = robust_lower(
        adata.obs['n_genes_by_counts'].values,
        n_mads=dyn_cfg.get('gene_floor_n_mads', 3),
        min_floor=platform_gene_floor,
        hard_ceiling=base_min_feat,
    )
    max_mt = robust_upper(
        adata.obs['pct_counts_mt'].values,
        n_mads=dyn_cfg.get('mt_ceiling_n_mads', 3),
        min_floor=base_max_mt,
        max_cap=rescue_max_mt,
    )
    rescue_score_floor = config['thresholds'].get('rescue_score_floor', config['thresholds'].get('rescue_score', 0.5) / 4.0)
    epi_rescue_thr = robust_upper(
        adata.obs['EpCAM_Score_Py'].values,
        n_mads=dyn_cfg.get('rescue_score_n_mads', 4),
        min_floor=rescue_score_floor,
    )
    neu_rescue_thr = robust_upper(
        adata.obs['Neutrophil_Score_Py'].values,
        n_mads=dyn_cfg.get('rescue_score_n_mads', 4),
        min_floor=rescue_score_floor,
    )
    rescue_min_feat_eff = robust_lower(
        adata.obs['n_genes_by_counts'].values,
        n_mads=dyn_cfg.get('rescue_gene_floor_n_mads', 4),
        min_floor=min(platform_gene_floor, rescue_min_feat),
        hard_ceiling=rescue_min_feat,
    )
    
    base_pass = (adata.obs['pct_counts_mt'] <= max_mt) & (adata.obs['n_genes_by_counts'] >= min_feat)
    rescue_ctc = (adata.obs['pct_counts_mt'] > max_mt) & (adata.obs['pct_counts_mt'] <= rescue_max_mt) & (adata.obs['EpCAM_Score_Py'] > epi_rescue_thr)
    rescue_neut = (adata.obs['n_genes_by_counts'] < min_feat) & (adata.obs['n_genes_by_counts'] >= rescue_min_feat_eff) & (adata.obs['Neutrophil_Score_Py'] > neu_rescue_thr)
    
    adata.obs['QC_Pass_Py'] = base_pass | rescue_ctc | rescue_neut
    
    r_meta = pd.read_csv(meta_path, index_col=0)
    common_barcodes = adata.obs.index.intersection(r_meta.index)
    adata = adata[common_barcodes]
    r_meta = r_meta.loc[common_barcodes]
    
    r_pass = r_meta['QC_Pass'].astype(bool)
    py_pass = adata.obs['QC_Pass_Py'].astype(bool)
    cm = confusion_matrix(r_pass, py_pass)
    match_rate = (r_pass == py_pass).mean() * 100
    
    res = {
        "sample": sid,
        "total_cells_evaluated": len(common_barcodes),
        "r_passed": int(r_pass.sum()),
        "py_passed": int(py_pass.sum()),
        "concordance_rate_pct": float(round(match_rate, 2)),
        "confusion_matrix": cm.tolist()
    }
    return res

if __name__ == "__main__":
    config = load_config()
    os.makedirs("tests/baselines", exist_ok=True)
    baselines = {}
    
    for s in config['samples']:
        res = run_rec_test_for_sample(s, config)
        if res:
            baselines[s['id']] = res
            print(f"[{s['id']}] Concordance: {res['concordance_rate_pct']}%")
            
    with open("tests/baselines/test_01_qc_ambient_baseline.json", "w") as f:
        json.dump(baselines, f, indent=4)
        print("Saved baseline answers to tests/baselines/test_01_qc_ambient_baseline.json")
