# python/rec_test_doublet.py
import os
import json
import yaml
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import confusion_matrix

sc.settings.verbosity = 0

def load_config(config_path="configs/run_config.yaml"):
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)

def run_rec_test_for_sample(sample_info, config):
    sid = sample_info['id']
    
    in_file = os.path.join("results", "processed_py", f"{sid}_QC.h5ad")
    meta_path = os.path.join("results", "processed", f"{sid}_doublet_metadata.csv")
    
    if not os.path.exists(in_file) or not os.path.exists(meta_path):
        print(f"Skipping {sid}: Missing {in_file} or metadata {meta_path}")
        return None

    print(f"--- Running Doublet Reconciliation Test for {sid} ---")
    adata = sc.read_h5ad(in_file)
    expected_rate = config['doublet_rescue']['expected_doublet_rate']
    sc.pp.scrublet(adata, expected_doublet_rate=expected_rate)
    adata.obs['Scrublet_Doublet'] = adata.obs['predicted_doublet'].astype(bool)
    
    r_meta = pd.read_csv(meta_path, index_col=0)
    common = adata.obs.index.intersection(r_meta.index)
    adata = adata[common]
    r_meta = r_meta.loc[common]
    
    py_doub = adata.obs['Scrublet_Doublet']
    r_doub = (r_meta['scDblFinder_class'] == "doublet")
    cm = confusion_matrix(r_doub, py_doub)
    
    intersect = (r_doub & py_doub).sum()
    union = (r_doub | py_doub).sum()
    iou = float(round((intersect / union) * 100, 2)) if union > 0 else 0.0
    
    res = {
        "sample": sid,
        "total_cells_evaluated": len(common),
        "r_doublets": int(r_doub.sum()),
        "py_doublets": int(py_doub.sum()),
        "iou_similarity_pct": iou,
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
            print(f"[{s['id']}] Doublet IoU Match: {res['iou_similarity_pct']}%")
            
    with open("tests/baselines/test_02_doublet_rescue_baseline.json", "w") as f:
        json.dump(baselines, f, indent=4)
        print("Saved baseline answers to tests/baselines/test_02_doublet_rescue_baseline.json")
