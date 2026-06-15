#!/usr/bin/env python3
"""Generate run_config_full.yaml with all 43 available samples."""
import os
import yaml, os, sys

BASE = "/path/to/raw-matrices"

samples = [
    # ===== dapu (platform: droplet) =====
    {"id": "CTC-20260101-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/CTC-20260101-1/CTC_20260101_1/filtered",
     "disease": "Unknown", "target_tumor_type": "colorectal_cancer",
     "patient_id": "Unknown_Dapu_20260101-1"},
    {"id": "CTC_20260102_1_dapu", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/CTC_20260102_1_dapu/filtered",
     "disease": "Unknown", "target_tumor_type": "colorectal_cancer",
     "patient_id": "Unknown_Dapu_20260102-1"},
    {"id": "WBC-20250616-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250616-1/WBC_20250616_1/filtered",
     "disease": "Healthy Donor (WBC + SW620 Spike)", "target_tumor_type": "colorectal_cancer",
     "patient_id": "HD_Dapu_20250616-1"},
    {"id": "WBC-20250616-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250616-2/WBC_20250616_2/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250616-2"},
    {"id": "WBC-20250616-4", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250616-4/resultstopcell/starsolo/WBC-0616-4/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250616-4"},
    {"id": "WBC-20250702-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250702-1/WBC_20250702_1/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250702-1"},
    {"id": "WBC-20250725-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250725-1/WBC_20250725_1/filtered",
     "disease": "Healthy Donor (WBC + HeLa Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250725-1"},
    {"id": "WBC-20250725-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250725-2/WBC_20250725_2/filtered",
     "disease": "Healthy Donor (WBC + HeLa Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250725-2"},
    {"id": "WBC-20250821-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250821-1/WBC_20250821_1/filtered",
     "disease": "Healthy Donor (WBC washed)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250821-1"},
    {"id": "WBC-20250821-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250821-2/WBC_20250821_2/filtered",
     "disease": "Healthy Donor (WBC washed, low viability)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250821-2"},
    {"id": "WBC-20250821-3", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20250821-3/WBC_20250821_3/filtered",
     "disease": "Healthy Donor (WBC Ficoll)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20250821-3"},
    {"id": "WBC-20251014-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251014-1/WBC_20251014_1/filtered",
     "disease": "Healthy Donor (WBC + A549 Spike)", "target_tumor_type": "non_small_cell_lung_cancer",
     "patient_id": "HD_Dapu_20251014-1"},
    {"id": "WBC-20251105-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251105-1/WBC_20251105_1/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251105-1"},
    {"id": "WBC-20251105-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251105-2/WBC_20251105_2/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251105-2"},
    {"id": "WBC-20251124-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251124-1/WBC_20251124_1/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251124-1"},
    {"id": "WBC-20251202-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251202-1/WBC_20251202_1/filtered",
     "disease": "Healthy Donor (WBC + SK-BR-3 Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251202-1"},
    {"id": "WBC-20251202-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251202-2/WBC_20251202_2/filtered",
     "disease": "Healthy Donor (WBC + SK-BR-3 Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251202-2"},
    {"id": "WBC-20251203-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251203-1/WBC_20251203_1/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251203-1"},
    {"id": "WBC-20251203-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251203-2/WBC_20251203_2/filtered",
     "disease": "Healthy Donor (WBC + MDA-MB-231 Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251203-2"},
    {"id": "WBC-20251204-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251204-1/WBC_20251204_1/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251204-1"},
    {"id": "WBC-20251204-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251204-2/WBC_20251204_2/filtered",
     "disease": "Healthy Donor (WBC + MDA-MB-231 Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251204-2"},
    {"id": "WBC-20251215-H1-1", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251215-H1-1/results/starsolo/WBC-20251215-H1-1/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251215-H1-1"},
    {"id": "WBC-20251215-H1-2", "platform": "droplet",
     "matrix_dir": f"{BASE}/dapu/WBC-20251215-H1-2/results/starsolo/WBC-20251215-H1-2/filtered",
     "disease": "Healthy Donor (WBC + MDA-MB-231 Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Dapu_20251215-H1-2"},

    # ===== xingeyuan (platform: microwell) =====
    {"id": "CTC-20250109-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20250109-1/CTC_20250109_1/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250109-1"},
    {"id": "CTC-20250116-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20250116-1/CTC_20250116_1/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250116-1"},
    {"id": "CTC-20250117-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20250117-1/CTC_20250117_1/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250117-1"},
    {"id": "CTC-20250210-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20250210-1/CTC_20250210_1/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250210-1"},
    {"id": "CTC-20250212-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20250212-1/outs/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250212-1"},
    {"id": "CTC-20251202-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20251202-1/CTC_20251202_1/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20251202-1"},
    {"id": "CTC-20251220-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20251220-1/CTC_20251220_1/filtered",
     "disease": "Liver Cancer (Lavage)", "target_tumor_type": "liver_cancer",
     "patient_id": "HCC_Xingeyuan_20251220-1"},
    {"id": "CTC-20251225-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC-20251225-1/CTC_20251225_1/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20251225-1"},
    {"id": "CTC_20250227_R_COP", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC_20250227_R_COP/CTC_20250227_R_COP/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250227_R_COP"},
    {"id": "CTC_20250227_R_OM", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC_20250227_R_OM/CTC_20250227_R_OM/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250227_R_OM"},
    {"id": "CTC_20250227_S", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC_20250227_S/CTC_20250227_S/filtered",
     "disease": "Colorectal Cancer", "target_tumor_type": "colorectal_cancer",
     "patient_id": "CRC_Xingeyuan_20250227_S"},
    {"id": "CTC_20250304_Liver", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC_20250304_Liver/CTC_20250304_Liver/filtered",
     "disease": "Liver Cancer", "target_tumor_type": "liver_cancer",
     "patient_id": "HCC_Xingeyuan_20250304"},
    {"id": "CTC_20250307_Liver", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC_20250307_Liver/CTC_20250307_Liver/filtered",
     "disease": "Liver Cancer", "target_tumor_type": "liver_cancer",
     "patient_id": "HCC_Xingeyuan_20250307"},
    {"id": "CTC_20250311_Liver", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC_20250311_Liver/CTC_20250311_Liver/filtered",
     "disease": "Liver Cancer", "target_tumor_type": "liver_cancer",
     "patient_id": "HCC_Xingeyuan_20250311"},
    {"id": "CTC_20260103_1_xingeyuan", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/CTC_20260103_1_xingeyuan/filtered",
     "disease": "Unknown", "target_tumor_type": "colorectal_cancer",
     "patient_id": "Unknown_Xingeyuan_20260103-1"},
    {"id": "WBC-20250623-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/WBC-20250623-1/01.starsolo/WBC-0623_Solo.out/Gene/filtered",
     "disease": "Healthy Donor (WBC)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Xingeyuan_20250623-1"},
    {"id": "WBC-20250724-1", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/WBC-20250724-1/01.starsolo/WBC-0806-S5-hela-1_Solo.out/Gene/filtered",
     "disease": "Healthy Donor (WBC + HeLa Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Xingeyuan_20250724-1"},
    {"id": "WBC-20250724-2", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/WBC-20250724-2/01.starsolo/WBC-0806-S5-hela-2_Solo.out/Gene/filtered",
     "disease": "Healthy Donor (WBC + HeLa Spike)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Xingeyuan_20250724-2"},
    {"id": "WBC_20250305_Ficol", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/WBC_20250305_Ficol/WBC_20250305_Ficol/filtered",
     "disease": "Healthy Donor (WBC Ficoll)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Xingeyuan_20250305_Ficol"},
    {"id": "WBC_20250305_S5", "platform": "microwell",
     "matrix_dir": f"{BASE}/xingeyuan/WBC_20250305_S5/WBC_20250305_S5/filtered",
     "disease": "Healthy Donor (WBC S5)", "target_tumor_type": "breast_cancer",
     "patient_id": "HD_Xingeyuan_20250305_S5"},
]

def main() -> int:
    # Load existing config as template (everything except samples)
    with open("configs/run_config.yaml") as f:
        cfg = yaml.safe_load(f)

    cfg['samples'] = samples
    cfg['out_dir'] = os.environ.get("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
    cfg['pipeline_flags'] = {'skip_cellbender': False}

    # Verify matrix paths exist
    missing = []
    for s in samples:
        if not os.path.isdir(s['matrix_dir']):
            missing.append(s['id'] + ' -> ' + s['matrix_dir'])

    with open("configs/run_config_full.yaml", 'w') as f:
        yaml.dump(cfg, f, default_flow_style=False, allow_unicode=True, sort_keys=False, width=120)

    with open("/tmp/gen_config_report.txt", 'w') as f:
        f.write(f"Total samples: {len(samples)}\n")
        f.write(f"Missing paths: {len(missing)}\n")
        for m in missing:
            f.write(f"  MISSING: {m}\n")
        f.write("Config written to configs/run_config_full.yaml\n")

    print(f"Done: {len(samples)} samples, {len(missing)} missing")
    if missing:
        print("[WARN] Missing matrix paths:", file=sys.stderr)
        for m in missing:
            print(f"  {m}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
