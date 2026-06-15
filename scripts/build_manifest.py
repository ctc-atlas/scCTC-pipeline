import csv
import os


MANIFEST_RAW = "configs/sample_manifest_raw.csv"
OUTPUT_CSV = "configs/sample_manifest.csv"
BASE_DIR = os.environ.get("SCRNA_SAMPLES_ROOT", "/path/to/scRNA-samples") + "/"
REQUIRED_HEADERS = [
    "样本名称", "保存路径", "样本/组织类型", "组织来源",
    "上机日期", "备注1", "备注2", "测序类型",
]
OUT_HEADERS = [
    "Sample_ID", "Platform", "Is_Patient", "Disease",
    "Spiked_Cancer_Cell", "Seq_Date", "Raw_Matrix_Path",
]


def cell(row, name):
    return (row.get(name) or "").strip()


def read_raw_manifest(path):
    with open(path, "r", encoding="utf-8") as f:
        reader = csv.reader(f)
        next(reader, None)
        headers = next(reader, None)
        if headers is None:
            raise SystemExit(f"[FATAL] Missing header row in {path}")
        missing_headers = [h for h in REQUIRED_HEADERS if h not in headers]
        if missing_headers:
            raise SystemExit(f"[FATAL] Missing required columns in {path}: {', '.join(missing_headers)}")
        return list(csv.DictReader(f, fieldnames=headers))


def discover_raw_matrices(base_dir):
    matrices = []
    for root, dirs, files in os.walk(base_dir):
        for f in files:
            if f.startswith("matrix.mtx") and "filtered" not in root and "filter_matrix" not in root:
                matrices.append(os.path.join(root, f))
    return matrices


def infer_platform(seq_type, notes):
    if "达普" in seq_type or "达普" in notes:
        return "Droplet (Dapu)"
    if "新格元" in seq_type or "新格元" in notes:
        return "Microwell (Singleron)"
    if "C4" in seq_type:
        return "Unknown (C4)"
    return "Unknown"


def infer_spiked(sample_name, save_path, sample_type):
    spike_text = f"{sample_name} {save_path} {sample_type}".lower()
    if any(token in spike_text for token in ("hela", "a549", "sk-br-3", "mda-mb")):
        return "Yes"
    if "癌细胞" in sample_type or "细胞系" in sample_type or "sw620" in sample_type.lower():
        return "Yes"
    return "No"


def best_matrix_path(sample_name, matrices):
    sn_clean = sample_name.replace("-", "").lower()
    sn_exact = sample_name.lower()
    for matrix_path in matrices:
        m_lower = matrix_path.lower()
        if (
            f"/{sn_exact}/" in m_lower
            or f"/{sn_clean}/" in m_lower
            or any(sn_clean in part for part in m_lower.split("/")[-3:])
        ):
            return matrix_path
    return ""


def build_manifest_rows(data_rows, matrices):
    out_data = []
    for row in data_rows:
        sample_name = cell(row, "样本名称")
        if not sample_name:
            continue

        save_path = cell(row, "保存路径")
        sample_type = cell(row, "样本/组织类型")
        disease = cell(row, "组织来源")
        date = cell(row, "上机日期")
        seq_type = cell(row, "测序类型")
        notes = f"{cell(row, '备注1')} {cell(row, '备注2')}"

        out_data.append([
            sample_name,
            infer_platform(seq_type, notes),
            "No" if disease == "健康人" else "Yes",
            disease,
            infer_spiked(sample_name, save_path, sample_type),
            date,
            best_matrix_path(sample_name, matrices),
        ])
    return out_data


def main():
    data_rows = read_raw_manifest(MANIFEST_RAW)
    matrices = discover_raw_matrices(BASE_DIR)
    out_data = build_manifest_rows(data_rows, matrices)

    with open(OUTPUT_CSV, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(OUT_HEADERS)
        writer.writerows(out_data)

    print(f"Created {OUTPUT_CSV} with {len(out_data)} mapped samples.")


if __name__ == "__main__":
    main()
