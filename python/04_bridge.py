"""
V12 Python→R 数据桥梁：导出压缩 10x 式 bridge（counts 层 + 元数据）。

此模块不做谱系打分或参照选择——这些职责统一由 R 侧 UCell 完成，
确保全流程只有一个打分源，消灭 Python/R 分数不一致风险。
"""
import os
import gzip
import hashlib
import io
import json
import scipy.io as sio


def _stable_json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, default=str)


def bridge_fingerprint(adata, config):
    hasher = hashlib.sha256()
    hasher.update(b"bridge-v2\n")
    hasher.update(str(adata.n_obs).encode())
    hasher.update(b"\n")
    hasher.update(str(adata.n_vars).encode())
    hasher.update(b"\nbarcodes\n")
    for barcode in adata.obs_names:
        hasher.update(str(barcode).encode())
        hasher.update(b"\n")
    hasher.update(b"genes\n")
    for gene in adata.var_names:
        hasher.update(str(gene).encode())
        hasher.update(b"\n")
    for key in ("qc_thresholds", "thresholds", "normalization", "doublet_rescue", "pipeline_flags"):
        hasher.update(key.encode())
        hasher.update(b"\n")
        hasher.update(_stable_json(config.get(key, {})).encode())
        hasher.update(b"\n")
    return hasher.hexdigest()


def write_bridge(sid, adata, config, v10_log, sample_dir):
    """
    将 AnnData 的 counts 层、基因名、细胞条码和元数据写出为压缩 10x 格式。

    下游 R/01_bridge.R 会用 Seurat::Read10X 读入。
    元数据包含 QC 指标和 Doublet_Score，但不含 Identity_* 打分
    （R 侧 UCell 会从头计算）。
    """
    bridge_dir = os.path.join(sample_dir, "bridge")
    os.makedirs(bridge_dir, exist_ok=True)
    v10_log.info("Writing gzip-compressed Matrix Market bridge (counts layer)...")

    counts = adata.layers['counts']
    matrix_buf = io.BytesIO()
    sio.mmwrite(matrix_buf, counts.T)
    with gzip.open(os.path.join(bridge_dir, "matrix.mtx.gz"), 'wb') as f:
        f.write(matrix_buf.getvalue())

    with gzip.open(os.path.join(bridge_dir, "barcodes.tsv.gz"), 'wt') as f:
        f.write('\n'.join(adata.obs_names) + '\n')

    with gzip.open(os.path.join(bridge_dir, "features.tsv.gz"), 'wt') as f:
        f.write(''.join(f"{gene}\t{gene}\tGene Expression\n" for gene in adata.var_names))

    adata.obs.to_csv(os.path.join(bridge_dir, "metadata.csv"))
    with open(os.path.join(bridge_dir, ".bridge_hash"), "w", encoding="utf-8") as f:
        f.write(bridge_fingerprint(adata, config) + "\n")
    with open(os.path.join(bridge_dir, ".done"), "w", encoding="utf-8") as f:
        f.write(f"{sid}\n")
    v10_log.info(f"Bridge written to {bridge_dir} (R side will handle scoring + reference selection)")
