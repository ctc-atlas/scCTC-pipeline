#!/usr/bin/env python3
"""
sync_manifest.py — 从实验室 CSV 快照同步样本信息到 sample_data_map.tsv

用法:
    # 预览 (不写入)
    python scripts/sync_manifest.py docs/snapshots/scRNA-seq-list-20260425.csv

    # 写入 manifest + 创建 FASTQ symlinks
    python scripts/sync_manifest.py docs/snapshots/scRNA-seq-list-20260425.csv --apply

    # 指定 FASTQ 数据磁盘目录
    python scripts/sync_manifest.py docs/snapshots/scRNA-seq-list-20260425.csv --apply \
        --disk /data/from_Dxu_Disk20260420

功能:
    1. 解析实验室 CSV 快照 (处理 BOM、多行字段、中文表头)
    2. 对比现有 sample_data_map.tsv, 识别新样本
    3. 为新样本创建 FASTQ symlinks (/path/to/scRNA-samples/<SID>/fastq/)
    4. 更新 sample_data_map.tsv (追加新行, 扩展列)
"""
import argparse
import csv
import os
import re
import sys
from datetime import date
from pathlib import Path

# ── 常量 ──────────────────────────────────────────────────────────────────
SAMPLES_ROOT = Path(os.environ.get("SCRNA_SAMPLES_ROOT", "/path/to/scRNA-samples"))
TSV_PATH = SAMPLES_ROOT / "sample_data_map.tsv"
FASTQ_GZ_RE = re.compile(r"\.(?:fq|fastq)\.gz$", re.IGNORECASE)
R1_RE = re.compile(r"(?:^|[_.])R?1(?:[_.]|$)", re.IGNORECASE)
R2_RE = re.compile(r"(?:^|[_.])R?2(?:[_.]|$)", re.IGNORECASE)

# TSV 列定义 (向后兼容: 原有列 + 新增列)
TSV_COLUMNS = [
    "SID", "platform", "matrix_filtered", "matrix_raw",
    "bam_source", "bam_type", "fastq_dir", "pileup_dir",
    # 新增列
    "rm_id", "disease", "sample_class", "viability",
    "batch", "ingest_date", "status", "source_disk",
    "notes",
]


# ── CSV 解析 ──────────────────────────────────────────────────────────────
def clean_field(value: str) -> str:
    """Normalize lab-sheet cell text so TSV consumers can read one sample per line."""
    return " ".join((value or "").replace("\r", " ").replace("\n", " ").split())


def parse_lab_csv(csv_path: str) -> list[dict]:
    """解析实验室 CSV 快照, 返回有效样本行列表.

    实验室 CSV 列布局会变。2026-05-09 起在 "样本名称" 和 "保存路径" 之间
    插了一列 "IM系统编号"，后面所有列右移 1。这里读真实表头里
    "保存路径" 的位置 (旧布局=2, 新布局=3) 推出 OFFSET，再用 OFFSET 调整
    所有硬编码的列下标，让新旧 CSV 都能正确解析。
    """
    rows = []
    with open(csv_path, "r", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        next(reader)  # 第 1 行: 标题 "单细胞送样信息,,,..."
        header = next(reader)  # 第 2 行: 真实表头

        # 确定列偏移: 老布局 "保存路径" 在 col 2, 新布局含 "IM系统编号" 后移到 col 3
        try:
            save_path_col = header.index("保存路径")
        except ValueError:
            save_path_col = 2  # 退回老布局假设
        offset = save_path_col - 2
        if offset not in (0, 1):
            print(f"[WARN] sync_manifest: 表头 '保存路径' 在 col {save_path_col} (offset={offset}), "
                  f"超出预期 (0 或 1)。可能列布局又变了，请人工核对。", file=sys.stderr)

        def col(idx_old: int):
            """旧布局下标 → 新下标 (idx_old 指 2026-04-25 / 2026-05-04 的位置)."""
            return idx_old + offset

        for raw_row in reader:
            if len(raw_row) < col(15):
                continue

            raw_row = [clean_field(v) for v in raw_row]
            row_num     = raw_row[0]
            rm_id       = raw_row[1]
            save_path   = raw_row[col(2)]
            sample_type = raw_row[col(3)]
            disease_src = raw_row[col(4)]
            sorting     = raw_row[col(5)]
            viability   = raw_row[col(8)]  if len(raw_row) > col(8)  else ""
            cell_count  = raw_row[col(10)] if len(raw_row) > col(10) else ""
            seq_type    = raw_row[col(12)] if len(raw_row) > col(12) else ""
            run_date    = raw_row[col(14)] if len(raw_row) > col(14) else ""

            # 跳过空行、表头行、无 RM ID 的行
            if not rm_id or not re.match(r"^(RM|CTC|WBC|sc-|cDNA|Q115|LSX|W-C|H\d)", rm_id):
                continue
            # 跳过仅有编号但无 RM ID 的行
            if rm_id == row_num:
                continue

            # 推断平台 (raw_row[23] 是 "备注1" 列的旧布局位置, 同样需要 offset)
            fallback_col = col(23)
            fallback = raw_row[fallback_col] if len(raw_row) > fallback_col else ""
            platform = "unknown"
            if "达普" in seq_type or "达普" in fallback:
                platform = "droplet"
            elif "新格元" in seq_type or "新格元" in fallback:
                # GEXSCOPE V2 vs V3 区分: CSV "测序类型" 列不携带版本信息.
                # 按 docs/gen_bam.md:124,133 的 cohort 切换规则: 2026 年 RM260316
                # 起新格元全部走 V3. 启发式: SID 以 "RM26" 开头的新格元 → V3,
                # 老 WBC- 开头的新格元 → V2. 判错时手动改 manifest 或写 batch yaml
                # 覆盖即可; valid_bc < 0.05 是 chemistry 配错的典型信号.
                if rm_id.startswith("RM26"):
                    platform = "xingeyuan_v3"
                else:
                    platform = "microwell"

            # 推断样本类型
            sample_class = "unknown"
            if "健康人" in disease_src:
                if "癌细胞" in sample_type or "hela" in sample_type.lower() or \
                   "A549" in sample_type or "SK-BR" in sample_type or "MDA-MB" in sample_type:
                    sample_class = "healthy_spike"
                else:
                    sample_class = "healthy"
            elif any(k in disease_src for k in ["癌", "肿瘤", "胸水"]):
                sample_class = "patient"

            rows.append({
                "row_num": row_num,
                "rm_id": rm_id,
                "save_path": save_path,
                "sample_type": sample_type,
                "disease": disease_src,
                "sorting": sorting,
                "viability": viability,
                "cell_count": cell_count,
                "platform": platform,
                "sample_class": sample_class,
                "run_date": run_date,
            })

    return rows


# ── Manifest 读写 ─────────────────────────────────────────────────────────
def read_manifest(tsv_path: Path) -> tuple[list[str], list[dict]]:
    """读取现有 manifest, 返回 (columns, rows)."""
    if not tsv_path.exists():
        return TSV_COLUMNS, []

    with open(tsv_path, "r") as f:
        reader = csv.DictReader(f, delimiter="\t")
        existing_cols = list(reader.fieldnames or [])
        rows = list(reader)

    return existing_cols, rows


def write_manifest(tsv_path: Path, columns: list[str], rows: list[dict]):
    """写入 manifest TSV."""
    with open(tsv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


# ── 磁盘数据发现 ──────────────────────────────────────────────────────────

def _is_matrix_dir(p: Path) -> bool:
    return p.is_dir() and (p / "matrix.mtx.gz").exists() and (p / "barcodes.tsv.gz").exists()


def find_data_on_disk(sid: str, disk_dirs: list[Path]) -> dict:
    """在磁盘目录中查找匹配 SID 的 FASTQ 和 matrix 数据."""
    result = {"fq_files": [], "matrix_filtered": None, "matrix_raw": None}

    for disk_dir in disk_dirs:
        for d in disk_dir.iterdir():
            if not d.is_dir() or sid not in d.name:
                continue

            # FASTQ: 递归搜索 .fq.gz / .fastq.gz
            fqs = sorted(d.rglob("*.fq.gz")) + sorted(d.rglob("*.fastq.gz"))
            if fqs:
                result["fq_files"] = fqs

            # Matrix: 搜索 filtered/ 和 raw/ 目录 (可能在子目录中)
            for sub in [d] + list(d.iterdir()):
                if not sub.is_dir():
                    continue
                filt = sub / "filtered"
                raw = sub / "raw"
                if _is_matrix_dir(filt) and result["matrix_filtered"] is None:
                    result["matrix_filtered"] = filt
                if _is_matrix_dir(raw) and result["matrix_raw"] is None:
                    result["matrix_raw"] = raw
                # 也检查直接就是 matrix 目录的情况 (如 xingeyuan 顶层)
                if _is_matrix_dir(sub) and "filtered" not in sub.name and "raw" not in sub.name:
                    if result["matrix_filtered"] is None:
                        result["matrix_filtered"] = sub

            if result["fq_files"] or result["matrix_filtered"]:
                return result

    return result


def create_fastq_symlinks(sid: str, fq_files: list[Path], dry_run: bool) -> Path:
    """为 FASTQ 文件创建 symlink 目录, 返回 fastq_dir."""
    fastq_dir = SAMPLES_ROOT / sid / "fastq"

    if not fq_files:
        return Path("")

    # 按 R1/R2 分类
    r1_files = [f for f in fq_files if FASTQ_GZ_RE.search(f.name) and R1_RE.search(f.name)]
    r2_files = [f for f in fq_files if FASTQ_GZ_RE.search(f.name) and R2_RE.search(f.name)]

    if dry_run:
        print(f"  [DRY-RUN] mkdir {fastq_dir}")
        for f in fq_files:
            print(f"  [DRY-RUN] symlink {f.name}")
        return fastq_dir

    fastq_dir.mkdir(parents=True, exist_ok=True)

    # 创建标准化命名的 symlinks: <SID>_R1.fq.gz, <SID>_R2.fq.gz
    for r1 in r1_files:
        link = fastq_dir / f"{sid}_R1.fq.gz"
        if not link.exists():
            link.symlink_to(r1.resolve())
            print(f"  ✅ {link.name} → {r1}")

    for r2 in r2_files:
        link = fastq_dir / f"{sid}_R2.fq.gz"
        if not link.exists():
            link.symlink_to(r2.resolve())
            print(f"  ✅ {link.name} → {r2}")

    # 原始名称也保留 symlink (方便溯源)
    for f in fq_files:
        link = fastq_dir / f.name
        if not link.exists():
            link.symlink_to(f.resolve())

    return fastq_dir


def create_matrix_symlinks(sid: str, filtered_dir: Path | None,
                           raw_dir: Path | None, dry_run: bool) -> tuple[str, str]:
    """创建 matrix/filtered 和 matrix/raw symlinks, 返回 (filtered_path, raw_path)."""
    matrix_base = SAMPLES_ROOT / sid / "matrix"
    filt_str, raw_str = "", ""

    if filtered_dir:
        link = matrix_base / "filtered"
        if dry_run:
            print(f"  [DRY-RUN] symlink matrix/filtered → {filtered_dir}")
        elif not link.exists():
            matrix_base.mkdir(parents=True, exist_ok=True)
            link.symlink_to(filtered_dir.resolve())
            print(f"  ✅ matrix/filtered → {filtered_dir}")
        filt_str = str(filtered_dir.resolve())

    if raw_dir:
        link = matrix_base / "raw"
        if dry_run:
            print(f"  [DRY-RUN] symlink matrix/raw → {raw_dir}")
        elif not link.exists():
            matrix_base.mkdir(parents=True, exist_ok=True)
            link.symlink_to(raw_dir.resolve())
            print(f"  ✅ matrix/raw → {raw_dir}")
        raw_str = str(raw_dir.resolve())

    return filt_str, raw_str


# ── RM ID → SID 映射 ──────────────────────────────────────────────────────
def resolve_sid(csv_row: dict, existing_sids: set[str]) -> str:
    """确定样本的 pipeline SID.

    规则:
    - 如果 save_path 已经是现有 SID (如 CTC-20260101-1) → 用现有 SID
    - 否则用 RM ID 作为 SID
    """
    save_path = csv_row["save_path"]
    rm_id = csv_row["rm_id"]

    # save_path 匹配现有 SID?
    if save_path in existing_sids:
        return save_path

    # save_path 是 CTC/WBC 格式但不在现有 manifest?
    if re.match(r"^(CTC|WBC)-\d{8}-\d+$", save_path):
        return save_path

    # 默认用 RM ID
    return rm_id


# ── 主流程 ─────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description="从实验室 CSV 快照同步样本信息到 sample_data_map.tsv")
    parser.add_argument("csv_path", help="CSV 快照路径")
    parser.add_argument("--apply", action="store_true",
                        help="写入 manifest + 创建 symlinks (默认只预览)")
    parser.add_argument("--disk", action="append", default=[],
                        help="FASTQ 数据磁盘路径 (可多次指定)")
    parser.add_argument("--batch", default=None,
                        help="批次标签 (默认从磁盘路径推断)")
    args = parser.parse_args()

    dry_run = not args.apply
    disk_dirs = [Path(d) for d in args.disk] if args.disk else []

    # 自动发现 /data/from_Dxu_* 磁盘
    if not disk_dirs:
        data_root = Path("/data")
        if data_root.exists():
            for p in data_root.iterdir():
                if p.is_dir() and p.name.startswith("from_Dxu_"):
                    disk_dirs.append(p)
        if disk_dirs:
            print(f"[INFO] 自动发现磁盘: {[str(d) for d in disk_dirs]}")

    # 推断 batch 标签
    batch_label = args.batch
    if not batch_label and disk_dirs:
        batch_label = disk_dirs[0].name  # e.g. "from_Dxu_Disk20260420"

    # 1. 解析 CSV
    print(f"\n[1/4] 解析 CSV: {args.csv_path}")
    csv_rows = parse_lab_csv(args.csv_path)
    print(f"  解析到 {len(csv_rows)} 个有效样本行")

    # 2. 读现有 manifest
    print(f"\n[2/4] 读取 manifest: {TSV_PATH}")
    existing_cols, existing_rows = read_manifest(TSV_PATH)
    existing_sids = {r["SID"] for r in existing_rows}
    # 也建立 rm_id → SID 的反查表
    rm_to_sid = {}
    for r in existing_rows:
        rm = r.get("rm_id", "")
        if rm:
            rm_to_sid[rm] = r["SID"]
    print(f"  现有 {len(existing_rows)} 个样本")

    # 3. 识别新样本
    print(f"\n[3/4] 对比识别新样本")
    new_samples = []
    updated_samples = []

    for csv_row in csv_rows:
        rm_id = csv_row["rm_id"]
        sid = resolve_sid(csv_row, existing_sids)

        # 已存在 (按 SID 或 RM ID)?
        if sid in existing_sids or rm_id in rm_to_sid:
            # 可以更新元数据 (未来功能)
            continue

        disk_data = find_data_on_disk(sid, disk_dirs) if disk_dirs else {
            "fq_files": [], "matrix_filtered": None, "matrix_raw": None
        }

        has_data = disk_data["fq_files"] or disk_data["matrix_filtered"]
        if not has_data:
            continue

        new_samples.append({
            "sid": sid,
            "csv_row": csv_row,
            **disk_data,
        })

    if not new_samples:
        print("  无新样本")
        return

    print(f"  发现 {len(new_samples)} 个新样本:")
    print()
    print(f"  {'SID':<20} {'平台':<12} {'来源':<15} {'FASTQ':<10} {'Matrix':}")
    print(f"  {'─'*20} {'─'*12} {'─'*15} {'─'*10} {'─'*15}")
    for s in new_samples:
        csv_r = s["csv_row"]
        fq_status = f"{len(s['fq_files'])} files" if s["fq_files"] else "无"
        mx_status = "filtered" if s.get("matrix_filtered") else "无"
        if s.get("matrix_raw"):
            mx_status += "+raw"
        print(f"  {s['sid']:<20} {csv_r['platform']:<12} {csv_r['disease']:<15} {fq_status:<10} {mx_status}")

    if dry_run:
        print(f"\n  [DRY-RUN] 使用 --apply 写入变更")

    # 4. 注册新样本
    print(f"\n[4/4] 注册新样本")
    today = date.today().isoformat()

    for s in new_samples:
        sid = s["sid"]
        csv_r = s["csv_row"]
        fq_files = s["fq_files"]

        print(f"\n  [{sid}]")

        mat_filt = s.get("matrix_filtered")
        mat_raw = s.get("matrix_raw")

        fastq_dir = Path("")
        if fq_files:
            fastq_dir = create_fastq_symlinks(sid, fq_files, dry_run)

        filt_str, raw_str = "", ""
        if mat_filt or mat_raw:
            filt_str, raw_str = create_matrix_symlinks(sid, mat_filt, mat_raw, dry_run)

        row = {
            "SID": sid,
            "platform": csv_r["platform"],
            "matrix_filtered": filt_str,
            "matrix_raw": raw_str,
            "bam_source": "",
            "bam_type": "none",
            "fastq_dir": str(fastq_dir) if str(fastq_dir) else "",
            "pileup_dir": "",
            "rm_id": csv_r["rm_id"],
            "disease": csv_r["disease"],
            "sample_class": csv_r["sample_class"],
            "viability": csv_r["viability"],
            "batch": batch_label or "",
            "ingest_date": today,
            "status": "new",
            "source_disk": str(disk_dirs[0]) if disk_dirs else "",
            "notes": "",
        }
        existing_rows.append(row)
        print(f"  → manifest 行已追加")

    # 合并列 (保留现有列 + 添加新列)
    merged_cols = list(existing_cols)
    for col in TSV_COLUMNS:
        if col not in merged_cols:
            merged_cols.append(col)
    # 确保 notes 在最后
    if "notes" in merged_cols:
        merged_cols.remove("notes")
    merged_cols.append("notes")

    if dry_run:
        print(f"\n[DRY-RUN] 完成预览。使用 --apply 执行写入。")
    else:
        write_manifest(TSV_PATH, merged_cols, existing_rows)
        print(f"\n✅ manifest 已更新: {TSV_PATH} ({len(existing_rows)} 行)")
        print(f"✅ 新增列: {[c for c in merged_cols if c not in existing_cols]}")


if __name__ == "__main__":
    main()
