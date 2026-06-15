#!/bin/bash
# post_starsolo_v3.sh
# STARsolo V3 重跑完成后的后续步骤
# 用法: bash scripts/post_starsolo_v3.sh

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

STARSOLO_OUT="${STARSOLO_OUT_DIR:-/path/to/starsolo_output}/output"
RESULTS_DIR="${SCRNA_ANA_OUT_DIR:-/path/to/scRNA-results}"
MANIFEST="${SCRNA_SAMPLES_ROOT:-/path/to/scRNA-samples}/sample_data_map.tsv"

V3_SIDS=(RM260316-2 RM260317-2 RM260318-2 RM260318-4 CTC_20260103_1_xingeyuan)
CTC_V3_SID="CTC_20260103_1_xingeyuan"

echo "=================================================="
echo " STEP 1: 验证 V3 STARsolo 完成 + valid barcode 率"
echo "=================================================="

all_ok=true
for sid in "${V3_SIDS[@]}"; do
    bam="${STARSOLO_OUT}/${sid}/${sid}.Aligned.sortedByCoord.out.bam"
    stats="${STARSOLO_OUT}/${sid}/${sid}.Solo.out/GeneFull_Ex50pAS/Summary.csv"

    if [[ ! -f "$bam" ]]; then
        echo "[FAIL] $sid: BAM 未找到 → STARsolo 可能未完成"
        all_ok=false
        continue
    fi

    if [[ -f "$stats" ]]; then
        valid=$(grep "Reads With Valid Barcodes" "$stats" | cut -d',' -f2)
        cells=$(grep "Estimated Number of Cells" "$stats" | cut -d',' -f2)
        echo "[OK]   $sid  valid_bc=${valid}  cells=${cells}"
    else
        echo "[WARN] $sid: BAM 存在但 Summary.csv 未找到 (${stats})"
    fi
done

if [[ "$all_ok" = false ]]; then
    echo ""
    echo "[ABORT] 部分样本未完成，请先等 STARsolo 跑完再运行此脚本"
    exit 1
fi

echo ""
echo "=================================================="
echo " STEP 2: 更新 CTC_20260103_1_xingeyuan matrix 路径"
echo "=================================================="

NEW_CTC_MATRIX="${STARSOLO_OUT}/${CTC_V3_SID}/${CTC_V3_SID}.Solo.out/GeneFull_Ex50pAS/raw"
NEW_CTC_BAM="${STARSOLO_OUT}/${CTC_V3_SID}/${CTC_V3_SID}.Aligned.sortedByCoord.out.bam"

if [[ ! -d "$NEW_CTC_MATRIX" ]]; then
    echo "[ABORT] CTC_20260103_1_xingeyuan 新 matrix 目录不存在: $NEW_CTC_MATRIX"
    exit 1
fi

MANIFEST_PATH="$MANIFEST" \
CTC_V3_SID_VALUE="$CTC_V3_SID" \
NEW_CTC_MATRIX_VALUE="$NEW_CTC_MATRIX" \
NEW_CTC_BAM_VALUE="$NEW_CTC_BAM" \
python3 - <<'PYEOF'
import os

tsv = os.environ["MANIFEST_PATH"]
sid = os.environ["CTC_V3_SID_VALUE"]
new_matrix = os.environ["NEW_CTC_MATRIX_VALUE"]
new_bam = os.environ["NEW_CTC_BAM_VALUE"]

with open(tsv) as f:
    lines = f.readlines()

header = lines[0].split('\t')
col_matrix_raw = header.index('matrix_raw')
col_bam_source = header.index('bam_source')
col_bam_type   = header.index('bam_type')

updated = []
for line in lines:
    parts = line.rstrip('\n').split('\t')
    if parts[0] == sid:
        parts[col_matrix_raw] = new_matrix
        parts[col_bam_source] = new_bam
        parts[col_bam_type]   = 'starsolo'
        print(f"[OK] manifest 已更新 {sid}")
        print(f"     matrix_raw -> {new_matrix}")
    updated.append('\t'.join(parts) + '\n')

with open(tsv, 'w') as f:
    f.writelines(updated)
PYEOF

BATCH_CFG="configs/batch/run_config_CTC_20260103_1_xingeyuan.yaml"
if [[ -f "$BATCH_CFG" ]]; then
    BATCH_CFG_PATH="$BATCH_CFG" \
    NEW_CTC_MATRIX_VALUE="$NEW_CTC_MATRIX" \
    CTC_V3_SID_VALUE="$CTC_V3_SID" \
    python3 - <<'PYEOF2'
import os
import yaml

cfg_path = os.environ["BATCH_CFG_PATH"]
new_matrix = os.environ["NEW_CTC_MATRIX_VALUE"]
sid = os.environ["CTC_V3_SID_VALUE"]

with open(cfg_path) as f:
    content = f.read()

cfg = yaml.safe_load(content)
for s in cfg.get('samples', []):
    if s.get('id') == sid:
        s['matrix_dir'] = new_matrix
        s['matrix_raw'] = new_matrix
        print(f"[OK] {cfg_path} 已更新 matrix_dir/matrix_raw")

with open(cfg_path, 'w') as f:
    yaml.safe_dump(cfg, f, default_flow_style=False, allow_unicode=True, sort_keys=False)
PYEOF2
fi

echo ""
echo "=================================================="
echo " STEP 3: 清除旧的 Phase 0 + R pipeline 输出"
echo "=================================================="

for sid in "${V3_SIDS[@]}"; do
    sample_dir="${RESULTS_DIR}/${sid}"
    echo "清除 $sid ..."
    rm -rf "${sample_dir}/cellbender" 2>/dev/null || true
    rm -rf "${sample_dir}/bridge"     2>/dev/null || true
    rm -rf "${sample_dir}/processed"  2>/dev/null || true
    rm -rf "${sample_dir}/infercnv"   2>/dev/null || true
    rm -rf "${sample_dir}/reports"    2>/dev/null || true
    rm -f  "${sample_dir}/.pipeline_checkpoints/"*.done 2>/dev/null || true
    rm -f  "${sample_dir}/.checkpoints/"*.done 2>/dev/null || true
    echo "  [OK] $sid 旧输出已删除"
done

echo ""
echo "=================================================="
echo " STEP 4: 重跑 RM V3 样本 Phase 0 + R pipeline"
echo "=================================================="

LOG1="${RESULTS_DIR}/.batch_v3_rm_$(date +%Y%m%d_%H%M%S).log"
echo "日志: $LOG1"
setsid env SCRNA_CONFIG_PATH=configs/batch_pc0316.yaml bash run_batch.sh \
    --max-parallel 4 \
    > "$LOG1" 2>&1 &
echo "PID: $!  (RM V3 Phase0+R)"
RM_PID=$!

echo ""
echo "=================================================="
echo " STEP 5: 重跑 CTC_20260103_1_xingeyuan Phase 0 + R"
echo "=================================================="

SINGLE_CFG=$(CTC_V3_SID_VALUE="$CTC_V3_SID" python3 - <<'PYEOF3'
import os
import sys
import yaml

base = yaml.safe_load(open('configs/run_config_full.yaml'))
sid = os.environ['CTC_V3_SID_VALUE']

sample_list = [s for s in base.get('samples', []) if s.get('id') == sid]
if not sample_list:
    print("ERROR: sample not found in run_config_full.yaml", file=sys.stderr)
    sys.exit(1)

base['samples'] = sample_list
out = f'/tmp/{sid}_v3.yaml'
with open(out, 'w') as f:
    yaml.safe_dump(base, f, default_flow_style=False, allow_unicode=True, sort_keys=False)
print(out)
PYEOF3
)

LOG2="${RESULTS_DIR}/.batch_v3_ctc_$(date +%Y%m%d_%H%M%S).log"
echo "临时配置: $SINGLE_CFG"
echo "日志: $LOG2"
setsid env SCRNA_CONFIG_PATH="$SINGLE_CFG" bash run_pipeline.sh \
    > "$LOG2" 2>&1 &
echo "PID: $!  (CTC_20260103 Phase0+R)"

echo ""
echo "=================================================="
echo " 全部启动完成"
echo "=================================================="
echo ""
echo "监控命令:"
echo "  tail -f $LOG1   # RM V3 批次"
echo "  tail -f $LOG2   # CTC_20260103"
echo ""
echo "完成后 valid barcode 验证:"
echo "  for sid in ${V3_SIDS[*]}; do"
echo "    grep 'Reads With Valid Barcodes' ${STARSOLO_OUT}/\${sid}/\${sid}.Solo.out/GeneFull_Ex50pAS/Summary.csv 2>/dev/null | sed \"s/^/\${sid}: /\""
echo "  done"
