#!/usr/bin/env bash
# Phase 3: Resumable Full Evidence Generation (CPU 20 Workers)
set -eo pipefail

echo "=========================================================="
echo "Starting Full Evidence Generation"
echo "Date: $(date -Iseconds)"
echo "Host: $(hostname)"
echo "=========================================================="

source /data1/xiahy/anaconda3/etc/profile.d/conda.sh
conda activate software

export PYTHONPATH=/data1/xiahy/software
export PYTHONUNBUFFERED=1

cd /data1/xiahy/software

OUT_DIR="/data1/xiahy/software/graph/artifacts/v2_training/evidence"
mkdir -p "${OUT_DIR}"

LOG_FILE="${OUT_DIR}/build_evidence_$(date +%Y%m%d_%H%M%S).log"
LATEST_LOG="${OUT_DIR}/latest_build.log"

ln -sf "${LOG_FILE}" "${LATEST_LOG}"

# 1. First build validation evidence (val_model_selection) for evaluation
echo "[Step 1] Building val_model_selection evidence..."
python -m graph.training.build_evidence \
    --output-dir "${OUT_DIR}" \
    --split val_model_selection \
    --workers 32 \
    2>&1 | tee -a "${LOG_FILE}"

# 2. Then build training evidence (train)
echo "[Step 2] Building train evidence..."
python -m graph.training.build_evidence \
    --output-dir "${OUT_DIR}" \
    --split train \
    --workers 32 \
    2>&1 | tee -a "${LOG_FILE}"

echo "=========================================================="
echo "Full Evidence Generation Finished at: $(date -Iseconds)"
echo "=========================================================="
