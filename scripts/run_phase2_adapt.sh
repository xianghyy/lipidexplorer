#!/usr/bin/env bash
# Phase 2: Experimental Spectrum Self-Supervised Adaptation
# GPU 1 strictly enforced via CUDA_VISIBLE_DEVICES=1
# WandB project: lipidexplorer

set -eo pipefail

echo "=========================================================="
echo "Starting Phase 2 Adaptation: Broad Experimental MS/MS"
echo "Date: $(date -Iseconds)"
echo "Host: $(hostname)"
echo "=========================================================="

source /data1/xiahy/anaconda3/etc/profile.d/conda.sh
conda activate software

export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=1
export PYTHONPATH=/data1/xiahy/software
export WANDB_PROJECT=lipidexplorer

cd /data1/xiahy/software

LOG_DIR="/data1/xiahy/software/graph/artifacts/v2_training/phase2_exp_broad_adapt"
mkdir -p "${LOG_DIR}"

LOG_FILE="${LOG_DIR}/train_$(date +%Y%m%d_%H%M%S).log"
LATEST_LOG="${LOG_DIR}/latest_train.log"

echo "Logging to: ${LOG_FILE}"
echo "Symlinking latest log to: ${LATEST_LOG}"
ln -sf "${LOG_FILE}" "${LATEST_LOG}"

python -m graph.training.pretrain_spectrum \
    --config configs/v2_training/pretrain_phase2.yaml \
    --device cuda:0 \
    2>&1 | tee -a "${LOG_FILE}"

echo "=========================================================="
echo "Phase 2 Adaptation Finished at: $(date -Iseconds)"
echo "=========================================================="

