#!/usr/bin/env bash
# Phase 5: Supervised Candidate Relation Reranker Training Suite
# Strictly adheres to TRAINING_PLAN_MS2_CE_RT_20260923.md Section 9 & 13
# GPU: GPU 2 (CUDA_VISIBLE_DEVICES=2)
# WandB Project: lipidexplorer
set -eo pipefail

echo "=========================================================="
echo "Phase 5: Candidate Relation Reranker Training Suite"
echo "Date: $(date -Iseconds)"
echo "Host: $(hostname)"
echo "=========================================================="

source /data1/xiahy/anaconda3/etc/profile.d/conda.sh
conda activate software

export PYTHONPATH=/data1/xiahy/software:/data1/xiahy/software/Lipidagent/build/desktop-product/engine
export PYTHONUNBUFFERED=1
export CUDA_VISIBLE_DEVICES=2
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export WANDB_NETWORK_TIMEOUT=120
export WANDB_SERVICE_WAIT=120
export BATCH_SIZE="${BATCH_SIZE:-256}"

cd /data1/xiahy/software

LOG_DIR="/data1/xiahy/software/graph/artifacts/v2_training/logs_rerank"
mkdir -p "${LOG_DIR}"

TARGET_MODEL="${1:-all}"
TARGET_SEED="${2:-all}"

MODELS=()
if [ "${TARGET_MODEL}" == "all" ]; then
    MODELS=("a1" "a2" "a3")
else
    MODELS=("${TARGET_MODEL}")
fi

SEEDS=()
if [ "${TARGET_SEED}" == "all" ]; then
    SEEDS=(17 29 43)
else
    SEEDS=("${TARGET_SEED}")
fi

for model in "${MODELS[@]}"; do
    case "${model}" in
        a1)
            CONFIG="configs/v2_training/rerank_a1_scratch.yaml"
            ;;
        a2)
            CONFIG="configs/v2_training/rerank_a2_theory.yaml"
            ;;
        a3)
            CONFIG="configs/v2_training/rerank_a3_adapt.yaml"
            ;;
        *)
            echo "Unknown model target: ${model}. Choices: a1, a2, a3, all"
            exit 1
            ;;
    esac

    for seed in "${SEEDS[@]}"; do
        TARGET_CKPT=""
        if [ "${model}" == "a1" ]; then
            TARGET_CKPT="graph/artifacts/v2_training/rerank_a1_scratch_s${seed}/best_mrr.pt"
        elif [ "${model}" == "a2" ]; then
            TARGET_CKPT="graph/artifacts/v2_training/rerank_a2_theory_s${seed}/best_mrr.pt"
        elif [ "${model}" == "a3" ]; then
            TARGET_CKPT="graph/artifacts/v2_training/rerank_a3_adapt_s${seed}/best_mrr.pt"
        fi

        # Skip if already trained with new V3 architecture (>6.4MB checkpoint)
        if [ -f "${TARGET_CKPT}" ]; then
            FILE_SIZE=$(stat -c%s "${TARGET_CKPT}" 2>/dev/null || stat -f%z "${TARGET_CKPT}" 2>/dev/null || echo 0)
            if [ "${FILE_SIZE}" -gt 6400000 ]; then
                echo "----------------------------------------------------------"
                echo "[SKIP] Model: ${model} | Seed: ${seed} already completed with V3 architecture (${TARGET_CKPT}, ${FILE_SIZE} bytes)."
                echo "----------------------------------------------------------"
                continue
            fi
        fi

        echo "----------------------------------------------------------"
        echo "Starting Model: ${model} | Seed: ${seed}"
        echo "Config: ${CONFIG}"
        echo "Time: $(date -Iseconds)"
        echo "----------------------------------------------------------"

        RUN_LOG="${LOG_DIR}/train_${model}_s${seed}_$(date +%Y%m%d_%H%M%S).log"
        
        python -m graph.training.train_rerank_v2 \
            --config "${CONFIG}" \
            --seed "${seed}" \
            --batch-size "${BATCH_SIZE}" \
            --device "cuda:0" \
            2>&1 | tee "${RUN_LOG}"

        echo "[Finished] Model: ${model} | Seed: ${seed} at $(date -Iseconds)"
    done
done

echo "=========================================================="
echo "All scheduled Phase 5 training runs completed successfully."
echo "Finished at: $(date -Iseconds)"
echo "=========================================================="

echo "=========================================================="
echo "Starting Phase 6: Multi-Model Evaluation and Comparison"
echo "Date: $(date -Iseconds)"
echo "=========================================================="

CKPTS=()
for m in a1 a2 a3; do
    for s in 17 29 43; do
        if [ "${m}" == "a1" ]; then
            CKPT="graph/artifacts/v2_training/rerank_a1_scratch_s${s}/best_mrr.pt"
        elif [ "${m}" == "a2" ]; then
            CKPT="graph/artifacts/v2_training/rerank_a2_theory_s${s}/best_mrr.pt"
        elif [ "${m}" == "a3" ]; then
            CKPT="graph/artifacts/v2_training/rerank_a3_adapt_s${s}/best_mrr.pt"
        fi
        if [ -f "${CKPT}" ]; then
            CKPTS+=("${CKPT}")
        fi
    done
done

if [ ${#CKPTS[@]} -gt 0 ]; then
    python -m graph.training.evaluate_models \
        --checkpoints "${CKPTS[@]}" \
        --device "cuda:0" \
        2>&1 | tee "${LOG_DIR}/evaluation_summary_$(date +%Y%m%d_%H%M%S).log"
fi

echo "=========================================================="
echo "Phase 5 & 6 Full Pipeline Completed at: $(date -Iseconds)"
echo "=========================================================="

