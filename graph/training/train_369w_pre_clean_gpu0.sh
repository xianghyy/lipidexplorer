#!/usr/bin/env bash
set -e

export CUDA_VISIBLE_DEVICES=0
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export PYTHONPATH=/data1/xiahy/software

OUT="/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_pre_clean_evidence"
mkdir -p "$OUT"

echo "=========================================================="
echo "Launching 369w Pre-Arbitration Clean Training on GPU 0"
echo "Data: lmdb_pre (Stage 1 Top-50 Recalled, 0% Clone Duplicate)"
echo "Ground Truth: Strict CSA Target + Authentic Physical Evidence"
echo "VRAM Maximized: Batch Size 2048 (Power of 2, Full Tensor Cores)"
echo "Target: Continuing up to Epoch 8"
echo "=========================================================="

/data1/xiahy/anaconda3/envs/my/bin/python -u /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm full_evidence_complete \
    --lmdb_path /data1/xiahy/software/graph/corpus_3way_merged/lmdb_pre \
    --splits_path /data1/xiahy/software/graph/corpus_3way_merged/splits_set2.json \
    --vocab_cache /data1/xiahy/software/graph/corpus_3way_merged/candidate_vocab_369w.json \
    --output_dir "$OUT" \
    --batch_size 2048 \
    --num_workers 8 \
    --epochs 8 \
    --lr 1e-4 \
    --max_residual_bound 0.2 \
    --resume "$OUT/best_checkpoint.pt" \
    --device cuda:0 > "$OUT/train_gpu0_pre.log" 2>&1

echo ">>> 369w Pre-Arbitration Training Completed! <<<"
