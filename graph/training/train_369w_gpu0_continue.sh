#!/usr/bin/env bash
set -e

export CUDA_VISIBLE_DEVICES=0
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export PYTHONPATH=/data1/xiahy/software

OUT="/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_clean_evidence"
mkdir -p "$OUT"

echo "=========================================================="
echo "Launching Continued 369w Clean Training on GPU 0"
echo "Architecture: Matched-Only + Authentic Chemistry + 6D Gating"
echo "VRAM Maximized: Batch Size 1152 (~8.5 GB VRAM Allocated)"
echo "Target: Multi-Epoch Extension (Resuming up to Epoch 10)"
echo "=========================================================="

/data1/xiahy/anaconda3/envs/my/bin/python -u /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm full_evidence_complete \
    --lmdb_path /data1/xiahy/software/graph/corpus_3way_merged/lmdb_post \
    --splits_path /data1/xiahy/software/graph/corpus_3way_merged/splits_set3.json \
    --vocab_cache /data1/xiahy/software/graph/corpus_3way_merged/candidate_vocab_369w.json \
    --output_dir "$OUT" \
    --batch_size 1152 \
    --num_workers 6 \
    --epochs 10 \
    --lr 1e-4 \
    --max_residual_bound 0.2 \
    --resume "$OUT/best_checkpoint.pt" \
    --device cuda:0 > "$OUT/train_gpu0_continue.log" 2>&1

echo ">>> 369w GPU 0 Continued Training Completed! <<<"
