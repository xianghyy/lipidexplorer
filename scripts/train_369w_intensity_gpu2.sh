#!/usr/bin/env bash
set -e

# Training on GPU 2 with 6D Physical Peak Intensity & Mass Error Edge Features
# Maximized Batch Size: 4096 (2^12)
# Strategy: Strict 1-per-CSA Hardest-Adversary Deduplication (Option 1)
# Data: 369w Theoretical Corpus (lmdb_pre)
# GPU: Physical GPU 2 (CUDA_VISIBLE_DEVICES=2)

export CUDA_VISIBLE_DEVICES=2
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export PYTHONPATH=/data1/xiahy/software
export OMP_NUM_THREADS=4

OUT="/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_intensity_gpu2"
mkdir -p "$OUT"

echo "=========================================================="
echo "Launching 369w Training with 6D Peak Intensity on GPU 2"
echo "Features: Mass Error (signed/abs) + 4D Physical Intensity (rel, log, TIC, base)"
echo "Batch Size: 4096 | Workers: 8 | Epochs: 8 | LR: 1e-4"
echo "Output Directory: $OUT"
echo "=========================================================="

/data1/xiahy/anaconda3/envs/my/bin/python -u /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm full_evidence_complete \
    --lmdb_path /data1/xiahy/software/graph/corpus_3way_merged/lmdb_pre \
    --splits_path /data1/xiahy/software/graph/corpus_3way_merged/splits_set2.json \
    --vocab_cache /data1/xiahy/software/graph/corpus_3way_merged/candidate_vocab_369w.json \
    --output_dir "$OUT" \
    --batch_size 4096 \
    --num_workers 8 \
    --epochs 8 \
    --lr 1e-4 \
    --max_residual_bound 0.2 \
    --device cuda:0 > "$OUT/train_intensity_gpu2.log" 2>&1

echo ">>> 369w Training with Intensity Completed Successfully! <<<"
