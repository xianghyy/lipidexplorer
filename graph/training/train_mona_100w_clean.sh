#!/usr/bin/env bash
set -e

export CUDA_VISIBLE_DEVICES=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export PYTHONPATH=/data1/xiahy/software

OUT="/data1/xiahy/software/graph/artifacts/v2_training/mona_100w_clean_evidence"
mkdir -p "$OUT"

echo "=========================================================="
echo "Launching 100w MoNA Clean Evidence Training on GPU 1"
echo "Architecture: Matched-Only + Authentic Chemistry + 6D Gating"
echo "Data Integrity: Ground Truth Sanitized On-the-Fly via Synonyms"
echo "Loss: Vectorized GPU Segmented LogSumExp (High Performance)"
echo "=========================================================="

/data1/xiahy/anaconda3/envs/my/bin/python -u /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm full_evidence_complete \
    --lmdb_path /data1/xiahy/software/graph/artifacts/v2_training/mona_lmdb/mona_post_arbitration_top50.lmdb \
    --splits_path /data1/xiahy/software/graph/artifacts/v2_training/mona_nature_splits.json \
    --vocab_cache /data1/xiahy/software/graph/corpus_3way_merged/candidate_vocab_369w.json \
    --output_dir "$OUT" \
    --batch_size 512 \
    --num_workers 6 \
    --epochs 3 \
    --lr 1e-4 \
    --max_residual_bound 0.2 \
    --device cuda:0 > "$OUT/train.log" 2>&1

echo ">>> 100w MoNA Clean Evidence Training Completed! <<<"
