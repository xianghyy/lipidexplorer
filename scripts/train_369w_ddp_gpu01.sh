#!/usr/bin/env bash
set -e

# Multi-GPU Distributed Training on GPU 0 and GPU 1
# Strategy: Hardest-Negative Class-Adversarial Representative Mining (Choice 1)
# - True CSA retains strictly the authentic Ground Truth candidate
# - Competing CSAs retain strictly their single highest-scoring candidate (Hardest Negative)
# - Total candidates = Total unique CSAs (1-to-1 bijection, zero ambiguity)

export CUDA_VISIBLE_DEVICES=0,1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export PYTHONPATH=/data1/xiahy/software
export OMP_NUM_THREADS=2

OUT="/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_csa_dedup_gpu01"
mkdir -p "$OUT"

echo "=========================================================="
echo "Launching 369w DDP Training on GPU 0 and GPU 1"
echo "Strategy: Strict 1-per-CSA Hardest-Adversary Deduplication (Option 1)"
echo "Per-GPU Batch Size: 2048 (Combined Global Batch Size: 4096 = 2^12)"
echo "Output Directory: $OUT"
echo "=========================================================="

/data1/xiahy/anaconda3/envs/my/bin/torchrun \
    --nproc_per_node=2 \
    --master_port=29533 \
    /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm full_evidence_complete \
    --lmdb_path /data1/xiahy/software/graph/corpus_3way_merged/lmdb_pre \
    --splits_path /data1/xiahy/software/graph/corpus_3way_merged/splits_set2.json \
    --vocab_cache /data1/xiahy/software/graph/corpus_3way_merged/candidate_vocab_369w.json \
    --output_dir "$OUT" \
    --batch_size 2048 \
    --num_workers 4 \
    --epochs 8 \
    --lr 1e-4 \
    --max_residual_bound 0.2 > "$OUT/train_ddp_gpu01.log" 2>&1

echo ">>> 369w DDP Training Completed Successfully! <<<"
