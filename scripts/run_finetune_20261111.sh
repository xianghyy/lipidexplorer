#!/usr/bin/env bash
export PYTHONPATH=/data1/xiahy/software
export PYTHONUNBUFFERED=1

LOG_DIR="/data1/xiahy/software/graph/artifacts/v2_training/logs_fullgraph_20261111"
RUN_DIR="/data1/xiahy/software/graph/artifacts/v2_training/runs_fullgraph_20261111/finetuned_post_real"
mkdir -p "$LOG_DIR" "$RUN_DIR"

echo "======================================================================"
echo "Starting Real Experimental Fine-Tuning on GPU 0 (cuda:0)"
echo "Protocol: Strictly Zero Leakage (Train Lipids vs Test Lipids Disjoint)"
echo "Pretrained Checkpoint: runs_fullgraph_20261111/fullgraph_post_base/best_checkpoint.pt"
echo "Start Time: $(date)"
echo "======================================================================"

/data1/xiahy/anaconda3/envs/my/bin/python /data1/xiahy/software/scripts/finetune_real_experimental.py \
    --device cuda:0 \
    --pretrained_ckpt /data1/xiahy/software/graph/artifacts/v2_training/runs_fullgraph_20261111/fullgraph_post_base/best_checkpoint.pt \
    --manifest_path /data1/xiahy/software/graph/data_cleaned_v2/manifests/rerank_candidates.parquet \
    --lmdb_path /data1/xiahy/software/graph/artifacts/v2_training/precomputed_graphs.lmdb \
    --output_dir "$RUN_DIR" \
    --batch_size 128 \
    --num_workers 8 \
    --epochs 2 \
    --lr 2e-5 \
    2>&1 | tee "$LOG_DIR/finetune_post_real.log"

echo "======================================================================"
echo "Fine-Tuning on Zero-Leakage Holdout Lipids Completed!"
echo "End Time: $(date)"
echo "======================================================================"
