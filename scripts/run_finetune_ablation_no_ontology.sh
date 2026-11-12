#!/usr/bin/env bash
export PYTHONPATH=/data1/xiahy/software
export PYTHONUNBUFFERED=1

LOG_DIR="/data1/xiahy/software/graph/artifacts/v2_training/logs_fullgraph_20261111"
RUN_DIR="/data1/xiahy/software/graph/artifacts/v2_training/runs_fullgraph_20261111/finetuned_ablation_no_onto"
mkdir -p "$LOG_DIR" "$RUN_DIR"

echo "======================================================================"
echo "Starting Retraining Ablation on GPU 0 (cuda:0)"
echo "Protocol: HOLDOUT-PC + STRICT NO ONTOLOGY (No discrete class shortcuts)"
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
    --holdout_class PC \
    --no_ontology \
    2>&1 | tee "$LOG_DIR/finetune_ablation_no_onto.log"

echo "======================================================================"
echo "Ablation Training Completed!"
echo "End Time: $(date)"
echo "======================================================================"
