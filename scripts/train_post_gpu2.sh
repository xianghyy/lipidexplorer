#!/usr/bin/env bash
export PYTHONPATH=/data1/xiahy/software
export PYTHONUNBUFFERED=1
export CUDA_VISIBLE_DEVICES=2

LOG_DIR="/data1/xiahy/software/graph/artifacts/v2_training/logs_fullgraph_20261111"
RUN_DIR="/data1/xiahy/software/graph/artifacts/v2_training/runs_fullgraph_20261111/fullgraph_post_base"
mkdir -p "$LOG_DIR" "$RUN_DIR"

echo "======================================================================"
echo "Starting 1M Post-Arbitration Training on GPU 2"
echo "Start Time: $(date)"
echo "======================================================================"

/data1/xiahy/anaconda3/envs/my/bin/python -m graph.training.train_mona_rerank_large \
    --arch base \
    --full_graph \
    --fusion_head gated_mlp \
    --batch_size 512 \
    --num_workers 6 \
    --epochs 3 \
    --lr 1e-4 \
    --device cuda:0 \
    --lmdb_path /data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MoNA_inputsil/lmdb_post \
    --splits_path /data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/MoNA_inputsil/split/splits_R1.json \
    --output_dir "$RUN_DIR" \
    --exp_name fullgraph_post_base \
    2>&1 | tee -a "$LOG_DIR/train_fullgraph_post.log"

echo "======================================================================"
echo "Post-Arbitration Training Complete! Running Evaluation on Real MS2Lipid..."
echo "End Time: $(date)"
echo "======================================================================"

/data1/xiahy/anaconda3/envs/my/bin/python /data1/xiahy/software/scripts/eval_clean_csa_accuracy.py \
    --ckpt "$RUN_DIR/best_checkpoint.pt" \
    --lmdb /data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MS2Lipid_input/lmdb_post \
    --device cuda:0 \
    --batch_size 256 \
    --full_graph \
    2>&1 | tee -a "$LOG_DIR/eval_FullGraph_Post_on_MS2Lipid_Post.log"

/data1/xiahy/anaconda3/envs/my/bin/python /data1/xiahy/software/scripts/eval_clean_csa_accuracy.py \
    --ckpt "$RUN_DIR/best_checkpoint.pt" \
    --lmdb /data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MS2Lipid_input/lmdb_pre \
    --device cuda:0 \
    --batch_size 256 \
    --full_graph \
    2>&1 | tee -a "$LOG_DIR/eval_FullGraph_Post_on_MS2Lipid_Pre.log"

echo "Post-Arbitration Pipeline Completed Successfully!"
