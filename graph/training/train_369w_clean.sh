#!/usr/bin/env bash
set -e

export CUDA_VISIBLE_DEVICES=2
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export PYTHONPATH=/data1/xiahy/software

# Wait for previous process PID 1020454 to finish if still running
if ps -p 1020454 > /dev/null 2>&1; then
    echo "Waiting for previous GPU 2 job (PID 1020454) to finish..."
    while ps -p 1020454 > /dev/null 2>&1; do
        sleep 15
    done
    echo "PID 1020454 has finished! GPU 2 is completely clear."
fi

OUT="/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_clean_evidence"
mkdir -p "$OUT"

echo "=========================================================="
echo "Launching 369w Clean Evidence Training on GPU 2"
echo "Architecture: Matched-Only + Authentic Chemistry + 6D Gating"
echo "Data Integrity: 3.69M Corpus Clean Post-Arbitration"
echo "Loss: Vectorized GPU Segmented LogSumExp (High Performance)"
echo "=========================================================="

/data1/xiahy/anaconda3/envs/my/bin/python -u /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm full_evidence_complete \
    --lmdb_path /data1/xiahy/software/graph/corpus_3way_merged/lmdb_post \
    --splits_path /data1/xiahy/software/graph/corpus_3way_merged/splits_set3.json \
    --vocab_cache /data1/xiahy/software/graph/corpus_3way_merged/candidate_vocab_369w.json \
    --output_dir "$OUT" \
    --batch_size 512 \
    --num_workers 6 \
    --epochs 3 \
    --lr 1e-4 \
    --max_residual_bound 0.2 \
    --device cuda:0 > "$OUT/train.log" 2>&1

echo ">>> 369w Clean Evidence Training Completed! <<<"
