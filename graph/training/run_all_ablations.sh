#!/usr/bin/env bash
set -e

export CUDA_VISIBLE_DEVICES=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export PYTHONPATH=/data1/xiahy/software

OUTPUT_BASE="/data1/xiahy/software/graph/artifacts/v2_training/ablation_evidence_runs"
mkdir -p "$OUTPUT_BASE"

echo "=========================================================="
echo "Starting Mass Spectrometry Evidence Ablation Study on GPU 1"
echo "=========================================================="

# 1. Full Evidence Complete (Matched-Only + Real Chemistry + 6D Physical Evidence Gating)
echo ">>> Running Arm 1/4: full_evidence_complete <<<"
mkdir -p "$OUTPUT_BASE/full_evidence_complete"
/data1/xiahy/anaconda3/envs/my/bin/python /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm full_evidence_complete \
    --output_dir "$OUTPUT_BASE/full_evidence_complete" \
    --batch_size 384 \
    --epochs 3 \
    --lr 1e-4 \
    --num_workers 4 \
    --device cuda:0 > "$OUTPUT_BASE/full_evidence_complete/run.log" 2>&1

echo ">>> full_evidence_complete Finished! <<<"

# 2. Matched Plus Chem (Matched-Only + Real Chemistry, without 6D Evidence Gating)
echo ">>> Running Arm 2/4: matched_plus_chem <<<"
mkdir -p "$OUTPUT_BASE/matched_plus_chem"
/data1/xiahy/anaconda3/envs/my/bin/python /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm matched_plus_chem \
    --output_dir "$OUTPUT_BASE/matched_plus_chem" \
    --batch_size 384 \
    --epochs 3 \
    --lr 1e-4 \
    --num_workers 4 \
    --device cuda:0 > "$OUTPUT_BASE/matched_plus_chem/run.log" 2>&1

echo ">>> matched_plus_chem Finished! <<<"

# 3. Matched Only (Matched-Only Graph, Zero-Match Fallback, Zeroed Chemistry)
echo ">>> Running Arm 3/4: matched_only <<<"
mkdir -p "$OUTPUT_BASE/matched_only"
/data1/xiahy/anaconda3/envs/my/bin/python /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm matched_only \
    --output_dir "$OUTPUT_BASE/matched_only" \
    --batch_size 384 \
    --epochs 3 \
    --lr 1e-4 \
    --num_workers 4 \
    --device cuda:0 > "$OUTPUT_BASE/matched_only/run.log" 2>&1

echo ">>> matched_only Finished! <<<"

# 4. Ghost Baseline (Old Ghost Dilution & Zeroed Chemistry)
echo ">>> Running Arm 4/4: ghost_baseline <<<"
mkdir -p "$OUTPUT_BASE/ghost_baseline"
/data1/xiahy/anaconda3/envs/my/bin/python /data1/xiahy/software/graph/training/run_evidence_ablation.py \
    --arm ghost_baseline \
    --output_dir "$OUTPUT_BASE/ghost_baseline" \
    --batch_size 384 \
    --epochs 3 \
    --lr 1e-4 \
    --num_workers 4 \
    --device cuda:0 > "$OUTPUT_BASE/ghost_baseline/run.log" 2>&1

echo ">>> ghost_baseline Finished! <<<"
echo "All ablation arms completed successfully!"
