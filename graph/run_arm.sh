#!/bin/bash
# usage: run_arm.sh <GPU> <ARM: R1|R3>
set -u
GPU=$1; ARM=$2
PY=/data1/xiahy/anaconda3/envs/my/bin/python
B=/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/MoNA_inputsil
if [ "$ARM" = "R1" ]; then SIDE=pre; else SIDE=post; fi
cd /data1/xiahy/software || exit 1
for ARCH in base large xlarge; do
  OUT=/data1/xiahy/software/graph/artifacts/v2_training/runs/${ARM,,}_${ARCH}
  LOG=/data1/xiahy/software/graph/artifacts/v2_training/logs_mona/${ARM,,}_${ARCH}.log
  echo "=== [$(date +%T)] $ARM $ARCH on GPU$GPU -> $OUT"
  CUDA_VISIBLE_DEVICES=$GPU $PY -m graph.training.train_mona_rerank_large \
    --arch $ARCH \
    --lmdb_path  $B/lmdb_$SIDE \
    --splits_path $B/split/splits_${ARM}.json \
    --output_dir $OUT --exp_name ${ARM,,}_${ARCH} \
    --batch_size 1024 --num_workers 16 --epochs 20 --lr 1e-4 --device cuda:0 \
    > $LOG 2>&1
  echo "=== [$(date +%T)] $ARM $ARCH finished rc=$?"
done
echo "=== [$(date +%T)] ARM $ARM ALL DONE"
