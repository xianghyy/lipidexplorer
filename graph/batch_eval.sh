#!/bin/bash
set -u
PY=/data1/xiahy/anaconda3/envs/my/bin/python
R=/data1/xiahy/software/graph/artifacts/v2_training
T=$R/union_top50_20261105
OUT=$R/eval_matrix
mkdir -p $OUT
run() {
  local arm=$1 arch=$2 gpu=$3
  local side=pre; [ "$arm" = "R3" ] && side=post
  local ck=$R/runs/${arm,,}_${arch}/best_checkpoint.pt
  for ds in GNPS_input MS2Lipid_input LipidSearch_input msdial5_msdial lipidmaps_inputs MoNA_inputexpert; do
    local o=$OUT/${arm}_${arch}_${ds}.json
    [ -s "$o" ] && continue
    CUDA_VISIBLE_DEVICES=$gpu $PY /data1/xiahy/software/graph/eval_test.py \
      --ckpt $ck --lmdb $T/$ds/lmdb_$side --out $o --device cuda:0 \
      --batch_size 512 --num_workers 6 >> $OUT/${arm}_${arch}.log 2>&1
    echo "done $arm $arch $ds rc=$?" >> $OUT/progress.log
  done
}
run R1 base 0 & run R1 large 0 & run R1 xlarge 0 &
run R3 base 1 & run R3 large 1 & run R3 xlarge 1 &
wait
echo ALLDONE >> $OUT/progress.log
