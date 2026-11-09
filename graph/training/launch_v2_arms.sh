#!/usr/bin/env bash
# Launch the two-arm V2 pretraining ablation.
#   arm A: theoretical spectra, pre-arbitration (no identity allowlist)
#   arm B: theoretical spectra, post-arbitration (identity allowlist on `train` only)
# Both arms share the same leak-free val_model_selection protocol and the same hyperparameters;
# the only intended difference is the train-spectrum allowlist.
#
# wandb is disabled with --no-wandb on purpose:
#   * conda env `my` has no wandb installed, and
#   * `import wandb` from the repo root resolves to the local ./wandb run-cache directory
#     (namespaced package, wandb.__file__ is None), so wandb.init() raises AttributeError.
# Every wandb call in graph/training/pretrain_spectrum.py is guarded by `use_wandb`,
# so disabling it cannot change training numerics.
#
# Physical GPU selection is done with CUDA_VISIBLE_DEVICES; --device stays cuda:0 in each process.
set -u
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY=/data1/xiahy/anaconda3/envs/my/bin/python
LOGDIR="$REPO_ROOT/graph/artifacts/v2_training/logs_pretrain"
mkdir -p "$LOGDIR"
cd "$REPO_ROOT" || exit 1

CUDA_VISIBLE_DEVICES=0 nohup "$PY" -m graph.training.pretrain_spectrum \
  --config configs/v2_training/pretrain_arm_a_pre_identity.yaml \
  --device cuda:0 --no-wandb > "$LOGDIR/arm_a_pre_identity.log" 2>&1 &
echo "arm_a_pre_identity pid=$!"

CUDA_VISIBLE_DEVICES=1 nohup "$PY" -m graph.training.pretrain_spectrum \
  --config configs/v2_training/pretrain_arm_b_post_identity.yaml \
  --device cuda:0 --no-wandb > "$LOGDIR/arm_b_post_identity.log" 2>&1 &
echo "arm_b_post_identity pid=$!"
