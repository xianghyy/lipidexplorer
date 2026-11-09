#!/usr/bin/env python3
"""Run remaining clean evaluations and generate final comparison JSON."""
from __future__ import annotations
import json, os, subprocess, sys, time

PYTHON = "/data1/xiahy/anaconda3/envs/my/bin/python"
EVAL_SCRIPT = "/data1/xiahy/software/scripts/eval_clean_csa_accuracy.py"

CKPT_PRE = "/data1/xiahy/software/graph/artifacts/v2_training/runs_clean_20261109/clean_pre_base/best_checkpoint.pt"
CKPT_POST = "/data1/xiahy/software/graph/artifacts/v2_training/runs_clean_20261109/clean_post_base/best_checkpoint.pt"

MS2LIPID_PRE = "/data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MS2Lipid_input/lmdb_pre"
MS2LIPID_POST = "/data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MS2Lipid_input/lmdb_post"

LOGS_DIR = "/data1/xiahy/software/graph/artifacts/v2_training/logs_clean_20261109"


def run_eval(name: str, ckpt: str, lmdb_path: str):
    log_f = os.path.join(LOGS_DIR, f"eval_{name}.log")
    print(f"\n[RUNNING EVAL] {name}", flush=True)
    cmd = [
        PYTHON, EVAL_SCRIPT,
        "--ckpt", ckpt,
        "--lmdb", lmdb_path,
        "--device", "cuda:0",
        "--batch_size", "256",
    ]
    with open(log_f, "w") as f:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for line in p.stdout:
            sys.stdout.write(line)
            sys.stdout.flush()
            f.write(line)
            f.flush()
        p.wait()
        if p.returncode != 0:
            raise RuntimeError(f"Eval failed for {name} with code {p.returncode}")


def main():
    # 1. Re-run or complete Model_Pre on MS2Lipid_Post
    run_eval("Model_Pre_on_MS2Lipid_Post", CKPT_PRE, MS2LIPID_POST)

    # 2. Model_Post on MS2Lipid_Pre
    run_eval("Model_Post_on_MS2Lipid_Pre", CKPT_POST, MS2LIPID_PRE)

    # 3. Model_Post on MS2Lipid_Post
    run_eval("Model_Post_on_MS2Lipid_Post", CKPT_POST, MS2LIPID_POST)

    print("\nAll remaining evaluations finished!", flush=True)


if __name__ == "__main__":
    main()
