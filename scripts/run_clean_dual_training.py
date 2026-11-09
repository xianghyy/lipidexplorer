#!/usr/bin/env python3
"""End-to-End Orchestrator for Clean Pre/Post Arbitration Training and Evaluation.

1. Trains Clean Pre-Arbitration Model on MoNA clean_lmdb_pre.
2. Trains Clean Post-Arbitration Model on MoNA clean_lmdb_post.
3. Evaluates both models + rule baseline on MS2Lipid clean_lmdb_pre & clean_lmdb_post.
4. Outputs comprehensive comparison matrix.
"""
from __future__ import annotations
import argparse, json, os, subprocess, sys, time
from pathlib import Path

PYTHON = "/data1/xiahy/anaconda3/envs/my/bin/python"
BASE_DIR = "/data1/xiahy/software"
SPLITS_PATH = "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/MoNA_inputsil/split/splits_R1.json"

CLEAN_MONA_PRE = "/data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MoNA_inputsil/lmdb_pre"
CLEAN_MONA_POST = "/data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MoNA_inputsil/lmdb_post"

CLEAN_MS2LIPID_PRE = "/data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MS2Lipid_input/lmdb_pre"
CLEAN_MS2LIPID_POST = "/data1/xiahy/software/graph/artifacts/v2_training/clean_union_20261109/MS2Lipid_input/lmdb_post"

RUNS_DIR = "/data1/xiahy/software/graph/artifacts/v2_training/runs_clean_20261109"
OUTPUT_PRE = os.path.join(RUNS_DIR, "clean_pre_base")
OUTPUT_POST = os.path.join(RUNS_DIR, "clean_post_base")
LOGS_DIR = "/data1/xiahy/software/graph/artifacts/v2_training/logs_clean_20261109"


def run_cmd(cmd: list[str], log_file: str):
    print(f"\n[RUNNING] {' '.join(cmd)}", flush=True)
    print(f"Logging to: {log_file}", flush=True)
    with open(log_file, "w") as f:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, cwd=BASE_DIR)
        for line in p.stdout:
            sys.stdout.write(line)
            sys.stdout.flush()
            f.write(line)
            f.flush()
        p.wait()
        if p.returncode != 0:
            raise RuntimeError(f"Command failed with code {p.returncode}: {' '.join(cmd)}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--epochs", type=int, default=6)
    parser.add_argument("--batch_size", type=int, default=1024)
    parser.add_argument("--num_workers", type=int, default=12)
    parser.add_argument("--skip_train_pre", action="store_true")
    parser.add_argument("--skip_train_post", action="store_true")
    args = parser.parse_args()

    os.makedirs(LOGS_DIR, exist_ok=True)
    os.makedirs(RUNS_DIR, exist_ok=True)

    # 1. Train Pre-Arbitration Model
    ckpt_pre = os.path.join(OUTPUT_PRE, "best_checkpoint.pt")
    if not args.skip_train_pre and not os.path.exists(ckpt_pre):
        print("\n" + "="*70)
        print("STAGE 1: Training Clean Pre-Arbitration Model")
        print("="*70, flush=True)
        train_cmd = [
            PYTHON, "-m", "graph.training.train_mona_rerank_large",
            "--arch", "base",
            "--batch_size", str(args.batch_size),
            "--num_workers", str(args.num_workers),
            "--epochs", str(args.epochs),
            "--lr", "1e-4",
            "--device", args.device,
            "--lmdb_path", CLEAN_MONA_PRE,
            "--splits_path", SPLITS_PATH,
            "--output_dir", OUTPUT_PRE,
            "--exp_name", "clean_pre_base"
        ]
        run_cmd(train_cmd, os.path.join(LOGS_DIR, "train_clean_pre.log"))

    # 2. Train Post-Arbitration Model
    ckpt_post = os.path.join(OUTPUT_POST, "best_checkpoint.pt")
    if not args.skip_train_post and not os.path.exists(ckpt_post):
        print("\n" + "="*70)
        print("STAGE 2: Training Clean Post-Arbitration Model")
        print("="*70, flush=True)
        train_cmd = [
            PYTHON, "-m", "graph.training.train_mona_rerank_large",
            "--arch", "base",
            "--batch_size", str(args.batch_size),
            "--num_workers", str(args.num_workers),
            "--epochs", str(args.epochs),
            "--lr", "1e-4",
            "--device", args.device,
            "--lmdb_path", CLEAN_MONA_POST,
            "--splits_path", SPLITS_PATH,
            "--output_dir", OUTPUT_POST,
            "--exp_name", "clean_post_base"
        ]
        run_cmd(train_cmd, os.path.join(LOGS_DIR, "train_clean_post.log"))

    # 3. Cross Evaluation Matrix
    print("\n" + "="*70)
    print("STAGE 3: Running Cross-Evaluation Matrix on Real MS2Lipid Benchmark")
    print("="*70, flush=True)

    eval_script = "/data1/xiahy/software/scripts/eval_clean_csa_accuracy.py"
    tasks = [
        ("Model_Pre_on_MS2Lipid_Pre", ckpt_pre, CLEAN_MS2LIPID_PRE),
        ("Model_Pre_on_MS2Lipid_Post", ckpt_pre, CLEAN_MS2LIPID_POST),
        ("Model_Post_on_MS2Lipid_Pre", ckpt_post, CLEAN_MS2LIPID_PRE),
        ("Model_Post_on_MS2Lipid_Post", ckpt_post, CLEAN_MS2LIPID_POST),
    ]

    eval_results = {}
    for tag, ckpt, lmdb_path in tasks:
        log_f = os.path.join(LOGS_DIR, f"eval_{tag}.log")
        eval_cmd = [
            PYTHON, eval_script,
            "--ckpt", ckpt,
            "--lmdb", lmdb_path,
            "--device", args.device,
            "--batch_size", "256",
        ]
        run_cmd(eval_cmd, log_f)

    print("\n" + "="*70)
    print("All Clean Training and Evaluation Completed Successfully!")
    print("="*70, flush=True)


if __name__ == "__main__":
    main()
