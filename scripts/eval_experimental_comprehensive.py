#!/usr/bin/env python3
"""Comprehensive Benchmark Evaluation on Real Experimental Datasets.

Evaluates Clean Reranker checkpoints on:
1. LipidSearch (biological tissue extracts: brain, liver, plasma)
2. MS2Lipid (authentic pure chemical standards)
3. GNPS (crowdsourced public community repository)

Outputs:
- Answerable / Evaluated spectra counts
- Rule Baseline Top-1, Top-3, Top-5, MRR
- Clean Model Fused Top-1, Top-3, Top-5, MRR
- Clean Model Pure Neural Top-1, MRR (ranking by r_H alone)
- Net Gain (% improvement over baseline)
- Win / Loss / Tie counts
- PC (Phosphatidylcholine) subset accuracy
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import pickle
import sys
import time

sys.path.insert(0, "/data1/xiahy/software")
import lmdb
import numpy as np
import torch
from torch.utils.data import DataLoader, Dataset

from graph.rerank.config import RerankConfig
from graph.rerank.model import CandidateRelationReranker
from graph.training.run_evidence_ablation import MonaTheoreticalDataset, create_ablation_collate_fn


def evaluate_dataset(
    model: CandidateRelationReranker,
    lmdb_path: str,
    cfg: RerankConfig,
    device: torch.device,
    batch_size: int = 128,
    num_workers: int = 4,
    max_samples: int = 0,
) -> dict:
    ds = MonaTheoreticalDataset(lmdb_path)
    if max_samples > 0:
        ds.uids = ds.uids[:max_samples]
        ds.length = len(ds.uids)

    collate_fn = create_ablation_collate_fn("full_evidence_complete", cfg)
    loader = DataLoader(
        ds,
        batch_size=batch_size,
        shuffle=False,
        num_workers=num_workers,
        pin_memory=True,
        persistent_workers=(num_workers > 0),
        prefetch_factor=2 if num_workers > 0 else None,
        collate_fn=collate_fn,
    )

    n = 0
    no_gt = 0
    base_hit = [0, 0, 0]  # top 1, 3, 5
    mod_hit = [0, 0, 0]
    pure_neural_hit = [0, 0, 0]
    base_mrr = 0.0
    mod_mrr = 0.0
    neural_mrr = 0.0

    wins = 0
    losses = 0
    ties = 0

    pc_total = 0
    pc_base_top1 = 0
    pc_mod_top1 = 0
    pc_neural_top1 = 0

    t0 = time.time()
    with torch.no_grad():
        for bi, batch in enumerate(loader):
            gb = batch["graph_batch"].to(device)
            precursor_mz = batch["precursor_mz"].to(device)
            polarity = batch["polarity"].to(device)
            peak_mz = batch["peak_mz"].to(device)
            peak_intensity = batch["peak_intensity"].to(device)
            peak_mask = batch["peak_mask"].to(device)
            csa_baselines = batch["csa_baselines"].to(device)

            with torch.amp.autocast(device_type=device.type, dtype=torch.bfloat16):
                out = model(
                    precursor_mz=precursor_mz,
                    polarity=polarity,
                    peak_mz=peak_mz,
                    peak_intensity=peak_intensity,
                    peak_mask=peak_mask,
                    graph_batch=gb,
                    csa_baseline_scores=csa_baselines,
                )

            sH = out.s_H.detach().float().cpu().numpy()
            rH = out.r_H.detach().float().cpu().numpy()
            base = csa_baselines.detach().float().cpu().numpy()

            csa_to_spec = gb.csa_to_spectrum.detach().cpu().numpy()
            csa_groups = {}
            for i, s in enumerate(csa_to_spec):
                csa_groups.setdefault(int(s), []).append(i)

            csa_of_cand = gb.graph_to_csa.detach().cpu().numpy()
            spec_of_cand = gb.graph_to_spectrum.detach().cpu().numpy()
            pos_by_spec = {}
            for p, s in enumerate(spec_of_cand):
                pos_by_spec.setdefault(int(s), []).append(p)

            B = len(batch["spectrum_uids"])
            targets_per_spec = batch.get("target_indices_per_spectrum", [[] for _ in range(B)])

            for s_idx in range(B):
                ci = csa_groups.get(s_idx, [])
                if not ci:
                    continue
                n += 1

                gt_csas = set(targets_per_spec[s_idx])
                if not gt_csas:
                    no_gt += 1
                    continue

                order_b = sorted(ci, key=lambda i: -base[i])
                order_m = sorted(ci, key=lambda i: -sH[i])
                order_neural = sorted(ci, key=lambda i: -rH[i])

                rb = next((k + 1 for k, i in enumerate(order_b) if i in gt_csas), None)
                rm = next((k + 1 for k, i in enumerate(order_m) if i in gt_csas), None)
                rn = next((k + 1 for k, i in enumerate(order_neural) if i in gt_csas), None)

                if rb:
                    base_mrr += 1.0 / rb
                    for k in range(3):
                        base_hit[k] += int(rb <= (k * 2 + 1 if k > 0 else 1))
                if rm:
                    mod_mrr += 1.0 / rm
                    for k in range(3):
                        mod_hit[k] += int(rm <= (k * 2 + 1 if k > 0 else 1))
                if rn:
                    neural_mrr += 1.0 / rn
                    for k in range(3):
                        pure_neural_hit[k] += int(rn <= (k * 2 + 1 if k > 0 else 1))

                # Win / Loss
                if rm and rb:
                    if rm < rb:
                        wins += 1
                    elif rm > rb:
                        losses += 1
                    else:
                        ties += 1

                # Check PC
                is_pc = False
                for tgt in gt_csas:
                    if tgt < len(gb.csa_keys) and gb.csa_keys[tgt][0] == "PC":
                        is_pc = True
                        break
                if is_pc:
                    pc_total += 1
                    if rb == 1:
                        pc_base_top1 += 1
                    if rm == 1:
                        pc_mod_top1 += 1
                    if rn == 1:
                        pc_neural_top1 += 1

            if (bi + 1) % 25 == 0:
                elapsed = time.time() - t0
                print(f"  Step {bi+1}/{len(loader)} | Evaluated {n} specs | Speed: {n/elapsed:.1f} spec/s", flush=True)

    denom = max(1, n - no_gt)
    return {
        "spectra_evaluated": n,
        "answerable_spectra": denom,
        "answerable_rate": denom / max(1, n) * 100.0,
        "baseline_top1": base_hit[0] / denom * 100.0,
        "baseline_top3": base_hit[1] / denom * 100.0,
        "baseline_top5": base_hit[2] / denom * 100.0,
        "baseline_mrr": base_mrr / denom,
        "model_fused_top1": mod_hit[0] / denom * 100.0,
        "model_fused_top3": mod_hit[1] / denom * 100.0,
        "model_fused_top5": mod_hit[2] / denom * 100.0,
        "model_fused_mrr": mod_mrr / denom,
        "pure_neural_top1": pure_neural_hit[0] / denom * 100.0,
        "pure_neural_mrr": neural_mrr / denom,
        "wins": wins,
        "losses": losses,
        "ties": ties,
        "net_gain": (mod_hit[0] - base_hit[0]) / denom * 100.0,
        "pc_total": pc_total,
        "pc_baseline_top1": pc_base_top1 / max(1, pc_total) * 100.0 if pc_total > 0 else 0.0,
        "pc_model_top1": pc_mod_top1 / max(1, pc_total) * 100.0 if pc_total > 0 else 0.0,
        "pc_pure_neural_top1": pc_neural_top1 / max(1, pc_total) * 100.0 if pc_total > 0 else 0.0,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ckpt", default="/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_pre_clean_evidence/best_checkpoint.pt")
    parser.add_argument("--device", default="cuda:1")
    parser.add_argument("--batch_size", type=int, default=128)
    parser.add_argument("--num_workers", type=int, default=4)
    parser.add_argument("--max_samples", type=int, default=2000, help="Number of samples to evaluate per dataset (e.g. 2000)")
    parser.add_argument("--out", default="/data1/xiahy/software/graph/artifacts/v2_training/experimental_benchmarks_evaluation.json")
    args = parser.parse_args()

    dev = torch.device(args.device if torch.cuda.is_available() else "cpu")
    print(f"Loading checkpoint from: {args.ckpt}")
    print(f"Running on device: {dev}")
    ckpt = torch.load(args.ckpt, map_location="cpu")
    cfg = ckpt["cfg"]

    model = CandidateRelationReranker(cfg).to(dev)
    model.load_state_dict(ckpt["model_state_dict"])
    model.eval()

    test_datasets = {
        "LipidSearch (Biological Tissue)": "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/LipidSearch_input/lmdb_post",
        "MS2Lipid (Chemical Standards)": "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/MS2Lipid_input/lmdb_post",
        "GNPS (Public Repository)": "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/GNPS_input/lmdb_post",
    }

    results = {}
    for name, path in test_datasets.items():
        print(f"\n=======================================================")
        print(f"Evaluating on: {name}")
        print(f"LMDB Path: {path}")
        print(f"Max Samples: {args.max_samples}")
        print(f"=======================================================")
        res = evaluate_dataset(
            model=model,
            lmdb_path=path,
            cfg=cfg,
            device=dev,
            batch_size=args.batch_size,
            num_workers=args.num_workers,
            max_samples=args.max_samples,
        )
        results[name] = res
        print(f"\n--- {name} Results Summary ---")
        print(f"  Evaluated: {res['spectra_evaluated']} | Answerable: {res['answerable_spectra']} ({res['answerable_rate']:.1f}%)")
        print(f"  Baseline Top-1: {res['baseline_top1']:.2f}% | MRR: {res['baseline_mrr']:.4f}")
        print(f"  Model Fused Top-1: {res['model_fused_top1']:.2f}% | MRR: {res['model_fused_mrr']:.4f} (Net Gain: {res['net_gain']:+.2f}%)")
        print(f"  Pure Neural Top-1: {res['pure_neural_top1']:.2f}% | MRR: {res['pure_neural_mrr']:.4f}")
        print(f"  Wins/Losses/Ties: {res['wins']} / {res['losses']} / {res['ties']}")
        if res['pc_total'] > 0:
            print(f"  PC Subset (N={res['pc_total']}): Baseline={res['pc_baseline_top1']:.2f}% -> Fused={res['pc_model_top1']:.2f}%, Neural={res['pc_pure_neural_top1']:.2f}%")

    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved all results to: {args.out}")


if __name__ == "__main__":
    main()
