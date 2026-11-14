#!/usr/bin/env python3
"""Comprehensive Benchmark Evaluation on Real Experimental Datasets.

Evaluates Clean Reranker checkpoints on:
1. LipidSearch (biological tissue extracts: brain, liver, plasma)
2. GNPS (crowdsourced public community repository)
3. MS2Lipid (authentic pure chemical standards)

Outputs:
- Answerable / Evaluated spectra counts
- Rule Baseline Top-1, Top-3, Top-5, Top-10, Top-20, MRR
- Clean Model Fused Top-1, Top-3, Top-5, Top-10, Top-20, MRR
- Clean Model Pure Neural Top-1, Top-3, Top-5, MRR (ranking by r_H alone)
- Net Gain (% improvement over baseline)
- Win / Loss / Tie counts
- Per-class breakdown (PC, PE, TG, SM, Cer, PS, PI, PG, FA, DG, LPC, LPE)
"""
from __future__ import annotations

import argparse
from collections import defaultdict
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
    batch_size: int = 256,
    num_workers: int = 6,
    max_samples: int = 0,
) -> dict:
    ds = MonaTheoreticalDataset(lmdb_path)
    total_uids = len(ds.uids)
    if max_samples > 0 and max_samples < total_uids:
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
    k_cutoffs = [1, 3, 5, 10, 20]
    base_hit = [0] * len(k_cutoffs)
    mod_hit = [0] * len(k_cutoffs)
    pure_neural_hit = [0] * len(k_cutoffs)
    base_mrr = 0.0
    mod_mrr = 0.0
    neural_mrr = 0.0

    wins = 0
    losses = 0
    ties = 0

    class_stats = defaultdict(lambda: {
        "total": 0,
        "base_top1": 0,
        "mod_top1": 0,
        "neural_top1": 0,
    })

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
                    for ki, k in enumerate(k_cutoffs):
                        if rb <= k:
                            base_hit[ki] += 1
                if rm:
                    mod_mrr += 1.0 / rm
                    for ki, k in enumerate(k_cutoffs):
                        if rm <= k:
                            mod_hit[ki] += 1
                if rn:
                    neural_mrr += 1.0 / rn
                    for ki, k in enumerate(k_cutoffs):
                        if rn <= k:
                            pure_neural_hit[ki] += 1

                # Win / Loss / Tie
                if rm and rb:
                    if rm < rb:
                        wins += 1
                    elif rm > rb:
                        losses += 1
                    else:
                        ties += 1

                # Class breakdown
                gt_cls_set = set()
                for tgt in gt_csas:
                    if tgt < len(gb.csa_keys):
                        gt_cls_set.add(gb.csa_keys[tgt][0])
                for cls_name in gt_cls_set:
                    cst = class_stats[cls_name]
                    cst["total"] += 1
                    if rb == 1:
                        cst["base_top1"] += 1
                    if rm == 1:
                        cst["mod_top1"] += 1
                    if rn == 1:
                        cst["neural_top1"] += 1

            if (bi + 1) % 30 == 0 or (bi + 1) == len(loader):
                elapsed = time.time() - t0
                rate = n / elapsed if elapsed > 0 else 0
                eta = (len(ds.uids) - n) / rate / 60 if rate > 0 else 0
                print(f"  Step {bi+1:4d}/{len(loader)} | Evaluated {n:5d}/{len(ds.uids)} specs | Speed: {rate:6.1f} spec/s | ETA: {eta:.1f}m", flush=True)

    denom = max(1, n - no_gt)
    res = {
        "total_spectra": len(ds.uids),
        "spectra_evaluated": n,
        "answerable_spectra": denom,
        "answerable_rate": denom / max(1, n) * 100.0,
        "baseline_top1": base_hit[0] / denom * 100.0,
        "baseline_top3": base_hit[1] / denom * 100.0,
        "baseline_top5": base_hit[2] / denom * 100.0,
        "baseline_top10": base_hit[3] / denom * 100.0,
        "baseline_top20": base_hit[4] / denom * 100.0,
        "baseline_mrr": base_mrr / denom,
        "model_fused_top1": mod_hit[0] / denom * 100.0,
        "model_fused_top3": mod_hit[1] / denom * 100.0,
        "model_fused_top5": mod_hit[2] / denom * 100.0,
        "model_fused_top10": mod_hit[3] / denom * 100.0,
        "model_fused_top20": mod_hit[4] / denom * 100.0,
        "model_fused_mrr": mod_mrr / denom,
        "pure_neural_top1": pure_neural_hit[0] / denom * 100.0,
        "pure_neural_top3": pure_neural_hit[1] / denom * 100.0,
        "pure_neural_top5": pure_neural_hit[2] / denom * 100.0,
        "pure_neural_top10": pure_neural_hit[3] / denom * 100.0,
        "pure_neural_top20": pure_neural_hit[4] / denom * 100.0,
        "pure_neural_mrr": neural_mrr / denom,
        "wins": wins,
        "losses": losses,
        "ties": ties,
        "net_gain": (mod_hit[0] - base_hit[0]) / denom * 100.0,
        "classes": {},
    }

    # Format class breakdown
    for cls_name, cst in sorted(class_stats.items(), key=lambda kv: -kv[1]["total"]):
        tot = cst["total"]
        if tot >= 20:  # Only report classes with meaningful sample count
            res["classes"][cls_name] = {
                "total": tot,
                "baseline_top1": cst["base_top1"] / tot * 100.0,
                "model_fused_top1": cst["mod_top1"] / tot * 100.0,
                "pure_neural_top1": cst["neural_top1"] / tot * 100.0,
                "net_gain": (cst["mod_top1"] - cst["base_top1"]) / tot * 100.0,
            }

    return res


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ckpt", default="/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_pre_clean_evidence/best_checkpoint.pt")
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--batch_size", type=int, default=256)
    parser.add_argument("--num_workers", type=int, default=6)
    parser.add_argument("--max_samples", type=int, default=0, help="0 for full evaluation, or e.g. 5000")
    parser.add_argument("--datasets", nargs="+", default=["LipidSearch", "GNPS"], help="Datasets to evaluate (LipidSearch, GNPS, MS2Lipid)")
    parser.add_argument("--out", default="/data1/xiahy/software/graph/artifacts/v2_training/full_experimental_benchmarks_results.json")
    args = parser.parse_args()

    dev = torch.device(args.device if torch.cuda.is_available() else "cpu")
    print(f"Loading checkpoint from: {args.ckpt}")
    print(f"Device: {dev} | Batch Size: {args.batch_size} | Workers: {args.num_workers}")
    print(f"Datasets to evaluate: {args.datasets}")
    print(f"Sample limit: {'FULL (all entries)' if args.max_samples == 0 else args.max_samples}")

    ckpt = torch.load(args.ckpt, map_location="cpu")
    cfg = ckpt["cfg"]

    model = CandidateRelationReranker(cfg).to(dev)
    model.load_state_dict(ckpt["model_state_dict"])
    model.eval()

    all_dataset_paths = {
        "LipidSearch": ("/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/LipidSearch_input/lmdb_post", "Biological Tissue Extracts (Brain, Liver, Plasma)"),
        "GNPS": ("/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/GNPS_input/lmdb_post", "Crowdsourced Community Mass Spectrometry Repository"),
        "MS2Lipid": ("/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/MS2Lipid_input/lmdb_post", "Commercial Authentic Chemical Standards"),
    }

    results = {}
    for ds_key in args.datasets:
        if ds_key not in all_dataset_paths:
            print(f"Unknown dataset: {ds_key}, skipping.")
            continue
        path, desc = all_dataset_paths[ds_key]
        print(f"\n{'='*70}")
        print(f"FULL BENCHMARK EVALUATION: {ds_key}")
        print(f"Description: {desc}")
        print(f"LMDB Path: {path}")
        print(f"{'='*70}")

        res = evaluate_dataset(
            model=model,
            lmdb_path=path,
            cfg=cfg,
            device=dev,
            batch_size=args.batch_size,
            num_workers=args.num_workers,
            max_samples=args.max_samples,
        )
        results[ds_key] = res

        print(f"\n--- {ds_key} Full Evaluation Summary ---")
        print(f"  Total: {res['total_spectra']} | Answerable: {res['answerable_spectra']} ({res['answerable_rate']:.1f}%)")
        print(f"  Baseline Top-1: {res['baseline_top1']:.2f}% | Top-3: {res['baseline_top3']:.2f}% | Top-5: {res['baseline_top5']:.2f}% | MRR: {res['baseline_mrr']:.4f}")
        print(f"  Model Fused Top-1: {res['model_fused_top1']:.2f}% | Top-3: {res['model_fused_top3']:.2f}% | Top-5: {res['model_fused_top5']:.2f}% | MRR: {res['model_fused_mrr']:.4f}")
        print(f"  Net Gain: {res['net_gain']:+.2f}% | Wins: {res['wins']} | Losses: {res['losses']} | Ties: {res['ties']}")
        print(f"  Pure Neural Top-1: {res['pure_neural_top1']:.2f}% | Top-3: {res['pure_neural_top3']:.2f}% | MRR: {res['pure_neural_mrr']:.4f}")

        if res["classes"]:
            print(f"\n  Top Lipid Classes Breakdown:")
            for cls_name, cinfo in list(res["classes"].items())[:8]:
                print(f"    - {cls_name:6s} (N={cinfo['total']:4d}): Baseline={cinfo['baseline_top1']:.2f}% -> Fused={cinfo['model_fused_top1']:.2f}% (Gain: {cinfo['net_gain']:+.2f}%), Neural={cinfo['pure_neural_top1']:.2f}%")

    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nAll complete evaluation results saved to: {args.out}")


if __name__ == "__main__":
    main()
