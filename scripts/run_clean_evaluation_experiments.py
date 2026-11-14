#!/usr/bin/env python3
"""Comprehensive Multi-Tier Ground Truth and Input Ablation Evaluation Suite.

Executes:
- Experiment B: 3-tier GT Re-evaluation (y^molecular, y^CSA, y^class) on existing checkpoints
- Experiment C: Pure Graph Input Representation Ablation (Legacy Buggy vs Clean Repaired)
- PC Subset In-Depth Analysis across hierarchy levels
"""
from __future__ import annotations

import argparse
import copy
import json
import os
from pathlib import Path
import pickle
import sys
import time
from typing import Any, Dict, List

sys.path.insert(0, "/data1/xiahy/software")
import lmdb
import numpy as np
import torch
from torch.utils.data import DataLoader, Dataset

from graph.rerank.config import RerankConfig
from graph.rerank.model import CandidateRelationReranker
from graph.rerank.collate_fullgraph import collate_fullgraph_batch


class EvaluationDataset(Dataset):
    """LMDB dataset supporting sample slicing."""

    def __init__(self, lmdb_path: str, max_samples: int = 1000):
        self.lmdb_path = str(lmdb_path)
        self.max_samples = max_samples
        self.env = None
        self.uids = []

        env = lmdb.open(self.lmdb_path, readonly=True, max_readers=1, lock=False)
        with env.begin() as txn:
            cursor = txn.cursor()
            for k in cursor.iternext(keys=True, values=False):
                if k == b"__keys__":
                    continue
                self.uids.append(k.decode("utf-8"))
                if self.max_samples > 0 and len(self.uids) >= self.max_samples:
                    break
        env.close()

    def _init_env(self):
        if self.env is None:
            self.env = lmdb.open(self.lmdb_path, readonly=True, max_readers=16, lock=False)

    def __len__(self):
        return len(self.uids)

    def __getitem__(self, idx: int) -> dict:
        self._init_env()
        assert self.env is not None
        uid = self.uids[idx]
        with self.env.begin() as txn:
            raw = txn.get(uid.encode("utf-8"))
            if raw is None:
                raise KeyError(f"Key {uid} not in LMDB")
            data = pickle.loads(raw)
        return data


def evaluate_stream(
    model: CandidateRelationReranker,
    dataset: EvaluationDataset,
    cfg: RerankConfig,
    device: torch.device,
    batch_size: int = 32,
    legacy_collate: bool = False,
) -> dict:
    loader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=False,
        num_workers=2,
        collate_fn=lambda b: collate_fullgraph_batch(b, cfg=cfg, max_peaks=64, max_cands_per_spec=32, legacy_mode=legacy_collate),
    )

    tiers = ["molecular", "csa", "class"]
    stats = {
        t: {
            "n": 0,
            "no_gt": 0,
            "base_hit": [0, 0, 0],  # top 1, 3, 5
            "mod_hit": [0, 0, 0],
            "pure_neural_hit": [0, 0, 0],
            "base_mrr": 0.0,
            "mod_mrr": 0.0,
            "neural_mrr": 0.0,
            "wins": 0,
            "losses": 0,
            "ties": 0,
            "pc_total": 0,
            "pc_base_top1": 0,
            "pc_mod_top1": 0,
            "pc_neural_top1": 0,
        }
        for t in tiers
    }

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
            targets_mol = batch.get("molecular_targets_per_spectrum", [[] for _ in range(B)])
            targets_csa = batch.get("csa_targets_per_spectrum", [[] for _ in range(B)])
            targets_cls = batch.get("class_targets_per_spectrum", [[] for _ in range(B)])

            for s_idx in range(B):
                ci = csa_groups.get(s_idx, [])
                if not ci:
                    continue
                pos = pos_by_spec.get(s_idx, [])

                # Candidate-level mapping: order candidates by candidate score
                # Graph candidate scores: candidate score is sH[csa] + small cand tiebreaker or cand order
                # For CSA evaluation:
                order_b_csa = sorted(ci, key=lambda i: -base[i])
                order_m_csa = sorted(ci, key=lambda i: -sH[i])
                order_n_csa = sorted(ci, key=lambda i: -rH[i])

                # For molecular candidate evaluation:
                order_b_cand = sorted(pos, key=lambda p: (-base[csa_of_cand[p]], p))
                order_m_cand = sorted(pos, key=lambda p: (-sH[csa_of_cand[p]], p))
                order_n_cand = sorted(pos, key=lambda p: (-rH[csa_of_cand[p]], p))

                spec_targets_dict = {
                    "molecular": (set(targets_mol[s_idx]), order_b_cand, order_m_cand, order_n_cand),
                    "csa": (set(targets_csa[s_idx]), order_b_csa, order_m_csa, order_n_csa),
                    "class": (set(targets_cls[s_idx]), order_b_csa, order_m_csa, order_n_csa),
                }

                for t_name, (gt_set, ob, om, on) in spec_targets_dict.items():
                    st = stats[t_name]
                    st["n"] += 1
                    if not gt_set:
                        st["no_gt"] += 1
                        continue

                    rb = next((k + 1 for k, i in enumerate(ob) if i in gt_set), None)
                    rm = next((k + 1 for k, i in enumerate(om) if i in gt_set), None)
                    rn = next((k + 1 for k, i in enumerate(on) if i in gt_set), None)

                    if rb:
                        st["base_mrr"] += 1.0 / rb
                        for k, cut in enumerate([1, 3, 5]):
                            st["base_hit"][k] += int(rb <= cut)
                    if rm:
                        st["mod_mrr"] += 1.0 / rm
                        for k, cut in enumerate([1, 3, 5]):
                            st["mod_hit"][k] += int(rm <= cut)
                    if rn:
                        st["neural_mrr"] += 1.0 / rn
                        for k, cut in enumerate([1, 3, 5]):
                            st["pure_neural_hit"][k] += int(rn <= cut)

                    if rm and rb:
                        if rm < rb:
                            st["wins"] += 1
                        elif rm > rb:
                            st["losses"] += 1
                        else:
                            st["ties"] += 1

                    # Check PC
                    is_pc = False
                    if t_name == "molecular":
                        for tgt in gt_set:
                            if tgt < len(gb.candidate_uid):
                                c_uid = gb.candidate_uid[tgt]
                                c_csa = csa_of_cand[tgt]
                                if gb.csa_keys[c_csa][0] == "PC":
                                    is_pc = True
                                    break
                    else:
                        for tgt in gt_set:
                            if tgt < len(gb.csa_keys) and gb.csa_keys[tgt][0] == "PC":
                                is_pc = True
                                break

                    if is_pc:
                        st["pc_total"] += 1
                        if rb == 1:
                            st["pc_base_top1"] += 1
                        if rm == 1:
                            st["pc_mod_top1"] += 1
                        if rn == 1:
                            st["pc_neural_top1"] += 1

    # Summarize metrics for all tiers
    results = {}
    for t_name, st in stats.items():
        denom = max(1, st["n"] - st["no_gt"])
        pct = max(1, st["pc_total"])
        results[t_name] = {
            "spectra_evaluated": st["n"],
            "answerable_spectra": denom,
            "ground_truth_coverage": denom / max(1, st["n"]) * 100.0,
            "baseline_top1": st["base_hit"][0] / denom * 100.0,
            "baseline_top3": st["base_hit"][1] / denom * 100.0,
            "baseline_top5": st["base_hit"][2] / denom * 100.0,
            "baseline_mrr": st["base_mrr"] / denom,
            "model_fused_top1": st["mod_hit"][0] / denom * 100.0,
            "model_fused_top3": st["mod_hit"][1] / denom * 100.0,
            "model_fused_top5": st["mod_hit"][2] / denom * 100.0,
            "model_fused_mrr": st["mod_mrr"] / denom,
            "pure_neural_top1": st["pure_neural_hit"][0] / denom * 100.0,
            "pure_neural_mrr": st["neural_mrr"] / denom,
            "net_gain": (st["mod_hit"][0] - st["base_hit"][0]) / denom * 100.0,
            "wins": st["wins"],
            "losses": st["losses"],
            "ties": st["ties"],
            "pc_total": st["pc_total"],
            "pc_baseline_top1": st["pc_base_top1"] / pct * 100.0 if st["pc_total"] > 0 else 0.0,
            "pc_model_fused_top1": st["pc_mod_top1"] / pct * 100.0 if st["pc_total"] > 0 else 0.0,
            "pc_pure_neural_top1": st["pc_neural_top1"] / pct * 100.0 if st["pc_total"] > 0 else 0.0,
        }
    return results


def run_all_evaluations(
    ckpt_paths: Dict[str, str],
    test_datasets: Dict[str, str],
    device: str = "cuda:2",
    max_samples: int = 1000,
    out_path: str = "/data1/xiahy/software/graph/artifacts/v2_training/multi_tier_benchmark_results.json",
):
    dev = torch.device(device if torch.cuda.is_available() else "cpu")
    print(f"Executing evaluations on {dev} (limit={max_samples} per dataset)...")

    full_results = {}

    for ckpt_name, ckpt_p in ckpt_paths.items():
        if not os.path.exists(ckpt_p):
            print(f"Skipping {ckpt_name}: not found at {ckpt_p}")
            continue

        print(f"\n=======================================================")
        print(f"Loading Checkpoint: {ckpt_name} from {ckpt_p}")
        print(f"=======================================================")
        ckpt = torch.load(ckpt_p, map_location="cpu")
        cfg = ckpt["cfg"]
        model = CandidateRelationReranker(cfg).to(dev)
        model.load_state_dict(ckpt["model_state_dict"])
        model.eval()

        ckpt_res = {}
        for ds_name, ds_path in test_datasets.items():
            if not os.path.exists(ds_path):
                print(f"Skipping {ds_name}: not found at {ds_path}")
                continue

            print(f"\n--- Evaluating {ckpt_name} on {ds_name} ---")
            ds = EvaluationDataset(ds_path, max_samples=max_samples)

            # 1. Clean Repaired Collation (Experiment B)
            t_start = time.time()
            clean_res = evaluate_stream(model, ds, cfg, dev, legacy_collate=False)
            clean_elapsed = time.time() - t_start
            print(f"  [Clean Repaired] finished in {clean_elapsed:.1f}s")
            print(f"    Molecular Top-1: Base={clean_res['molecular']['baseline_top1']:.2f}% | Model={clean_res['molecular']['model_fused_top1']:.2f}% (Gain: {clean_res['molecular']['net_gain']:+.2f}%)")
            print(f"    CSA Level Top-1: Base={clean_res['csa']['baseline_top1']:.2f}% | Model={clean_res['csa']['model_fused_top1']:.2f}% (Gain: {clean_res['csa']['net_gain']:+.2f}%)")
            print(f"    Class Level Top-1 (Inflated): Base={clean_res['class']['baseline_top1']:.2f}% | Model={clean_res['class']['model_fused_top1']:.2f}%")
            if clean_res['csa']['pc_total'] > 0:
                print(f"    PC Subset (n={clean_res['csa']['pc_total']}): CSA Base={clean_res['csa']['pc_baseline_top1']:.1f}% | CSA Model={clean_res['csa']['pc_model_fused_top1']:.1f}% | Class Base={clean_res['class']['pc_baseline_top1']:.1f}%")

            # 2. Legacy Buggy Collation (Experiment C: Input Representation Ablation)
            t_start = time.time()
            legacy_res = evaluate_stream(model, ds, cfg, dev, legacy_collate=True)
            legacy_elapsed = time.time() - t_start
            print(f"  [Legacy Buggy Input] finished in {legacy_elapsed:.1f}s")
            print(f"    CSA Level Top-1: Base={legacy_res['csa']['baseline_top1']:.2f}% | Model={legacy_res['csa']['model_fused_top1']:.2f}%")

            ckpt_res[ds_name] = {
                "clean_repaired": clean_res,
                "legacy_buggy_input": legacy_res,
                "input_ablation_gain_csa_top1": clean_res["csa"]["model_fused_top1"] - legacy_res["csa"]["model_fused_top1"],
                "input_ablation_gain_csa_mrr": clean_res["csa"]["model_fused_mrr"] - legacy_res["csa"]["model_fused_mrr"],
            }

        full_results[ckpt_name] = ckpt_res

    out_p = Path(out_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    with open(out_p, "w") as f:
        json.dump(full_results, f, indent=2)
    print(f"\nAll benchmark and ablation results successfully written to {out_p}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--device", default="cuda:2")
    parser.add_argument("--max_samples", type=int, default=1000)
    args = parser.parse_args()

    checkpoints = {
        "Theoretical_369W_Clean": "/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_clean_evidence/best_checkpoint.pt",
        "MoNA_100W_Clean": "/data1/xiahy/software/graph/artifacts/v2_training/mona_100w_clean_evidence/best_checkpoint.pt",
    }
    datasets = {
        "LipidSearch": "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/LipidSearch_input/lmdb_post",
        "MS2Lipid": "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/MS2Lipid_input/lmdb_post",
        "GNPS": "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/GNPS_input/lmdb_post",
    }

    run_all_evaluations(
        ckpt_paths=checkpoints,
        test_datasets=datasets,
        device=args.device,
        max_samples=args.max_samples,
    )
