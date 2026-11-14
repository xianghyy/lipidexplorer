#!/usr/bin/env python3
"""Experiment A: Peak Permutation Invariance Test.

Verifies whether candidate scores are invariant under peak list permutations.
Compares:
1. Legacy collation (with unaligned peak chaining F_i <-> F_{i+1})
2. Clean collation (with canonical m/z sorting)
"""
from __future__ import annotations

import copy
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, "/data1/xiahy/software")
import lmdb
import pickle
import numpy as np
import torch

from graph.rerank.collate_fullgraph import collate_fullgraph_batch
from graph.rerank.model import CandidateRelationReranker


def permute_sample(sample: dict, seed: int = 42) -> dict:
    """Permute peaks in a spectrum sample and remap candidate matched_peaks."""
    s = copy.deepcopy(sample)
    peaks = s.get("peaks", [])
    nP = len(peaks)
    if nP <= 1:
        return s

    rng = random.Random(seed)
    perm = list(range(nP))
    rng.shuffle(perm)
    # inverse mapping: old_idx -> new_idx
    old_to_new = {old_i: new_i for new_i, old_i in enumerate(perm)}

    # Permuted peak list
    s["peaks"] = [peaks[old_i] for old_i in perm]

    # Remap candidate matched peaks
    for c in s.get("candidates", []):
        m_peaks = c.get("matched_peaks", [])
        c["matched_peaks"] = [old_to_new[p] for p in m_peaks if p in old_to_new]

    return s


def run_experiment_a(
    ckpt_path: str = "/data1/xiahy/software/graph/artifacts/v2_training/theoretical_369w_clean_evidence/best_checkpoint.pt",
    lmdb_path: str = "/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/LipidSearch_input/lmdb_post",
    num_samples: int = 100,
    device: str = "cpu",
):
    print(f"Loading checkpoint from {ckpt_path}...")
    ckpt = torch.load(ckpt_path, map_location="cpu")
    cfg = ckpt["cfg"]
    dev = torch.device(device)
    model = CandidateRelationReranker(cfg).to(dev)
    model.load_state_dict(ckpt["model_state_dict"])
    model.eval()

    print(f"Loading {num_samples} spectra from {lmdb_path}...")
    env = lmdb.open(lmdb_path, readonly=True, max_readers=1, lock=False)
    samples = []
    with env.begin() as txn:
        cursor = txn.cursor()
        for k, v in cursor:
            if k == b"__keys__":
                continue
            s = pickle.loads(v)
            if len(s.get("peaks", [])) >= 3 and len(s.get("candidates", [])) >= 2:
                samples.append(s)
            if len(samples) >= num_samples:
                break
    env.close()

    print(f"Successfully collected {len(samples)} multi-peak, multi-candidate spectra.")

    # 1. Evaluate under Legacy Mode
    legacy_diffs = []
    legacy_top1_match = 0
    clean_diffs = []
    clean_top1_match = 0

    with torch.no_grad():
        for idx, s in enumerate(samples):
            s_perm = permute_sample(s, seed=1000 + idx)

            # --- Legacy Mode ---
            b_orig_leg = collate_fullgraph_batch([s], cfg=cfg, legacy_mode=True)
            b_perm_leg = collate_fullgraph_batch([s_perm], cfg=cfg, legacy_mode=True)

            out_orig_leg = model(
                precursor_mz=b_orig_leg["precursor_mz"].to(dev),
                polarity=b_orig_leg["polarity"].to(dev),
                peak_mz=b_orig_leg["peak_mz"].to(dev),
                peak_intensity=b_orig_leg["peak_intensity"].to(dev),
                peak_mask=b_orig_leg["peak_mask"].to(dev),
                graph_batch=b_orig_leg["graph_batch"].to(dev),
                csa_baseline_scores=b_orig_leg["csa_baselines"].to(dev),
            )
            out_perm_leg = model(
                precursor_mz=b_perm_leg["precursor_mz"].to(dev),
                polarity=b_perm_leg["polarity"].to(dev),
                peak_mz=b_perm_leg["peak_mz"].to(dev),
                peak_intensity=b_perm_leg["peak_intensity"].to(dev),
                peak_mask=b_perm_leg["peak_mask"].to(dev),
                graph_batch=b_perm_leg["graph_batch"].to(dev),
                csa_baseline_scores=b_perm_leg["csa_baselines"].to(dev),
            )

            s_orig_leg = out_orig_leg.s_H.cpu().numpy()
            s_perm_leg = out_perm_leg.s_H.cpu().numpy()
            diff_leg = np.abs(s_orig_leg - s_perm_leg)
            legacy_diffs.append(float(np.max(diff_leg)))
            if np.argmax(s_orig_leg) == np.argmax(s_perm_leg):
                legacy_top1_match += 1

            # --- Clean Mode ---
            b_orig_clean = collate_fullgraph_batch([s], cfg=cfg, legacy_mode=False)
            b_perm_clean = collate_fullgraph_batch([s_perm], cfg=cfg, legacy_mode=False)

            out_orig_clean = model(
                precursor_mz=b_orig_clean["precursor_mz"].to(dev),
                polarity=b_orig_clean["polarity"].to(dev),
                peak_mz=b_orig_clean["peak_mz"].to(dev),
                peak_intensity=b_orig_clean["peak_intensity"].to(dev),
                peak_mask=b_orig_clean["peak_mask"].to(dev),
                graph_batch=b_orig_clean["graph_batch"].to(dev),
                csa_baseline_scores=b_orig_clean["csa_baselines"].to(dev),
            )
            out_perm_clean = model(
                precursor_mz=b_perm_clean["precursor_mz"].to(dev),
                polarity=b_perm_clean["polarity"].to(dev),
                peak_mz=b_perm_clean["peak_mz"].to(dev),
                peak_intensity=b_perm_clean["peak_intensity"].to(dev),
                peak_mask=b_perm_clean["peak_mask"].to(dev),
                graph_batch=b_perm_clean["graph_batch"].to(dev),
                csa_baseline_scores=b_perm_clean["csa_baselines"].to(dev),
            )

            s_orig_clean = out_orig_clean.s_H.cpu().numpy()
            s_perm_clean = out_perm_clean.s_H.cpu().numpy()
            diff_clean = np.abs(s_orig_clean - s_perm_clean)
            clean_diffs.append(float(np.max(diff_clean)))
            if np.argmax(s_orig_clean) == np.argmax(s_perm_clean):
                clean_top1_match += 1

    N = len(samples)
    res = {
        "num_spectra": N,
        "legacy_mode": {
            "top1_consistency": legacy_top1_match / N * 100.0,
            "max_abs_score_delta": float(np.max(legacy_diffs)),
            "mean_abs_score_delta": float(np.mean(legacy_diffs)),
            "is_permutation_invariant": bool(np.max(legacy_diffs) < 1e-5),
        },
        "clean_mode": {
            "top1_consistency": clean_top1_match / N * 100.0,
            "max_abs_score_delta": float(np.max(clean_diffs)),
            "mean_abs_score_delta": float(np.mean(clean_diffs)),
            "is_permutation_invariant": bool(np.max(clean_diffs) < 1e-5),
        },
    }

    print("\n=======================================================")
    print("             EXPERIMENT A RESULTS SUMMARY               ")
    print("=======================================================")
    print(f"Evaluated Spectra: {N}")
    print("\n[Legacy Collation (Buggy Peak Chaining)]:")
    print(f"  Top-1 Consistency: {res['legacy_mode']['top1_consistency']:.2f}%")
    print(f"  Max Absolute Score Delta: {res['legacy_mode']['max_abs_score_delta']:.6f}")
    print(f"  Mean Absolute Score Delta: {res['legacy_mode']['mean_abs_score_delta']:.6f}")
    print(f"  Permutation Invariant: {res['legacy_mode']['is_permutation_invariant']}")
    print("\n[Clean Collation (Canonical m/z Sorting)]:")
    print(f"  Top-1 Consistency: {res['clean_mode']['top1_consistency']:.2f}%")
    print(f"  Max Absolute Score Delta: {res['clean_mode']['max_abs_score_delta']:.6f}")
    print(f"  Mean Absolute Score Delta: {res['clean_mode']['mean_abs_score_delta']:.6f}")
    print(f"  Permutation Invariant: {res['clean_mode']['is_permutation_invariant']}")

    out_file = Path("/data1/xiahy/software/graph/artifacts/v2_training/experiment_a_permutation_results.json")
    out_file.parent.mkdir(parents=True, exist_ok=True)
    with open(out_file, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Experiment A results to {out_file}")


if __name__ == "__main__":
    run_experiment_a()
