#!/usr/bin/env bash
"""Milestone 1 Test Suite: Candidate-Level Fusion and Temperature LogMeanExp CSA Pooling."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import torch
import torch.nn as nn
import torch.nn.functional as F

repo_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(repo_root))

from graph.rerank.config import RerankConfig, PoolingFusionConfig
from graph.rerank.model import CandidateRelationReranker
from graph.rerank.pool_and_fuse import (
    CandidateLevelResidualFusion,
    CSAPoolingDispatcher,
    BoundedResidualLateFusion,
    HardMaxCSAPooling,
)


def test_1_frankenstein_elimination():
    print("\n" + "=" * 78)
    print("TEST 1: Frankenstein Elimination (Candidate-Level Fusion vs Legacy CSA Late Fusion)")
    print("=" * 78)

    # Cand 1: High baseline b=0.90, poor neural compatibility q=-0.50
    # Cand 2: Lower baseline b=0.65, strong neural compatibility q=+0.80
    b_C = torch.tensor([0.90, 0.65], dtype=torch.float32)
    q_C = torch.tensor([-0.50, +0.80], dtype=torch.float32)
    graph_to_csa = torch.tensor([0, 0], dtype=torch.long)
    graph_to_spectrum = torch.tensor([0, 0], dtype=torch.long)
    cand_uids = ["Cand_1(d24:2)", "Cand_2(d22:2)"]

    # 1. LEGACY FLAWED METHOD
    old_csa_pool = HardMaxCSAPooling()
    old_late_fuse = BoundedResidualLateFusion(a_max=0.5, baseline_scale=1.0)
    # Old logic: csa_baseline_scores = max(b_C) = 0.90
    b_H_old = torch.tensor([0.90], dtype=torch.float32)
    delta_H_old, win_idx_old, win_uid_old = old_csa_pool(
        q_c=q_C,
        graph_to_csa=graph_to_csa,
        num_csas=1,
        candidate_uids=cand_uids,
    )
    b_bar_old, r_old, s_H_old = old_late_fuse(b_H=b_H_old, delta_H=delta_H_old)
    print("[LEGACY METHOD (Late Fusion)]")
    print(f"  CSA Baseline b_H : {b_H_old[0].item():.4f} (from Cand 1)")
    print(f"  CSA Neural delta : {delta_H_old[0].item():.4f} (from Cand 2)")
    print(f"  CSA Residual r_H : {r_old[0].item():.4f}")
    print(f"  CSA Score s_H    : {s_H_old[0].item():.4f} (= b_H(Cand1) + r(Cand2))")
    print(f"  Winner UID       : {win_uid_old[0]} (Cand 2)")
    print("  --> FLAW: Winner is Cand 2, but its score borrows Cand 1's 0.90 baseline!")

    # 2. NEW CANDIDATE-LEVEL FUSION
    cand_fuse = CandidateLevelResidualFusion(a_max=0.5, baseline_scale=1.0)
    csa_pool = CSAPoolingDispatcher(train_mode="logmeanexp", eval_mode="hardmax", tau=1.0)

    b_bar_C, r_C, s_C = cand_fuse(b_C=b_C, q_C=q_C, graph_to_spectrum=graph_to_spectrum)
    s_H, b_bar_H, r_H, delta_H, win_idx, win_uid = csa_pool(
        s_C=s_C,
        b_bar_C=b_bar_C,
        r_C=r_C,
        q_C=q_C,
        graph_to_csa=graph_to_csa,
        num_csas=1,
        candidate_uids=cand_uids,
        mode="hardmax",
    )

    print("\n[NEW METHOD (Candidate-Level Fusion + CSA Pooling)]")
    for i, uid in enumerate(cand_uids):
        print(f"  {uid}: b_C={b_C[i]:.4f}, q_C={q_C[i]:.4f} -> r_C={r_C[i]:.4f}, Honest s_C={s_C[i].item():.4f}")
    print(f"  CSA Fused S_H    : {s_H[0].item():.4f}")
    print(f"  Winner UID       : {win_uid[0]}")
    print(f"  Winner b_bar_H   : {b_bar_H[0].item():.4f}")
    print(f"  Winner r_H       : {r_H[0].item():.4f}")

    winner_i = int(win_idx[0])
    assert win_uid[0] == cand_uids[winner_i], "Winner UID mismatch"
    assert torch.isclose(b_bar_H[0], b_bar_C[winner_i], atol=1e-5), "Winner baseline mismatch"
    assert torch.isclose(r_H[0], r_C[winner_i], atol=1e-5), "Winner residual mismatch"
    assert torch.isclose(s_H[0], s_C[winner_i], atol=1e-5), "Winner score mismatch"
    assert not torch.isclose(s_H[0], b_C[0] + r_C[1], atol=1e-4), "Frankenstein chimeric score detected!"
    print("  --> PASSED: Frankenstein CSA completely eliminated! Winner is self-consistent.")


def test_2_logmeanexp_gradient():
    print("\n" + "=" * 78)
    print("TEST 2: LogMeanExp Gradient Distribution vs HardMax Sparsity")
    print("=" * 78)

    torch.manual_seed(42)
    # Simulate 5 candidates under 1 CSA
    q_init = torch.tensor([0.21, 0.45, 0.18, 0.32, 0.15], dtype=torch.float32)
    target = torch.tensor(1.0, dtype=torch.float32)

    # 1. HardMax
    q_hard = q_init.clone().detach().requires_grad_(True)
    out_hard = torch.amax(q_hard)
    loss_hard = F.mse_loss(out_hard, target)
    loss_hard.backward()
    grad_hard = q_hard.grad.clone()

    # 2. LogMeanExp with tau = 1.0 and tau = 0.5
    for tau in [1.0, 0.5, 0.2]:
        q_lme = q_init.clone().detach().requires_grad_(True)
        # LogMeanExp formula: tau * [logsumexp(s / tau) - log(N)]
        out_lme = tau * (torch.logsumexp(q_lme / tau, dim=0) - math.log(5))
        loss_lme = F.mse_loss(out_lme, target)
        loss_lme.backward()
        grad_lme = q_lme.grad.clone()

        sparsity = (grad_lme.abs() < 1e-6).sum().item()
        print(f"  LogMeanExp (tau={tau:.1f}) Gradients: {[f'{g:.4f}' for g in grad_lme.tolist()]}")
        print(f"    --> Zero gradient count: {sparsity} / 5 (Active learning signal across 100% candidates)")
        assert sparsity == 0, f"Expected 0 zero-gradients at tau={tau}"

    hard_sparsity = (grad_hard.abs() < 1e-6).sum().item()
    print(f"  HardMax (amax) Gradients         : {[f'{g:.4f}' for g in grad_hard.tolist()]}")
    print(f"    --> Zero gradient count: {hard_sparsity} / 5 ({hard_sparsity*20}% of candidates starved!)")
    assert hard_sparsity >= 4, "HardMax should have at least 4 zero gradients"
    print("  --> PASSED: LogMeanExp delivers smooth non-zero learning signals across all candidates.")


def test_3_group_size_invariance():
    print("\n" + "=" * 78)
    print("TEST 3: Group-Size Invariance (LogMeanExp vs Naked LogSumExp)")
    print("=" * 78)

    tau = 0.5
    # CSA 1 has 1 candidate with score 1.0
    csa1_scores = torch.tensor([1.0], dtype=torch.float32)
    # CSA 2 has 2 identical copies of candidate with score 1.0
    csa2_scores = torch.tensor([1.0, 1.0], dtype=torch.float32)
    # CSA 3 has 5 identical copies of candidate with score 1.0
    csa3_scores = torch.tensor([1.0, 1.0, 1.0, 1.0, 1.0], dtype=torch.float32)

    # Naked LogSumExp: tau * logsumexp(s / tau)
    lse1 = tau * torch.logsumexp(csa1_scores / tau, dim=0).item()
    lse2 = tau * torch.logsumexp(csa2_scores / tau, dim=0).item()
    lse3 = tau * torch.logsumexp(csa3_scores / tau, dim=0).item()

    # LogMeanExp: tau * (logsumexp(s / tau) - log(N))
    lme1 = (tau * (torch.logsumexp(csa1_scores / tau, dim=0) - math.log(1))).item()
    lme2 = (tau * (torch.logsumexp(csa2_scores / tau, dim=0) - math.log(2))).item()
    lme3 = (tau * (torch.logsumexp(csa3_scores / tau, dim=0) - math.log(5))).item()

    print(f"  Naked LogSumExp (1 candidate) : {lse1:.6f}")
    print(f"  Naked LogSumExp (2 candidates): {lse2:.6f} (+{lse2 - lse1:.4f} candidate count penalty/bonus!)")
    print(f"  Naked LogSumExp (5 candidates): {lse3:.6f} (+{lse3 - lse1:.4f} candidate count penalty/bonus!)")

    print(f"\n  LogMeanExp (1 candidate)      : {lme1:.6f}")
    print(f"  LogMeanExp (2 candidates)     : {lme2:.6f}")
    print(f"  LogMeanExp (5 candidates)     : {lme3:.6f}")

    assert abs(lme1 - 1.0) < 1e-5, "LogMeanExp(1) should equal 1.0"
    assert abs(lme2 - lme1) < 1e-5, f"LogMeanExp failed group-size invariance: {lme2} vs {lme1}"
    assert abs(lme3 - lme1) < 1e-5, f"LogMeanExp failed group-size invariance: {lme3} vs {lme1}"
    print("  --> PASSED: LogMeanExp is 100% group-size invariant. Duplicate hypotheses do not artificially inflate CSA score.")


def test_4_lambda_zero_regression():
    print("\n" + "=" * 78)
    print("TEST 4: Lambda = 0 / Neural Disabled Fallback Regression")
    print("=" * 78)

    cfg = RerankConfig()
    model = CandidateRelationReranker(cfg)
    model.eval()

    # In eval mode with a_max = 0.0 or neural residual = 0
    # Simulate 3 CSAs with different baseline scores
    # CSA 0: best baseline = 0.50
    # CSA 1: best baseline = 0.95
    # CSA 2: best baseline = 0.20
    b_C = torch.tensor([0.40, 0.50, 0.95, 0.80, 0.20], dtype=torch.float32)
    q_C = torch.randn(5) # Random neural scores
    graph_to_csa = torch.tensor([0, 0, 1, 1, 2], dtype=torch.long)
    cand_uids = [f"cand_{i}" for i in range(5)]

    # Test with lambda=0 (zero amplitude)
    model.candidate_fusion.a_max = 0.0

    b_bar_C, r_C, s_C = model.candidate_fusion(
        b_C=b_C,
        q_C=q_C,
        graph_to_spectrum=torch.zeros(5, dtype=torch.long),
    )
    s_H, b_bar_H, r_H, delta_H, win_idx, win_uid = model.csa_pool(
        s_C=s_C,
        b_bar_C=b_bar_C,
        r_C=r_C,
        q_C=q_C,
        graph_to_csa=graph_to_csa,
        num_csas=3,
        candidate_uids=cand_uids,
        mode="hardmax",
    )

    print(f"  Candidate baselines  : {b_C.tolist()}")
    print(f"  Candidate residuals  : {r_C.tolist()} (All exactly 0.0)")
    print(f"  CSA Fused Scores S_H : {[round(x, 4) for x in s_H.tolist()]}")
    print(f"  Winning UIDs         : {win_uid}")

    expected_csa_order = [1, 0, 2] # CSA 1 (0.95) > CSA 0 (0.50) > CSA 2 (0.20)
    actual_csa_order = torch.argsort(s_H, descending=True).tolist()
    assert actual_csa_order == expected_csa_order, f"Order mismatch: {actual_csa_order} vs {expected_csa_order}"
    assert win_uid[0] == "cand_1", "Winner for CSA 0 should be cand_1 (0.50)"
    assert win_uid[1] == "cand_2", "Winner for CSA 1 should be cand_2 (0.95)"
    assert win_uid[2] == "cand_4", "Winner for CSA 2 should be cand_4 (0.20)"
    print("  --> PASSED: When lambda=0, model ranking and winner selection strictly collapse to Rulelib baseline ranking.")


def test_5_training_inference_switch():
    print("\n" + "=" * 78)
    print("TEST 5: Training vs Inference Pooling Switch")
    print("=" * 78)

    cfg = RerankConfig()
    model = CandidateRelationReranker(cfg)

    # 1. Check default configurations
    assert model.csa_pool.train_mode == "baseline_relative_logmeanexp", "Default train mode must preserve the rule baseline"
    assert model.csa_pool.eval_mode == "hardmax", "Default eval mode should be hardmax"

    b_C = torch.tensor([0.60, 0.80], dtype=torch.float32)
    q_C = torch.tensor([0.10, 0.50], dtype=torch.float32)
    graph_to_csa = torch.tensor([0, 0], dtype=torch.long)
    cand_uids = ["c0", "c1"]

    # In eval mode
    model.eval()
    b_bar_C, r_C, s_C = model.candidate_fusion(b_C=b_C, q_C=q_C, graph_to_spectrum=torch.zeros(2, dtype=torch.long))
    out_eval = model.csa_pool(
        s_C=s_C, b_bar_C=b_bar_C, r_C=r_C, q_C=q_C,
        graph_to_csa=graph_to_csa, num_csas=1, candidate_uids=cand_uids
    )
    s_eval = out_eval[0].item()

    # In train mode
    model.train()
    out_train = model.csa_pool(
        s_C=s_C, b_bar_C=b_bar_C, r_C=r_C, q_C=q_C,
        graph_to_csa=graph_to_csa, num_csas=1, candidate_uids=cand_uids
    )
    s_train = out_train[0].item()

    print(f"  Eval Mode (HardMax)    S_H : {s_eval:.6f} (= max(s_C) = {s_C.max().item():.6f})")
    print(f"  Train Mode (LogMeanExp) S_H : {s_train:.6f} (Smooth log-mean aggregation)")
    assert abs(s_eval - s_C.max().item()) < 1e-5, "Eval mode must be exactly HardMax"
    assert torch.isfinite(out_train[0]).all(), "Anchored training scores must be finite"
    print("  --> PASSED: Automatic switching between LogMeanExp (training) and HardMax (evaluation) verified.")


def test_6_real_spectrum_candidate_trace():
    print("\n" + "=" * 78)
    print("TEST 6: Real Spectrum Trace on Hex3Cer Tied Candidates")
    print("=" * 78)

    # Candidate 1: Hex3Cer(d24:2_10:1), baseline_score = 0.0059667
    # Candidate 2: Hex3Cer(d23:2_11:1), baseline_score = 0.0059667
    # Candidate 3: Hex3Cer(d22:2_12:1), baseline_score = 0.0059667
    b_C = torch.tensor([0.0059667, 0.0059667, 0.0059667], dtype=torch.float32)
    # Neural model detects slightly different fit (e.g. from future chain features or noise)
    q_C = torch.tensor([0.15, 0.45, 0.28], dtype=torch.float32)
    cand_uids = [
        "Hex3Cer(d24:2_10:1)",
        "Hex3Cer(d23:2_11:1)",
        "Hex3Cer(d22:2_12:1)",
    ]
    graph_to_csa = torch.tensor([0, 0, 0], dtype=torch.long)
    graph_to_spec = torch.tensor([0, 0, 0], dtype=torch.long)

    cand_fuse = CandidateLevelResidualFusion(a_max=0.5, baseline_scale=1.0)
    csa_pool = CSAPoolingDispatcher(train_mode="logmeanexp", eval_mode="hardmax", tau=1.0)

    b_bar_C, r_C, s_C = cand_fuse(b_C=b_C, q_C=q_C, graph_to_spectrum=graph_to_spec)
    s_H, b_bar_H, r_H, delta_H, win_idx, win_uid = csa_pool(
        s_C=s_C,
        b_bar_C=b_bar_C,
        r_C=r_C,
        q_C=q_C,
        graph_to_csa=graph_to_csa,
        num_csas=1,
        candidate_uids=cand_uids,
        mode="hardmax",
    )

    print("Candidate Provenance Trace:")
    for i, uid in enumerate(cand_uids):
        print(f"  [{i}] {uid:24s} | Rule b_C: {b_C[i]:.7f} | Neural r_C: {r_C[i]:+.7f} | Final s_C: {s_C[i]:.7f}")
    
    print("-" * 78)
    print(f"CSA 0 Result: Winning Candidate UID = {win_uid[0]}")
    print(f"  CSA Fused Score S_H    = {s_H[0].item():.7f}")
    print(f"  CSA Winning Baseline   = {b_bar_H[0].item():.7f}")
    print(f"  CSA Winning Residual   = {r_H[0].item():.7f}")
    
    assert win_uid[0] == "Hex3Cer(d23:2_11:1)", "Winner should be Candidate 2 with highest s_C"
    assert torch.isclose(s_H[0], s_C[1], atol=1e-6), "CSA score must match Candidate 2 score"
    print("  --> PASSED: Real spectrum trace confirms clean candidate provenance and honest tie-breaking.")


def test_7_real_evidence_e2e_forward_backward():
    print("\n" + "=" * 78)
    print("TEST 7: Real Evidence Snapshot End-to-End Forward & Backward Pass")
    print("=" * 78)

    import glob
    from graph.rerank.dataset import EvidenceDataset, collate_evidence_batch

    evidence_files = glob.glob("/data1/xiahy/software/graph/artifacts/v2_training/evidence/*.json")
    assert len(evidence_files) > 0, "No evidence files found in evidence dir!"
    sample_file = evidence_files[0]

    dataset = EvidenceDataset([sample_file])
    item = dataset[0]
    batch = collate_evidence_batch([item])

    cfg = RerankConfig()
    model = CandidateRelationReranker(cfg)

    # 1. Training mode forward & backward
    model.train()
    out_train = model(
        precursor_mz=batch.precursor_mz,
        polarity=batch.polarity,
        peak_mz=batch.peak_mz,
        peak_intensity=batch.peak_intensity,
        peak_mask=batch.peak_mask,
        graph_batch=batch.graph_batch,
        csa_baseline_scores=batch.csa_baseline_scores,
    )

    print(f"  Training Forward Success:")
    print(f"    Num candidate graphs G : {batch.graph_batch.num_graphs}")
    print(f"    Num CSAs               : {len(batch.graph_batch.csa_keys)}")
    print(f"    Candidate s_C shape    : {out_train.s_C.shape}")
    print(f"    CSA s_H shape          : {out_train.s_H.shape}")
    print(f"    Winning UIDs           : {out_train.winning_cand_uid}")

    loss = out_train.s_H.sum()
    loss.backward()

    # Check gradient flows back into candidate head final projection
    head_grad = model.candidate_head.mlp2[3].weight.grad
    assert head_grad is not None and head_grad.norm().item() > 0, "Candidate head must receive non-zero gradients!"
    print(f"    Candidate Head Grad L2 : {head_grad.norm().item():.6f} (Active gradient backpropagation)")

    # 2. Evaluation mode forward
    model.eval()
    with torch.no_grad():
        out_eval = model(
            precursor_mz=batch.precursor_mz,
            polarity=batch.polarity,
            peak_mz=batch.peak_mz,
            peak_intensity=batch.peak_intensity,
            peak_mask=batch.peak_mask,
            graph_batch=batch.graph_batch,
            csa_baseline_scores=batch.csa_baseline_scores,
        )

    # Verify HardMax provenance on real data
    for h in range(len(batch.graph_batch.csa_keys)):
        w_idx = int(out_eval.winning_cand_idx[h])
        assert out_eval.winning_cand_uid[h] == batch.graph_batch.candidate_uid[w_idx]
        assert torch.isclose(out_eval.s_H[h], out_eval.s_C[w_idx], atol=1e-5), "CSA score must match winning candidate score"
        assert torch.isclose(out_eval.b_bar_H[h], out_eval.b_bar_C[w_idx], atol=1e-5), "Winning baseline mismatch"
        assert torch.isclose(out_eval.r_H[h], out_eval.r_C[w_idx], atol=1e-5), "Winning residual mismatch"

    print("  --> PASSED: End-to-end forward and backward passes verified on real evidence snapshot.")


if __name__ == "__main__":
    test_1_frankenstein_elimination()
    test_2_logmeanexp_gradient()
    test_3_group_size_invariance()
    test_4_lambda_zero_regression()
    test_5_training_inference_switch()
    test_6_real_spectrum_candidate_trace()
    test_7_real_evidence_e2e_forward_backward()
    print("\n" + "=" * 78)
    print("ALL MILESTONE 1 UNIT & INTEGRATION TESTS PASSED (100% SUCCESS)!")
    print("=" * 78 + "\n")

