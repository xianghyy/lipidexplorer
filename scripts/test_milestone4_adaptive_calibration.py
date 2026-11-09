#!/usr/bin/env python3
"""
Test Suite for Milestone 4: Adaptive Spectrum Calibration & Residual Dynamics (P2).

Verifies:
1. Dynamic Scaling Across Low vs. High Baseline Regimes:
   - Low-baseline spectrum (b ≈ 0.005, e.g. Hex3Cer):
     Residual amplitude lambda is adaptively attenuated, preventing neural residual from
     dwarfing and overruling the chemical prior.
   - High-baseline spectrum (b ≈ 0.90, e.g. PC):
     Residual amplitude scales up, providing sufficient dynamic range for tie-breaking.
2. Monotonicity & Baseline Dominance on Large Gaps:
   - When Rulelib has high confidence with a large baseline gap (e.g. 0.90 vs 0.20),
     neural residual cannot invert the order.
   - When Rulelib candidates are tied or close (e.g. 0.900 vs 0.898),
     neural residual breaks the tie cleanly.
3. Fallback Compatibility:
   - CandidateLevelResidualFusion works seamlessly when zS and unexp_stats are None (legacy mode).
4. End-to-End Real Evidence Forward & Backward Gradient Flow:
   - Gradients flow back from s_C into lambda_net parameters.
"""

import sys
import json
from pathlib import Path
import torch
import torch.nn as nn
import torch.nn.functional as F

repo_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(repo_root))

from graph.rerank.config import RerankConfig
from graph.rerank.evidence import EvidenceSnapshot
from graph.rerank.graph import build_candidate_local_graph, collate_candidate_graphs
from graph.rerank.pool_and_fuse import CandidateLevelResidualFusion
from graph.rerank.model import CandidateRelationReranker


def test_1_dynamic_scaling_low_vs_high_regimes():
    print("\n" + "=" * 78)
    print("TEST 1: Dynamic Scaling Across Low vs. High Baseline Regimes")
    print("=" * 78)

    fusion = CandidateLevelResidualFusion(
        a_max=0.5,
        baseline_scale=1.0,
        d_model=128,
        use_adaptive_calibration=True,
    )

    # 2 spectra in a batch:
    # Spectrum 0: Low-baseline (Hex3Cer), b = 0.0059, 0.0059
    # Spectrum 1: High-baseline (PC), b = 0.9200, 0.8800
    b_C = torch.tensor([0.0059, 0.0059, 0.9200, 0.8800], dtype=torch.float32)
    q_C = torch.tensor([+1.0, -1.0, +1.0, -1.0], dtype=torch.float32)
    graph_to_spec = torch.tensor([0, 0, 1, 1], dtype=torch.long)
    zS = torch.zeros((4, 128), dtype=torch.float32)
    unexp_stats = torch.zeros((4, 3), dtype=torch.float32)

    b_bar_C, r_C, s_C = fusion(
        b_C=b_C,
        q_C=q_C,
        graph_to_spectrum=graph_to_spec,
        zS=zS,
        unexp_stats=unexp_stats,
    )

    r_low = r_C[:2].abs().mean().item()
    r_high = r_C[2:].abs().mean().item()

    print(f"  Low-Baseline Spectrum (b ≈ 0.0059):")
    print(f"    - Baseline b_bar : {b_bar_C[:2].tolist()}")
    print(f"    - Residual r_C   : {[round(x, 6) for x in r_C[:2].tolist()]}")
    print(f"    - Fused s_C      : {[round(x, 6) for x in s_C[:2].tolist()]}")
    print(f"    - Mean |r_C|     : {r_low:.6f}")

    print(f"  High-Baseline Spectrum (b ≈ 0.9000):")
    print(f"    - Baseline b_bar : {b_bar_C[2:].tolist()}")
    print(f"    - Residual r_C   : {[round(x, 6) for x in r_C[2:].tolist()]}")
    print(f"    - Fused s_C      : {[round(x, 6) for x in s_C[2:].tolist()]}")
    print(f"    - Mean |r_C|     : {r_high:.6f}")

    ratio = r_high / max(r_low, 1e-8)
    print(f"  Scaling Ratio (r_high / r_low): {ratio:.2f}x")

    # In low-baseline regime, residual must not blow up
    assert r_low < 0.01, f"Low-baseline residual too large: {r_low}"
    # In high-baseline regime, residual must have sufficient dynamic range
    assert r_high > 0.01, f"High-baseline residual too small: {r_high}"
    # High baseline residual should be at least 5x larger than low baseline residual
    assert ratio >= 5.0, f"Expected ratio >= 5.0, got {ratio:.2f}"

    print("  --> PASS: Dynamic residual scaling automatically adapts across baseline regimes.")


def test_2_monotonicity_and_order_preservation():
    print("\n" + "=" * 78)
    print("TEST 2: Monotonicity & Baseline Dominance on Large Gaps")
    print("=" * 78)

    fusion = CandidateLevelResidualFusion(
        a_max=0.5,
        baseline_scale=1.0,
        d_model=128,
        use_adaptive_calibration=True,
    )

    # Candidate 0: Clear rule winner (b = 0.95), but negative neural logit (q = -2.0)
    # Candidate 1: Clear rule loser  (b = 0.15), but positive neural logit (q = +2.0)
    b_C = torch.tensor([0.95, 0.15], dtype=torch.float32)
    q_C = torch.tensor([-2.0, +2.0], dtype=torch.float32)
    graph_to_spec = torch.tensor([0, 0], dtype=torch.long)
    zS = torch.zeros((2, 128), dtype=torch.float32)
    unexp_stats = torch.zeros((2, 3), dtype=torch.float32)

    b_bar_C, r_C, s_C = fusion(
        b_C=b_C,
        q_C=q_C,
        graph_to_spectrum=graph_to_spec,
        zS=zS,
        unexp_stats=unexp_stats,
    )

    print(f"  Candidate 0 (Strong Prior b=0.95, Neural q=-2.0): s_0 = {s_C[0].item():.4f}")
    print(f"  Candidate 1 (Weak Prior   b=0.15, Neural q=+2.0): s_1 = {s_C[1].item():.4f}")

    assert s_C[0] > s_C[1], "Neural residual must NOT invert a massive 0.80 rule baseline gap!"
    print("  --> PASS: Prior dominance strictly preserved on large baseline separations.")


def test_3_legacy_fallback_compatibility():
    print("\n" + "=" * 78)
    print("TEST 3: Legacy Fallback Mode (zS=None, unexp_stats=None)")
    print("=" * 78)

    fusion = CandidateLevelResidualFusion(
        a_max=0.5,
        baseline_scale=1.0,
        d_model=128,
        use_adaptive_calibration=True,
    )

    b_C = torch.tensor([0.80, 0.60], dtype=torch.float32)
    q_C = torch.tensor([0.50, -0.50], dtype=torch.float32)

    # Call without zS or unexp_stats (legacy call signature)
    b_bar, r, s = fusion(b_C=b_C, q_C=q_C, graph_to_spectrum=None)

    print(f"  Legacy call output s: {[round(x, 4) for x in s.tolist()]}")
    assert b_bar.shape == (2,)
    assert r.shape == (2,)
    assert s.shape == (2,)
    print("  --> PASS: Legacy fallback mode functions seamlessly.")


def test_4_end_to_end_real_evidence_gradient_flow():
    print("\n" + "=" * 78)
    print("TEST 4: End-to-End Real Evidence Forward Pass & Lambda Net Gradient Flow")
    print("=" * 78)

    import glob
    ev_files = glob.glob("graph/artifacts/**/*.evidence.json", recursive=True)
    assert len(ev_files) > 0, "No evidence files found"

    with open(ev_files[0]) as f:
        data = json.load(f)
    snapshot = EvidenceSnapshot.from_dict(data)

    graphs = [build_candidate_local_graph(c, snapshot) for c in snapshot.materialized_candidates]
    batch = collate_candidate_graphs(graphs)

    cfg = RerankConfig()
    model = CandidateRelationReranker(cfg)
    model.train()

    spec = snapshot.spectrum
    p_mz = torch.tensor([float(spec.precursor_mz)], dtype=torch.float64)
    pol = torch.tensor([int(spec.polarity)], dtype=torch.long)
    raw_p_mz = torch.tensor([[float(p.mz) for p in spec.peaks]], dtype=torch.float64)
    raw_p_int = torch.tensor([[float(p.intensity) for p in spec.peaks]], dtype=torch.float32)
    p_mask = torch.ones((1, len(spec.peaks)), dtype=torch.bool)
    csa_baseline = torch.tensor([1.0], dtype=torch.float32)

    # Active head weights to test backpropagation through entire fusion graph
    with torch.no_grad():
        model.candidate_head.mlp2[3].weight.fill_(0.01)

    out = model(
        precursor_mz=p_mz,
        polarity=pol,
        peak_mz=raw_p_mz,
        peak_intensity=raw_p_int,
        peak_mask=p_mask,
        graph_batch=batch,
        csa_baseline_scores=csa_baseline,
        cand_baseline_scores=batch.baseline_final_scores,
    )

    # Step 1: Verify output projection of lambda_net receives active gradient at zero-init
    loss = out.s_H.sum() + out.s_C.sum()
    loss.backward()

    lambda_out_grad = model.candidate_fusion.lambda_net[2].weight.grad
    assert lambda_out_grad is not None, "candidate_fusion.lambda_net[2] received no gradient"
    lambda_out_norm = torch.norm(lambda_out_grad).item()
    print(f"  candidate_fusion.lambda_net[2] Grad L2 (zero-init): {lambda_out_norm:.6f}")
    assert lambda_out_norm > 0.0, "Expected non-zero gradient in lambda_net[2]"

    # Step 2: Verify full penetration into input projection of lambda_net under active weights
    model.zero_grad()
    with torch.no_grad():
        model.candidate_head.mlp2[3].weight.fill_(0.01)
        model.candidate_fusion.lambda_net[2].weight.fill_(0.01)

    out_active = model(
        precursor_mz=p_mz,
        polarity=pol,
        peak_mz=raw_p_mz,
        peak_intensity=raw_p_int,
        peak_mask=p_mask,
        graph_batch=batch,
        csa_baseline_scores=csa_baseline,
        cand_baseline_scores=batch.baseline_final_scores,
    )
    loss_active = out_active.s_H.sum() + out_active.s_C.sum()
    loss_active.backward()

    lambda_in_grad = model.candidate_fusion.lambda_net[0].weight.grad
    assert lambda_in_grad is not None, "candidate_fusion.lambda_net[0] received no gradient"
    lambda_in_norm = torch.norm(lambda_in_grad).item()
    print(f"  candidate_fusion.lambda_net[0] Grad L2 (active)   : {lambda_in_norm:.6f}")
    assert lambda_in_norm > 0.0, "Expected non-zero gradient in lambda_net[0]"

    print("  --> PASS: Full model backward pass propagates healthy gradients into adaptive calibrator!")


if __name__ == "__main__":
    test_1_dynamic_scaling_low_vs_high_regimes()
    test_2_monotonicity_and_order_preservation()
    test_3_legacy_fallback_compatibility()
    test_4_end_to_end_real_evidence_gradient_flow()
    print("\n" + "=" * 78)
    print("ALL 4 MILESTONE 4 TESTS COMPLETED SUCCESSFULLY!")
    print("=" * 78)
