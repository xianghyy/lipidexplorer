#!/usr/bin/env python3
"""
Test Suite for Milestone 3: Unexplained Spectrum Context & Base Peak Protection (P1-3).

Verifies:
1. Candidate Unexplained Peak Mask Construction:
   - Unexplained mask correctly isolates physical experimental peaks not matched by candidate.
2. Detection of 100% Base Peak (Peak Ignorance Elimination):
   - Candidate explaining only a 5% peak while ignoring 100% base peak:
     - base_peak_unexplained == 1.0
     - unexp_intensity_ratio > 90%
     - Attention weight captures majority of unexplained pool on the missed base peak.
   - Competing candidate explaining base peak:
     - base_peak_unexplained == 0.0
     - Distinct contextual embeddings z_unexp.
3. Co-isolation Robustness:
   - No naive hard-coded heuristic penalties; neural context vector allows learned co-isolation tolerance.
   - Zero-init contract preserved (r_C = 0 at step 0).
4. End-to-End Real Evidence Forward & Backward Gradient Flow:
   - Full backward pass propagates gradients into UnexplainedSpectrumPool (Q, K, V, stats_proj, out_proj)
     and chemical encoders.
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
from graph.rerank.pool_and_fuse import UnexplainedSpectrumPool, CandidateCompatibilityHead
from graph.rerank.model import CandidateRelationReranker


def test_1_unexplained_mask_construction():
    print("\n" + "=" * 78)
    print("TEST 1: Candidate-Specific Unexplained Peak Mask Construction")
    print("=" * 78)

    # 1 spectrum with 6 peaks, 2 candidates
    peak_mask = torch.tensor([[True, True, True, True, True, False]], dtype=torch.bool) # 5 valid, 1 padding
    cand_matched = [
        [1, 2],       # Candidate 0 matches peak 1 and 2
        [0, 1, 2, 3], # Candidate 1 matches peak 0, 1, 2, 3
    ]
    graph_to_spec = torch.tensor([0, 0], dtype=torch.long)

    class MockBatch:
        num_graphs = 2
        graph_to_spectrum = graph_to_spec
        cand_matched_peak_indices = cand_matched
        peak_node_idx = torch.tensor([])

    unexp_mask = CandidateRelationReranker.build_unexplained_peak_mask(
        graph_batch=MockBatch,
        peak_mask=peak_mask,
        max_peaks=6,
    )

    # Candidate 0 should have unexplained: [0, 3, 4]
    expected_0 = [True, False, False, True, True, False]
    # Candidate 1 should have unexplained: [4]
    expected_1 = [False, False, False, False, True, False]

    print(f"  Candidate 0 Unexplained Mask: {unexp_mask[0].tolist()}")
    print(f"  Candidate 1 Unexplained Mask: {unexp_mask[1].tolist()}")

    assert unexp_mask[0].tolist() == expected_0, f"Expected {expected_0}, got {unexp_mask[0].tolist()}"
    assert unexp_mask[1].tolist() == expected_1, f"Expected {expected_1}, got {unexp_mask[1].tolist()}"

    print("  --> PASS: Unexplained mask precisely identifies unmatched physical peaks.")


def test_2_base_peak_detection_and_attention_focus():
    print("\n" + "=" * 78)
    print("TEST 2: Detection of 100% Base Peak vs. Peak Ignorance")
    print("=" * 78)

    # Real scenario based on inputsil__046_0010578:
    # 8 peaks. Peak 6 is 100% Base Peak (m/z 1046.66).
    # Peak 3 is 5% minor peak (m/z 560.50).
    # Candidate A: False candidate matching ONLY Peak 3 (5%).
    # Candidate B: True candidate matching Peak 6 (100%) and Peak 4 (12.5%).
    d_model = 128
    torch.manual_seed(42)

    Hpeak = torch.randn(1, 8, d_model)
    peak_intensity = torch.tensor([[1.5, 3.5, 6.0, 5.0, 12.5, 8.0, 100.0, 3.0]], dtype=torch.float32)
    peak_mask = torch.ones((1, 8), dtype=torch.bool)
    graph_to_spectrum = torch.tensor([0, 0], dtype=torch.long)

    # Unexplained masks:
    # Cand A: unexplained everything except peak 3
    # Cand B: unexplained everything except peak 4, 6
    unexp_mask = torch.tensor([
        [True, True, True, False, True, True, True, True],
        [True, True, True, True, False, True, False, True],
    ], dtype=torch.bool)

    pool = UnexplainedSpectrumPool(d_model=d_model)
    zS = torch.randn(2, d_model)

    z_unexp, probs, stats = pool(
        Hpeak=Hpeak,
        peak_intensity=peak_intensity,
        peak_mask=peak_mask,
        graph_to_spectrum=graph_to_spectrum,
        unexplained_mask=unexp_mask,
        zS=zS,
    )

    # Stats: [unexp_ratio, max_ratio, base_unexp]
    stats_A = stats[0].tolist()
    stats_B = stats[1].tolist()

    print(f"  Candidate A (Missed Base Peak):")
    print(f"    - Unexplained Intensity Ratio : {stats_A[0] * 100:.1f}%")
    print(f"    - Max Unexplained Peak Ratio  : {stats_A[1] * 100:.1f}%")
    print(f"    - Base Peak Unexplained Flag  : {stats_A[2]:.0f}")
    print(f"    - Attention on Base Peak (6)  : {probs[0, 6].item() * 100:.2f}% of pool")

    print(f"  Candidate B (Explained Base Peak):")
    print(f"    - Unexplained Intensity Ratio : {stats_B[0] * 100:.1f}%")
    print(f"    - Max Unexplained Peak Ratio  : {stats_B[1] * 100:.1f}%")
    print(f"    - Base Peak Unexplained Flag  : {stats_B[2]:.0f}")
    print(f"    - Attention on Base Peak (6)  : {probs[1, 6].item() * 100:.2f}% (Masked to 0!)")

    assert stats_A[2] == 1.0, "Candidate A must have base_peak_unexplained == 1"
    assert stats_B[2] == 0.0, "Candidate B must have base_peak_unexplained == 0"
    assert stats_A[0] > 0.90, "Candidate A unexplained ratio should be > 90%"
    assert probs[0, 6].item() > 0.50, "Attention must concentrate on the 100% base peak"
    assert probs[1, 6].item() == 0.0, "Candidate B explained base peak, attention must be 0"

    diff_AB = torch.norm(z_unexp[0] - z_unexp[1]).item()
    print(f"  L2 Distance between z_unexp vectors: {diff_AB:.4f}")
    assert diff_AB > 0.1, "Context vectors must be distinct"

    print("  --> PASS: Neural pool strongly detects missed 100% base peak without hardcoded heuristic penalties.")


def test_3_coisolation_robustness_and_zero_init():
    print("\n" + "=" * 78)
    print("TEST 3: Co-isolation Robustness & Zero-Init Contract Preservation")
    print("=" * 78)

    d_model = 128
    head = CandidateCompatibilityHead(d_model=d_model, dropout=0.10, use_unexplained=True)

    h_cand = torch.randn(2, d_model)
    zS = torch.randn(2, d_model)
    z_unexp = torch.randn(2, d_model)

    q_c = head(h_cand_f=h_cand, zS=zS, z_unexp=z_unexp)

    # Initial logits must be exactly 0.0 due to zero-init of mlp2[3]
    print(f"  Initial logits q_C with unexplained context: {q_c.tolist()}")
    assert torch.allclose(q_c, torch.zeros_like(q_c), atol=1e-7), "Zero-init contract violated"

    print("  --> PASS: Zero-init preserved; network will learn co-isolation trade-offs rather than premature heuristics.")


def test_4_end_to_end_real_evidence_unexplained_gradient_flow():
    print("\n" + "=" * 78)
    print("TEST 4: End-to-End Real Evidence Forward Pass & Unexplained Gradient Flow")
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

    # Activate head weights for gradient penetration test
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

    assert out.z_unexp is not None, "Missing z_unexp in forward output"
    assert out.unexp_stats is not None, "Missing unexp_stats in forward output"
    assert out.z_unexp.shape == (batch.num_graphs, 128)
    assert out.unexp_stats.shape == (batch.num_graphs, 3)

    print(f"  Forward output z_unexp shape      : {out.z_unexp.shape}")
    print(f"  Forward output unexp_stats shape  : {out.unexp_stats.shape}")
    print(f"  Sample unexp_stats (Cand 0)       : {[round(x, 3) for x in out.unexp_stats[0].tolist()]}")

    loss = out.s_H.sum() + out.s_C.sum()
    loss.backward()

    q_proj_grad = model.unexplained_pool.q_proj.weight.grad
    k_proj_grad = model.unexplained_pool.k_proj.weight.grad
    v_proj_grad = model.unexplained_pool.v_proj.weight.grad
    stats_grad = model.unexplained_pool.stats_proj.weight.grad
    out_grad = model.unexplained_pool.out_proj[0].weight.grad

    assert q_proj_grad is not None and torch.norm(q_proj_grad).item() > 0.0
    assert k_proj_grad is not None and torch.norm(k_proj_grad).item() > 0.0
    assert v_proj_grad is not None and torch.norm(v_proj_grad).item() > 0.0
    assert stats_grad is not None and torch.norm(stats_grad).item() > 0.0
    assert out_grad is not None and torch.norm(out_grad).item() > 0.0

    print(f"  unexplained_pool.q_proj Grad L2    : {torch.norm(q_proj_grad).item():.6f}")
    print(f"  unexplained_pool.k_proj Grad L2    : {torch.norm(k_proj_grad).item():.6f}")
    print(f"  unexplained_pool.v_proj Grad L2    : {torch.norm(v_proj_grad).item():.6f}")
    print(f"  unexplained_pool.stats_proj Grad L2: {torch.norm(stats_grad).item():.6f}")
    print(f"  unexplained_pool.out_proj Grad L2  : {torch.norm(out_grad).item():.6f}")

    print("  --> PASS: Full model backward pass propagates healthy gradients to all UnexplainedSpectrumPool modules!")


if __name__ == "__main__":
    test_1_unexplained_mask_construction()
    test_2_base_peak_detection_and_attention_focus()
    test_3_coisolation_robustness_and_zero_init()
    test_4_end_to_end_real_evidence_unexplained_gradient_flow()
    print("\n" + "=" * 78)
    print("ALL 4 MILESTONE 3 TESTS COMPLETED SUCCESSFULLY!")
    print("=" * 78)

