#!/usr/bin/env python3
"""
Test Suite for Milestone 2: Chain Chemistry & Fragment Semantics (P1-1 & P1-2).

Verifies:
1. P1-1 Chain Node Chemistry & Tie Breaking:
   - Evaluates real tied candidates from inputsil__046_0010578:
     Hex3Cer(d24:2_10:1), Hex3Cer(d23:2_11:1), Hex3Cer(d22:2_12:1).
   - Old architecture: R-nodes are identical learnable tokens (L2 distance = 0),
     producing isomorphic graphs and tie lock-in.
   - Milestone 2: Distinct chemical embeddings break the tie mathematically (L2 distance > 0).
2. Permutation Consistency & Zero sn Leakage:
   - Verifies that R1/R2 variable names do not leak artificial positional priors.
3. P1-2 Fragment Semantic Differentiation:
   - Identical m/z and charge fragments with different roles (C0 Headgroup vs. C1 Chain vs. Neutral Loss)
     obtain distinct initial representations.
4. End-to-End Real Evidence Graph Batch & Backward Gradients:
   - Real evidence sample passes through CandidateLocalGraph -> CandidateGraphBatch -> CandidateRelationReranker.
   - Verifies full gradient flow into chain_encoder.chem_proj and frag_encoder.proj.
"""

import sys
import json
from pathlib import Path
import torch
import torch.nn as nn
import torch.nn.functional as F

repo_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(repo_root))

from graph.rerank.config import RerankConfig, GNNConfig
from graph.rerank.chain_chemistry import parse_chain_string, extract_chain_features, extract_candidate_chain_features
from graph.rerank.fragment_chemistry import extract_fragment_chemistry_vector, extract_candidate_fragment_features
from graph.rerank.node_encoders import ChainNodeEncoder, FragmentEncoder
from graph.rerank.evidence import EvidenceSnapshot, CandidateRecord
from graph.rerank.graph import build_candidate_local_graph, collate_candidate_graphs
from graph.rerank.model import CandidateRelationReranker


def test_1_chain_parsing_and_descriptors():
    print("\n" + "=" * 78)
    print("TEST 1: Chain String Parsing & 8D Chemical Descriptors")
    print("=" * 78)

    test_cases = [
        ("16:0", {"carbon": 16.0, "double_bonds": 0.0, "is_acyl": 1.0, "is_sphingoid": 0.0}),
        ("d18:1", {"carbon": 18.0, "double_bonds": 1.0, "is_acyl": 0.0, "is_sphingoid": 1.0}),
        ("t18:0", {"carbon": 18.0, "double_bonds": 0.0, "is_acyl": 0.0, "is_sphingoid": 1.0}),
        ("O-18:1", {"carbon": 18.0, "double_bonds": 1.0, "is_acyl": 0.0, "is_ether_alkyl": 1.0}),
        ("P-16:0", {"carbon": 16.0, "double_bonds": 0.0, "is_acyl": 0.0, "is_ether_alkenyl": 1.0}),
        ("9:0COOH", {"carbon": 9.0, "double_bonds": 0.0, "is_acyl": 0.0, "is_dicarboxyl": 1.0}),
        ("18:1CHO", {"carbon": 18.0, "double_bonds": 1.0, "is_acyl": 0.0, "is_aldehyde": 1.0}),
    ]

    for s, expected in test_cases:
        desc = parse_chain_string(s)
        feat = extract_chain_features(s)
        assert len(feat) == 10, f"Expected 10D feature, got {len(feat)}"
        for k, v in expected.items():
            assert desc[k] == v, f"Failed for {s}: expected {k}={v}, got {desc[k]}"
        print(f"  Chain '{s:10s}' -> C={desc['carbon']:.0f}, DB={desc['double_bonds']:.0f}, features={feat[:4]}...")

    print("  --> PASS: All lipid chain classes parsed with 100% precision.")


def test_2_tie_breaking_on_hex3cer_isomers():
    print("\n" + "=" * 78)
    print("TEST 2: Breaking Mathematical Isomorphism on Real Tied Hex3Cer Candidates")
    print("=" * 78)

    # Real candidates from inputsil__046_0010578
    # Hex3Cer(d24:2_10:1), Hex3Cer(d23:2_11:1), Hex3Cer(d22:2_12:1)
    d_model = 128
    torch.manual_seed(42)

    chain_enc = ChainNodeEncoder(node_dim=d_model, raw_dim=10)

    # Candidate A: d24:2 and 10:1
    feat_A = extract_candidate_chain_features({"R1": "d24:2", "R2": "10:1"}, ["R1", "R2"])
    emb_A = chain_enc(chain_features=feat_A)

    # Candidate B: d23:2 and 11:1
    feat_B = extract_candidate_chain_features({"R1": "d23:2", "R2": "11:1"}, ["R1", "R2"])
    emb_B = chain_enc(chain_features=feat_B)

    # Candidate C: d22:2 and 12:1
    feat_C = extract_candidate_chain_features({"R1": "d22:2", "R2": "12:1"}, ["R1", "R2"])
    emb_C = chain_enc(chain_features=feat_C)

    # Check distance
    dist_AB = torch.norm(emb_A - emb_B).item()
    dist_AC = torch.norm(emb_A - emb_C).item()
    dist_BC = torch.norm(emb_B - emb_C).item()

    print(f"  Cand A (d24:2_10:1) vs Cand B (d23:2_11:1) L2 Distance: {dist_AB:.4f}")
    print(f"  Cand A (d24:2_10:1) vs Cand C (d22:2_12:1) L2 Distance: {dist_AC:.4f}")
    print(f"  Cand B (d23:2_11:1) vs Cand C (d22:2_12:1) L2 Distance: {dist_BC:.4f}")

    assert dist_AB > 0.01, f"Expected non-zero distance, got {dist_AB}"
    assert dist_AC > 0.01, f"Expected non-zero distance, got {dist_AC}"
    assert dist_BC > 0.01, f"Expected non-zero distance, got {dist_BC}"

    print("  --> PASS: R-node embeddings are strictly distinct; graph isomorphism broken.")


def test_3_permutation_consistency():
    print("\n" + "=" * 78)
    print("TEST 3: Permutation Consistency & Zero sn Leakage")
    print("=" * 78)

    d_model = 128
    torch.manual_seed(42)
    chain_enc = ChainNodeEncoder(node_dim=d_model, raw_dim=10)

    # Candidate 1: R1=16:0, R2=18:1
    feat_1 = extract_candidate_chain_features({"R1": "16:0", "R2": "18:1"}, ["R1", "R2"])
    emb_1 = chain_enc(chain_features=feat_1)

    # Candidate 2: R1=18:1, R2=16:0 (permuted variables)
    feat_2 = extract_candidate_chain_features({"R1": "18:1", "R2": "16:0"}, ["R1", "R2"])
    emb_2 = chain_enc(chain_features=feat_2)

    # The set of chain embeddings should be identical up to permutation:
    # emb_1[0] (16:0) == emb_2[1] (16:0)
    # emb_1[1] (18:1) == emb_2[0] (18:1)
    diff_16 = torch.norm(emb_1[0] - emb_2[1]).item()
    diff_18 = torch.norm(emb_1[1] - emb_2[0]).item()

    print(f"  Difference for 16:0 across permuted positions: {diff_16:.8f}")
    print(f"  Difference for 18:1 across permuted positions: {diff_18:.8f}")

    assert diff_16 < 1e-6, f"Expected identical 16:0 embedding, got diff {diff_16}"
    assert diff_18 < 1e-6, f"Expected identical 18:1 embedding, got diff {diff_18}"

    print("  --> PASS: Permutation consistency verified; no artificial sn1/sn2 bias introduced.")


def test_4_fragment_semantic_differentiation():
    print("\n" + "=" * 78)
    print("TEST 4: Fragment Chemical Semantic Differentiation")
    print("=" * 78)

    # Two fragments with IDENTICAL m/z = 184.07, delta = -500.0, charge = 1:
    # Frag 1: Phosphocholine Headgroup diagnostic ion (C0, chain-independent, no parent)
    # Frag 2: Acyl-chain diagnostic fragment (C1, depends on R1, neutral loss from parent)
    d_model = 128
    torch.manual_seed(42)
    frag_enc = FragmentEncoder(node_dim=d_model, chem_dim=12)

    frag_hg = {
        "product_key_for_audit": "C5H14N1O1_lv3",
        "expression_for_audit": "C5H14NO",
        "direct_chain_refs": (),
        "inherited_chain_refs": (),
        "resolved_parent_fragment_uid": None,
        "parent_resolution_status": "none",
    }
    frag_chain = {
        "product_key_for_audit": "NL[R1,H2O]",
        "expression_for_audit": "R1 - H2O",
        "direct_chain_refs": ("R1",),
        "inherited_chain_refs": (),
        "resolved_parent_fragment_uid": "frag_parent",
        "parent_resolution_status": "resolved",
    }

    vec_hg = torch.tensor([extract_fragment_chemistry_vector(frag_hg, class_key="PC")], dtype=torch.float32)
    vec_chain = torch.tensor([extract_fragment_chemistry_vector(frag_chain, class_key="PC")], dtype=torch.float32)

    mz = torch.tensor([184.07], dtype=torch.float64)
    delta = torch.tensor([-500.0], dtype=torch.float64)
    charge = torch.tensor([1], dtype=torch.long)

    # Legacy encoder without semantics:
    emb_hg_legacy = frag_enc(fragment_mz=mz, fragment_delta=delta, fragment_charge=charge, fragment_chem_attr=None)
    emb_chain_legacy = frag_enc(fragment_mz=mz, fragment_delta=delta, fragment_charge=charge, fragment_chem_attr=None)
    legacy_diff = torch.norm(emb_hg_legacy - emb_chain_legacy).item()

    # Milestone 2 encoder with semantics:
    emb_hg = frag_enc(fragment_mz=mz, fragment_delta=delta, fragment_charge=charge, fragment_chem_attr=vec_hg)
    emb_chain = frag_enc(fragment_mz=mz, fragment_delta=delta, fragment_charge=charge, fragment_chem_attr=vec_chain)
    semantic_diff = torch.norm(emb_hg - emb_chain).item()

    print(f"  Legacy (only m/z, delta, charge) L2 Difference: {legacy_diff:.8f} (Identical!)")
    print(f"  Milestone 2 (with Chemical Semantics) L2 Diff   : {semantic_diff:.4f} (Differentiated!)")

    assert legacy_diff == 0.0, "Legacy should be identical"
    assert semantic_diff > 0.05, f"Expected semantic separation > 0.05, got {semantic_diff}"

    print("  --> PASS: Chemical semantics successfully injected into fragment embeddings.")


def test_5_end_to_end_real_evidence_gradient_flow():
    print("\n" + "=" * 78)
    print("TEST 5: End-to-End Real Evidence Graph Batch & Backward Gradient Flow")
    print("=" * 78)

    import glob
    ev_files = glob.glob("graph/artifacts/**/*.evidence.json", recursive=True)
    assert len(ev_files) > 0, "No evidence files found"

    ev_path = ev_files[0]
    with open(ev_path) as f:
        data = json.load(f)

    snapshot = EvidenceSnapshot.from_dict(data)
    print(f"  Loaded evidence for spectrum: {snapshot.spectrum.spectrum_uid[:16]}...")
    print(f"  Number of candidates: {len(snapshot.materialized_candidates)}")

    # Build local graphs
    graphs = [build_candidate_local_graph(c, snapshot) for c in snapshot.materialized_candidates]
    for g in graphs:
        assert hasattr(g, "fragment_chem_attr"), "Missing fragment_chem_attr"
        assert hasattr(g, "chain_chem_attr"), "Missing chain_chem_attr"
        assert g.fragment_chem_attr.shape == (g.num_fragments, 12)
        assert g.chain_chem_attr.shape == (g.num_chains, 10)

    print(f"  Built {len(graphs)} CandidateLocalGraphs with valid chem_attrs.")

    # Collate batch
    batch = collate_candidate_graphs(graphs)
    assert batch.frag_chem_attr.shape[1] == 12
    assert batch.chain_chem_attr.shape[1] == 10
    print(f"  Collated batch: {batch.num_graphs} graphs, {batch.num_nodes} nodes.")
    print(f"  batch.frag_chem_attr shape: {batch.frag_chem_attr.shape}")
    print(f"  batch.chain_chem_attr shape: {batch.chain_chem_attr.shape}")

    # Full Model Forward & Backward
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

    # Compute a dummy loss and backpropagate
    loss = out.s_H.sum() + out.s_C.sum()
    loss.backward()

    # Step 1: Verify CandidateHead output layer receives non-zero gradient even at zero-init
    head_grad = model.candidate_head.mlp2[3].weight.grad
    assert head_grad is not None, "CandidateHead received no gradient"
    head_grad_norm = torch.norm(head_grad).item()
    print(f"  candidate_head.mlp2[3] Grad L2 Norm (zero-init): {head_grad_norm:.6f}")
    assert head_grad_norm > 0.0, "Expected non-zero gradient at head layer"

    # Step 2: Now test gradient penetration all the way to bottom encoders with active head
    model.zero_grad()
    with torch.no_grad():
        model.candidate_head.mlp2[3].weight.fill_(0.01)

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

    chain_proj_grad = model.chain_encoder.chem_proj[0].weight.grad
    frag_proj_grad = model.frag_encoder.proj[0].weight.grad

    assert chain_proj_grad is not None, "chain_encoder chem_proj received no gradient"
    assert frag_proj_grad is not None, "frag_encoder proj received no gradient"

    chain_grad_norm = torch.norm(chain_proj_grad).item()
    frag_grad_norm = torch.norm(frag_proj_grad).item()

    print(f"  chain_encoder.chem_proj Grad L2 Norm (active)   : {chain_grad_norm:.6f}")
    print(f"  frag_encoder.proj Grad L2 Norm (active)         : {frag_grad_norm:.6f}")

    assert chain_grad_norm > 0.0, "Expected non-zero gradient in chain_encoder"
    assert frag_grad_norm > 0.0, "Expected non-zero gradient in frag_encoder"

    print("  --> PASS: Full model backward pass successfully propagates gradients through chemical encoders!")


if __name__ == "__main__":
    test_1_chain_parsing_and_descriptors()
    test_2_tie_breaking_on_hex3cer_isomers()
    test_3_permutation_consistency()
    test_4_fragment_semantic_differentiation()
    test_5_end_to_end_real_evidence_gradient_flow()
    print("\n" + "=" * 78)
    print("ALL 5 MILESTONE 2 TESTS COMPLETED SUCCESSFULLY!")
    print("=" * 78)
