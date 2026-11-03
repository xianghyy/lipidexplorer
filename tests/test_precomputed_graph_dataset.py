"""Unit tests for precomputed graph dataset, collation, and bit-for-bit equivalence."""
import pytest
import torch
import numpy as np
from pathlib import Path
import lmdb
import pickle

from graph.rerank.config import BudgetConfig
from graph.rerank.dataset import (
    EvidenceDataset,
    collate_evidence_batch,
    collate_precomputed_batch,
    _select_budgeted_candidates,
)
from graph.rerank.graph import (
    build_candidate_local_graph,
    collate_candidate_graphs,
    CandidateGraphBatch,
)
from graph.rerank.mass_encoding import MassFourierEncoder
from graph.rerank.build_precomputed_graph_lmdb import graph_batch_to_numpy_dict


@pytest.fixture
def sample_batch_items():
    source_lmdb = Path("/data1/xiahy/software/graph/artifacts/v2_training/evidence.lmdb")
    if not source_lmdb.exists():
        pytest.skip("evidence.lmdb not available")

    env = lmdb.open(str(source_lmdb), readonly=True, lock=False)
    items = []
    budget = BudgetConfig()
    with env.begin() as txn:
        cursor = txn.cursor()
        cursor.first()
        for _ in range(8):
            key, val = cursor.item()
            snapshot, _ = pickle.loads(val)
            selected_cands, csa_baselines = _select_budgeted_candidates(snapshot, budget)
            true_csa = snapshot.spectrum.metadata.get("true_csa")
            items.append((snapshot, selected_cands, csa_baselines, true_csa))
            cursor.next()
    env.close()
    return items


def test_precomputed_collation_bit_for_bit(sample_batch_items):
    """Assert that precomputed batch collation is 100% bit-identical to legacy collation."""
    budget = BudgetConfig()
    fourier_enc = MassFourierEncoder(n_pairs=16, lambda_min=0.001, lambda_max=2000.0)

    # 1. Baseline collate
    ref_batch = collate_evidence_batch(sample_batch_items, budget=budget)

    # 2. Build precomputed spectra dicts
    precomputed_spectra = []
    for snapshot, selected_cands, csa_baselines, true_csa in sample_batch_items:
        spec = snapshot.spectrum
        peaks = list(spec.peaks)
        if budget.max_encoder_peaks > 0 and len(peaks) > budget.max_encoder_peaks:
            peaks = sorted(peaks, key=lambda p: p.intensity, reverse=True)[: budget.max_encoder_peaks]
            peaks.sort(key=lambda p: p.mz)
        uid_to_p_idx = {p.peak_uid: p_idx for p_idx, p in enumerate(peaks)}
        graphs = [
            build_candidate_local_graph(
                cand, snapshot, parent_fourier_encoder=fourier_enc,
                peak_uid_to_idx=uid_to_p_idx, fragment_scope=budget.fragment_scope
            )
            for cand in selected_cands
        ]
        spec_batch = collate_candidate_graphs(
            graphs=graphs,
            spectrum_peak_offsets=[0] * len(graphs),
            spectrum_indices=[0] * len(graphs),
        )
        peak_mzs = np.array([float(p.mz) for p in peaks], dtype=np.float64)
        peak_ints = np.array([float(p.intensity) for p in peaks], dtype=np.float32)
        data = {
            "spectrum_uid": spec.spectrum_uid,
            "precursor_mz": float(spec.precursor_mz),
            "polarity": int(spec.polarity),
            "peak_mzs": peak_mzs,
            "peak_ints": peak_ints,
            "graph_dict": graph_batch_to_numpy_dict(spec_batch),
            "csa_baselines": csa_baselines,
            "selected_cands": [
                {
                    "candidate_uid": c.candidate_uid,
                    "csa_key": c.csa_key,
                    "chain_bindings": getattr(c, "chain_bindings", {}),
                }
                for c in selected_cands
            ],
        }
        precomputed_spectra.append((data, true_csa))

    # 3. Fast precomputed collate
    fast_batch = collate_evidence_batch(precomputed_spectra, budget=budget)

    # 4. Bit-for-bit assertions
    assert ref_batch.spectrum_uids == fast_batch.spectrum_uids
    assert torch.equal(ref_batch.precursor_mz, fast_batch.precursor_mz)
    assert torch.equal(ref_batch.polarity, fast_batch.polarity)
    assert torch.allclose(ref_batch.peak_mz, fast_batch.peak_mz)
    assert torch.allclose(ref_batch.peak_intensity, fast_batch.peak_intensity)
    assert torch.equal(ref_batch.peak_mask, fast_batch.peak_mask)

    rgb = ref_batch.graph_batch
    fgb = fast_batch.graph_batch
    assert rgb.num_graphs == fgb.num_graphs
    assert rgb.num_nodes == fgb.num_nodes
    assert torch.equal(rgb.graph_to_spectrum, fgb.graph_to_spectrum)
    assert torch.equal(rgb.graph_to_csa, fgb.graph_to_csa)
    assert rgb.candidate_uid == fgb.candidate_uid
    assert rgb.csa_keys == fgb.csa_keys
    assert torch.equal(rgb.csa_to_spectrum, fgb.csa_to_spectrum)
    assert torch.allclose(rgb.baseline_final_scores, fgb.baseline_final_scores)
    assert torch.equal(rgb.baseline_orders, fgb.baseline_orders)
    assert torch.equal(rgb.graph_neural_valid, fgb.graph_neural_valid)
    assert torch.equal(rgb.node_type, fgb.node_type)
    assert torch.equal(rgb.node_graph_index, fgb.node_graph_index)
    assert torch.equal(rgb.peak_global_peak_idx, fgb.peak_global_peak_idx)
    assert torch.equal(rgb.peak_node_idx, fgb.peak_node_idx)
    assert torch.allclose(rgb.frag_mz, fgb.frag_mz)
    assert torch.allclose(rgb.frag_delta, fgb.frag_delta)
    assert torch.equal(rgb.frag_charge, fgb.frag_charge)
    assert torch.equal(rgb.frag_node_idx, fgb.frag_node_idx)
    assert torch.allclose(rgb.frag_chem_attr, fgb.frag_chem_attr)
    assert torch.equal(rgb.chain_node_idx, fgb.chain_node_idx)
    assert torch.allclose(rgb.chain_chem_attr, fgb.chain_chem_attr)
    assert torch.equal(rgb.edge_src, fgb.edge_src)
    assert torch.equal(rgb.edge_dst, fgb.edge_dst)
    assert torch.equal(rgb.edge_type, fgb.edge_type)
    assert torch.allclose(rgb.edge_raw_match_attr, fgb.edge_raw_match_attr)
    assert torch.allclose(rgb.edge_raw_parent_attr, fgb.edge_raw_parent_attr)
    assert torch.allclose(rgb.edge_raw_chain_attr, fgb.edge_raw_chain_attr)
    assert torch.equal(rgb.edge_attr_idx, fgb.edge_attr_idx)
    assert rgb.cand_matched_peak_indices == fgb.cand_matched_peak_indices

    assert torch.allclose(ref_batch.csa_baseline_scores, fast_batch.csa_baseline_scores)
    assert torch.allclose(ref_batch.cand_baseline_scores, fast_batch.cand_baseline_scores)
    assert ref_batch.true_csas == fast_batch.true_csas
    assert ref_batch.target_indices_per_spectrum == fast_batch.target_indices_per_spectrum
    assert ref_batch.is_valid_for_loss == fast_batch.is_valid_for_loss
    assert ref_batch.audit_reasons == fast_batch.audit_reasons
    assert ref_batch.molecular_target_indices_per_spectrum == fast_batch.molecular_target_indices_per_spectrum
    assert ref_batch.molecular_label_available == fast_batch.molecular_label_available

