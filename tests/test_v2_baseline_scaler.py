import numpy as np
import pytest
import torch
from graph.rerank.baseline_scaler import BaselineScaler
from graph.rerank.evidence import CandidateSummary


def test_baseline_scaler_p99_computation():
    scores = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    p99 = BaselineScaler.compute_p99_scale(scores)
    assert 0.9 < p99 <= 1.0


def test_baseline_scaler_csa_max_aggregation():
    # Simulate a spectrum with 2 CSAs, each having multiple candidates
    # CSA 1: candidates with scores 0.2, 0.8 -> max 0.8
    # CSA 2: candidates with scores 0.1, 0.4, 0.5 -> max 0.5
    cand_inv = [
        CandidateSummary("c1", ("PC", "diacyl", "+H"), 0.2, 1),
        CandidateSummary("c2", ("PC", "diacyl", "+H"), 0.8, 2),
        CandidateSummary("c3", ("PE", "diacyl", "+H"), 0.1, 3),
        CandidateSummary("c4", ("PE", "diacyl", "+H"), 0.5, 4),
        CandidateSummary("c5", ("PE", "diacyl", "+H"), 0.4, 5),
    ]

    class MockSnapshot:
        def __init__(self, inv):
            self.candidate_inventory = inv

    snaps = [MockSnapshot(cand_inv)]
    scale = BaselineScaler.fit_csa_max_from_snapshots(snaps)
    # The CSA max scores are [0.8, 0.5]. P99 will be around 0.8
    assert np.isclose(scale, 0.8, atol=0.05)


def test_baseline_scaler_forward():
    scaler = BaselineScaler(initial_scale=2.0)
    raw = torch.tensor([1.0, 2.0, 4.0])
    scaled = scaler(raw)
    assert torch.allclose(scaled, torch.tensor([0.5, 1.0, 2.0]))

