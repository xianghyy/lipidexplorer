"""Unit tests for Phase 3 Evidence Pilot and Contract Verification."""
from pathlib import Path
import pytest

from graph.training.evidence_pilot import (
    compute_evidence_cache_key,
    sample_pilot_cohort,
    process_single_pilot_sample,
    init_pilot_worker,
)


def test_evidence_cache_key_contract():
    peaks = [(281.249, 1000.0), (758.572, 500.0)]
    k1 = compute_evidence_cache_key(
        precursor_mz=818.594,
        polarity=-1,
        peaks=peaks,
        product_tol_ppm=8.0,
        product_threshold=0.0,
        library_sha256="d65e16f420b1baf3f495dbfbee638b8519990b84f20792879c423ec121d7fda1",
    )
    # Identical input should produce identical key
    k2 = compute_evidence_cache_key(
        precursor_mz=818.594,
        polarity=-1,
        peaks=peaks,
        product_tol_ppm=8.0,
        product_threshold=0.0,
        library_sha256="d65e16f420b1baf3f495dbfbee638b8519990b84f20792879c423ec121d7fda1",
    )
    assert k1 == k2

    # Modified peak intensity or mz should change key
    k3 = compute_evidence_cache_key(
        precursor_mz=818.594,
        polarity=-1,
        peaks=[(281.250, 1000.0), (758.572, 500.0)],
        product_tol_ppm=8.0,
        product_threshold=0.0,
        library_sha256="d65e16f420b1baf3f495dbfbee638b8519990b84f20792879c423ec121d7fda1",
    )
    assert k1 != k3


def test_pilot_cohort_sampling_contract():
    data_cleaned_dir = "/data1/xiahy/software/graph/data_cleaned_v2"
    cohort = sample_pilot_cohort(data_cleaned_dir, n_samples=100, seed=42)

    assert len(cohort) == 100
    datasets = {s["source_dataset"] for s in cohort}
    assert len(datasets) >= 3, f"Expected coverage across multiple datasets, got {datasets}"

    polarities = {s["polarity"] for s in cohort}
    assert 1 in polarities and -1 in polarities, "Expected both positive and negative polarities"

    splits = {s["split"] for s in cohort}
    assert "test" not in splits, "TEST CONTAMINATION: test split sampled in pilot!"
    assert "train" in splits

    misses = [s for s in cohort if s["is_candidate_miss"]]
    assert len(misses) > 0, "Expected candidate misses included in pilot"


def test_pilot_sample_process_and_isolation(tmp_path):
    data_cleaned_dir = "/data1/xiahy/software/graph/data_cleaned_v2"
    lib_path = "/data1/xiahy/software/libraryadd.xml"

    # Pre-initialize worker
    init_pilot_worker(lib_path)

    # Sample 2 items (1 general, 1 candidate miss)
    cohort = sample_pilot_cohort(data_cleaned_dir, n_samples=20, seed=42)
    sample_gen = [s for s in cohort if not s["is_candidate_miss"]][0]
    sample_miss = [s for s in cohort if s["is_candidate_miss"]][0]

    for sample in [sample_gen, sample_miss]:
        res = process_single_pilot_sample(sample, lib_path, tmp_path)
        assert res["status"] == "PASS", f"Sample {sample['record_uid']} failed: {res.get('error')}"
        assert res["cross_candidate_edges"] == 0, "Non-zero cross-candidate edges detected!"
        assert res["raw_indices_valid"] is True, "Peak raw indices invalid!"
        assert res["gt_leakage"] is False, "Ground truth leakage detected!"
        assert res["candidate_inventory_count"] > 0, "Empty candidate inventory!"

