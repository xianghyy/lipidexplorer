"""Unit tests for EvidenceSnapshot LMDB caching and multi-worker DataLoader."""
import shutil
import tempfile
from pathlib import Path

import lmdb
import pickle
import pytest
import torch
from torch.utils.data import DataLoader

from graph.rerank.config import BudgetConfig
from graph.rerank.dataset import EvidenceDataset, collate_evidence_batch
from graph.rerank.evidence import CandidateRecord, EvidenceSnapshot, PeakRecord, SpectrumRecord


@pytest.fixture
def sample_snapshot() -> EvidenceSnapshot:
    spec = SpectrumRecord(
        spectrum_uid="spec_001",
        source_file_uid="src_001",
        record_index=0,
        precursor_mz=818.594,
        polarity=-1,
        product_tol_ppm=8.0,
        peaks=[PeakRecord(peak_uid="p1", mz=281.249, intensity=1000.0, raw_index=0)],
        metadata={"record_uid": "rec_001"},
    )
    return EvidenceSnapshot(
        schema_version="2.0",
        library_sha256="test_sha",
        engine_version="1.0",
        effective_parameters={},
        spectrum=spec,
        candidate_inventory=[],
        materialized_candidates=[],
        audit={},
    )


def test_lmdb_roundtrip_and_autodetect(sample_snapshot, tmp_path):
    lmdb_dir = tmp_path / "evidence.lmdb"
    env = lmdb.open(str(lmdb_dir), map_size=10 * 1024 * 1024)
    with env.begin(write=True) as txn:
        payload = pickle.dumps((sample_snapshot, "test_hash"), protocol=pickle.HIGHEST_PROTOCOL)
        txn.put(b"rec_001", payload)
    env.close()

    # Pass virtual paths that do not exist on disk, verifying dataset loads purely from LMDB
    virtual_paths = [tmp_path / "evidence" / "rec_001.evidence.json"]
    (tmp_path / "evidence").mkdir(parents=True, exist_ok=True)

    # 1. Test explicit lmdb_path
    ds = EvidenceDataset(virtual_paths, lmdb_path=lmdb_dir)
    snap = ds._get_snapshot(0)
    assert snap.spectrum.spectrum_uid == "spec_001"
    assert snap.library_sha256 == "test_sha"
    ds.close()

    # 2. Test auto-detection alongside directory (tmp_path / "evidence.lmdb")
    ds_auto = EvidenceDataset(virtual_paths)
    assert ds_auto.lmdb_path == lmdb_dir
    snap_auto = ds_auto._get_snapshot(0)
    assert snap_auto.spectrum.spectrum_uid == "spec_001"
    ds_auto.close()


def test_lmdb_dataloader_multiworker(sample_snapshot, tmp_path):
    lmdb_dir = tmp_path / "evidence.lmdb"
    env = lmdb.open(str(lmdb_dir), map_size=10 * 1024 * 1024)
    with env.begin(write=True) as txn:
        for i in range(10):
            uid = f"rec_{i:03d}"
            spec = SpectrumRecord(
                spectrum_uid=f"spec_{i:03d}",
                source_file_uid="src_001",
                record_index=i,
                precursor_mz=800.0 + i,
                polarity=-1,
                product_tol_ppm=8.0,
                peaks=[PeakRecord(peak_uid=f"p_{i}", mz=200.0 + i, intensity=100.0, raw_index=0)],
                metadata={"record_uid": uid},
            )
            snap = EvidenceSnapshot(
                schema_version="2.0",
                library_sha256="test_sha",
                engine_version="1.0",
                effective_parameters={},
                spectrum=spec,
                candidate_inventory=[],
                materialized_candidates=[],
                audit={},
            )
            payload = pickle.dumps((snap, "dummy_hash"), protocol=pickle.HIGHEST_PROTOCOL)
            txn.put(uid.encode("utf-8"), payload)
    env.close()

    items = [tmp_path / "evidence" / f"rec_{i:03d}.evidence.json" for i in range(10)]
    dataset = EvidenceDataset(items, lmdb_path=lmdb_dir)

    loader = DataLoader(
        dataset,
        batch_size=2,
        shuffle=False,
        num_workers=2,
        persistent_workers=True,
        collate_fn=lambda x: x,
    )

    batches = []
    for batch in loader:
        batches.append(batch)

    assert len(batches) == 5
    dataset.close()
