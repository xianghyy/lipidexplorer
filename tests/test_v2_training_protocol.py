"""Tests for V2 Training Protocol, Asset Verification, and Split Isolation."""
from pathlib import Path
import pytest
from graph.training.protocol import (
    ProtocolManager,
    deterministic_group_split,
    EXPECTED_THEORETICAL_TRAIN_COUNT,
    EXPECTED_EXPERIMENTAL_BROAD_TRAIN_COUNT,
    EXPECTED_EXPERIMENTAL_RERANK_TRAIN_SPECTRA,
    EXPECTED_EXPERIMENTAL_RERANK_TRAIN_MEMBERS,
    EXPECTED_CANDIDATE_MISSES_COUNT,
)


def test_asset_verification_rejects_current_library_drift():
    pm = ProtocolManager()
    # V2 archived assets were frozen with d65e16...; the current library is a
    # different scientific input and must never be accepted as that archive.
    with pytest.raises(ValueError,match='SHA256 mismatch'):
        pm.verify_frozen_assets()


def test_asset_verification_with_consistent_frozen_fixture(tmp_path,monkeypatch):
    import json
    import graph.training.protocol as protocol
    (tmp_path/'libraryadd.xml').write_text('<library/>')
    config=tmp_path/'graph/data_cleaned_v2/config';config.mkdir(parents=True)
    (config/'frozen_config.json').write_text(json.dumps({'version':protocol.FROZEN_V2_VERSION}))
    monkeypatch.setattr(protocol,'FROZEN_LIBRARYADD_SHA256',protocol.sha256_file(tmp_path/'libraryadd.xml'))
    assets=ProtocolManager(project_root=tmp_path).verify_frozen_assets()
    assert assets["status"] == "PASS"


def test_recalculate_counts():
    pm = ProtocolManager()
    counts = pm.recalculate_counts()
    assert counts["theoretical_train_spectra"] == EXPECTED_THEORETICAL_TRAIN_COUNT
    assert counts["experimental_broad_train_spectra"] == EXPECTED_EXPERIMENTAL_BROAD_TRAIN_COUNT
    assert counts["experimental_rerank_train_spectra"] == EXPECTED_EXPERIMENTAL_RERANK_TRAIN_SPECTRA
    assert counts["experimental_rerank_train_members"] == EXPECTED_EXPERIMENTAL_RERANK_TRAIN_MEMBERS
    assert counts["candidate_misses_count"] == EXPECTED_CANDIDATE_MISSES_COUNT


def test_deterministic_val_subsplit():
    # Verify deterministic mapping stability
    mapping1 = deterministic_group_split("group_12345", seed=42)
    mapping2 = deterministic_group_split("group_12345", seed=42)
    assert mapping1 == mapping2
    assert mapping1 in ("val_model_selection", "val_calibration")

    # Verify global subsplit distribution is close to 80/20
    pm = ProtocolManager()
    val_map = pm.get_val_subsplit_mapping(seed=42)
    assert len(val_map) == 1268
    n_sel = sum(1 for v in val_map.values() if v == "val_model_selection")
    n_cal = sum(1 for v in val_map.values() if v == "val_calibration")
    ratio = n_sel / len(val_map)
    # 80% with slight sampling tolerance
    assert 0.75 <= ratio <= 0.85
    assert n_sel + n_cal == 1268


def test_generate_run_manifest_rejects_mixed_versions(tmp_path):
    pm = ProtocolManager()
    with pytest.raises(ValueError,match='SHA256 mismatch'):
        pm.generate_run_manifest(run_id='mixed_versions',output_dir=tmp_path,custom_metadata={'test':True})
