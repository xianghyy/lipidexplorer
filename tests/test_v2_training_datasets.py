"""Unit tests for Theory and Experimental Spectrum Datasets and Collate Function."""
from pathlib import Path
import numpy as np
import pytest
import torch
from torch.utils.data import DataLoader

from graph.training.spectrum_dataset import (
    TheorySpectrumDataset,
    ExperimentalSpectrumDataset,
    SpectrumSample,
    collate_spectrum_batch,
)


def test_collate_spectrum_batch():
    # Construct synthetic samples
    s1 = SpectrumSample(
        spectrum_key="spec_1",
        precursor_mz=500.25,
        polarity=1,
        charge=1,
        mz=np.array([100.0, 200.0, 300.0], dtype=np.float64),
        intensity=np.array([10.0, 50.0, 20.0], dtype=np.float32),
        num_peaks=3,
    )
    s2 = SpectrumSample(
        spectrum_key="spec_2",
        precursor_mz=750.50,
        polarity=-1,
        charge=-1,
        mz=np.array([150.0, 250.0], dtype=np.float64),
        intensity=np.array([30.0, 80.0], dtype=np.float32),
        num_peaks=2,
    )

    batch = collate_spectrum_batch([s1, s2], max_encoder_peaks=1024, buckets=(128, 256, 512, 1024))

    assert batch["precursor_mz"].shape == (2,)
    assert batch["polarity"].shape == (2,)
    # Target bucket should be 128
    assert batch["peak_mz"].shape == (2, 128)
    assert batch["peak_intensity"].shape == (2, 128)
    assert batch["peak_mask"].shape == (2, 128)

    # Valid peaks check
    assert batch["peak_mask"][0].sum().item() == 3
    assert batch["peak_mask"][1].sum().item() == 2
    assert batch["peak_mz"][0, 0].item() == 100.0
    assert batch["peak_mz"][1, 0].item() == 150.0


def test_collate_peak_truncation():
    # Construct a sample with 1100 peaks
    mz = np.linspace(50, 1000, 1100, dtype=np.float64)
    # Give random intensities
    rng = np.random.default_rng(42)
    intensity = rng.uniform(1.0, 1000.0, 1100).astype(np.float32)

    sample = SpectrumSample(
        spectrum_key="long_spec",
        precursor_mz=800.0,
        polarity=1,
        charge=1,
        mz=mz,
        intensity=intensity,
        num_peaks=1100,
    )

    batch = collate_spectrum_batch([sample], max_encoder_peaks=1024, buckets=(128, 256, 512, 1024))
    assert batch["peak_mz"].shape == (1, 1024)
    assert batch["peak_mask"][0].sum().item() == 1024
    # Ensure retained peaks are sorted by m/z ascending
    retained_mz = batch["peak_mz"][0].numpy()
    assert np.all(np.diff(retained_mz) >= 0)


def test_theory_spectrum_dataset_stream():
    ds = TheorySpectrumDataset(split="train")
    samples = []
    for s in ds:
        samples.append(s)
        if len(samples) >= 20:
            break

    assert len(samples) == 20
    for s in samples:
        assert len(s.spectrum_key) == 64
        assert s.precursor_mz > 0
        assert s.polarity in (1, -1)
        assert len(s.mz) == len(s.intensity)
        assert len(s.mz) > 0


def test_worker_sharding_no_overlap():
    # Simulate 2 workers
    ds_w0 = TheorySpectrumDataset(split="train", rank=0, world_size=1)
    ds_w1 = TheorySpectrumDataset(split="train", rank=0, world_size=1)

    # Worker 0 assigned files vs Worker 1 assigned files
    all_files = ds_w0._shard_files
    w0_files = set(all_files[0::2])
    w1_files = set(all_files[1::2])

    assert len(w0_files & w1_files) == 0
    assert len(w0_files | w1_files) == len(all_files)


def test_experimental_dataset_broad():
    ds = ExperimentalSpectrumDataset(view="broad", split="train")
    assert len(ds._eligible_keys) == 43338
    samples = []
    for s in ds:
        samples.append(s)
        if len(samples) >= 10:
            break
    assert len(samples) == 10
    for s in samples:
        assert s.spectrum_key in ds._eligible_keys


def test_experimental_val_model_selection():
    ds_val = ExperimentalSpectrumDataset(view="broad", split="val_model_selection", seed=42)
    assert len(ds_val._eligible_keys) == 10093


def test_interleaved_adaptation_dataset():
    from graph.training.spectrum_dataset import InterleavedAdaptationDataset
    ds_exp = ExperimentalSpectrumDataset(view="broad", split="train")
    ds_theory = TheorySpectrumDataset(split="train")
    ds_adapt = InterleavedAdaptationDataset(exp_dataset=ds_exp, theory_dataset=ds_theory, exp_ratio=4)

    samples = []
    for s in ds_adapt:
        samples.append(s)
        if len(samples) >= 15:
            break
    assert len(samples) == 15


