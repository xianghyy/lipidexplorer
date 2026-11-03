"""Unit tests for Masked Spectrum Pretrainer, Dual Views, and Transferable Weights."""
from pathlib import Path
import numpy as np
import pytest
import torch

from graph.rerank.config import SpectrumEncoderConfig
from graph.rerank.spectrum_encoder import NativeSpectrumEncoder
from graph.training.pretrain_spectrum import MaskedSpectrumPretrainer


def test_masked_pretrainer_forward_pass():
    cfg = SpectrumEncoderConfig()
    encoder = NativeSpectrumEncoder(cfg)
    model = MaskedSpectrumPretrainer(encoder=encoder, num_mass_bins=2000)

    B, N = 4, 32
    precursor_mz = torch.tensor([500.0, 600.0, 700.0, 800.0], dtype=torch.float64)
    polarity = torch.tensor([1, -1, 1, -1], dtype=torch.long)
    peak_mz = torch.rand((B, N), dtype=torch.float64) * 800.0 + 50.0
    peak_intensity = torch.rand((B, N), dtype=torch.float32) * 100.0
    peak_mask = torch.ones((B, N), dtype=torch.bool)
    # Mask out last 5 peaks for padding
    peak_mask[:, -5:] = False

    # 1. Forward mass view
    loss_mass, metrics_mass = model.forward_mass_view(
        precursor_mz, polarity, peak_mz, peak_intensity, peak_mask, eval_seed=42
    )
    assert loss_mass > 0
    assert "loss_mass_ce" in metrics_mass
    assert "loss_mass_res" in metrics_mass

    # 2. Forward intensity view
    loss_int, metrics_int = model.forward_intensity_view(
        precursor_mz, polarity, peak_mz, peak_intensity, peak_mask, eval_seed=42
    )
    assert loss_int > 0
    assert "loss_intensity" in metrics_int

    # 3. Dual view forward
    total_loss, metrics = model(
        precursor_mz, polarity, peak_mz, peak_intensity, peak_mask, eval_seed=42
    )
    assert total_loss.item() > 0
    assert abs(total_loss.item() - (metrics["loss_mass"] + 0.5 * metrics["loss_intensity"])) < 1e-4

    # Backward pass check
    total_loss.backward()
    assert model.encoder.transformer.layers[0].linear1.weight.grad is not None


def test_transferable_encoder_weights(tmp_path):
    cfg = SpectrumEncoderConfig()
    encoder = NativeSpectrumEncoder(cfg)
    model = MaskedSpectrumPretrainer(encoder=encoder, num_mass_bins=2000)

    # Save transferable weights
    save_path = tmp_path / "encoder_best.pt"
    model.save_transferable_encoder(save_path)
    assert save_path.exists()

    # Create fresh encoder and load strictly
    new_encoder = NativeSpectrumEncoder(cfg)
    loaded_state = torch.load(save_path, map_location="cpu")
    # Must succeed with strict=True
    new_encoder.load_state_dict(loaded_state, strict=True)
