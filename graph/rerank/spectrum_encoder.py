"""Native Spectrum Transformer Encoder.

Encodes full MS2 spectra using mass Fourier embeddings, intensity projections,
and a 2-layer permutation-equivariant Transformer without positional embeddings.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import torch
import torch.nn as nn
from torch import BoolTensor, LongTensor, Tensor

from .config import SpectrumEncoderConfig
from .mass_encoding import MassFourierEncoder


@dataclass
class SpectrumEncoderOutput:
    """Output from Native Spectrum Encoder."""

    zS: Tensor            # [B, d_model] - global spectrum representation
    Hpeak: Tensor         # [B, N_max, d_model] - per-peak representations
    peak_mask: BoolTensor # [B, N_max] - True for real peaks, False for padding


class IntensityEncoder(nn.Module):
    """Encodes square-root relative peak intensity to 16D."""

    def __init__(self, out_dim: int = 16) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(1, out_dim),
            nn.GELU(),
            nn.Linear(out_dim, out_dim),
        )

    def forward(self, intensity: Tensor, max_intensity: Tensor) -> Tensor:
        """Encode intensities.
        
        Args:
            intensity: [B, N] float32/float64
            max_intensity: [B, 1] float32/float64
        """
        # Guard against zero or negative max_intensity
        safe_max = torch.clamp(max_intensity, min=1e-8)
        rel_int = torch.clamp(intensity / safe_max, min=0.0, max=1.0)
        sqrt_int = torch.sqrt(rel_int).unsqueeze(-1).to(torch.float32)  # [B, N, 1]
        return self.net(sqrt_int)  # [B, N, 16]


class NativeSpectrumEncoder(nn.Module):
    """Native mass-aware spectrum encoder."""

    def __init__(self, cfg: SpectrumEncoderConfig | None = None) -> None:
        super().__init__()
        if cfg is None:
            cfg = SpectrumEncoderConfig()
        self.cfg = cfg
        d_model = cfg.d_model

        # 1. Fourier mass encoders
        self.mz_fourier = MassFourierEncoder(
            n_pairs=cfg.mass_n_pairs,
            lambda_min=cfg.mass_lambda_min,
            lambda_max=cfg.mass_lambda_max,
        )
        self.delta_fourier = MassFourierEncoder(
            n_pairs=cfg.delta_n_pairs,
            lambda_min=cfg.delta_lambda_min,
            lambda_max=cfg.delta_lambda_max,
        )

        # 2. Intensity encoder
        self.intensity_encoder = IntensityEncoder(out_dim=cfg.intensity_dim)

        # 3. Peak token projection: 64 (mz) + 32 (delta) + 16 (int) = 112 -> d_model
        in_dim = self.mz_fourier.output_dim + self.delta_fourier.output_dim + cfg.intensity_dim
        self.peak_proj = nn.Sequential(
            nn.Linear(in_dim, d_model),
            nn.LayerNorm(d_model),
        )

        # 4. Precursor token projection: 64 (mz) + 8 (polarity) = 72 -> d_model
        self.polarity_embed = nn.Embedding(3, cfg.polarity_dim)  # -1->0, 0->1, 1->2
        prec_in_dim = self.mz_fourier.output_dim + cfg.polarity_dim
        self.prec_proj = nn.Sequential(
            nn.Linear(prec_in_dim, d_model),
            nn.LayerNorm(d_model),
        )

        # 5. SPEC token
        self.spec_token = nn.Parameter(torch.randn(1, 1, d_model) * 0.02)

        # 6. Transformer layers (Pre-LN, 2 layers, 4 heads, GELU)
        encoder_layer = nn.TransformerEncoderLayer(
            d_model=d_model,
            nhead=cfg.num_heads,
            dim_feedforward=cfg.ffn_dim,
            dropout=cfg.dropout,
            activation="gelu",
            batch_first=True,
            norm_first=True,
        )
        self.transformer = nn.TransformerEncoder(encoder_layer, num_layers=cfg.num_layers)
        self.final_ln = nn.LayerNorm(d_model)

    def forward(
        self,
        precursor_mz: Tensor,      # [B] float64
        polarity: Tensor,          # [B] int (-1, 0, +1)
        peak_mz: Tensor,           # [B, N] float64
        peak_intensity: Tensor,    # [B, N] float32/float64
        peak_mask: BoolTensor,     # [B, N] bool (True=valid peak, False=padding)
    ) -> SpectrumEncoderOutput:
        B, N = peak_mz.shape
        device = peak_mz.device

        # Check for signal
        max_int, _ = peak_intensity.max(dim=-1, keepdim=True)

        # 1. Compute peak tokens
        e_mz = self.mz_fourier(peak_mz)  # [B, N, 64]
        # signed delta: peak_mz - precursor_mz
        delta_mz = peak_mz - precursor_mz.unsqueeze(-1)
        e_delta = self.delta_fourier(delta_mz)  # [B, N, 32]
        e_int = self.intensity_encoder(peak_intensity, max_int)  # [B, N, 16]

        peak_raw_cat = torch.cat([e_mz, e_delta, e_int], dim=-1)  # [B, N, 112]
        peak_tokens = self.peak_proj(peak_raw_cat)  # [B, N, d_model]

        # 2. Compute precursor token
        prec_mz_fourier = self.mz_fourier(precursor_mz)  # [B, 64]
        # Map polarity: -1 -> 0, 0 -> 1, +1 -> 2
        pol_idx = torch.clamp(polarity + 1, min=0, max=2).to(torch.long)
        pol_emb = self.polarity_embed(pol_idx)  # [B, 8]
        prec_cat = torch.cat([prec_mz_fourier, pol_emb], dim=-1)  # [B, 72]
        prec_token = self.prec_proj(prec_cat).unsqueeze(1)  # [B, 1, d_model]

        # 3. SPEC token
        spec_tokens = self.spec_token.expand(B, 1, -1)  # [B, 1, d_model]

        # 4. Sequence concatenation: [SPEC, PRECURSOR, Peak_1, ..., Peak_N]
        seq = torch.cat([spec_tokens, prec_token, peak_tokens], dim=1)  # [B, 2 + N, d_model]

        # 5. Attention padding mask: True indicates ignored position in PyTorch
        # SPEC (0) and PRECURSOR (1) are never padded
        spec_prec_mask = torch.zeros((B, 2), dtype=torch.bool, device=device)
        # peak_mask has True for valid peak, so padding mask is ~peak_mask
        peaks_pad_mask = ~peak_mask
        seq_pad_mask = torch.cat([spec_prec_mask, peaks_pad_mask], dim=1)  # [B, 2 + N]

        # 6. Transformer forward
        out = self.transformer(seq, src_key_padding_mask=seq_pad_mask)
        out = self.final_ln(out)

        zS = out[:, 0, :]               # [B, d_model]
        Hpeak = out[:, 2:, :]           # [B, N, d_model]

        return SpectrumEncoderOutput(
            zS=zS,
            Hpeak=Hpeak,
            peak_mask=peak_mask,
        )

