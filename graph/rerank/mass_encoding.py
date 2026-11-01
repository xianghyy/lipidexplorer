"""Continuous sinusoidal Fourier mass encoding."""
from __future__ import annotations

import math
import torch
import torch.nn as nn
from torch import Tensor


class MassFourierEncoder(nn.Module):
    """Sinusoidal Fourier mass encoder for m/z and delta m/z.
    
    Computes:
      lambda_j = exp(log(lambda_min) + (j / (n - 1)) * (log(lambda_max) - log(lambda_min)))
      E(x) = [sin(2 * pi * x / lambda_0), cos(2 * pi * x / lambda_0), ...]
    
    Phases are computed in float64, output is converted to float32.
    """

    def __init__(
        self,
        n_pairs: int = 32,
        lambda_min: float = 0.001,
        lambda_max: float = 10000.0,
    ) -> None:
        super().__init__()
        self.n_pairs = n_pairs
        self.output_dim = 2 * n_pairs

        if n_pairs == 1:
            log_lambdas = torch.tensor([math.log(lambda_min)], dtype=torch.float64)
        else:
            log_lambdas = torch.linspace(
                math.log(lambda_min),
                math.log(lambda_max),
                steps=n_pairs,
                dtype=torch.float64,
            )
        lambdas = torch.exp(log_lambdas)  # [n_pairs] float64
        # Register buffer as float64
        self.register_buffer("lambdas", lambdas)

    def forward(self, x: Tensor) -> Tensor:
        """Encode arbitrary-shape mass tensor into float32 Fourier features.
        
        Args:
            x: Tensor of shape (...,) or (..., 1) containing raw m/z or delta m/z.
            
        Returns:
            Tensor of shape (..., 2 * n_pairs) in float32.
        """
        # Convert to float64 for phase computation
        x_64 = x.to(torch.float64)
        # Reshape to (..., 1) to broadcast with lambdas (n_pairs,)
        phases = 2.0 * math.pi * x_64.unsqueeze(-1) / self.lambdas  # (..., n_pairs)

        sin_part = torch.sin(phases)
        cos_part = torch.cos(phases)

        # Interleave or concatenate [sin, cos]
        out_64 = torch.cat([sin_part, cos_part], dim=-1)  # (..., 2 * n_pairs)
        return out_64.to(torch.float32)

