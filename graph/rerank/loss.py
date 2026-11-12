"""Listwise ranking loss for CSA candidate reranking (Step 11)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import torch
import torch.nn as nn
from torch import Tensor


@dataclass
class RankingLossOutput:
    """Detailed output from listwise ranking loss calculation."""

    total_loss: Tensor
    rank_loss: Tensor
    res_loss: Tensor
    is_valid: bool
    audit_reason: str = "ok"


@dataclass
class SampleValidity:
    """Result of training sample validity check according to Section 29."""

    is_valid: bool
    audit_reason: str
    target_indices: list[int]


def check_sample_validity(
    csa_keys: Sequence[tuple[str, str, str]],
    true_csa: tuple[str, str, str] | Sequence[tuple[str, str, str]] | None,
    min_csas: int = 2,
) -> SampleValidity:
    """Check whether a spectrum sample is valid for listwise neural ranking loss.
    
    Conditions from Section 29:
    1. True CSA is provided and present in selected CSA pool.
    2. At least min_csas (default 2) CSAs present in pool.
    """
    if true_csa is None:
        return SampleValidity(is_valid=False, audit_reason="no_ground_truth", target_indices=[])

    if len(csa_keys) < min_csas:
        return SampleValidity(is_valid=False, audit_reason="insufficient_csas", target_indices=[])

    # True CSA may be single tuple or sequence of acceptable tuples
    if isinstance(true_csa, tuple) and len(true_csa) == 3 and isinstance(true_csa[0], str):
        acceptable = [true_csa]
    else:
        acceptable = list(true_csa)

    target_indices = [i for i, k in enumerate(csa_keys) if k in acceptable]

    if not target_indices:
        return SampleValidity(is_valid=False, audit_reason="truth_csa_miss", target_indices=[])

    return SampleValidity(is_valid=True, audit_reason="ok", target_indices=target_indices)


class ListwiseRankingLoss(nn.Module):
    """Listwise cross-entropy ranking loss with residual L2 regularization."""

    def __init__(
        self,
        res_lambda: float = 1e-3,
        temperature: float = 1.0,
        molecular_lambda: float = 1.0,
    ) -> None:
        super().__init__()
        if temperature <= 0 or res_lambda < 0:
            raise ValueError('Loss temperature must be positive and residual penalty nonnegative')
        self.res_lambda = res_lambda
        self.temperature = temperature
        self.molecular_lambda = molecular_lambda

    def compute_rank_loss(
        self,
        scores: Tensor,               # [K] fused scores/logits
        target_indices: Sequence[int],# 0-based indices of ground-truth items
    ) -> tuple[Tensor, bool]:
        """Compute pure listwise ranking loss: logsumexp(all) - logsumexp(targets)."""
        device = scores.device
        if any(i < 0 or i >= scores.shape[0] for i in target_indices):
            raise ValueError('Ranking target index outside candidate pool')
        target_indices = sorted(set(int(i) for i in target_indices))
        if not target_indices or scores.shape[0] < 2 or len(set(target_indices)) == scores.shape[0]:
            zero = torch.tensor(0.0, device=device, requires_grad=True)
            return zero, False

        logits = scores / self.temperature
        lse_all = torch.logsumexp(logits, dim=0)
        target_tensor = logits[list(target_indices)]
        lse_target = torch.logsumexp(target_tensor, dim=0)
        return lse_all - lse_target, True

    def forward(
        self,
        s_H: Tensor,                           # [num_csas] fused scores
        r_H: Tensor,                           # [num_csas] bounded residual scores
        target_indices: Sequence[int],         # 0-based indices of ground-truth CSAs
    ) -> RankingLossOutput:
        """Compute listwise ranking loss.
        
        Args:
            s_H: [num_csas] fused ranking scores
            r_H: [num_csas] residual scores
            target_indices: indices in 0..num_csas-1 corresponding to acceptable ground-truth CSAs
        """
        device = s_H.device
        rank_loss, is_valid = self.compute_rank_loss(s_H, target_indices)
        if not is_valid:
            zero = torch.tensor(0.0, device=device, requires_grad=True)
            return RankingLossOutput(
                total_loss=zero,
                rank_loss=zero,
                res_loss=zero,
                is_valid=False,
                audit_reason="invalid_targets_or_csas",
            )

        # L_res = mean(r_H^2)
        res_loss = torch.mean(r_H**2) if r_H.numel() > 0 else torch.tensor(0.0, device=device)
        total_loss = rank_loss + self.res_lambda * res_loss

        return RankingLossOutput(
            total_loss=total_loss,
            rank_loss=rank_loss,
            res_loss=res_loss,
            is_valid=True,
            audit_reason="ok",
        )
