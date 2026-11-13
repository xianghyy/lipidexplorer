"""Candidate fragment pooling, CSA HardMax pooling, and bounded residual late fusion."""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Sequence

import torch
import torch.nn as nn
from torch import LongTensor, Tensor

from .config import PoolingFusionConfig
from .baseline_scaler import BaselineScaler


@dataclass
class CSAOutput:
    """Output for CSAs in a spectrum."""

    csa_keys: list[tuple[str, str, str]]
    b_H: Tensor               # [C] raw baseline score
    b_bar_H: Tensor           # [C] scaled baseline score
    delta_H: Tensor           # [C] hardmax neural compatibility
    r_H: Tensor               # [C] bounded residual
    fused_score: Tensor       # [C] final score s_H = b_bar_H + r_H
    winning_cand_idx: LongTensor  # [C] argmax candidate index
    winning_cand_uid: list[str]   # [C] argmax candidate UID


class FragmentAttentionPooling(nn.Module):
    """Pools fragment representations for each candidate conditioned on spectrum zS."""

    def __init__(self, d_model: int = 128) -> None:
        super().__init__()
        self.d_model = d_model
        self.scale = 1.0 / math.sqrt(d_model)

        self.w_q = nn.Linear(d_model, d_model)
        self.w_k = nn.Linear(d_model, d_model)
        self.w_v = nn.Linear(d_model, d_model)

    def forward(
        self,
        h_frag: Tensor,                # [Nf, 128]
        zS: Tensor,                    # [G, 128]
        frag_graph_idx: LongTensor,    # [Nf] in 0..G-1
        num_graphs: int,
    ) -> Tensor:
        """Compute h_C^F for each candidate graph."""
        device = h_frag.device
        if h_frag.numel() == 0:
            return torch.zeros((num_graphs, self.d_model), dtype=torch.float32, device=device)

        k_f = self.w_k(h_frag)  # [Nf, 128]
        v_f = self.w_v(h_frag)  # [Nf, 128]

        # q_S per fragment from its candidate's zS
        z_per_f = zS[frag_graph_idx]  # [Nf, 128]
        q_s = self.w_q(z_per_f)       # [Nf, 128]

        # Dot product attention score per fragment
        s_f = (q_s * k_f).sum(dim=-1, keepdim=True) * self.scale  # [Nf, 1]

        # Softmax within each candidate graph
        max_s = torch.full((num_graphs, 1), float("-inf"), device=device, dtype=s_f.dtype)
        max_s.scatter_reduce_(0, frag_graph_idx.unsqueeze(-1), s_f, reduce="amax", include_self=True)
        max_s = torch.where(torch.isneginf(max_s), torch.zeros_like(max_s), max_s)

        exp_s = torch.exp(s_f - max_s[frag_graph_idx])
        sum_exp = torch.zeros((num_graphs, 1), device=device, dtype=s_f.dtype)
        sum_exp.scatter_add_(0, frag_graph_idx.unsqueeze(-1), exp_s)
        alpha_f = exp_s / (sum_exp[frag_graph_idx] + 1e-12)  # [Nf, 1]

        # Weighted message
        weighted_v = alpha_f * v_f  # [Nf, 128]

        # Sum per candidate graph
        h_cand_f = torch.zeros((num_graphs, self.d_model), device=device, dtype=h_frag.dtype)
        h_cand_f.scatter_add_(0, frag_graph_idx.unsqueeze(-1).expand(-1, self.d_model), weighted_v)

        return h_cand_f  # [G, 128]


import torch.nn.functional as F
from torch import BoolTensor, LongTensor, Tensor


class UnexplainedSpectrumPool(nn.Module):
    """Attention-based context pooling over unexplained experimental peaks.

    Senses which peaks (especially high-intensity base peaks) the candidate fails to explain,
    providing the compatibility head with unexplained-spectrum context while maintaining
    robustness to co-isolation and chemical noise.
    """

    def __init__(self, d_model: int = 128) -> None:
        super().__init__()
        self.d_model = d_model
        self.q_proj = nn.Linear(d_model, d_model)
        self.k_proj = nn.Linear(d_model, d_model)
        self.v_proj = nn.Linear(d_model, d_model)
        self.stats_proj = nn.Linear(3, 32)
        self.out_proj = nn.Sequential(
            nn.Linear(d_model + 32, d_model),
            nn.GELU(),
            nn.LayerNorm(d_model),
        )

    def forward(
        self,
        Hpeak: Tensor,                 # [B, N, D]
        peak_intensity: Tensor,        # [B, N]
        peak_mask: BoolTensor,         # [B, N]
        graph_to_spectrum: LongTensor, # [G]
        unexplained_mask: BoolTensor,  # [G, N]
        zS: Tensor,                    # [G, D]
    ) -> tuple[Tensor, Tensor, Tensor]:
        """Compute candidate unexplained context vector and statistics.

        Returns:
            z_unexp: [G, d_model] candidate-level unexplained context vector
            probs: [G, N] attention weights over peaks
            stats: [G, 3] scalar statistics:
                0: unexplained_intensity_ratio (sum(unexp_I) / total_I)
                1: max_unexplained_intensity_ratio (max(unexp_I) / max_total_I)
                2: base_peak_unexplained (1.0 if base peak is unexplained else 0.0)
        """
        device = Hpeak.device
        G = graph_to_spectrum.shape[0]

        # Project K and V on per-spectrum peak representations [B, N, D] before candidate expansion
        # (Massive memory saving: B=256 vs G=10000 saves ~2-3 GB of activation memory)
        K_spec = self.k_proj(Hpeak)                      # [B, N, D]
        V_spec = self.v_proj(Hpeak)                      # [B, N, D]

        I_cand_peaks = peak_intensity[graph_to_spectrum] # [G, N]
        Q = self.q_proj(zS)                              # [G, D]

        # Chunked attention over candidates to eliminate multi-gigabyte [G, N, D] expansion
        chunk_size = 1024
        if G <= chunk_size:
            K = K_spec[graph_to_spectrum]                    # [G, N, D]
            V = V_spec[graph_to_spectrum]                    # [G, N, D]
            scores = torch.einsum("gd,gnd->gn", Q, K) / (self.d_model ** 0.5)
            log_I = torch.log(torch.clamp(I_cand_peaks, min=1e-4))
            scores = scores + log_I
            has_unexp = unexplained_mask.any(dim=-1, keepdim=True)  # [G, 1]
            safe_scores = scores.masked_fill(~unexplained_mask, -1e9)
            probs = torch.where(has_unexp, F.softmax(safe_scores, dim=-1), torch.zeros_like(scores))
            probs = torch.nan_to_num(probs, nan=0.0)
            z_context = torch.einsum("gn,gnd->gd", probs, V)        # [G, D]
        else:
            z_chunks = []
            probs_chunks = []
            for s in range(0, G, chunk_size):
                e = min(s + chunk_size, G)
                g_spec = graph_to_spectrum[s:e]
                K_c = K_spec[g_spec]
                V_c = V_spec[g_spec]
                I_c = I_cand_peaks[s:e]
                mask_c = unexplained_mask[s:e]
                Q_c = Q[s:e]

                scores_c = torch.einsum("gd,gnd->gn", Q_c, K_c) / (self.d_model ** 0.5)
                scores_c = scores_c + torch.log(torch.clamp(I_c, min=1e-4))
                has_c = mask_c.any(dim=-1, keepdim=True)
                safe_scores_c = scores_c.masked_fill(~mask_c, -1e9)
                p_c = torch.where(has_c, F.softmax(safe_scores_c, dim=-1), torch.zeros_like(scores_c))
                p_c = torch.nan_to_num(p_c, nan=0.0)
                z_c = torch.einsum("gn,gnd->gd", p_c, V_c)

                z_chunks.append(z_c)
                probs_chunks.append(p_c)

            z_context = torch.cat(z_chunks, dim=0)
            probs = torch.cat(probs_chunks, dim=0)

        # Compute physical scalar metrics
        spec_total_I = (peak_intensity * peak_mask).sum(dim=-1)[graph_to_spectrum].clamp(min=1e-6)
        unexp_I = (I_cand_peaks * unexplained_mask).sum(dim=-1)
        unexp_ratio = (unexp_I / spec_total_I).unsqueeze(-1)    # [G, 1]

        spec_max_I = peak_intensity.max(dim=-1).values[graph_to_spectrum].clamp(min=1e-6)
        masked_I = torch.where(unexplained_mask, I_cand_peaks, torch.zeros_like(I_cand_peaks))
        unexp_max_I = masked_I.max(dim=-1).values
        max_ratio = (unexp_max_I / spec_max_I).unsqueeze(-1)    # [G, 1]

        spec_base_idx = peak_intensity.argmax(dim=-1)[graph_to_spectrum]
        base_unexp = unexplained_mask.gather(1, spec_base_idx.unsqueeze(-1)).float()  # [G, 1]

        stats = torch.cat([unexp_ratio, max_ratio, base_unexp], dim=-1)  # [G, 3]
        stats_emb = F.gelu(self.stats_proj(stats))                       # [G, 32]

        z_unexp = self.out_proj(torch.cat([z_context, stats_emb], dim=-1))  # [G, D]
        return z_unexp, probs, stats


class CandidateCompatibilityHead(nn.Module):
    """Computes candidate compatibility logit qC from h_C^F, zS, and z_unexp."""

    def __init__(
        self,
        d_model: int = 128,
        dropout: float = 0.10,
        use_unexplained: bool = True,
    ) -> None:
        super().__init__()
        self.d_model = d_model
        self.use_unexplained = use_unexplained

        in_dim1 = 3 * d_model if use_unexplained else 2 * d_model
        self.mlp1 = nn.Sequential(
            nn.Linear(in_dim1, d_model),
            nn.GELU(),
            nn.Dropout(0.15),
            nn.Linear(d_model, d_model),
            nn.LayerNorm(d_model),
        )

        # Compatibility head: [h_C; zS] (256) -> 1
        self.mlp2 = nn.Sequential(
            nn.Linear(2 * d_model, 64),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(64, 1),
        )
        # Zero-initialize final linear layer as specified in Section 21.2
        nn.init.zeros_(self.mlp2[3].weight)
        nn.init.zeros_(self.mlp2[3].bias)

    def forward(
        self,
        h_cand_f: Tensor,
        zS: Tensor,
        z_unexp: Tensor | None = None,
    ) -> Tensor:
        """Compute qC for each candidate.
        
        Args:
            h_cand_f: [G, 128]
            zS: [G, 128]
            z_unexp: [G, 128] (optional unexplained spectrum context)
            
        Returns:
            qC: [G] scalar logits
        """
        if self.use_unexplained:
            if z_unexp is not None:
                cat1 = torch.cat([h_cand_f, zS, z_unexp], dim=-1)
            else:
                dummy_unexp = torch.zeros_like(h_cand_f)
                cat1 = torch.cat([h_cand_f, zS, dummy_unexp], dim=-1)
        else:
            cat1 = torch.cat([h_cand_f, zS], dim=-1)

        h_c = self.mlp1(cat1)                     # [G, 128]

        cat2 = torch.cat([h_c, zS], dim=-1)       # [G, 256]
        q_c = self.mlp2(cat2).squeeze(-1)         # [G]
        return q_c


class HardMaxCSAPooling(nn.Module):
    """HardMax pooling aggregating candidate logits qC to CSA delta_H."""

    def __init__(self) -> None:
        super().__init__()

    def forward(
        self,
        q_c: Tensor,                 # [G]
        graph_to_csa: LongTensor,    # [G]
        num_csas: int,
        candidate_uids: list[str],
        return_ties: bool = False,
        graph_neural_valid: Tensor | None = None,
        return_valid: bool = False,
    ) -> tuple[Any, ...]:
        """Pool q_C via HardMax.
        
        Returns:
            delta_H: [num_csas]
            winning_cand_idx: [num_csas]
            winning_cand_uid: [num_csas]
            tied_cand_uids: list of lists of candidate UIDs with max score (if return_ties=True)
            csa_neural_valid: [num_csas] bool tensor (if return_valid=True)
        """
        device = q_c.device
        delta_H = torch.full((num_csas,), float("-inf"), device=device, dtype=q_c.dtype)
        winning_cand_idx = torch.zeros(num_csas, device=device, dtype=torch.long)
        winning_cand_uid = [""] * num_csas
        tied_cand_uids: list[list[str]] = [[] for _ in range(num_csas)]
        csa_neural_valid = torch.zeros(num_csas, device=device, dtype=torch.bool)

        for csa_id in range(num_csas):
            mask = graph_to_csa == csa_id
            if not mask.any():
                continue

            if graph_neural_valid is not None:
                valid_mask = mask & graph_neural_valid
            else:
                valid_mask = mask

            if not valid_mask.any():
                # Empty-fragment candidate invalidation:
                # All candidates in this CSA are invalid: pure baseline fallback!
                csa_neural_valid[csa_id] = False
                delta_H[csa_id] = 0.0
                cand_indices = torch.nonzero(mask, as_tuple=False).squeeze(-1)
                best_cand_idx = cand_indices[0]
                winning_cand_idx[csa_id] = best_cand_idx
                winning_cand_uid[csa_id] = candidate_uids[int(best_cand_idx)]
                tied_cand_uids[csa_id] = [candidate_uids[int(best_cand_idx)]]
                continue

            csa_neural_valid[csa_id] = True
            cand_indices = torch.nonzero(valid_mask, as_tuple=False).squeeze(-1)
            qc_subset = q_c[cand_indices]

            best_val = torch.amax(qc_subset)
            best_rel_idx = torch.argmax(qc_subset)
            best_cand_idx = cand_indices[best_rel_idx]

            delta_H[csa_id] = best_val
            winning_cand_idx[csa_id] = best_cand_idx
            winning_cand_uid[csa_id] = candidate_uids[int(best_cand_idx)]

            # Detect all tied candidate UIDs (deterministic, no random selection)
            tied_mask = torch.isclose(qc_subset, best_val, atol=1e-6)
            tied_indices = cand_indices[tied_mask]
            tied_cand_uids[csa_id] = [candidate_uids[int(idx)] for idx in tied_indices]

        if return_ties and return_valid:
            return delta_H, winning_cand_idx, winning_cand_uid, tied_cand_uids, csa_neural_valid
        if return_ties:
            return delta_H, winning_cand_idx, winning_cand_uid, tied_cand_uids
        if return_valid:
            return delta_H, winning_cand_idx, winning_cand_uid, csa_neural_valid
        return delta_H, winning_cand_idx, winning_cand_uid


class SoftmaxCSAPooling(nn.Module):
    """Softmax-weighted CSA pooling for ablation A8 (Section 23.3)."""

    def __init__(self, tau: float = 0.5) -> None:
        super().__init__()
        self.tau = tau

    def forward(
        self,
        q_c: Tensor,                 # [G]
        graph_to_csa: LongTensor,    # [G]
        num_csas: int,
        candidate_uids: list[str],
        graph_neural_valid: Tensor | None = None,
        return_valid: bool = False,
    ) -> tuple[Any, ...]:
        device = q_c.device
        delta_H = torch.zeros(num_csas, device=device, dtype=q_c.dtype)
        winning_cand_idx = torch.zeros(num_csas, device=device, dtype=torch.long)
        winning_cand_uid = [""] * num_csas
        csa_neural_valid = torch.zeros(num_csas, device=device, dtype=torch.bool)

        for csa_id in range(num_csas):
            mask = graph_to_csa == csa_id
            if not mask.any():
                continue

            if graph_neural_valid is not None:
                valid_mask = mask & graph_neural_valid
            else:
                valid_mask = mask

            if not valid_mask.any():
                csa_neural_valid[csa_id] = False
                delta_H[csa_id] = 0.0
                cand_indices = torch.nonzero(mask, as_tuple=False).squeeze(-1)
                best_cand_idx = cand_indices[0]
                winning_cand_idx[csa_id] = best_cand_idx
                winning_cand_uid[csa_id] = candidate_uids[int(best_cand_idx)]
                continue

            csa_neural_valid[csa_id] = True
            cand_indices = torch.nonzero(valid_mask, as_tuple=False).squeeze(-1)
            qc_subset = q_c[cand_indices]

            weights = torch.softmax(qc_subset / max(1e-4, self.tau), dim=0)
            pooled_val = torch.sum(weights * qc_subset)

            best_rel_idx = torch.argmax(qc_subset)
            best_cand_idx = cand_indices[best_rel_idx]

            delta_H[csa_id] = pooled_val
            winning_cand_idx[csa_id] = best_cand_idx
            winning_cand_uid[csa_id] = candidate_uids[int(best_cand_idx)]

        if return_valid:
            return delta_H, winning_cand_idx, winning_cand_uid, csa_neural_valid
        return delta_H, winning_cand_idx, winning_cand_uid


class BoundedResidualLateFusion(nn.Module):
    """Bounded neural residual late fusion: s_H = b_bar_H + r_H."""

    def __init__(
        self,
        a_max: float = 0.5,
        a_raw_init: float = -2.1972245773362196,  # sigmoid(-ln 9) = 0.1 -> A = 0.05
        baseline_scale: float = 1.0,
    ) -> None:
        super().__init__()
        self.a_max = a_max
        self.a_raw = nn.Parameter(torch.tensor(a_raw_init, dtype=torch.float32))
        self.register_buffer("baseline_scale", torch.tensor(baseline_scale, dtype=torch.float32))
        self.register_buffer("baseline_scale_fitted", torch.tensor(False, dtype=torch.bool))

    def set_baseline_scale(self, scale: float) -> None:
        """Set baseline scale (strictly fitted on training split)."""
        self.baseline_scale.fill_(max(1e-4, float(scale)))
        self.baseline_scale_fitted.fill_(True)

    def forward(
        self,
        b_H: Tensor,        # [num_csas] raw baseline score
        delta_H: Tensor,    # [num_csas] hardmax neural score
        csa_to_spectrum: LongTensor | None = None,
        csa_neural_valid: Tensor | None = None,
    ) -> tuple[Tensor, Tensor, Tensor]:
        """Compute late fusion scores.
        
        Returns:
            b_bar_H: [num_csas] scaled baseline
            r_H: [num_csas] bounded residual
            s_H: [num_csas] fused score
        """
        C = delta_H.shape[0]
        # Scaled baseline
        b_bar_H = b_H / torch.clamp(self.baseline_scale, min=1e-8)

        # Mean centering across CSAs in each spectrum
        u_H = torch.zeros_like(delta_H)
        if csa_to_spectrum is not None and csa_to_spectrum.numel() > 0:
            num_specs = int(csa_to_spectrum.max().item()) + 1
            for s_idx in range(num_specs):
                spec_mask = csa_to_spectrum == s_idx
                if csa_neural_valid is not None:
                    valid_mask = spec_mask & csa_neural_valid
                else:
                    valid_mask = spec_mask

                if valid_mask.any():
                    subset = delta_H[valid_mask]
                    if subset.numel() >= 2:
                        u_H[valid_mask] = subset - subset.mean()
                    else:
                        u_H[valid_mask] = 0.0
        else:
            if csa_neural_valid is not None:
                valid_mask = csa_neural_valid
            else:
                valid_mask = torch.ones(C, device=delta_H.device, dtype=torch.bool)

            if valid_mask.sum() >= 2:
                subset = delta_H[valid_mask]
                u_H[valid_mask] = subset - subset.mean()

        # Amplitude A = A_max * sigmoid(a_raw) <= 0.5
        amplitude = self.a_max * torch.sigmoid(self.a_raw)

        # Residual r_H = A * tanh(u_H)
        r_H = amplitude * torch.tanh(u_H)

        # Empty-fragment fallback: force r_H = 0 for invalid CSAs
        if csa_neural_valid is not None:
            r_H = torch.where(csa_neural_valid, r_H, torch.zeros_like(r_H))

        # Fused score
        s_H = b_bar_H + r_H
        return b_bar_H, r_H, s_H


class CandidateLevelResidualFusion(nn.Module):
    """Candidate-level bounded residual fusion: s_C = b_bar_C + r_C.
    
    Eliminates Frankenstein CSA by fusing Rulelib score b_C and neural residual r_C
    on the exact same candidate entity C before any CSA pooling.
    """

    def __init__(
        self,
        a_max: float = 0.5,
        a_raw_init: float = -2.1972245773362196,  # sigmoid(-ln 9) = 0.1 -> A = 0.05
        baseline_scale: float = 1.0,
        d_model: int = 128,
        use_adaptive_calibration: bool = True,
        fusion_head: str = "residual",
    ) -> None:
        super().__init__()
        self.a_max = a_max
        self.d_model = d_model
        self.use_adaptive_calibration = use_adaptive_calibration
        self.fusion_head = fusion_head

        self.a_raw = nn.Parameter(torch.tensor(a_raw_init, dtype=torch.float32))
        self.register_buffer("baseline_scale", torch.tensor(baseline_scale, dtype=torch.float32))
        self.register_buffer("baseline_scale_fitted", torch.tensor(False, dtype=torch.bool))

        # Context-dependent lambda generator (V3)
        # Inputs: [zS (d_model), unexp_stats (3), log_b_max (1)] -> 1
        if use_adaptive_calibration:
            self.lambda_net = nn.Sequential(
                nn.Linear(d_model + 3 + 1, 32),
                nn.GELU(),
                nn.Linear(32, 1),
            )
            # Initialize to start around 0.10 * a_max
            nn.init.zeros_(self.lambda_net[2].weight)
            nn.init.constant_(self.lambda_net[2].bias, a_raw_init)
        else:
            self.lambda_net = None

        # Gated MLP fusion head: allows unconstrained, spectrum-adaptive reranking
        if fusion_head == "gated_mlp":
            in_dim = d_model + 3 + 3  # [zS, unexp_stats, b_bar_C, u_C, b_bar_C - u_C]
            self.gated_mlp = nn.Sequential(
                nn.Linear(in_dim, 64),
                nn.GELU(),
                nn.Linear(64, 2),
            )
            nn.init.zeros_(self.gated_mlp[2].weight)
            nn.init.zeros_(self.gated_mlp[2].bias)
        else:
            self.gated_mlp = None

    def set_baseline_scale(self, scale: float) -> None:
        """Set baseline scale (strictly fitted on training split)."""
        self.baseline_scale.fill_(max(1e-4, float(scale)))
        self.baseline_scale_fitted.fill_(True)

    def forward(
        self,
        b_C: Tensor,                          # [G] raw baseline score per candidate
        q_C: Tensor,                          # [G] raw neural compatibility score per candidate
        graph_to_spectrum: LongTensor | None, # [G] maps candidate to spectrum index in batch
        graph_neural_valid: Tensor | None = None, # [G] bool mask
        zS: Tensor | None = None,             # [G, d_model] candidate spectrum summary
        unexp_stats: Tensor | None = None,    # [G, 3] candidate unexplained metrics
    ) -> tuple[Tensor, Tensor, Tensor]:
        """Compute candidate-level fused score.
        
        Returns:
            b_bar_C: [G] scaled candidate baseline score
            r_C: [G] candidate neural residual
            s_C: [G] candidate fused score s_C = b_bar_C + r_C
        """
        G = q_C.shape[0]
        device = q_C.device

        # Scaled candidate baseline
        b_bar_C = b_C / torch.clamp(self.baseline_scale, min=1e-8)

        # Centering q_C per spectrum to prevent scale drift across diverse spectra
        u_C = torch.zeros_like(q_C)
        b_max_per_spec = torch.zeros(G, device=device, dtype=b_C.dtype)

        if graph_to_spectrum is not None and graph_to_spectrum.numel() > 0:
            num_specs = int(graph_to_spectrum.max().item()) + 1
            if graph_neural_valid is not None:
                valid_mask = graph_neural_valid
                valid_int = valid_mask.to(q_C.dtype)
            else:
                valid_mask = torch.ones(G, device=device, dtype=torch.bool)
                valid_int = torch.ones(G, device=device, dtype=q_C.dtype)

            # Vectorized b_max per spectrum
            b_filtered = torch.where(valid_mask, b_bar_C, torch.full_like(b_bar_C, float("-inf")))
            b_max = torch.full((num_specs,), float("-inf"), device=device, dtype=b_bar_C.dtype)
            b_max.scatter_reduce_(0, graph_to_spectrum, b_filtered, reduce="amax", include_self=False)
            b_max = torch.where(torch.isneginf(b_max), torch.zeros_like(b_max), b_max)
            b_max_per_spec = torch.where(valid_mask, b_max[graph_to_spectrum], torch.zeros_like(b_bar_C))

            # Vectorized mean centering of q_C per spectrum
            q_filtered = torch.where(valid_mask, q_C, torch.zeros_like(q_C))
            sum_q = torch.zeros(num_specs, device=device, dtype=q_C.dtype)
            sum_q.scatter_reduce_(0, graph_to_spectrum, q_filtered, reduce="sum", include_self=False)
            count_q = torch.zeros(num_specs, device=device, dtype=q_C.dtype)
            count_q.scatter_reduce_(0, graph_to_spectrum, valid_int, reduce="sum", include_self=False)

            mean_q = sum_q / count_q.clamp(min=1.0)
            spec_counts = count_q[graph_to_spectrum]
            u_C = torch.where((spec_counts >= 2) & valid_mask, q_C - mean_q[graph_to_spectrum], torch.zeros_like(q_C))
        else:
            if graph_neural_valid is not None:
                valid_mask = graph_neural_valid
            else:
                valid_mask = torch.ones(G, device=device, dtype=torch.bool)
            if valid_mask.any():
                sub_b = b_bar_C[valid_mask]
                b_max_per_spec[valid_mask] = sub_b.max()
            if valid_mask.sum() >= 2:
                subset = q_C[valid_mask]
                u_C[valid_mask] = subset - subset.mean()

        # Gated MLP pathway (if configured)
        if self.fusion_head == "gated_mlp" and self.gated_mlp is not None and zS is not None and unexp_stats is not None:
            b_feat = b_bar_C.unsqueeze(-1).to(zS.dtype)
            u_feat = u_C.unsqueeze(-1).to(zS.dtype)
            diff_feat = (b_bar_C - u_C).unsqueeze(-1).to(zS.dtype)
            cand_feats = torch.cat([zS, unexp_stats, b_feat, u_feat, diff_feat], dim=-1)
            mlp_out = self.gated_mlp(cand_feats)
            gate = torch.sigmoid(mlp_out[..., 0])       # [G] in (0, 1)
            delta = mlp_out[..., 1]                     # [G] unconstrained
            r_C = gate * delta
            if graph_neural_valid is not None:
                r_C = torch.where(graph_neural_valid, r_C, torch.zeros_like(r_C))
            s_C = b_bar_C + r_C
            return b_bar_C, r_C, s_C

        # Compute amplitude (adaptive or static fallback)
        if self.use_adaptive_calibration and self.lambda_net is not None and zS is not None and unexp_stats is not None:
            log_b_max = torch.log(b_max_per_spec.clamp(min=1e-5)).to(zS.dtype).unsqueeze(-1)  # [G, 1]
            ctx = torch.cat([zS, unexp_stats, log_b_max], dim=-1)                # [G, d_model + 3 + 1]
            gate = torch.sigmoid(self.lambda_net(ctx)).squeeze(-1)               # [G]
            # Baseline scale modulation: sublinear sqrt scaling
            scale_mod = torch.clamp(torch.sqrt(b_max_per_spec.clamp(min=1e-4)), max=1.0)
            amplitude = self.a_max * gate * scale_mod                            # [G]
        else:
            # Static fallback: A = A_max * sigmoid(a_raw) <= a_max
            amplitude = self.a_max * torch.sigmoid(self.a_raw)

        # Candidate neural residual: r_C = amplitude * tanh(u_C)
        r_C = amplitude * torch.tanh(u_C)

        # Fallback for empty-fragment or invalid candidates: force neural residual to 0.0
        if graph_neural_valid is not None:
            r_C = torch.where(graph_neural_valid, r_C, torch.zeros_like(r_C))

        s_C = b_bar_C + r_C
        return b_bar_C, r_C, s_C


class CSAPoolingDispatcher(nn.Module):
    """Aggregates candidate-level fused scores {s_C | C in H} into CSA-level scores S_H.
    
    Supports:
    - 'hardmax': S_H = max_{C in H}(s_C), winner = argmax_{C in H}(s_C) [Evaluation default]
    - 'logmeanexp': S_H = tau * [logsumexp(s_C / tau) - log(n_H)] [Training default, group-size invariant]
    - 'topk_mean': average of top-k candidate scores [Ablation]
    
    Guarantees that the winning candidate UID and its associated scores (b_bar_H, r_H, s_H)
    originate strictly from the exact same winning candidate C*.
    """

    def __init__(
        self,
        train_mode: str = "logmeanexp",
        eval_mode: str = "hardmax",
        tau: float = 1.0,
        topk_k: int = 3,
    ) -> None:
        super().__init__()
        self.train_mode = train_mode
        self.eval_mode = eval_mode
        self.tau = tau
        self.topk_k = topk_k

    def set_temperature(self, tau: float) -> None:
        self.tau = max(1e-4, float(tau))

    def forward(
        self,
        s_C: Tensor,                               # [G] candidate fused scores
        b_bar_C: Tensor,                           # [G] candidate scaled baseline scores
        r_C: Tensor,                               # [G] candidate residuals
        q_C: Tensor,                               # [G] candidate raw neural logits
        graph_to_csa: LongTensor,                  # [G] maps candidate to CSA in 0..num_csas-1
        num_csas: int,
        candidate_uids: list[str],
        mode: str | None = None,
        tau: float | None = None,
        graph_neural_valid: Tensor | None = None,
        return_ties: bool = False,
        return_valid: bool = False,
    ) -> tuple[Any, ...]:
        device = s_C.device
        G = s_C.shape[0]
        if mode is None:
            mode = self.train_mode if self.training else self.eval_mode
        active_tau = max(1e-4, float(tau if tau is not None else self.tau))

        if not return_ties and mode in ("hardmax", "logmeanexp", "baseline_relative_logmeanexp"):
            # Fully vectorized GPU CSA pooling (100x+ faster, eliminates 5000+ PCIe sync barriers)
            csa_valid_int = torch.zeros(num_csas, device=device, dtype=torch.long)
            if graph_neural_valid is not None:
                csa_valid_int.scatter_reduce_(0, graph_to_csa, graph_neural_valid.long(), reduce="amax", include_self=False)
            else:
                csa_valid_int.scatter_reduce_(0, graph_to_csa, torch.ones_like(graph_to_csa, dtype=torch.long), reduce="amax", include_self=False)
            csa_neural_valid = csa_valid_int.bool()

            s_max = torch.full((num_csas,), float("-inf"), device=device, dtype=s_C.dtype)
            s_max.scatter_reduce_(0, graph_to_csa, s_C, reduce="amax", include_self=False)

            cand_idx_tensor = torch.arange(G, device=device, dtype=torch.long)
            is_max = (s_C == s_max[graph_to_csa])

            winning_cand_idx = torch.zeros(num_csas, device=device, dtype=torch.long)
            winning_cand_idx.scatter_reduce_(0, graph_to_csa[is_max], cand_idx_tensor[is_max], reduce="amin", include_self=False)

            b_bar_H = b_bar_C[winning_cand_idx]
            r_H = r_C[winning_cand_idx]
            q_val = q_C[winning_cand_idx]
            delta_H = torch.where(torch.isfinite(q_val), q_val, torch.zeros_like(q_val))

            all_invalid = ~csa_neural_valid
            if graph_neural_valid is not None and all_invalid.any():
                b_max = torch.full((num_csas,), float("-inf"), device=device, dtype=b_bar_C.dtype)
                b_max.scatter_reduce_(0, graph_to_csa, b_bar_C, reduce="amax", include_self=False)
                is_b_max = (b_bar_C == b_max[graph_to_csa])
                inv_win_idx = torch.zeros(num_csas, device=device, dtype=torch.long)
                inv_win_idx.scatter_reduce_(0, graph_to_csa[is_b_max], cand_idx_tensor[is_b_max], reduce="amin", include_self=False)

                winning_cand_idx = torch.where(all_invalid, inv_win_idx, winning_cand_idx)
                b_bar_H = torch.where(all_invalid, b_bar_C[inv_win_idx], b_bar_H)
                r_H = torch.where(all_invalid, torch.zeros_like(r_H), r_H)
                delta_H = torch.where(all_invalid, torch.zeros_like(delta_H), delta_H)

            if mode == "hardmax":
                S_H = torch.where(all_invalid, b_bar_H, s_max) if (graph_neural_valid is not None and all_invalid.any()) else s_max
            elif mode == "logmeanexp":
                x = s_C / active_tau
                m = torch.full((num_csas,), float("-inf"), device=device, dtype=s_C.dtype)
                m.scatter_reduce_(0, graph_to_csa, x, reduce="amax", include_self=False)
                ones = torch.ones_like(x)
                counts = torch.zeros(num_csas, device=device, dtype=s_C.dtype)
                counts.scatter_reduce_(0, graph_to_csa, ones, reduce="sum", include_self=False)
                e = torch.exp(x - m[graph_to_csa])
                sum_e = torch.zeros(num_csas, device=device, dtype=s_C.dtype)
                sum_e.scatter_reduce_(0, graph_to_csa, e, reduce="sum", include_self=False)
                valid = counts > 0
                S_H = torch.full((num_csas,), float("-inf"), device=device, dtype=s_C.dtype)
                S_H[valid] = active_tau * (m[valid] + torch.log(sum_e[valid]) - torch.log(counts[valid]))
                if graph_neural_valid is not None and all_invalid.any():
                    S_H[all_invalid] = b_bar_H[all_invalid]
            elif mode == "baseline_relative_logmeanexp":
                b_max = torch.full((num_csas,), float("-inf"), device=device, dtype=b_bar_C.dtype)
                b_max.scatter_reduce_(0, graph_to_csa, b_bar_C, reduce="amax", include_self=False)

                xs = s_C / active_tau
                ms = torch.full((num_csas,), float("-inf"), device=device, dtype=s_C.dtype)
                ms.scatter_reduce_(0, graph_to_csa, xs, reduce="amax", include_self=False)
                es = torch.exp(xs - ms[graph_to_csa])
                sum_es = torch.zeros(num_csas, device=device, dtype=s_C.dtype)
                sum_es.scatter_reduce_(0, graph_to_csa, es, reduce="sum", include_self=False)
                lse_s = ms + torch.log(sum_es)

                xb = b_bar_C / active_tau
                mb = torch.full((num_csas,), float("-inf"), device=device, dtype=b_bar_C.dtype)
                mb.scatter_reduce_(0, graph_to_csa, xb, reduce="amax", include_self=False)
                eb = torch.exp(xb - mb[graph_to_csa])
                sum_eb = torch.zeros(num_csas, device=device, dtype=b_bar_C.dtype)
                sum_eb.scatter_reduce_(0, graph_to_csa, eb, reduce="sum", include_self=False)
                lse_b = mb + torch.log(sum_eb)

                counts = torch.zeros(num_csas, device=device, dtype=s_C.dtype)
                counts.scatter_reduce_(0, graph_to_csa, torch.ones_like(s_C), reduce="sum", include_self=False)
                valid = counts > 0
                S_H = torch.full((num_csas,), float("-inf"), device=device, dtype=s_C.dtype)
                S_H[valid] = b_max[valid] + active_tau * (lse_s[valid] - lse_b[valid])
                if graph_neural_valid is not None and all_invalid.any():
                    S_H[all_invalid] = b_bar_H[all_invalid]

            win_indices_list = winning_cand_idx.tolist()
            winning_cand_uid = [candidate_uids[i] for i in win_indices_list]

            if return_valid:
                return S_H, b_bar_H, r_H, delta_H, winning_cand_idx, winning_cand_uid, csa_neural_valid
            return S_H, b_bar_H, r_H, delta_H, winning_cand_idx, winning_cand_uid

        S_H = torch.full((num_csas,), float("-inf"), device=device, dtype=s_C.dtype)
        b_bar_H = torch.zeros(num_csas, device=device, dtype=b_bar_C.dtype)
        r_H = torch.zeros(num_csas, device=device, dtype=r_C.dtype)
        delta_H = torch.zeros(num_csas, device=device, dtype=q_C.dtype)
        winning_cand_idx = torch.zeros(num_csas, device=device, dtype=torch.long)
        winning_cand_uid = [""] * num_csas
        tied_cand_uids: list[list[str]] = [[] for _ in range(num_csas)]
        csa_neural_valid = torch.zeros(num_csas, device=device, dtype=torch.bool)

        for csa_id in range(num_csas):
            mask = (graph_to_csa == csa_id)
            if not mask.any():
                continue

            cand_indices = torch.nonzero(mask, as_tuple=False).squeeze(-1)
            if graph_neural_valid is not None:
                valid_mask = mask & graph_neural_valid
            else:
                valid_mask = mask

            if not valid_mask.any():
                # All candidates invalid in this CSA: pure baseline fallback
                csa_neural_valid[csa_id] = False
                best_cand_idx = cand_indices[torch.argmax(b_bar_C[cand_indices])]
                winning_cand_idx[csa_id] = best_cand_idx
                winning_cand_uid[csa_id] = candidate_uids[int(best_cand_idx)]
                b_bar_H[csa_id] = b_bar_C[best_cand_idx]
                r_H[csa_id] = 0.0
                delta_H[csa_id] = 0.0
                S_H[csa_id] = b_bar_C[best_cand_idx]
                tied_cand_uids[csa_id] = [candidate_uids[int(best_cand_idx)]]
                continue

            csa_neural_valid[csa_id] = True
            # Neural invalidity suppresses only the residual. Baseline candidates
            # still participate in pooling and can legitimately win inference.
            valid_cand_indices = cand_indices
            sc_subset = s_C[valid_cand_indices]
            n_H = valid_cand_indices.numel()

            # The winner is STRICTLY argmax of candidate fused score s_C
            best_rel_idx = torch.argmax(sc_subset)
            best_cand_idx = valid_cand_indices[best_rel_idx]

            winning_cand_idx[csa_id] = best_cand_idx
            winner_uid = candidate_uids[int(best_cand_idx)]
            winning_cand_uid[csa_id] = winner_uid
            b_bar_H[csa_id] = b_bar_C[best_cand_idx]
            r_H[csa_id] = r_C[best_cand_idx]
            delta_H[csa_id] = torch.where(torch.isfinite(q_C[best_cand_idx]), q_C[best_cand_idx], q_C.new_zeros(()))

            # Compute CSA-level pooled score S_H
            if mode == "hardmax":
                pooled_score = sc_subset[best_rel_idx]
            elif mode == "logmeanexp":
                # Temperature LogMeanExp: S_H = tau * (logsumexp(s_C / tau) - log(n_H))
                # Mathematically group-size invariant!
                pooled_score = active_tau * (torch.logsumexp(sc_subset / active_tau, dim=0) - math.log(max(1, n_H)))
            elif mode == "baseline_relative_logmeanexp":
                base_subset = b_bar_C[valid_cand_indices]
                pooled_score = base_subset.max() + active_tau * (
                    torch.logsumexp(sc_subset / active_tau, dim=0)
                    - torch.logsumexp(base_subset / active_tau, dim=0)
                )
            elif mode == "baseline_relative_softmax":
                base_subset = b_bar_C[valid_cand_indices]
                correction = (torch.softmax(sc_subset / active_tau, 0) * sc_subset).sum()
                reference = (torch.softmax(base_subset / active_tau, 0) * base_subset).sum()
                pooled_score = base_subset.max() + correction - reference
            elif mode == "topk_mean":
                k = min(self.topk_k, n_H)
                topk_vals = torch.topk(sc_subset, k=k).values
                pooled_score = topk_vals.mean()
            else:
                raise ValueError(f"Unknown pooling mode: {mode}")

            S_H[csa_id] = pooled_score

            # Tie detection on candidate scores
            tied_mask = torch.isclose(sc_subset, sc_subset[best_rel_idx], atol=1e-6)
            tied_cand_uids[csa_id] = [candidate_uids[int(idx)] for idx in valid_cand_indices[tied_mask]]

            # PROVENANCE & ANTI-FRANKENSTEIN ASSERTION
            # The winning candidate's baseline, residual, and UID must be 100% self-consistent
            assert winning_cand_uid[csa_id] == candidate_uids[int(best_cand_idx)], "Winning UID provenance mismatch"
            assert torch.isclose(b_bar_H[csa_id], b_bar_C[best_cand_idx], atol=1e-5), "Winning baseline mismatch"
            assert torch.isclose(r_H[csa_id], r_C[best_cand_idx], atol=1e-5), "Winning residual mismatch"

        # Return format compatible with model forward expectations
        if return_ties and return_valid:
            return S_H, b_bar_H, r_H, delta_H, winning_cand_idx, winning_cand_uid, tied_cand_uids, csa_neural_valid
        if return_ties:
            return S_H, b_bar_H, r_H, delta_H, winning_cand_idx, winning_cand_uid, tied_cand_uids
        if return_valid:
            return S_H, b_bar_H, r_H, delta_H, winning_cand_idx, winning_cand_uid, csa_neural_valid
        return S_H, b_bar_H, r_H, delta_H, winning_cand_idx, winning_cand_uid
