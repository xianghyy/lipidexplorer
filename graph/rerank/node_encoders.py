"""Node and Edge representation encoders for candidate relation graph."""
from __future__ import annotations

import torch
import torch.nn as nn
from torch import LongTensor, Tensor

from .config import GNNConfig
from .mass_encoding import MassFourierEncoder


def map_charge_to_bucket(charge: LongTensor) -> LongTensor:
    """Map integer charges to 9 discrete buckets:
    
    0: <= -4
    1: -3
    2: -2
    3: -1
    4: 0
    5: +1
    6: +2
    7: +3
    8: >= +4
    """
    clamped = torch.clamp(charge + 4, min=0, max=8)
    return clamped.to(torch.long)


class FragmentEncoder(nn.Module):
    """Encodes theoretical fragment properties into 128D node embeddings."""

    def __init__(
        self,
        node_dim: int = 128,
        mass_n_pairs: int = 32,
        delta_n_pairs: int = 16,
        charge_dim: int = 8,
        chem_dim: int = 12,
    ) -> None:
        super().__init__()
        self.node_dim = node_dim
        self.chem_dim = chem_dim
        self.mz_fourier = MassFourierEncoder(n_pairs=mass_n_pairs, lambda_min=0.001, lambda_max=10000.0)
        self.delta_fourier = MassFourierEncoder(n_pairs=delta_n_pairs, lambda_min=0.001, lambda_max=10000.0)
        self.charge_embed = nn.Embedding(9, charge_dim)

        in_dim = self.mz_fourier.output_dim + self.delta_fourier.output_dim + charge_dim + chem_dim  # 64 + 32 + 8 + 12 = 116
        self.proj = nn.Sequential(
            nn.Linear(in_dim, node_dim),
            nn.GELU(),
            nn.LayerNorm(node_dim),
        )

    def forward(
        self,
        fragment_mz: Tensor,     # [Nf] float64
        fragment_delta: Tensor,  # [Nf] float64
        fragment_charge: LongTensor,  # [Nf] int64
        fragment_chem_attr: Tensor | None = None,  # [Nf, 12] float32
    ) -> Tensor:
        if fragment_mz.numel() == 0:
            return torch.zeros((0, self.node_dim), dtype=torch.float32, device=fragment_mz.device)

        e_mz = self.mz_fourier(fragment_mz)        # [Nf, 64]
        e_delta = self.delta_fourier(fragment_delta)  # [Nf, 32]
        c_bucket = map_charge_to_bucket(fragment_charge)
        e_charge = self.charge_embed(c_bucket)     # [Nf, 8]

        if fragment_chem_attr is not None and fragment_chem_attr.numel() > 0:
            e_chem = fragment_chem_attr.to(dtype=torch.float32, device=fragment_mz.device)
        else:
            e_chem = torch.zeros((fragment_mz.shape[0], self.chem_dim), dtype=torch.float32, device=fragment_mz.device)

        cat = torch.cat([e_mz, e_delta, e_charge, e_chem], dim=-1)  # [Nf, 116]
        return self.proj(cat)                      # [Nf, node_dim]


class ChainNodeEncoder(nn.Module):
    """Encodes lipid chain variable nodes into 128D embeddings based on chain chemistry."""

    def __init__(self, node_dim: int = 128, raw_dim: int = 10) -> None:
        super().__init__()
        self.node_dim = node_dim
        self.raw_dim = raw_dim
        self.base_token = nn.Parameter(torch.randn(node_dim) * 0.02)
        self.chain_token = self.base_token  # Backward compatibility alias

        self.chem_proj = nn.Sequential(
            nn.Linear(raw_dim, node_dim),
            nn.GELU(),
            nn.Linear(node_dim, node_dim),
            nn.LayerNorm(node_dim),
        )

    def forward(
        self,
        num_chains: int | Tensor = 0,
        device: torch.device | None = None,
        chain_features: Tensor | None = None,
    ) -> Tensor:
        """Forward pass supporting both explicit chain features and legacy count call."""
        if isinstance(num_chains, Tensor):
            chain_features = num_chains
            num_chains = 0

        if chain_features is not None and chain_features.numel() > 0:
            dev = chain_features.device
            num_c = chain_features.shape[0]
            base = self.base_token.unsqueeze(0).expand(num_c, -1).to(dev)
            chem = self.chem_proj(chain_features.to(dtype=torch.float32, device=dev))
            return base + chem
        elif num_chains > 0:
            dev = device if device is not None else self.base_token.device
            return self.base_token.unsqueeze(0).expand(num_chains, -1).to(dev)
        else:
            dev = device if device is not None else self.base_token.device
            return torch.zeros((0, self.node_dim), dtype=torch.float32, device=dev)


class EdgeEncoders(nn.Module):
    """Relation-specific encoders mapping raw edge features to unified 32D embeddings."""

    def __init__(self, edge_dim: int = 32, match_raw_dim: int = 6) -> None:
        super().__init__()
        self.edge_dim = edge_dim
        self.match_raw_dim = match_raw_dim

        # MATCH raw: 6D physical features [signed_ppm/tol, abs_ppm/tol, log_rel_int, rel_int, tic_frac, is_base]
        self.match_encoder = nn.Sequential(
            nn.Linear(match_raw_dim, edge_dim),
            nn.GELU(),
            nn.Linear(edge_dim, edge_dim),
        )

        # RULE_PARENT raw: 32D Fourier
        self.parent_encoder = nn.Sequential(
            nn.Linear(32, edge_dim),
            nn.GELU(),
            nn.Linear(edge_dim, edge_dim),
        )

        # USES_CHAIN raw: 2D dependency flags
        self.chain_encoder = nn.Sequential(
            nn.Linear(2, edge_dim),
            nn.GELU(),
            nn.Linear(edge_dim, edge_dim),
        )

    def encode_edges(
        self,
        raw_match: Tensor,   # [Em, 6] (or [Em, 3]/[Em, 2] for backward compatibility)
        raw_parent: Tensor,  # [Ep, 32]
        raw_chain: Tensor,   # [Ec, 2]
        edge_type: LongTensor,
        edge_attr_idx: LongTensor,
    ) -> Tensor:
        """Encode all edges in the batch to unified [E, edge_dim] representations."""
        E = edge_type.numel()
        if E == 0:
            return torch.zeros((0, self.edge_dim), dtype=torch.float32, device=edge_type.device)

        # Backward compatibility: if raw_match has < 6 dims, pad with zeros; if > 6, slice
        if raw_match.numel() > 0:
            if raw_match.shape[-1] < self.match_raw_dim:
                pad = torch.zeros((*raw_match.shape[:-1], self.match_raw_dim - raw_match.shape[-1]), dtype=raw_match.dtype, device=raw_match.device)
                raw_match = torch.cat([raw_match, pad], dim=-1)
            elif raw_match.shape[-1] > self.match_raw_dim:
                raw_match = raw_match[..., :self.match_raw_dim]

        # Encode type-specific pools
        m_emb = self.match_encoder(raw_match) if raw_match.numel() > 0 else torch.zeros((0, self.edge_dim), device=edge_type.device)
        p_emb = self.parent_encoder(raw_parent) if raw_parent.numel() > 0 else torch.zeros((0, self.edge_dim), device=edge_type.device)
        c_emb = self.chain_encoder(raw_chain) if raw_chain.numel() > 0 else torch.zeros((0, self.edge_dim), device=edge_type.device)

        target_dtype = m_emb.dtype if m_emb.numel() > 0 else (p_emb.dtype if p_emb.numel() > 0 else (c_emb.dtype if c_emb.numel() > 0 else torch.float32))
        out_emb = torch.empty((E, self.edge_dim), dtype=target_dtype, device=edge_type.device)

        # MATCH (0) and REV_MATCH (1)
        match_mask = (edge_type == 0) | (edge_type == 1)
        if match_mask.any() and m_emb.numel() > 0:
            out_emb[match_mask] = m_emb[edge_attr_idx[match_mask]].to(target_dtype)

        # RULE_PARENT (2) and REV_RULE_PARENT (3)
        parent_mask = (edge_type == 2) | (edge_type == 3)
        if parent_mask.any() and p_emb.numel() > 0:
            out_emb[parent_mask] = p_emb[edge_attr_idx[parent_mask]].to(target_dtype)

        # USES_CHAIN (4) and REV_USES_CHAIN (5)
        chain_mask = (edge_type == 4) | (edge_type == 5)
        if chain_mask.any() and c_emb.numel() > 0:
            out_emb[chain_mask] = c_emb[edge_attr_idx[chain_mask]].to(target_dtype)

        return out_emb
