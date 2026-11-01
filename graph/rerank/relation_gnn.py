"""Spectrum-conditioned 3-layer Relation Graph Neural Network."""
from __future__ import annotations

import math
import torch
import torch.nn as nn
from torch import LongTensor, Tensor

from .config import GNNConfig
from .node_encoders import EdgeEncoders


def scatter_softmax(logits: Tensor, dst: LongTensor, num_nodes: int) -> Tensor:
    """Joint softmax across all incoming edges for each target node.
    
    Args:
        logits: [E, heads]
        dst: [E] target node indices in 0..num_nodes-1
        num_nodes: total number of target nodes
    """
    if logits.numel() == 0:
        return logits

    H = logits.shape[-1]
    # Find max per target node
    max_logits = torch.full((num_nodes, H), float("-inf"), device=logits.device, dtype=logits.dtype)
    max_logits.scatter_reduce_(0, dst.unsqueeze(-1).expand(-1, H), logits, reduce="amax", include_self=True)
    # If a node had no incoming edges, its max is -inf; clamp to 0
    max_logits = torch.where(torch.isneginf(max_logits), torch.zeros_like(max_logits), max_logits)

    max_per_edge = max_logits[dst]
    exp_logits = torch.exp(logits - max_per_edge)

    sum_exp = torch.zeros((num_nodes, H), device=logits.device, dtype=logits.dtype)
    sum_exp.scatter_add_(0, dst.unsqueeze(-1).expand(-1, H), exp_logits)
    sum_per_edge = sum_exp[dst] + 1e-12

    return exp_logits / sum_per_edge


class FiLMBlock(nn.Module):
    """Spectrum-conditioned Feature-wise Linear Modulation for node type t and layer l."""

    def __init__(self, d_model: int = 128) -> None:
        super().__init__()
        self.d_model = d_model
        self.mlp = nn.Sequential(
            nn.Linear(d_model, d_model),
            nn.GELU(),
            nn.Linear(d_model, 2 * d_model),
        )
        # Zero-initialize final linear layer
        nn.init.zeros_(self.mlp[2].weight)
        nn.init.zeros_(self.mlp[2].bias)

    def forward(self, h: Tensor, zS: Tensor, node_graph_idx: LongTensor) -> Tensor:
        """Apply FiLM conditioning.
        
        Args:
            h: [N, d_model] normalized node representations
            zS: [G, d_model] spectrum global representations
            node_graph_idx: [N] in 0..G-1
        """
        if h.numel() == 0:
            return h

        z_per_node = zS[node_graph_idx]  # [N, d_model]
        params = self.mlp(z_per_node)    # [N, 2 * d_model]
        gamma, beta = params.chunk(2, dim=-1)

        # Scale by 0.1 * tanh as specified in Section 19.3
        gamma_scaled = 0.1 * torch.tanh(gamma)
        beta_scaled = 0.1 * torch.tanh(beta)

        return (1.0 + gamma_scaled) * h + beta_scaled


class RelationAttentionLayer(nn.Module):
    """Single layer of Spectrum-conditioned Relation Attention with Pre-LN and FFN."""

    def __init__(self, cfg: GNNConfig | None = None) -> None:
        super().__init__()
        if cfg is None:
            cfg = GNNConfig()
        d_model = cfg.node_dim
        self.d_model = d_model
        self.num_heads = cfg.num_heads
        self.head_dim = d_model // cfg.num_heads  # 32
        self.scale = 1.0 / math.sqrt(self.head_dim)

        # 1. Type-specific LayerNorm for P(0), F(1), R(2)
        self.ln_p = nn.LayerNorm(d_model)
        self.ln_f = nn.LayerNorm(d_model)
        self.ln_r = nn.LayerNorm(d_model)

        # 2. Type-specific FiLM blocks
        self.film_p = FiLMBlock(d_model)
        self.film_f = FiLMBlock(d_model)
        self.film_r = FiLMBlock(d_model)

        # 3. Shared Q, K, V projections
        self.w_q = nn.Linear(d_model, d_model)
        self.w_k = nn.Linear(d_model, d_model)
        self.w_v = nn.Linear(d_model, d_model)

        # 4. Relation embeddings (6 relations)
        self.rel_k = nn.Parameter(torch.randn(6, self.num_heads, self.head_dim) * 0.02)
        self.rel_v = nn.Parameter(torch.randn(6, self.num_heads, self.head_dim) * 0.02)

        # 5. Relation-specific edge projection (32D edge embedding -> [num_heads, head_dim] = 128D)
        # Each relation has its own edge projection for K and V
        self.w_ek = nn.ModuleList([nn.Linear(cfg.edge_dim, d_model) for _ in range(6)])
        self.w_ev = nn.ModuleList([nn.Linear(cfg.edge_dim, d_model) for _ in range(6)])

        # 6. Type-specific output projection
        self.w_o = nn.Linear(d_model, d_model)
        self.dropout_att = nn.Dropout(cfg.dropout)

        # 7. Post-attention Pre-LN FFN
        self.ln_ffn = nn.LayerNorm(d_model)
        self.ffn = nn.Sequential(
            nn.Linear(d_model, 256),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(256, d_model),
            nn.Dropout(cfg.dropout),
        )

    def forward(
        self,
        h: Tensor,                  # [N, d_model]
        node_type: LongTensor,      # [N] 0=P, 1=F, 2=R
        node_graph_idx: LongTensor, # [N]
        edge_src: LongTensor,       # [E]
        edge_dst: LongTensor,       # [E]
        edge_type: LongTensor,      # [E] 0..5
        edge_emb: Tensor,           # [E, edge_dim]
        zS: Tensor,                 # [G, d_model]
    ) -> Tensor:
        N = h.shape[0]
        if N == 0:
            return h

        # 1. Type-specific LN + FiLM
        h_tilde = torch.empty_like(h)
        p_mask = node_type == 0
        f_mask = node_type == 1
        r_mask = node_type == 2

        if p_mask.any():
            h_p = self.film_p(self.ln_p(h[p_mask]), zS, node_graph_idx[p_mask])
            h_tilde[p_mask] = h_p
        if f_mask.any():
            h_f = self.film_f(self.ln_f(h[f_mask]), zS, node_graph_idx[f_mask])
            h_tilde[f_mask] = h_f
        if r_mask.any():
            h_r = self.film_r(self.ln_r(h[r_mask]), zS, node_graph_idx[r_mask])
            h_tilde[r_mask] = h_r

        # 2. Compute Q, K, V
        E = edge_src.numel()
        if E == 0:
            # No edges: message is 0, residual and FFN only
            h_att = h
            h_out = h_att + self.ffn(self.ln_ffn(h_att))
            return h_out

        q = self.w_q(h_tilde).view(N, self.num_heads, self.head_dim)
        k = self.w_k(h_tilde).view(N, self.num_heads, self.head_dim)
        v = self.w_v(h_tilde).view(N, self.num_heads, self.head_dim)

        q_dst = q[edge_dst]  # [E, heads, head_dim]
        k_src = k[edge_src]  # [E, heads, head_dim]
        v_src = v[edge_src]  # [E, heads, head_dim]

        # Add relation embeddings
        r_k = self.rel_k[edge_type]  # [E, heads, head_dim]
        r_v = self.rel_v[edge_type]  # [E, heads, head_dim]

        # Add edge projections per relation
        ek_all = torch.empty((E, self.d_model), device=h.device, dtype=edge_emb.dtype)
        ev_all = torch.empty((E, self.d_model), device=h.device, dtype=edge_emb.dtype)
        for r_idx in range(6):
            r_mask_edge = edge_type == r_idx
            if r_mask_edge.any():
                ek_all[r_mask_edge] = self.w_ek[r_idx](edge_emb[r_mask_edge])
                ev_all[r_mask_edge] = self.w_ev[r_idx](edge_emb[r_mask_edge])

        ek_proj = ek_all.view(E, self.num_heads, self.head_dim)
        ev_proj = ev_all.view(E, self.num_heads, self.head_dim)

        k_full = k_src + r_k + ek_proj
        v_full = v_src + r_v + ev_proj

        # Logit: (q_v^T k_{u,r}) / sqrt(head_dim)
        logits = (q_dst * k_full).sum(dim=-1) * self.scale  # [E, heads]

        # Joint softmax across all incoming edges for each target node
        attn = scatter_softmax(logits, edge_dst, N)  # [E, heads]

        # Weighted message
        msg_e = attn.unsqueeze(-1) * v_full  # [E, heads, head_dim]
        msg_e_flat = msg_e.view(E, self.d_model)

        # Scatter sum to destination nodes
        m_v = torch.zeros((N, self.d_model), device=h.device, dtype=h.dtype)
        m_v.scatter_add_(0, edge_dst.unsqueeze(-1).expand(-1, self.d_model), msg_e_flat)

        # Output projection and residual
        h_att = h + self.dropout_att(self.w_o(m_v))

        # FFN block with residual
        h_out = h_att + self.ffn(self.ln_ffn(h_att))
        return h_out


class RelationGNN(nn.Module):
    """3-layer Spectrum-conditioned Relation GNN for candidate relation graphs."""

    def __init__(self, cfg: GNNConfig | None = None) -> None:
        super().__init__()
        if cfg is None:
            cfg = GNNConfig()
        self.cfg = cfg
        self.num_layers = cfg.num_layers

        self.layers = nn.ModuleList([
            RelationAttentionLayer(cfg) for _ in range(cfg.num_layers)
        ])

    def forward(
        self,
        h0: Tensor,                 # [N, 128]
        node_type: LongTensor,      # [N]
        node_graph_idx: LongTensor, # [N]
        edge_src: LongTensor,       # [E]
        edge_dst: LongTensor,       # [E]
        edge_type: LongTensor,      # [E]
        edge_emb: Tensor,           # [E, 32]
        zS: Tensor,                 # [G, 128]
    ) -> Tensor:
        h = h0
        for layer in self.layers:
            h = layer(
                h=h,
                node_type=node_type,
                node_graph_idx=node_graph_idx,
                edge_src=edge_src,
                edge_dst=edge_dst,
                edge_type=edge_type,
                edge_emb=edge_emb,
                zS=zS,
            )
        return h

