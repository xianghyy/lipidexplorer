"""Ablation experiment suite for Candidate Relation Reranker (Step 14, Sections 36-37)."""
from __future__ import annotations

import copy
import random
from dataclasses import dataclass
from typing import Any, Sequence

import torch
import torch.nn as nn
from torch import LongTensor, Tensor

from .config import GNNConfig, RerankConfig
from .graph import (
    REL_MATCH,
    REL_REV_MATCH,
    REL_RULE_PARENT,
    REL_REV_RULE_PARENT,
    REL_USES_CHAIN,
    REL_REV_USES_CHAIN,
    CandidateGraphBatch,
    CandidateLocalGraph,
)
from .model import CandidateRelationReranker, RerankForwardOutput
from .pool_and_fuse import CSAPoolingDispatcher


@dataclass
class AblationConfig:
    """Configuration for ablation variants A0 - A11."""

    variant: str = "A5"  # A0, A1, A2, A3, A4, A5, A6, A8, A9, A10, A11
    softmax_tau: float = 0.5
    shuffle_seed: int = 42


def apply_graph_ablation(
    graph: CandidateLocalGraph,
    variant: str,
    rng: random.Random | None = None,
) -> CandidateLocalGraph:
    """Apply edge-level ablation or shuffle perturbation to a CandidateLocalGraph."""
    if variant in ("A5", "A6", "A8", "A11", "A0"):
        return graph

    if rng is None:
        rng = random.Random(42)

    g = copy.copy(graph)

    if variant == "A1":
        # Spectrum + Fragment compatibility only: remove RULE_PARENT and USES_CHAIN
        g.parent_src_f = torch.zeros(0, dtype=torch.long)
        g.parent_dst_f = torch.zeros(0, dtype=torch.long)
        g.parent_attr = torch.zeros((0, 32), dtype=torch.float32)
        g.chain_src_f = torch.zeros(0, dtype=torch.long)
        g.chain_dst_r = torch.zeros(0, dtype=torch.long)
        g.chain_attr = torch.zeros((0, 2), dtype=torch.float32)
        g.num_chains = 0
        g.chain_chem_attr = torch.zeros((0, g.chain_chem_attr.shape[-1]), dtype=torch.float32)
        g.chain_names = []

    elif variant == "A2":
        # Full minus MATCH
        g.match_src_p = torch.zeros(0, dtype=torch.long)
        g.match_dst_f = torch.zeros(0, dtype=torch.long)
        g.match_attr = torch.zeros((0, 2), dtype=torch.float32)
        g.num_peaks = 0
        g.peak_raw_indices = torch.zeros(0, dtype=torch.long)

    elif variant == "A3":
        # Full minus RULE_PARENT
        g.parent_src_f = torch.zeros(0, dtype=torch.long)
        g.parent_dst_f = torch.zeros(0, dtype=torch.long)
        g.parent_attr = torch.zeros((0, 32), dtype=torch.float32)

    elif variant == "A4":
        # Full minus USES_CHAIN
        g.chain_src_f = torch.zeros(0, dtype=torch.long)
        g.chain_dst_r = torch.zeros(0, dtype=torch.long)
        g.chain_attr = torch.zeros((0, 2), dtype=torch.float32)
        g.num_chains = 0
        g.chain_chem_attr = torch.zeros((0, g.chain_chem_attr.shape[-1]), dtype=torch.float32)
        g.chain_names = []

    elif variant == "A9":
        # Shuffled RULE_PARENT within candidate
        E_p = g.parent_src_f.numel()
        if E_p > 0 and g.num_fragments > 1:
            # Randomly permute child destinations within candidate fragments
            shuffled_dst = [rng.randint(0, g.num_fragments - 1) for _ in range(E_p)]
            g.parent_dst_f = torch.tensor(shuffled_dst, dtype=torch.long)

    elif variant == "A10":
        # Shuffled USES_CHAIN within candidate
        E_c = g.chain_src_f.numel()
        if E_c > 0 and g.num_chains > 0:
            shuffled_dst = [rng.randint(0, g.num_chains - 1) for _ in range(E_c)]
            g.chain_dst_r = torch.tensor(shuffled_dst, dtype=torch.long)

    return g


class AblationReranker(nn.Module):
    """Wrapper model executing ablation variants A0 - A11."""

    def __init__(self, cfg: RerankConfig | None = None, ablation_cfg: AblationConfig | None = None) -> None:
        super().__init__()
        if cfg is None:
            cfg = RerankConfig()
        if ablation_cfg is None:
            ablation_cfg = AblationConfig()

        self.ablation_cfg = ablation_cfg
        variant = ablation_cfg.variant

        # Adjust GNN config if A6 (2 layers)
        model_cfg = copy.deepcopy(cfg)
        if variant == "A6":
            model_cfg.gnn.num_layers = 2

        self.base_model = CandidateRelationReranker(model_cfg)

        # A8: Softmax weighted pooling
        if variant == "A8":
            self.base_model.csa_pool = CSAPoolingDispatcher(
                train_mode="baseline_relative_softmax", eval_mode="baseline_relative_softmax",
                tau=ablation_cfg.softmax_tau,
            )

    def forward(
        self,
        precursor_mz: Tensor,
        polarity: Tensor,
        peak_mz: Tensor,
        peak_intensity: Tensor,
        peak_mask: Tensor,
        graph_batch: CandidateGraphBatch,
        csa_baseline_scores: Tensor,
    ) -> RerankForwardOutput:
        variant = self.ablation_cfg.variant

        # A0: Rulelib baseline only
        if variant == "A0":
            b_bar = csa_baseline_scores / self.base_model.cfg.pooling_fusion.baseline_scale
            r_zero = torch.zeros_like(b_bar)
            return RerankForwardOutput(
                zS=torch.zeros((precursor_mz.shape[0], 128), device=precursor_mz.device),
                q_C=torch.zeros(graph_batch.num_graphs, device=precursor_mz.device),
                delta_H=torch.zeros_like(b_bar),
                b_bar_H=b_bar,
                r_H=r_zero,
                s_H=b_bar,
                csa_keys=graph_batch.csa_keys,
                winning_cand_idx=torch.zeros(len(graph_batch.csa_keys), dtype=torch.long, device=precursor_mz.device),
                winning_cand_uid=["" for _ in graph_batch.csa_keys],
            )

        out = self.base_model(
            precursor_mz=precursor_mz,
            polarity=polarity,
            peak_mz=peak_mz,
            peak_intensity=peak_intensity,
            peak_mask=peak_mask,
            graph_batch=graph_batch,
            csa_baseline_scores=csa_baseline_scores,
        )

        # A11: No Rulelib late fusion (s_H = r_H purely)
        if variant == "A11":
            out.s_H = out.r_H
            out.b_bar_H = torch.zeros_like(out.b_bar_H)

        return out
