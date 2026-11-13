"""Full Candidate Relation Reranker Model assembling Spectrum, GNN, Pooling, and Late Fusion."""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Any, Sequence

import torch
import torch.nn as nn
from torch import BoolTensor, LongTensor, Tensor

from .config import RerankConfig
from .graph import CandidateGraphBatch
from .node_encoders import ChainNodeEncoder, EdgeEncoders, FragmentEncoder
from .pool_and_fuse import (
    BoundedResidualLateFusion,
    CandidateCompatibilityHead,
    CandidateLevelResidualFusion,
    CSAPoolingDispatcher,
    FragmentAttentionPooling,
    HardMaxCSAPooling,
    UnexplainedSpectrumPool,
)
from .relation_gnn import RelationGNN
from .spectrum_encoder import NativeSpectrumEncoder, SpectrumEncoderOutput
from .mass_encoding import MassFourierEncoder

# One-shot guard so the shadowed-baseline warning is emitted once per process.
_WARNED_SHADOWED_CSA_BASELINE = [False]


@dataclass
class RerankForwardOutput:
    """End-to-end forward outputs for a spectrum and its candidate graphs."""

    zS: Tensor                    # [B, 128]
    q_C: Tensor                   # [G]
    delta_H: Tensor               # [num_csas]
    b_bar_H: Tensor               # [num_csas]
    r_H: Tensor                   # [num_csas]
    s_H: Tensor                   # [num_csas]
    csa_keys: list[tuple[str, str, str]]
    winning_cand_idx: LongTensor  # [num_csas]
    winning_cand_uid: list[str]   # [num_csas]
    csa_neural_valid: BoolTensor | None = None  # [num_csas]
    s_C: Tensor | None = None                   # [G] candidate-level fused score
    r_C: Tensor | None = None                   # [G] candidate-level neural residual
    b_bar_C: Tensor | None = None               # [G] candidate-level scaled baseline score
    z_unexp: Tensor | None = None               # [G, 128] candidate unexplained context vector
    unexp_stats: Tensor | None = None           # [G, 3] candidate unexplained scalar metrics
    candidate_neural_valid: BoolTensor | None = None


class CandidateRelationReranker(nn.Module):
    """Rule-guided, Candidate-local, Relation-aware CSA Reranking Model."""

    def __init__(self, cfg: RerankConfig | None = None) -> None:
        super().__init__()
        if cfg is None:
            cfg = RerankConfig()
        self.cfg = cfg
        d_model = cfg.spectrum_encoder.d_model
        allowed = {"full", "typed_pool", "spectrum_candidate", "no_parent", "no_chain", "no_unexplained", "no_chemistry", "shuffled_parent"}
        if cfg.gnn.variant not in allowed:
            raise ValueError(f"Unsupported architecture variant: {cfg.gnn.variant}")
        if cfg.gnn.chain_raw_dim != 10 or cfg.gnn.frag_chem_dim != 12:
            raise ValueError("V4 evidence requires 10 chain and 12 fragment features")
        if cfg.gnn.node_dim != d_model:
            raise ValueError("Spectrum and graph node dimensions must agree")
        if (cfg.gnn.parent_diff_n_pairs, cfg.gnn.parent_diff_lambda_min, cfg.gnn.parent_diff_lambda_max) != (16,0.001,2000.0):
            raise ValueError("Parent edge encoder requires the documented 16-pair 0.001..2000 Da basis")

        # 1. Native Spectrum Encoder
        self.spectrum_encoder = NativeSpectrumEncoder(cfg.spectrum_encoder)

        # 2. Node & Edge Encoders (V3 with chemical features)
        self.frag_encoder = FragmentEncoder(
            node_dim=d_model,
            mass_n_pairs=cfg.spectrum_encoder.mass_n_pairs,
            delta_n_pairs=cfg.spectrum_encoder.delta_n_pairs,
            charge_dim=cfg.gnn.charge_dim,
            chem_dim=getattr(cfg.gnn, "frag_chem_dim", 12),
        )
        self.use_ontology_embedding = getattr(cfg.pooling_fusion, "use_ontology_embedding", False)
        if self.use_ontology_embedding:
            self.candidate_token_maps = {k:{value:i+1 for i,value in enumerate(cfg.candidate_vocabulary[k])}
                                         for k in ("class","subclass","adduct")}
            self.candidate_embeddings = nn.ModuleDict({
                k:nn.Embedding(len(cfg.candidate_vocabulary[k])+1,16)
                for k in ("class","subclass","adduct")
            })
            self.candidate_projection = nn.Sequential(nn.Linear(48,d_model),nn.LayerNorm(d_model))
        else:
            self.candidate_token_maps = None
            self.candidate_embeddings = None
            self.candidate_projection = None
        self.chain_encoder = ChainNodeEncoder(
            node_dim=d_model,
            raw_dim=cfg.gnn.chain_raw_dim,
        )
        self.edge_encoders = EdgeEncoders(edge_dim=cfg.gnn.edge_dim)

        # 3. 3-layer Relation GNN
        self.relation_gnn = RelationGNN(cfg.gnn)

        # 4. Pooling & Compatibility Head (V3 with unexplained spectrum context)
        self.fragment_pool = FragmentAttentionPooling(d_model=d_model)
        self.unexplained_pool = UnexplainedSpectrumPool(d_model=d_model)
        self.candidate_head = CandidateCompatibilityHead(
            d_model=d_model,
            dropout=cfg.pooling_fusion.pool_dropout,
            use_unexplained=True,
        )
        self.use_evidence_mlp = getattr(cfg.pooling_fusion, "use_evidence_mlp", True)
        if self.use_evidence_mlp:
            self.evidence_mlp = nn.Sequential(
                nn.Linear(6, 64),
                nn.GELU(),
                nn.Dropout(cfg.gnn.dropout),
                nn.Linear(64, 1),
            )
            nn.init.zeros_(self.evidence_mlp[3].weight)
            nn.init.zeros_(self.evidence_mlp[3].bias)
        else:
            self.evidence_mlp = None

        # 5. Candidate-Level Fusion & CSA Pooling (V3)
        self.candidate_fusion = CandidateLevelResidualFusion(
            a_max=cfg.pooling_fusion.max_residual_bound,
            baseline_scale=cfg.pooling_fusion.baseline_scale,
            d_model=d_model,
            use_adaptive_calibration=True,
            fusion_head=getattr(cfg.pooling_fusion, "fusion_head", "residual"),
        )
        self.csa_pool = CSAPoolingDispatcher(
            train_mode=cfg.pooling_fusion.train_pool_mode,
            eval_mode=cfg.pooling_fusion.eval_pool_mode,
            tau=cfg.pooling_fusion.tau,
            topk_k=cfg.pooling_fusion.topk_k,
        )
        # Backward compatibility alias
        self.late_fusion = self.candidate_fusion

    @property
    def baseline_scale(self) -> float:
        """Get baseline scale for candidate-level residual fusion."""
        return getattr(self.candidate_fusion, "baseline_scale", 1.0)

    def set_baseline_scale(self, scale: float) -> None:
        """Set baseline scale for candidate-level residual fusion."""
        self.candidate_fusion.set_baseline_scale(scale)

    def set_temperature(self, tau: float) -> None:
        """Set temperature for LogMeanExp pooling during training."""
        self.csa_pool.set_temperature(tau)

    @staticmethod
    def build_unexplained_peak_mask(
        graph_batch: CandidateGraphBatch,
        peak_mask: Tensor,
        max_peaks: int,
    ) -> Tensor:
        """Construct [G, N] boolean mask indicating unexplained physical peaks per candidate."""
        G = graph_batch.num_graphs
        unexp_mask = peak_mask[graph_batch.graph_to_spectrum].clone()  # [G, N]

        # Vectorized unexplained mask: eliminates 70,000+ Python loop GPU assignments
        if graph_batch.peak_node_idx.numel() > 0 and graph_batch.peak_global_peak_idx.numel() > 0:
            p_graph_indices = graph_batch.node_graph_index[graph_batch.peak_node_idx]
            raw_indices = graph_batch.peak_global_peak_idx % max_peaks
            valid_p = (raw_indices >= 0) & (raw_indices < max_peaks)
            if valid_p.any():
                unexp_mask[p_graph_indices[valid_p], raw_indices[valid_p]] = False
        else:
            matched_indices = getattr(graph_batch, "cand_matched_peak_indices", None)
            if matched_indices and len(matched_indices) == G:
                pairs = [(g, p) for g, plist in enumerate(matched_indices) for p in plist if 0 <= p < max_peaks]
                if pairs:
                    g_idx = torch.tensor([p[0] for p in pairs], device=unexp_mask.device, dtype=torch.long)
                    p_idx = torch.tensor([p[1] for p in pairs], device=unexp_mask.device, dtype=torch.long)
                    unexp_mask[g_idx, p_idx] = False

        return unexp_mask

    def forward(
        self,
        # Spectrum inputs
        precursor_mz: Tensor,        # [B]
        polarity: Tensor,            # [B]
        peak_mz: Tensor,             # [B, N]
        peak_intensity: Tensor,      # [B, N]
        peak_mask: BoolTensor,       # [B, N]
        # Candidate graph batch
        graph_batch: CandidateGraphBatch,
        csa_baseline_scores: Tensor, # [num_csas]
        # Optional V3 overrides:
        cand_baseline_scores: Tensor | None = None, # [G]
        pool_mode: str | None = None,
        tau: float | None = None,
    ) -> RerankForwardOutput:
        device = precursor_mz.device
        G = graph_batch.num_graphs

        # ------------------------------------------------------------------
        # 1. Spectrum Encoding (once per spectrum)
        # ------------------------------------------------------------------
        spec_out = self.spectrum_encoder(
            precursor_mz=precursor_mz,
            polarity=polarity,
            peak_mz=peak_mz,
            peak_intensity=peak_intensity,
            peak_mask=peak_mask,
        )
        zS = spec_out.zS           # [B, 128]
        Hpeak = spec_out.Hpeak     # [B, N, 128]

        # Flatten Hpeak across batch: [B * N, 128]
        B, N, D = Hpeak.shape
        Hpeak_flat = Hpeak.reshape(B * N, D)

        # ------------------------------------------------------------------
        # 2. Node representations initialization (V3 with chemical features)
        # ------------------------------------------------------------------
        # P nodes: indexed from Hpeak_flat with gradient preservation!
        if graph_batch.peak_global_peak_idx.numel() > 0:
            P0 = Hpeak_flat[graph_batch.peak_global_peak_idx]  # [Np, 128]
        else:
            P0 = torch.zeros((0, D), device=device, dtype=torch.float32)

        # F nodes: encoded theoretical fragments with chemical semantics
        F0 = self.frag_encoder(
            fragment_mz=graph_batch.frag_mz,
            fragment_delta=graph_batch.frag_delta,
            fragment_charge=graph_batch.frag_charge,
            fragment_chem_attr=(torch.zeros_like(graph_batch.frag_chem_attr)
                                if self.cfg.gnn.variant == "no_chemistry" else graph_batch.frag_chem_attr),
        )  # [Nf, 128]

        # R nodes: chemical chain representation
        num_chains = graph_batch.chain_node_idx.numel()
        R0 = self.chain_encoder(
            num_chains=num_chains,
            device=device,
            chain_features=(torch.zeros_like(graph_batch.chain_chem_attr)
                            if self.cfg.gnn.variant == "no_chemistry" else graph_batch.chain_chem_attr),
        )  # [Nr, 128]

        # Combine into unified flat node tensor: [N_total, 128]
        # Note: In collate, node ordering was: P nodes, F nodes, R nodes
        target_dtype = P0.dtype if graph_batch.peak_node_idx.numel() > 0 else torch.float32
        node_x = torch.empty((graph_batch.num_nodes, D), device=device, dtype=target_dtype)
        if graph_batch.peak_node_idx.numel() > 0:
            node_x[graph_batch.peak_node_idx] = P0
        if graph_batch.frag_node_idx.numel() > 0:
            node_x[graph_batch.frag_node_idx] = F0
        if graph_batch.chain_node_idx.numel() > 0:
            node_x[graph_batch.chain_node_idx] = R0

        edge_src, edge_dst = graph_batch.edge_src, graph_batch.edge_dst
        parent_attr = graph_batch.edge_raw_parent_attr
        if self.cfg.gnn.variant == "shuffled_parent":
            edge_src, edge_dst = edge_src.clone(), edge_dst.clone()
            parent_attr = parent_attr.clone()
            fourier = MassFourierEncoder(
                n_pairs=self.cfg.gnn.parent_diff_n_pairs,
                lambda_min=self.cfg.gnn.parent_diff_lambda_min,
                lambda_max=self.cfg.gnn.parent_diff_lambda_max,
            ).to(device)
            mass_by_node = graph_batch.frag_mz.new_zeros(graph_batch.num_nodes)
            mass_by_node[graph_batch.frag_node_idx] = graph_batch.frag_mz
            for g in range(G):
                idx = torch.nonzero((graph_batch.edge_type == 2) &
                                    (graph_batch.node_graph_index[edge_src] == g), as_tuple=False).squeeze(-1)
                if idx.numel() < 2:
                    continue
                edge_dst[idx] = torch.roll(edge_dst[idx], 1)
                for j in idx.tolist():
                    attr_idx = int(graph_batch.edge_attr_idx[j])
                    reverse = (graph_batch.edge_type == 3) & (graph_batch.edge_attr_idx == attr_idx)
                    edge_src[reverse] = edge_dst[j]
                    edge_dst[reverse] = edge_src[j]
                    parent_attr[attr_idx] = fourier(mass_by_node[edge_dst[j]] - mass_by_node[edge_src[j]])

        # Encode edges
        edge_emb = self.edge_encoders.encode_edges(
            raw_match=graph_batch.edge_raw_match_attr,
            raw_parent=parent_attr,
            raw_chain=graph_batch.edge_raw_chain_attr,
            edge_type=graph_batch.edge_type,
            edge_attr_idx=graph_batch.edge_attr_idx,
        )

        # zS per candidate graph
        zS_per_graph = zS[graph_batch.graph_to_spectrum]  # [G, 128]

        # ------------------------------------------------------------------
        # 3. 3-layer Relation GNN
        # ------------------------------------------------------------------
        edge_mask = torch.ones_like(graph_batch.edge_type, dtype=torch.bool)
        if self.cfg.gnn.variant == "no_parent":
            edge_mask &= (graph_batch.edge_type != 2) & (graph_batch.edge_type != 3)
        elif self.cfg.gnn.variant == "no_chain":
            edge_mask &= (graph_batch.edge_type != 4) & (graph_batch.edge_type != 5)
        if self.cfg.gnn.variant in ("typed_pool", "spectrum_candidate"):
            # Simple evidence join: observed peak features are pooled into their
            # matched fragment once (REL_MATCH == 0, P -> F); no learned graph propagation is applied.
            # Note: edge_type 5 is REL_REV_USES_CHAIN (R -> F), which must NOT be treated as a peak match.
            match = (graph_batch.edge_type == 0)
            messages = torch.zeros_like(node_x)
            degree = node_x.new_zeros((len(node_x), 1))
            if match.any():
                dst = graph_batch.edge_dst[match]
                messages.index_add_(0, dst, node_x[graph_batch.edge_src[match]])
                degree.index_add_(0, dst, node_x.new_ones((int(match.sum()), 1)))
            H = node_x + messages / degree.clamp(min=1)
        else:
            H = self.relation_gnn(
            h0=node_x,
            node_type=graph_batch.node_type,
            node_graph_idx=graph_batch.node_graph_index,
            edge_src=edge_src[edge_mask],
            edge_dst=edge_dst[edge_mask],
            edge_type=graph_batch.edge_type[edge_mask],
            edge_emb=edge_emb[edge_mask],
            zS=zS_per_graph,
        )

        # ------------------------------------------------------------------
        # 4. Fragment Pooling & Unexplained Spectrum Context & Compatibility Head
        # ------------------------------------------------------------------
        # Extract updated fragment representations
        if graph_batch.frag_node_idx.numel() > 0:
            HF = H[graph_batch.frag_node_idx]  # [Nf, 128]
            frag_graph_idx = graph_batch.node_graph_index[graph_batch.frag_node_idx]  # [Nf]
        else:
            HF = torch.zeros((0, D), device=device, dtype=H.dtype)
            frag_graph_idx = torch.zeros(0, device=device, dtype=torch.long)

        h_cand_f = self.fragment_pool(
            h_frag=HF,
            zS=zS_per_graph,
            frag_graph_idx=frag_graph_idx,
            num_graphs=G,
        )  # [G, 128]
        if self.use_ontology_embedding and self.candidate_embeddings is not None and self.candidate_token_maps is not None:
            ontology = []
            for position, key in enumerate(("class", "subclass", "adduct")):
                csa_token_ids = torch.tensor(
                    [self.candidate_token_maps[key].get(k[position], 0) for k in graph_batch.csa_keys],
                    device=device,
                    dtype=torch.long,
                )
                ids = csa_token_ids[graph_batch.graph_to_csa]
                ontology.append(self.candidate_embeddings[key](ids))
            h_ontology = self.candidate_projection(torch.cat(ontology, dim=-1))
            h_cand_f = h_cand_f + h_ontology
        h_composition = node_x.new_zeros((G,D))
        if num_chains:
            groups = graph_batch.node_graph_index[graph_batch.chain_node_idx]
            h_composition.index_add_(0,groups,R0)
        # Sum preserves chain multiplicity as well as permutation invariance.
        # A mean would make one and two identical chain bindings indistinguishable.
        if self.cfg.gnn.variant == "spectrum_candidate":
            h_cand_f = torch.zeros_like(h_cand_f)
        h_cand_f = h_cand_f + h_composition

        # Unexplained spectrum context (P1-3)
        unexp_mask = self.build_unexplained_peak_mask(
            graph_batch=graph_batch,
            peak_mask=peak_mask,
            max_peaks=N,
        )
        z_unexp, unexp_probs, unexp_stats = self.unexplained_pool(
            Hpeak=Hpeak,
            peak_intensity=peak_intensity,
            peak_mask=peak_mask,
            graph_to_spectrum=graph_batch.graph_to_spectrum,
            unexplained_mask=unexp_mask,
            zS=zS_per_graph,
        )
        if self.cfg.gnn.variant in ("no_unexplained", "spectrum_candidate"):
            z_unexp = torch.zeros_like(z_unexp)
            unexp_stats = torch.zeros_like(unexp_stats)

        q_C = self.candidate_head(
            h_cand_f=h_cand_f,
            zS=zS_per_graph,
            z_unexp=z_unexp,
        )  # [G]

        if self.evidence_mlp is not None and getattr(graph_batch, "evidence_vec", None) is not None:
            ev_input = graph_batch.evidence_vec.to(device=device, dtype=q_C.dtype)
            q_evidence = self.evidence_mlp(ev_input).squeeze(-1)
            q_C = q_C + q_evidence

        # Physical evidence support & zero-fragment match fallback:
        # If a candidate matched 0 physical MS2 peaks, we do NOT assign -inf (which breaks
        # ranking among 0-match candidates and loses precursor m/z evidence).
        # Instead, neural_valid is set to False for fusion, which gracefully forces
        # neural residual r_C = 0.0, strictly preserving the baseline score b_C (precursor match)!
        zero_match_fallback = getattr(self.cfg.pooling_fusion, "zero_match_residual_zero", True)
        if zero_match_fallback and hasattr(graph_batch, "graph_match_valid"):
            neural_valid = graph_batch.graph_match_valid
        else:
            neural_valid = graph_batch.graph_neural_valid

        # ------------------------------------------------------------------
        # 5. Candidate-Level Residual Fusion (P0-1 Fix: Eliminate Frankenstein CSA)
        # ------------------------------------------------------------------
        # Baseline precedence (first match wins):
        #   1. cand_baseline_scores           [G]        explicit override
        #   2. graph_batch.baseline_final_scores [G]     per-candidate rule score
        #   3. csa_baseline_scores            [num_csas] per-CSA rule score
        # (2) is populated by every current collate, so (3) is only a fallback.
        # Warn loudly when (3) is supplied but shadowed -- an ablation that
        # perturbs it would otherwise silently measure nothing.
        if cand_baseline_scores is not None:
            b_C = cand_baseline_scores
        elif hasattr(graph_batch, "baseline_final_scores") and graph_batch.baseline_final_scores is not None:
            b_C = graph_batch.baseline_final_scores
            if csa_baseline_scores is not None and not _WARNED_SHADOWED_CSA_BASELINE[0]:
                warnings.warn(
                    "csa_baseline_scores was supplied but is ignored: "
                    "graph_batch.baseline_final_scores takes precedence. "
                    "Perturbing csa_baseline_scores will NOT change the output; "
                    "modify graph_batch.baseline_final_scores instead.",
                    RuntimeWarning, stacklevel=2,
                )
                _WARNED_SHADOWED_CSA_BASELINE[0] = True
        else:
            b_C = csa_baseline_scores[graph_batch.graph_to_csa]
        # Preserve strict rule-score ordering even for differences below float32
        # precision; neural representations can remain float32.
        b_C = b_C.to(device=device, dtype=torch.float64)

        b_bar_C, r_C, s_C = self.candidate_fusion(
            b_C=b_C,
            q_C=q_C,
            graph_to_spectrum=graph_batch.graph_to_spectrum,
            graph_neural_valid=neural_valid,
            zS=zS_per_graph,
            unexp_stats=unexp_stats,
        )

        # ------------------------------------------------------------------
        # 6. CSA Latent Pooling (P0-2 Fix: LogMeanExp in train, HardMax in eval)
        # ------------------------------------------------------------------
        num_csas = len(graph_batch.csa_keys)
        s_H, b_bar_H, r_H, delta_H, win_idx, win_uid, csa_neural_valid = self.csa_pool(
            s_C=s_C,
            b_bar_C=b_bar_C,
            r_C=r_C,
            q_C=q_C,
            graph_to_csa=graph_batch.graph_to_csa,
            num_csas=num_csas,
            candidate_uids=graph_batch.candidate_uid,
            mode=pool_mode,
            tau=tau,
            graph_neural_valid=neural_valid,
            return_valid=True,
        )

        return RerankForwardOutput(
            zS=zS,
            q_C=q_C,
            delta_H=delta_H,
            b_bar_H=b_bar_H,
            r_H=r_H,
            s_H=s_H,
            csa_keys=graph_batch.csa_keys,
            winning_cand_idx=win_idx,
            winning_cand_uid=win_uid,
            csa_neural_valid=csa_neural_valid,
            s_C=s_C,
            r_C=r_C,
            b_bar_C=b_bar_C,
            z_unexp=z_unexp,
            unexp_stats=unexp_stats,
            candidate_neural_valid=neural_valid,
        )
