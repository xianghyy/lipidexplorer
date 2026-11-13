"""Candidate-local Heterogeneous Evidence Graph Builder.

Constructs CandidateLocalGraph and batched CandidateGraphBatch with zero cross-candidate leakage.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
import re
from typing import Any, Sequence

import torch
from torch import LongTensor, Tensor

from .evidence import CandidateRecord, EvidenceSnapshot, FragmentRecord, PeakRecord
from .mass_encoding import MassFourierEncoder
from .chain_chemistry import extract_candidate_chain_features
from .fragment_chemistry import extract_candidate_fragment_features

REL_MATCH = 0           # P -> F
REL_REV_MATCH = 1       # F -> P
REL_RULE_PARENT = 2     # F_parent -> F_child
REL_REV_RULE_PARENT = 3 # F_child -> F_parent
REL_USES_CHAIN = 4      # F -> R
REL_REV_USES_CHAIN = 5  # R -> F

NUM_RELATIONS = 6


@dataclass
class CandidateLocalGraph:
    """Isolated graph for a single candidate and spectrum."""

    spectrum_uid: str
    candidate_uid: str
    csa_key: tuple[str, str, str]
    baseline_final_score: float
    baseline_order: int

    # Node indices and counts
    num_peaks: int
    num_fragments: int
    num_chains: int

    # P nodes
    peak_raw_indices: LongTensor  # [Np]
    peak_uids: list[str]

    # F nodes
    fragment_uids: list[str]
    fragment_mz: Tensor           # [Nf] float64
    fragment_delta: Tensor        # [Nf] float64 (m_F - m_prec)
    fragment_charge: LongTensor   # [Nf]
    fragment_chem_attr: Tensor    # [Nf, 12] float32

    # R nodes
    chain_names: list[str]
    chain_chem_attr: Tensor       # [Nr, 10] float32

    # Edges (local node indices within candidate)
    # MATCH (P -> F)
    match_src_p: LongTensor       # [Em]
    match_dst_f: LongTensor       # [Em]
    match_attr: Tensor            # [Em, 3] [ppm/tol, |ppm|/tol, is_missing]

    # RULE_PARENT (F_parent -> F_child)
    parent_src_f: LongTensor      # [Ep]
    parent_dst_f: LongTensor      # [Ep]
    parent_attr: Tensor           # [Ep, 32]

    # USES_CHAIN (F -> R)
    chain_src_f: LongTensor       # [Ec]
    chain_dst_r: LongTensor       # [Ec]
    chain_attr: Tensor            # [Ec, 2] [is_direct, is_inherited]

    # Validity flags
    theory_valid: bool = True            # Whether theoretical fragments exist
    matched_evidence_valid: bool = False # Whether at least one fragment matched a peak
    chain_evidence_valid: bool = False   # Whether candidate has chain information
    neural_valid: bool = True            # Candidate can be evaluated by neural reranker


def build_candidate_local_graph(
    candidate: CandidateRecord,
    snapshot: EvidenceSnapshot,
    parent_fourier_encoder: MassFourierEncoder | None = None,
    peak_uid_to_idx: dict[str, int] | None = None,
    fragment_scope: str = "all_generated",
) -> CandidateLocalGraph:
    """Build isolated CandidateLocalGraph from a materialized CandidateRecord."""
    if parent_fourier_encoder is None:
        parent_fourier_encoder = MassFourierEncoder(n_pairs=16, lambda_min=0.001, lambda_max=2000.0)

    spec = snapshot.spectrum
    tol_ppm = float(spec.product_tol_ppm) if spec.product_tol_ppm > 0 else 10.0
    prec_mz = float(spec.precursor_mz)

    # Peak lookup
    peak_by_uid = {p.peak_uid: p for p in spec.peaks}
    valid_fragments = [f for f in candidate.fragments
                       if f.generation_status in ("generated", "applicable")
                       and math.isfinite(f.theoretical_mz) and f.theoretical_mz > 0 and f.charge != 0
                       and (fragment_scope != "matched_only" or f.matched_peak_uid in peak_by_uid)]

    # 1. P nodes (unique physical peaks matched by this candidate's fragments)
    matched_peak_uids_ordered: list[str] = []
    for f in valid_fragments:
        if f.matched_peak_uid and f.matched_peak_uid in peak_by_uid:
            if peak_uid_to_idx is not None and f.matched_peak_uid not in peak_uid_to_idx:
                continue
            if f.matched_peak_uid not in matched_peak_uids_ordered:
                matched_peak_uids_ordered.append(f.matched_peak_uid)

    peak_map = {p_uid: i for i, p_uid in enumerate(matched_peak_uids_ordered)}
    if peak_uid_to_idx is not None:
        peak_raw_indices = torch.tensor(
            [peak_uid_to_idx[p_uid] for p_uid in matched_peak_uids_ordered],
            dtype=torch.long,
        )
    else:
        peak_raw_indices = torch.tensor(
            [peak_by_uid[p_uid].raw_index for p_uid in matched_peak_uids_ordered],
            dtype=torch.long,
        )
    num_peaks = len(matched_peak_uids_ordered)

    # 2. F nodes (all successfully generated fragments)
    frag_map = {f.fragment_uid: i for i, f in enumerate(valid_fragments)}
    num_fragments = len(valid_fragments)

    f_uids = [f.fragment_uid for f in valid_fragments]
    f_mz = torch.tensor([f.theoretical_mz for f in valid_fragments], dtype=torch.float64)
    f_delta = f_mz - prec_mz
    f_charge = torch.tensor([f.charge for f in valid_fragments], dtype=torch.long)

    # 3. R nodes (chain variables actually referenced)
    chain_vars_set: set[str] = {k for k in candidate.chain_bindings if re.fullmatch(r"R\d+",k)}
    for f in valid_fragments:
        chain_vars_set.update(f.direct_chain_refs)
        chain_vars_set.update(f.inherited_chain_refs)
        chain_vars_set.update(f.modifier_chain_refs)

    chain_names = sorted(list(chain_vars_set))
    chain_map = {c_name: i for i, c_name in enumerate(chain_names)}
    num_chains = len(chain_names)

    # 4. Edges
    # MATCH: P -> F
    m_src_p: list[int] = []
    m_dst_f: list[int] = []
    m_attrs: list[list[float]] = []

    for f_idx, f in enumerate(valid_fragments):
        if f.matched_peak_uid and f.matched_peak_uid in peak_map:
            p_idx = peak_map[f.matched_peak_uid]
            if f.signed_ppm is not None and math.isfinite(f.signed_ppm):
                ppm_val = float(f.signed_ppm)
                e1 = max(-1.0, min(1.0, ppm_val / tol_ppm))
                e2 = max(0.0, min(1.0, abs(ppm_val) / tol_ppm))
                is_missing = 0.0
            else:
                # Do NOT treat missing ppm as perfect 0.0 ppm match!
                # Explicitly signal missing error with neutral signed error (0.0),
                # maximal tolerance absolute error (1.0), and missing indicator (1.0).
                e1 = 0.0
                e2 = 1.0
                is_missing = 1.0
            m_src_p.append(p_idx)
            m_dst_f.append(f_idx)
            m_attrs.append([e1, e2, is_missing])

    match_src_p = torch.tensor(m_src_p, dtype=torch.long)
    match_dst_f = torch.tensor(m_dst_f, dtype=torch.long)
    match_attr = (
        torch.tensor(m_attrs, dtype=torch.float32)
        if m_attrs
        else torch.zeros((0, 3), dtype=torch.float32)
    )

    # RULE_PARENT: F_parent -> F_child
    p_src_f: list[int] = []
    p_dst_f: list[int] = []
    p_deltas: list[float] = []

    for child_idx, f in enumerate(valid_fragments):
        if (
            f.resolved_parent_fragment_uid
            and f.parent_resolution_status == "resolved"
            and f.resolved_parent_fragment_uid in frag_map
        ):
            parent_idx = frag_map[f.resolved_parent_fragment_uid]
            p_src_f.append(parent_idx)
            p_dst_f.append(child_idx)
            parent_f = valid_fragments[parent_idx]
            d_parent = float(f.theoretical_mz - parent_f.theoretical_mz)
            p_deltas.append(d_parent)

    parent_src_f = torch.tensor(p_src_f, dtype=torch.long)
    parent_dst_f = torch.tensor(p_dst_f, dtype=torch.long)
    if p_deltas:
        p_delta_t = torch.tensor(p_deltas, dtype=torch.float64)
        with torch.no_grad():
            parent_attr = parent_fourier_encoder(p_delta_t)
    else:
        parent_attr = torch.zeros((0, 32), dtype=torch.float32)

    # USES_CHAIN: F -> R
    c_src_f: list[int] = []
    c_dst_r: list[int] = []
    c_attrs: list[list[float]] = []

    for f_idx, f in enumerate(valid_fragments):
        seen_chains_for_f: set[str] = set()
        for ref in f.direct_chain_refs:
            if ref in chain_map:
                is_dir = 1.0
                is_inh = 1.0 if ref in f.inherited_chain_refs else 0.0
                c_src_f.append(f_idx)
                c_dst_r.append(chain_map[ref])
                c_attrs.append([is_dir, is_inh])
                seen_chains_for_f.add(ref)
        for ref in f.inherited_chain_refs:
            if ref in chain_map and ref not in seen_chains_for_f:
                c_src_f.append(f_idx)
                c_dst_r.append(chain_map[ref])
                c_attrs.append([0.0, 1.0])
                seen_chains_for_f.add(ref)
        for ref in f.modifier_chain_refs:
            if ref in chain_map and ref not in seen_chains_for_f:
                c_src_f.append(f_idx)
                c_dst_r.append(chain_map[ref])
                # [0,0] denotes an applicability dependency, not a fragment
                # structurally containing that chain.
                c_attrs.append([0.0, 0.0])
                seen_chains_for_f.add(ref)

    chain_src_f = torch.tensor(c_src_f, dtype=torch.long)
    chain_dst_r = torch.tensor(c_dst_r, dtype=torch.long)
    chain_attr = (
        torch.tensor(c_attrs, dtype=torch.float32)
        if c_attrs
        else torch.zeros((0, 2), dtype=torch.float32)
    )

    # Chemical feature extraction for F and R nodes
    cls_key = candidate.csa_key[0] if candidate.csa_key else ""
    f_chem = extract_candidate_fragment_features(valid_fragments, class_key=cls_key)
    c_chem = extract_candidate_chain_features(getattr(candidate, "chain_bindings", {}), chain_names)

    return CandidateLocalGraph(
        spectrum_uid=spec.spectrum_uid,
        candidate_uid=candidate.candidate_uid,
        csa_key=candidate.csa_key,
        baseline_final_score=float(candidate.baseline_final_score),
        baseline_order=int(candidate.baseline_order),
        num_peaks=num_peaks,
        num_fragments=num_fragments,
        num_chains=num_chains,
        peak_raw_indices=peak_raw_indices,
        peak_uids=matched_peak_uids_ordered,
        fragment_uids=f_uids,
        fragment_mz=f_mz,
        fragment_delta=f_delta,
        fragment_charge=f_charge,
        fragment_chem_attr=f_chem,
        chain_names=chain_names,
        chain_chem_attr=c_chem,
        match_src_p=match_src_p,
        match_dst_f=match_dst_f,
        match_attr=match_attr,
        parent_src_f=parent_src_f,
        parent_dst_f=parent_dst_f,
        parent_attr=parent_attr,
        chain_src_f=chain_src_f,
        chain_dst_r=chain_dst_r,
        chain_attr=chain_attr,
        theory_valid=(num_fragments > 0),
        matched_evidence_valid=(len(m_src_p) > 0),
        chain_evidence_valid=(num_chains > 0),
        neural_valid=(num_fragments > 0),
    )


@dataclass
class CandidateGraphBatch:
    """Collated batch of candidate-local graphs."""

    num_graphs: int
    graph_to_spectrum: LongTensor      # [G]
    graph_to_csa: LongTensor           # [G]
    candidate_uid: list[str]           # len G
    csa_keys: list[tuple[str, str, str]]
    csa_to_spectrum: LongTensor        # [num_csas]
    baseline_final_scores: Tensor      # [G]
    baseline_orders: LongTensor        # [G]
    graph_neural_valid: BoolTensor     # [G]

    # Node space
    num_nodes: int
    node_type: LongTensor              # [N] 0=P, 1=F, 2=R
    node_graph_index: LongTensor       # [N] in 0..G-1

    # Node features per type
    # P: index into spectrum Hpeak
    peak_global_peak_idx: LongTensor   # [Np] index into flattened spectrum peaks
    peak_node_idx: LongTensor          # [Np] node index in flat space

    # F: raw fragment features
    frag_mz: Tensor                    # [Nf] float64
    frag_delta: Tensor                 # [Nf] float64
    frag_charge: LongTensor            # [Nf] int64
    frag_node_idx: LongTensor          # [Nf] node index in flat space
    frag_chem_attr: Tensor             # [Nf, 12] float32

    # R:
    chain_node_idx: LongTensor         # [Nr] node index in flat space
    chain_chem_attr: Tensor            # [Nr, 8] float32

    # Flattened edges with forward and reverse relations (0..5)
    edge_src: LongTensor               # [E]
    edge_dst: LongTensor               # [E]
    edge_type: LongTensor              # [E] 0..5
    edge_raw_match_attr: Tensor        # [E_m, 2]
    edge_raw_parent_attr: Tensor       # [E_p, 32]
    edge_raw_chain_attr: Tensor        # [E_c, 2]

    # Maps each edge to its type-specific index
    edge_attr_idx: LongTensor          # [E] index into respective raw_attr tensor

    # Peak indices matched by each candidate within its spectrum
    cand_matched_peak_indices: list[list[int]] = field(default_factory=list)  # len G

    # Evidence breakdown flags
    graph_theory_valid: BoolTensor | None = None   # [G]
    graph_match_valid: BoolTensor | None = None    # [G]
    graph_chain_valid: BoolTensor | None = None    # [G]
    evidence_vec: Tensor | None = None             # [G, 6] physical evidence completeness vector

    def to(self, device: torch.device | str) -> CandidateGraphBatch:
        """Transfer all batch tensors to target device."""
        self.graph_to_spectrum = self.graph_to_spectrum.to(device)
        self.graph_to_csa = self.graph_to_csa.to(device)
        self.csa_to_spectrum = self.csa_to_spectrum.to(device)
        self.baseline_final_scores = self.baseline_final_scores.to(device)
        self.baseline_orders = self.baseline_orders.to(device)
        self.graph_neural_valid = self.graph_neural_valid.to(device)
        if self.graph_theory_valid is not None:
            self.graph_theory_valid = self.graph_theory_valid.to(device)
        if self.graph_match_valid is not None:
            self.graph_match_valid = self.graph_match_valid.to(device)
        if self.graph_chain_valid is not None:
            self.graph_chain_valid = self.graph_chain_valid.to(device)
        if self.evidence_vec is not None:
            self.evidence_vec = self.evidence_vec.to(device)
        self.node_type = self.node_type.to(device)
        self.node_graph_index = self.node_graph_index.to(device)
        self.peak_global_peak_idx = self.peak_global_peak_idx.to(device)
        self.peak_node_idx = self.peak_node_idx.to(device)
        self.frag_mz = self.frag_mz.to(device)
        self.frag_delta = self.frag_delta.to(device)
        self.frag_charge = self.frag_charge.to(device)
        self.frag_node_idx = self.frag_node_idx.to(device)
        self.frag_chem_attr = self.frag_chem_attr.to(device)
        self.chain_node_idx = self.chain_node_idx.to(device)
        self.chain_chem_attr = self.chain_chem_attr.to(device)
        self.edge_src = self.edge_src.to(device)
        self.edge_dst = self.edge_dst.to(device)
        self.edge_type = self.edge_type.to(device)
        self.edge_raw_match_attr = self.edge_raw_match_attr.to(device)
        self.edge_raw_parent_attr = self.edge_raw_parent_attr.to(device)
        self.edge_raw_chain_attr = self.edge_raw_chain_attr.to(device)
        self.edge_attr_idx = self.edge_attr_idx.to(device)
        return self


def collate_candidate_graphs(
    graphs: Sequence[CandidateLocalGraph],
    spectrum_peak_offsets: Sequence[int] | None = None,
    spectrum_indices: Sequence[int] | None = None,
) -> CandidateGraphBatch:
    """Collate candidate graphs into CandidateGraphBatch with complete isolation."""
    G = len(graphs)
    if G == 0:
        raise ValueError("Cannot collate empty graphs list")

    if spectrum_peak_offsets is None:
        spectrum_peak_offsets = [0] * G

    if spectrum_indices is None:
        spec_uid_map: dict[str, int] = {}
        spec_idx_list: list[int] = []
        for g in graphs:
            if g.spectrum_uid not in spec_uid_map:
                spec_uid_map[g.spectrum_uid] = len(spec_uid_map)
            spec_idx_list.append(spec_uid_map[g.spectrum_uid])
        spectrum_indices = spec_idx_list

    # Assign distinct CSA IDs per spectrum
    csa_map: dict[tuple[int, tuple[str, str, str]], int] = {}
    csa_keys_list: list[tuple[str, str, str]] = []
    csa_to_spectrum_list: list[int] = []
    graph_to_csa_list: list[int] = []
    for g_idx, g in enumerate(graphs):
        s_idx = spectrum_indices[g_idx]
        csa_id_key = (s_idx, g.csa_key)
        if csa_id_key not in csa_map:
            csa_map[csa_id_key] = len(csa_map)
            csa_keys_list.append(g.csa_key)
            csa_to_spectrum_list.append(s_idx)
        graph_to_csa_list.append(csa_map[csa_id_key])

    # Node counts and offsets across all graphs
    p_counts = [g.num_peaks for g in graphs]
    f_counts = [g.num_fragments for g in graphs]
    r_counts = [g.num_chains for g in graphs]
    tot_nodes = [p + f + r for p, f, r in zip(p_counts, f_counts, r_counts)]

    cur_node_offsets = [0]
    for n in tot_nodes[:-1]:
        cur_node_offsets.append(cur_node_offsets[-1] + n)

    node_types_list: list[Tensor] = []
    node_graph_indices_list: list[Tensor] = []
    peak_node_indices_list: list[Tensor] = []
    peak_globals_list: list[Tensor] = []
    frag_node_indices_list: list[Tensor] = []
    frag_mz_list: list[Tensor] = []
    frag_delta_list: list[Tensor] = []
    frag_charge_list: list[Tensor] = []
    frag_chem_attrs_list: list[Tensor] = []
    chain_node_indices_list: list[Tensor] = []
    chain_chem_attrs_list: list[Tensor] = []

    edge_src_list: list[Tensor] = []
    edge_dst_list: list[Tensor] = []
    edge_type_list: list[Tensor] = []
    edge_attr_idx_list: list[Tensor] = []

    match_attrs_list: list[Tensor] = []
    parent_attrs_list: list[Tensor] = []
    chain_attrs_list: list[Tensor] = []

    attr_match_offset = 0
    attr_parent_offset = 0
    attr_chain_offset = 0

    for g_idx, g in enumerate(graphs):
        p_offset = cur_node_offsets[g_idx]
        f_offset = p_offset + g.num_peaks
        r_offset = f_offset + g.num_fragments
        spec_peak_base = spectrum_peak_offsets[g_idx]

        Np, Nf, Nr = g.num_peaks, g.num_fragments, g.num_chains

        # 1. P nodes (vectorized)
        if Np > 0:
            node_types_list.append(torch.zeros(Np, dtype=torch.long))
            node_graph_indices_list.append(torch.full((Np,), g_idx, dtype=torch.long))
            peak_node_indices_list.append(torch.arange(p_offset, p_offset + Np, dtype=torch.long))
            peak_globals_list.append(spec_peak_base + g.peak_raw_indices)

        # 2. F nodes (vectorized)
        if Nf > 0:
            node_types_list.append(torch.ones(Nf, dtype=torch.long))
            node_graph_indices_list.append(torch.full((Nf,), g_idx, dtype=torch.long))
            frag_node_indices_list.append(torch.arange(f_offset, f_offset + Nf, dtype=torch.long))
            frag_mz_list.append(g.fragment_mz)
            frag_delta_list.append(g.fragment_delta)
            frag_charge_list.append(g.fragment_charge)

        if hasattr(g, "fragment_chem_attr") and g.fragment_chem_attr is not None and g.fragment_chem_attr.numel() > 0:
            frag_chem_attrs_list.append(g.fragment_chem_attr)
        elif Nf > 0:
            frag_chem_attrs_list.append(torch.zeros((Nf, 12), dtype=torch.float32))

        # 3. R nodes (vectorized)
        if Nr > 0:
            node_types_list.append(torch.full((Nr,), 2, dtype=torch.long))
            node_graph_indices_list.append(torch.full((Nr,), g_idx, dtype=torch.long))
            chain_node_indices_list.append(torch.arange(r_offset, r_offset + Nr, dtype=torch.long))

        if hasattr(g, "chain_chem_attr") and g.chain_chem_attr is not None and g.chain_chem_attr.numel() > 0:
            chain_chem_attrs_list.append(g.chain_chem_attr)
        elif Nr > 0:
            chain_chem_attrs_list.append(torch.zeros((Nr, 10), dtype=torch.float32))

        # 4. Edges (vectorized)
        # MATCH: P -> F (REL_MATCH) and F -> P (REL_REV_MATCH)
        Em = g.match_src_p.numel()
        if Em > 0:
            src = p_offset + g.match_src_p
            dst = f_offset + g.match_dst_f
            a_idx = torch.arange(attr_match_offset, attr_match_offset + Em, dtype=torch.long)
            attr_match_offset += Em
            match_attrs_list.append(g.match_attr)

            edge_src_list.append(torch.stack([src, dst], dim=1).reshape(-1))
            edge_dst_list.append(torch.stack([dst, src], dim=1).reshape(-1))
            edge_type_list.append(torch.stack([
                torch.full((Em,), REL_MATCH, dtype=torch.long),
                torch.full((Em,), REL_REV_MATCH, dtype=torch.long),
            ], dim=1).reshape(-1))
            edge_attr_idx_list.append(torch.stack([a_idx, a_idx], dim=1).reshape(-1))

        # RULE_PARENT: F_parent -> F_child (REL_RULE_PARENT) and reverse
        Ep = g.parent_src_f.numel()
        if Ep > 0:
            src = f_offset + g.parent_src_f
            dst = f_offset + g.parent_dst_f
            a_idx = torch.arange(attr_parent_offset, attr_parent_offset + Ep, dtype=torch.long)
            attr_parent_offset += Ep
            parent_attrs_list.append(g.parent_attr)

            edge_src_list.append(torch.stack([src, dst], dim=1).reshape(-1))
            edge_dst_list.append(torch.stack([dst, src], dim=1).reshape(-1))
            edge_type_list.append(torch.stack([
                torch.full((Ep,), REL_RULE_PARENT, dtype=torch.long),
                torch.full((Ep,), REL_REV_RULE_PARENT, dtype=torch.long),
            ], dim=1).reshape(-1))
            edge_attr_idx_list.append(torch.stack([a_idx, a_idx], dim=1).reshape(-1))

        # USES_CHAIN: F -> R (REL_USES_CHAIN) and reverse
        Ec = g.chain_src_f.numel()
        if Ec > 0:
            src = f_offset + g.chain_src_f
            dst = r_offset + g.chain_dst_r
            a_idx = torch.arange(attr_chain_offset, attr_chain_offset + Ec, dtype=torch.long)
            attr_chain_offset += Ec
            chain_attrs_list.append(g.chain_attr)

            edge_src_list.append(torch.stack([src, dst], dim=1).reshape(-1))
            edge_dst_list.append(torch.stack([dst, src], dim=1).reshape(-1))
            edge_type_list.append(torch.stack([
                torch.full((Ec,), REL_USES_CHAIN, dtype=torch.long),
                torch.full((Ec,), REL_REV_USES_CHAIN, dtype=torch.long),
            ], dim=1).reshape(-1))
            edge_attr_idx_list.append(torch.stack([a_idx, a_idx], dim=1).reshape(-1))

    num_total_nodes = cur_node_offsets[-1] + tot_nodes[-1] if graphs else 0
    edge_src_t = torch.cat(edge_src_list) if edge_src_list else torch.zeros(0, dtype=torch.long)
    edge_dst_t = torch.cat(edge_dst_list) if edge_dst_list else torch.zeros(0, dtype=torch.long)
    node_graph_idx_t = torch.cat(node_graph_indices_list) if node_graph_indices_list else torch.zeros(0, dtype=torch.long)

    # STRICT ASSERTION: ZERO CROSS-CANDIDATE LEAKAGE
    if edge_src_t.numel() > 0:
        src_graph = node_graph_idx_t[edge_src_t]
        dst_graph = node_graph_idx_t[edge_dst_t]
        if not (src_graph == dst_graph).all():
            raise ValueError("Cross-candidate edge detected! Graph builder violates candidate-local isolation.")

    return CandidateGraphBatch(
        num_graphs=G,
        graph_to_spectrum=torch.tensor(spectrum_indices, dtype=torch.long),
        graph_to_csa=torch.tensor(graph_to_csa_list, dtype=torch.long),
        candidate_uid=[g.candidate_uid for g in graphs],
        csa_keys=csa_keys_list,
        csa_to_spectrum=torch.tensor(csa_to_spectrum_list, dtype=torch.long),
        baseline_final_scores=torch.tensor([g.baseline_final_score for g in graphs], dtype=torch.float64),
        baseline_orders=torch.tensor([g.baseline_order for g in graphs], dtype=torch.long),
        graph_neural_valid=torch.tensor([bool(getattr(g, "neural_valid", True)) for g in graphs], dtype=torch.bool),
        graph_theory_valid=torch.tensor([bool(getattr(g, "theory_valid", getattr(g, "neural_valid", True))) for g in graphs], dtype=torch.bool),
        graph_match_valid=torch.tensor([bool(getattr(g, "matched_evidence_valid", False)) for g in graphs], dtype=torch.bool),
        graph_chain_valid=torch.tensor([bool(getattr(g, "chain_evidence_valid", False)) for g in graphs], dtype=torch.bool),
        num_nodes=num_total_nodes,
        node_type=torch.cat(node_types_list) if node_types_list else torch.zeros(0, dtype=torch.long),
        node_graph_index=node_graph_idx_t,
        peak_global_peak_idx=torch.cat(peak_globals_list) if peak_globals_list else torch.zeros(0, dtype=torch.long),
        peak_node_idx=torch.cat(peak_node_indices_list) if peak_node_indices_list else torch.zeros(0, dtype=torch.long),
        frag_mz=torch.cat(frag_mz_list) if frag_mz_list else torch.zeros(0, dtype=torch.float64),
        frag_delta=torch.cat(frag_delta_list) if frag_delta_list else torch.zeros(0, dtype=torch.float64),
        frag_charge=torch.cat(frag_charge_list) if frag_charge_list else torch.zeros(0, dtype=torch.long),
        frag_node_idx=torch.cat(frag_node_indices_list) if frag_node_indices_list else torch.zeros(0, dtype=torch.long),
        frag_chem_attr=torch.cat(frag_chem_attrs_list, dim=0) if frag_chem_attrs_list else torch.zeros((0, 12), dtype=torch.float32),
        chain_node_idx=torch.cat(chain_node_indices_list) if chain_node_indices_list else torch.zeros(0, dtype=torch.long),
        chain_chem_attr=torch.cat(chain_chem_attrs_list, dim=0) if chain_chem_attrs_list else torch.zeros((0, 10), dtype=torch.float32),
        edge_src=edge_src_t,
        edge_dst=edge_dst_t,
        edge_type=torch.cat(edge_type_list) if edge_type_list else torch.zeros(0, dtype=torch.long),
        edge_raw_match_attr=torch.cat(match_attrs_list, dim=0) if match_attrs_list else torch.zeros((0, 3), dtype=torch.float32),
        edge_raw_parent_attr=torch.cat(parent_attrs_list, dim=0) if parent_attrs_list else torch.zeros((0, 32), dtype=torch.float32),
        edge_raw_chain_attr=torch.cat(chain_attrs_list, dim=0) if chain_attrs_list else torch.zeros((0, 2), dtype=torch.float32),
        edge_attr_idx=torch.cat(edge_attr_idx_list) if edge_attr_idx_list else torch.zeros(0, dtype=torch.long),
        cand_matched_peak_indices=[g.peak_raw_indices.tolist() for g in graphs],
    )
