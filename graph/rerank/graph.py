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
    match_attr: Tensor            # [Em, 2] [ppm/tol, |ppm|/tol]

    # RULE_PARENT (F_parent -> F_child)
    parent_src_f: LongTensor      # [Ep]
    parent_dst_f: LongTensor      # [Ep]
    parent_attr: Tensor           # [Ep, 32]

    # USES_CHAIN (F -> R)
    chain_src_f: LongTensor       # [Ec]
    chain_dst_r: LongTensor       # [Ec]
    chain_attr: Tensor            # [Ec, 2] [is_direct, is_inherited]

    # Validity flag for empty-fragment candidate invalidation
    neural_valid: bool = True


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
            ppm_val = float(f.signed_ppm) if f.signed_ppm is not None else 0.0
            e1 = max(-1.0, min(1.0, ppm_val / tol_ppm))
            e2 = max(0.0, min(1.0, abs(ppm_val) / tol_ppm))
            m_src_p.append(p_idx)
            m_dst_f.append(f_idx)
            m_attrs.append([e1, e2])

    match_src_p = torch.tensor(m_src_p, dtype=torch.long)
    match_dst_f = torch.tensor(m_dst_f, dtype=torch.long)
    match_attr = (
        torch.tensor(m_attrs, dtype=torch.float32)
        if m_attrs
        else torch.zeros((0, 2), dtype=torch.float32)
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

    def to(self, device: torch.device | str) -> CandidateGraphBatch:
        """Transfer all batch tensors to target device."""
        self.graph_to_spectrum = self.graph_to_spectrum.to(device)
        self.graph_to_csa = self.graph_to_csa.to(device)
        self.csa_to_spectrum = self.csa_to_spectrum.to(device)
        self.baseline_final_scores = self.baseline_final_scores.to(device)
        self.baseline_orders = self.baseline_orders.to(device)
        self.graph_neural_valid = self.graph_neural_valid.to(device)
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

    node_types: list[int] = []
    node_graph_indices: list[int] = []

    peak_globals: list[int] = []
    peak_node_indices: list[int] = []

    frag_mzs: list[float] = []
    frag_deltas: list[float] = []
    frag_charges: list[int] = []
    frag_node_indices: list[int] = []

    chain_node_indices: list[int] = []

    all_edge_src: list[int] = []
    all_edge_dst: list[int] = []
    all_edge_type: list[int] = []
    all_edge_attr_idx: list[int] = []

    match_attrs_list: list[Tensor] = []
    parent_attrs_list: list[Tensor] = []
    chain_attrs_list: list[Tensor] = []
    frag_chem_attrs_list: list[Tensor] = []
    chain_chem_attrs_list: list[Tensor] = []

    cur_node_offset = 0

    for g_idx, g in enumerate(graphs):
        p_offset = cur_node_offset
        f_offset = p_offset + g.num_peaks
        r_offset = f_offset + g.num_fragments

        spec_peak_base = spectrum_peak_offsets[g_idx]

        # 1. P nodes
        for i in range(g.num_peaks):
            p_node = p_offset + i
            node_types.append(0)
            node_graph_indices.append(g_idx)
            peak_node_indices.append(p_node)
            peak_globals.append(spec_peak_base + int(g.peak_raw_indices[i]))

        # 2. F nodes
        for i in range(g.num_fragments):
            f_node = f_offset + i
            node_types.append(1)
            node_graph_indices.append(g_idx)
            frag_node_indices.append(f_node)
            frag_mzs.append(float(g.fragment_mz[i]))
            frag_deltas.append(float(g.fragment_delta[i]))
            frag_charges.append(int(g.fragment_charge[i]))

        if hasattr(g, "fragment_chem_attr") and g.fragment_chem_attr is not None and g.fragment_chem_attr.numel() > 0:
            frag_chem_attrs_list.append(g.fragment_chem_attr)
        elif g.num_fragments > 0:
            frag_chem_attrs_list.append(torch.zeros((g.num_fragments, 12), dtype=torch.float32))

        # 3. R nodes
        for i in range(g.num_chains):
            r_node = r_offset + i
            node_types.append(2)
            node_graph_indices.append(g_idx)
            chain_node_indices.append(r_node)

        if hasattr(g, "chain_chem_attr") and g.chain_chem_attr is not None and g.chain_chem_attr.numel() > 0:
            chain_chem_attrs_list.append(g.chain_chem_attr)
        elif g.num_chains > 0:
            chain_chem_attrs_list.append(torch.zeros((g.num_chains, 10), dtype=torch.float32))

        # 4. Edges
        # MATCH: P -> F (REL_MATCH) and F -> P (REL_REV_MATCH)
        if g.match_src_p.numel() > 0:
            for k in range(g.match_src_p.numel()):
                src = p_offset + int(g.match_src_p[k])
                dst = f_offset + int(g.match_dst_f[k])
                attr_idx = len(match_attrs_list)
                match_attrs_list.append(g.match_attr[k])

                # Forward: P -> F
                all_edge_src.append(src)
                all_edge_dst.append(dst)
                all_edge_type.append(REL_MATCH)
                all_edge_attr_idx.append(attr_idx)

                # Reverse: F -> P
                all_edge_src.append(dst)
                all_edge_dst.append(src)
                all_edge_type.append(REL_REV_MATCH)
                all_edge_attr_idx.append(attr_idx)

        # RULE_PARENT: F_parent -> F_child (REL_RULE_PARENT) and reverse
        if g.parent_src_f.numel() > 0:
            for k in range(g.parent_src_f.numel()):
                src = f_offset + int(g.parent_src_f[k])
                dst = f_offset + int(g.parent_dst_f[k])
                attr_idx = len(parent_attrs_list)
                parent_attrs_list.append(g.parent_attr[k])

                # Forward: F_p -> F_c
                all_edge_src.append(src)
                all_edge_dst.append(dst)
                all_edge_type.append(REL_RULE_PARENT)
                all_edge_attr_idx.append(attr_idx)

                # Reverse: F_c -> F_p
                all_edge_src.append(dst)
                all_edge_dst.append(src)
                all_edge_type.append(REL_REV_RULE_PARENT)
                all_edge_attr_idx.append(attr_idx)

        # USES_CHAIN: F -> R (REL_USES_CHAIN) and reverse
        if g.chain_src_f.numel() > 0:
            for k in range(g.chain_src_f.numel()):
                src = f_offset + int(g.chain_src_f[k])
                dst = r_offset + int(g.chain_dst_r[k])
                attr_idx = len(chain_attrs_list)
                chain_attrs_list.append(g.chain_attr[k])

                # Forward: F -> R
                all_edge_src.append(src)
                all_edge_dst.append(dst)
                all_edge_type.append(REL_USES_CHAIN)
                all_edge_attr_idx.append(attr_idx)

                # Reverse: R -> F
                all_edge_src.append(dst)
                all_edge_dst.append(src)
                all_edge_type.append(REL_REV_USES_CHAIN)
                all_edge_attr_idx.append(attr_idx)

        cur_node_offset += (g.num_peaks + g.num_fragments + g.num_chains)

    num_total_nodes = cur_node_offset
    edge_src_t = torch.tensor(all_edge_src, dtype=torch.long)
    edge_dst_t = torch.tensor(all_edge_dst, dtype=torch.long)
    node_graph_idx_t = torch.tensor(node_graph_indices, dtype=torch.long)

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
        num_nodes=num_total_nodes,
        node_type=torch.tensor(node_types, dtype=torch.long),
        node_graph_index=node_graph_idx_t,
        peak_global_peak_idx=torch.tensor(peak_globals, dtype=torch.long),
        peak_node_idx=torch.tensor(peak_node_indices, dtype=torch.long),
        frag_mz=torch.tensor(frag_mzs, dtype=torch.float64),
        frag_delta=torch.tensor(frag_deltas, dtype=torch.float64),
        frag_charge=torch.tensor(frag_charges, dtype=torch.long),
        frag_node_idx=torch.tensor(frag_node_indices, dtype=torch.long),
        frag_chem_attr=torch.cat(frag_chem_attrs_list, dim=0) if frag_chem_attrs_list else torch.zeros((0, 12), dtype=torch.float32),
        chain_node_idx=torch.tensor(chain_node_indices, dtype=torch.long),
        chain_chem_attr=torch.cat(chain_chem_attrs_list, dim=0) if chain_chem_attrs_list else torch.zeros((0, 10), dtype=torch.float32),
        edge_src=edge_src_t,
        edge_dst=edge_dst_t,
        edge_type=torch.tensor(all_edge_type, dtype=torch.long),
        edge_raw_match_attr=torch.stack(match_attrs_list, dim=0) if match_attrs_list else torch.zeros((0, 2), dtype=torch.float32),
        edge_raw_parent_attr=torch.stack(parent_attrs_list, dim=0) if parent_attrs_list else torch.zeros((0, 32), dtype=torch.float32),
        edge_raw_chain_attr=torch.stack(chain_attrs_list, dim=0) if chain_attrs_list else torch.zeros((0, 2), dtype=torch.float32),
        edge_attr_idx=torch.tensor(all_edge_attr_idx, dtype=torch.long),
        cand_matched_peak_indices=[g.peak_raw_indices.tolist() for g in graphs],
    )
