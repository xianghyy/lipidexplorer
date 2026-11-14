"""Vectorized full-graph batch collator for theoretical and experimental spectra.

Constructs complete CandidateGraphBatch with:
- Peak nodes (P)
- Fragment nodes (F) with mass and physical chemical attributes (12-dim)
- Chain nodes (R) parsed with exact lipid chain descriptors (10-dim)
- Bidirectional match edges (P <-> F)
- Fourier mass difference neutral-loss edges (F <-> F)
- Chain association edges (F <-> R)
- Physical evidence completeness vectors (6-dim)
- Strict Matched-only graph filtering & zero-match neural invalidation
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Set, Tuple
import torch
from torch import Tensor

from graph.rerank.config import RerankConfig
from graph.rerank.eval_stats_v3_unified import CLASS_SYNONYMS
from graph.rerank.graph import CandidateGraphBatch
from graph.rerank.mass_encoding import MassFourierEncoder
from graph.rerank.chain_chemistry import parse_chain_string as parse_chain_descriptors
from graph.rerank.physical_classifier import (
    classify_peak_semantics,
    compute_candidate_evidence_vector,
)

try:
    from LipidExplorer.physical_evidence_core import (
        parse_chain_string as parse_chain_info,
        extract_candidate_chains,
    )
except ImportError:
    try:
        from physical_evidence_core import (
            parse_chain_string as parse_chain_info,
            extract_candidate_chains,
        )
    except ImportError:
        parse_chain_info = lambda s: ('', 0, 0)
        extract_candidate_chains = lambda c: []

_CHAIN_RE = re.compile(r"\((\d+):(\d+)(?:_(\d+):(\d+))?(?:_(\d+):(\d+))?\)")
_FOURIER_ENC = MassFourierEncoder(n_pairs=16, lambda_min=0.001, lambda_max=2000.0)


def normalize_adduct(s: str) -> str:
    """Normalize adduct string into standard short format (e.g. [M+H]+ -> +H, -H -> -H)."""
    if not s:
        return ""
    s = str(s).strip()
    m = re.search(r"\[M([\+\-][A-Za-z0-9]+)\]", s)
    if m:
        return m.group(1)
    m2 = re.search(r"([\+\-][A-Za-z0-9]+)", s)
    if m2:
        return m2.group(1)
    return s.strip("[]")


def parse_lipid_species(name: str) -> Tuple[str, int, int, List[Tuple[int, int]]]:
    """Parse lipid class, total carbons, double bonds, and individual chains from name/ID.

    Returns:
        (class_prefix, total_carbons, total_double_bonds, sorted_chains_list)
    """
    if not name:
        return ("", 0, 0, [])
    # Strip adduct/modification suffixes
    s = re.sub(r"[\+\-\_]H.*$", "", name.strip())
    s = re.sub(r"\[M.*$", "", s).strip()
    m = re.match(r"^([A-Za-z0-9\-_]+)[\s\(]+([^\)]+)\)?", s)
    if not m:
        return (s, 0, 0, [])
    cls = m.group(1).strip()
    chain_str = m.group(2).strip()
    parts = re.split(r"[_/]", chain_str)
    total_c = 0
    total_u = 0
    chains = []
    for p in parts:
        cm = re.search(r"(\d+):(\d+)", p)
        if cm:
            c, u = int(cm.group(1)), int(cm.group(2))
            total_c += c
            total_u += u
            chains.append((c, u))
    return (cls, total_c, total_u, sorted(chains))


def parse_chains(name: str) -> list[tuple[int, int]]:
    """Extract (carbon, double_bond) tuples from lipid name."""
    if not name or "(" not in name or ")" not in name:
        return []
    inside = name[name.find("(") + 1 : name.rfind(")")]
    chains = []
    for part in re.split(r"[_/]", inside):
        m = re.search(r"(\d+):(\d+)", part)
        if m:
            chains.append((int(m.group(1)), int(m.group(2))))
    return chains


def collate_fullgraph_batch(
    batch_samples: List[Dict[str, Any]],
    cfg: RerankConfig | None = None,
    max_peaks: int = 100,
    max_cands_per_spec: int = 50,
    legacy_mode: bool = False,
) -> Dict[str, Any]:
    """Collate spectra and construct full candidate relational graphs dynamically."""
    B = len(batch_samples)
    if B == 0:
        raise ValueError("Cannot collate empty batch")

    peak_mz = torch.zeros((B, max_peaks), dtype=torch.float64)
    peak_int = torch.zeros((B, max_peaks), dtype=torch.float32)
    peak_mask = torch.zeros((B, max_peaks), dtype=torch.bool)
    precursor_mz = torch.zeros(B, dtype=torch.float64)
    polarity = torch.zeros(B, dtype=torch.long)

    csa_keys: List[tuple] = []
    csa_map: Dict[tuple, int] = {}
    csa_to_spectrum: List[int] = []
    csa_baselines: List[float] = []

    cand_uids: List[str] = []
    graph_to_csa: List[int] = []
    graph_to_spectrum: List[int] = []
    baseline_scores: List[float] = []
    cand_neural_valids: List[bool] = []
    cand_evidence_vectors: List[List[float]] = []

    # Node arrays
    node_types: List[int] = []
    node_graph_indices: List[int] = []

    # P nodes
    peak_globals: List[int] = []
    peak_node_indices: List[int] = []

    # F nodes
    frag_node_indices: List[int] = []
    frag_mz: List[float] = []
    frag_delta: List[float] = []
    frag_charge: List[int] = []
    frag_chem_attr: List[List[float]] = []

    # R nodes
    chain_node_indices: List[int] = []
    chain_chem_attr: List[List[float]] = []

    # Edges
    edge_src: List[int] = []
    edge_dst: List[int] = []
    edge_type: List[int] = []
    edge_attr_idx: List[int] = []

    raw_match_attrs: List[List[float]] = []
    raw_parent_attrs: List[Tensor] = []
    raw_chain_attrs: List[List[float]] = []

    target_indices_per_spectrum: List[List[int]] = []
    molecular_targets_per_spec: List[List[int]] = []
    csa_targets_per_spec: List[List[int]] = []
    class_targets_per_spec: List[List[int]] = []
    cand_matched_peaks: List[List[int]] = []

    global_node_offset = 0

    for b_idx, s in enumerate(batch_samples):
        prec_m = float(s["precursor_mz"])
        precursor_mz[b_idx] = prec_m
        pol = int(s["polarity"])
        polarity[b_idx] = pol

        p_list = s.get("peaks", [])[:max_peaks]
        nP = len(p_list)
        total_spec_tic = 0.0
        base_peak_idx = -1
        max_p_int = -1.0

        if nP > 0:
            for p_i, p in enumerate(p_list):
                pmz = float(p[0])
                pint = float(p[1])
                peak_mz[b_idx, p_i] = pmz
                peak_int[b_idx, p_i] = pint
                peak_mask[b_idx, p_i] = True
                total_spec_tic += pint
                if pint > max_p_int:
                    max_p_int = pint
                    base_peak_idx = p_i

        # Ground truth metadata
        gt_dict = s.get("ground_truth") or {}
        gt_name = str(gt_dict.get("name") or s.get("gt_class") or s.get("target") or "").strip()
        gt_lipid_id = str(gt_dict.get("lipid_id") or "").strip()
        gt_group_key = str(gt_dict.get("lipid_group_key") or "").strip()
        raw_gt_cls = gt_name.split()[0].split("(")[0].strip() if gt_name else ""
        norm_gt_cls = CLASS_SYNONYMS.get(raw_gt_cls, raw_gt_cls)

        gt_adduct_raw = gt_dict.get("adduct_type") or gt_lipid_id or gt_group_key or ""
        gt_adduct = normalize_adduct(gt_adduct_raw)
        gt_cls_p, gt_c, gt_u, gt_chains = parse_lipid_species(gt_lipid_id or gt_name)
        if not norm_gt_cls and gt_cls_p:
            norm_gt_cls = CLASS_SYNONYMS.get(gt_cls_p, gt_cls_p)
        gt_sub = str(gt_dict.get("subclass_name") or "").strip().lower()

        # CSA-only hard-negative representative selection.
        #
        # The explicit target signal (target_indices / is_ground_truth) is
        # authoritative.  Do not infer additional GT candidates merely because
        # they share a class and adduct: that can replace the authentic target
        # with an earlier, equally-scored sibling (observed on fa_b000_00050).
        #
        # For each target CSA keep the highest-scoring target representative.
        # For every non-target CSA keep the highest-scoring candidate.  A
        # target CSA is never represented by a non-target candidate.
        all_cands = s.get("candidates", [])
        target_indices = {
            int(i)
            for i in s.get("target_indices", [])
            if isinstance(i, (int, float)) and int(i) >= 0
        }

        def _csa_tuple(c: Dict[str, Any]) -> tuple[str, str, str]:
            csa_k = c.get("csa_key")
            if not isinstance(csa_k, (tuple, list)):
                csa_k = (c.get("class_key"), c.get("subclass_key"), c.get("adduct"))
            return (
                CLASS_SYNONYMS.get(str(csa_k[0]), str(csa_k[0])),
                str(csa_k[1]).strip().lower(),
                normalize_adduct(str(csa_k[2])),
            )

        def _score(c: Dict[str, Any]) -> float:
            try:
                return float(c.get("score", 0.0))
            except (TypeError, ValueError):
                return 0.0

        target_by_csa: dict[tuple[str, str, str], Dict[str, Any]] = {}
        competing_csa_best: dict[tuple[str, str, str], Dict[str, Any]] = {}
        explicit_target_seen = False

        for idx, c in enumerate(all_cands):
            csa_tuple = _csa_tuple(c)
            is_target = idx in target_indices or bool(c.get("is_ground_truth", False))
            explicit_target_seen = explicit_target_seen or is_target

            if is_target:
                current = target_by_csa.get(csa_tuple)
                if current is None or _score(c) > _score(current):
                    target_by_csa[csa_tuple] = c
            else:
                current = competing_csa_best.get(csa_tuple)
                if current is None or _score(c) > _score(current):
                    competing_csa_best[csa_tuple] = c

        # Fallback for old/experimental payloads without per-candidate target
        # flags: use an explicit CSA if one was stored, otherwise retain the
        # first candidate as a graph placeholder but leave it non-target.
        if not explicit_target_seen:
            gt_csa_raw = gt_dict.get("csa_key") or gt_dict.get("csa")
            gt_subclass = str(
                gt_dict.get("subclass_name")
                or gt_dict.get("subclass")
                or s.get("gt_subclass")
                or ""
            ).strip().lower()
            if gt_csa_raw:
                try:
                    gt_csa_tuple = tuple(gt_csa_raw)
                    gt_csa_tuple = (
                        CLASS_SYNONYMS.get(str(gt_csa_tuple[0]), str(gt_csa_tuple[0])),
                        str(gt_csa_tuple[1]).strip().lower(),
                        normalize_adduct(str(gt_csa_tuple[2])),
                    )
                    if gt_csa_tuple in competing_csa_best:
                        target_by_csa[gt_csa_tuple] = competing_csa_best.pop(gt_csa_tuple)
                except (TypeError, ValueError, IndexError):
                    pass
            elif gt_subclass:
                for csa_tuple, c in competing_csa_best.items():
                    if csa_tuple[0] == norm_gt_cls and csa_tuple[1] == gt_subclass:
                        target_by_csa[csa_tuple] = c
                        del competing_csa_best[csa_tuple]
                        break

        target_csa_keys = set(target_by_csa)
        cands = list(target_by_csa.values())
        # Keep the hardest competitor from every remaining CSA, then apply the
        # graph budget.  Targets are ordered first so they survive the budget.
        remaining = sorted(
            ((k, v) for k, v in competing_csa_best.items() if k not in target_by_csa),
            key=lambda kv: _score(kv[1]),
            reverse=True,
        )
        cands.extend(c for _, c in remaining)
        cands = cands[:max_cands_per_spec]
        if not cands and all_cands:
            cands = all_cands[:1]

        spec_targets_csa = []
        spec_targets_mol = []
        spec_targets_cls = []

        for c_i, c in enumerate(cands):
            g_idx = len(cand_uids)
            c_uid = f"{s['spectrum_uid']}_{c_i}"
            cand_uids.append(c_uid)
            graph_to_spectrum.append(b_idx)

            csa_k = c.get("csa_key")
            if not isinstance(csa_k, tuple):
                csa_k = (str(c.get("class_key")), str(c.get("subclass_key")), str(c.get("adduct")))
            norm_cand_cls = CLASS_SYNONYMS.get(csa_k[0], csa_k[0])
            csa_k = (norm_cand_cls, str(csa_k[1]), str(csa_k[2]))

            csa_tuple_key = (b_idx, csa_k)
            if csa_tuple_key not in csa_map:
                csa_idx = len(csa_keys)
                csa_map[csa_tuple_key] = csa_idx
                csa_keys.append(csa_k)
                csa_to_spectrum.append(b_idx)
                csa_baselines.append(float(c.get("score", 0.0)))
            else:
                csa_idx = csa_map[csa_tuple_key]

            graph_to_csa.append(csa_idx)
            baseline_scores.append(float(c.get("score", 0.0)))

            m_peaks = [p for p in c.get("matched_peaks", []) if 0 <= p < nP]
            if not legacy_mode:
                # Deterministic sorting by m/z guarantees permutation invariance (Experiment A)
                m_peaks = sorted(m_peaks, key=lambda p_idx: float(peak_mz[b_idx, p_idx].item()))
            cand_matched_peaks.append(m_peaks)

            # Strict Matched-only validation: candidates with 0 matched peaks are neural-invalid
            has_matches = (len(m_peaks) > 0)
            cand_neural_valids.append(has_matches)

            # Parse candidate fatty acyl chains
            chains_str_list = extract_candidate_chains(c) if extract_candidate_chains else []
            if not chains_str_list:
                chains_str_list = [f"{c_c}:{c_db}" for c_c, c_db in parse_chains(str(c.get("name", "")))]
            chains_parsed = [parse_chain_info(ch) for ch in chains_str_list]

            # 1. P nodes (Peaks matched by candidate)
            cand_p_nodes = []
            cand_f_nodes = []
            cand_f_mzs = []
            cand_f_chain_matches = []
            cand_frag_feats = []
            cand_matched_chains: Set[int] = set()
            cand_explained_int = 0.0

            for p_idx in m_peaks:
                p_node = global_node_offset
                global_node_offset += 1
                cand_p_nodes.append((p_node, p_idx))

                node_types.append(0)  # P
                node_graph_indices.append(g_idx)
                peak_globals.append(b_idx * max_peaks + p_idx)
                peak_node_indices.append(p_node)

            # 2. F nodes (Theoretical fragments matching peaks)
            for p_node, p_idx in cand_p_nodes:
                f_node = global_node_offset
                global_node_offset += 1
                cand_f_nodes.append(f_node)

                node_types.append(1)  # F
                node_graph_indices.append(g_idx)
                frag_node_indices.append(f_node)

                f_mz = float(peak_mz[b_idx, p_idx].item())
                f_int = float(peak_int[b_idx, p_idx].item())
                cand_explained_int += f_int
                cand_f_mzs.append(f_mz)

                frag_mz.append(f_mz)
                frag_delta.append(f_mz - prec_m)
                frag_charge.append(1 if pol >= 0 else -1)

                # Compute authentic 12-dim fragment chemical semantics
                sem_res = classify_peak_semantics(
                    mz=f_mz,
                    prec_mz=prec_m,
                    pol=pol,
                    class_key=csa_k[0],
                    adduct=csa_k[2],
                    chains_parsed=chains_parsed,
                )
                if len(sem_res) == 3:
                    f_attr, matched_ch, theo_matched = sem_res
                else:
                    f_attr, matched_ch = sem_res
                    theo_matched = 0.0

                frag_chem_attr.append(f_attr)
                cand_frag_feats.append(f_attr)
                cand_f_chain_matches.append(matched_ch)
                if matched_ch >= 0:
                    cand_matched_chains.add(matched_ch)

                # Match edges: P -> F (type 0) and F -> P (type 1)
                m_attr_idx = len(raw_match_attrs)
                if legacy_mode:
                    raw_match_attrs.append([f_int, 0.0])
                else:
                    # Normalized mass error [signed_ppm / tol, abs_ppm / tol, is_missing]
                    if theo_matched > 0.0:
                        diff_ppm = (f_mz - theo_matched) / max(theo_matched, 1.0) * 1e6
                        tol_p = 35.0
                        e_signed = max(-1.0, min(1.0, diff_ppm / tol_p))
                        e_abs = max(0.0, min(1.0, abs(diff_ppm) / tol_p))
                    else:
                        e_signed = 0.0
                        e_abs = 0.0
                    raw_match_attrs.append([e_signed, e_abs, 0.0])

                edge_src.append(p_node)
                edge_dst.append(f_node)
                edge_type.append(0)
                edge_attr_idx.append(m_attr_idx)

                edge_src.append(f_node)
                edge_dst.append(p_node)
                edge_type.append(1)
                edge_attr_idx.append(m_attr_idx)

            # 3. F <-> F parent mass difference edges (Neutral Losses)
            n_f = len(cand_f_nodes)
            if n_f >= 2:
                for i in range(n_f - 1):
                    f1 = cand_f_nodes[i]
                    f2 = cand_f_nodes[i + 1]
                    if legacy_mode:
                        dm = abs(frag_mz[f2 - global_node_offset + len(cand_f_nodes)] -
                                 frag_mz[f1 - global_node_offset + len(cand_f_nodes)])
                    else:
                        # Correct local fragment mass difference
                        dm = abs(cand_f_mzs[i + 1] - cand_f_mzs[i])

                    p_attr_idx = len(raw_parent_attrs)
                    raw_parent_attrs.append(torch.tensor([dm], dtype=torch.float32))

                    edge_src.append(f1)
                    edge_dst.append(f2)
                    edge_type.append(2)
                    edge_attr_idx.append(p_attr_idx)

                    edge_src.append(f2)
                    edge_dst.append(f1)
                    edge_type.append(3)
                    edge_attr_idx.append(p_attr_idx)

            # 4. R nodes (Chains parsed from candidate)
            cand_r_nodes = []
            for ch_str in chains_str_list:
                r_node = global_node_offset
                global_node_offset += 1
                cand_r_nodes.append(r_node)

                node_types.append(2)  # R
                node_graph_indices.append(g_idx)
                chain_node_indices.append(r_node)

                # Exact 10-dim chain chemical attributes
                desc = parse_chain_descriptors(ch_str)
                r_attr = [
                    desc["carbon"] / 40.0,
                    desc["double_bonds"] / 10.0,
                    desc["is_acyl"],
                    desc["is_sphingoid"],
                    desc["is_ether_alkyl"],
                    desc["is_ether_alkenyl"],
                    desc["is_dicarboxyl"],
                    desc["is_aldehyde"],
                    desc["hydroxyl_count"] / 3.0,
                    desc["parse_valid"],
                ]
                chain_chem_attr.append(r_attr)

            if legacy_mode:
                # Connect all F nodes to this R node (bipartite)
                for r_node in cand_r_nodes:
                    for f_node in cand_f_nodes:
                        c_attr_idx = len(raw_chain_attrs)
                        raw_chain_attrs.append([1.0, 0.0])

                        edge_src.append(f_node)
                        edge_dst.append(r_node)
                        edge_type.append(4)
                        edge_attr_idx.append(c_attr_idx)

                        edge_src.append(r_node)
                        edge_dst.append(f_node)
                        edge_type.append(5)
                        edge_attr_idx.append(c_attr_idx)
            else:
                # Selective authentic F-R chain connections
                for fi, f_node in enumerate(cand_f_nodes):
                    m_ch = cand_f_chain_matches[fi]
                    if 0 <= m_ch < len(cand_r_nodes):
                        r_node = cand_r_nodes[m_ch]
                        c_attr_idx = len(raw_chain_attrs)
                        raw_chain_attrs.append([1.0, 0.0])

                        edge_src.append(f_node)
                        edge_dst.append(r_node)
                        edge_type.append(4)
                        edge_attr_idx.append(c_attr_idx)

                        edge_src.append(r_node)
                        edge_dst.append(f_node)
                        edge_type.append(5)
                        edge_attr_idx.append(c_attr_idx)

            # 5. Compute candidate physical evidence completeness vector [6D]
            ev_vec = compute_candidate_evidence_vector(
                cand_frag_feats=cand_frag_feats,
                cand_matched_chains=cand_matched_chains,
                total_chains=len(chains_str_list),
                matched_peak_indices=m_peaks,
                base_peak_index=base_peak_idx,
                explained_intensity=cand_explained_int,
                total_spectrum_intensity=total_spec_tic,
            )
            cand_evidence_vectors.append(ev_vec)

            # Ground truth determination: 3-tier hierarchy (Molecular, CSA, Class)
            cand_name = str(c.get("name", "")).strip()
            c_cls_p, c_c, c_u, c_chains = parse_lipid_species(cand_name)
            cand_adduct = normalize_adduct(str(c.get("adduct", "")))

            # 1. Molecular match
            is_mol_gt = False
            if norm_cand_cls and norm_gt_cls and norm_cand_cls == norm_gt_cls:
                adduct_match = (not gt_adduct or not cand_adduct or cand_adduct == gt_adduct)
                if adduct_match:
                    if gt_chains and c_chains and gt_chains == c_chains:
                        is_mol_gt = True
                    elif gt_c > 0 and c_c == gt_c and c_u == gt_u:
                        is_mol_gt = True
                    elif cand_name.lower() == str(gt_dict.get("name", "")).strip().lower():
                        is_mol_gt = True

            # 2. CSA match.  When explicit per-candidate targets exist, use
            # exactly the target CSA representatives selected above.  The old
            # class+adduct fallback is retained only for truly unlabeled inputs;
            # applying it to labeled data marks sibling subclasses as GT.
            csa_compare = (norm_cand_cls, str(csa_k[1]).strip().lower(), cand_adduct)
            if explicit_target_seen or target_csa_keys:
                is_csa_gt = csa_compare in target_csa_keys
            else:
                is_csa_gt = False
                if bool(c.get("is_ground_truth", False)):
                    is_csa_gt = True
                elif norm_cand_cls and norm_gt_cls and norm_cand_cls == norm_gt_cls:
                    adduct_match = (not gt_adduct or not cand_adduct or cand_adduct == gt_adduct)
                    if adduct_match:
                        gt_sub = str(gt_dict.get("subclass_name") or gt_dict.get("subclass") or "").strip().lower()
                        cand_sub = str(c.get("subclass_key") or "").strip().lower()
                        if gt_sub and cand_sub and gt_sub != norm_gt_cls:
                            sub_match = (gt_sub == cand_sub or cand_sub in gt_sub or gt_sub in cand_sub)
                        else:
                            sub_match = True
                        if sub_match:
                            is_csa_gt = True

            # 3. Class match (Legacy permissive)
            is_cls_gt = (norm_cand_cls == norm_gt_cls) if norm_gt_cls else bool(c.get("is_ground_truth", False))

            if is_mol_gt and g_idx not in spec_targets_mol:
                spec_targets_mol.append(g_idx)
            if is_csa_gt and csa_idx not in spec_targets_csa:
                spec_targets_csa.append(csa_idx)
            if is_cls_gt and csa_idx not in spec_targets_cls:
                spec_targets_cls.append(csa_idx)

        # Select target indices for ranking loss / evaluation
        if legacy_mode:
            target_indices_per_spectrum.append(spec_targets_cls)
        else:
            target_indices_per_spectrum.append(spec_targets_csa)
        molecular_targets_per_spec.append(spec_targets_mol)
        csa_targets_per_spec.append(spec_targets_csa)
        class_targets_per_spec.append(spec_targets_cls)

    G = len(cand_uids)
    num_nodes = global_node_offset

    # Prepare Parent mass Fourier embeddings
    if raw_parent_attrs:
        parent_dms = torch.cat(raw_parent_attrs, dim=0)
        parent_attr_tensor = _FOURIER_ENC(parent_dms)
    else:
        parent_attr_tensor = torch.zeros((0, 32), dtype=torch.float32)

    gb = CandidateGraphBatch(
        num_graphs=G,
        candidate_uid=cand_uids,
        csa_keys=csa_keys,
        graph_to_csa=torch.tensor(graph_to_csa, dtype=torch.long),
        csa_to_spectrum=torch.tensor(csa_to_spectrum, dtype=torch.long),
        graph_to_spectrum=torch.tensor(graph_to_spectrum, dtype=torch.long),
        baseline_final_scores=torch.tensor(baseline_scores, dtype=torch.float32),
        baseline_orders=torch.zeros(G, dtype=torch.long),
        graph_neural_valid=torch.tensor(cand_neural_valids, dtype=torch.bool),
        graph_match_valid=torch.tensor(cand_neural_valids, dtype=torch.bool),
        evidence_vec=torch.tensor(cand_evidence_vectors, dtype=torch.float32),
        num_nodes=num_nodes,
        node_type=torch.tensor(node_types, dtype=torch.long) if node_types else torch.zeros(0, dtype=torch.long),
        node_graph_index=torch.tensor(node_graph_indices, dtype=torch.long) if node_graph_indices else torch.zeros(0, dtype=torch.long),
        peak_global_peak_idx=torch.tensor(peak_globals, dtype=torch.long) if peak_globals else torch.zeros(0, dtype=torch.long),
        peak_node_idx=torch.tensor(peak_node_indices, dtype=torch.long) if peak_node_indices else torch.zeros(0, dtype=torch.long),
        frag_mz=torch.tensor(frag_mz, dtype=torch.float64) if frag_mz else torch.zeros(0, dtype=torch.float64),
        frag_delta=torch.tensor(frag_delta, dtype=torch.float64) if frag_delta else torch.zeros(0, dtype=torch.float64),
        frag_charge=torch.tensor(frag_charge, dtype=torch.long) if frag_charge else torch.zeros(0, dtype=torch.long),
        frag_node_idx=torch.tensor(frag_node_indices, dtype=torch.long) if frag_node_indices else torch.zeros(0, dtype=torch.long),
        frag_chem_attr=torch.tensor(frag_chem_attr, dtype=torch.float32) if frag_chem_attr else torch.zeros((0, 12), dtype=torch.float32),
        chain_node_idx=torch.tensor(chain_node_indices, dtype=torch.long) if chain_node_indices else torch.zeros(0, dtype=torch.long),
        chain_chem_attr=torch.tensor(chain_chem_attr, dtype=torch.float32) if chain_chem_attr else torch.zeros((0, 10), dtype=torch.float32),
        edge_src=torch.tensor(edge_src, dtype=torch.long) if edge_src else torch.zeros(0, dtype=torch.long),
        edge_dst=torch.tensor(edge_dst, dtype=torch.long) if edge_dst else torch.zeros(0, dtype=torch.long),
        edge_type=torch.tensor(edge_type, dtype=torch.long) if edge_type else torch.zeros(0, dtype=torch.long),
        edge_raw_match_attr=torch.tensor(raw_match_attrs, dtype=torch.float32) if raw_match_attrs else torch.zeros((0, 3 if not legacy_mode else 2), dtype=torch.float32),
        edge_raw_parent_attr=parent_attr_tensor,
        edge_raw_chain_attr=torch.tensor(raw_chain_attrs, dtype=torch.float32) if raw_chain_attrs else torch.zeros((0, 2), dtype=torch.float32),
        edge_attr_idx=torch.tensor(edge_attr_idx, dtype=torch.long) if edge_attr_idx else torch.zeros(0, dtype=torch.long),
        cand_matched_peak_indices=cand_matched_peaks,
    )

    target_csa_mask = torch.zeros(len(csa_keys), dtype=torch.bool)
    for targets in target_indices_per_spectrum:
        for t in targets:
            if 0 <= t < len(csa_keys):
                target_csa_mask[t] = True

    return {
        "precursor_mz": precursor_mz,
        "polarity": polarity,
        "peak_mz": peak_mz,
        "peak_intensity": peak_int,
        "peak_mask": peak_mask,
        "graph_batch": gb,
        "csa_baselines": torch.tensor(csa_baselines, dtype=torch.float64),
        "target_indices_per_spectrum": target_indices_per_spectrum,
        "target_csa_mask": target_csa_mask,
        "molecular_targets_per_spectrum": molecular_targets_per_spec,
        "csa_targets_per_spectrum": csa_targets_per_spec,
        "class_targets_per_spectrum": class_targets_per_spec,
        "spectrum_uids": [s["spectrum_uid"] for s in batch_samples],
    }

    G = len(cand_uids)
    num_nodes = global_node_offset

    # Prepare Parent mass Fourier embeddings
    if raw_parent_attrs:
        parent_dms = torch.cat(raw_parent_attrs, dim=0)
        parent_attr_tensor = _FOURIER_ENC(parent_dms)
    else:
        parent_attr_tensor = torch.zeros((0, 32), dtype=torch.float32)

    gb = CandidateGraphBatch(
        num_graphs=G,
        candidate_uid=cand_uids,
        csa_keys=csa_keys,
        graph_to_csa=torch.tensor(graph_to_csa, dtype=torch.long),
        csa_to_spectrum=torch.tensor(csa_to_spectrum, dtype=torch.long),
        graph_to_spectrum=torch.tensor(graph_to_spectrum, dtype=torch.long),
        baseline_final_scores=torch.tensor(baseline_scores, dtype=torch.float32),
        baseline_orders=torch.zeros(G, dtype=torch.long),
        graph_neural_valid=torch.tensor(cand_neural_valids, dtype=torch.bool),
        graph_match_valid=torch.tensor(cand_neural_valids, dtype=torch.bool),
        evidence_vec=torch.tensor(cand_evidence_vectors, dtype=torch.float32),
        num_nodes=num_nodes,
        node_type=torch.tensor(node_types, dtype=torch.long) if node_types else torch.zeros(0, dtype=torch.long),
        node_graph_index=torch.tensor(node_graph_indices, dtype=torch.long) if node_graph_indices else torch.zeros(0, dtype=torch.long),
        peak_global_peak_idx=torch.tensor(peak_globals, dtype=torch.long) if peak_globals else torch.zeros(0, dtype=torch.long),
        peak_node_idx=torch.tensor(peak_node_indices, dtype=torch.long) if peak_node_indices else torch.zeros(0, dtype=torch.long),
        frag_mz=torch.tensor(frag_mz, dtype=torch.float64) if frag_mz else torch.zeros(0, dtype=torch.float64),
        frag_delta=torch.tensor(frag_delta, dtype=torch.float64) if frag_delta else torch.zeros(0, dtype=torch.float64),
        frag_charge=torch.tensor(frag_charge, dtype=torch.long) if frag_charge else torch.zeros(0, dtype=torch.long),
        frag_node_idx=torch.tensor(frag_node_indices, dtype=torch.long) if frag_node_indices else torch.zeros(0, dtype=torch.long),
        frag_chem_attr=torch.tensor(frag_chem_attr, dtype=torch.float32) if frag_chem_attr else torch.zeros((0, 12), dtype=torch.float32),
        chain_node_idx=torch.tensor(chain_node_indices, dtype=torch.long) if chain_node_indices else torch.zeros(0, dtype=torch.long),
        chain_chem_attr=torch.tensor(chain_chem_attr, dtype=torch.float32) if chain_chem_attr else torch.zeros((0, 10), dtype=torch.float32),
        edge_src=torch.tensor(edge_src, dtype=torch.long) if edge_src else torch.zeros(0, dtype=torch.long),
        edge_dst=torch.tensor(edge_dst, dtype=torch.long) if edge_dst else torch.zeros(0, dtype=torch.long),
        edge_type=torch.tensor(edge_type, dtype=torch.long) if edge_type else torch.zeros(0, dtype=torch.long),
        edge_raw_match_attr=torch.tensor(raw_match_attrs, dtype=torch.float32) if raw_match_attrs else torch.zeros((0, 2), dtype=torch.float32),
        edge_raw_parent_attr=parent_attr_tensor,
        edge_raw_chain_attr=torch.tensor(raw_chain_attrs, dtype=torch.float32) if raw_chain_attrs else torch.zeros((0, 2), dtype=torch.float32),
        edge_attr_idx=torch.tensor(edge_attr_idx, dtype=torch.long) if edge_attr_idx else torch.zeros(0, dtype=torch.long),
        cand_matched_peak_indices=cand_matched_peaks,
    )

    target_csa_mask = torch.zeros(len(csa_keys), dtype=torch.bool)
    for targets in target_indices_per_spectrum:
        for t in targets:
            if 0 <= t < len(csa_keys):
                target_csa_mask[t] = True

    return {
        "precursor_mz": precursor_mz,
        "polarity": polarity,
        "peak_mz": peak_mz,
        "peak_intensity": peak_int,
        "peak_mask": peak_mask,
        "graph_batch": gb,
        "csa_baselines": torch.tensor(csa_baselines, dtype=torch.float64),
        "target_indices_per_spectrum": target_indices_per_spectrum,
        "target_csa_mask": target_csa_mask,
        "spectrum_uids": [s["spectrum_uid"] for s in batch_samples],
    }
