"""Dataset and batch collator for Candidate Relation Reranker."""
from __future__ import annotations

import json
import hashlib
import pickle
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Sequence

import torch
from torch import BoolTensor, LongTensor, Tensor
from torch.utils.data import Dataset

from .audit import audit_evidence_snapshot
from .config import BudgetConfig, RerankConfig
from .evidence import CandidateRecord, EvidenceSnapshot, PeakRecord, SpectrumRecord
from .graph import CandidateGraphBatch, CandidateLocalGraph, build_candidate_local_graph, collate_candidate_graphs
from .mass_encoding import MassFourierEncoder
from .loss import check_sample_validity
from .labels import ReferenceLabel, molecular_identity, candidate_molecular_identity


@dataclass
class SpectrumBatchData:
    """Collated batch for CandidateRelationReranker forward pass."""

    spectrum_uids: list[str]
    precursor_mz: Tensor          # [B]
    polarity: LongTensor          # [B]
    peak_mz: Tensor               # [B, N_max]
    peak_intensity: Tensor        # [B, N_max]
    peak_mask: BoolTensor         # [B, N_max]

    graph_batch: CandidateGraphBatch
    csa_baseline_scores: Tensor   # [num_csas]

    # Target info for training
    true_csas: list[tuple[str, str, str] | list[tuple[str, str, str]] | None]
    target_indices_per_spectrum: list[list[int]]
    is_valid_for_loss: list[bool]
    audit_reasons: list[str]
    cand_baseline_scores: Tensor | None = None  # [G] individual candidate baseline scores
    molecular_target_indices_per_spectrum: list[list[int]] | None = None
    molecular_label_available: list[bool] | None = None



def _select_budgeted_candidates(
    snapshot: EvidenceSnapshot,
    budget: BudgetConfig,
) -> tuple[list[CandidateRecord], dict[tuple[str, str, str], float]]:
    """Select top CSAs and top candidates per CSA according to budget constraints.
    
    Returns:
        selected_candidates: list of CandidateRecord within budget
        csa_best_baseline: dict mapping each selected csa_key to max baseline score
    """
    # Group materialized candidates by csa_key
    csa_to_cands: dict[tuple[str, str, str], list[CandidateRecord]] = {}
    for cand in snapshot.materialized_candidates:
        csa_to_cands.setdefault(cand.csa_key, []).append(cand)

    # Calculate best baseline score per CSA from full pool (candidate_inventory if available, else materialized)
    csa_best_score: dict[tuple[str, str, str], float] = {}
    if snapshot.candidate_inventory:
        for csum in snapshot.candidate_inventory:
            csa_key = tuple(csum.csa_key) if isinstance(csum.csa_key, (list, tuple)) else csum.csa_key
            score = float(csum.baseline_final_score)
            if csa_key not in csa_best_score or score > csa_best_score[csa_key]:
                csa_best_score[csa_key] = score
    for csa, cands in csa_to_cands.items():
        if csa not in csa_best_score:
            csa_best_score[csa] = max(c.baseline_final_score for c in cands)

    # Sort CSAs descending by best score, break ties by first appearance
    sorted_csas = sorted(
        csa_best_score.keys(),
        key=lambda k: csa_best_score[k],
        reverse=True,
    )
    if budget.max_csa_per_spectrum > 0:
        sorted_csas = sorted_csas[: budget.max_csa_per_spectrum]

    selected_csa_set = set(sorted_csas)

    # For each selected CSA, sort candidates descending by baseline score and take top M
    selected_cands: list[CandidateRecord] = []
    csa_baseline_scores: dict[tuple[str, str, str], float] = {}

    for csa in sorted_csas:
        cands = list(csa_to_cands.get(csa, []))
        # Preserve baseline eligibility when the evidence budget is smaller than
        # the requested scoring budget. An unmaterialized hypothesis has no
        # neural evidence; it remains a baseline candidate, never a fake match.
        present_uids = {c.candidate_uid for c in cands}
        for summary in snapshot.candidate_inventory:
            if summary.csa_key == csa and summary.candidate_uid not in present_uids:
                cands.append(CandidateRecord(
                    candidate_uid=summary.candidate_uid, rule_uid="",
                    csa_key=summary.csa_key, isotope_state="", option_indices=(),
                    modification_state=(), composition_only=False,
                    baseline_final_score=summary.baseline_final_score,
                    baseline_order=summary.baseline_order, fragments=[],
                    chain_bindings=summary.chain_bindings,
                ))
                present_uids.add(summary.candidate_uid)
        # Sort candidates descending by score, ascending by order
        cands_sorted = sorted(cands, key=lambda c: (c.baseline_final_score, -c.baseline_order), reverse=True)
        if budget.max_chain_candidates_per_csa > 0:
            cands_sorted = cands_sorted[: budget.max_chain_candidates_per_csa]
        selected_cands.extend(cands_sorted)
        csa_baseline_scores[csa] = csa_best_score[csa]

    return selected_cands, csa_baseline_scores


class EvidenceDataset(Dataset):
    """PyTorch Dataset loading EvidenceSnapshots for reranker training and evaluation."""

    def __init__(
        self,
        snapshots: Sequence[EvidenceSnapshot] | Sequence[Path | str],
        labels: dict[str, tuple[str, str, str] | list[tuple[str, str, str]]] | None = None,
        budget: BudgetConfig | None = None,
        expected_library_sha256: str | None = None,
        require_semantics: bool = False,
        expected_evidence_hashes: dict[str, str] | None = None,
        lmdb_path: Path | str | None = None,
        precomputed_lmdb_path: Path | str | None = None,
        in_memory: bool = False,
    ) -> None:
        self.items = list(snapshots)
        self.labels = labels or {}
        self.budget = budget or BudgetConfig()
        self.expected_library_sha256 = expected_library_sha256
        self.require_semantics = require_semantics
        self.expected_evidence_hashes = expected_evidence_hashes

        # LMDB cache configuration
        self.lmdb_path = Path(lmdb_path).resolve() if lmdb_path else None
        if self.lmdb_path is None and self.items and isinstance(self.items[0], (str, Path)):
            p0 = Path(self.items[0])
            candidate1 = p0.parent.with_suffix(".lmdb")
            candidate2 = p0.parent / "evidence.lmdb"
            if candidate1.exists():
                self.lmdb_path = candidate1
            elif candidate2.exists():
                self.lmdb_path = candidate2

        # Precomputed graphs LMDB configuration
        self.precomputed_lmdb_path = Path(precomputed_lmdb_path).resolve() if precomputed_lmdb_path else None
        if self.precomputed_lmdb_path is None and self.items and isinstance(self.items[0], (str, Path)):
            p0 = Path(self.items[0])
            p_cand1 = p0.parent / "precomputed_graphs.lmdb"
            p_cand2 = p0.parent.parent / "precomputed_graphs.lmdb"
            if p_cand1.exists():
                self.precomputed_lmdb_path = p_cand1
            elif p_cand2.exists():
                self.precomputed_lmdb_path = p_cand2
        elif self.precomputed_lmdb_path is None and self.lmdb_path:
            p_cand = self.lmdb_path.parent / "precomputed_graphs.lmdb"
            if p_cand.exists():
                self.precomputed_lmdb_path = p_cand

        self.is_precomputed = bool(
            self.precomputed_lmdb_path
            and self.precomputed_lmdb_path.exists()
            and (self.precomputed_lmdb_path / "data.mdb").exists()
        )
        self.in_memory = in_memory
        self._in_memory_records: dict[str, dict[str, Any]] | None = None

        self._lmdb_env = None
        self._lmdb_txn = None
        self._precomputed_env = None
        self._precomputed_txn = None

        if self.in_memory and self.is_precomputed:
            self._load_all_precomputed_into_memory()

    def _load_all_precomputed_into_memory(self) -> None:
        """Preload all precomputed spectrum graphs into RAM for 0.00ms I/O during training."""
        if not self.is_precomputed:
            return
        import lmdb
        t0 = time.time()
        print(f"[EvidenceDataset] Loading precomputed graphs into RAM from {self.precomputed_lmdb_path}...")
        env = lmdb.open(str(self.precomputed_lmdb_path), readonly=True, lock=False, readahead=True, meminit=False)
        self._in_memory_records = {}
        with env.begin() as txn:
            for item in self.items:
                uid = Path(item).name.removesuffix(".evidence.json") if isinstance(item, (str, Path)) else str(item)
                val = txn.get(uid.encode("utf-8"))
                if val is not None:
                    self._in_memory_records[uid] = pickle.loads(val)
        env.close()
        print(f"[EvidenceDataset] Preloaded {len(self._in_memory_records)} records into RAM in {time.time() - t0:.2f}s.")

    def _init_lmdb(self) -> None:
        if self._lmdb_env is None and self.lmdb_path is not None and self.lmdb_path.exists():
            try:
                import lmdb

                self._lmdb_env = lmdb.open(
                    str(self.lmdb_path),
                    readonly=True,
                    lock=False,
                    readahead=False,
                    meminit=False,
                    max_readers=256,
                )
                self._lmdb_txn = self._lmdb_env.begin(buffers=False)
            except Exception:
                self._lmdb_env = None
                self._lmdb_txn = None

        if self._precomputed_env is None and self.is_precomputed and self.precomputed_lmdb_path is not None:
            try:
                import lmdb

                self._precomputed_env = lmdb.open(
                    str(self.precomputed_lmdb_path),
                    readonly=True,
                    lock=False,
                    readahead=False,
                    meminit=False,
                    max_readers=256,
                )
                self._precomputed_txn = self._precomputed_env.begin(buffers=False)
            except Exception:
                self._precomputed_env = None
                self._precomputed_txn = None

    def __len__(self) -> int:
        return len(self.items)

    def _get_snapshot(self, idx: int) -> EvidenceSnapshot:
        item = self.items[idx]
        if isinstance(item, EvidenceSnapshot):
            return item

        # 1. Try reading from LMDB cache
        if self.lmdb_path is not None:
            if self._lmdb_env is None:
                self._init_lmdb()
            if self._lmdb_txn is not None:
                uid = Path(item).name.removesuffix(".evidence.json") if isinstance(item, (str, Path)) else str(item)
                val = self._lmdb_txn.get(uid.encode("utf-8"))
                if val is not None:
                    unpickled = pickle.loads(val)
                    if isinstance(unpickled, tuple) and len(unpickled) == 2 and isinstance(unpickled[0], EvidenceSnapshot):
                        snapshot, raw_sha256 = unpickled
                    else:
                        snapshot, raw_sha256 = unpickled, None
                    if self.expected_evidence_hashes is not None and raw_sha256 is not None:
                        if self.expected_evidence_hashes.get(uid) != raw_sha256:
                            raise ValueError("Evidence content changed after freeze")
                    return snapshot

        # 2. Fallback to direct file read
        p = Path(item)
        try:
            raw = p.read_bytes()
            if self.expected_evidence_hashes is not None:
                uid = p.name.removesuffix(".evidence.json")
                if self.expected_evidence_hashes.get(uid) != hashlib.sha256(raw).hexdigest():
                    raise ValueError("Evidence content changed after freeze")
            data = json.loads(raw)
            return EvidenceSnapshot.from_dict(data)
        except Exception as e:
            raise ValueError(f"Cannot read evidence {p}: {e}; no sample substitution is permitted") from e

    def close(self) -> None:
        if self._lmdb_txn is not None:
            try:
                self._lmdb_txn.abort()
            except Exception:
                pass
            self._lmdb_txn = None
        if self._lmdb_env is not None:
            try:
                self._lmdb_env.close()
            except Exception:
                pass
            self._lmdb_env = None

        if self._precomputed_txn is not None:
            try:
                self._precomputed_txn.abort()
            except Exception:
                pass
            self._precomputed_txn = None
        if self._precomputed_env is not None:
            try:
                self._precomputed_env.close()
            except Exception:
                pass
            self._precomputed_env = None

    def __del__(self) -> None:
        self.close()

    def __getstate__(self):
        state = self.__dict__.copy()
        state["_lmdb_env"] = None
        state["_lmdb_txn"] = None
        state["_precomputed_env"] = None
        state["_precomputed_txn"] = None
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._lmdb_env = None
        self._lmdb_txn = None
        self._precomputed_env = None
        self._precomputed_txn = None

    def __getitem__(self, idx: int) -> tuple[Any, ...]:
        uid = (
            Path(self.items[idx]).name.removesuffix(".evidence.json")
            if isinstance(self.items[idx], (str, Path))
            else str(self.items[idx])
        )

        # Fast path: precomputed spectrum graph cache
        if self.is_precomputed:
            precomputed_dict = None
            if self._in_memory_records is not None and uid in self._in_memory_records:
                precomputed_dict = self._in_memory_records[uid]
            else:
                if self._precomputed_env is None:
                    self._init_lmdb()
                if self._precomputed_txn is not None:
                    val = self._precomputed_txn.get(uid.encode("utf-8"))
                    if val is not None:
                        precomputed_dict = pickle.loads(val)

            if precomputed_dict is not None:
                spec_uid = precomputed_dict.get("spectrum_uid", uid)
                true_csa = None
                if isinstance(self.labels, dict):
                    true_csa = self.labels.get(spec_uid) or self.labels.get(uid)
                elif isinstance(self.labels, (list, tuple)) and idx < len(self.labels):
                    true_csa = self.labels[idx]

                if true_csa is None and "true_csa" in precomputed_dict:
                    true_csa = precomputed_dict["true_csa"]
                return precomputed_dict, true_csa

        # Fallback: dynamic candidate graph construction
        snapshot = self._get_snapshot(idx)
        if self.expected_library_sha256 and snapshot.library_sha256 != self.expected_library_sha256:
            raise ValueError(f"Evidence library mismatch for {snapshot.spectrum.spectrum_uid}")
        if self.require_semantics:
            for candidate in snapshot.materialized_candidates:
                for fragment in candidate.fragments:
                    if fragment.generation_status in ("generated", "applicable") and not fragment.semantics:
                        raise ValueError("Evidence lacks frozen fragment semantics; rebuild evidence")
        selected_cands, csa_baseline_scores = _select_budgeted_candidates(snapshot, self.budget)

        if isinstance(self.labels, dict):
            true_csa = self.labels.get(snapshot.spectrum.spectrum_uid)
            if true_csa is None and "record_uid" in snapshot.spectrum.metadata:
                true_csa = self.labels.get(snapshot.spectrum.metadata["record_uid"])
        elif isinstance(self.labels, (list, tuple)) and idx < len(self.labels):
            true_csa = self.labels[idx]
        else:
            true_csa = None

        if true_csa is None and "true_csa" in snapshot.spectrum.metadata:
            meta_csa = snapshot.spectrum.metadata["true_csa"]
            if isinstance(meta_csa, (list, tuple)) and len(meta_csa) == 3:
                true_csa = (str(meta_csa[0]), str(meta_csa[1]), str(meta_csa[2]))

        return snapshot, selected_cands, csa_baseline_scores, true_csa


def collate_precomputed_batch(items: list[tuple[dict[str, Any], Any]]) -> SpectrumBatchData:
    """Ultra-fast batch collation for precomputed spectrum graphs (~2.28 ms per 256-batch)."""
    B = len(items)
    if B == 0:
        raise ValueError("Cannot collate empty batch")

    max_peaks = max(len(it["peak_mzs"]) for it, _ in items)
    N_max = max(1, max_peaks)

    peak_mz_t = torch.zeros((B, N_max), dtype=torch.float64)
    peak_int_t = torch.zeros((B, N_max), dtype=torch.float32)
    peak_mask_t = torch.zeros((B, N_max), dtype=torch.bool)

    precursor_mzs: list[float] = []
    polarities: list[int] = []
    spectrum_uids: list[str] = []
    csa_keys_list: list[tuple[str, str, str]] = []
    csa_to_spectrum_list: list[int] = []
    graph_to_csa_list: list[int] = []
    graph_to_spectrum_list: list[Tensor] = []

    csa_map: dict[tuple[int, tuple[str, str, str]], int] = {}
    csa_baseline_scores_list: list[float] = []

    node_graph_indices_list: list[Tensor] = []
    node_types_list: list[Tensor] = []
    peak_globals_list: list[Tensor] = []
    peak_node_indices_list: list[Tensor] = []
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

    cand_uids: list[str] = []
    baseline_scores_list: list[Tensor] = []
    baseline_orders_list: list[Tensor] = []
    neural_valids_list: list[Tensor] = []
    cand_matched_peak_indices: list[list[int]] = []

    molecular_targets: list[list[int]] = []
    molecular_available: list[bool] = []
    true_csas: list[Any] = []

    cur_graph_offset = 0
    cur_node_offset = 0
    attr_match_offset = 0
    attr_parent_offset = 0
    attr_chain_offset = 0

    for b_idx, (it, true_csa) in enumerate(items):
        spectrum_uids.append(it["spectrum_uid"])
        precursor_mzs.append(it["precursor_mz"])
        polarities.append(it["polarity"])

        # Peaks
        mzs = it["peak_mzs"]
        ints = it["peak_ints"]
        nP = len(mzs)
        if nP > 0:
            peak_mz_t[b_idx, :nP] = torch.from_numpy(mzs)
            peak_int_t[b_idx, :nP] = torch.from_numpy(ints)
            peak_mask_t[b_idx, :nP] = True

        spec_peak_base = b_idx * N_max
        gd = it["graph_dict"]
        Gb = gd["num_graphs"]
        Nb = gd["num_nodes"]

        # Graph mappings
        graph_to_spectrum_list.append(torch.full((Gb,), b_idx, dtype=torch.long))
        cand_uids.extend(gd["candidate_uid"])
        baseline_scores_list.append(torch.from_numpy(gd["baseline_final_scores"]))
        baseline_orders_list.append(torch.from_numpy(gd["baseline_orders"]))
        neural_valids_list.append(torch.from_numpy(gd["graph_neural_valid"]))
        cand_matched_peak_indices.extend(gd["cand_matched_peak_indices"])

        csa_keys = gd["csa_keys"]
        graph_to_csa = gd["graph_to_csa"]
        for g_rel_idx in range(Gb):
            csa_key = csa_keys[int(graph_to_csa[g_rel_idx])]
            csa_id_key = (b_idx, csa_key)
            if csa_id_key not in csa_map:
                csa_map[csa_id_key] = len(csa_map)
                csa_keys_list.append(csa_key)
                csa_to_spectrum_list.append(b_idx)
                csa_baseline_scores_list.append(it["csa_baselines"].get(csa_key, 0.0))
            graph_to_csa_list.append(csa_map[csa_id_key])

        # Nodes
        if Nb > 0:
            node_types_list.append(torch.from_numpy(gd["node_type"]))
            node_graph_indices_list.append(torch.from_numpy(gd["node_graph_index"]) + cur_graph_offset)

        p_raw = gd["peak_global_peak_idx"]
        if p_raw.size > 0:
            peak_globals_list.append(torch.from_numpy(p_raw) + spec_peak_base)
            peak_node_indices_list.append(torch.from_numpy(gd["peak_node_idx"]) + cur_node_offset)

        f_idx = gd["frag_node_idx"]
        if f_idx.size > 0:
            frag_node_indices_list.append(torch.from_numpy(f_idx) + cur_node_offset)
            frag_mz_list.append(torch.from_numpy(gd["frag_mz"]))
            frag_delta_list.append(torch.from_numpy(gd["frag_delta"]))
            frag_charge_list.append(torch.from_numpy(gd["frag_charge"]))
            frag_chem_attrs_list.append(torch.from_numpy(gd["frag_chem_attr"]))

        c_idx = gd["chain_node_idx"]
        if c_idx.size > 0:
            chain_node_indices_list.append(torch.from_numpy(c_idx) + cur_node_offset)
            chain_chem_attrs_list.append(torch.from_numpy(gd["chain_chem_attr"]))

        # Edges
        m_attr = gd["edge_raw_match_attr"]
        p_attr = gd["edge_raw_parent_attr"]
        c_attr = gd["edge_raw_chain_attr"]
        Em = m_attr.shape[0]
        Ep = p_attr.shape[0]
        Ec = c_attr.shape[0]

        e_src = gd["edge_src"]
        if e_src.size > 0:
            edge_src_list.append(torch.from_numpy(e_src) + cur_node_offset)
            edge_dst_list.append(torch.from_numpy(gd["edge_dst"]) + cur_node_offset)
            e_type = torch.from_numpy(gd["edge_type"])
            edge_type_list.append(e_type)

            m_mask = (e_type == 0) | (e_type == 1)
            p_mask = (e_type == 2) | (e_type == 3)
            c_mask = (e_type == 4) | (e_type == 5)

            new_attr_idx = torch.from_numpy(gd["edge_attr_idx"]).clone()
            new_attr_idx[m_mask] += attr_match_offset
            new_attr_idx[p_mask] += attr_parent_offset
            new_attr_idx[c_mask] += attr_chain_offset
            edge_attr_idx_list.append(new_attr_idx)

        if Em > 0:
            match_attrs_list.append(torch.from_numpy(m_attr))
            attr_match_offset += Em
        if Ep > 0:
            parent_attrs_list.append(torch.from_numpy(p_attr))
            attr_parent_offset += Ep
        if Ec > 0:
            chain_attrs_list.append(torch.from_numpy(c_attr))
            attr_chain_offset += Ec

        # Molecular targets
        selected_cands = it["selected_cands"]
        label = true_csa if isinstance(true_csa, ReferenceLabel) else None
        truth_identity = molecular_identity(label.chains) if label else None
        molecular_targets.append([
            cur_graph_offset + j
            for j, cand in enumerate(selected_cands)
            if label
            and cand["csa_key"] == label.csa
            and truth_identity is not None
            and candidate_molecular_identity(cand) == truth_identity
        ])
        molecular_available.append(bool(label and truth_identity is not None))
        true_csas.append(label.csa if label else true_csa)

        cur_graph_offset += Gb
        cur_node_offset += Nb

    merged_graph_batch = CandidateGraphBatch(
        num_graphs=cur_graph_offset,
        graph_to_spectrum=torch.cat(graph_to_spectrum_list),
        graph_to_csa=torch.tensor(graph_to_csa_list, dtype=torch.long),
        candidate_uid=cand_uids,
        csa_keys=csa_keys_list,
        csa_to_spectrum=torch.tensor(csa_to_spectrum_list, dtype=torch.long),
        baseline_final_scores=torch.cat(baseline_scores_list),
        baseline_orders=torch.cat(baseline_orders_list),
        graph_neural_valid=torch.cat(neural_valids_list),
        graph_theory_valid=torch.cat(neural_valids_list),
        graph_match_valid=torch.tensor([len(m) > 0 for m in cand_matched_peak_indices], dtype=torch.bool),
        graph_chain_valid=torch.cat(neural_valids_list),
        num_nodes=cur_node_offset,
        node_type=torch.cat(node_types_list) if node_types_list else torch.zeros(0, dtype=torch.long),
        node_graph_index=torch.cat(node_graph_indices_list) if node_graph_indices_list else torch.zeros(0, dtype=torch.long),
        peak_global_peak_idx=torch.cat(peak_globals_list) if peak_globals_list else torch.zeros(0, dtype=torch.long),
        peak_node_idx=torch.cat(peak_node_indices_list) if peak_node_indices_list else torch.zeros(0, dtype=torch.long),
        frag_mz=torch.cat(frag_mz_list) if frag_mz_list else torch.zeros(0, dtype=torch.float64),
        frag_delta=torch.cat(frag_delta_list) if frag_delta_list else torch.zeros(0, dtype=torch.float64),
        frag_charge=torch.cat(frag_charge_list) if frag_charge_list else torch.zeros(0, dtype=torch.long),
        frag_node_idx=torch.cat(frag_node_indices_list) if frag_node_indices_list else torch.zeros(0, dtype=torch.long),
        frag_chem_attr=torch.cat(frag_chem_attrs_list, dim=0) if frag_chem_attrs_list else torch.zeros((0, 12), dtype=torch.float32),
        chain_node_idx=torch.cat(chain_node_indices_list) if chain_node_indices_list else torch.zeros(0, dtype=torch.long),
        chain_chem_attr=torch.cat(chain_chem_attrs_list, dim=0) if chain_chem_attrs_list else torch.zeros((0, 10), dtype=torch.float32),
        edge_src=torch.cat(edge_src_list) if edge_src_list else torch.zeros(0, dtype=torch.long),
        edge_dst=torch.cat(edge_dst_list) if edge_dst_list else torch.zeros(0, dtype=torch.long),
        edge_type=torch.cat(edge_type_list) if edge_type_list else torch.zeros(0, dtype=torch.long),
        edge_raw_match_attr=torch.cat(match_attrs_list, dim=0) if match_attrs_list else torch.zeros((0, match_attrs_list[0].shape[-1] if match_attrs_list else 3), dtype=torch.float32),
        edge_raw_parent_attr=torch.cat(parent_attrs_list, dim=0) if parent_attrs_list else torch.zeros((0, 32), dtype=torch.float32),
        edge_raw_chain_attr=torch.cat(chain_attrs_list, dim=0) if chain_attrs_list else torch.zeros((0, 2), dtype=torch.float32),
        edge_attr_idx=torch.cat(edge_attr_idx_list) if edge_attr_idx_list else torch.zeros(0, dtype=torch.long),
        cand_matched_peak_indices=cand_matched_peak_indices,
    )

    is_valid_for_loss = []
    audit_reasons = []
    target_indices_per_spec = []
    for b_idx in range(B):
        mask = merged_graph_batch.csa_to_spectrum == b_idx
        csa_indices = torch.nonzero(mask, as_tuple=False).squeeze(-1).tolist()
        spec_csa_keys = [merged_graph_batch.csa_keys[i] for i in csa_indices]
        true_csa = true_csas[b_idx]
        val = check_sample_validity(spec_csa_keys, true_csa)
        is_valid_for_loss.append(val.is_valid)
        audit_reasons.append(val.audit_reason)
        abs_targets = [csa_indices[rel_i] for rel_i in val.target_indices]
        target_indices_per_spec.append(abs_targets)

    return SpectrumBatchData(
        spectrum_uids=spectrum_uids,
        precursor_mz=torch.tensor(precursor_mzs, dtype=torch.float64),
        polarity=torch.tensor(polarities, dtype=torch.long),
        peak_mz=peak_mz_t,
        peak_intensity=peak_int_t,
        peak_mask=peak_mask_t,
        graph_batch=merged_graph_batch,
        csa_baseline_scores=torch.tensor(csa_baseline_scores_list, dtype=torch.float64),
        cand_baseline_scores=merged_graph_batch.baseline_final_scores,
        true_csas=true_csas,
        target_indices_per_spectrum=target_indices_per_spec,
        is_valid_for_loss=is_valid_for_loss,
        audit_reasons=audit_reasons,
        molecular_target_indices_per_spectrum=molecular_targets,
        molecular_label_available=molecular_available,
    )


def collate_evidence_batch(
    batch_items: list[Any],
    budget: BudgetConfig | None = None,
) -> SpectrumBatchData:
    """Collate a batch of spectra and their candidate graphs."""
    B = len(batch_items)
    if B == 0:
        raise ValueError("Cannot collate empty batch")

    # Fast path: precomputed spectrum graphs
    if isinstance(batch_items[0], (tuple, list)) and len(batch_items[0]) == 2 and isinstance(batch_items[0][0], dict) and "graph_dict" in batch_items[0][0]:
        return collate_precomputed_batch(batch_items)

    spectrum_uids: list[str] = []
    precursor_mzs: list[float] = []
    polarities: list[int] = []

    parent_fourier_encoder = MassFourierEncoder(n_pairs=16, lambda_min=0.001, lambda_max=2000.0)

    # Spectrum peak padding
    all_peaks: list[list[PeakRecord]] = []
    max_peaks = 0

    for snapshot, _, _, _ in batch_items:
        spec = snapshot.spectrum
        spectrum_uids.append(spec.spectrum_uid)
        precursor_mzs.append(float(spec.precursor_mz))
        polarities.append(int(spec.polarity))

        peaks = list(spec.peaks)
        if budget and budget.max_encoder_peaks > 0 and len(peaks) > budget.max_encoder_peaks:
            # Keep top intensity peaks
            peaks = sorted(peaks, key=lambda p: p.intensity, reverse=True)[: budget.max_encoder_peaks]
            peaks.sort(key=lambda p: p.mz)
        all_peaks.append(peaks)
        if len(peaks) > max_peaks:
            max_peaks = len(peaks)

    # Pad peaks to max_peaks (at least 1)
    N_max = max(1, max_peaks)
    peak_mz_t = torch.zeros((B, N_max), dtype=torch.float64)
    peak_int_t = torch.zeros((B, N_max), dtype=torch.float32)
    peak_mask_t = torch.zeros((B, N_max), dtype=torch.bool)

    spectrum_peak_offsets: list[int] = []
    all_graphs: list[CandidateLocalGraph] = []
    graph_spectrum_indices: list[int] = []

    true_csas: list[Any] = []
    molecular_targets: list[list[int]] = []
    molecular_available: list[bool] = []
    target_indices_per_spec: list[list[int]] = []
    is_valid_for_loss: list[bool] = []
    audit_reasons: list[str] = []

    csa_baseline_scores_list: list[float] = []

    for b_idx, (snapshot, selected_cands, csa_baselines, true_csa) in enumerate(batch_items):
        peaks = all_peaks[b_idx]
        uid_to_p_idx = {p.peak_uid: p_idx for p_idx, p in enumerate(peaks)}
        for p_idx, p in enumerate(peaks):
            peak_mz_t[b_idx, p_idx] = float(p.mz)
            peak_int_t[b_idx, p_idx] = float(p.intensity)
            peak_mask_t[b_idx, p_idx] = True

        spec_peak_base = b_idx * N_max

        # Build candidate graphs for selected candidates
        for cand in selected_cands:
            g = build_candidate_local_graph(
                cand,
                snapshot,
                parent_fourier_encoder=parent_fourier_encoder,
                peak_uid_to_idx=uid_to_p_idx,
                fragment_scope=budget.fragment_scope if budget else "all_generated",
            )
            all_graphs.append(g)
            graph_spectrum_indices.append(b_idx)
            spectrum_peak_offsets.append(spec_peak_base)

        label = true_csa if isinstance(true_csa, ReferenceLabel) else None
        truth_identity = molecular_identity(label.chains) if label else None
        global_start = len(all_graphs) - len(selected_cands)
        molecular_targets.append([
            global_start + j for j, cand in enumerate(selected_cands)
            if label and cand.csa_key == label.csa and truth_identity is not None
            and candidate_molecular_identity(cand) == truth_identity
        ])
        molecular_available.append(bool(label and truth_identity is not None))
        true_csas.append(label.csa if label else true_csa)

    # Collate candidate graphs across entire batch
    if all_graphs:
        graph_batch = collate_candidate_graphs(
            graphs=all_graphs,
            spectrum_peak_offsets=spectrum_peak_offsets,
            spectrum_indices=graph_spectrum_indices,
        )
    else:
        raise ValueError("Batch contains zero candidates across all spectra")

    # Match each CSA in graph_batch.csa_keys to its baseline score
    # Note: graph_batch.csa_keys and graph_batch.csa_to_spectrum define each CSA
    for csa_idx, csa_key in enumerate(graph_batch.csa_keys):
        s_idx = int(graph_batch.csa_to_spectrum[csa_idx])
        snapshot, _, csa_baselines, _ = batch_items[s_idx]
        score = csa_baselines.get(csa_key, 0.0)
        csa_baseline_scores_list.append(score)

    csa_baseline_tensor = torch.tensor(csa_baseline_scores_list, dtype=torch.float64)

    # Check sample validity per spectrum
    for b_idx in range(B):
        # CSAs belonging to spectrum b_idx
        mask = graph_batch.csa_to_spectrum == b_idx
        csa_indices = torch.nonzero(mask, as_tuple=False).squeeze(-1).tolist()
        spec_csa_keys = [graph_batch.csa_keys[i] for i in csa_indices]
        true_csa = true_csas[b_idx]

        val = check_sample_validity(spec_csa_keys, true_csa)
        is_valid_for_loss.append(val.is_valid)
        audit_reasons.append(val.audit_reason)
        # Convert relative target indices in spec_csa_keys to absolute indices in graph_batch
        abs_targets = [csa_indices[rel_i] for rel_i in val.target_indices]
        target_indices_per_spec.append(abs_targets)

    return SpectrumBatchData(
        spectrum_uids=spectrum_uids,
        precursor_mz=torch.tensor(precursor_mzs, dtype=torch.float64),
        polarity=torch.tensor(polarities, dtype=torch.long),
        peak_mz=peak_mz_t,
        peak_intensity=peak_int_t,
        peak_mask=peak_mask_t,
        graph_batch=graph_batch,
        csa_baseline_scores=csa_baseline_tensor,
        cand_baseline_scores=graph_batch.baseline_final_scores,
        true_csas=true_csas,
        target_indices_per_spectrum=target_indices_per_spec,
        is_valid_for_loss=is_valid_for_loss,
        audit_reasons=audit_reasons,
        molecular_target_indices_per_spectrum=molecular_targets,
        molecular_label_available=molecular_available,
    )
