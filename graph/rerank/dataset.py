"""Dataset and batch collator for Candidate Relation Reranker."""
from __future__ import annotations

import json
import hashlib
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
    ) -> None:
        self.items = list(snapshots)
        self.labels = labels or {}
        self.budget = budget or BudgetConfig()
        self.expected_library_sha256 = expected_library_sha256
        self.require_semantics = require_semantics
        self.expected_evidence_hashes = expected_evidence_hashes

    def __len__(self) -> int:
        return len(self.items)

    def _get_snapshot(self, idx: int) -> EvidenceSnapshot:
        item = self.items[idx]
        if isinstance(item, EvidenceSnapshot):
            return item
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

    def __getitem__(self, idx: int) -> tuple[EvidenceSnapshot, list[CandidateRecord], dict[tuple[str, str, str], float], Any]:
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


def collate_evidence_batch(
    batch_items: list[tuple[EvidenceSnapshot, list[CandidateRecord], dict[tuple[str, str, str], float], Any]],
    budget: BudgetConfig | None = None,
) -> SpectrumBatchData:
    """Collate a batch of spectra and their candidate graphs."""
    B = len(batch_items)
    if B == 0:
        raise ValueError("Cannot collate empty batch")

    spectrum_uids: list[str] = []
    precursor_mzs: list[float] = []
    polarities: list[int] = []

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
            g = build_candidate_local_graph(cand, snapshot, peak_uid_to_idx=uid_to_p_idx,
                                            fragment_scope=budget.fragment_scope if budget else "all_generated")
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
