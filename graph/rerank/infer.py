"""High-level batch inference and reranking API for integration (Step 15)."""
from __future__ import annotations

from typing import Any, Sequence

import torch

from .config import BudgetConfig, RerankConfig
from .dataset import EvidenceDataset, collate_evidence_batch
from .evidence import EvidenceSnapshot
from .model import CandidateRelationReranker
from .ranking import ranked_indices
from .provenance import validate_evidence_contract


class RerankInferenceEngine:
    """Inference engine for applying trained CandidateRelationReranker to spectra."""

    def __init__(
        self,
        model: CandidateRelationReranker,
        cfg: RerankConfig | None = None,
        device: torch.device | str = "cpu",
    ) -> None:
        self.device = torch.device(device)
        self.model = model.to(self.device)
        self.model.eval()
        self.cfg = cfg or getattr(model, "cfg", RerankConfig())
        self.baseline_scale = self.cfg.pooling_fusion.baseline_scale
        self.provenance = getattr(model, "provenance", {})

    @classmethod
    def from_checkpoint(cls, checkpoint_path: str, device: str = "cpu") -> RerankInferenceEngine:
        from .train import load_checkpoint
        model, cfg, _, _ = load_checkpoint(checkpoint_path, device=device)
        return cls(model=model, cfg=cfg, device=device)

    def rerank_snapshot(self, snapshot: EvidenceSnapshot) -> dict[str, Any]:
        """Rerank candidates for a single spectrum snapshot."""
        results = self.batch_rerank([snapshot], batch_size=1)
        return results[0]

    def batch_rerank(
        self,
        snapshots: Sequence[EvidenceSnapshot],
        batch_size: int = 16,
    ) -> list[dict[str, Any]]:
        """Batch reranking across multiple spectrum snapshots."""
        if not snapshots:
            return []

        for snapshot in snapshots:
            if self.provenance:
                validate_evidence_contract(snapshot, self.provenance.get("library_sha256"),
                                           self.provenance.get("engine_sha256"))
        # An empty search result is a valid end-to-end outcome, not a tensor
        # collation error. Preserve input cardinality and order in mixed batches.
        if any(not s.candidate_inventory and not s.materialized_candidates for s in snapshots):
            results = []
            for s in snapshots:
                if not s.candidate_inventory and not s.materialized_candidates:
                    results.append({"spectrum_uid": s.spectrum.spectrum_uid,
                                    "precursor_mz": s.spectrum.precursor_mz,
                                    "polarity": s.spectrum.polarity,
                                    "status": "no_candidates", "reranked_csa_order": [],
                                    "reranked_candidates": []})
                else:
                    results.extend(self.batch_rerank([s], batch_size=1))
            return results

        dataset = EvidenceDataset(snapshots, budget=self.cfg.budget)
        loader = torch.utils.data.DataLoader(
            dataset,
            batch_size=batch_size,
            shuffle=False,
            collate_fn=lambda items: collate_evidence_batch(items, budget=self.cfg.budget),
        )

        all_results: list[dict[str, Any]] = []

        with torch.no_grad():
            for batch in loader:
                precursor_mz = batch.precursor_mz.to(self.device)
                polarity = batch.polarity.to(self.device)
                peak_mz = batch.peak_mz.to(self.device)
                peak_intensity = batch.peak_intensity.to(self.device)
                peak_mask = batch.peak_mask.to(self.device)
                csa_baseline_scores = batch.csa_baseline_scores.to(self.device)

                gb = batch.graph_batch.to(self.device)

                out = self.model(
                    precursor_mz=precursor_mz,
                    polarity=polarity,
                    peak_mz=peak_mz,
                    peak_intensity=peak_intensity,
                    peak_mask=peak_mask,
                    graph_batch=gb,
                    csa_baseline_scores=csa_baseline_scores,
                )

                B = len(batch.spectrum_uids)
                for b_idx in range(B):
                    csa_mask = gb.csa_to_spectrum == b_idx
                    csa_indices = torch.nonzero(csa_mask, as_tuple=False).squeeze(-1).tolist()

                    csa_items = []
                    for idx in csa_indices:
                        csa_items.append({
                            "csa_key": list(gb.csa_keys[idx]),
                            "baseline_score": float(out.b_bar_H[idx].item() * self.baseline_scale),
                            "residual": float(out.r_H[idx].item()),
                            "fused_score": float(out.s_H[idx].item()),
                            "winning_candidate_uid": out.winning_cand_uid[idx],
                        })

                    # Sort descending by fused score s_H, tie-break by baseline score
                    order = ranked_indices([x["fused_score"] for x in csa_items],
                                           [x["baseline_score"] for x in csa_items],
                                           identities=[tuple(x["csa_key"]) for x in csa_items])
                    csa_items = [csa_items[i] for i in order]

                    candidate_indices = torch.nonzero(gb.graph_to_spectrum == b_idx, as_tuple=False).squeeze(-1).tolist()
                    source_snapshot = dataset.items[len(all_results)]
                    bindings = {c.candidate_uid:c.chain_bindings for c in source_snapshot.materialized_candidates}
                    candidate_by_uid = {c.candidate_uid:c for c in source_snapshot.materialized_candidates}
                    physical_peaks = {p.peak_uid:p for p in source_snapshot.spectrum.peaks}
                    retained = list(source_snapshot.spectrum.peaks)
                    if self.cfg.budget.max_encoder_peaks > 0:
                        retained = sorted(retained, key=lambda p:p.intensity, reverse=True)[:self.cfg.budget.max_encoder_peaks]
                    retained_uids = {p.peak_uid for p in retained}
                    candidate_items = []
                    for i in candidate_indices:
                        has_match_ev = bool(gb.graph_match_valid[i]) if (hasattr(gb, "graph_match_valid") and gb.graph_match_valid is not None) else (len(gb.cand_matched_peak_indices[i]) > 0)
                        has_theory_ev = bool(gb.graph_theory_valid[i]) if (hasattr(gb, "graph_theory_valid") and gb.graph_theory_valid is not None) else bool(gb.graph_neural_valid[i])
                        candidate_items.append({
                            "candidate_uid": gb.candidate_uid[i],
                            "csa_key": list(gb.csa_keys[int(gb.graph_to_csa[i])]),
                            "baseline_score": float(gb.baseline_final_scores[i]),
                            "residual": float(out.r_C[i]),
                            "fused_score": float(out.s_C[i]),
                            "neural_valid": bool(out.candidate_neural_valid[i]),
                            "theory_valid": has_theory_ev,
                            "matched_evidence_valid": has_match_ev,
                            "graph_evidence_valid": has_match_ev,
                            "chain_bindings": bindings.get(gb.candidate_uid[i], {}),
                        })
                    cand_order = ranked_indices([x["fused_score"] for x in candidate_items],
                                                [x["baseline_score"] for x in candidate_items],
                                                [int(gb.baseline_orders[i]) for i in candidate_indices],
                                                [x["candidate_uid"] for x in candidate_items])
                    for local_idx,item in enumerate(candidate_items):
                        gidx = candidate_indices[local_idx]
                        candidate = candidate_by_uid.get(item["candidate_uid"])
                        item["matched_evidence"] = [{
                            "fragment_uid": f.fragment_uid, "peak_uid": f.matched_peak_uid,
                            "theoretical_mz": f.theoretical_mz, "observed_mz": physical_peaks[f.matched_peak_uid].mz,
                            "intensity": physical_peaks[f.matched_peak_uid].intensity, "signed_ppm": f.signed_ppm,
                            "product_key": f.product_key_for_audit, "semantics": f.semantics,
                            "retained_by_encoder": f.matched_peak_uid in retained_uids,
                        } for f in candidate.fragments if f.matched_peak_uid in physical_peaks
                          and f.generation_status in ("generated", "applicable") and f.theoretical_mz > 0] if candidate else []
                        if out.unexp_stats is not None:
                            item["unexplained_encoded_intensity_fraction"] = float(out.unexp_stats[gidx,0])
                            item["encoded_base_peak_unexplained"] = bool(out.unexp_stats[gidx,2]>0.5)

                    all_results.append({
                        "spectrum_uid": batch.spectrum_uids[b_idx],
                        "precursor_mz": float(batch.precursor_mz[b_idx].item()),
                        "polarity": int(batch.polarity[b_idx].item()),
                        "reranked_csa_order": csa_items,
                        "reranked_candidates": [candidate_items[i] for i in cand_order],
                        "status": "scored",
                        "encoder_peak_count": int(batch.peak_mask[b_idx].sum()),
                        "spectrum_peak_count": len(source_snapshot.spectrum.peaks),
                        "architecture_version": self.cfg.architecture_version,
                        "library_sha256": dataset.items[len(all_results)].library_sha256,
                    })

        return all_results
