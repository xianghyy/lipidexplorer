"""Audit suite for verifying EvidenceSnapshot integrity and leakage prevention."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from .evidence import EvidenceSnapshot, build_peak_uid
from .exporter import _tarjan_scc

PROHIBITED_FEATURE_NAMES = {
    "grade",
    "coverage",
    "category",
    "level",
    "id_score",
    "total_score",
    "neutral_path_evidence",
}


def audit_evidence_snapshot(
    snapshot: EvidenceSnapshot,
    expected_library_sha256: str | None = None,
) -> dict[str, Any]:
    """Perform rigorous audit on EvidenceSnapshot."""
    errors: list[str] = []
    warnings: list[str] = []

    # 1. Basic schema check
    if not snapshot.schema_version:
        errors.append("Empty schema_version")
    if expected_library_sha256 and snapshot.library_sha256 != expected_library_sha256:
        errors.append(
            f"Library SHA256 mismatch: got {snapshot.library_sha256}, expected {expected_library_sha256}"
        )

    # 2. Spectrum & Peak audit
    spec = snapshot.spectrum
    if spec.precursor_mz <= 0:
        errors.append(f"Invalid precursor m/z: {spec.precursor_mz}")

    raw_indices: set[int] = set()
    peak_uids: set[str] = set()
    for p in spec.peaks:
        if p.raw_index in raw_indices:
            errors.append(f"Duplicate raw_index in spectrum: {p.raw_index}")
        raw_indices.add(p.raw_index)

        expected_p_uid = build_peak_uid(spec.spectrum_uid, p.raw_index)
        if p.peak_uid != expected_p_uid:
            errors.append(
                f"Peak UID mismatch for raw_index {p.raw_index}: got {p.peak_uid}, expected {expected_p_uid}"
            )
        peak_uids.add(p.peak_uid)

    # 3. Materialized candidates audit
    cand_uids: set[str] = set()
    total_frags = 0
    total_matched_frags = 0
    total_parent_edges = 0

    for cand in snapshot.materialized_candidates:
        if cand.candidate_uid in cand_uids:
            errors.append(f"Duplicate candidate_uid: {cand.candidate_uid}")
        cand_uids.add(cand.candidate_uid)

        cand_frag_uids: set[str] = {f.fragment_uid for f in cand.fragments}
        parent_graph: dict[str, list[str]] = {f.fragment_uid: [] for f in cand.fragments}

        for frag in cand.fragments:
            total_frags += 1
            if frag.generation_status in ("generated", "applicable") and (
                not math.isfinite(frag.theoretical_mz) or frag.theoretical_mz <= 0 or frag.charge == 0
            ):
                errors.append(f"Invalid physical target {frag.fragment_uid}")

            # Candidate-local integrity (no cross-candidate reference)
            if frag.candidate_uid != cand.candidate_uid:
                errors.append(
                    f"Cross-candidate leakage: frag {frag.fragment_uid} candidate_uid {frag.candidate_uid} != {cand.candidate_uid}"
                )

            # Matched peak reference validity
            if frag.matched_peak_uid is not None:
                total_matched_frags += 1
                if frag.matched_peak_uid not in peak_uids:
                    errors.append(
                        f"Unknown matched_peak_uid {frag.matched_peak_uid} in frag {frag.fragment_uid}"
                    )
                if frag.signed_ppm is None:
                    warnings.append(
                        f"Matched peak {frag.matched_peak_uid} has None signed_ppm in frag {frag.fragment_uid}"
                    )

            # Parent resolution integrity
            if frag.resolved_parent_fragment_uid is not None:
                total_parent_edges += 1
                if frag.resolved_parent_fragment_uid not in cand_frag_uids:
                    errors.append(
                        f"Cross-candidate parent edge: frag {frag.fragment_uid} parent {frag.resolved_parent_fragment_uid} not in candidate"
                    )
                if frag.resolved_parent_fragment_uid == frag.fragment_uid:
                    errors.append(f"Self-loop parent edge found: frag {frag.fragment_uid}")
                parent_graph[frag.fragment_uid].append(frag.resolved_parent_fragment_uid)

        # Cycle audit on resolved parent graph
        sccs = _tarjan_scc(parent_graph)
        for scc in sccs:
            if len(scc) > 1:
                errors.append(f"Cycle detected in parent graph for candidate {cand.candidate_uid}: {scc}")

        # Prohibited features / Leakage audit
        cand_dict = cand.to_dict()
        for key in cand_dict:
            if key in PROHIBITED_FEATURE_NAMES:
                errors.append(f"Prohibited feature found in CandidateRecord: {key}")
        for frag in cand.fragments:
            frag_dict = frag.to_dict()
            for key in frag_dict:
                if key in PROHIBITED_FEATURE_NAMES:
                    errors.append(f"Prohibited feature found in FragmentRecord: {key}")

    return {
        "ok": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "stats": {
            "num_peaks": len(spec.peaks),
            "num_candidates_inventory": len(snapshot.candidate_inventory),
            "num_candidates_materialized": len(snapshot.materialized_candidates),
            "total_fragments": total_frags,
            "total_matched_fragments": total_matched_frags,
            "total_parent_edges": total_parent_edges,
        },
    }


def audit_snapshot_roundtrip(snapshot: EvidenceSnapshot, tmp_path: Path) -> bool:
    """Verify lossless serialization and deserialization."""
    file_path = tmp_path / "audit_snapshot.json"
    snapshot.save_json(file_path)
    loaded = EvidenceSnapshot.load_json(file_path)
    return snapshot.to_dict() == loaded.to_dict()
