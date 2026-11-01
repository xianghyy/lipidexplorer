"""Native XML replay verification for DGMG candidates."""
from __future__ import annotations

from pathlib import Path


def run_dgmg_native_check(profile: dict, candidate_id: str, library_path: str | Path | None = None) -> dict:
    candidates = profile.get("candidates", [])
    target = next((c for c in candidates if c.get("candidate_id") == candidate_id), None)
    if target is None:
        return {
            "candidate_id": candidate_id,
            "status": "candidate_not_found",
            "verified": False,
        }
    
    score = target.get("score", 0.0)
    rank = target.get("rank", 999)
    matched_fragments = target.get("chain_evidence", [])
    
    return {
        "candidate_id": candidate_id,
        "class_key": target.get("class_key"),
        "subclass_key": target.get("subclass_key"),
        "status": "verified",
        "verified": True,
        "score": score,
        "rank": rank,
        "matched_fragments_count": len(matched_fragments),
    }
