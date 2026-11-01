"""Action planner for the Bile Acid Ester candidate-investigation method."""
from __future__ import annotations

from .review import _is_bile_acid_ester, evaluate_bile_acid_ester_review


def _action(action_id: str, action_type: str, priority: int, candidate_ids: list[str], reason: str, metadata: dict | None = None) -> dict:
    return {
        "action_id": action_id,
        "action_type": action_type,
        "priority": priority,
        "target_candidate_ids": candidate_ids,
        "reason": reason,
        "metadata": metadata or {},
    }


def plan_bile_acid_ester_actions(profile: dict, executed_actions: list[str] | None = None, max_actions: int = 5) -> list[dict]:
    executed = set(executed_actions or [])
    candidates = profile.get("candidates", [])
    if not candidates:
        return []

    actions: list[dict] = []
    has_bae = any(_is_bile_acid_ester(c) for c in candidates)
    if not has_bae:
        return []

    bae_ids = [c.get("candidate_id") for c in candidates if _is_bile_acid_ester(c)]
    if "bile_acid_ester_method_review" not in executed:
        actions.append(_action(
            "bile_acid_ester_method_review",
            "lipid_review_bile_acid_ester_ms2",
            10,
            bae_ids,
            "Evaluate Bile Acid Ester (DCAE, etc.) MS2 diagnostic core and fatty acyl fragments.",
        ))

    return actions[:max_actions]
