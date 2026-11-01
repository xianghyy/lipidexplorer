"""Action planner for bounded SQMG investigations."""
from __future__ import annotations

from typing import Any
from .review import METHOD_ID


def plan_sqmg_actions(profile: dict[str, Any], executed_actions: list[str] | None = None,
                      step: int = 0, verify_native: bool = False) -> dict[str, Any]:
    executed = set(executed_actions or [])
    cands = profile.get("candidates", [])
    if not cands:
        return {"status": "completed", "next_action": {"action_id": "submit"}}

    if "sqmg_method_review" not in executed:
        return {
            "status": "in_progress",
            "step": step,
            "next_action": {
                "action_id": "sqmg_method_review",
                "tool": "lipid_review_sqmg_monoacyl_ms2",
                "description": "Execute deterministic SQMG monoacyl ordinary-MS2 review",
                "arguments": {
                    "method_id": METHOD_ID,
                    "candidate_ids": [c["candidate_id"] for c in cands[:20]],
                },
            },
        }

    if verify_native and "sqmg_native_check" not in executed:
        top_cand = cands[0]["candidate_id"]
        return {
            "status": "in_progress",
            "step": step + 1,
            "next_action": {
                "action_id": "sqmg_native_check",
                "tool": "lipid_check_sqmg_native",
                "description": "Replay native XML rule scoring for top SQMG candidate",
                "arguments": {"candidate_id": top_cand},
            },
        }

    return {"status": "completed", "step": step + 1, "next_action": {"action_id": "submit"}}
