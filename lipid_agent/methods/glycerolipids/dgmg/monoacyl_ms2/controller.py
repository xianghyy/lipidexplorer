"""Controller planning deterministic DGMG investigation actions."""
from __future__ import annotations


def plan_dgmg_actions(profile: dict, executed_actions: list[str] | None = None,
                      step: int = 0, experimental_context: dict | None = None,
                      verify_native: bool = False) -> dict:
    executed = set(executed_actions or [])
    candidates = profile.get("candidates", [])
    if not candidates:
        return {
            "status": "aborted",
            "step": step,
            "next_action": {"action_id": "stop", "reason": "no_candidates"},
            "planned_actions": [],
        }

    if "dgmg_method_review" not in executed:
        return {
            "status": "in_progress",
            "step": step,
            "next_action": {
                "action_id": "dgmg_method_review",
                "reason": "evaluate_dgmg_physical_evidence",
            },
            "planned_actions": ["dgmg_method_review", "submit"],
        }

    if verify_native and "dgmg_native_check" not in executed:
        return {
            "status": "in_progress",
            "step": step,
            "next_action": {
                "action_id": "dgmg_native_check",
                "reason": "replay_native_xml_scoring",
            },
            "planned_actions": ["dgmg_native_check", "submit"],
        }

    return {
        "status": "completed",
        "step": step,
        "next_action": {
            "action_id": "submit",
            "reason": "dgmg_investigation_complete",
        },
        "planned_actions": [],
    }
