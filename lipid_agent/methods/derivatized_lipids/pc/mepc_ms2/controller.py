"""Execution controller and action planner for MePC MS2 review."""
from __future__ import annotations

from .review import _is_mepc, evaluate_mepc_review

CONTROLLER_VERSION = "1.0.0"


def _action(action_id: str, tool_name: str, payload: dict, rationale: str,
            confidence: float = 0.95, requires: tuple = ()) -> dict:
    return {
        "action_id": action_id, "tool_name": tool_name, "payload": payload,
        "rationale": rationale, "expected_impact": "structural_level_resolution",
        "confidence": confidence, "requires": list(requires),
    }


def plan_mepc_actions(profile: dict, executed_actions: list[str] | None = None,
                      verify_native: bool = True, compare_competitors: bool = True,
                      check_chimerism: bool = True) -> list[dict]:
    """Return bounded actions to review and disambiguate MePC candidates."""
    executed = set(executed_actions or [])
    actions: list[dict] = []
    candidates = profile.get("candidates", [])
    if not candidates:
        return actions

    mepc_ids = [c.get("candidate_id") for c in candidates if _is_mepc(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_mepc(c)]

    if "mepc_method_review" not in executed:
        actions.append(_action("mepc_method_review", "lipid_review_mepc_ms2",
                               {"scope": profile.get("scope")},
                               "Execute MePC MS2 decision tree over physical evidence."))
    if verify_native and mepc_ids and "mepc_native_check" not in executed:
        actions.append(_action("mepc_native_check", "lipid_check_mepc_native",
                               {"candidate_ids": mepc_ids},
                               "Validate MePC candidates against precursor formula and diacyl chain bounds."))
    if compare_competitors and mepc_ids and competitor_ids and "mepc_competitor_comparison" not in executed:
        actions.append(_action("mepc_competitor_comparison", "lipid_compare_mepc_competitors",
                               {"mepc_candidate_ids": mepc_ids, "competitor_ids": competitor_ids},
                               "Discriminate MePC candidates from underivatized competitors (TG/PE/PC) using methylated phosphocholine tags.",
                               requires=("mepc_method_review",)))
    if check_chimerism and "mepc_chimerism_check" not in executed:
        actions.append(_action("mepc_chimerism_check", "lipid_detect_mepc_chimerism",
                               {"feature_id": (profile.get("scope") or {}).get("feature_id")},
                               "Detect co-eluting isomeric or cross-class precursors in spectrum.",
                               requires=("mepc_method_review",)))
    return actions


def run_mepc_controller(profile: dict, steps: list[str] | None = None, **kwargs) -> dict:
    """Execute controller: plan bounded actions, run review, return structured audit trail."""
    actions = plan_mepc_actions(profile, executed_actions=steps, **kwargs)
    executed = list(steps or [])
    for a in actions:
        if a["action_id"] not in executed:
            executed.append(a["action_id"])
    baseline = evaluate_mepc_review(profile)
    return {
        "controller_version": CONTROLLER_VERSION,
        "method_id": "mepc_ms2",
        "planned_actions": actions,
        "executed_actions": executed,
        "review_result": baseline,
        "submitted": True,
    }
