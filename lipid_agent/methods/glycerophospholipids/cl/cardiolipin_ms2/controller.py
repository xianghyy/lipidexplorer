"""Bounded action planner for Cardiolipin and Lyso-cardiolipin candidate investigation."""
from __future__ import annotations

from .review import _is_cardiolipin, evaluate_cl_review

CONTROLLER_VERSION = "1.0.0"
MAX_STEPS = 6


def _action(action_id, tool, purpose, priority, arguments, requires=()):
    return {
        "action_id": action_id,
        "tool": tool,
        "purpose": purpose,
        "priority": priority,
        "arguments": arguments,
        "requires": list(requires),
    }


def plan_cl_actions(profile: dict, executed_actions: list[str] | None = None,
                    step: int = 0, verify_native: bool = False) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("profile must be an object")
    executed_actions = executed_actions or []
    if not isinstance(executed_actions, list) or any(not isinstance(x, str) for x in executed_actions):
        raise ValueError("executed_actions must be a list of action IDs")
    if step < 0 or step > MAX_STEPS:
        raise ValueError("step is outside the bounded Cardiolipin controller budget")
    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    cl_ids = [c.get("candidate_id") for c in candidates if _is_cardiolipin(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_cardiolipin(c)]
    actions = []
    if "cl_method_review" not in executed:
        actions.append(_action(
            "cl_method_review",
            "lipid_review_cardiolipin_ms2",
            "执行心磷脂与溶血心磷脂物理决策树，核验四酰基羧酸根级联释放、双电荷前体与磷酸甘油骨架碎片",
            100,
            {"candidate_ids": cl_ids or [c.get("candidate_id") for c in candidates]}
        ))
    if verify_native and cl_ids and "cl_native_check" not in executed:
        actions.append(_action(
            "cl_native_check",
            "lipid_check_cardiolipin_native",
            "用保存的 XML 规则和原生双电荷/单电荷质量计算重新检查心磷脂候选",
            110,
            {"candidate_id": cl_ids[0]},
            requires=()
        ))
    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(_action(
            "candidate_comparison",
            "lipid_compare_candidates",
            "比较候选之间的独有峰与共享峰",
            120,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]}
        ))
    if competitor_ids and "competitor_review" not in executed:
        actions.append(_action(
            "competitor_review",
            "lipid_review_competitor",
            "核验非心磷脂竞争候选（如二酰基甘油磷脂或中性脂质）的特异性证据",
            130,
            {"candidate_ids": competitor_ids}
        ))
    available = [a for a in sorted(actions, key=lambda x: x["priority"]) if a["action_id"] not in executed]
    next_action = available[0] if available and step < MAX_STEPS else None
    status = "ready_to_submit" if not next_action or step >= MAX_STEPS else "in_progress"
    return {
        "controller_version": CONTROLLER_VERSION,
        "step": step,
        "max_steps": MAX_STEPS,
        "status": status,
        "next_action": next_action or _action("submit_review", "lipid_finalize_review", "提交当前心磷脂复核证据包", 999, {}),
        "available_actions": available,
    }
