"""Bounded action planner for the Tocopherol candidate-investigation agent."""
from __future__ import annotations

from .review import _is_tocopherol, evaluate_tocopherol_review

CONTROLLER_VERSION = "1.0.0"
MAX_STEPS = 6


def _action(action_id, tool, purpose, priority, arguments, requires=()):
    return {"action_id": action_id, "tool": tool, "purpose": purpose,
            "priority": priority, "arguments": arguments, "requires": list(requires)}


def plan_tocopherol_actions(profile: dict, executed_actions: list[str] | None = None,
                           step: int = 0, verify_native: bool = False) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("profile must be an object")
    executed_actions = executed_actions or []
    if not isinstance(executed_actions, list) or any(not isinstance(x, str) for x in executed_actions):
        raise ValueError("executed_actions must be a list of action IDs")
    if step < 0 or step > MAX_STEPS:
        raise ValueError("step is outside the bounded Tocopherol controller budget")
    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    toc_ids = [c.get("candidate_id") for c in candidates if _is_tocopherol(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_tocopherol(c)]
    actions = []
    if "tocopherol_method_review" not in executed:
        actions.append(_action("tocopherol_method_review", "lipid_review_tocopherol_ms2",
            "执行Tocopherol生育酚决策树，确定证据层级与候选排序", 100,
            {"candidate_ids": toc_ids or [c.get("candidate_id") for c in candidates]}))
    if verify_native and toc_ids and "tocopherol_native_check" not in executed:
        actions.append(_action("tocopherol_native_check", "lipid_check_tocopherol_native",
            "用保存的 XML 规则和原生质量计算重新检查一个 Tocopherol 候选", 110,
            {"candidate_id": toc_ids[0]}, requires=()))
    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(_action("candidate_comparison", "lipid_compare_candidates",
            "比较保存候选的共享峰、独有峰和结构解释", 90,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]}))
    if competitor_ids and "competitor_review" not in executed:
        actions.append(_action("competitor_review", "lipid_compare_candidates",
            "检查Tocopherol与保存竞争类别候选是否由相同证据解释", 95,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("tocopherol_method_review",)))
    actions = [a for a in actions if set(a['requires']) <= executed]
    scope = profile.get('scope') or {}
    for action in actions:
        action['arguments'].update({k: scope[k] for k in
            ('project_id', 'result_id', 'feature_id', 'spectrum_id') if scope.get(k) is not None})
        if action['tool'] in ('lipid_compare_candidates', 'lipid_inspect_mixture'):
            action['arguments']['candidate_ids'] = action['arguments']['candidate_ids'][:5]
    actions.sort(key=lambda x: (-x["priority"], x["action_id"]))
    if step >= MAX_STEPS or not actions:
        next_action = {"action_id": "submit", "tool": "lipid_finalize_review",
                       "purpose": "提交Tocopherol审查结论并生成可审计报告", "priority": 0,
                       "arguments": {k: scope[k] for k in ('project_id', 'result_id', 'feature_id', 'spectrum_id') if scope.get(k) is not None}}
    else:
        next_action = actions[0]
    return {
        "controller_id": "tocopherol_candidate_agent",
        "controller_version": CONTROLLER_VERSION,
        "step": step,
        "max_steps": MAX_STEPS,
        "status": "completed" if next_action["action_id"] == "submit" else "in_progress",
        "next_action": next_action,
        "available_actions": actions,
        "executed_actions": executed_actions,
        "stop_reason": "budget_exhausted" if step >= MAX_STEPS else "no_remaining_actions" if not actions else None
    }
