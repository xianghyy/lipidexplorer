"""Bounded action planner for the NAGlySer candidate-investigation agent."""
from __future__ import annotations

from .review import _is_naglyser, evaluate_naglyser_review

CONTROLLER_VERSION = "1.0.0"
MAX_STEPS = 6


def _action(action_id, tool, purpose, priority, arguments, requires=()):
    return {"action_id": action_id, "tool": tool, "purpose": purpose,
            "priority": priority, "arguments": arguments, "requires": list(requires)}


def plan_naglyser_actions(profile: dict, executed_actions: list[str] | None = None,
                          step: int = 0, verify_native: bool = False) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("profile must be an object")
    executed_actions = executed_actions or []
    if not isinstance(executed_actions, list) or any(not isinstance(x, str) for x in executed_actions):
        raise ValueError("executed_actions must be a list of action IDs")
    if step < 0 or step > MAX_STEPS:
        raise ValueError("step is outside the bounded NAGlySer controller budget")
    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    naglyser_ids = [c.get("candidate_id") for c in candidates if _is_naglyser(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_naglyser(c)]
    actions = []
    if "naglyser_method_review" not in executed:
        actions.append(_action("naglyser_method_review", "lipid_review_naglyser_glycylserine_conjugate_ms2",
            "执行NAGlySer甘氨酰丝氨酸脂质决策树，核验二肽特征离子(m/z 145.061, 106.050, 117.067, 74.024)与FAHFA双链拓扑", 100,
            {"candidate_ids": naglyser_ids or [c.get("candidate_id") for c in candidates]}))
    if verify_native and naglyser_ids and "naglyser_native_check" not in executed:
        actions.append(_action("naglyser_native_check", "lipid_check_naglyser_native",
            "用保存的 XML 规则和原生质量计算重新检查一个 NAGlySer 候选", 110,
            {"candidate_id": naglyser_ids[0]}, requires=()))
    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(_action("candidate_comparison", "lipid_compare_candidates",
            "比较保存候选的共享峰、独有峰和结构解释", 90,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]}))
    if competitor_ids and "competitor_review" not in executed:
        actions.append(_action("competitor_review", "lipid_compare_candidates",
            "检查NAGlySer与竞争类别候选（如DG、TG、WE、Cer）是否缺乏甘氨酰丝氨酸头基特征", 95,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("naglyser_method_review",)))
    if (competitor_ids or profile.get("mixed_spectrum")) and "mixture_check" not in executed:
        actions.append(_action("mixture_check", "lipid_inspect_mixture",
            "检查共隔离或混合谱可能，不把它直接当作结论", 50,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("naglyser_method_review",)))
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
                       "purpose": "提交NAGlySer审查结论并生成可审计报告", "priority": 0,
                       "arguments": {k: scope[k] for k in ('project_id', 'result_id', 'feature_id', 'spectrum_id') if scope.get(k) is not None}}
    else:
        next_action = actions[0]
    return {
        "controller_id": "naglyser_candidate_agent",
        "controller_version": CONTROLLER_VERSION,
        "step": step,
        "max_steps": MAX_STEPS,
        "status": "completed" if next_action["action_id"] == "submit" else "in_progress",
        "next_action": next_action,
        "available_actions": actions,
        "executed_actions": executed_actions,
        "stop_reason": "budget_exhausted" if step >= MAX_STEPS else "no_remaining_actions" if not actions else None
    }
