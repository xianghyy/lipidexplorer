"""Bounded action planner for the BisMePA & BisMeLPA candidate-investigation agent."""
from __future__ import annotations

from .review import _is_bisme_pa, evaluate_bisme_pa_review

CONTROLLER_VERSION = "1.0.0"
MAX_STEPS = 6


def _action(action_id, tool, purpose, priority, arguments, requires=()):
    return {"action_id": action_id, "tool": tool, "purpose": purpose,
            "priority": priority, "arguments": arguments, "requires": list(requires)}


def plan_bisme_pa_actions(profile: dict, executed_actions: list[str] | None = None,
                          step: int = 0, verify_native: bool = False) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("profile must be an object")
    executed_actions = executed_actions or []
    if not isinstance(executed_actions, list) or any(not isinstance(x, str) for x in executed_actions):
        raise ValueError("executed_actions must be a list of action IDs")
    if step < 0 or step > MAX_STEPS:
        raise ValueError("step is outside the bounded BisMePA controller budget")
    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    bisme_ids = [c.get("candidate_id") for c in candidates if _is_bisme_pa(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_bisme_pa(c)]
    actions = []
    if "bisme_pa_method_review" not in executed:
        actions.append(_action("bisme_pa_method_review", "lipid_review_bisme_pa_ms2",
            "执行BisMePA/BisMeLPA决策树，确定证据层级", 100,
            {"candidate_ids": bisme_ids or [c.get("candidate_id") for c in candidates]}))
    if verify_native and bisme_ids and "bisme_pa_native_check" not in executed:
        actions.append(_action("bisme_pa_native_check", "lipid_check_bisme_pa_native",
            "用保存的 XML 规则和原生质量计算重新检查一个 BisMePA/BisMeLPA 候选", 110,
            {"candidate_id": bisme_ids[0]}, requires=()))
    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(_action("candidate_comparison", "lipid_compare_candidates",
            "比较保存候选的共享峰、独有峰和结构解释", 90,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]}))
    if competitor_ids and "competitor_review" not in executed:
        actions.append(_action("competitor_review", "lipid_compare_candidates",
            "检查BisMePA与保存竞争类别候选是否由相同证据解释", 95,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("bisme_pa_method_review",)))
    if (competitor_ids or profile.get("mixed_spectrum")) and "mixture_check" not in executed:
        actions.append(_action("mixture_check", "lipid_inspect_mixture",
            "检查共隔离或混合谱可能，不把它直接当作结论", 50,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("bisme_pa_method_review",)))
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
                       "purpose": "提交当前证据边界和未决问题", "priority": 0,
                       "arguments": {**{k: scope[k] for k in ('project_id', 'result_id', 'feature_id', 'spectrum_id') if scope.get(k) is not None},
                                     "candidate_ids": [c['candidate_id'] for c in candidates],
                                     "question": "报告BisMePA逐层结构支持与未决候选差异", "claims_version": 2}, "requires": []}
        status = "ready_to_submit"
    else:
        next_action, status = actions[0], "actions_available"
    baseline = evaluate_bisme_pa_review(profile)
    return {"controller_version": CONTROLLER_VERSION, "method_id": "bisme_pa_ms2",
            "step": step, "max_steps": MAX_STEPS, "status": status,
            "executed_actions": list(executed_actions),
            "candidate_scope": "saved_candidates_only", "bisme_candidate_ids": bisme_ids,
            "competitor_candidate_ids": competitor_ids, "deterministic_baseline": baseline,
            "allowed_actions": actions, "next_action": next_action,
            "ranking_action": baseline.get("ranking_action", "preserve"),
            "output_policy": "report_supported_levels",
            "native_replay_policy": "optional_integrity_check",
            "agent_limits": ["不得自行计算m/z", "不得把共享峰当作BisMe唯一证据", "不得把未解释峰当作排除证据", "不得超出候选池声称唯一结构"]}
