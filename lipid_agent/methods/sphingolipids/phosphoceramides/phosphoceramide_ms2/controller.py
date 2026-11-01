"""Bounded action planner for the Phosphoceramides candidate-investigation agent."""
from __future__ import annotations

from .review import _is_phosphoceramide, evaluate_phosphoceramide_review

CONTROLLER_VERSION = "1.0.0"
MAX_STEPS = 6


def _action(action_id, tool, purpose, priority, arguments, requires=()):
    return {"action_id": action_id, "tool": tool, "purpose": purpose,
            "priority": priority, "arguments": arguments, "requires": list(requires)}


def plan_phosphoceramide_actions(profile: dict, executed_actions: list[str] | None = None,
                                step: int = 0, verify_native: bool = False) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("profile must be an object")
    executed_actions = executed_actions or []
    if not isinstance(executed_actions, list) or any(not isinstance(x, str) for x in executed_actions):
        raise ValueError("executed_actions must be a list of action IDs")
    if step < 0 or step > MAX_STEPS:
        raise ValueError("step is outside the bounded Phosphoceramide controller budget")
    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    phos_ids = [c.get("candidate_id") for c in candidates if _is_phosphoceramide(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_phosphoceramide(c)]
    actions = []
    if "phosphoceramide_method_review" not in executed:
        actions.append(_action("phosphoceramide_method_review", "lipid_review_phosphoceramide_ms2",
            "执行磷酸神经酰胺家族(CerPE/CerP/IPC/CerPG/MIPC/MIP2C)决策树，检查极性头基特征离子与脱水中性丢失", 100,
            {"candidate_ids": phos_ids or [c.get("candidate_id") for c in candidates]}))
    if verify_native and phos_ids and "phosphoceramide_native_check" not in executed:
        actions.append(_action("phosphoceramide_native_check", "lipid_check_phosphoceramide_native",
            "用保存的 XML 规则和原生质量计算重新检查一个磷酸神经酰胺候选", 110,
            {"candidate_id": phos_ids[0]}, requires=()))
    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(_action("candidate_comparison", "lipid_compare_candidates",
            "比较候选间的长链碱基与脂肪酸链长度及头基丢失产物区别", 90,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]}))
    if competitor_ids and "competitor_review" not in executed:
        actions.append(_action("competitor_review", "lipid_compare_candidates",
            "检查磷酸神经酰胺与Cer/SM/HexCer等竞争候选的物理碎片排他性", 95,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("phosphoceramide_method_review",)))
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
                       "purpose": "提交磷酸神经酰胺证据边界与推荐排名", "priority": 0,
                       "arguments": {**{k: scope[k] for k in ('project_id', 'result_id', 'feature_id', 'spectrum_id') if scope.get(k) is not None},
                                     "candidate_ids": [c['candidate_id'] for c in candidates],
                                     "question": "报告磷酸神经酰胺结构支持与非靶标排除结论", "claims_version": 2}, "requires": []}
        status = "ready_to_submit"
    else:
        next_action = actions[0]
        status = "in_progress"
    return {
        "status": status,
        "step": step,
        "max_steps": MAX_STEPS,
        "controller_version": CONTROLLER_VERSION,
        "planned_actions": actions,
        "next_action": next_action,
        "summary": f"Phosphoceramide controller planned {len(actions)} candidate actions at step {step}"
    }
