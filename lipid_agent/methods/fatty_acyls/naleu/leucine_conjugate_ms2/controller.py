"""Bounded action planner for the NALeu candidate-investigation agent."""
from __future__ import annotations

from .review import _is_naleu, evaluate_naleu_review

CONTROLLER_VERSION = "1.0.0"
MAX_STEPS = 6


def _action(action_id, tool, purpose, priority, arguments, requires=()):
    return {"action_id": action_id, "tool": tool, "purpose": purpose,
            "priority": priority, "arguments": arguments, "requires": list(requires)}


def plan_naleu_actions(profile: dict, executed_actions: list[str] | None = None,
                       step: int = 0, verify_native: bool = False) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("profile must be an object")
    executed_actions = executed_actions or []
    if not isinstance(executed_actions, list) or any(not isinstance(x, str) for x in executed_actions):
        raise ValueError("executed_actions must be a list of action IDs")
    if step < 0 or step > MAX_STEPS:
        raise ValueError("step is outside the bounded NALeu controller budget")
    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    naleu_ids = [c.get("candidate_id") for c in candidates if _is_naleu(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_naleu(c)]
    actions = []
    if "naleu_method_review" not in executed:
        actions.append(_action("naleu_method_review", "lipid_review_naleu_leucine_conjugate_ms2",
            "执行NALeu亮氨酸脂质决策树，核验亮氨酸诊断碎片(m/z 130.087, M-CO2-H, 132.102)与单链拓扑", 100,
            {"candidate_ids": naleu_ids or [c.get("candidate_id") for c in candidates]}))
    if verify_native and naleu_ids and "naleu_native_check" not in executed:
        actions.append(_action("naleu_native_check", "lipid_check_naleu_native",
            "用保存的 XML 规则和原生质量计算重新检查一个 NALeu 候选", 110,
            {"candidate_id": naleu_ids[0]}, requires=()))
    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(_action("candidate_comparison", "lipid_compare_candidates",
            "比较保存候选的共享峰、独有峰和结构解释", 90,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]}))
    if competitor_ids and "competitor_review" not in executed:
        actions.append(_action("competitor_review", "lipid_compare_candidates",
            "检查NALeu与竞争类别候选（如FA、WE、Cer、DG、PE、PFAA）是否缺乏亮氨酸头基特征", 95,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("naleu_method_review",)))
    if (competitor_ids or profile.get("mixed_spectrum")) and "mixture_check" not in executed:
        actions.append(_action("mixture_check", "lipid_inspect_mixture",
            "检查共隔离或混合谱可能，不把它直接当作结论", 50,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("naleu_method_review",)))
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
                       "purpose": "提交NALeu审查结论并生成可审计报告", "priority": 0,
                       "arguments": {k: scope[k] for k in ('project_id', 'result_id', 'feature_id', 'spectrum_id') if scope.get(k) is not None}}
    else:
        next_action = actions[0]
    return {
        "controller_id": "naleu_candidate_agent",
        "controller_version": CONTROLLER_VERSION,
        "step": step,
        "max_steps": MAX_STEPS,
        "status": "completed" if next_action["action_id"] == "submit" else "in_progress",
        "next_action": next_action,
        "available_actions": actions,
        "executed_actions": executed_actions,
        "stop_reason": "budget_exhausted" if step >= MAX_STEPS else "no_remaining_actions" if not actions else None
    }


class NALeuMethodController:
    """Controller class wrapper for NALeu method execution."""

    def __init__(self, library_path: str | None = None):
        self.library_path = library_path

    def plan(self, profile: dict, executed_actions: list[str] | None = None, step: int = 0) -> dict:
        return plan_naleu_actions(profile, executed_actions=executed_actions, step=step)

    def evaluate(self, profile: dict) -> dict:
        return evaluate_naleu_review(profile)
