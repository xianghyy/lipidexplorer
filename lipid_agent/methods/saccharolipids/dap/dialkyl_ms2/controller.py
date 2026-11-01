"""Bounded action planner for the DAP (dialkyl phthalates) candidate-investigation agent."""
from __future__ import annotations

from .review import _is_dap, evaluate_dap_review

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


def plan_dap_actions(
    profile: dict,
    executed_actions: list[str] | None = None,
    step: int = 0,
    verify_native: bool = False,
) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("profile must be an object")
    executed_actions = executed_actions or []
    if not isinstance(executed_actions, list) or any(not isinstance(x, str) for x in executed_actions):
        raise ValueError("executed_actions must be a list of action IDs")
    if step < 0 or step > MAX_STEPS:
        raise ValueError("step is outside the bounded DAP controller budget")

    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    dap_ids = [c.get("candidate_id") for c in candidates if _is_dap(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_dap(c)]
    actions = []

    if "dap_method_review" not in executed:
        actions.append(_action(
            "dap_method_review",
            "lipid_review_dap_dialkyl_ms2",
            "执行DAP邻苯二甲酸二烷基酯决策树，检查特征邻苯二甲酸酐基峰(m/z 149.023)与脱醇碎片",
            100,
            {"candidate_ids": dap_ids or [c.get("candidate_id") for c in candidates]},
        ))

    if verify_native and dap_ids and "dap_native_check" not in executed:
        actions.append(_action(
            "dap_native_check",
            "lipid_check_dap_native",
            "用保存的 XML 规则和原生质量计算重新检查一个 DAP 候选",
            110,
            {"candidate_id": dap_ids[0]},
            requires=(),
        ))

    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(_action(
            "candidate_comparison",
            "lipid_compare_candidates",
            "比较候选间的邻苯二甲酸酐基峰(m/z 149)及烷基链脱醇碎片区别",
            90,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
        ))

    if competitor_ids and "competitor_review" not in executed:
        actions.append(_action(
            "competitor_review",
            "lipid_compare_candidates",
            "检查DAP与DG/PC/PE等内源脂质竞争候选的物理碎片排他性",
            95,
            {"candidate_ids": [c.get("candidate_id") for c in candidates]},
            requires=("dap_method_review",),
        ))

    actions = [a for a in actions if set(a["requires"]) <= executed]
    scope = profile.get("scope") or {}
    for action in actions:
        action["arguments"].update({
            k: scope[k]
            for k in ("project_id", "result_id", "feature_id", "spectrum_id")
            if scope.get(k) is not None
        })
        if action["tool"] in ("lipid_compare_candidates", "lipid_inspect_mixture"):
            action["arguments"]["candidate_ids"] = action["arguments"]["candidate_ids"][:5]

    actions.sort(key=lambda x: (-x["priority"], x["action_id"]))
    if step >= MAX_STEPS or not actions:
        next_action = {
            "action_id": "submit",
            "tool": "lipid_finalize_review",
            "purpose": "提交DAP证据边界与推荐排名",
            "priority": 0,
            "arguments": {
                **{k: scope[k] for k in ("project_id", "result_id", "feature_id", "spectrum_id") if scope.get(k) is not None},
                "candidate_ids": [c["candidate_id"] for c in candidates],
                "question": "报告DAP结构支持与非DAP排除结论",
                "claims_version": 2,
            },
            "requires": [],
        }
        status = "ready_to_submit"
    else:
        next_action, status = actions[0], "actions_available"

    baseline = evaluate_dap_review(profile)
    return {
        "controller_version": CONTROLLER_VERSION,
        "method_id": "dap_dialkyl_ms2",
        "step": step,
        "max_steps": MAX_STEPS,
        "status": status,
        "next_action": next_action,
        "available_actions": actions,
        "baseline_review": baseline,
    }
