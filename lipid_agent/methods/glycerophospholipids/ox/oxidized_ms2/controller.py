"""Bounded action planner for the Oxidized Glycerophospholipid candidate-investigation agent."""
from __future__ import annotations

from .review import _is_ox, evaluate_ox_review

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


def plan_ox_actions(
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
        raise ValueError("step is outside the bounded oxidized glycerophospholipid controller budget")
    executed = set(executed_actions)
    candidates = profile.get("candidates") or []
    ox_ids = [c.get("candidate_id") for c in candidates if _is_ox(c)]
    competitor_ids = [c.get("candidate_id") for c in candidates if not _is_ox(c)]
    actions = []

    if verify_native and ox_ids and "ox_native_check" not in executed:
        actions.append(
            _action(
                "ox_native_check",
                "lipid_check_ox_native",
                "用保存的 XML 规则和原生质量计算重新检查一个氧化甘油磷脂候选",
                110,
                {"candidate_id": ox_ids[0]},
                requires=(),
            )
        )
    if "ox_method_review" not in executed:
        actions.append(
            _action(
                "ox_method_review",
                "lipid_review_ox_phospholipid_ms2",
                "执行氧化甘油磷脂决策树，确定证据层级与候选排序",
                100,
                {"candidate_ids": ox_ids or [c.get("candidate_id") for c in candidates]},
            )
        )
    if len(candidates) > 1 and "candidate_comparison" not in executed:
        actions.append(
            _action(
                "candidate_comparison",
                "lipid_compare_candidates",
                "比较保存候选的共享峰、独有峰和氧化结构解释",
                90,
                {"candidate_ids": [c.get("candidate_id") for c in candidates]},
                requires=("ox_method_review",),
            )
        )
    if competitor_ids and "competitor_review" not in executed:
        actions.append(
            _action(
                "competitor_review",
                "lipid_compare_candidates",
                "检查氧化磷脂与非氧化/跨大类竞争候选是否由相同证据解释",
                95,
                {"candidate_ids": [c.get("candidate_id") for c in candidates]},
                requires=("ox_method_review",),
            )
        )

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
            "purpose": "提交氧化甘油磷脂审查结论并生成可审计报告",
            "priority": 0,
            "arguments": {
                k: scope[k]
                for k in ("project_id", "result_id", "feature_id", "spectrum_id")
                if scope.get(k) is not None
            },
            "requires": [],
        }
        status = "completed"
    else:
        next_action = actions[0]
        status = "in_progress"

    baseline = evaluate_ox_review(profile) if candidates else {}
    return {
        "controller_id": "ox_candidate_agent",
        "controller_version": CONTROLLER_VERSION,
        "method_id": "ox_phospholipid_ms2",
        "step": step,
        "max_steps": MAX_STEPS,
        "status": status,
        "next_action": next_action,
        "allowed_actions": actions,
        "available_actions": actions,
        "executed_actions": executed_actions,
        "candidate_scope": "saved_candidates_only",
        "ox_candidate_ids": ox_ids,
        "competitor_candidate_ids": competitor_ids,
        "deterministic_baseline": baseline,
        "ranking_action": baseline.get("ranking_action", "preserve"),
        "output_policy": "report_supported_levels",
        "native_replay_policy": "optional_integrity_check",
        "agent_limits": [
            "不得自行计算m/z",
            "不得把共享峰当作氧化磷脂唯一证据",
            "不得把未解释峰当作排除证据",
            "不得超出候选池声称唯一结构",
        ],
        "stop_reason": (
            "budget_exhausted"
            if step >= MAX_STEPS
            else "no_remaining_actions"
            if not actions
            else None
        ),
    }
