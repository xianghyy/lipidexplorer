"""Bounded explanation context and deterministic wording policy."""
from __future__ import annotations

from typing import Any


def _candidate_line(candidate: dict[str, Any]) -> str:
    adduct = candidate.get("adduct") or "未指定"
    return (
        f"Rank {candidate.get('rank')}: {candidate.get('name')}，{adduct}，"
        f"score={float(candidate.get('score', 0)):.6g}，"
        f"匹配 {candidate.get('matched_ions', 0)}/{candidate.get('total_theoretical_ions', 0)}，"
        f"grade={candidate.get('grade', 'unknown')}"
    )


def explain_result(view: dict[str, Any], evidence: dict[str, Any] | None = None, question: str | None = None) -> dict[str, Any]:
    """Create a compact, model-safe context with no internal claim jargon."""
    view = view or {}
    candidates = view.get("candidates") or []
    input_view = view.get("input") or {}
    support = view.get("structure_support") or {}
    flags = view.get("quality_flags") or []
    evidence_ids = list(view.get("evidence_ids") or [])
    if evidence:
        evidence_ids = [m.get("evidence_id") for m in evidence.get("matches", []) if m.get("evidence_id")] or evidence_ids

    sections: list[dict[str, Any]] = []
    if not candidates:
        sections.append({"title": "鉴定结果", "text": "未产生候选。当前输入没有通过规则库筛选的结果。"})
        answer = "鉴定结果：未产生候选。当前输入没有通过规则库筛选的结果。"
    else:
        top = candidates[0]
        result_lines = ["已获得规则库候选排序", f"当前排名第 1：{_candidate_line(top)}"]
        if view.get("margin") is not None:
            result_lines.append(f"前两名分数差：{float(view['margin']):.6g}；分数是排序指标，不是概率。")
        sections.append({"title": "鉴定结果", "text": "\n".join(result_lines)})
        lines = ["鉴定结果：已获得规则库候选排序", f"当前排名第 1：{_candidate_line(top)}"]
        if len(candidates) > 1:
            lines.append("其余排名靠前候选：" + "；".join(_candidate_line(candidate) for candidate in candidates[1:3]))
        sections.append({"title": "排名前 3 候选", "text": lines[1] + ("\n" + lines[2] if len(lines) > 2 and lines[2].startswith("其余") else "")})
        input_text = (
            f"极性={'已提供' if input_view.get('polarity_source') == 'provided' else '未提供'}；"
            f"加合物={'已提供' if input_view.get('adduct_source') == 'provided' else '未提供'}。"
        )
        lines.append("输入来源：" + input_text)
        sections.append({"title": "输入来源", "text": input_text})
        support_items = support.get("items") or []
        if support_items:
            support_text = "；".join(f"{item.get('item')}={item.get('level')}" for item in support_items)
            lines.append("结构支持程度：" + support_text)
            sections.append({"title": "结构支持程度", "text": support_text})
        if flags:
            quality_text = "；".join(flag.get("message", flag.get("code", "")) for flag in flags)
            lines.append("可验证的数据质量标记：" + quality_text)
            sections.append({"title": "可验证的数据质量标记", "text": quality_text})
        conclusion = f"当前排名第 1 的候选为 {top.get('name')}；结论限于当前规则库和 MS2 证据支持的层级。"
        lines.append("结论：" + conclusion)
        sections.append({"title": "结论", "text": conclusion})
        answer = "\n".join(lines)
    return {
        "answer": answer,
        "sections": sections,
        "question": question,
        "evidence_ids": evidence_ids,
        "view": view,
        "limitations": ["sn 位点未确认", "双键位置未确认"],
        "rendering_policy": {
            "call_rank_one_a_candidate": True,
            "never_call_score_a_probability": True,
            "show_only_provided_or_omitted_for_polarity_and_adduct": True,
            "hide_internal_claim_ids": True,
            "omit_speculative_noise_or_coelution_diagnoses": True,
        },
    }
