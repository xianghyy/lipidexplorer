"""Deterministic, bounded views for conversational Lipidagent responses.

The LipidExplorer result remains the scientific source of truth.  This module
only selects and labels fields for the Agent; it never recalculates scores or
creates candidates.
"""
from __future__ import annotations

from typing import Any

from .schemas import (
    CandidateSummary,
    IdentificationView,
    InputProvenance,
    QualityFlag,
    StructureSupport,
    SupportItem,
)

AMBIGUITY_MARGIN = 0.05
DEFAULT_CANDIDATE_LIMIT = 5
DEFAULT_EVIDENCE_ID_LIMIT = 20


def _score(candidate: dict[str, Any]) -> float:
    return float(candidate.get("final_score", candidate.get("score", 0)) or 0)


def _candidate_id(candidate: dict[str, Any]) -> str:
    return str(candidate.get("candidate_id") or candidate.get("class_keyID") or candidate.get("name") or "unknown")


def _source(value: Any) -> str:
    return "provided" if value is not None and str(value).strip() else "omitted"


def _duplicate_peak_count(record: dict[str, Any], config: dict[str, Any]) -> int:
    peaks = record.get("ms2") or record.get("peaks") or []
    values: list[float] = []
    for peak in peaks:
        try:
            values.append(float(peak["mz"] if isinstance(peak, dict) else peak[0]))
        except (KeyError, IndexError, TypeError, ValueError):
            continue
    if len(values) < 2:
        return 0
    values.sort()
    tolerance_ppm = float(config.get("product_tol_ppm", 20) or 20)
    count = 0
    for left, right in zip(values, values[1:]):
        midpoint = max((left + right) / 2, 1e-12)
        if (right - left) / midpoint * 1_000_000 <= tolerance_ppm:
            count += 1
    return count


def build_identification_view(
    run_id: str,
    result: dict[str, Any],
    evidence: dict[str, Any],
    record: dict[str, Any],
    config: dict[str, Any],
    candidate_limit: int = DEFAULT_CANDIDATE_LIMIT,
) -> dict[str, Any]:
    """Build the bounded result contract used by MCP and the Web Agent."""
    rows = list(result.get("results") or [])
    rows.sort(key=lambda row: int(row.get("rank", 10**9)))
    top = rows[0] if rows else None
    top_score = _score(top) if top else None
    second_score = _score(rows[1]) if len(rows) > 1 else None
    margin = top_score - second_score if top_score is not None and second_score is not None else None
    top_confidence = (top or {}).get("confidence", "abstain")
    status = "no_candidate"
    if top:
        is_unique = top_confidence in {"high", "medium"} and (margin is None or margin >= AMBIGUITY_MARGIN)
        status = "unique" if is_unique else "ambiguous"

    normalized_polarity = record.get("polarity") if record.get("polarity") is not None else config.get("polarity")
    normalized_adduct = record.get("adduct") if record.get("adduct") is not None else config.get("adduct")
    input_view = InputProvenance(
        precursor_mz=float(record.get("precursor_mz", result.get("input", {}).get("precursor_mz", 0))),
        peak_count=len(record.get("ms2") or record.get("peaks") or []),
        polarity=normalized_polarity,
        polarity_source=_source(normalized_polarity),
        adduct=normalized_adduct,
        adduct_source=_source(normalized_adduct),
    )

    candidates = []
    for row in rows[: max(1, min(int(candidate_limit), 10))]:
        candidates.append(CandidateSummary(
            candidate_id=_candidate_id(row),
            rank=int(row.get("rank", len(candidates) + 1)),
            name=str(row.get("name") or row.get("class_key") or "unknown"),
            class_key=str(row.get("class_key") or "unknown"),
            adduct=row.get("adduct"),
            score=_score(row),
            matched_ions=int(row.get("matched_ions", 0) or 0),
            total_theoretical_ions=int(row.get("total_theoretical_ions", 0) or 0),
            grade=str(row.get("grade") or "unknown"),
            confidence=row.get("confidence", "abstain"),
            precursor_ppm_error=row.get("precursor_ppm_error"),
        ))

    top_id = _candidate_id(top) if top else None
    top_matches = [m for m in evidence.get("matches", []) if m.get("candidate_id") == top_id]
    evidence_ids = [m.get("evidence_id") for m in top_matches if m.get("evidence_id")][:DEFAULT_EVIDENCE_ID_LIMIT]
    has_evidence = bool(evidence_ids)
    roles = {role for m in top_matches for role in m.get('support_roles', [])}
    structure = StructureSupport(items=[
        SupportItem(item="类别", level="有审核证据" if 'class' in roles else "候选级；未确认"),
        SupportItem(item="加合物", level="有审核证据" if 'adduct' in roles else "候选路径；未确认"),
        SupportItem(item="组成", level="有审核证据" if 'sum_composition' in roles else "候选级；未确认"),
        SupportItem(item="链组成", level="有审核证据" if 'chain_composition' in roles else "未确认"),
        SupportItem(item="sn 位点", level="未确认"),
        SupportItem(item="双键位置", level="未确认"),
    ])

    flags: list[QualityFlag] = []
    if margin is not None and margin < AMBIGUITY_MARGIN:
        flags.append(QualityFlag(
            code="small_top_margin",
            message=f"前两名候选的分数差为 {margin:.5g}。",
            details={"margin": margin, "threshold": AMBIGUITY_MARGIN},
        ))
    if top and int(top.get("total_theoretical_ions", 0) or 0) > 0:
        matched = int(top.get("matched_ions", 0) or 0)
        total = int(top.get("total_theoretical_ions", 0) or 0)
        if matched / total < 0.5:
            flags.append(QualityFlag(
                code="theoretical_match_fraction",
                message=f"当前排名第 1 的候选匹配 {matched}/{total} 个理论碎片；这不是诊断离子覆盖率。",
                details={"matched_ions": matched, "total_theoretical_ions": total},
            ))
    if len(rows) > 1:
        second_id = _candidate_id(rows[1])
        first_products = {m.get("peak_index") for m in evidence.get("matches", []) if m.get("candidate_id") == top_id}
        second_products = {m.get("peak_index") for m in evidence.get("matches", []) if m.get("candidate_id") == second_id}
        shared = sorted(x for x in first_products & second_products if x is not None)
        if shared:
            flags.append(QualityFlag(
                code="shared_matched_ions",
                message=f"前两名候选共享 {len(shared)} 个匹配离子证据。",
                details={"shared_peak_indices": shared[:20], "shared_count": len(shared)},
            ))
    duplicate_count = _duplicate_peak_count(record, config)
    if duplicate_count:
        flags.append(QualityFlag(
            code="duplicate_mz_within_tolerance",
            message=f"输入谱图中有 {duplicate_count} 对峰的 m/z 差值落在产物离子容差内。",
            details={"pair_count": duplicate_count, "product_tol_ppm": config.get("product_tol_ppm", 20)},
        ))

    return IdentificationView(
        run_id=run_id,
        status=status,
        ambiguity=status != "unique",
        margin=margin,
        candidate_count=len(rows),
        input=input_view,
        candidates=candidates,
        structure_support=structure,
        quality_flags=flags,
        evidence_ids=evidence_ids,
    ).model_dump()
