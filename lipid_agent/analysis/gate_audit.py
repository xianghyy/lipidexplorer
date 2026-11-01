"""Replay source-rule gates on saved evidence, never invent discarded candidates.

This audit is not the original execution log. Unknown inputs and dynamic
theoretical products remain not_evaluable instead of guessing a mass or gate.
"""
from __future__ import annotations

import math
import re
from xml.etree import ElementTree as ET

from .candidate_evidence import build_evidence_profile
from .rule_semantics import load_rule_metadata


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _csv(value):
    if isinstance(value, (list, tuple)):
        return [str(v).strip() for v in value if str(v).strip()]
    return [v.strip() for v in re.split(r"[,;]", str(value or "")) if v.strip()]


def _field(source, camel, snake, default=None):
    return source.get(camel, source.get(snake, default))


def _settings(package, spectrum_id=None):
    keys = ("top_n", "max_per_class", "max_per_class_subclass_adduct", "max_chain_combinations",
            "precursor_search_tol_ppm", "precursor_wide_tol_ppm", "precursor_tol_ppm",
            "product_tol_ppm", "product_threshold", "include_labeled", "class_key", "class_keys")
    identification = package.get("method", {}).get("identification", {})
    facts = {key: {"value": identification[key], "source": "saved_method.identification"} for key in keys if key in identification}
    sources = []
    for snapshot in package.get("engine_snapshots", []):
        if spectrum_id is not None and snapshot.get("spectrum_id") != spectrum_id:
            continue
        result = snapshot.get("result") or {}
        for field in ("input", "options", "parameters", "settings"):
            value = result.get(field)
            if isinstance(value, dict):
                sources.append(("saved_engine_snapshot." + field, value))
        for row in result.get("results", result.get("candidates", [])):
            scoring = (row.get("details") or {}).get("scoring")
            if isinstance(scoring, dict):
                sources.append(("saved_engine_snapshot.scoring", scoring))
    for source, data in sources:
        for key in keys:
            if key not in facts and key in data:
                facts[key] = {"value": data[key], "source": source}
    return {"recorded": facts, "not_recorded": [key for key in keys if key not in facts],
            "interpretation": "只显示保存参数；没有记录的 topN、多样性和搜索门槛不补默认值。"}


def _target_check(target, peaks, tolerance, threshold, invalid_peak_count):
    if not _finite(target) or target <= 0:
        return {"status": "not_evaluable", "reason": "invalid_target_mz", "witnesses": []}
    if not _finite(tolerance) or tolerance < 0 or not _finite(threshold) or threshold < 0:
        return {"status": "not_evaluable", "reason": "saved_product_tolerance_or_threshold_missing", "target_mz": target, "witnesses": []}
    witnesses = []
    for peak in peaks:
        if peak["intensity"] < threshold:
            continue
        ppm = (peak["mz"] - target) / target * 1_000_000
        if abs(ppm) <= tolerance:
            witnesses.append({"peak_id": peak.get("peak_id"), "observed_mz": peak["mz"],
                              "intensity": peak["intensity"], "target_mz": target, "signed_ppm_error": ppm})
    if witnesses:
        return {"status": "fail", "reason": "forbidden_target_observed", "target_mz": target, "witnesses": witnesses}
    return {"status": "not_evaluable" if invalid_peak_count else "pass", "target_mz": target,
            "reason": "invalid_observed_peaks_prevent_absence_assertion" if invalid_peak_count else "forbidden_target_not_observed_above_saved_threshold",
            "witnesses": []}


def audit_saved_candidate_gates(package, candidate_ids, spectrum_id=None, library_path=None, profile=None):
    """Evaluate required/forbidden facts for selected, saved candidates only."""
    profile = profile or build_evidence_profile(package, candidate_ids, spectrum_id=spectrum_id, library_path=library_path)
    if (profile.get("scope", {}).get("result_id") != package.get("result_id")
        or profile.get("scope", {}).get("project_id") != package.get("project_id")
        or profile.get("scope", {}).get("library_sha256") != package.get("library", {}).get("sha256")):
        raise ValueError("gate profile belongs to a different result or project")
    if not isinstance(candidate_ids, list) or not candidate_ids or any(not isinstance(cid, str) for cid in candidate_ids) or len(set(candidate_ids)) != len(candidate_ids):
        raise ValueError("select distinct saved gate candidates")
    by_candidate = {c["candidate_id"]: c for c in profile.get("candidates", [])}
    saved_candidates = {c["candidate_id"]: c for c in package.get("candidates", [])}
    if any(cid not in by_candidate for cid in candidate_ids):
        raise ValueError("gate candidate is outside evidence profile")
    if any(cid not in saved_candidates or saved_candidates[cid].get("rule_local_index") != by_candidate[cid].get("rule_local_index") for cid in candidate_ids):
        raise ValueError("gate candidate differs from the saved rule identity")
    sid = profile["scope"]["spectrum_id"]
    if spectrum_id is not None and spectrum_id != sid:
        raise ValueError("gate profile belongs to a different spectrum")
    spectrum = next((s for s in package.get("spectra", []) if s["spectrum_id"] == sid), None)
    if spectrum is None:
        raise ValueError("saved gate spectrum is missing")
    rules = load_rule_metadata(library_path, package.get("library", {}).get("sha256")) if library_path else None
    settings = _settings(package, sid)
    recorded = settings["recorded"]
    tolerance = recorded.get("product_tol_ppm", {}).get("value")
    threshold = recorded.get("product_threshold", {}).get("value")
    valid_peaks = [p for p in spectrum.get("peaks", []) if _finite(p.get("mz")) and p["mz"] > 0 and _finite(p.get("intensity")) and p["intensity"] >= 0]
    invalid_peak_count = len(spectrum.get("peaks", [])) - len(valid_peaks)
    output = {"version": "1.0", "scope": profile["scope"], "saved_evaluated_scope": {
        "candidate_ids": list(candidate_ids), "candidate_count": len(candidate_ids), "spectrum_id": sid,
        "only_saved_candidates": True, "all_discarded_candidates_recovered": False},
        "candidates": [], "search_and_output_settings": settings,
        "missing_discarded_candidate_diagnostics": {"missing": True,
            "reason": "discarded_precursor_search_and_ranking_hypotheses_are_not_in_the_saved_candidate_set",
            "interpretation": "无法仅凭保存结果判断未出现候选是否被前体搜索、门控、排名、topN 或多样性筛选移除。"},
        "evaluation_kind": "source_rule_replay_on_saved_observations",
        "original_execution_log_available": False,
        "limitations": ["本审计只复核保存候选，不重鉴定、不恢复不存在的候选、不改变原门控。",
                        "requiredAny/minAny 按库的不同 productKey 计数，同时列出观测峰数；别名数不是独立证据数。",
                        "动态 forbiddenProduct 需要科学引擎按原绑定计算，当前不猜测理论质量。"]}
    for cid in candidate_ids:
        candidate = by_candidate[cid]
        ri = candidate.get("rule_local_index")
        if rules is not None:
            if not isinstance(ri, int) or not 0 <= ri < len(rules):
                raise ValueError("gate candidate rule is outside exact library")
            sources = list(rules[ri].get("evidence_conditions", []))
        else:
            sources = [item.get("source") or {} for item in profile.get("conditions", []) if item.get("candidate_id") == cid]
        witnesses_by_key = {}
        incomplete_match_count = 0
        for row in profile.get("evidence_rows", []):
            for interpretation in row.get("interpretations", []):
                if interpretation.get("candidate_id") != cid:
                    continue
                if not interpretation.get("identity_valid") or not _finite(row.get("observed_mz")) or not _finite(row.get("intensity")):
                    incomplete_match_count += 1
                    continue
                witness = {"match_id": interpretation.get("match_id"), "evidence_id": row["evidence_id"],
                           "peak_id": row["peak_id"], "observed_mz": row["observed_mz"], "intensity": row["intensity"],
                           "product_local_index": interpretation.get("product_local_index"), "target_ordinal": interpretation.get("target_ordinal")}
                witnesses_by_key.setdefault(interpretation.get("product_key"), []).append(witness)
        incomplete_match_count += sum(m.get("candidate_id") == cid for m in profile.get("unresolved_matches", []))
        records = []
        for index, source in enumerate(sources):
            condition = {"condition_index": index, "source": source, "checks": [], "status": "not_evaluable", "applies": True}
            filters = _csv(_field(source, "ionFilter", "ion_filter"))
            normalized = {token if token.startswith(("+", "-")) else "+" + token for token in filters}
            if normalized and not candidate.get("adduct"):
                condition.update(applies=None, reason="candidate_adduct_missing")
                records.append(condition)
                continue
            if normalized and candidate.get("adduct") not in normalized:
                condition.update(applies=False, status="not_applicable", reason="condition_adduct_filter_does_not_apply")
                records.append(condition)
                continue
            required_all = set(_csv(_field(source, "requiredAll", "required_all")))
            required_any = set(_csv(_field(source, "requiredAny", "required_any")))
            for kind, keys in (("required_all", required_all), ("required_any", required_any)):
                if not keys:
                    continue
                matched = sorted(keys & set(witnesses_by_key))
                refs = [w for key in matched for w in witnesses_by_key[key]]
                if kind == "required_all":
                    needed = len(keys)
                else:
                    raw_min = _field(source, "minAny", "min_any", 0)
                    try:
                        needed = max(1, int(raw_min))
                    except (TypeError, ValueError):
                        condition["checks"].append({"kind": kind, "status": "not_evaluable", "reason": "invalid_min_any", "witnesses": refs})
                        continue
                satisfied = len(matched) >= needed
                condition["checks"].append({"kind": kind, "status": "pass" if satisfied else "not_evaluable" if incomplete_match_count else "fail",
                    "required_product_keys": sorted(keys), "minimum_distinct_product_keys": needed,
                    "matched_product_keys": matched, "matched_distinct_product_key_count": len(matched),
                    "unique_observed_peak_count": len({w["peak_id"] for w in refs}), "witnesses": refs,
                    "reason": "required_product_key_condition_satisfied" if satisfied else "incomplete_native_match_identity" if incomplete_match_count else "required_product_key_condition_not_satisfied"})
            for target_text in _csv(_field(source, "forbiddenMz", "forbidden_mz")):
                try:
                    target = float(target_text)
                except ValueError:
                    target = None
                check = _target_check(target, valid_peaks, tolerance, threshold, invalid_peak_count)
                condition["checks"].append({"kind": "forbidden_mz", **check})
            theoretical = candidate.get("precursor_agreement", {}).get("theoretical_mz")
            for loss_text in _csv(_field(source, "forbiddenPrecursorLoss", "forbidden_precursor_losses")):
                try:
                    loss = float(loss_text)
                except ValueError:
                    loss = None
                if not _finite(theoretical) or not _finite(loss):
                    check = {"status": "not_evaluable", "reason": "saved_theoretical_precursor_or_loss_missing", "witnesses": []}
                else:
                    check = _target_check(theoretical - loss, valid_peaks, tolerance, threshold, invalid_peak_count)
                condition["checks"].append({"kind": "forbidden_precursor_loss", "source_loss_value": loss,
                    "calculation_semantics": "existing_engine_theoretical_precursor_mz_minus_library_loss_value", **check})
            dynamic = source.get("forbidden_products") or source.get("forbiddenProducts") or []
            xml = source.get("source_xml")
            if xml:
                try:
                    node = ET.fromstring(xml)
                    dynamic = dynamic or [{"product_key": p.get("productKey"), "expression": (p.text or "").strip()} for p in node.findall("forbiddenProduct")]
                except ET.ParseError:
                    condition["checks"].append({"kind": "source_xml", "status": "not_evaluable", "reason": "invalid_saved_condition_xml", "witnesses": []})
            for product in dynamic:
                condition["checks"].append({"kind": "forbidden_product", "status": "not_evaluable", "source_product": product,
                    "reason": "requires_engine_theoretical_product_evaluation_with_original_bindings", "witnesses": []})
            states = [check["status"] for check in condition["checks"]]
            condition["status"] = "fail" if "fail" in states else "not_evaluable" if "not_evaluable" in states else "pass"
            records.append(condition)
        states = [r["status"] for r in records if r["status"] != "not_applicable"]
        status = "no_conditions_defined" if not records else "no_applicable_conditions" if not states else "fail" if "fail" in states else "not_evaluable" if "not_evaluable" in states else "pass"
        output["candidates"].append({"candidate_id": cid, "rule_local_index": ri, "status": status, "conditions": records,
                                      "incomplete_match_identity_count": incomplete_match_count,
                                      "interpretation": "这是保存证据复核结果；fail 不表示恢复了原始淘汰日志或必须改写历史鉴定。"})
    return output
