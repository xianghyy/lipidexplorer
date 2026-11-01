"""Explain relative differences, preserving the original scientific ranking."""
from __future__ import annotations

import itertools
import json

from .claim_validation import validate_structure_claims


def _chain_claim(profile, candidate):
    # One observed reference per constituent is sufficient for validating this
    # saved combination; avoid sending hundreds of redundant aliases.
    refs = sorted({entry["evidence_ids"][0] for entry in candidate.get("chain_evidence", []) if entry["evidence_ids"]})
    if not refs:
        return {"accepted": False, "status": "unresolved", "reason_codes": ["no_chain_specific_observation"]}
    claim = {"candidate_id": candidate["candidate_id"], "role": "chain_composition",
             "value": candidate["structure_support"]["chain_composition"]["value"], "evidence_ids": refs}
    return validate_structure_claims(profile, [claim])["claims"][0]


def _meaning(evidence_id, item):
    semantic = item["semantic"]
    family = semantic.get("headgroup_family") or {}
    return json.dumps([evidence_id, sorted(semantic["fragment_types"]), family.get("name"),
                       semantic.get("diagnostic_scope"),
                       sorted((part["role"], part["value"], part["origin"]) for part in item["structure_contributions"])],
                      ensure_ascii=False, sort_keys=True)


def compare_candidate_evidence(profile):
    candidates = profile.get("candidates", [])
    if len(candidates) < 2:
        return {"version": "1.0", "scope": profile.get("scope"), "pairs": [], "status": "single_candidate",
                "original_ranking_preserved": True, "new_confidence_score": None}
    peak_sets = {c["candidate_id"]: set() for c in candidates}
    interpretations = {c["candidate_id"]: [] for c in candidates}
    for row in profile.get("evidence_rows", []):
        for interpretation in row["interpretations"]:
            cid = interpretation["candidate_id"]
            if interpretation["identity_valid"] and interpretation["applicability"]["status"] != "not_applicable":
                peak_sets[cid].add(row["evidence_id"])
                interpretations[cid].append((row["evidence_id"], interpretation))
    chain_claims = {c["candidate_id"]: _chain_claim(profile, c) for c in candidates}
    pairs = []
    for a, b in itertools.combinations(candidates, 2):
        aid, bid = a["candidate_id"], b["candidate_id"]
        shared = peak_sets[aid] & peak_sets[bid]
        a_only, b_only = peak_sets[aid] - peak_sets[bid], peak_sets[bid] - peak_sets[aid]
        same_peaks = peak_sets[aid] == peak_sets[bid]
        meaning_a = {_meaning(eid, item) for eid, item in interpretations[aid]}
        meaning_b = {_meaning(eid, item) for eid, item in interpretations[bid]}
        same_meaning = meaning_a == meaning_b
        reasons = []
        if same_peaks and same_meaning:
            reasons.append("same_observed_peaks_do_not_distinguish_candidates")
        elif same_peaks:
            reasons.append("same_peaks_have_different_structural_interpretations")
        chain_a = a["structure_support"]["chain_composition"]["status"]
        chain_b = b["structure_support"]["chain_composition"]["status"]
        if chain_a == chain_b == "unresolved":
            reasons.append("specific_chain_compositions_unresolved")
        if a.get("headgroup_families") or b.get("headgroup_families"):
            reasons.append("headgroup_family_evidence_is_not_unique_class_confirmation")
        rows = []
        for candidate, own, cid in ((a, a_only, aid), (b, b_only, bid)):
            meaningful = sorted({eid for eid, item in interpretations[cid] if eid in own and
                                 (item["structure_contributions"] or item["semantic"].get("headgroup_family"))})
            rows.append({"candidate_id": cid, "original_rank": candidate.get("rank"), "original_score": candidate.get("score"),
                         "exclusive_evidence_ids": sorted(own), "exclusive_peak_count": len(own),
                         "structurally_interpretable_exclusive_evidence_ids": meaningful,
                         "applicability": candidate["applicability"], "chain_status": candidate["structure_support"]["chain_composition"]})
        preferred, better_at = None, []
        app_a, app_b = a["applicability"]["status"], b["applicability"]["status"]
        checked_a, checked_b = chain_claims[aid], chain_claims[bid]
        if not peak_sets[aid] and not peak_sets[bid]:
            assessment = "no_applicable_observed_evidence"
        elif same_peaks and same_meaning:
            assessment = "tied_observed_evidence"
        elif same_peaks:
            assessment = "shared_peaks_with_different_structural_interpretations"
        else:
            assessment = "different_evidence_requires_structural_interpretation"
        if app_a == "applicable" and app_b == "not_applicable":
            preferred, better_at = aid, ["experimental_applicability"]
            reasons.append("other_candidate_incompatible_with_declared_experiment")
        elif app_b == "applicable" and app_a == "not_applicable":
            preferred, better_at = bid, ["experimental_applicability"]
            reasons.append("other_candidate_incompatible_with_declared_experiment")
        unresolved_semantics = any(item["semantic"]["semantic_status"] == "unresolved" for _, item in interpretations[aid] + interpretations[bid])
        if unresolved_semantics:
            reasons.append("unresolved_rule_semantics_cannot_be_counted_as_absent_structure_evidence")
        same_method_scope = (a.get('class_key') == b.get('class_key')
            and (a.get('rule_context') or {}).get('subclass_key') == (b.get('rule_context') or {}).get('subclass_key')
            and a.get('adduct') == b.get('adduct')
            and a['structure_support'].get('sum_composition', {}).get('value') == b['structure_support'].get('sum_composition', {}).get('value'))
        winner = a if checked_a['accepted'] else b
        own_peaks = a_only if winner is a else b_only
        specific_direct = {eid for entry in winner.get('chain_evidence', [])
                           if entry.get('origin') == 'direct_observation' for eid in entry['evidence_ids']} & own_peaks
        if not same_method_scope:
            reasons.append('cross_method_preference_requires_competitor_method')
        if (preferred is None and app_a == app_b == "applicable" and checked_a["accepted"] != checked_b["accepted"]
                and not unresolved_semantics and same_method_scope and specific_direct):
            preferred = aid if checked_a["accepted"] else bid
            better_at = ["chain_composition"]
            reasons.append("one_candidate_has_validated_specific_chain_combination_other_does_not")
        if preferred:
            assessment = "better_supported_at_specific_dimension"
        if app_a == "unknown" or app_b == "unknown":
            reasons.append("experimental_applicability_requires_verification")
        pairs.append({"candidate_ids": [aid, bid], "shared_evidence_ids": sorted(shared), "candidates": rows,
                      "assessment": assessment, "reason_codes": reasons,
                      "preferred_candidate_id": preferred, "better_supported_at": better_at,
                      "validated_chain_claims": {aid: checked_a, bid: checked_b},
                      "same_observed_peak_set": same_peaks, "same_interpretation_signature": same_meaning,
                      "chain_compositions_distinguishable": bool(better_at == ["chain_composition"]),
                      "preference_scope": "current_selected_candidates_and_named_dimension",
                      "unique_structure_confirmed": False})
    return {"version": "1.0", "scope": profile.get("scope"), "pairs": pairs,
            "original_ranking_preserved": True, "new_confidence_score": None,
            "comparison_limits": profile.get("comparison_limits"),
            "limitations": ["区别峰的数量不直接决定候选优劣；解释性质和适用条件需一并展示。",
                            "相同观测峰可有不同结构意义；只有显示的峰与语义均一致才标记 tied，仍不声明全局结构等价。"]}
