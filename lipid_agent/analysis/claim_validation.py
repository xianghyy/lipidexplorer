"""Validate concrete claim values and combinations against a bounded profile."""
from __future__ import annotations

from collections import Counter


def validate_structure_claims(profile, claims):
    if not isinstance(claims, list) or len(claims) > 100:
        raise ValueError("structure claims must be a list of at most one hundred objects")
    candidates = {c["candidate_id"]: c for c in profile.get("candidates", [])}
    evidence = {row["evidence_id"]: row for row in profile.get("evidence_rows", [])}
    results = []
    for claim in claims:
        if not isinstance(claim, dict):
            raise ValueError("structure claim must be an object")
        reasons = []
        candidate_id = claim.get("candidate_id")
        candidate = candidates.get(candidate_id) if isinstance(candidate_id, str) else None
        role = claim.get("role")
        value = claim.get("value")
        refs = claim.get("evidence_ids")
        if set(claim) - {"claim_id", "candidate_id", "role", "value", "evidence_ids"}:
            reasons.append("unknown_claim_field")
        if not candidate:
            reasons.append("candidate_outside_profile")
        valid_refs = isinstance(refs, list) and bool(refs) and len(refs) <= 100 and all(isinstance(ref, str) for ref in refs) and len(set(refs)) == len(refs)
        if not valid_refs:
            reasons.append("distinct_observed_evidence_references_required")
        accepted_refs = []
        for ref in refs if valid_refs else []:
            row = evidence.get(ref)
            rows = [] if row is None or candidate is None else [i for i in row["interpretations"] if i["candidate_id"] == candidate["candidate_id"]]
            if not any(i["identity_valid"] and i["applicability"]["status"] != "not_applicable" for i in rows):
                reasons.append("evidence_identity_or_candidate_mismatch")
            else:
                accepted_refs.append(ref)
        status = "unresolved"
        if candidate:
            if candidate["applicability"]["status"] == "not_applicable":
                reasons.append("experimental_conditions_incompatible")
            elif candidate["applicability"]["status"] == "unknown":
                reasons.append("experimental_conditions_unverified")
            support = candidate["structure_support"].get(role) if isinstance(role, str) else None
            if support is None:
                reasons.append("unknown_structure_role")
            elif role in {"sn_position", "double_bond_position", "double_bond_geometry"}:
                reasons.append("method_specific_structure_evidence_not_available")
            elif role == "class":
                reasons.append("rule_or_shared_headgroup_match_does_not_confirm_specific_class")
            elif role == "sum_composition":
                if value != support["value"] or support["status"] != "precursor_consistent":
                    reasons.append("specific_total_composition_not_supported")
                else:
                    status = "inferred"
            elif role == "chain_composition":
                if not isinstance(value, list) or any(not isinstance(v, str) for v in value):
                    reasons.append("unordered_chain_composition_list_required")
                elif not support["value"]:
                    reasons.append("candidate_chain_bindings_unavailable")
                elif Counter(value) != Counter(support["value"] or []):
                    reasons.append("specific_chain_values_differ_from_candidate")
                elif support["status"] != "supported":
                    reasons.append("complete_chain_evidence_combination_missing")
                else:
                    entries = candidate.get("chain_evidence", [])
                    if any(not set(entry["evidence_ids"]) & set(accepted_refs) for entry in entries):
                        reasons.append("each_chain_requires_observed_or_explicit_inference_dependency")
                    else:
                        status = "inferred" if any(entry["origin"] != "direct_observation" for entry in entries) else "supported"
        accepted = not reasons and status in {"supported", "inferred"}
        results.append({**claim, "accepted": accepted, "status": status if accepted else "unresolved",
                        "reason_codes": sorted(set(reasons)), "validation_scope": "specific_value_and_combination",
                        "unique_structure_confirmed": False,
                        "interpretation": "通过只支持所列结构层级及具体值；不确认 sn、双键异构或全局唯一结构。"})
    return {"version": "1.0", "scope": profile.get("scope"), "claims": results,
            "validation_scope": "specific_value_and_combination", "unique_structure_confirmed": False}
