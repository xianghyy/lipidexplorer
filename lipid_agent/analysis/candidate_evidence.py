"""Build a complete, derived evidence profile from immutable saved matches."""
from __future__ import annotations

import copy
import hashlib
import json
import math
import re

from .rule_semantics import SEMANTIC_VERSION, interpret_rule_product, load_rule_metadata

PROFILE_VERSION = "1.2"
# d/t sphingoid bases and h hydroxy acyl chains have the same C:DB count
# syntax. Preserve the original qualifier in all bindings/claims; parsing
# these totals does not identify hydroxyl positions or establish uniqueness.
# Ether prefixes and named modifications need separate linkage semantics.
_CHAIN = re.compile(r"^(?:[OP]-)?[dth]?(\d+):(\d+)(?:CHO|COOH)?$")
_ROLES = ("class", "sum_composition", "chain_composition", "sn_position", "double_bond_position", "double_bond_geometry")


def _id(kind, *parts):
    value = json.dumps(parts, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return kind + "_" + hashlib.sha256(value.encode()).hexdigest()[:32]


def _number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _snapshot_row(package, candidate):
    """Use rank only as a locator, verifying saved rule/name/adduct before binding."""
    for snapshot in package.get("engine_snapshots", []):
        if snapshot.get("spectrum_id") != candidate["spectrum_id"]:
            continue
        result = snapshot.get("result") or {}
        rows = result.get("results", result.get("candidates", []))
        rank = candidate.get("rank")
        possible = [rows[rank - 1]] if isinstance(rank, int) and 0 < rank <= len(rows) else []
        if not possible:
            possible = rows
        matched = []
        for row in possible:
            details = row.get("details") or {}
            ri = details.get("rule_local_index", row.get("rule_local_index"))
            row_name = row.get("class_keyID") or row.get("name")
            if ri == candidate.get("rule_local_index") and row.get("adduct") == candidate.get("adduct") and row_name == candidate.get("name"):
                matched.append(row)
        if len(matched) == 1:
            return matched[0]
    return {}


def _fallback_rule(package, candidate, snapshot, annotations):
    rule = copy.deepcopy((snapshot.get("details") or {}).get("rule") or {})
    rule.setdefault("class_key", candidate.get("class_key"))
    rule.setdefault("rule_local_index", candidate.get("rule_local_index"))
    rule.setdefault("product_ions", [])
    if not rule["product_ions"]:
        relevant = [a for a in annotations.values() if a.get("rule_local_index") == candidate.get("rule_local_index")
                    and a.get("library_sha256") == package.get("library", {}).get("sha256")
                    and isinstance(a.get("product_local_index"), int)]
        if relevant:
            products = [None] * (max(a["product_local_index"] for a in relevant) + 1)
            for annotation in relevant:
                products[annotation["product_local_index"]] = copy.deepcopy(annotation.get("effective_attributes") or {})
            rule["product_ions"] = products
    return rule


def _tokens(value):
    return {v.strip() for v in re.split(r"[;,]", str(value or "")) if v.strip()}


def _applicability(candidate, spectrum, rule, context, product=None):
    checks = []
    polarity = str(spectrum.get("polarity") or context.get("polarity") or "").lower()
    adduct = candidate.get("adduct")
    charge = candidate.get("charge")
    if not isinstance(charge, (int, float)):
        charge = -1 if str(adduct).startswith("-") or adduct in {"+HCOO", "+CH3COO"} else 1
        multiplicity = re.match(r'^[+-](\d+)(?:H|NH4)$',str(adduct or ''))
        if multiplicity:
            charge *= int(multiplicity.group(1))
    experimental_charge = spectrum.get('charge')
    checks.append({'condition':'experimental_charge','status':'unknown' if experimental_charge is None else 'pass' if experimental_charge == charge else 'fail',
                   'experimental_value':experimental_charge,'candidate_value':charge})
    if polarity in {"positive", "+", "pos", "negative", "-", "neg"}:
        positive = polarity in {"positive", "+", "pos"}
        checks.append({"condition": "polarity", "status": "pass" if (charge > 0) == positive else "fail"})
        if product and isinstance(product.get("charge"), (int, float)):
            checks.append({"condition": "product_polarity", "status": "pass" if (product["charge"] > 0) == positive else "fail"})
    else:
        checks.append({"condition": "polarity", "status": "unknown"})
    input_adduct = spectrum.get("adduct") or context.get("adduct")
    if input_adduct:
        checks.append({"condition": "experiment_adduct", "status": "pass" if input_adduct == adduct else "fail",
                       "experimental_value": input_adduct, "candidate_value": adduct})
    else:
        checks.append({"condition": "experiment_adduct", "status": "unknown", "candidate_value": adduct})
    allowed = set().union(*(_tokens(item) for item in rule.get("adducts", []))) if rule.get("adducts") else set()
    if allowed:
        checks.append({"condition": "rule_adduct", "status": "pass" if adduct in allowed else "fail"})
    if product and product.get("ion_filter"):
        checks.append({"condition": "product_adduct", "status": "pass" if adduct in _tokens(product["ion_filter"]) else "fail"})
    derived = "derivat" in str(rule.get("group") or "").lower() or str(candidate.get("class_key") or "").startswith("Me")
    if derived:
        supplied = context.get("derivatization")
        method = context.get("derivatization_method") or context.get("method")
        if isinstance(supplied, dict):
            method = supplied.get("method") or method
            supplied = supplied.get("performed")
        performed = context.get("derivatization_performed", supplied)
        if performed == "performed":
            performed = True
        elif performed == "not_performed":
            performed = False
        methylation = context.get("methylation_performed")
        needs_methylation = str(candidate.get("class_key") or "").startswith("Me") or "methyl" in str(rule.get("tname") or "").lower()
        if needs_methylation and methylation is True:
            performed, method = True, "methylation"
        checks.append({"condition": "derivatization", "required": True,
                       "status": "pass" if performed is True else "fail" if performed is False or performed == "none" else "unknown"})
        if needs_methylation:
            method_name = str(method or "").strip().lower()
            accepted = {"methylation", "diazomethane", "trimethylsilyldiazomethane", "甲基化", "磷酸基甲基化", "重氮甲烷"}
            incompatible = {"biotinylation", "silylation", "acetylation", "生物素化", "硅烷化", "乙酰化"}
            checks.append({"condition": "methylation_method", "required": True, "provided_method": method,
                           "status": "pass" if method_name in accepted else "fail" if method_name in incompatible or methylation is False else "unknown"})
    status = "not_applicable" if any(c["status"] == "fail" for c in checks) else "unknown" if any(c["status"] == "unknown" for c in checks) else "applicable"
    return {"status": status, "checks": checks,
            "interpretation": "未知实验条件保留候选假设，不能当作已验证离子形式或方法适用性。"}


def _composition(bindings):
    parts = [_CHAIN.fullmatch(str(value)) for key, value in bindings.items() if re.fullmatch(r"R\d+", str(key))]
    if not parts or any(p is None for p in parts):
        return None
    return {"carbon": sum(int(p.group(1)) for p in parts), "double_bonds": sum(int(p.group(2)) for p in parts)}


def build_evidence_profile(package, candidate_ids, spectrum_id=None, library_path=None, experimental_context=None, *, max_candidates=20):
    """Return full evidence, preserving raw scores, identities, aliases and scope.

    The profile is a derived artifact. It does not mutate or validate away the
    original saved scientific result. All requested candidates share one MS2.
    """
    if not isinstance(candidate_ids, list) or not candidate_ids or (max_candidates is not None and len(candidate_ids) > max_candidates) or any(not isinstance(cid, str) for cid in candidate_ids) or len(set(candidate_ids)) != len(candidate_ids):
        raise ValueError("select one to twenty distinct saved candidates")
    by_candidate = {c["candidate_id"]: c for c in package.get("candidates", [])}
    if any(cid not in by_candidate for cid in candidate_ids):
        raise ValueError("unknown evidence candidate")
    chosen = [by_candidate[cid] for cid in candidate_ids]
    spectrum_ids = {c["spectrum_id"] for c in chosen}
    feature_ids = {c["feature_id"] for c in chosen}
    if len(spectrum_ids) != 1 or len(feature_ids) != 1:
        raise ValueError("evidence comparison requires one feature and one saved spectrum")
    sid = chosen[0]["spectrum_id"]
    if spectrum_id is not None and spectrum_id != sid:
        raise ValueError("candidate is outside the requested spectrum")
    spectrum = next((s for s in package.get("spectra", []) if s["spectrum_id"] == sid), None)
    if spectrum is None:
        raise ValueError("saved spectrum is missing")
    sha = package.get("library", {}).get("sha256")
    rules = load_rule_metadata(library_path, sha) if library_path else None
    context = copy.deepcopy(experimental_context or {})
    annotations = {a["annotation_id"]: a for a in package.get("fragment_annotations", [])}
    peaks = {p.get("peak_id"): p for p in spectrum.get("peaks", []) if p.get("peak_id")}
    maximum = max((p.get("intensity", 0) for p in peaks.values() if _number(p.get("intensity"))), default=0)
    scope = {"project_id": package.get("project_id"), "result_id": package.get("result_id"),
             "feature_id": chosen[0]["feature_id"], "spectrum_id": sid, "library_sha256": sha}
    profile = {"version": PROFILE_VERSION, "semantic_version": SEMANTIC_VERSION, "scope": scope,
               "match_contract": {"product_tol_ppm": package.get("method", {}).get("identification", {}).get("product_tol_ppm"),
                                  "source": "saved_identification_parameters", "resolution_inferred_from_decimal_places": False},
               "experimental_context": context, "candidates": [], "evidence_rows": [], "conditions": [],
               "unresolved_matches": [], "spectrum": {k: spectrum.get(k) for k in ("collision_energy", "polarity", "adduct", "input_provided", "source_file_id", "source_peak_id")},
               "library_source": "sha_verified_xml" if rules is not None else "saved_snapshot_and_annotations",
               "comparison_limits": {"selected_candidate_ids": list(candidate_ids), "saved_candidate_total": len(spectrum.get("candidate_ids", [])),
                                     "all_possible_structures_examined": False},
               "limitations": ["证据来自当前保存谱图与候选范围；相对偏好不表示排除所有可能结构。",
                               "解释模块不改变引擎原始分数、匹配或候选排序。",
                               "相同峰的多个别名只是一份观测；不同碎片也不自动视为统计独立。",
                               "level/parentKey、变量 R1/R2 不证明实际 MS3、sn 位点或双键异构信息。"]}
    rows = {}
    profile['spectrum'].update(precursor_mz=spectrum.get('precursor_mz'), charge=spectrum.get('charge'),
                               peaks=[[p.get('mz'),p.get('intensity')] for p in spectrum.get('peaks', [])])
    for candidate in chosen:
        snapshot = _snapshot_row(package, candidate)
        details = snapshot.get("details") or {}
        ri = candidate.get("rule_local_index")
        unbound = details.get('binding_status') == 'unresolved_historical_identity' or ri is None or rules is None
        if rules is not None and not unbound and (not isinstance(ri, int) or not 0 <= ri < len(rules)):
            unbound = True
        rule = rules[ri] if rules is not None and not unbound else _fallback_rule(package, candidate, snapshot, annotations)
        if rule.get("class_key") and candidate.get("class_key") and rule["class_key"] != candidate.get("class_key"):
            rule = _fallback_rule(package, candidate, snapshot, annotations)
        bindings = candidate.get("variables_sub_key") or candidate.get("chain_bindings") or details.get("variables_sub_key") or {}
        bindings = {str(k): str(v) for k, v in bindings.items()}
        app = _applicability(candidate, spectrum, rule, context)
        adduct = candidate.get("adduct")
        c = {k: copy.deepcopy(candidate.get(k)) for k in ("candidate_id", "name", "display_name", "class_key", "subclass_key", "adduct", "charge", "score", "rank", "grade", "rule_local_index", "isotope_count", "isotope_sites")}
        c['binding_status'] = details.get('binding_status', 'saved_native_identity')
        c.update(chain_bindings=bindings, binding_source="saved_candidate" if candidate.get("variables_sub_key") or candidate.get("chain_bindings") else "verified_engine_snapshot" if details.get("variables_sub_key") else "unavailable",
                 modifications=copy.deepcopy(candidate.get("variables_modifications") or details.get("variables_modifications") or {}),
                 score_components=copy.deepcopy(candidate.get("score_components") or details.get("scoring") or {}),
                 scoring_strict=copy.deepcopy(candidate.get("scoring_strict") or details.get("scoring_strict") or {}),
                 applicability=app, ion_form={"candidate_value": adduct, "experimental_value": spectrum.get("adduct"),
                 "experimental_status": "provided" if spectrum.get("adduct") else "not_provided",
                 "display": "[M]+" if adduct == "+M" else adduct,
                 "meaning": "分子离子本身带正电；无额外质子或金属添加" if adduct == "+M" else "候选采用的离子形式假设"},
                 structure_support={role: {"status": "unresolved", "value": None, "evidence_ids": [], "reason_codes": ["insufficient_specific_evidence"]} for role in _ROLES})
        c["rule_context"] = {k: copy.deepcopy(rule.get(k)) for k in ("group", "tname", "subclass_key", "subclass_name", "adducts", "substituent_targets")}
        for index, condition in enumerate(rule.get("evidence_conditions") or []):
            profile["conditions"].append({"candidate_id": c["candidate_id"], "condition_id": _id("condition", sha, ri, index),
                                          "source": copy.deepcopy(condition), "evaluation_status": "not_saved",
                                          "interpretation": "条件来自精确库版本；保存候选不证明全部门控评估细节已留存。"})
        score_data = c["score_components"]
        theoretical = candidate.get("precursor_theoretical_mz", score_data.get("precursor_theoretical_mz"))
        ppm = candidate.get("precursor_ppm_error", score_data.get("precursor_ppm_error"))
        tolerance = package.get("method", {}).get("identification", {}).get("precursor_tol_ppm")
        precursor_checked = _number(theoretical) and theoretical > 0 and _number(ppm) and _number(tolerance) and tolerance > 0
        precursor_agrees = precursor_checked and abs(ppm) <= tolerance
        c["precursor_agreement"] = {"status": "consistent" if precursor_agrees else "contradicted" if precursor_checked else "not_verified",
                                    "theoretical_mz": theoretical, "ppm_error": ppm, "tolerance_ppm": tolerance}
        cmatches = [m for m in package.get("matches", []) if m.get("candidate_id") == c["candidate_id"]]
        candidate_peak_ids, contribution_peaks = set(), {}
        families, fragment_eids = {}, set()
        for match in cmatches:
            peak = peaks.get(match.get("peak_id"))
            if peak is None:
                profile["unresolved_matches"].append({"candidate_id": c["candidate_id"], "match_id": match.get("match_id"), "reason": "observed_peak_identity_missing"})
                continue
            pid = peak["peak_id"]
            candidate_peak_ids.add(pid)
            row = rows.setdefault(pid, {"evidence_id": _id("evidence", sid, pid), "peak_id": pid, "spectrum_id": sid,
                "observed_mz": peak.get("mz"), "intensity": peak.get("intensity"),
                "relative_intensity": peak.get("intensity", 0) / maximum if maximum > 0 else None,
                "relative_intensity_basis": "saved_spectrum_base_peak", "interpretations": []})
            pi = match.get("product_local_index")
            product = rule.get("product_ions", [])[pi] if isinstance(pi, int) and 0 <= pi < len(rule.get("product_ions", [])) else None
            annotation = annotations.get(match.get("annotation_id")) or {}
            identity_valid = bool(sha and product and isinstance(pi, int) and match.get("identity_source") == "native_target"
                                  and match.get("spectrum_id") == sid and match.get("feature_id") == scope["feature_id"]
                                  and match.get("rule_local_index") == ri and _number(peak.get("mz"))
                                  and match.get("observed_mz") == peak["mz"] and match.get("intensity") == peak.get("intensity")
                                  and annotation.get("library_sha256") == sha
                                  and annotation.get("rule_local_index") == ri and annotation.get("product_local_index") == pi
                                  and product.get("product_key") == match.get("product_key"))
            semantic = interpret_rule_product(product or {}, rule, pi)
            match_app = _applicability(candidate, spectrum, rule, context, product)
            interpretation = {k: copy.deepcopy(match.get(k)) for k in ("match_id", "candidate_id", "rule_local_index", "product_local_index", "target_ordinal", "product_key", "theoretical_mz", "ppm_error", "identity_source")}
            interpretation.update(semantic=semantic, identity_valid=identity_valid, applicability=match_app, structure_contributions=[])
            observed, theoretical = peak.get("mz"), match.get("theoretical_mz")
            product_tol = profile["match_contract"]["product_tol_ppm"]
            checked = _number(observed) and _number(theoretical) and theoretical > 0 and _number(product_tol) and product_tol > 0
            actual_ppm = (observed-theoretical)/theoretical*1e6 if checked else None
            interpretation["mass_agreement"] = {"status": "consistent" if checked and abs(actual_ppm) <= product_tol else "contradicted" if checked else "not_verified",
                                                 "ppm_error": actual_ppm, "tolerance_ppm": product_tol}
            if identity_valid and (not checked or abs(actual_ppm) <= product_tol) and match_app["status"] != "not_applicable" and semantic["semantic_status"] != "unresolved":
                if "precursor_related" not in semantic["fragment_types"]:
                    fragment_eids.add(row["evidence_id"])
                family = semantic.get("headgroup_family")
                if family:
                    families.setdefault(family["name"], set()).add(row["evidence_id"])
                kind = semantic.get("contribution_kind")
                sites = semantic["retained_sites"] if kind == "direct_chain" else semantic["lost_sites"] if kind == "chain_loss" else []
                # Single-chain inference never resolves an arithmetic combination of chains.
                if len(sites) == 1 and sites[0] in bindings and _CHAIN.fullmatch(bindings[sites[0]]):
                    site = sites[0]
                    origin = "direct_observation" if kind == "direct_chain" else "precursor_transition_inference"
                    parent_key = semantic.get("parent_key")
                    parent_products = [(index, p) for index, p in enumerate(rule.get("product_ions", [])) if p and p.get("product_key") == parent_key]
                    parent_observed = not parent_key
                    if parent_key and len(parent_products) == 1:
                        parent_index, parent_product = parent_products[0]
                        for pm in cmatches:
                            pa = annotations.get(pm.get("annotation_id")) or {}
                            pp = peaks.get(pm.get("peak_id")) or {}
                            if (pm.get("product_local_index") == parent_index and pm.get("product_key") == parent_key
                                and pm.get("identity_source") == "native_target" and pm.get("spectrum_id") == sid
                                and pm.get("feature_id") == scope["feature_id"] and pm.get("rule_local_index") == ri
                                and pa.get("library_sha256") == sha and pa.get("rule_local_index") == ri
                                and pa.get("product_local_index") == parent_index and pp
                                and pm.get("observed_mz") == pp.get("mz") and pm.get("intensity") == pp.get("intensity")
                                and _applicability(candidate, spectrum, rule, context, parent_product)["status"] != "not_applicable"):
                                parent_observed = True
                                break
                    if parent_observed and (kind == "direct_chain" or precursor_agrees):
                        interpretation["structure_contributions"].append({"role": "chain_composition", "site": site,
                            "value": bindings[site], "origin": origin, "evidence_id": row["evidence_id"]})
                        contribution_peaks.setdefault(site, {}).setdefault(origin, set()).add(row["evidence_id"])
            row["interpretations"].append(interpretation)
        c["unique_observed_peak_count"] = len(candidate_peak_ids)
        c["match_relation_count"] = len(cmatches)
        c["headgroup_families"] = [{"name": family, "evidence_ids": sorted(eids), "exclusive_to_class": False} for family, eids in sorted(families.items())]
        if fragment_eids:
            c["structure_support"]["class"] = {"status": "rule_consistent", "value": c["class_key"], "evidence_ids": sorted(fragment_eids),
                "reason_codes": ["fragment_matches_are_rule_consistent", "class_selectivity_not_established"]}
        composition = _composition(bindings)
        if composition and precursor_agrees:
            c["structure_support"]["sum_composition"] = {"status": "precursor_consistent", "value": composition,
                "evidence_ids": sorted(fragment_eids), "reason_codes": ["saved_candidate_precursor_mass_agrees", "composition_depends_on_candidate_class_and_ion_form"]}
            if any(re.match(r"^[dth]", value) for value in bindings.values()):
                c["structure_support"]["sum_composition"]["reason_codes"].append("carbon_double_bond_total_does_not_report_oxygen_qualifiers")
        chain_entries = []
        for site, value in sorted(bindings.items()):
            if not re.fullmatch(r"R\d+", site):
                continue
            supports = contribution_peaks.get(site, {})
            origin = "direct_observation" if supports.get("direct_observation") else "precursor_transition_inference" if supports else "candidate_enumeration_only"
            chain_entries.append({"site": site, "value": value, "origin": origin,
                                  "evidence_ids": sorted(set().union(*supports.values())) if supports else []})
        # One isobaric observation cannot directly establish two different chains.
        site_evidence = {}
        for entry in chain_entries:
            for eid in entry["evidence_ids"]:
                site_evidence.setdefault(eid, []).append(entry)
        for eid, entries in site_evidence.items():
            if len(entries) > 1:
                for entry in entries:
                    entry.setdefault("shared_observation_sites", []).extend(e["site"] for e in entries if e is not entry)
                if len({entry["value"] for entry in entries}) > 1:
                    for entry in entries:
                        entry["evidence_ids"].remove(eid)
                        entry.setdefault("ambiguity_reason_codes", []).append("one_peak_has_alternative_chain_assignments")
                        if not entry["evidence_ids"]:
                            entry["origin"] = "candidate_enumeration_only"
                elif precursor_agrees:
                    for entry in entries:
                        entry["origin"] = "shared_observation_and_composition_inference"
                else:
                    # Without total composition there is no observed multiplicity.
                    for entry in entries[1:]:
                        entry["evidence_ids"].remove(eid)
                        if not entry["evidence_ids"]:
                            entry["origin"] = "candidate_enumeration_only"
        unsupported = [entry for entry in chain_entries if not entry["evidence_ids"]]
        supported = [entry for entry in chain_entries if entry["evidence_ids"]]
        # The complementary chain is explicit arithmetic inference, not a second detection.
        if len(chain_entries) == 2 and len(unsupported) == 1 and len(supported) == 1 and composition and precursor_agrees:
            unsupported[0].update(origin="composition_balance_inference", dependency_sites=[supported[0]["site"]],
                                  evidence_ids=list(supported[0]["evidence_ids"]))
        c["chain_evidence"] = chain_entries
        resolved = [entry for entry in chain_entries if entry["evidence_ids"]]
        c["structure_support"]["chain_composition"] = {"status": "supported" if chain_entries and len(resolved) == len(chain_entries) else "partial" if resolved else "unresolved",
            "value": [entry["value"] for entry in chain_entries], "evidence_ids": sorted({eid for entry in resolved for eid in entry["evidence_ids"]}),
            "reason_codes": ["chain_values_and_support_origins_listed_separately"] if resolved else ["headgroup_or_enumeration_does_not_resolve_chains"]}
        profile["candidates"].append(c)
    profile["evidence_rows"] = sorted(rows.values(), key=lambda row: (row["observed_mz"], row["peak_id"]))
    matched_ids = set(rows)
    profile["unexplained_peaks"] = [{"peak_id": pid, "mz": p.get("mz"), "intensity": p.get("intensity"),
        "relative_intensity": p.get("intensity", 0) / maximum if maximum > 0 else None} for pid, p in peaks.items() if pid not in matched_ids]
    profile["counts"] = {"candidate_count": len(chosen), "observed_evidence_peak_count": len(rows),
                         "interpretation_count": sum(len(row["interpretations"]) for row in rows.values()),
                         "unexplained_peak_count": len(profile["unexplained_peaks"])}
    return profile
