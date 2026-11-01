"""Executable Oxidized Glycerophospholipid (OxPC, OxPE, OxPS, OxPG, OxPI, OxPA, EtherOxPC, EtherOxPE)
decision graph over identity-verified physical evidence.
"""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = "ox_phospholipid_ms2"
METHOD_VERSION = "1.0.0"

OX_CLASSES = {
    "OxPC", "OxPE", "OxPS", "OxPG", "OxPI", "OxPA",
    "EtherOxPC", "EtherOxPE",
}

DIAGNOSTIC_HEADGROUPS = {
    # OxPC / EtherOxPC
    "(P-Cho)+H", "PC_demethyl_head", "PC_glycerophosphate_head", "M-CH3",
    # OxPE / EtherOxPE
    "NL_head", "C2H7NO4P", "M-FA1-FA2+H2O-H",
    # OxPS
    "NL_serine", "C3H8NO6P", "GP-H3O",
    # OxPI
    "InositolP",
    # OxPG
    "GP-H3O",
    # OxPA
    "PO3", "H2PO4", "GP-H", "M+H-H2O", "DG(R1/R2)-OH",
}

OXIDIZED_CHAIN_DIAGNOSTICS = {
    "R2-H", "R2-H-H2O", "R2-H-CO2",
    "OxFA_diag_5_HETE", "OxFA_diag_12_HETE", "OxFA_diag_15_HETE",
    "OxFA_diag_9_HODE", "OxFA_diag_13_HODE",
}

ETHER_ALKYL_LYSO_PRODUCTS = {
    "LPC(R1)-CH3", "LPE(R1)-H",
}


def _product_matches(key: str, alias: str) -> bool:
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or "").strip()
    alias = str(alias or "").strip()
    if key == alias:
        return True
    k_unbracket = key[1:-1] if key.startswith("[") and key.endswith("]") else key
    a_unbracket = alias[1:-1] if alias.startswith("[") and alias.endswith("]") else alias
    if k_unbracket == a_unbracket:
        return True
    normalized = re.sub(r"_lv\d+(?:__variant_\d+)?$", "", k_unbracket)
    return normalized == a_unbracket


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name("manifest.json").read_text(encoding="utf8"))


def _is_ox(candidate: dict) -> bool:
    rule = candidate.get("rule_context") or {}
    cls = candidate.get("class_key")
    subclass = candidate.get("subclass_key") or rule.get("subclass_key")
    if cls in OX_CLASSES:
        return True
    # In some engines, ox lipids may be designated with class PC/PE and subclass oxidized/aldehyde/carboxylic
    if cls in ("PC", "PE") and subclass in ("oxidized", "alkyl-oxidized", "aldehyde", "carboxylic"):
        return True
    return False


def _is_ether_ox(candidate: dict) -> bool:
    cls = candidate.get("class_key")
    subclass = candidate.get("subclass_key") or ""
    return cls in ("EtherOxPC", "EtherOxPE") or "alkyl-oxidized" in subclass


def _detect_adduct_signatures(profile: dict) -> dict:
    """Analyze MS2 spectrum for characteristic neutral losses & headgroups."""
    spectrum = profile.get("spectrum", {})
    peaks = spectrum.get("peaks", [])
    precursor_mz = spectrum.get("precursor_mz", 0.0)

    has_pe_nl = False       # NL 141.019
    has_serine_nl = False   # NL 87.032
    has_pc_headgroup = False # m/z 184.0739
    has_pe_headgroup = False # m/z 140.0113
    has_pi_headgroup = False # m/z 241.0113

    if precursor_mz > 0 and peaks:
        for p in peaks:
            mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, "mz", 0.0)
            diff = precursor_mz - mz
            if abs(diff - 141.019) < 0.05:
                has_pe_nl = True
            elif abs(diff - 87.032) < 0.05:
                has_serine_nl = True
            if abs(mz - 184.0739) < 0.05:
                has_pc_headgroup = True
            elif abs(mz - 140.0113) < 0.05:
                has_pe_headgroup = True
            elif abs(mz - 241.0113) < 0.05:
                has_pi_headgroup = True

    return {
        "has_pe_nl": has_pe_nl,
        "has_serine_nl": has_serine_nl,
        "has_pc_headgroup": has_pc_headgroup,
        "has_pe_headgroup": has_pe_headgroup,
        "has_pi_headgroup": has_pi_headgroup,
    }


def evaluate_ox_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("Oxidized glycerophospholipid review requires a saved candidate profile")
    if not profile.get("candidates"):
        return {
            "method_id": METHOD_ID,
            "method_version": METHOD_VERSION,
            "scope": profile.get("scope"),
            "status": "no_saved_candidates",
            "candidates": [],
            "ranking_action": "preserve",
            "recommended_top_candidate_id": None,
            "comparison_pairs": [],
        }

    tree = json.loads(Path(__file__).with_name("decision-tree.json").read_text(encoding="utf8"))
    candidates = profile["candidates"]
    ids = [c["candidate_id"] for c in candidates]
    interpretations = {cid: [] for cid in ids}
    rows_by_id = {}

    for row in profile.get("evidence_rows", []):
        eid = row["evidence_id"]
        rows_by_id[eid] = row
        for inter in row.get("interpretations", []):
            cid = inter.get("candidate_id")
            if cid in interpretations:
                interpretations[cid].append({
                    "evidence_id": eid,
                    "product_key": inter.get("product_key"),
                    "theoretical_mz": inter.get("theoretical_mz"),
                    "observed_mz": row.get("observed_mz"),
                    "ppm_error": inter.get("ppm_error"),
                    "intensity": row.get("intensity", 0.0),
                    "semantic": inter.get("semantic", {}),
                    "identity_valid": inter.get("identity_valid", False),
                    "applicability": inter.get("applicability", {}).get("status", "applicable"),
                })

    results = []
    adduct_signatures = _detect_adduct_signatures(profile)

    for c in candidates:
        cid = c["candidate_id"]
        cls = c.get("class_key")
        subclass = c.get("subclass_key", "oxidized")
        adduct = c.get("adduct", "+H")
        inters = interpretations[cid]

        scope_ok = _is_ox(c)
        is_ether = _is_ether_ox(c)

        # Collect branch rule metadata from decision tree
        tree_key = f"{cls}_{subclass}" if cls in ("PC", "PE") and subclass in ("aldehyde", "carboxylic") else cls
        class_meta = tree.get("classes", {}).get(tree_key, {})
        branch = class_meta.get("adduct_branches", {}).get(adduct, {})
        allowed_class_prods = set(branch.get("class_products", []))
        allowed_adduct_diag = set(branch.get("adduct_diagnostic_products", []))
        allowed_chain_prods = set(branch.get("chain_products", []))
        forbidden_prods = set(branch.get("forbidden_products", []))

        # Separate evidence
        class_refs = set()
        chain_refs = set()
        ox_diag_refs = set()
        matched_diag_keys = set()
        forbidden_violations = set()

        for hit in inters:
            pkey = hit.get("product_key", "")
            eid = hit["evidence_id"]
            if not hit.get("identity_valid", True):
                continue
            if hit.get("applicability") == "not_applicable":
                continue

            # Check forbidden products (e.g. sn-1 carboxylate in EtherOx)
            if any(_product_matches(pkey, f) for f in forbidden_prods):
                forbidden_violations.add(eid)

            # Class headgroup evidence
            if any(_product_matches(pkey, cp) for cp in (allowed_class_prods | DIAGNOSTIC_HEADGROUPS)):
                class_refs.add(eid)
                if any(_product_matches(pkey, dp) for dp in allowed_adduct_diag):
                    matched_diag_keys.add(pkey)

            # Chain evidence
            if any(_product_matches(pkey, ch) for ch in allowed_chain_prods):
                chain_refs.add(eid)

            # Ox-specific diagnostic evidence
            if any(_product_matches(pkey, oxp) for oxp in OXIDIZED_CHAIN_DIAGNOSTICS):
                ox_diag_refs.add(eid)
                chain_refs.add(eid)

            # Ether-specific alkyl lyso fragment
            if is_ether and any(_product_matches(pkey, alp) for alp in ETHER_ALKYL_LYSO_PRODUCTS):
                chain_refs.add(eid)

        # Trace and decision checks
        trace = []
        trace.append({"step": "scope_check", "status": "passed" if scope_ok else "failed"})

        if not scope_ok:
            results.append({
                "candidate_id": cid,
                "name": c.get("name"),
                "class_key": cls,
                "rank": c.get("rank", 99),
                "adduct_hypothesis": adduct,
                "supported_structure_level": "unresolved",
                "method_coverage": "not_covered",
                "candidate_retained": True,
                "decision_trace": trace,
            })
            continue

        # Check physical forbidden violation (Axiom 3: Ether sn-1 cannot cleave as carboxylate)
        has_forbidden_violation = bool(forbidden_violations)
        trace.append({
            "step": "forbidden_product_check",
            "status": "violated" if has_forbidden_violation else "passed",
            "violations": list(forbidden_violations),
        })

        # Headgroup support
        class_ok = bool(class_refs) or (
            cls in ("OxPC", "EtherOxPC", "PC") and adduct_signatures["has_pc_headgroup"]
        ) or (
            cls in ("OxPE", "EtherOxPE", "PE") and (adduct_signatures["has_pe_nl"] or adduct_signatures["has_pe_headgroup"])
        ) or (
            cls == "OxPS" and adduct_signatures["has_serine_nl"]
        ) or (
            cls == "OxPI" and adduct_signatures["has_pi_headgroup"]
        )
        trace.append({"step": "class_headgroup_check", "status": "passed" if class_ok else "failed"})

        # Chain evidence
        binding = c.get("chain_bindings") or {}
        entries = c.get("chain_evidence", [])
        supported_entries = [e for e in entries if e.get("origin") == "direct_observation"]
        inferred_entries = [e for e in entries if e.get("origin") == "composition_balance_inference"]

        # Exact chain count
        # In EtherOx, sn-1 is alkyl and sn-2 is oxidized acyl.
        # In diacyl Ox, sn-1 is acyl and sn-2 is oxidized acyl.
        has_ox_specific_evidence = bool(ox_diag_refs) or any(
            "ox" in str(e.get("value", "")).lower() or "h" in str(e.get("value", "")).lower()
            for e in supported_entries
        ) or bool(chain_refs)

        # Hierarchy evaluation
        level = "class"
        if class_ok:
            level = "sum_composition"
            # Molecular species requires valid chain observations and oxidation proof without forbidden violations
            if not has_forbidden_violation and class_ok:
                if is_ether:
                    # sn-1 alkyl confirmed via lyso/balance, sn-2 oxidized acyl confirmed directly
                    if (supported_entries or chain_refs) and has_ox_specific_evidence:
                        level = "molecular_species"
                else:
                    # Regular diacyl Ox: requires direct chain observations and oxidation confirmation
                    if len(supported_entries) >= 2 and has_ox_specific_evidence:
                        level = "molecular_species"
                    elif len(supported_entries) == 1 and inferred_entries and has_ox_specific_evidence:
                        level = "molecular_species"
                    elif chain_refs and has_ox_specific_evidence:
                        level = "molecular_species"

        if has_forbidden_violation:
            level = "contradicted"

        trace.append({"step": "structure_level_resolution", "resolved_level": level})

        per_level = {
            "class": {
                "status": "supported" if class_ok and not has_forbidden_violation else "unconfirmed",
                "value": cls,
                "evidence_ids": sorted(class_refs),
            },
            "sum_composition": {
                "status": "supported_conditionally" if level in ("sum_composition", "molecular_species") else "unconfirmed",
                "value": c.get("structure_support", {}).get("sum_composition", {}).get("value"),
                "evidence_ids": sorted(class_refs | chain_refs),
            },
            "chain_composition": {
                "status": "supported" if level == "molecular_species" else "partial" if chain_refs else "unconfirmed",
                "value": binding if level == "molecular_species" else None,
                "evidence_ids": sorted(chain_refs),
            },
            "molecular_species": {
                "status": "supported" if level == "molecular_species" else "unconfirmed",
                "value": binding if level == "molecular_species" else None,
                "evidence_ids": sorted(chain_refs),
            },
            "sn_position": {
                "status": "unconfirmed",
                "value": None,
                "evidence_ids": [],
                "reason_codes": ["not_supported_by_standard_ms2"],
            },
            "double_bond_position": {
                "status": "unconfirmed",
                "value": None,
                "evidence_ids": [],
                "reason_codes": ["not_supported_by_standard_ms2"],
            },
            "double_bond_geometry": {
                "status": "unconfirmed",
                "value": None,
                "evidence_ids": [],
                "reason_codes": ["not_supported_by_standard_ms2"],
            },
        }

        results.append({
            "candidate_id": cid,
            "name": c.get("name"),
            "class_key": cls,
            "rank": c.get("rank", 99),
            "adduct_hypothesis": adduct,
            "adduct_diagnostic_keys": sorted(matched_diag_keys),
            "supported_structure_level": level,
            "structure_levels": per_level,
            "has_ox_specific_evidence": has_ox_specific_evidence,
            "has_forbidden_violation": has_forbidden_violation,
            "method_coverage": "covered",
            "candidate_retained": True,
            "class_evidence_ids": sorted(class_refs),
            "chain_evidence_ids": sorted(chain_refs),
            "ox_diagnostic_ids": sorted(ox_diag_refs),
            "decision_trace": trace,
        })

    # Cross-candidate comparison and reranking determination
    engine_top = candidates[0]["candidate_id"]
    top_result = next((r for r in results if r["candidate_id"] == engine_top), None)

    ranking_action = "preserve"
    recommended_top = engine_top
    rerank_reason = "engine_top_preserved_under_valid_evidence"

    # Find candidate with highest evidence quality
    best_candidate = None
    best_score = -1

    for r in results:
        lvl = r.get("supported_structure_level", "unresolved")
        cov = r.get("method_coverage") == "covered"
        viol = r.get("has_forbidden_violation", False)
        ox_ev = r.get("has_ox_specific_evidence", False)

        score = 0
        if cov and not viol:
            if lvl == "molecular_species" and ox_ev:
                score = 100 + len(r.get("chain_evidence_ids", [])) + len(r.get("ox_diagnostic_ids", [])) * 2
            elif lvl == "sum_composition" and ox_ev:
                score = 50 + len(r.get("class_evidence_ids", []))
            elif lvl == "class":
                score = 20
        elif not cov:
            # Competitor from other non-Ox classes
            score = 10

        if score > best_score:
            best_score = score
            best_candidate = r

    if best_candidate and best_candidate["candidate_id"] != engine_top:
        # Check if best candidate significantly beats engine top
        top_lvl = top_result.get("supported_structure_level") if top_result else "unresolved"
        top_cov = top_result.get("method_coverage") == "covered" if top_result else False
        top_viol = top_result.get("has_forbidden_violation", False) if top_result else False

        if (not top_cov) or top_viol or (top_lvl in ("class", "unresolved", "contradicted") and best_score >= 100):
            ranking_action = "recommend_rerank"
            recommended_top = best_candidate["candidate_id"]
            rerank_reason = f"Candidate {best_candidate.get('name')} supported at {best_candidate.get('supported_structure_level')} with verified oxidation diagnostic fragments."

    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai + 1:]:
            a_score = 100 if a.get("supported_structure_level") == "molecular_species" else 50 if a.get("supported_structure_level") == "sum_composition" else 10
            b_score = 100 if b.get("supported_structure_level") == "molecular_species" else 50 if b.get("supported_structure_level") == "sum_composition" else 10
            preferred = a["candidate_id"] if a_score > b_score else b["candidate_id"] if b_score > a_score else None
            pairs.append({
                "candidate_ids": [a["candidate_id"], b["candidate_id"]],
                "preferred_candidate_id": preferred,
                "reason": "discrimination_based_on_oxidation_evidence_and_structure_level",
            })

    return {
        "method_id": METHOD_ID,
        "method_version": METHOD_VERSION,
        "scope": profile.get("scope"),
        "status": "reviewed",
        "candidates": results,
        "ranking_action": ranking_action,
        "recommended_top_candidate_id": recommended_top,
        "rerank_reason": rerank_reason,
        "comparison_pairs": pairs,
    }
