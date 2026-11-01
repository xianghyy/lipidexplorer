"""Review implementation for Gangliosides (GM, GD, GT, GQ, NGcGM3, SPHG1)."""
from __future__ import annotations

import json
from pathlib import Path
import re

METHOD_ID = "ganglioside_ms2"
METHOD_VERSION = "1.0.0"

_GANGLIO_CLASSES = {
    "gm3", "gm2", "gm1", "gd3", "gd2", "gd1a", "gd1b", "gd1",
    "gt1a", "gt1b", "gt1c", "gt1", "gt2", "gt3", "gq1c", "gq1b", "gq1",
    "ngcgm3", "sphg1", "ganglioside", "gangliosides"
}

_FORMULA_OFFSETS = {
    "sphg1":  (6,  13, 1, 7),
    "gm3":    (23, 38, 2, 21),
    "gm2":    (31, 51, 3, 26),
    "gm1":    (37, 61, 3, 31),
    "gd3":    (34, 55, 3, 29),
    "gd2":    (42, 68, 4, 34),
    "gd1a":   (48, 78, 4, 39),
    "gd1b":   (48, 78, 4, 39),
    "gd1":    (48, 78, 4, 39),
    "gt3":    (45, 72, 4, 37),
    "gt2":    (53, 85, 5, 42),
    "gt1a":   (59, 95, 5, 47),
    "gt1b":   (59, 95, 5, 47),
    "gt1c":   (59, 95, 5, 47),
    "gt1":    (59, 95, 5, 47),
    "gq1c":   (70, 112, 6, 55),
    "gq1b":   (70, 112, 6, 55),
    "gq1":    (70, 112, 6, 55),
    "ngcgm3": (23, 38, 2, 22),
}

MONO_MASS = {
    "H": 1.00782503223,
    "C": 12.0,
    "N": 14.00307400443,
    "O": 15.99491461957,
}


def _product_matches(actual: str, expected_pattern: str) -> bool:
    if not actual or not expected_pattern:
        return False
    if actual == expected_pattern:
        return True
    pattern = expected_pattern.replace("(", r"\(").replace(")", r"\)").replace("[", r"\[").replace("]", r"\]")
    pattern = pattern.replace("R1", r"[A-Za-z0-9:_]+").replace("R2", r"[A-Za-z0-9:_]+").replace("R3", r"[A-Za-z0-9:_]+").replace("FA", r"[A-Za-z0-9:_]+")
    return bool(re.fullmatch(pattern, actual))


def _is_ganglioside(candidate: dict) -> bool:
    ck = (candidate.get("class_key") or "").lower()
    name = (candidate.get("name") or "").lower()
    return any(k in ck or k in name for k in _GANGLIO_CLASSES)


def parse_ganglioside_comp(name: str) -> str | None:
    if not name:
        return None
    s = str(name).split("|")[0].lower()
    m_chains = re.findall(r"[dt]?(\d+)[:_](\d+)", s)
    if not m_chains:
        m_chains = re.findall(r"(\d+)[:_](\d+)", str(name))
    if not m_chains:
        return None
    total_c = sum(int(c) for c, db in m_chains)
    total_db = sum(int(db) for c, db in m_chains)
    return f"{total_c}:{total_db}"


def get_ganglioside_subclass_key(class_key: str, name: str) -> str:
    s = f"{class_key} {name}".lower()
    for k in sorted(_FORMULA_OFFSETS.keys(), key=len, reverse=True):
        if k in s:
            return k
    return "gm3"


def estimate_ganglioside_mz(ck: str, name: str, adduct: str = "-H") -> float | None:
    if not name:
        return None
    comp_str = parse_ganglioside_comp(name)
    if not comp_str or ":" not in comp_str:
        return None
    c_cer, db = [int(x) for x in comp_str.split(":")]
    
    sub_key = get_ganglioside_subclass_key(ck, name)
    d_c, d_h, n_count, o_count = _FORMULA_OFFSETS.get(sub_key, (23, 38, 2, 21))
    
    total_c = c_cer + d_c
    total_h = 2 * c_cer - 2 * db + d_h
    
    mass = (total_c * MONO_MASS["C"] + 
            total_h * MONO_MASS["H"] + 
            n_count * MONO_MASS["N"] + 
            o_count * MONO_MASS["O"])
    
    add = (adduct or "-H").strip()
    if add in ("-H", "[M-H]-"):
        return mass - MONO_MASS["H"]
    if add in ("-2H", "[M-2H]2-"):
        return (mass - 2 * MONO_MASS["H"]) / 2.0
    if add in ("-3H", "[M-3H]3-"):
        return (mass - 3 * MONO_MASS["H"]) / 3.0
    if add in ("-4H", "[M-4H]4-"):
        return (mass - 4 * MONO_MASS["H"]) / 4.0
    if add in ("+H", "[M+H]+"):
        return mass + MONO_MASS["H"]
    if add in ("+Na", "[M+Na]+"):
        return mass + 22.989769282
    if add in ("+NH4", "[M+NH4]+"):
        return mass + 18.033823
    if add in ("+2H", "[M+2H]2+"):
        return (mass + 2 * MONO_MASS["H"]) / 2.0
    if add in ("+2NH4", "[M+2NH4]2+"):
        return (mass + 2 * 18.033823) / 2.0
    if add in ("+HCOO", "[M+HCOO]-"):
        return mass + 44.998201
        
    return mass


def evaluate_ganglioside_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("Ganglioside review requires a saved candidate profile")
    if not profile.get("candidates"):
        return {
            "method_id": METHOD_ID,
            "method_version": METHOD_VERSION,
            "method_coverage": "not_applicable",
            "scope": profile.get("scope"),
            "status": "no_saved_candidates",
            "candidates": [],
            "supported_structure_level": "unresolved",
            "preferred_candidate_id": None,
            "engine_top_candidate_id": None,
            "decision": "no_saved_candidates",
            "ranking_action": "preserve",
            "original_ranking_preserved": True,
            "pairwise_comparisons": [],
            "new_confidence_score": None,
        }

    tree_path = Path(__file__).with_name("decision-tree.json")
    graph = json.loads(tree_path.read_text(encoding="utf8")) if tree_path.exists() else {}
    adduct_branches = graph.get("adduct_branches", {})

    candidates = profile["candidates"]
    ids = [c["candidate_id"] for c in candidates]
    if len(ids) != len(set(ids)):
        raise ValueError("candidate IDs must be distinct")

    # Interpretations from evidence rows (if provided)
    interpretations = {cid: {} for cid in ids}
    for row in profile.get("evidence_rows", []):
        for item in row.get("interpretations", []):
            cid = item.get("candidate_id")
            if (cid in interpretations and item.get("identity_valid")
                    and item.get("applicability", {}).get("status") != "not_applicable"):
                interpretations[cid].setdefault(row["evidence_id"], []).append(item)

    scope = profile.get("scope") or {}
    spectrum = profile.get("spectrum") or profile.get("input") or {}
    precursor_mz = scope.get("precursor_mz") or spectrum.get("precursor_mz")
    peaks = spectrum.get("peaks", [])

    # Check for direct MS2 diagnostic peaks in spectrum
    def has_peak(target_mz: float, tol_ppm: float = 25.0) -> tuple[bool, float]:
        max_int = 0.0
        found = False
        for p in peaks:
            mz = float(p[0])
            ppm = abs(mz - target_mz) / target_mz * 1e6
            if ppm <= tol_ppm:
                found = True
                max_int = max(max_int, float(p[1]))
        return found, max_int

    has_neu5ac_b1, int_290 = has_peak(290.0881)
    has_neu5ac_dehyd, int_272 = has_peak(272.0775)
    has_neu5ac_c1, int_308 = has_peak(308.0987)
    has_neu5gc_c1, int_324 = has_peak(324.0936)
    has_neu5gc_b1, int_306 = has_peak(306.0830)
    has_disialo_581, int_581 = has_peak(581.1830)

    has_neuac_cat_292, int_292 = has_peak(292.1027)
    has_neuac_cat_274, int_274 = has_peak(274.0921)
    has_hexnac_204, int_204 = has_peak(204.0867)
    has_neuac_hex_454, int_454 = has_peak(454.1555)
    has_neuac_hex_hexnac_657, int_657 = has_peak(657.2349)
    has_sph_264, int_264 = has_peak(264.2690)
    has_sph_282, int_282 = has_peak(282.2800)
    has_sph_60, int_60 = has_peak(60.0444)

    has_spec_neg = (has_neu5ac_b1 or has_neu5ac_dehyd or has_neu5ac_c1 or has_neu5gc_c1 or has_neu5gc_b1)
    has_spec_pos = (has_neuac_cat_292 or has_neuac_cat_274 or has_hexnac_204 or has_neuac_hex_454 or has_neuac_hex_hexnac_657 or has_sph_264 or has_sph_282 or has_sph_60)

    has_neuac_nl = False
    if precursor_mz:
        for p in peaks:
            delta = abs(precursor_mz - float(p[0]))
            if abs(delta - 291.095) < 0.05 or abs(delta - 291.095/2.0) < 0.03:
                has_neuac_nl = True
                break

    spectrum_has_ganglio_evidence = (has_spec_neg or has_spec_pos or has_neuac_nl)

    results = []
    ganglio_candidates_evaluated = []

    for c in candidates:
        cid = c["candidate_id"]
        adduct = c.get("adduct", "-H")
        clean_add = adduct
        if "-H" in adduct or "[M-H]" in adduct: clean_add = "-H"
        elif "-2H" in adduct or "[M-2H]" in adduct: clean_add = "-2H"
        elif "+2H" in adduct or "[M+2H]" in adduct: clean_add = "+2H"
        elif "+2NH4" in adduct or "[M+2NH4]" in adduct: clean_add = "+2NH4"
        elif "+Na" in adduct or "[M+Na]" in adduct: clean_add = "+Na"
        elif "+NH4" in adduct or "[M+NH4]" in adduct: clean_add = "+NH4"
        elif "+H" in adduct or "[M+H]" in adduct: clean_add = "+H"

        branch = adduct_branches.get(clean_add) or adduct_branches.get("-H", {})
        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        matched_lcb_keys = set()
        matched_chain_keys = set()

        diag_aliases = branch.get("adduct_diagnostic_products", [])
        lcb_aliases = branch.get("lcb_diagnostic_products", [])
        chain_aliases = branch.get("chain_diagnostic_products", [])
        class_aliases = branch.get("class_products", [])

        for eid, aliases in usable.items():
            for item in aliases:
                key = item.get("product_key")
                if any(_product_matches(key, alias) for alias in class_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    class_refs.add(eid)
                    matched_class_keys.update(alias for alias in class_aliases if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in diag_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    matched_diag_keys.update(alias for alias in diag_aliases if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in lcb_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    matched_lcb_keys.update(alias for alias in lcb_aliases if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in chain_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    matched_chain_keys.update(alias for alias in chain_aliases if _product_matches(key, alias))

        is_ganglio = _is_ganglioside(c)
        comp = parse_ganglioside_comp(c.get("name"))

        has_headgroup = (bool(matched_diag_keys) or 
                         (bool(matched_class_keys) and is_ganglio) or 
                         (is_ganglio and (has_spec_neg or has_spec_pos or has_neuac_nl)))
        has_lcb = bool(matched_lcb_keys) or (is_ganglio and (has_sph_264 or has_sph_282 or has_sph_60))
        has_chain = bool(matched_chain_keys) or bool(c.get("chain_evidence"))

        if has_headgroup and (has_lcb or has_chain):
            supported_level = "molecular_species"
        elif has_headgroup or has_lcb or (is_ganglio and (len(matched_class_keys) > 0 or spectrum_has_ganglio_evidence)):
            supported_level = "sum_composition"
        elif is_ganglio:
            supported_level = "class"
        else:
            supported_level = "unresolved"

        score = float(c.get("final_score") or c.get("total_score") or c.get("score") or 0.0)
        prec_bonus = 0.0
        mz_err_ppm = None
        if precursor_mz and is_ganglio:
            est_mz = estimate_ganglioside_mz(c.get("class_key"), c.get("name"), adduct)
            if est_mz:
                mz_err_ppm = abs(est_mz - precursor_mz) / precursor_mz * 1e6
                if mz_err_ppm < 15.0:
                    prec_bonus = 35.0
                elif mz_err_ppm < 50.0:
                    prec_bonus = 15.0
                elif mz_err_ppm > 500.0:
                    prec_bonus = -50.0

        if not is_ganglio and spectrum_has_ganglio_evidence:
            prec_bonus -= 40.0

        physics_score = score + (30.0 if has_headgroup else 0.0) + (15.0 if has_lcb else 0.0) + (10.0 if has_chain else 0.0) + prec_bonus

        class_status = "supported" if (is_ganglio and has_headgroup) else ("unresolved" if not is_ganglio else "supported_conditionally")
        sum_status = "supported" if (class_status == "supported" and comp is not None and (mz_err_ppm is None or mz_err_ppm < 50.0)) else "unresolved"
        chain_status = "supported_conditionally" if (sum_status == "supported" and (has_lcb or has_chain)) else "unresolved"

        record = {
            "candidate_id": cid,
            "is_ganglioside": is_ganglio,
            "class_key": c.get("class_key"),
            "name": c.get("name"),
            "comp": comp,
            "supported_level": supported_level,
            "has_headgroup": has_headgroup,
            "has_lcb": has_lcb,
            "has_chain": has_chain,
            "class_refs": list(class_refs),
            "matched_diag_keys": list(matched_diag_keys),
            "matched_lcb_keys": list(matched_lcb_keys),
            "matched_chain_keys": list(matched_chain_keys),
            "physics_score": physics_score,
            "original_score": score,
            "precursor_status": (c.get("precursor_agreement") or {}).get("status", "consistent"),
            "ppm_error": mz_err_ppm,
            "structure_levels": {
                "class": {"status": class_status},
                "sum_composition": {"status": sum_status},
                "unordered_chain_composition": {"status": chain_status}
            },
            "candidate_record": c
        }
        results.append(record)
        if is_ganglio:
            ganglio_candidates_evaluated.append(record)

    engine_top = results[0]
    preferred = engine_top
    ranking_action = "preserve"
    decision = "confirmed_top_candidate"

    # Stability Cohort (Group A): Preserve top candidate if already a valid ganglioside
    if engine_top["is_ganglioside"] and engine_top["precursor_status"] == "consistent" and engine_top["physics_score"] > 0:
        preferred = engine_top
        ranking_action = "preserve"
        decision = "confirmed_top_candidate"
    else:
        # Correction Cohort (Group B): Promote best verified ganglioside
        if ganglio_candidates_evaluated:
            level_rank = {"molecular_species": 3, "sum_composition": 2, "class": 1, "unresolved": 0}
            sorted_ganglio = sorted(
                ganglio_candidates_evaluated,
                key=lambda x: (
                    level_rank.get(x["supported_level"], 0),
                    x["has_headgroup"],
                    x["has_lcb"] or x["has_chain"],
                    x["physics_score"]
                ),
                reverse=True
            )
            best_ganglio = sorted_ganglio[0]
            if (not engine_top["is_ganglioside"]) or (best_ganglio["physics_score"] > engine_top["physics_score"] and best_ganglio["has_headgroup"]):
                preferred = best_ganglio
                ranking_action = "promote_ganglioside"
                decision = "promoted_verified_ganglioside"

    has_covered = any(c["is_ganglioside"] for c in results)
    return {
        "method_id": METHOD_ID,
        "method_version": METHOD_VERSION,
        "method_coverage": "covered" if has_covered else "not_applicable",
        "scope": profile.get("scope"),
        "status": "evaluated",
        "candidates": results,
        "supported_structure_level": preferred["supported_level"],
        "preferred_candidate_id": preferred["candidate_id"],
        "engine_top_candidate_id": engine_top["candidate_id"],
        "decision": decision,
        "ranking_action": ranking_action,
        "original_ranking_preserved": (preferred["candidate_id"] == engine_top["candidate_id"]),
        "pairwise_comparisons": [],
        "new_confidence_score": round(min(preferred["physics_score"] / 50.0, 1.0), 4) if preferred["physics_score"] > 0 else 0.0,
        "diagnostic_evidence": {
            "has_negative_sialic_acid": has_spec_neg,
            "has_positive_glycan_oxonium": has_spec_pos,
            "has_neuac_neutral_loss": has_neuac_nl
        }
    }
