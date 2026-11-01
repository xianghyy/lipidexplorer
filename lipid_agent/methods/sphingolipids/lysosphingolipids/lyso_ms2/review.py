"""Review implementation for Lysosphingolipids (LSM, LysoHexCer)."""
from __future__ import annotations

import json
from pathlib import Path
import re

METHOD_ID = "lyso_sphingolipid_ms2"
METHOD_VERSION = "1.0.0"

_LYSO_CLASSES = {
    "lsm", "lysosphingomyelin", "lysosphingomyelins",
    "lysodihydrosphingomyelin", "lysodihydrosphingomyelins",
    "lysohexcer", "psychosine", "psychosines"
}

MONO_MASS = {
    "H": 1.00782503223,
    "C": 12.0,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
}


def _product_matches(actual: str, expected_pattern: str) -> bool:
    if not actual or not expected_pattern:
        return False
    if actual == expected_pattern:
        return True
    pattern = expected_pattern.replace("(", r"\(").replace(")", r"\)").replace("[", r"\[").replace("]", r"\]")
    pattern = pattern.replace("R1", r"[A-Za-z0-9:_]+").replace("R2", r"[A-Za-z0-9:_]+").replace("FA", r"[A-Za-z0-9:_]+")
    return bool(re.fullmatch(pattern, actual))


def _is_lyso_sphingolipid(candidate: dict) -> bool:
    ck = (candidate.get("class_key") or "").lower()
    name = (candidate.get("name") or "").lower()
    return any(k in ck or k in name for k in _LYSO_CLASSES)


def parse_lyso_comp(name: str) -> str | None:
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


def estimate_lyso_mz(ck: str, name: str, adduct: str = "+H") -> float | None:
    if not name:
        return None
    comp_str = parse_lyso_comp(name)
    if not comp_str or ":" not in comp_str:
        return None
    c_base, db = [int(x) for x in comp_str.split(":")]
    ck_l = (ck or "").lower()

    if "hex" in ck_l or "psychosine" in ck_l:
        total_c = c_base + 6
        total_h = 2 * c_base - 2 * db + 13
        mass = (total_c * MONO_MASS["C"] +
                total_h * MONO_MASS["H"] +
                1 * MONO_MASS["N"] +
                7 * MONO_MASS["O"])
    else:  # LSM
        total_c = c_base + 5
        total_h = 2 * c_base - 2 * db + 15
        mass = (total_c * MONO_MASS["C"] +
                total_h * MONO_MASS["H"] +
                2 * MONO_MASS["N"] +
                5 * MONO_MASS["O"] +
                1 * MONO_MASS["P"])

    add = (adduct or "+H").strip()
    if add in ("+H", "[M+H]+"):
        return mass + MONO_MASS["H"]
    if add in ("+Na", "[M+Na]+"):
        return mass + 22.989769282
    if add in ("+HCOO", "[M+HCOO]-"):
        return mass + 44.998201
    if add in ("-H", "[M-H]-"):
        return mass - MONO_MASS["H"]
    return mass


def evaluate_lyso_sphingolipid_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("Lysosphingolipid review requires a saved candidate profile")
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

    # Diagnostic peaks
    has_cho_184, int_184 = has_peak(184.0733)
    has_cho_104, int_104 = has_peak(104.1070)
    has_cho_86, int_86 = has_peak(86.0964)
    has_hex_na_203, int_203 = has_peak(203.0526)
    has_sph_264, int_264 = has_peak(264.2690)
    has_sph_282, int_282 = has_peak(282.2800)
    has_demethyl_168, int_168 = has_peak(168.0426)

    # Check for neutral loss of Hex (162.0528)
    has_hex_nl = False
    if precursor_mz:
        for p in peaks:
            if abs(precursor_mz - float(p[0]) - 162.0528) < 0.03:
                has_hex_nl = True
                break

    has_lsm_evidence = (has_cho_184 or has_cho_104 or has_cho_86 or has_demethyl_168)
    has_lysohex_evidence = (has_hex_na_203 or has_hex_nl)
    spectrum_has_lyso_evidence = (has_lsm_evidence or has_lysohex_evidence or has_sph_264 or has_sph_282)

    results = []
    lyso_candidates_evaluated = []

    for c in candidates:
        cid = c["candidate_id"]
        adduct = c.get("adduct", "+H")
        clean_add = adduct
        if "+H" in adduct or "[M+H]" in adduct: clean_add = "+H"
        elif "+Na" in adduct or "[M+Na]" in adduct: clean_add = "+Na"
        elif "+HCOO" in adduct or "[M+HCOO]" in adduct: clean_add = "+HCOO"
        elif "-H" in adduct or "[M-H]" in adduct: clean_add = "-H"

        branch = adduct_branches.get(clean_add) or adduct_branches.get("+H", {})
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

        is_lyso = _is_lyso_sphingolipid(c)
        comp = parse_lyso_comp(c.get("name"))

        ck_l = (c.get("class_key") or "").lower()
        is_lsm_cand = ("lsm" in ck_l or "lysosphingomyelin" in ck_l)
        is_hex_cand = ("hex" in ck_l or "psychosine" in ck_l)

        has_headgroup = (bool(matched_diag_keys) or 
                         (bool(matched_class_keys) and is_lyso) or 
                         (is_lsm_cand and has_lsm_evidence) or 
                         (is_hex_cand and has_lysohex_evidence))
        has_lcb = bool(matched_lcb_keys) or (is_lyso and (has_sph_264 or has_sph_282))
        has_chain = bool(matched_chain_keys) or bool(c.get("chain_evidence")) or has_lcb

        if has_headgroup and has_lcb:
            supported_level = "molecular_species"
        elif has_headgroup or has_lcb or (is_lyso and (len(matched_class_keys) > 0 or spectrum_has_lyso_evidence)):
            supported_level = "sum_composition"
        elif is_lyso:
            supported_level = "class"
        else:
            supported_level = "unresolved"

        score = float(c.get("final_score") or c.get("total_score") or c.get("score") or 0.0)
        prec_bonus = 0.0
        mz_err_ppm = None
        if precursor_mz and is_lyso:
            est_mz = estimate_lyso_mz(c.get("class_key"), c.get("name"), adduct)
            if est_mz:
                mz_err_ppm = abs(est_mz - precursor_mz) / precursor_mz * 1e6
                if mz_err_ppm < 15.0:
                    prec_bonus = 35.0
                elif mz_err_ppm < 50.0:
                    prec_bonus = 15.0
                elif mz_err_ppm > 500.0:
                    prec_bonus = -50.0

        if not is_lyso and spectrum_has_lyso_evidence:
            prec_bonus -= 40.0

        physics_score = score + (30.0 if has_headgroup else 0.0) + (15.0 if has_lcb else 0.0) + prec_bonus

        class_status = "supported" if (is_lyso and has_headgroup) else ("unresolved" if not is_lyso else "supported_conditionally")
        sum_status = "supported" if (class_status == "supported" and comp is not None and (mz_err_ppm is None or mz_err_ppm < 50.0)) else "unresolved"
        chain_status = "supported_conditionally" if (sum_status == "supported" and has_lcb) else "unresolved"

        record = {
            "candidate_id": cid,
            "is_lyso_sphingolipid": is_lyso,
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
        if is_lyso:
            lyso_candidates_evaluated.append(record)

    engine_top = results[0]
    preferred = engine_top
    ranking_action = "preserve"
    decision = "confirmed_top_candidate"

    if engine_top["is_lyso_sphingolipid"] and engine_top["precursor_status"] == "consistent" and engine_top["physics_score"] > 0:
        preferred = engine_top
        ranking_action = "preserve"
        decision = "confirmed_top_candidate"
    else:
        if lyso_candidates_evaluated:
            level_rank = {"molecular_species": 3, "sum_composition": 2, "class": 1, "unresolved": 0}
            sorted_lyso = sorted(
                lyso_candidates_evaluated,
                key=lambda x: (
                    level_rank.get(x["supported_level"], 0),
                    x["has_headgroup"],
                    x["has_lcb"],
                    x["physics_score"]
                ),
                reverse=True
            )
            best_lyso = sorted_lyso[0]
            if (not engine_top["is_lyso_sphingolipid"]) or (best_lyso["physics_score"] > engine_top["physics_score"] and best_lyso["has_headgroup"]):
                preferred = best_lyso
                ranking_action = "promote_lyso_sphingolipid"
                decision = "promoted_verified_lyso_sphingolipid"

    has_covered = any(c["is_lyso_sphingolipid"] for c in results)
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
            "has_phosphocholine": has_lsm_evidence,
            "has_hexose": has_lysohex_evidence,
            "has_sphingoid_base": (has_sph_264 or has_sph_282)
        }
    }
