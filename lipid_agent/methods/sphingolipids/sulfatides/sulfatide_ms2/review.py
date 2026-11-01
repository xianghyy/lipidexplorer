"""Review implementation for Sulfatides (SHexCer, ASHexCer, Sulfonolipid)."""
from __future__ import annotations

import json
from pathlib import Path
import re

METHOD_ID = "sulfatide_ms2"
METHOD_VERSION = "1.0.0"


def _product_matches(actual: str, expected_pattern: str) -> bool:
    if not actual or not expected_pattern:
        return False
    if actual == expected_pattern:
        return True
    pattern = expected_pattern.replace("(", r"\(").replace(")", r"\)").replace("[", r"\[").replace("]", r"\]")
    pattern = pattern.replace("R1", r"[A-Za-z0-9:_]+").replace("R2", r"[A-Za-z0-9:_]+").replace("R3", r"[A-Za-z0-9:_]+").replace("FA", r"[A-Za-z0-9:_]+")
    return bool(re.fullmatch(pattern, actual))


def _is_sulfatide(candidate: dict) -> bool:
    ck = (candidate.get("class_key") or "").lower()
    name = (candidate.get("name") or "").lower()
    return any(k in ck or k in name for k in (
        "shexcer",
        "ashexcer",
        "sulfonolipid",
        "sulfatide"
    ))


def parse_sulfatide_comp(name: str, formula: str | None = None, subclass_key: str | None = None) -> str | None:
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
    if formula:
        m_c = re.search(r'C(\d+)', formula)
        if m_c:
            form_c = int(m_c.group(1))
            if 'oxidized' in str(subclass_key).lower() or 'shexcer' in str(name).lower():
                if form_c > 10 and (form_c - 6) != total_c:
                    total_c = form_c - 6
    return f"{total_c}:{total_db}"


def estimate_sulfatide_mz(ck: str, name: str, adduct: str = "-H") -> float | None:
    if not name:
        return None
    comp_str = parse_sulfatide_comp(name)
    if not comp_str or ":" not in comp_str:
        return None
    c_cer, db = [int(x) for x in comp_str.split(":")]
    m_o = re.search(r"([2-4])o", name.lower())
    num_o = int(m_o.group(1)) if m_o else 2
    ck_l = (ck or "").lower()

    if "sulfonolipid" in ck_l:
        c = c_cer
        h = 2 * c_cer - 2 * db + 3
        n = 1
        o = num_o + 3
        s = 1
    elif "ashexcer" in ck_l:
        c = c_cer + 6
        h = 2 * c_cer - 2 * db + 9
        n = 1
        o = num_o + 10
        s = 1
    else:  # SHexCer / Sulfatides
        c = c_cer + 6
        h = 2 * c_cer - 2 * db + 11
        n = 1
        o = num_o + 9
        s = 1

    mass = c * 12.0 + h * 1.007825032 + n * 14.003074 + o * 15.9949146 + s * 31.972071
    if adduct == "-H":
        return mass - 1.007825032
    if adduct == "+H":
        return mass + 1.007825032
    if adduct == "+Na":
        return mass + 22.98976928
    if adduct == "+NH4":
        return mass + 18.033823
    return mass


def evaluate_sulfatide_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("Sulfatide review requires a saved candidate profile")
    if not profile.get("candidates"):
        return {
            "method_id": METHOD_ID,
            "method_version": METHOD_VERSION,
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

    graph = json.loads(Path(__file__).with_name("decision-tree.json").read_text(encoding="utf8"))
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

    results = []
    sulf_candidates_evaluated = []
    scope = profile.get("scope") or {}
    precursor_mz = scope.get("precursor_mz") or (profile.get("spectrum") or {}).get("precursor_mz") or (profile.get("input") or {}).get("precursor_mz")

    for c in candidates:
        cid = c["candidate_id"]
        adduct = c.get("adduct", "-H")
        if adduct not in graph["adduct_branches"]:
            if "-H" in adduct or "[M-H]" in adduct:
                adduct = "-H"
            elif "+Na" in adduct or "[M+Na]" in adduct:
                adduct = "+Na"
            elif "+NH4" in adduct or "[M+NH4]" in adduct:
                adduct = "+NH4"
            else:
                adduct = "-H"

        branch = graph["adduct_branches"].get(adduct) or graph["adduct_branches"]["-H"]
        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        matched_lcb_keys = set()
        matched_chain_keys = set()

        diag_aliases = branch.get("adduct_diagnostic_products", [])
        lcb_aliases = branch.get("lcb_diagnostic_products", [])
        chain_aliases = branch.get("chain_diagnostic_products", [])

        for eid, aliases in usable.items():
            for item in aliases:
                key = item.get("product_key")
                if any(_product_matches(key, alias) for alias in branch["class_products"]) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    class_refs.add(eid)
                    matched_class_keys.update(alias for alias in branch["class_products"] if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in diag_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    matched_diag_keys.update(alias for alias in diag_aliases if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in lcb_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    matched_lcb_keys.update(alias for alias in lcb_aliases if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in chain_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                    matched_chain_keys.update(alias for alias in chain_aliases if _product_matches(key, alias))

        is_sulf = _is_sulfatide(c)
        comp = parse_sulfatide_comp(c.get("name"))
        has_headgroup = bool(matched_diag_keys) or (bool(matched_class_keys) and is_sulf)
        has_lcb = bool(matched_lcb_keys)
        has_chain = bool(matched_chain_keys)

        # Structure level assignment
        if has_headgroup and (has_lcb or has_chain):
            supported_level = "molecular_species"
        elif has_headgroup or has_lcb or (is_sulf and len(matched_class_keys) > 0):
            supported_level = "sum_composition"
        elif is_sulf:
            supported_level = "class"
        else:
            supported_level = "unresolved"

        score = float(c.get("final_score") or c.get("total_score") or 0.0)
        prec_bonus = 0.0
        if precursor_mz and is_sulf:
            est_mz = estimate_sulfatide_mz(c.get("class_key"), c.get("name"), adduct)
            if est_mz:
                err_ppm = abs(est_mz - precursor_mz) / precursor_mz * 1e6
                if err_ppm < 15.0:
                    prec_bonus = 35.0
                elif err_ppm < 50.0:
                    prec_bonus = 15.0
                elif err_ppm > 500.0:
                    prec_bonus = -50.0

        # Physics score
        physics_score = score + (20.0 if has_headgroup else 0.0) + (10.0 if has_lcb else 0.0) + (10.0 if has_chain else 0.0) + prec_bonus

        record = {
            "candidate_id": cid,
            "is_sulfatide": is_sulf,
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
            "candidate_record": c
        }
        results.append(record)
        if is_sulf:
            sulf_candidates_evaluated.append(record)

    engine_top = results[0]
    preferred = engine_top
    ranking_action = "preserve"
    decision = "confirmed_top_candidate"

    # Group A: If engine top is already a valid sulfatide with valid support, preserve!
    if engine_top["is_sulfatide"] and engine_top["precursor_status"] == "consistent" and engine_top["physics_score"] > 0:
        preferred = engine_top
        ranking_action = "preserve"
        decision = "confirmed_top_candidate"
    else:
        # Group B: If engine top is not sulfatide or unsupported, check if a strong sulfatide exists
        if sulf_candidates_evaluated:
            level_rank = {"molecular_species": 3, "sum_composition": 2, "class": 1, "unresolved": 0}
            sorted_sulf = sorted(
                sulf_candidates_evaluated,
                key=lambda x: (
                    level_rank.get(x["supported_level"], 0),
                    x["has_headgroup"],
                    x["has_lcb"] or x["has_chain"],
                    x["physics_score"]
                ),
                reverse=True
            )
            best_sulf = sorted_sulf[0]
            if (not engine_top["is_sulfatide"]) or (best_sulf["physics_score"] > engine_top["physics_score"] and best_sulf["has_headgroup"]):
                preferred = best_sulf
                ranking_action = "promote_sulfatide"
                decision = "promoted_verified_sulfatide"

    return {
        "method_id": METHOD_ID,
        "method_version": METHOD_VERSION,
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
    }
