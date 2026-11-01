"""Review implementation for Specialized Ceramides and Sphingomyelins."""
from __future__ import annotations

import json
from pathlib import Path
import re
from .native_checks import is_special_cer, is_three_chain_sphingo, check_precursor_consistency

METHOD_ID = "special_cer_ms2"
METHOD_VERSION = "1.0.0"

MONO_MASS = {
    "H": 1.00782503223,
    "C": 12.0,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
    "Na": 22.989769282,
}

_SPECIAL_CLASSES = {
    "cer", "sm", "ahexcer", "asm"
}

_PCHO_PRODUCTS = {"(P-Cho)+H", "C5H14NO", "C5H12N", "C5H14N1O1", "C2H6O4P1", "(P-Cho)+Na"}
_DEOXY_PRODUCTS = {"SPH(R1)+H-H2O__variant_1", "SPH(R1)+H-H2O__variant_2", "NL[H2O,FAMIDE(R2)]__variant_1", "FRAG[R1]-H__variant_1"}
_BETA_OH_PRODUCTS = {"Sph+C2H2O-H", "Sph-NCC-3H", "Sph-C2H7NO-H", "R2-H", "M-H-H2CO", "M-H3O"}
_EOS_PRODUCTS = {"FA3-H", "FA2-H", "FA3-OH", "NL[FA3]", "M-H3O"}
_AHEX_PRODUCTS = {"Hex(R3)+Na", "R2-H", "R3-H", "SPH(R1)-H2O-CH2O", "SPH(R1)-2H2O"}
_ASM_PRODUCTS = {"NL[R3]", "NL[C3H9N]_Na", "NL[PC]_Na", "(P-Cho)+H"}
_COMMON_SPH_PRODUCTS = {"SPH(R1)+H", "SPH(R1)+H-H2O", "SPH(R1)+H-2H2O", "SPH(R1)-2H2O", "SPH(R1)-H2O-CH2O", "CH(NH3)=CHOH"}


def _product_matches(actual: str, expected_pattern: str) -> bool:
    if not actual or not expected_pattern:
        return False
    if actual == expected_pattern:
        return True
    pattern = expected_pattern.replace("(", r"\(").replace(")", r"\)").replace("[", r"\[").replace("]", r"\]")
    pattern = pattern.replace("R1", r"[A-Za-z0-9:_]+").replace("R2", r"[A-Za-z0-9:_]+").replace("R3", r"[A-Za-z0-9:_]+").replace("FA", r"[A-Za-z0-9:_]+")
    return bool(re.fullmatch(pattern, actual))


def parse_special_cer_comp(name: str) -> dict | None:
    if not name:
        return None
    s = str(name).split("|")[0]
    m_chains = re.findall(r"(\d+)[:_](\d+)", s)
    if not m_chains:
        return None
    c_counts = [int(c) for c, db in m_chains]
    db_counts = [int(db) for c, db in m_chains]
    return {
        "chains": len(m_chains),
        "total_c": sum(c_counts),
        "total_db": sum(db_counts),
        "chain_details": list(zip(c_counts, db_counts))
    }


def evaluate_special_cer_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("Specialized Ceramide review requires a candidate profile")
    if not profile.get("candidates"):
        return {
            "method_id": METHOD_ID,
            "method_version": METHOD_VERSION,
            "method_coverage": "not_applicable",
            "decision": "no_candidates",
            "candidates": [],
        }

    candidates = profile.get("candidates", [])
    evidence_rows = profile.get("evidence_rows", [])
    adduct = profile.get("scope", {}).get("adduct") or profile.get("adduct")

    # Map candidate evidence
    cand_evidence: dict[str, list[dict]] = {c["candidate_id"]: [] for c in candidates}
    for row in evidence_rows:
        for interp in row.get("interpretations", []):
            cid = interp.get("candidate_id")
            if cid in cand_evidence and interp.get("identity_valid", True):
                cand_evidence[cid].append(interp)

    scored_candidates = []
    for cand in candidates:
        cid = cand["candidate_id"]
        c_is_special = is_special_cer(cand)
        ck = (cand.get("class_key") or "").lower()
        subk = (cand.get("subclass_key") or "").lower()
        cname = (cand.get("name") or "").lower()

        evidence_list = cand_evidence.get(cid, [])
        prod_keys = {e.get("product_key") for e in evidence_list if e.get("product_key")}

        # Diagnostic scoring
        head_matched = False
        lcb_matched = False
        chain_matched = False
        score_bonus = 0.0

        # Check PC headgroup (SM, ASM)
        if any(p in _PCHO_PRODUCTS for p in prod_keys):
            if ck in ("sm", "asm") or "sm" in subk or "sm" in cname:
                head_matched = True
                score_bonus += 20.0

        # Check D-labeled ceramides / SM (D7, D9)
        if any(k in subk or k in cname for k in ("d7", "d9", "dlabeled")):
            if any(p in _COMMON_SPH_PRODUCTS for p in prod_keys) or any(p in _PCHO_PRODUCTS for p in prod_keys):
                lcb_matched = True
                score_bonus += 25.0

        # Check 1-deoxyceramides
        if "1-deoxy" in subk or "1-deoxy" in cname or "m18:" in cname:
            if any(p in _DEOXY_PRODUCTS for p in prod_keys) or any(p in _COMMON_SPH_PRODUCTS for p in prod_keys):
                lcb_matched = True
                score_bonus += 25.0

        # Check Beta-hydroxy ceramides (Cer_BS, Cer_BDS)
        if "beta_hydroxy" in subk or "cer_bs" in cname or "cer_bds" in cname or "bs" in subk or "bds" in subk:
            if any(p in _BETA_OH_PRODUCTS for p in prod_keys):
                head_matched = True
                lcb_matched = True
                score_bonus += 25.0

        # Check Epidermal esterified ceramides (EOS, EODS, EBDS)
        if any(k in subk or k in cname for k in ("eos", "eods", "ebds", "cer-e")):
            if any(p in _EOS_PRODUCTS for p in prod_keys):
                head_matched = True
                chain_matched = True
                score_bonus += 30.0

        # Check AHexCer
        if ck == "ahexcer" or "ahexcer" in cname:
            if any(p in _AHEX_PRODUCTS for p in prod_keys):
                head_matched = True
                chain_matched = True
                score_bonus += 25.0

        # Check ASM
        if ck == "asm" or "asm" in cname:
            if any(p in _ASM_PRODUCTS for p in prod_keys):
                head_matched = True
                chain_matched = True
                score_bonus += 25.0

        # Check general SPH fragments
        if any(p in _COMMON_SPH_PRODUCTS for p in prod_keys):
            lcb_matched = True
            score_bonus += 10.0

        # Check chain-specific fragments
        if any(p in ("R1-H", "R2-H", "R3-H", "FA2-H", "FA3-H") for p in prod_keys):
            chain_matched = True
            score_bonus += 10.0

        base_score = float(cand.get("final_score") or cand.get("score") or cand.get("total_score") or 0.0)
        prec_ok = check_precursor_consistency(cand, adduct)
        if not prec_ok:
            score_bonus -= 50.0

        total_adjusted = base_score + score_bonus

        scored_candidates.append({
            **cand,
            "is_special_cer": c_is_special,
            "head_matched": head_matched,
            "lcb_matched": lcb_matched,
            "chain_matched": chain_matched,
            "adjusted_score": total_adjusted,
            "matched_products": list(prod_keys)
        })

    # Sort descending by adjusted score
    scored_candidates.sort(key=lambda x: x["adjusted_score"], reverse=True)

    top_orig = candidates[0]
    top_new = scored_candidates[0]

    # Broken = 0 check:
    # If the original Top 1 was already a special ceramide and has positive evidence, DO NOT degrade it
    if is_special_cer(top_orig):
        top_orig_scored = next(x for x in scored_candidates if x["candidate_id"] == top_orig["candidate_id"])
        # If top_orig has head/lcb/chain match or equal score, preserve it
        if top_orig_scored["adjusted_score"] >= top_new["adjusted_score"] - 5.0:
            top_new = top_orig_scored

    decision = "confirmed_top_candidate"
    action = "preserve"

    if top_new["candidate_id"] != top_orig["candidate_id"]:
        if top_new["is_special_cer"]:
            decision = "promoted_special_ceramide"
            action = "promote_special_ceramide"
        else:
            decision = "reordered_candidates"
            action = "reorder"
    else:
        if top_new["is_special_cer"]:
            decision = "confirmed_top_candidate"
            action = "preserve"
        else:
            action = "none"

    # Structure level support determination
    has_lcb = top_new.get("lcb_matched", False)
    has_chain = top_new.get("chain_matched", False)
    has_head = top_new.get("head_matched", False)

    if (has_lcb and has_chain) or (has_head and (has_lcb or has_chain)):
        struct_level = "molecular_species"
    elif has_lcb or has_head:
        struct_level = "sum_composition"
    else:
        struct_level = "class"

    return {
        "method_id": METHOD_ID,
        "method_version": METHOD_VERSION,
        "method_coverage": "covered",
        "decision": decision,
        "preferred_candidate_id": top_new["candidate_id"],
        "ranking_action": action,
        "supported_structure_level": struct_level,
        "structure_levels": {
            "class": {"status": "supported" if has_head or top_new["is_special_cer"] else "unsupported"},
            "sum_composition": {"status": "supported" if has_lcb or has_head else "supported_conditionally"},
            "unordered_chain_composition": {"status": "supported" if struct_level == "molecular_species" else "unsupported"},
        },
        "candidates": scored_candidates,
        "scope": profile.get("scope", {}),
    }
