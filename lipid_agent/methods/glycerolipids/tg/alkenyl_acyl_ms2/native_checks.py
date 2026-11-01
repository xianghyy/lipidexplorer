"""Replay native XML rule scoring for TG alkenyl-acyl candidates."""
from __future__ import annotations

from typing import Any
from .library import load_tg_alkenyl_acyl_rule


def check_tg_alkenyl_acyl_native(candidate: dict[str, Any], library_path: str | None = None) -> dict[str, Any]:
    rule = load_tg_alkenyl_acyl_rule(library_path)
    matched_fragments = []
    adduct = candidate.get("adduct", "+NH4")
    cand_chains = candidate.get("chain_bindings", {})

    evidence = candidate.get("chain_evidence", [])
    has_r1_obs = any(e.get("site") in ("R1", "sn1") and e.get("origin") == "direct_observation" for e in evidence)
    has_r2_obs = any(e.get("site") in ("R2", "sn2") and e.get("origin") == "direct_observation" for e in evidence)
    has_r3_obs = any(e.get("site") in ("R3", "sn3") and e.get("origin") == "direct_observation" for e in evidence)

    score = 0.0
    for p in rule["products"]:
        pk = p["product_key"]
        if pk in ("NL[R2]", "M-R2OH", "R2-OH", "R2-H") and has_r2_obs:
            matched_fragments.append({"product_key": pk, "status": "matched"})
            score += 10.0
        elif pk in ("NL[R3]", "M-R3OH", "R3-OH", "R3-H") and has_r3_obs:
            matched_fragments.append({"product_key": pk, "status": "matched"})
            score += 10.0
        elif pk in ("MG(R1)-OH", "R1-H") and has_r1_obs:
            matched_fragments.append({"product_key": pk, "status": "matched_alkenyl_backbone"})
            score += 15.0
        elif pk in ("NL[R2-R3]", "NL[NH3]", "M-OH"):
            matched_fragments.append({"product_key": pk, "status": "potential_class_marker"})

    return {
        "status": "evaluated",
        "class_key": rule["class_key"],
        "subclass_key": rule["subclass_key"],
        "adduct": adduct,
        "chain_bindings": cand_chains,
        "matched_fragments": matched_fragments,
        "native_score": score,
        "rule_ordinal": rule["xml_ordinal"],
        "library_sha256": rule["library_sha256"],
    }
