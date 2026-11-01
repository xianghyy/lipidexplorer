"""Replay native XML rule scoring for SQMG candidates."""
from __future__ import annotations

from typing import Any
from .library import load_sqmg_monoacyl_rule


def check_sqmg_native(candidate: dict[str, Any], library_path: str | None = None) -> dict[str, Any]:
    rule = load_sqmg_monoacyl_rule(library_path)
    matched_fragments = []
    adduct = candidate.get("adduct", "-H")
    cand_chains = candidate.get("chain_bindings", {})
    r1_val = cand_chains.get("R1")

    evidence = candidate.get("chain_evidence", [])
    has_r1_obs = any(e.get("site") == "R1" and e.get("origin") == "direct_observation" for e in evidence)

    score = 0.0
    for p in rule["products"]:
        pk = p["product_key"]
        if pk == "R1-H" and has_r1_obs:
            matched_fragments.append({"product_key": pk, "status": "matched"})
            score += 10.0
        elif pk in ("C6H9O7S", "C3H5O6S", "HSO3", "SO3", "M-R1+H2O-H"):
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
