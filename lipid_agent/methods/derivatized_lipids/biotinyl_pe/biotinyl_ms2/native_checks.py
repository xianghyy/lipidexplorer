"""Native checkpoints for BiotinylPE candidates."""
from __future__ import annotations


def check_biotinyl_pe_native(candidate: dict) -> dict:
    """Validate precursor, modifications, and diacyl chain bindings for BiotinylPE."""
    c_id = candidate.get("candidate_id")
    cls = candidate.get("class_key")
    subclass = candidate.get("subclass_key", "diacyl")
    adduct = candidate.get("adduct")
    
    if cls != "BiotinylPE":
        return {
            "candidate_id": c_id,
            "status": "inapplicable",
            "reason": f"candidate class {cls} is not BiotinylPE",
            "passed": False,
        }

    # Modifications check
    mods = candidate.get("modifications") or candidate.get("variables_modifications") or {}
    if any(mods.values()):
        return {
            "candidate_id": c_id,
            "status": "unsupported_modifications",
            "reason": "variable modifications are not covered by standard BiotinylPE rules",
            "passed": False,
        }

    # Precursor agreement check
    prec_agreement = candidate.get("precursor_agreement", {})
    if prec_agreement and prec_agreement.get("status") not in ("consistent", "conditionally_supported", None):
        return {
            "candidate_id": c_id,
            "status": "precursor_mismatch",
            "reason": "precursor mass does not match the BiotinylPE molecular formula",
            "passed": False,
        }

    # Chains check: BiotinylPE is strictly diacyl (2 acyl chains)
    bindings = candidate.get("chain_bindings") or {}
    if len(bindings) > 2:
        return {
            "candidate_id": c_id,
            "status": "invalid_chain_count",
            "reason": f"diacyl BiotinylPE cannot have {len(bindings)} chains",
            "passed": False,
        }

    return {
        "candidate_id": c_id,
        "status": "passed",
        "reason": "consistent with diacyl BiotinylPE structure",
        "passed": True,
        "class_key": cls,
        "subclass_key": subclass,
        "adduct": adduct,
    }
