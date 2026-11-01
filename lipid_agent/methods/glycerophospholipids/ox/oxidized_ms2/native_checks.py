"""Replay the exact XML products through the native engine for Oxidized Glycerophospholipids."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math

OX_CLASSES = {"OxPC", "OxPE", "OxPS", "OxPI", "OxPG", "OxPA", "EtherOxPC", "EtherOxPE"}


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError("Ox review requires the saved library SHA256")
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified oxidized glycerophospholipid candidate.

    A library level/parent is metadata, not experimental MS3. Missing input
    parameters or exact bindings terminate replay instead of enumerating guesses.
    """
    from LipidExplorer.ms2_match import score_rule_by_ms2, _precursor_source_atoms
    from LipidExplorer.predict_schema import Ms2Peak
    from lipid_agent.analysis.rule_semantics import interpret_rule_product, load_rule_metadata
    tolerance = identification.get("product_tol_ppm")
    threshold = identification.get("product_threshold")

    def finite(x):
        return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)

    if not finite(tolerance) or tolerance <= 0 or not finite(threshold) or threshold < 0:
        return {"status": "not_evaluable", "reason": "saved_matching_parameters_missing"}
    db = database(str(Path(library_path).resolve()), library_sha)
    ri = candidate.get("rule_local_index")
    if type(ri) is not int or not 0 <= ri < len(db.lipid_ion_conditions):
        return {"status": "not_evaluable", "reason": "exact_rule_index_missing"}
    rule = db.lipid_ion_conditions[ri]
    if rule.class_key != candidate.get("class_key"):
        raise ValueError("saved candidate differs from XML rule")
    if rule.class_key not in OX_CLASSES:
        return {"status": "not_applicable", "reason": "oxidized_glycerophospholipid_only"}
    adduct = db.adduct_ions.get(candidate.get("adduct"))
    allowed = {v.strip() for item in rule.adduct_ion_conditions for v in item.split(";")}
    if adduct is None or adduct.ion_key not in allowed:
        return {"status": "not_applicable", "reason": "unsupported_candidate_adduct"}
    bindings = candidate.get("variables_sub_key") or candidate.get("chain_bindings") or {}
    smiles = {}
    for target in rule.substituent_targets:
        members = [s for s in db.substituent_groups[target.base_key].substituents
                   if s.sub_key == bindings.get(target.site_key)]
        if len(members) != 1:
            return {"status": "not_evaluable", "reason": "exact_chain_binding_unavailable"}
        smiles[target.site_key] = members[0].right_structure if target.direction == "r" else members[0].left_structure
    full = rule.base_structure
    for target in rule.substituent_targets:
        full = full.replace(f"${{{target.site_key}}}", smiles[target.site_key])
    from LipidExplorer.chem import molecule_from_smiles
    mol = molecule_from_smiles(full)
    if mol is None:
        return {"status": "not_evaluable", "reason": "smiles_generation_failed"}
    precursor_atoms = _precursor_source_atoms(mol, adduct)
    peaks = [Ms2Peak(mz=p["observed_mz"], intensity=p.get("intensity", 1.0)) for p in spectrum.get("peaks", [])]
    scored = score_rule_by_ms2(mol, rule, adduct, precursor_atoms, peaks, tolerance, threshold)
    meta = load_rule_metadata(library_path, rule.class_key, rule.subclass_key)
    out = []
    for item in scored.product_matches:
        interpreted = interpret_rule_product(item.product, meta.get(item.product.product_key))
        out.append({
            "product_key": item.product.product_key,
            "theoretical_mz": item.product.exact_mz,
            "observed_mz": item.peak.mz,
            "ppm_error": item.error_ppm,
            "intensity": item.peak.intensity,
            "semantic": interpreted,
        })
    return {"status": "replayed", "matches": out, "total_matches": len(out)}
