"""Replay the exact XML products through the native engine for HexCer."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError("HexCer review requires the saved library SHA256")
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    from LipidExplorer.ms2_match import score_rule_by_ms2, _precursor_source_atoms
    from LipidExplorer.formula import Formula, ion_mz_from_neutral_mass
    from LipidExplorer.predict_schema import Ms2Peak
    from lipid_agent.analysis.rule_semantics import interpret_rule_product, load_rule_metadata
    tolerance = identification.get("product_tol_ppm")
    threshold = identification.get("product_threshold")
    precursor_tol = identification.get("precursor_tol_ppm")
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
    if rule.class_key not in ("HexCer", "Hex2Cer", "Hex3Cer"):
        return {"status": "not_applicable", "reason": "HexCer_only"}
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
    for key, value in smiles.items():
        full = full.replace("${"+key+"}", value)
    full_mol = Formula.from_smiles(full)
    adduct_atoms = Formula(adduct.added_formula).atoms if adduct.added_formula else {}
    adduct_lost = Formula(adduct.lost_formula).atoms if adduct.lost_formula else {}
    precursor_atoms = full_mol.atoms.copy()
    for atom, count in adduct_atoms.items():
        precursor_atoms[atom] = precursor_atoms.get(atom, 0) + count
    for atom, count in adduct_lost.items():
        precursor_atoms[atom] = precursor_atoms.get(atom, 0) - count
    source_atoms = _precursor_source_atoms(precursor_atoms, full_mol.atoms, adduct)
    precursor_mass = Formula(precursor_atoms).exact_mass
    charge = adduct.charge if adduct.charge != 0 else (1 if candidate.get("polarity") == "positive" else -1)
    precursor_theo_mz = ion_mz_from_neutral_mass(precursor_mass, charge)
    obs_prec = identification.get("precursor_mz")
    if obs_prec is not None and abs(obs_prec - precursor_theo_mz) / precursor_theo_mz * 1e6 > precursor_tol:
        return {"status": "inconsistent_precursor", "precursor_mz_error_ppm": (obs_prec - precursor_theo_mz) / precursor_theo_mz * 1e6}
    peaks = [Ms2Peak(mz=p["mz"], intensity=p["intensity"]) for p in spectrum.get("peaks", [])]
    scored = score_rule_by_ms2(rule, full_mol, source_atoms, adduct, peaks, tolerance, threshold)
    meta = load_rule_metadata(library_path)
    replayed = []
    for m in scored.matched:
        sem = interpret_rule_product(meta, rule.class_key, rule.subclass_key, m.product_key,
                                     candidate.get("adduct"), bindings)
        replayed.append({
            "product_key": m.product_key,
            "theoretical_mz": m.theoretical_mz,
            "observed_mz": m.observed_mz,
            "ppm_error": m.ppm_error,
            "intensity": m.intensity,
            "semantic": sem
        })
    return {"status": "evaluated", "matched_count": len(replayed), "replayed_products": replayed}
