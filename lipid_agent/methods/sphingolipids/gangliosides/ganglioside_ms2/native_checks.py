"""Replay the exact XML products through the native engine for Gangliosides."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError("Ganglioside review requires the saved library SHA256")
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

    supported_classes = {
        "GM3", "GM2", "GM1", "GD3", "GD2", "GD1a", "GD1b",
        "GT1a", "GT1b", "GT1c", "GT2", "GT3", "GQ1c", "GQ1b", "NGcGM3", "SPHG1"
    }
    if rule.class_key not in supported_classes:
        return {"status": "not_applicable", "reason": "ganglioside_only"}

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

    try:
        from LipidExplorer.smiles_formula import smiles_to_formula
        full_mol = smiles_to_formula(full).to_formula()
    except Exception:
        return {"status": "not_evaluable", "reason": "smiles_parsing_failed"}

    adduct_atoms = Formula(adduct.added_formula).atoms if adduct.added_formula else {}
    adduct_lost = Formula(adduct.lost_formula).atoms if adduct.lost_formula else {}
    precursor_atoms = full_mol.atoms.copy()
    for atom, count in adduct_atoms.items():
        precursor_atoms[atom] = precursor_atoms.get(atom, 0) + count
    for atom, count in adduct_lost.items():
        precursor_atoms[atom] -= count
        if precursor_atoms[atom] < 0:
            return {"status": "not_evaluable", "reason": "invalid_precursor_adduct"}

    precursor_mz = ion_mz_from_neutral_mass(full_mol.exact_mass(), adduct.charge, adduct.added_formula, adduct.lost_formula)
    source_atoms = _precursor_source_atoms(precursor_atoms, full_mol.atoms, rule)
    peaks = [Ms2Peak(mz=float(p[0]), intensity=float(p[1])) for p in spectrum.get("peaks", [])]
    scoring = score_rule_by_ms2(rule, adduct, full_mol, precursor_atoms, source_atoms, peaks,
                                tolerance, threshold, precursor_mz, spectrum.get("precursor_mz"), precursor_tol)

    metadata = load_rule_metadata(library_path, rule.class_key, rule.subclass_key)
    replayed = []
    for detail in scoring.matched_details:
        meta = metadata.get(detail.product_key)
        sem = interpret_rule_product(rule.class_key, adduct.ion_key, detail.product_key, meta)
        replayed.append({
            "product_key": detail.product_key,
            "theoretical_mz": detail.theoretical_mz,
            "observed_mz": detail.observed_mz,
            "intensity": detail.intensity,
            "ppm_error": detail.ppm_error,
            "semantic_status": sem.get("semantic_status"),
            "diagnostic_role": sem.get("diagnostic_role"),
        })

    return {
        "status": "evaluated",
        "matched_count": len(replayed),
        "total_score": scoring.total_score,
        "final_score": scoring.final_score,
        "matched_products": replayed,
    }
