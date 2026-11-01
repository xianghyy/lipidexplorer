"""Replay the exact XML products through the native engine for PG diacyl."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('PG review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified candidate and retain unmatched targets.

    A library level/parent is metadata, not experimental MS3. Missing input
    parameters or exact bindings terminate replay instead of enumerating guesses.
    """
    from LipidExplorer.ms2_match import score_rule_by_ms2, _precursor_source_atoms
    from LipidExplorer.formula import Formula, ion_mz_from_neutral_mass
    from LipidExplorer.predict_schema import Ms2Peak
    from lipid_agent.analysis.rule_semantics import interpret_rule_product, load_rule_metadata
    tolerance = identification.get('product_tol_ppm')
    threshold = identification.get('product_threshold')
    precursor_tol = identification.get('precursor_tol_ppm')
    def finite(x):
        return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)
    if not finite(tolerance) or tolerance <= 0 or not finite(threshold) or threshold < 0:
        return {'status': 'not_evaluable', 'reason': 'saved_matching_parameters_missing'}
    db = database(str(Path(library_path).resolve()), library_sha)
    ri = candidate.get('rule_local_index')
    if type(ri) is not int or not 0 <= ri < len(db.lipid_ion_conditions):
        return {'status': 'not_evaluable', 'reason': 'exact_rule_index_missing'}
    rule = db.lipid_ion_conditions[ri]
    if rule.class_key != candidate.get('class_key'):
        raise ValueError('saved candidate differs from XML rule')
    if rule.class_key != 'PG' or rule.subclass_key != 'diacyl':
        return {'status': 'not_applicable', 'reason': 'PG_diacyl_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_PG_diacyl_method'}
    adduct = db.adduct_ions.get(candidate.get('adduct'))
    allowed = {v.strip() for item in rule.adduct_ion_conditions for v in item.split(';')}
    if adduct is None or adduct.ion_key not in allowed:
        return {'status': 'not_applicable', 'reason': 'unsupported_candidate_adduct'}
    bindings = candidate.get('variables_sub_key') or candidate.get('chain_bindings') or {}
    smiles = {}
    for target in rule.substituent_targets:
        members = [s for s in db.substituent_groups[target.base_key].substituents
                   if s.sub_key == bindings.get(target.site_key)]
        if len(members) != 1:
            return {'status': 'not_evaluable', 'reason': 'exact_chain_binding_unavailable'}
        smiles[target.site_key] = members[0].right_structure if target.direction == 'r' else members[0].left_structure
    full = rule.base_structure
    for key, value in smiles.items():
        full = full.replace('${'+key+'}', value)
    try:
        base_formula = Formula(full)
    except Exception:
        return {'status': 'not_evaluable', 'reason': 'candidate_formula_eval_failed'}
    adduct_atom_diff, adduct_charge_diff = adduct.atom_difference, adduct.charge
    pmz = ion_mz_from_neutral_mass(base_formula.monoisotopic_mass, adduct_atom_diff, adduct_charge_diff)
    measured = spectrum.get('precursor_mz') or identification.get('measured_precursor_mz')
    if measured is not None and finite(precursor_tol) and precursor_tol > 0:
        if abs(measured - pmz) / pmz * 1e6 > precursor_tol:
            return {'status': 'not_applicable', 'reason': 'precursor_mz_out_of_tolerance'}
    peaks = [Ms2Peak(mz=p['mz'], intensity=p['intensity']) for p in spectrum.get('peaks', [])]
    try:
        src = _precursor_source_atoms(base_formula, adduct)
        score_res = score_rule_by_ms2(rule, base_formula, adduct, smiles, peaks, tolerance, threshold, precursor_source=src)
    except Exception as exc:
        return {'status': 'not_evaluable', 'reason': f'native_engine_eval_error: {exc}'}
    metadata = load_rule_metadata(library_path, library_sha)
    matched_rows = []
    for m in score_res.matches:
        sem = interpret_rule_product(m.product_condition, metadata, ri)
        matched_rows.append({
            'product_key': m.product_condition.product_key,
            'theoretical_mz': m.theoretical_mz,
            'observed_mz': m.matched_peak.mz,
            'intensity': m.matched_peak.intensity,
            'ppm_error': (m.matched_peak.mz - m.theoretical_mz) / m.theoretical_mz * 1e6,
            'semantic': sem,
        })
    matched_keys = {m.product_condition.product_key for m in score_res.matches}
    unmatched_rows = []
    for prod in rule.product_ion_conditions:
        if prod.product_key not in matched_keys:
            unmatched_rows.append({
                'product_key': prod.product_key,
                'category': prod.category,
                'level': prod.level,
                'expression': prod.formula_expression,
            })
    return {
        'status': 'evaluated',
        'candidate_id': candidate.get('candidate_id'),
        'score': score_res.score,
        'matched_count': len(score_res.matches),
        'unmatched_count': len(unmatched_rows),
        'matched_products': matched_rows,
        'unmatched_products': unmatched_rows,
    }
