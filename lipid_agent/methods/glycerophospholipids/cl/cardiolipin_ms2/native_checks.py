"""Replay the exact XML products through the native engine for Cardiolipin and Lyso-cardiolipin."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math
import re


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('Cardiolipin review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified Cardiolipin candidate and retain unmatched targets."""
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
    if rule.class_key not in ('CL', 'MLCL', 'DLCL'):
        return {'status': 'not_applicable', 'reason': 'Cardiolipin_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_Cardiolipin_method'}
    adduct = db.adduct_ions.get(candidate.get('adduct'))
    allowed = {v.strip() for item in rule.adduct_ion_conditions for v in item.split(';')}
    if adduct is None or adduct.ion_key not in allowed:
        return {'status': 'not_applicable', 'reason': 'unsupported_candidate_adduct'}
    bindings = candidate.get('variables_sub_key') or candidate.get('chain_bindings') or {}
    smiles = {}
    for target in rule.substituent_targets:
        raw_val = bindings.get(target.site_key)
        candidates_to_try = [raw_val]
        if raw_val and not raw_val.startswith(('O-', 'P-')):
            candidates_to_try.extend([f"O-{raw_val}", f"P-{raw_val}"])
        elif raw_val and raw_val.startswith(('O-', 'P-')):
            candidates_to_try.append(raw_val[2:])
        if raw_val:
            normalized_ox = re.sub(r'[\(\)_]', '', raw_val)
            if normalized_ox not in candidates_to_try:
                candidates_to_try.append(normalized_ox)
        members = [s for s in db.substituent_groups[target.base_key].substituents
                   if s.sub_key in candidates_to_try]
        if len(members) != 1:
            return {'status': 'not_evaluable', 'reason': 'exact_chain_binding_unavailable'}
        smiles[target.site_key] = members[0].right_structure if target.direction == 'r' else members[0].left_structure
    precursor_atoms, _ = _precursor_source_atoms(rule, smiles, {}, db.substituent_groups)
    precursor_mass = Formula(precursor_atoms).mono_mass
    expected_mz = ion_mz_from_neutral_mass(precursor_mass, adduct.adduct_formula, adduct.charge)
    observed_mz = spectrum.get('precursor_mz')
    if finite(precursor_tol) and precursor_tol > 0 and finite(observed_mz):
        if abs(observed_mz - expected_mz) / expected_mz * 1e6 > precursor_tol:
            return {'status': 'precursor_mismatch', 'reason': 'native_precursor_outside_tolerance'}
    peaks = [Ms2Peak(mz=p['mz'], intensity=p['intensity']) for p in spectrum.get('peaks', [])]
    scored = score_rule_by_ms2(rule, smiles, {}, adduct, peaks, tolerance, threshold, db.substituent_groups)
    matches = {p.product_key: p for p in scored.matched_products}
    rows = []
    meta = load_rule_metadata()
    for product in rule.product_ion_conditions:
        key = product.product_key
        interpreted = interpret_rule_product(meta, rule.class_key, product)
        m = matches.get(key)
        rows.append({
            'product_key': key,
            'category': product.category,
            'level': product.level,
            'charge': product.charge,
            'matched': m is not None,
            'experimental_mz': m.experimental_mz if m else None,
            'theoretical_mz': m.theoretical_mz if m else None,
            'ppm_error': (abs(m.experimental_mz - m.theoretical_mz) / m.theoretical_mz * 1e6) if m else None,
            'intensity': m.intensity if m else None,
            'semantic': interpreted,
        })
    return {'status': 'verified', 'reason': 'native_score_replayed',
            'matched_count': len(scored.matched_products), 'target_count': len(rule.product_ion_conditions),
            'products': rows}
