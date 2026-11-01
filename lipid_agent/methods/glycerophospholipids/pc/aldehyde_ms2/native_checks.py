"""Replay the exact PC aldehyde XML products through the native engine."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('PC aldehyde review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified PC aldehyde candidate."""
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
    if rule.class_key != 'PC' or rule.subclass_key != 'aldehyde':
        return {'status': 'not_applicable', 'reason': 'PC_aldehyde_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_PC_aldehyde_method'}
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
    f = Formula.from_smiles(full)
    precursor_mz = ion_mz_from_neutral_mass(f.monoisotopic_mass(), adduct.charge, adduct.formula)
    obs_prec = spectrum.get('precursor_mz')
    if obs_prec is not None and finite(obs_prec) and precursor_tol and finite(precursor_tol) and precursor_tol > 0:
        if abs(obs_prec - precursor_mz) / precursor_mz * 1e6 > precursor_tol:
            return {'status': 'contradicted', 'reason': 'precursor_mz_outside_tolerance',
                    'precursor_error_ppm': (obs_prec - precursor_mz) / precursor_mz * 1e6}
    peaks = [Ms2Peak(mz=p['mz'], intensity=p['intensity']) for p in spectrum.get('peaks', [])]
    src = _precursor_source_atoms(f.atom_counts, adduct)
    matches, unmatched = score_rule_by_ms2(rule, adduct, bindings, smiles, peaks, tolerance, threshold, src)
    meta = load_rule_metadata(str(Path(library_path).resolve()))
    rows = []
    for m in matches:
        rows.append({'product_key': m.product_key, 'observed_mz': m.observed_mz,
                     'theoretical_mz': m.calc_mz, 'intensity': m.intensity,
                     'matched_formula': m.matched_formula, 'delta_ppm': m.delta_ppm,
                     'formula_error_ppm': m.formula_error_ppm,
                     'meta': interpret_rule_product(meta, rule.class_key, rule.subclass_key, m.product_key)})
    return {'status': 'evaluated', 'matched_products': rows, 'unmatched_targets': unmatched,
            'precursor_error_ppm': (obs_prec - precursor_mz)/precursor_mz*1e6 if obs_prec and finite(obs_prec) else None}
