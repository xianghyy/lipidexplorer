"""Replay the exact XML products through the native engine for MG monoalkenyl."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('MG monoalkenyl review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified candidate and retain unmatched targets.

    A library level/parent is metadata, not experimental MS3. Missing input
    parameters or exact bindings terminate replay instead of enumerating guesses.
    """
    from LipidExplorer.ms2_match import score_rule_by_ms2, _precursor_source_atoms
    from LipidExplorer.predict_schema import Ms2Peak
    from lipid_agent.analysis.rule_semantics import interpret_rule_product, load_rule_metadata
    tolerance = identification.get('product_tol_ppm')
    threshold = identification.get('product_threshold')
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
    if rule.class_key != 'MG' or rule.subclass_key != 'monoalkenyl':
        return {'status': 'not_applicable', 'reason': 'MG_monoalkenyl_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_MG_monoalkenyl_method'}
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
    source_atoms = _precursor_source_atoms(full)
    peaks = [Ms2Peak(mz=p[0], intensity=p[1]) for p in spectrum.get('peaks', [])]
    matched, unmatched = [], []
    for p in rule.product_ion_conditions:
        if p.ion_filter and adduct.ion_key not in [x.strip() for x in p.ion_filter.split(';')]:
            continue
        evaluator = load_rule_metadata(p, db.substituents)
        if evaluator is None:
            continue
        res = score_rule_by_ms2(source_atoms, evaluator, peaks, tolerance, threshold)
        semantic = interpret_rule_product(rule.class_key, rule.subclass_key, p.product_key,
                                          p.category, bindings, source_atoms)
        if res.is_matched:
            matched.append({'product_key': p.product_key, 'category': p.category,
                            'peak_index': res.peak_index, 'observed_mz': res.observed_mz,
                            'theoretical_mz': res.theoretical_mz, 'ppm_error': res.ppm_error,
                            'intensity': res.intensity, 'semantic': semantic})
        else:
            unmatched.append({'product_key': p.product_key, 'category': p.category,
                              'theoretical_mz': res.theoretical_mz, 'semantic': semantic})
    return {'status': 'replayed', 'candidate_id': candidate['candidate_id'],
            'matched': matched, 'unmatched': unmatched}
