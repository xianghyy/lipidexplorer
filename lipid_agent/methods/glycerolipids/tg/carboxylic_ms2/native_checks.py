"""Replay the exact XML products through the native engine for TG carboxylic."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('TG carboxylic review requires the saved library SHA256')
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
    if rule.class_key != 'TG' or rule.subclass_key != 'carboxylic':
        return {'status': 'not_applicable', 'reason': 'TG_carboxylic_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_TG_carboxylic_method'}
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
    matched, trace, matched_peaks = score_rule_by_ms2(rule, full, source_atoms, adduct,
                                                      candidate.get('precursor_mz', 0.0),
                                                      peaks, tolerance, threshold,
                                                      candidate.get('variables_sub_key', {}))
    hits = {p.product_key: p for p in matched}
    targets = []
    meta = load_rule_metadata(rule)
    for prod in rule.product_ion_conditions:
        hit = hits.get(prod.product_key)
        item = {'product_key': prod.product_key, 'category': prod.category, 'level': prod.level,
                'formula': prod.expression, 'status': 'matched' if hit else 'unmatched',
                'theoretical_mz': None, 'observed_mz': None, 'error_ppm': None, 'relative_intensity': None,
                'interpretation': None}
        if hit is not None:
            item.update({'theoretical_mz': hit.theoretical_mz, 'observed_mz': hit.observed_mz,
                         'error_ppm': hit.error_ppm, 'relative_intensity': hit.intensity})
        defn = meta.get(prod.product_key)
        if defn is not None:
            sem = interpret_rule_product(defn, candidate.get('adduct', ''), bindings)
            item['interpretation'] = sem
        targets.append(item)
    return {
        'status': 'replayed',
        'xml_ordinal': ri + 1,
        'rule_local_index': ri,
        'candidate_id': candidate.get('candidate_id'),
        'candidate_name': candidate.get('name'),
        'adduct': adduct.ion_key,
        'matched_count': len(matched),
        'total_targets': len(rule.product_ion_conditions),
        'targets': targets,
    }
