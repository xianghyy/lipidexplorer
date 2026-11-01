"""Replay the exact XML products through the native engine for PA diacyl."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('PA review requires the saved library SHA256')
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
    if rule.class_key != 'PA' or rule.subclass_key != 'diacyl':
        return {'status': 'not_applicable', 'reason': 'PA_diacyl_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_PA_diacyl_method'}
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
    matched, total, scores = score_rule_by_ms2(
        rule=rule,
        adduct_ion=adduct,
        substituent_smiles=smiles,
        spectrum=peaks,
        product_tol_ppm=tolerance,
        product_threshold=threshold,
        source_atoms=source_atoms,
    )
    meta = load_rule_metadata(str(Path(library_path).resolve()))
    rule_meta = meta.get(ri, {})
    replayed = []
    seen = set()
    for item in matched:
        pkey = item.product_key
        seen.add(pkey)
        spec = rule_meta.get(pkey, {})
        replayed.append({
            'product_key': pkey,
            'observed_mz': item.observed_mz,
            'theoretical_mz': item.theoretical_mz,
            'intensity': item.intensity,
            'ppm_error': item.ppm_error,
            'status': 'matched',
            'product_metadata': {
                'category': spec.get('category'),
                'level': spec.get('level'),
                'ion_filter': spec.get('ion_filter')
            },
            'semantic': interpret_rule_product('PA', pkey, spec.get('expression', ''))
        })
    product_parent = None
    for p in rule.product_conditions:
        pkey = p.product_key
        if pkey not in seen:
            spec = rule_meta.get(pkey, {})
            replayed.append({
                'product_key': pkey,
                'status': 'unmatched',
                'product_metadata': {
                    'category': spec.get('category'),
                    'level': spec.get('level'),
                    'ion_filter': spec.get('ion_filter')
                },
                'semantic': interpret_rule_product('PA', pkey, spec.get('expression', ''))
            })
    return {
        'status': 'replayed',
        'candidate_id': candidate.get('candidate_id'),
        'rule_identity': {'xml_ordinal': ri + 1, 'class_key': 'PA', 'subclass_key': 'diacyl'},
        'native_score': scores.get('final_score') if isinstance(scores, dict) else None,
        'matched_count': len(matched),
        'total_targets': total,
        'products': replayed
    }
