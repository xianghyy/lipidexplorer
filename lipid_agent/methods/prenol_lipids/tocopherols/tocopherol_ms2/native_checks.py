"""Replay the exact XML products through the native engine for Tocopherols."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math

TOC_CLASSES = ("alpha-Tocopherol", "gamma-Tocopherol", "delta-Tocopherol")


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('Tocopherol review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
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
    if rule.class_key not in TOC_CLASSES or rule.subclass_key != 'tocopherol':
        return {'status': 'not_applicable', 'reason': 'Tocopherol_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_Tocopherol_method'}
    adduct = db.adduct_ions.get(candidate.get('adduct'))
    allowed = {v.strip() for item in rule.adduct_ion_conditions for v in item.split(';')}
    if adduct is None or adduct.ion_key not in allowed:
        return {'status': 'not_applicable', 'reason': 'unsupported_candidate_adduct'}

    full = rule.base_structure
    source_atoms = _precursor_source_atoms(full)
    peaks = [Ms2Peak(mz=p[0], intensity=p[1]) for p in spectrum.get('peaks', [])]
    matched, total, scores = score_rule_by_ms2(
        rule=rule,
        adduct_ion=adduct,
        substituent_smiles={},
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
            'semantic': interpret_rule_product(candidate.get('class_key'), pkey, spec.get('expression', ''))
        })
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
                'semantic': interpret_rule_product(candidate.get('class_key'), pkey, spec.get('expression', ''))
            })
    return {
        'status': 'replayed',
        'candidate_id': candidate.get('candidate_id'),
        'total_rule_products': total,
        'matched_count': len(matched),
        'score': scores,
        'products': replayed
    }
