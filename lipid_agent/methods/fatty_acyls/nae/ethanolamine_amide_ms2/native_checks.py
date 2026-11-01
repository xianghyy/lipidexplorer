"""Replay the exact XML products through the native engine for NAE (N-acyl ethanolamines)."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('NAE review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified NAE candidate and retain unmatched targets."""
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
    if rule.class_key != 'NAE' or rule.subclass_key not in ('N-acyl ethanolamines', 'N-acyl ethanolamines D8 labeled FA'):
        return {'status': 'not_applicable', 'reason': 'NAE_only'}
    if any(candidate.get('variables_modifications', {}).values()) and rule.subclass_key != 'N-acyl ethanolamines D8 labeled FA':
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_NAE_method'}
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
    retained_targets = []
    for item in rule.product_ion_conditions:
        key = item.product_key
        p_meta = rule_meta.get(key, {})
        interp = interpret_rule_product(rule, item, bindings, {}, p_meta)
        target_info = {
            'product_key': key,
            'category': item.category,
            'level': item.level,
            'expression': item.expression,
            'formula': getattr(item, 'formula', None),
            'exact_mz': getattr(item, 'exact_mz', None),
            'semantic': interp,
            'status': 'matched' if any(m.product_key == key for m in matched) else 'unmatched',
        }
        retained_targets.append(target_info)
    return {
        'status': 'replayed',
        'candidate_id': candidate.get('candidate_id'),
        'class_key': rule.class_key,
        'subclass_key': rule.subclass_key,
        'matched_count': len(matched),
        'total_targets': total,
        'retained_targets': retained_targets,
    }
