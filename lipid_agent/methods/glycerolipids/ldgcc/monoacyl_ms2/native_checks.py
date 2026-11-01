"""Replay the exact XML products through the native engine for LDGCC monoacyl."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('LDGCC monoacyl review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified candidate and retain unmatched targets."""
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
    if rule.class_key != 'LDGCC' or rule.subclass_key != 'monoacyl':
        return {'status': 'not_applicable', 'reason': 'LDGCC_monoacyl_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_LDGCC_monoacyl_method'}
    adduct = db.adduct_ions.get(candidate.get('adduct'))
    allowed = {v.strip() for item in rule.adduct_ion_conditions for v in item.split(';')}
    if not allowed:
        allowed = {'+H'}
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
    scored = score_rule_by_ms2(rule, adduct, bindings, smiles, source_atoms, peaks, tolerance, threshold, {})
    by_key = {p.product_key: p for p in scored.matched_products}
    rule_meta = load_rule_metadata(library_path)
    semantic = {p.product_key: interpret_rule_product(p, rule_meta) for p in rule.product_ion_conditions}
    all_targets = []
    for p in rule.product_ion_conditions:
        matched = by_key.get(p.product_key)
        sem = semantic.get(p.product_key)
        all_targets.append({
            'product_key': p.product_key,
            'category': p.category,
            'level': int(p.level),
            'charge': int(p.charge),
            'ion_filter': p.ion_filter,
            'matched': matched is not None,
            'experimental_mz': getattr(matched, 'experimental_mz', None),
            'theoretical_mz': getattr(matched, 'theoretical_mz', None),
            'intensity': getattr(matched, 'intensity', None),
            'ppm_error': getattr(matched, 'ppm_error', None),
            'semantic_role': sem.role if sem else None,
            'chem_formula': getattr(matched, 'chem_formula', None) or sem.chem_formula if sem else None,
        })
    return {
        'status': 'evaluated',
        'candidate_id': candidate.get('candidate_id'),
        'total_score': scored.total_score,
        'matched_count': len(scored.matched_products),
        'targets': all_targets,
    }
