"""Replay the exact XML products through the native engine for SQDG diacyl."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('SQDG review requires the saved library SHA256')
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
    if rule.class_key != 'SQDG' or rule.subclass_key != 'Sulfoquinovosyldiacylglycerol':
        return {'status': 'not_applicable', 'reason': 'SQDG_diacyl_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_SQDG_diacyl_method'}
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
    scored = score_rule_by_ms2(
        rule=rule,
        adduct_ion=adduct,
        source_atoms=source_atoms,
        observed_peaks=peaks,
        product_tol_ppm=tolerance,
        product_threshold=threshold,
        substituent_smiles=smiles,
    )
    meta = load_rule_metadata(library_path)
    matched = []
    for hit in scored.matched_details:
        target = meta[ri]['products'].get(hit.product_key, {})
        interpreted = interpret_rule_product(
            product_expression=target.get('expression', ''),
            library_category=target.get('category', ''),
            charge=target.get('charge', 0),
            adduct_ion=adduct.ion_key,
            ion_filter=target.get('ion_filter'),
            fa_chain_count=rule.fa_chain_count,
        )
        matched.append({
            'product_key': hit.product_key,
            'peak_index': hit.peak_index,
            'observed_mz': hit.observed_mz,
            'ppm_error': hit.ppm_error,
            'intensity': hit.intensity,
            'target_identity': interpreted['semantic_role'],
            'chain_binding': interpreted['target_chain'],
            'requires_native_chain_binding': interpreted['requires_native_chain_binding'],
        })
    all_keys = [p.product_key for p in rule.product_ion_conditions if not p.ion_filter or p.ion_filter == adduct.ion_key]
    matched_keys = {m['product_key'] for m in matched}
    return {
        'status': 'replayed',
        'matched_product_count': len(matched),
        'unmatched_targets': [k for k in all_keys if k not in matched_keys],
        'products': matched,
    }
