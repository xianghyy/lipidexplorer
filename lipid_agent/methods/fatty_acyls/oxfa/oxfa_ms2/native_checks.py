"""Replay the exact XML products through the native engine for Oxidized Fatty Acids (OxFA)."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('OxFA review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact OxFA candidate and retain unmatched targets."""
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
    if rule.class_key != 'OxFA':
        return {'status': 'not_applicable', 'reason': 'OxFA_only'}

    adduct = db.adduct_ions.get(candidate.get('adduct'))
    allowed = {v.strip() for item in rule.adduct_ion_conditions for v in item.split(';')}
    if adduct is None or adduct.ion_key not in allowed:
        return {'status': 'not_applicable', 'reason': 'unsupported_candidate_adduct'}

    bindings = candidate.get('variables_sub_key') or candidate.get('chain_bindings') or {}
    smiles = {}
    for target in rule.substituent_targets:
        raw_val = bindings.get(target.site_key)
        candidates_to_try = [raw_val] if raw_val else []
        members = [s for s in db.substituent_groups[target.base_key].substituents
                   if s.sub_key in candidates_to_try]
        if len(members) != 1:
            return {'status': 'not_evaluable', 'reason': 'exact_chain_binding_unavailable'}
        smiles[target.site_key] = members[0].right_structure if target.direction == 'r' else members[0].left_structure

    precursor_atoms, _ = _precursor_source_atoms(rule, smiles, {}, db.substituent_groups)
    neutral_mass = Formula(precursor_atoms).mass()
    precursor_mz = ion_mz_from_neutral_mass(neutral_mass, adduct.charge, adduct.formula)
    obs_precursor = spectrum.get('precursor_mz')
    if finite(precursor_tol) and precursor_tol > 0 and finite(obs_precursor):
        ppm = abs(obs_precursor - precursor_mz) / precursor_mz * 1e6
        if ppm > precursor_tol:
            return {'status': 'precursor_mismatch', 'calculated_mz': precursor_mz,
                    'observed_mz': obs_precursor, 'ppm': ppm}

    peaks = [Ms2Peak(mz=p['mz'], intensity=p['intensity']) for p in spectrum.get('peaks', [])]
    scored = score_rule_by_ms2(rule, smiles, {}, db.substituent_groups, adduct, peaks,
                               tolerance_ppm=tolerance, threshold_intensity=threshold)
    meta = load_rule_metadata(library_path)
    ret = []
    for hit in scored.ms2_hits:
        m = meta.get(rule.class_key, {}).get(rule.subclass_key, {}).get(hit.product_key)
        sem = interpret_rule_product(candidate.get('class_key'), candidate.get('subclass_key'),
                                     candidate.get('adduct'), hit.product_key,
                                     m['expression'] if m else None, m['category'] if m else None)
        ret.append({'product_key': hit.product_key, 'observed_mz': hit.observed_mz,
                    'theoretical_mz': hit.theoretical_mz, 'intensity': hit.intensity,
                    'ppm': hit.ppm, 'semantic': sem})
    return {'status': 'success', 'precursor_mz': precursor_mz, 'matched_products': ret,
            'total_score': scored.total_score}
