"""Replay the exact XML products through the native engine for PC ether, plasmalogen, and dialkyl."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('PC ether review requires the saved library SHA256')
    return load_database_condition(path)


def replay_products(library_path, library_sha, candidate, spectrum, identification):
    """Re-evaluate one exact, unmodified PC ether candidate and retain unmatched targets.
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
    if rule.class_key != 'PC' or rule.subclass_key not in ('alkyl-acyl', 'alkenyl-acyl', 'dialkyl'):
        return {'status': 'not_applicable', 'reason': 'PC_ether_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_PC_ether_method'}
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
        members = [s for s in db.substituent_groups[target.base_key].substituents
                   if s.sub_key in candidates_to_try]
        if len(members) != 1:
            return {'status': 'not_evaluable', 'reason': 'exact_chain_binding_unavailable'}
        smiles[target.site_key] = members[0].right_structure if target.direction == 'r' else members[0].left_structure
    full = rule.base_structure
    for key, value in smiles.items():
        full = full.replace('${'+key+'}', value)
    atoms = _precursor_source_atoms(full, adduct)
    theoretical_precursor = ion_mz_from_neutral_mass(Formula(dict(atoms)).exact_mass(), adduct.charge) if atoms else None
    precursor = spectrum.get('precursor_mz')
    ppm = ((precursor - theoretical_precursor) / theoretical_precursor * 1e6
           if finite(precursor) and theoretical_precursor else None)
    precursor_status = ('consistent' if finite(ppm) and finite(precursor_tol) and abs(ppm) <= precursor_tol
                        else 'contradicted' if finite(ppm) and finite(precursor_tol) else 'not_verified')
    native_peaks = tuple(Ms2Peak(float(p['mz']), float(p['intensity'])) for p in spectrum['peaks'])
    events = []
    class Observer:
        def on_target(self, **event):
            events.append(event)
    from lipid_agent.engine_adapter import _SCIENTIFIC_LOCK
    with _SCIENTIFIC_LOCK:
        score_rule_by_ms2(rule, native_peaks, tolerance, threshold, adduct_ion=adduct,
                         variables_smiles=smiles, variables_sub_key=bindings,
                         candidate_smiles=full, evidence_observer=Observer())
    meta = load_rule_metadata(library_path, library_sha)[ri]
    rows = []
    for event in events:
        pi = event['pi_index']
        peak_index = event.get('matched_raw_index')
        peak = spectrum['peaks'][peak_index] if peak_index is not None else None
        semantic = interpret_rule_product(meta['product_ions'][pi], meta, pi)
        rows.append({'candidate_id': candidate['candidate_id'], 'rule_local_index': ri,
                     'product_local_index': pi, 'product_key': event['product_key'],
                     'expression': event['expression'], 'theoretical_mz': event['theoretical_mz'],
                     'matched': peak is not None, 'peak_id': peak.get('peak_id') if peak else None,
                     'observed_mz': event['observed_mz'], 'intensity': event['observed_intensity'],
                     'ppm_error': event['signed_ppm'], 'semantic': semantic,
                     'level': meta['product_ions'][pi]['level'], 'parent_key': event['parent_key']})
    evaluated = {row['product_local_index'] for row in rows}
    return {'status': 'evaluated', 'candidate_id': candidate['candidate_id'],
            'library_sha256': library_sha, 'rule_local_index': ri, 'xml_ordinal': ri+1,
            'adduct_hypothesis': adduct.ion_key, 'product_count': len(rule.product_ions),
            'evaluated_product_count': len(evaluated), 'target_count': len(rows),
            'products_without_targets': sorted(set(range(len(rule.product_ions))) - evaluated),
            'parameters': {'product_tol_ppm': tolerance, 'product_threshold': threshold,
                           'precursor_tol_ppm': precursor_tol},
            'precursor_evaluation': {'observed_mz': precursor, 'theoretical_mz': theoretical_precursor,
                                    'ppm_error': ppm, 'status': precursor_status},
            'rows': rows}
