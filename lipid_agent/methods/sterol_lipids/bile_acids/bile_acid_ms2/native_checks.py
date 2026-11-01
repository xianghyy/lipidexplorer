"""Replay the exact XML products through the native engine for Bile Acids."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import hashlib
import math


@lru_cache(maxsize=4)
def database(path, sha):
    from LipidExplorer.loader import load_database_condition
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError('Bile acid review requires the saved library SHA256')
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
    valid_classes = {
        'CA', 'DCA', 'CDCA', 'LCA', 'UDCA',
        'TCA', 'TDCA', 'TCDCA', 'TLCA', 'TUDCA',
        'GCA', 'GDCA', 'GCDCA', 'GLCA', 'GUDCA',
        'BA'
    }
    if rule.class_key not in valid_classes or rule.subclass_key not in ('freeBileAcid', 'taurineBileAcid', 'glycineBileAcid'):
        return {'status': 'not_applicable', 'reason': 'bile_acids_only'}
    if any(candidate.get('variables_modifications', {}).values()):
        return {'status': 'not_applicable', 'reason': 'modified_candidate_outside_bile_acid_method'}
    adduct = db.adduct_ions.get(candidate.get('adduct'))
    allowed = {v.strip() for item in rule.adduct_ion_conditions for v in item.split(';')}
    if adduct is None or adduct.ion_key not in allowed:
        return {'status': 'not_applicable', 'reason': 'unsupported_candidate_adduct'}

    # Bile acids have no substituent chains
    smiles = {}
    source_atoms = _precursor_source_atoms(rule.base_structure)
    peaks = [Ms2Peak(mz=p[0], intensity=p[1]) for p in spectrum.get('peaks', [])]
    matched = score_rule_by_ms2(
        rule=rule,
        adduct=adduct,
        substituent_smiles=smiles,
        precursor_source_atoms=source_atoms,
        peaks=peaks,
        tolerance_ppm=tolerance,
        threshold=threshold,
    )
    meta = load_rule_metadata(library_path)
    entries = []
    for p in rule.product_ion_condition.product_ions:
        hit = next((m for m in matched if m.product_key == p.product_key), None)
        semantic = interpret_rule_product(rule.class_key, rule.subclass_key, p.product_key, meta)
        entries.append({
            'product_key': p.product_key,
            'matched': hit is not None,
            'experimental_mz': getattr(hit, 'experimental_mz', None),
            'theoretical_mz': getattr(hit, 'theoretical_mz', None),
            'ppm_error': getattr(hit, 'ppm_error', None),
            'intensity': getattr(hit, 'intensity', None),
            'semantic': semantic,
        })
    return {
        'status': 'replayed',
        'matched_count': len(matched),
        'total_rule_products': len(rule.product_ion_condition.product_ions),
        'products': entries,
        'has_precursor_ion': any(p['matched'] and p['product_key'] in ('M-H', 'M+H', 'M+NH4') for p in entries),
        'has_dehydration_ion': any(p['matched'] and 'H2O' in p['product_key'] for p in entries),
    }
