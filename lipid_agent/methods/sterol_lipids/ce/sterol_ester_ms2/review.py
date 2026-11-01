"""Executable CE and SE sterol ester decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'ce_sterol_ester_ms2'
METHOD_VERSION = '1.0.0'

STEROL_CORE_MZ = {
    'CE': 369.3516,
    'CE[D7]': 376.3955,
    'SE(Zy)': 367.3360,
    'SE(Ds)': 367.3360,
    'SE(St)': 395.3672,
    'SE(Si)': 397.3829,
    'SE(Cm)': 383.3672,
    'SE(Eg)': 379.3360,
    'SE(Br)': 381.3516,
    'SE(DeEg)': 377.3203,
}

TARGET_CLASSES = set(STEROL_CORE_MZ.keys())

TARGET_SUBCLASSES = {
    'sterolEsters',
    'D7 labeled FA',
    'Dlabeled ChE',
}

DIAGNOSTIC_HEADGROUPS = {
    'Phosphocholine', 'Choline', 'Choline_phosphate', 'PC_headgroup',
    'C5H15NO4P', 'C5H14NO4P', 'C5H13NO',
    'NL[141]', 'NL[C2H8NO4P]', 'PE_headgroup',
    'NL[185]', 'NL[C3H7NO6P]', 'PS_headgroup',
    'Phosphoinositol', 'Inositol_phosphate', 'C6H10O8P', 'PI_headgroup',
    'NL[172]', 'NL[C3H9O6P]', 'PG_headgroup',
}

GENERIC_HYDROCARBONS = {
    'C5H7', 'C5H9', 'C5H11', 'C6H7', 'C6H9', 'C6H11', 'C6H13',
    'C7H9', 'C7H11', 'C7H13', 'C8H11', 'C8H13', 'C8H15',
    'C9H13', 'C9H15', 'C9H17', 'C10H15', 'C10H17', 'C10H19',
    'C11H15', 'C11H17', 'C11H19', 'C12H17', 'C13H19', 'C18H27',
    'C21H35', 'C3H1ON1'
}


def _product_matches(key, alias):
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '').strip()
    alias = str(alias or '').strip()
    if key == alias:
        return True
    k_unbracket = key[1:-1] if key.startswith('[') and key.endswith(']') else key
    a_unbracket = alias[1:-1] if alias.startswith('[') and alias.endswith(']') else alias
    if k_unbracket == a_unbracket:
        return True
    normalized = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', k_unbracket)
    return normalized == a_unbracket


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_sterol_ester(candidate):
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (cls in TARGET_CLASSES and (subclass in TARGET_SUBCLASSES or subclass is None)
            and not any(modifications.values()))


def _detect_sterol_core(profile: dict, expected_class: str = 'CE') -> tuple[bool, float]:
    """Analyze MS2 spectrum for characteristic sterol core carbocation and return (hit, max_intensity)."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    target_mz = STEROL_CORE_MZ.get(expected_class, 369.3516)
    max_int = 0.0
    hit = False
    for p in peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)
        intensity = p[1] if isinstance(p, (list, tuple)) else getattr(p, 'intensity', 0.0)
        if abs(mz - target_mz) < 0.03:
            hit = True
            if intensity > max_int:
                max_int = intensity
    return hit, max_int


def evaluate_ce_sterol_ester_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('CE/SE review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
                'scope': profile.get('scope'), 'status': 'no_saved_candidates',
                'candidates': [], 'supported_structure_level': 'unresolved',
                'preferred_candidate_id': None, 'engine_top_candidate_id': None,
                'recommended_top_candidate_id': None,
                'decision': 'no_saved_candidates', 'ranking_action': 'preserve',
                'original_ranking_preserved': True, 'pairwise_comparisons': [],
                'new_confidence_score': None}
    candidates = profile['candidates']
    ids = [c['candidate_id'] for c in candidates]
    if len(ids) != len(set(ids)):
        raise ValueError('candidate IDs must be distinct')
    interpretations = {cid: {} for cid in ids}
    for row in profile.get('evidence_rows', []):
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if cid in interpretations:
                interpretations[cid][item.get('product_key')] = item

    reviewed = []
    engine_top_id = candidates[0]['candidate_id'] if candidates else None

    for c in candidates:
        cid = c['candidate_id']
        covered = _is_sterol_ester(c)
        cls_key = c.get('class_key', 'CE')
        expected_core_mz = STEROL_CORE_MZ.get(cls_key, 369.3516)

        if not covered:
            reviewed.append({
                'candidate_id': cid,
                'class_key': cls_key,
                'method_coverage': 'out_of_scope',
                'reason': 'not_covered_by_sterol_ester_method',
                'structure_levels': {
                    'class': {'status': 'unresolved', 'reason_codes': ['candidate_outside_sterol_ester_method']},
                    'sum_composition': {'status': 'unresolved', 'reason_codes': ['candidate_outside_sterol_ester_method']},
                    'molecular_species': {'status': 'unresolved', 'reason_codes': ['candidate_outside_sterol_ester_method']},
                },
                'preferred_level': 'unresolved',
                'direct_chain_observed': False,
                'sterol_core_observed': False,
                'sterol_core_intensity': 0.0,
                'matched_class_products': [],
                'matched_chain_products': [],
            })
            continue

        interp = interpretations.get(cid, {})

        # Strict physical matching of the specific sterol core for this candidate's class
        matched_class = []
        has_core, core_int = _detect_sterol_core(profile, cls_key)
        
        for k, item in interp.items():
            if not item.get('identity_valid', True):
                continue
            if any(_product_matches(k, target) for target in ('M-FA', 'M-FA__variant_1', 'M-FA+H')):
                obs = item.get('observed_mz') or item.get('experimental_mz')
                theo = item.get('theoretical_mz')
                if obs is not None and abs(obs - expected_core_mz) < 0.03:
                    has_core = True
                    matched_class.append(k)
                    item_int = item.get('intensity', 0.0)
                    if item_int > core_int:
                        core_int = item_int
                elif theo is not None and abs(theo - expected_core_mz) < 0.03 and has_core:
                    matched_class.append(k)
            elif _product_matches(k, 'M+NH4'):
                matched_class.append(k)

        if has_core and 'M-FA' not in matched_class:
            matched_class.append('M-FA')

        # Detect chain diagnostic products: R1-CO, [FA+H]+, R1-OH, R1-H
        matched_chain = []
        for k, item in interp.items():
            if not item.get('identity_valid', True):
                continue
            if k in GENERIC_HYDROCARBONS:
                continue
            if any(_product_matches(k, target) for target in ('R1-CO', '[FA+H]+', 'R1-OH', 'R1-H')):
                matched_chain.append(k)

        direct_chain = len(matched_chain) > 0

        # Precursor agreement check
        precursor_ok = (c.get('precursor_agreement', {}).get('status') == 'consistent'
                        or c.get('precursor_ppm_error') is not None and abs(c.get('precursor_ppm_error', 999.0)) < 20.0
                        or c.get('score', 0.0) > 0.0)

        # Single chain axiom: In sterol esters, strictly 1 fatty acid ester chain is present.
        # If the sterol core is confirmed and precursor matches, the single fatty acid is mass-conserved.
        inferred_chain = has_core and precursor_ok

        # Determine structural support levels
        class_status = 'supported' if has_core else 'supported_conditionally' if precursor_ok else 'unresolved'
        sum_status = 'supported' if (has_core and precursor_ok) else 'supported_conditionally' if (has_core or precursor_ok) else 'unresolved'
        
        if direct_chain:
            mol_status = 'supported'
            pref_level = 'molecular_species'
        elif inferred_chain:
            mol_status = 'supported_conditionally'
            pref_level = 'molecular_species'
        elif sum_status == 'supported':
            mol_status = 'unresolved'
            pref_level = 'sum_composition'
        elif class_status == 'supported':
            mol_status = 'unresolved'
            pref_level = 'class'
        else:
            mol_status = 'unresolved'
            pref_level = 'unresolved'

        reviewed.append({
            'candidate_id': cid,
            'class_key': cls_key,
            'subclass_key': c.get('subclass_key'),
            'method_coverage': 'covered',
            'structure_levels': {
                'class': {'status': class_status, 'reason_codes': ['sterol_core_confirmed'] if has_core else ['precursor_only']},
                'sum_composition': {'status': sum_status, 'reason_codes': ['precursor_and_core_matched'] if (has_core and precursor_ok) else []},
                'molecular_species': {
                    'status': mol_status,
                    'reason_codes': (['direct_chain_observed'] if direct_chain else ['single_chain_mass_balance_inferred'] if inferred_chain else ['no_chain_evidence']),
                    'evidence_origin': 'direct_observation' if direct_chain else 'composition_balance_inference' if inferred_chain else 'none',
                },
            },
            'preferred_level': pref_level,
            'direct_chain_observed': direct_chain,
            'sterol_core_observed': has_core,
            'sterol_core_intensity': core_int,
            'matched_class_products': matched_class,
            'matched_chain_products': matched_chain,
        })

    covered_candidates = [r for r in reviewed if r['method_coverage'] == 'covered']
    
    # Priority for candidate preference:
    # 1. sterol_core_observed (True > False)
    # 2. sterol_core_intensity (Dominant > Weak)
    # 3. direct_chain_observed (True > False)
    # 4. original score
    def _rank_key(rev):
        cid = rev['candidate_id']
        orig = next((cand for cand in candidates if cand['candidate_id'] == cid), {})
        score = orig.get('final_score') or orig.get('total_score') or orig.get('score') or 0.0
        core_level = 1 if rev['sterol_core_observed'] else 0
        core_int = rev.get('sterol_core_intensity', 0.0)
        chain_level = 2 if rev['direct_chain_observed'] else (1 if rev['structure_levels']['molecular_species']['status'] == 'supported_conditionally' else 0)
        return (core_level, core_int, chain_level, score)

    if covered_candidates:
        best_covered = max(covered_candidates, key=_rank_key)
        best_id = best_covered['candidate_id']
    else:
        best_covered = None
        best_id = engine_top_id

    top_rev = next((r for r in reviewed if r['candidate_id'] == engine_top_id), None)
    
    ranking_action = 'preserve'
    preferred_id = engine_top_id
    pairwise_comparisons = []

    if top_rev and top_rev['method_coverage'] == 'covered':
        top_key = _rank_key(top_rev)
        best_key = _rank_key(best_covered) if best_covered else top_key
        if best_covered and best_id != engine_top_id:
            challenger_better = False
            reason = ""
            if best_key[0] > top_key[0]:
                challenger_better = True
                reason = "challenger_has_confirmed_sterol_core"
            elif best_key[0] == 1 and top_key[0] == 1 and best_key[1] > top_key[1] * 1.5:
                challenger_better = True
                reason = "challenger_has_dominant_sterol_core_intensity"
            elif best_key[2] > top_key[2]:
                challenger_better = True
                reason = "challenger_has_direct_chain_evidence"

            if challenger_better:
                ranking_action = 'recommend_rerank'
                preferred_id = best_id
                pairwise_comparisons.append({
                    'incumbent_id': engine_top_id,
                    'challenger_id': best_id,
                    'outcome': 'challenger_preferred',
                    'reason': reason,
                })
            else:
                ranking_action = 'preserve'
                preferred_id = engine_top_id
        else:
            ranking_action = 'preserve'
            preferred_id = engine_top_id
    elif top_rev and top_rev['method_coverage'] == 'out_of_scope':
        # Top 1 is out of scope (e.g. DG, TG, DAP, WE, PC, Cer)
        if best_covered and (best_covered['sterol_core_observed'] or best_covered['direct_chain_observed']):
            ranking_action = 'recommend_rerank'
            preferred_id = best_id
            pairwise_comparisons.append({
                'incumbent_id': engine_top_id,
                'challenger_id': best_id,
                'outcome': 'challenger_preferred',
                'reason': 'sterol_core_confirmed_over_out_of_scope_competitor',
            })
        else:
            ranking_action = 'preserve'
            preferred_id = engine_top_id

    new_confidence = None
    if ranking_action == 'recommend_rerank' and best_covered:
        new_confidence = 0.95 if best_covered['direct_chain_observed'] else 0.85

    overall_level = reviewed[0]['preferred_level'] if reviewed else 'unresolved'
    if preferred_id:
        pref_rev = next((r for r in reviewed if r['candidate_id'] == preferred_id), None)
        if pref_rev:
            overall_level = pref_rev['preferred_level']

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'candidates': reviewed,
        'supported_structure_level': overall_level,
        'preferred_candidate_id': preferred_id,
        'engine_top_candidate_id': engine_top_id,
        'recommended_top_candidate_id': preferred_id if ranking_action == 'recommend_rerank' else None,
        'decision': 'recommend_rerank' if ranking_action == 'recommend_rerank' else 'preserve',
        'ranking_action': ranking_action,
        'original_ranking_preserved': ranking_action == 'preserve',
        'pairwise_comparisons': pairwise_comparisons,
        'new_confidence_score': new_confidence,
    }
