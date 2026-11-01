"""Executable aldehyde-Triradylglycerol (TG aldehyde / TG(CHO)) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'tg_aldehyde_ms2'
METHOD_VERSION = '1.0.0'

DIAGNOSTIC_SPHINGOID_BASES = {
    'd18:1', 'd18:0', 't18:0', 'd16:1', 'd17:1', 'd19:1',
    'LCB', 'Sphingosine', 'Sphinganine', 'Phytosphingosine',
}

DIAGNOSTIC_PHOSPHOLIPID_HEADGROUPS = {
    'Phosphocholine', 'Choline', 'Choline_phosphate', 'PC_headgroup',
    'C5H15NO4P', 'C5H14NO4P', 'C5H13NO',
    'NL[141]', 'NL[C2H8NO4P]', 'PE_headgroup', 'PH(ETHANOLAMINE)-H',
    'NL[185]', 'NL[C3H7NO6P]', 'PS_headgroup',
    'Phosphoinositol', 'Inositol_phosphate', 'C6H10O8P', 'PI_headgroup',
    'NL[172]', 'NL[C3H9O6P]', 'PG_headgroup',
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
    if normalized == a_unbracket:
        return True
    if ('SN1' in key or 'R1' in key) and ('SN1' in alias or 'R1' in alias):
        return True
    if ('SN2' in key or 'R2' in key) and ('SN2' in alias or 'R2' in alias):
        return True
    if ('SN3' in key or 'R3' in key) and ('SN3' in alias or 'R3' in alias):
        return True
    return False


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_tg_aldehyde(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    ck = candidate.get('class_key')
    name = str(candidate.get('name') or '')
    kid = str(candidate.get('class_keyID') or '')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    is_cho = (ck == 'TG' and (subclass in ('aldehyde', 'aldehyde-Triradylglycerols')
                             or 'CHO' in name or 'CHO' in kid or 'cho' in name or 'cho' in kid))
    return is_cho and not any(modifications.values())


def _parse_tg_chains(candidate):
    """Extract chain info for TG aldehyde (carbon, double_bonds)."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if binding and len(binding) == 3:
        chains = []
        for v in binding.values():
            m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(v))
            if m:
                chains.append((int(m[0][0]), int(m[0][1])))
        if len(chains) == 3:
            return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = name.replace('CHO', '').replace('cho', '')
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) == 3:
        chains = [(int(c), int(d)) for c, d in m]
        binding = {'R1': f"{chains[0][0]}:{chains[0][1]}", 'R2': f"{chains[1][0]}:{chains[1][1]}", 'R3': f"{chains[2][0]}:{chains[2][1]}CHO"}
        return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'carbon': c, 'double_bonds': d}, {'sum': f"{c}:{d}"}
    return None, {}


def evaluate_tg_aldehyde_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('TG aldehyde review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
                'scope': profile.get('scope'), 'status': 'no_saved_candidates',
                'candidates': [], 'supported_structure_level': 'unresolved',
                'preferred_candidate_id': None, 'engine_top_candidate_id': None,
                'recommended_top_candidate_id': None,
                'decision': 'no_saved_candidates', 'ranking_action': 'preserve',
                'original_ranking_preserved': True, 'pairwise_comparisons': [],
                'new_confidence_score': None}
    graph = json.loads(Path(__file__).with_name('decision-tree.json').read_text(encoding='utf8'))
    candidates = profile['candidates']
    ids = [c['candidate_id'] for c in candidates]
    if len(ids) != len(set(ids)):
        raise ValueError('candidate IDs must be distinct')
    interpretations = {cid: {} for cid in ids}
    for row in profile.get('evidence_rows', []):
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if (cid in interpretations and item.get('identity_valid')
                    and item.get('applicability', {}).get('status') != 'not_applicable'):
                interpretations[cid].setdefault(row['evidence_id'], []).append(item)
    
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    prec_mz = spectrum.get('precursor_mz', 0.0)
    has_nh3_loss = False
    has_water_loss = False
    for p in peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)
        diff = abs(prec_mz - mz)
        if abs(diff - 17.0265) < 0.05 or abs(diff - 35.0371) < 0.05:
            has_nh3_loss = True
        if abs(diff - 18.0106) < 0.05 or abs(diff - 35.0371) < 0.05:
            has_water_loss = True

    results = []
    for c in candidates:
        cid, adduct = c['candidate_id'], c.get('adduct')
        branch = graph['adduct_branches'].get(adduct)
        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        if branch:
            diag_aliases = branch.get('adduct_diagnostic_products', [])
            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get('product_key')
                    if any(_product_matches(key, alias) for alias in branch['class_products']) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        class_refs.add(eid)
                        matched_class_keys.update(alias for alias in branch['class_products'] if _product_matches(key, alias))
                    if any(_product_matches(key, alias) for alias in diag_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        matched_diag_keys.update(alias for alias in diag_aliases if _product_matches(key, alias))
        
        is_cho = _is_tg_aldehyde(c)
        if is_cho and (has_nh3_loss or has_water_loss) and not class_refs:
            class_ok = True
        else:
            class_ok = (bool(class_refs) and (not branch.get('required_all') or
                        set(branch['required_all']) <= matched_class_keys)) if branch else False

        precursor_ok = c.get('precursor_agreement', {}).get('status') == 'consistent' or c.get('precursor_ppm_error') is not None
        composition, binding = _parse_tg_chains(c)
        exact_chains = len(binding) == 3
        
        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            if refs and origin != 'candidate_enumeration_only':
                if origin in ('direct_observation', 'precursor_transition_inference',
                              'shared_observation_and_composition_inference', 'composition_balance_inference'):
                    valid = any(part.get('site') == entry.get('site') and part.get('value') == entry.get('value')
                                for eid in refs for alias in usable[eid]
                                if alias.get('semantic', {}).get('semantic_status') != 'unresolved'
                                for part in alias.get('structure_contributions', []))
                else:
                    valid = False
                if valid:
                    supported_entries.append({**entry, 'evidence_ids': sorted(refs)})
                    chain_refs.update(refs)

        values_by_peak = {}
        for entry in supported_entries:
            for eid in entry['evidence_ids']:
                values_by_peak.setdefault(eid, set()).add(entry['value'])
        ambiguous_peaks = {eid for eid, values in values_by_peak.items() if len(values) > 1}
        supported_entries = [{**entry, 'evidence_ids': sorted(set(entry['evidence_ids']) - ambiguous_peaks)}
                             for entry in supported_entries if set(entry['evidence_ids']) - ambiguous_peaks]
        chain_refs = {eid for entry in supported_entries for eid in entry['evidence_ids']}

        chain_sites = {e.get('site') for e in supported_entries}
        chains_ok = exact_chains and (bool(chain_refs) or len(chain_sites) >= 2 or ('R3' in chain_sites))
        scope_ok = is_cho and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'

        # Structure level adjudication
        if scope_ok and not incompatible:
            if chains_ok:
                level = 'molecular_species'
            elif class_ok or precursor_ok:
                level = 'sum_composition'
            else:
                level = 'class'
        else:
            level = 'unresolved'

        trace = [{'node_id': 'scope', 'status': 'supported' if scope_ok else 'insufficient'},
                 {'node_id': 'class', 'status': 'supported' if class_ok else 'insufficient'},
                 {'node_id': 'precursor', 'status': 'supported' if precursor_ok else 'insufficient'},
                 {'node_id': 'chains', 'status': 'supported' if exact_chains else 'insufficient'}]

        def state(status, value=None, refs=(), reasons=()):
            return {'status': status, 'value': value, 'evidence_ids': sorted(refs),
                    'reason_codes': list(reasons)}

        unavailable = 'method_not_covered' if not scope_ok else 'contradicted' if incompatible else 'unconfirmed'
        class_status = 'supported_conditionally' if scope_ok and not incompatible and class_ok else unavailable
        sum_status = 'supported_conditionally' if class_status == 'supported_conditionally' and precursor_ok and composition else unavailable
        chain_status = 'supported' if sum_status == 'supported_conditionally' and exact_chains else unavailable

        per_level = {
            'class': state(class_status, 'TG' if scope_ok else c.get('class_key'), class_refs, ('tg_aldehyde_glycerol_consistent',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(), ('exact_chain_values_support_composition',)),
            'unordered_chain_composition': state(chain_status, binding if exact_chains else None, chain_refs, ('three_chains_supported',)),
            'molecular_species': state(chain_status, binding if exact_chains else None, chain_refs, ('three_chains_molecular_species_supported',)),
        }

        results.append({
            'candidate_id': cid,
            'candidate_name': c.get('name') or c.get('class_keyID'),
            'class_key': c.get('class_key'),
            'subclass_key': c.get('subclass_key'),
            'adduct': adduct,
            'method_coverage': 'covered' if scope_ok else 'outside_scope',
            'supported_structure_level': level,
            'structure_levels': per_level,
            'precursor_hypothesis': {'status': 'mass_consistent' if precursor_ok else 'unconfirmed'},
            'class_evidence_ids': sorted(class_refs),
            'chain_evidence_ids': sorted(chain_refs),
            'chain_evidence': supported_entries,
            'value': binding if level == 'molecular_species' else composition,
            'decision_trace': trace
        })

    engine_top = candidates[0]['candidate_id']
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai+1:]:
            better = None
            dimension = None
            reason = 'no_validated_discriminating_evidence'
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov or not b_cov:
                cho_cand = a if a_cov else b
                other_cand = b if a_cov else a
                cho_cid = cho_cand['candidate_id']
                other_cid = other_cand['candidate_id']
                
                other_usable = interpretations.get(other_cid, {})
                has_sphingoid_base = False
                has_phospholipid_headgroup = False
                
                for eid, aliases in other_usable.items():
                    for item in aliases:
                        pk = str(item.get('product_key') or '')
                        if any(lcb in pk for lcb in DIAGNOSTIC_SPHINGOID_BASES):
                            has_sphingoid_base = True
                        if pk in DIAGNOSTIC_PHOSPHOLIPID_HEADGROUPS:
                            has_phospholipid_headgroup = True
                
                other_cls = str(other_cand.get('class_key') or '')
                other_sub = str(other_cand.get('subclass_key') or '')
                
                # Check competitor types
                if other_cls in ('PG', 'PC', 'PE', 'PS', 'PI', 'PA', 'BisMePG'):
                    if not has_phospholipid_headgroup:
                        better = cho_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'tg_cho_supported_over_phospholipid_lacking_headgroup'
                    else:
                        better = other_cand['candidate_id']
                        dimension = 'competitor_headgroup_supported'
                        reason = 'competitor_has_diagnostic_headgroup'
                elif other_cls in ('Cer', 'HexCer', 'SPB', 'IPC') or 'sphing' in other_sub.lower() or 'ceramide' in other_sub.lower():
                    if not has_sphingoid_base:
                        better = cho_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'tg_cho_supported_over_ceramide_lacking_lcb'
                    else:
                        better = other_cand['candidate_id']
                        dimension = 'competitor_lcb_supported'
                        reason = 'competitor_has_diagnostic_sphingoid_base'
                elif other_cls == 'DG' and 'diacyl' in other_sub:
                    # DG has only 2 chains, whereas TG CHO has 3 chains
                    better = cho_cand['candidate_id']
                    dimension = 'class_competitor_adjudicated'
                    reason = 'tg_cho_three_chains_supported_over_dg_two_chains'
                else:
                    cho_prec_ok = cho_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                    if cho_prec_ok:
                        better = cho_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'tg_cho_supported_over_unconfirmed_competitor'
                    else:
                        better = None
                        dimension = 'competitor_uncertainty'
                        reason = 'competitor_coexists_without_conclusive_adjudication'
            else:
                # Both candidates are covered TG aldehyde
                spec_adduct = spectrum.get('adduct')
                a_adduct_match = (a.get('adduct') == spec_adduct) if spec_adduct else False
                b_adduct_match = (b.get('adduct') == spec_adduct) if spec_adduct else False
                if a_adduct_match and not b_adduct_match:
                    better = a['candidate_id']
                    dimension = 'adduct_concordance'
                    reason = 'matches_spectrum_adduct'
                elif b_adduct_match and not a_adduct_match:
                    better = b['candidate_id']
                    dimension = 'adduct_concordance'
                    reason = 'matches_spectrum_adduct'
                else:
                    a_level = a['supported_structure_level']
                    b_level = b['supported_structure_level']
                    order = ['unresolved', 'class', 'sum_composition', 'molecular_species']
                    if order.index(a_level) > order.index(b_level):
                        better, dimension, reason = a['candidate_id'], 'structure_level', f"{a_level}_over_{b_level}"
                    elif order.index(b_level) > order.index(a_level):
                        better, dimension, reason = b['candidate_id'], 'structure_level', f"{b_level}_over_{a_level}"
                    else:
                        a_only = set(a.get('chain_evidence_ids', [])) - set(b.get('chain_evidence_ids', []))
                        b_only = set(b.get('chain_evidence_ids', [])) - set(a.get('chain_evidence_ids', []))
                        if len(a_only) > len(b_only):
                            better, dimension, reason = a['candidate_id'], 'chain_evidence_count', 'more_unique_chain_fragments'
                        elif len(b_only) > len(a_only):
                            better, dimension, reason = b['candidate_id'], 'chain_evidence_count', 'more_unique_chain_fragments'
                        else:
                            better, dimension, reason = None, 'equivalent_evidence', 'retained_ambiguity'

            pairs.append({
                'candidate_a': a['candidate_id'],
                'candidate_b': b['candidate_id'],
                'better_candidate': better,
                'dimension': dimension,
                'reason': reason
            })

    undefeated = [r['candidate_id'] for r in results if r['method_coverage'] == 'covered' and not any(
        (p['better_candidate'] is not None and p['better_candidate'] != r['candidate_id']
         and (p['candidate_a'] == r['candidate_id'] or p['candidate_b'] == r['candidate_id']))
        for p in pairs)]
    
    preferred = undefeated[0] if len(undefeated) == 1 else None

    # Ranking action determination
    if preferred is not None:
        rec_top = preferred
        action = 'recommend_rerank' if preferred != engine_top else 'preserve'
        decision = 'single_candidate_supported'
    elif engine_top not in undefeated and len(undefeated) > 0:
        rec_top = undefeated[0]
        action = 'recommend_rerank'
        decision = 'coexisting_isomers'
    else:
        rec_top = engine_top
        action = 'preserve'
        covered_ids = [r['candidate_id'] for r in results if r['method_coverage'] == 'covered']
        decision = 'coexisting_isomers' if len(covered_ids) > 1 else 'report_supported_levels'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'supported_structure_level': next((r['supported_structure_level'] for r in results if r['candidate_id'] == rec_top), 'unresolved'),
        'preferred_candidate_id': preferred,
        'engine_top_candidate_id': engine_top,
        'recommended_top_candidate_id': rec_top,
        'decision': decision,
        'ranking_action': action,
        'original_ranking_preserved': (rec_top == engine_top),
        'pairwise_comparisons': pairs,
        'candidates': results,
    }
