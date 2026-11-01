"""Executable DG decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dg_diacyl_ms2'
METHOD_VERSION = '1.0.0'

DIAGNOSTIC_HEADGROUPS = {
    'Phosphocholine', 'Choline', 'Choline_phosphate', 'PC_headgroup',
    'C5H15NO4P', 'C5H14NO4P', 'C5H13NO',
    'NL[141]', 'NL[C2H8NO4P]', 'PE_headgroup',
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
    return normalized == a_unbracket


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_dg(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (candidate.get('class_key') == 'DG' and subclass in ('diacyl', 'alkyl-acyl', 'alkenyl-acyl', 'carboxylic', 'aldehyde', 'dialkyl')
            and not any(modifications.values()))


def _is_pseudo_isobaric_pair(cand_a: dict, cand_b: dict) -> bool:
    """Detect if two DG candidates differ by adduct (+Na vs +H) with close precursor mass."""
    adduct_a = cand_a.get('adduct_hypothesis') or cand_a.get('adduct')
    adduct_b = cand_b.get('adduct_hypothesis') or cand_b.get('adduct')
    pair = set([adduct_a, adduct_b])
    return pair == set(['+Na', '+H'])


def _detect_adduct_signatures(profile: dict) -> dict:
    """Analyze MS2 spectrum for characteristic adduct signatures in DG."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    precursor_mz = spectrum.get('precursor_mz', 0.0)
    
    has_water_loss = False
    has_ammonia_loss = False
    has_sodium_loss = False
    
    if precursor_mz > 0 and peaks:
        for p in peaks:
            mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)
            diff = precursor_mz - mz
            if abs(diff - 18.0106) < 0.05:
                has_water_loss = True
            elif abs(diff - 17.0265) < 0.05:
                has_ammonia_loss = True
            elif abs(diff - 21.9819) < 0.05:
                has_sodium_loss = True
                
    return {
        'has_water_loss': has_water_loss,
        'has_ammonia_loss': has_ammonia_loss,
        'has_sodium_loss': has_sodium_loss
    }


def evaluate_dg_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('DG review requires a saved candidate profile')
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
        class_ok = (bool(class_refs) and (not branch.get('required_all') or
                    set(branch['required_all']) <= matched_class_keys)) if branch else False
        precursor_ok = c.get('precursor_agreement', {}).get('status') == 'consistent'
        binding = c.get('chain_bindings') or {}
        exact_chains = len(binding) == 2 and all(re.fullmatch(r'\d+:\d+', str(v)) for v in binding.values())
        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            if refs and origin != 'candidate_enumeration_only':
                if origin == 'composition_balance_inference':
                    continue
                elif origin in ('direct_observation', 'precursor_transition_inference',
                                'shared_observation_and_composition_inference'):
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
        
        # Composition balance inference: if 1 chain observed and precursor is consistent, 2nd chain can be inferred
        for entry in c.get('chain_evidence') or []:
            if entry.get('origin') != 'composition_balance_inference':
                continue
            dependencies = set(entry.get('dependency_sites') or [])
            observed = {e['site']: e for e in supported_entries if e.get('origin') != 'composition_balance_inference'}
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            if (precursor_ok and dependencies and entry.get('site') not in dependencies
                    and dependencies <= observed.keys() and refs
                    and all(refs & set(observed[s]['evidence_ids']) for s in dependencies)):
                supported_entries.append({**entry, 'evidence_ids': sorted(refs)})
                chain_refs.update(refs)
                
        chain_sites = {e.get('site') for e in supported_entries}
        chains_ok = exact_chains and chain_sites == set(binding) and all(
            e.get('value') == binding.get(e.get('site')) for e in supported_entries)
        scope_ok = _is_dg(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': _is_dg(c) and branch is not None and c.get('applicability', {}).get('status') != 'not_applicable',
                      'precursor': precursor_ok, 'class': class_ok, 'chains': chains_ok}
        nodes = {n['id']: n for n in graph['nodes']}
        current, trace = graph['start'], []
        for _ in range(len(nodes)+1):
            node = nodes[current]
            if 'result' in node:
                level = node['result']
                break
            passed = conditions[node['check']]
            trace.append({'node_id': current, 'status': 'supported' if passed else 'insufficient',
                          'evidence_ids': sorted(class_refs if node['check'] == 'class' else
                                                 chain_refs if node['check'] == 'chains' else [])})
            current = node['pass'] if passed else node['fail']
        else:
            raise ValueError('invalid cyclic DG decision graph')
        if incompatible:
            level = 'unresolved'
        composition = ({'carbon': sum(int(v.split(':')[0]) for v in binding.values()),
                        'double_bonds': sum(int(v.split(':')[1]) for v in binding.values())}
                       if exact_chains else None)
        def state(status, value=None, refs=(), reasons=()):
            return {'status': status, 'value': value, 'evidence_ids': sorted(refs),
                    'reason_codes': list(reasons)}
        unavailable = 'method_not_covered' if not scope_ok else 'contradicted' if incompatible else 'unconfirmed'
        class_status = 'supported_conditionally' if scope_ok and not incompatible and class_ok else unavailable
        sum_status = ('supported_conditionally' if class_status == 'supported_conditionally' and precursor_ok and composition
                      else 'contradicted' if scope_ok and (incompatible or c.get('precursor_agreement', {}).get('status') == 'contradicted')
                      else unavailable)
        chain_status = ('supported' if sum_status == 'supported_conditionally' and chains_ok
                        else 'partial' if scope_ok and not incompatible and supported_entries
                        else unavailable)
        per_level = {
            'class': state(class_status, 'DG' if scope_ok else c.get('class_key'), class_refs,
                           ('shared_neutral_loss_does_not_establish_class_uniqueness',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(),
                                     ('exact_chain_values_support_composition',)),
            'unordered_chain_composition': state(chain_status, binding if chains_ok else None, chain_refs,
                                                  ('unordered_chains_supported',)),
            'molecular_species': state(chain_status, binding if chains_ok else None, chain_refs,
                                       ('unordered_chains_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_supported_by_dg_diacyl_method',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_dg_diacyl_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_dg_diacyl_method',))
        }
        all_refs = class_refs | chain_refs
        all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}
        coelution_status = ('closed_loop_verified' if chains_ok and all(
            eid in all_peaks and all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'unresolved_shared_signals' if any(
            eid in all_peaks and not all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'not_assessed')
        results.append({'candidate_id': cid, 'name': c.get('name'), 'class_key': c.get('class_key'),
                        'rank': c.get('rank', 99),
                        'adduct_hypothesis': adduct, 'adduct_diagnostic_keys': sorted(matched_diag_keys),
                        'supported_structure_level': level, 'structure_levels': per_level,
                        'coelution_assessment': {'status': coelution_status},
                        'method_coverage': 'covered' if scope_ok else 'not_covered',
                        'candidate_retained': True,
                        'precursor_hypothesis': state('mass_consistent' if precursor_ok else c.get('precursor_agreement', {}).get('status', 'not_verified'), composition),
                        'class_evidence_ids': sorted(class_refs),
                        'chain_evidence_ids': sorted(chain_refs), 'chain_evidence': supported_entries,
                        'value': c.get('structure_support', {}).get('chain_composition' if level == 'molecular_species'
                                  else 'sum_composition', {}).get('value'), 'decision_trace': trace})
    peak_sets = {cid: set(interpretations[cid]) for cid in ids}
    exclusives = {cid: sorted(set(row['chain_evidence_ids']) - set().union(
        *(peak_sets[other] for other in ids if other != cid))) for cid, row in zip(ids, results)}
    adduct_sigs = _detect_adduct_signatures(profile)
    engine_top = candidates[0]['candidate_id']
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai+1:]:
            reason = 'no_validated_discriminating_evidence'
            better = None
            dimension = None
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov or not b_cov:
                dg_cand = a if a_cov else b
                other_cand = b if a_cov else a
                dg_class_ok = dg_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                dg_prec_ok = dg_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                
                other_cid = other_cand['candidate_id']
                other_usable = interpretations.get(other_cid, {})
                has_phospholipid_headgroup = False
                for eid, aliases in other_usable.items():
                    for item in aliases:
                        pk = str(item.get('product_key') or '')
                        if pk in DIAGNOSTIC_HEADGROUPS:
                            has_phospholipid_headgroup = True
                            break
                    if has_phospholipid_headgroup:
                        break
                
                other_cls = other_cand.get('class_key', '')
                if has_phospholipid_headgroup and not dg_cand['chain_evidence_ids']:
                    better = other_cand['candidate_id']
                    dimension = 'competitor_phospholipid_headgroup_supported'
                    reason = 'competitor_has_diagnostic_phospholipid_headgroup'
                elif other_cls == 'TG':
                    # Competitor is TG (Triacylglycerol)
                    # TG requires 3 fatty acyl chains; in DG spectra, spurious TG candidates lack verified 3-chain coverage
                    if (dg_class_ok or dg_prec_ok) and dg_cand['chain_evidence_ids']:
                        better = dg_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'dg_supported_with_dag_fragments_over_competitor'
                    elif dg_class_ok and dg_prec_ok:
                        better = dg_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'dg_precursor_and_class_consistent_over_tg'
                    else:
                        better = None
                        dimension = 'competitor_uncertainty'
                        reason = 'competitor_coexists_without_conclusive_adjudication'
                elif other_cls in ('LPG', 'PG', 'PC', 'PE', 'PS', 'HexCer', 'PEth', 'Cer', 'OxFA') and not has_phospholipid_headgroup:
                    if dg_class_ok or dg_prec_ok:
                        better = dg_cand['candidate_id']
                        dimension = 'competitor_disqualified_no_headgroup'
                        reason = 'dg_preferred_over_unverified_competitor'
                    else:
                        better = None
                        dimension = 'competitor_uncertainty'
                        reason = 'competitor_coexists_without_conclusive_adjudication'
                elif dg_class_ok and dg_prec_ok and dg_cand['chain_evidence_ids'] and not has_phospholipid_headgroup:
                    better = dg_cand['candidate_id']
                    dimension = 'class_competitor_adjudicated'
                    reason = 'dg_supported_with_dag_fragments_over_competitor'
                else:
                    better = None
                    dimension = 'competitor_uncertainty'
                    reason = 'competitor_coexists_without_conclusive_adjudication'
            else:
                # Both candidates are DG
                if _is_pseudo_isobaric_pair(a, b):
                    cand_na = a if a.get('adduct_hypothesis') == '+Na' else b
                    cand_h = b if a.get('adduct_hypothesis') == '+Na' else a
                    if adduct_sigs['has_sodium_loss']:
                        better = cand_na['candidate_id']
                        dimension = 'adduct_signature_adjudicated'
                        reason = 'sodium_adduct_signature_confirmed'
                    elif adduct_sigs['has_water_loss']:
                        better = cand_h['candidate_id']
                        dimension = 'adduct_signature_adjudicated'
                        reason = 'precursor_water_loss_confirmed'
                    else:
                        na_dag = len(set(cand_na['chain_evidence_ids']))
                        h_dag = len(set(cand_h['chain_evidence_ids']))
                        if na_dag >= h_dag + 2:
                            better = cand_na['candidate_id']
                            dimension = 'exclusive_chain_evidence'
                            reason = 'more_exclusive_dag_peaks'
                        elif h_dag >= na_dag + 2:
                            better = cand_h['candidate_id']
                            dimension = 'exclusive_chain_evidence'
                            reason = 'more_exclusive_dag_peaks'
                        else:
                            better = None
                            dimension = 'equivalent_evidence'
                            reason = 'retained_ambiguity'
                else:
                    a_level = a['supported_structure_level']
                    b_level = b['supported_structure_level']
                    order = ['unresolved', 'class', 'sum_composition', 'molecular_species']
                    if order.index(a_level) > order.index(b_level):
                        better, dimension, reason = a['candidate_id'], 'structure_level', f"{a_level}_over_{b_level}"
                    elif order.index(b_level) > order.index(a_level):
                        better, dimension, reason = b['candidate_id'], 'structure_level', f"{b_level}_over_{a_level}"
                    else:
                        a_only = set(a['chain_evidence_ids']) - set(b['chain_evidence_ids'])
                        b_only = set(b['chain_evidence_ids']) - set(a['chain_evidence_ids'])
                        a_inten = sum(all_peaks[eid].get('intensity', 0.0) for eid in a_only if eid in all_peaks)
                        b_inten = sum(all_peaks[eid].get('intensity', 0.0) for eid in b_only if eid in all_peaks)
                        
                        if len(a_only) >= len(b_only) + 2 and a_inten > b_inten:
                            better, dimension, reason = a['candidate_id'], 'exclusive_chain_evidence', 'more_exclusive_chain_peaks'
                        elif len(b_only) >= len(a_only) + 2 and b_inten > a_inten:
                            better, dimension, reason = b['candidate_id'], 'exclusive_chain_evidence', 'more_exclusive_chain_peaks'
                        elif a_inten > b_inten * 3.0 and len(a_only) > 0:
                            better, dimension, reason = a['candidate_id'], 'exclusive_chain_intensity', 'stronger_chain_fragments'
                        elif b_inten > a_inten * 3.0 and len(b_only) > 0:
                            better, dimension, reason = b['candidate_id'], 'exclusive_chain_intensity', 'stronger_chain_fragments'
                        else:
                            better, dimension, reason = None, 'equivalent_evidence', 'retained_ambiguity'
            pairs.append({'candidate_a': a['candidate_id'], 'candidate_b': b['candidate_id'],
                          'better_candidate': better, 'dimension': dimension, 'reason': reason})
                          
    undefeated = [r['candidate_id'] for r in results if r['method_coverage'] == 'covered' and not any(
        p.get('better_candidate') and p['better_candidate'] != r['candidate_id']
        and r['candidate_id'] in (p.get('candidate_a'), p.get('candidate_b')) for p in pairs
    )]
    wins = {cid: sum(1 for p in pairs if p.get('better_candidate') == cid) for cid in ids}
    max_wins = max((wins[cid] for cid in undefeated), default=0)
    top_winners = [cid for cid in undefeated if wins[cid] == max_wins] if max_wins > 0 else []
    if engine_top in top_winners:
        preferred = engine_top
    else:
        preferred = top_winners[0] if top_winners else None

    # A challenger cannot displace engine_top unless it directly defeated engine_top head-to-head
    if preferred and preferred != engine_top:
        challenger_defeated_engine = any(
            p.get('better_candidate') == preferred
            and set([p.get('candidate_a'), p.get('candidate_b')]) == set([preferred, engine_top])
            for p in pairs
        )
        if not challenger_defeated_engine and engine_top in undefeated:
            preferred = engine_top
            
    levels = ['unresolved', 'class', 'sum_composition', 'molecular_species']
    highest = max((r['supported_structure_level'] for r in results), key=levels.index)
    
    if not any(_is_dg(c) for c in candidates):
        status = 'no_applicable_candidate'
        ranking_action = 'preserve'
        decision = 'report_supported_levels'
    elif preferred and preferred != engine_top:
        status = 'better_supported_in_saved_pool'
        ranking_action = 'recommend_rerank'
        decision = 'recommend_rerank'
    elif preferred and preferred == engine_top:
        status = 'engine_top_confirmed'
        ranking_action = 'confirm_engine_top'
        decision = 'confirm_engine_top'
    else:
        status = 'retain_ambiguity' if len(candidates) > 1 else 'bounded_review'
        ranking_action = 'preserve'
        decision = 'retain_ambiguity'
    
    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': status,
        'decision': decision,
        'ranking_action': ranking_action,
        'candidates': results,
        'supported_structure_level': highest,
        'preferred_candidate_id': preferred,
        'engine_top_candidate_id': engine_top,
        'original_ranking_preserved': ranking_action != 'recommend_rerank',
        'exclusive_chain_evidence_ids': exclusives,
        'shared_chain_evidence_ids': sorted(set.intersection(*(set(r['chain_evidence_ids']) for r in results))) if results else [],
        'pairwise_comparisons': pairs,
        'claim_limits': [
            'DG一致性是候选条件下的支持；甘油二酯中性丢失不证明立体特异性唯一',
            '不报告sn-1/sn-2立体位点、双键位置或几何构型',
            '没有匹配不自动排除候选',
            '未审查候选池外结构'
        ],
        'new_confidence_score': None
    }
