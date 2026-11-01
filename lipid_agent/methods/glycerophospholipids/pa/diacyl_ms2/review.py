"""Executable PA decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'pa_diacyl_ms2'
METHOD_VERSION = '1.0.0'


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


def _is_pa(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (candidate.get('class_key') == 'PA' and subclass in ('diacyl', 'alkyl-acyl', 'alkenyl-acyl', 'carboxylic', 'aldehyde', 'dialkyl')
            and not any(modifications.values()))


def evaluate_pa_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('PA review requires a saved candidate profile')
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
        scope_ok = _is_pa(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': _is_pa(c) and branch is not None and c.get('applicability', {}).get('status') != 'not_applicable',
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
            raise ValueError('invalid cyclic PA decision graph')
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
            'class': state(class_status, 'PA' if scope_ok else c.get('class_key'), class_refs,
                           ('shared_headgroup_does_not_establish_class_uniqueness',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(),
                                     ('exact_chain_values_support_composition',)),
            'unordered_chain_composition': state(chain_status, binding if chains_ok else None, chain_refs,
                                                  ('unordered_chains_supported',)),
            'molecular_species': state(chain_status, binding if chains_ok else None, chain_refs,
                                        ('unordered_chains_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_supported_by_pa_diacyl_method',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_pa_diacyl_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_pa_diacyl_method',))
        }
        all_refs = class_refs | chain_refs
        all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}
        coelution_status = ('closed_loop_verified' if chains_ok and all(
            eid in all_peaks and all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'unresolved_shared_signals' if any(
            eid in all_peaks and not all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'not_assessed')
        # Charge state consistency check against spectrum
        spec = profile.get('spectrum', {})
        spec_charge = spec.get('charge')
        spec_adduct = spec.get('adduct')
        charge_contradicted = False
        if spec_adduct == '-H' or spec_charge == -1:
            if adduct in ('-2H', '+H', '+Na', '+NH4'):
                charge_contradicted = True

        results.append({'candidate_id': cid, 'name': c.get('name'), 'class_key': c.get('class_key'),
                        'adduct_hypothesis': adduct, 'adduct_diagnostic_keys': sorted(matched_diag_keys),
                        'supported_structure_level': level, 'structure_levels': per_level,
                        'coelution_assessment': {'status': coelution_status},
                        'method_coverage': 'covered' if scope_ok else 'not_covered',
                        'charge_contradicted': charge_contradicted,
                        'has_chain_support': bool(chain_refs),
                        'candidate_retained': True,
                        'precursor_hypothesis': state('mass_consistent' if precursor_ok else c.get('precursor_agreement', {}).get('status', 'not_verified'), composition),
                        'class_evidence_ids': sorted(class_refs),
                        'chain_evidence_ids': sorted(chain_refs), 'chain_evidence': supported_entries,
                        'value': c.get('structure_support', {}).get('chain_composition' if level == 'molecular_species'
                                  else 'sum_composition', {}).get('value'), 'decision_trace': trace})
    peak_sets = {cid: set(interpretations[cid]) for cid in ids}
    exclusives = {cid: sorted(set(row['chain_evidence_ids']) - set().union(
        *(peak_sets[other] for other in ids if other != cid))) for cid, row in zip(ids, results)}
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai+1:]:
            reason = 'no_validated_discriminating_evidence'
            dimension = 'unresolved'
            better = None
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov and not b_cov:
                better = None
                reason = 'neither_candidate_covered_by_pa_method'
            elif not a_cov or not b_cov:
                pa_cand = a if a_cov else b
                other_cand = b if a_cov else a
                pa_class_ok = pa_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                pa_prec_ok = pa_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                pa_coelution = pa_cand['coelution_assessment']['status']
                pa_chain_ok = pa_cand.get('has_chain_support', False)
                other_class = other_cand.get('class_key', '')
                other_contradicted = other_cand.get('charge_contradicted', False)
                is_neutral_or_non_pa = other_class != 'PA'
                if other_contradicted and (pa_class_ok or pa_chain_ok) and pa_prec_ok:
                    better = pa_cand['candidate_id']
                    reason = 'competitor_charge_state_contradicted_by_experiment'
                    dimension = 'precursor_charge_consistency'
                elif pa_class_ok and pa_prec_ok and pa_coelution == 'closed_loop_verified':
                    better = pa_cand['candidate_id']
                    reason = 'pa_closed_loop_evidence_superior_to_competitor'
                    dimension = 'class_and_chain_closed_loop'
                elif pa_class_ok and pa_prec_ok and is_neutral_or_non_pa:
                    better = pa_cand['candidate_id']
                    reason = 'pa_headgroup_diagnostic_superior_to_competitor'
                    dimension = 'class_level_discrimination'
                elif pa_chain_ok and pa_prec_ok and is_neutral_or_non_pa:
                    better = pa_cand['candidate_id']
                    reason = 'pa_chain_evidence_superior_to_uncovered_competitor'
                    dimension = 'chain_level_discrimination'
                elif pa_class_ok and pa_prec_ok:
                    better = None
                    reason = 'headgroup_present_but_coelution_unresolved_versus_competitor'
                else:
                    better = None
                    reason = 'competitor_method_not_covered'
            elif a['adduct_hypothesis'] != b['adduct_hypothesis']:
                a_chain_ok = a['structure_levels']['unordered_chain_composition']['status'] == 'supported'
                b_chain_ok = b['structure_levels']['unordered_chain_composition']['status'] == 'supported'
                if a_chain_ok and not b_chain_ok:
                    better = a['candidate_id']
                    reason = 'adduct_with_verified_chain_support_preferred'
                    dimension = 'unordered_chain_composition'
                elif b_chain_ok and not a_chain_ok:
                    better = b['candidate_id']
                    reason = 'adduct_with_verified_chain_support_preferred'
                    dimension = 'unordered_chain_composition'
                else:
                    a_add = a['adduct_hypothesis']
                    b_add = b['adduct_hypothesis']
                    a_diag = set(a.get('adduct_diagnostic_keys', []))
                    b_diag = set(b.get('adduct_diagnostic_keys', []))
                    if (a_add == '+Na' and b_add in ('+H', '+NH4')) or (b_add == '+Na' and a_add in ('+H', '+NH4')):
                        na_cand = a if a_add == '+Na' else b
                        other_cand = b if a_add == '+Na' else a
                        na_diag = set(na_cand.get('adduct_diagnostic_keys', []))
                        other_diag = set(other_cand.get('adduct_diagnostic_keys', []))
                        has_na = bool(na_diag & {'(PA)+Na', 'NL[NAH2PO4]'})
                        has_other_nl = bool(other_diag & {'NL[NH4+H2PO4]', 'M-H3PO4'})
                        if has_na and has_other_nl:
                            better = None
                            reason = 'coeluting_isobaric_adducts_unresolved_without_separation'
                            dimension = 'adduct_hypothesis'
                        elif has_na and not has_other_nl:
                            better = na_cand['candidate_id']
                            reason = 'adduct_specific_diagnostic_evidence_superior'
                            dimension = 'adduct_hypothesis'
                        else:
                            better = None
                            reason = 'isobaric_adducts_unresolved_without_diagnostic_evidence'
                            dimension = 'adduct_hypothesis'
                    elif (a_add == '+NH4' and b_add == '+H') or (a_add == '+H' and b_add == '+NH4'):
                        nh4_cand = a if a_add == '+NH4' else b
                        h_cand = b if a_add == '+NH4' else a
                        nh4_diag = set(nh4_cand.get('adduct_diagnostic_keys', []))
                        if 'NL[NH4+H2PO4]' in nh4_diag:
                            better = nh4_cand['candidate_id']
                            reason = 'adduct_specific_diagnostic_evidence_superior'
                            dimension = 'adduct_hypothesis'
                        else:
                            better = None
                            reason = 'isobaric_adducts_unresolved_without_diagnostic_evidence'
                            dimension = 'adduct_hypothesis'
                    elif a_diag and not b_diag:
                        better = a['candidate_id']
                        reason = 'adduct_specific_diagnostic_evidence_superior'
                        dimension = 'adduct_hypothesis'
                    elif b_diag and not a_diag:
                        better = b['candidate_id']
                        reason = 'adduct_specific_diagnostic_evidence_superior'
                        dimension = 'adduct_hypothesis'
                    else:
                        better = None
                        reason = 'adduct_hypotheses_unresolved_without_diagnostic_evidence'
                        dimension = 'adduct_hypothesis'
            else:
                lev = ['unresolved', 'class', 'sum_composition', 'molecular_species']
                ai_lev = lev.index(a['supported_structure_level'])
                bi_lev = lev.index(b['supported_structure_level'])
                if ai_lev > bi_lev:
                    better = a['candidate_id']
                    reason = 'higher_supported_structure_level'
                    dimension = 'supported_structure_level'
                elif bi_lev > ai_lev:
                    better = b['candidate_id']
                    reason = 'higher_supported_structure_level'
                    dimension = 'supported_structure_level'
                else:
                    a_dir = len([e for e in a['chain_evidence'] if e.get('origin') == 'direct_observation'])
                    b_dir = len([e for e in b['chain_evidence'] if e.get('origin') == 'direct_observation'])
                    if a_dir > b_dir:
                        better = a['candidate_id']
                        reason = 'direct_observation_chain_evidence_superior'
                        dimension = 'unordered_chain_composition'
                    elif b_dir > a_dir:
                        better = b['candidate_id']
                        reason = 'direct_observation_chain_evidence_superior'
                        dimension = 'unordered_chain_composition'
                    elif exclusives[a['candidate_id']] and not exclusives[b['candidate_id']]:
                        better = a['candidate_id']
                        reason = 'candidate_has_exclusive_chain_evidence'
                        dimension = 'unordered_chain_composition'
                    elif exclusives[b['candidate_id']] and not exclusives[a['candidate_id']]:
                        better = b['candidate_id']
                        reason = 'candidate_has_exclusive_chain_evidence'
                        dimension = 'unordered_chain_composition'
                    elif a['chain_evidence_ids'] and not b['chain_evidence_ids']:
                        better = a['candidate_id']
                        reason = 'candidate_has_chain_evidence_competitor_has_none'
                        dimension = 'unordered_chain_composition'
                    elif b['chain_evidence_ids'] and not a['chain_evidence_ids']:
                        better = b['candidate_id']
                        reason = 'candidate_has_chain_evidence_competitor_has_none'
                        dimension = 'unordered_chain_composition'
                    else:
                        better = None
                        reason = 'chains_unresolved_without_orthogonal_evidence'
                        dimension = 'unordered_chain_composition'
            pairs.append({'candidate_a_id': a['candidate_id'], 'candidate_b_id': b['candidate_id'],
                          'preferred_candidate_id': better, 'reason_code': reason, 'dimension': dimension})

    engine_top = candidates[0]['candidate_id']
    undefeated = [cid for cid in ids if not any(
        p['preferred_candidate_id'] and p['preferred_candidate_id'] != cid
        and cid in (p['candidate_a_id'], p['candidate_b_id']) for p in pairs
    )]
    wins = {cid: sum(1 for p in pairs if p['preferred_candidate_id'] == cid) for cid in ids}
    max_wins = max(wins.values()) if wins else 0
    top_winners = [cid for cid in undefeated if wins[cid] == max_wins] if max_wins > 0 else []
    preferred = top_winners[0] if top_winners else None
    levels = ['unresolved', 'class', 'sum_composition', 'molecular_species']
    highest = max((r['supported_structure_level'] for r in results), key=levels.index)
    if not any(_is_pa(c) for c in candidates):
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
        status = 'retain_ambiguity' if len(candidates)>1 else 'bounded_single_candidate_review'
        ranking_action = 'preserve'
        decision = 'report_supported_levels'

    covered = [r for r in results if r['method_coverage'] == 'covered']
    coelution_details = None
    h_cands = [r for r in covered if r['adduct_hypothesis'] in ('+H', '+NH4')]
    na_cands = [r for r in covered if r['adduct_hypothesis'] == '+Na']
    if h_cands and na_cands:
        h_has_nl = any('NL[NH4+H2PO4]' in set(r.get('adduct_diagnostic_keys', [])) or 'M-H3PO4' in set(r.get('adduct_diagnostic_keys', [])) for r in h_cands)
        na_has_diag = any('(PA)+Na' in set(r.get('adduct_diagnostic_keys', [])) or 'NL[NAH2PO4]' in set(r.get('adduct_diagnostic_keys', [])) for r in na_cands)
        if h_has_nl and na_has_diag:
            primary_cand = next((r for r in results if r['candidate_id'] == (preferred or engine_top)), results[0])
            companion = h_cands[0] if primary_cand['adduct_hypothesis'] == '+Na' else na_cands[0]
            coelution_details = {
                'detected': True,
                'coelution_type': 'dual_adduct_cofragmentation',
                'primary_candidate_id': primary_cand['candidate_id'],
                'primary_candidate_name': primary_cand['name'],
                'primary_adduct': primary_cand['adduct_hypothesis'],
                'coeluting_candidate_id': companion['candidate_id'],
                'coeluting_candidate_name': companion['name'],
                'coeluting_adduct': companion['adduct_hypothesis'],
                'diagnostic_signals': ['(PA)+Na / NL[NAH2PO4]', 'NL[NH4+H2PO4] / M-H3PO4']
            }
            for r in results:
                if r['candidate_id'] in (primary_cand['candidate_id'], companion['candidate_id']):
                    r['coelution_assessment'] = {
                        'status': 'suspected_dual_adduct_cofragmentation',
                        'coeluting_with': companion['name'] if r['candidate_id'] == primary_cand['candidate_id'] else primary_cand['name']
                    }

    limits = ['PA一致性是候选条件下的支持；共享磷酸头基不证明类别唯一', '不报告sn、双键位置或几何',
              '没有匹配不自动排除候选', '未审查候选池外结构']
    if coelution_details:
        limits.append('检测到+Na与+NH4/质子化加合物离子共洗脱嵌合碎裂，已标记共洗脱伴生形态')

    return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION, 'scope': profile.get('scope'),
            'review_scope': 'selected_saved_candidates', 'status': status, 'candidates': results,
            'supported_structure_level': highest, 'preferred_candidate_id': preferred,
            'recommended_top_candidate_id': preferred or engine_top,
            'decision': decision, 'ranking_action': ranking_action,
            'pairwise_comparisons': pairs,
            'engine_top_candidate_id': engine_top,
            'original_ranking_preserved': ranking_action == 'preserve', 'exclusive_chain_evidence_ids': exclusives,
            'shared_chain_evidence_ids': sorted(set.intersection(*(set(r['chain_evidence_ids']) for r in results))),
            'decision_trace': [dict(candidate_id=r['candidate_id'], **n) for r in results for n in r['decision_trace']],
            'reasons': ['selected_candidates_include_non_pa_competitors'] if any(not _is_pa(c) for c in candidates) else [],
            'class_selectivity_established': bool(preferred and any(r['candidate_id'] == preferred and r['method_coverage'] == 'covered' for r in results)),
            'unique_structure_confirmed': False,
            'coelution_details': coelution_details,
            'claim_limits': limits, 'new_confidence_score': None}
