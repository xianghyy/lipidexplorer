"""Executable PC decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'pc_diacyl_ms2'
METHOD_VERSION = '4.0.0'


def _product_matches(key, alias):
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '')
    alias = str(alias or '')
    if key == alias:
        return True
    # Only metadata suffixes are aliases. A chain-loss product is chemically
    # different from its parent, and must not satisfy a parent-product check.
    normalized = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', key)
    return normalized == alias


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_pc(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (candidate.get('class_key') == 'PC' and subclass in ('diacyl', 'alkyl-acyl', 'alkenyl-acyl', 'carboxylic', 'aldehyde', 'dialkyl', 'Dlabeled FA')
            and not any(modifications.values()) and candidate.get('binding_status') != 'unresolved_historical_identity')


def evaluate_pc_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('PC review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
                'scope': profile.get('scope'), 'status': 'no_saved_candidates',
                'candidates': [], 'supported_structure_level': 'unresolved',
                'preferred_candidate_id': None, 'engine_top_candidate_id': None,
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
                    and item.get('applicability', {}).get('status') != 'not_applicable'
                    and item.get('mass_agreement', {}).get('status') != 'contradicted'
                    and (not profile.get('match_contract') or item.get('mass_agreement', {}).get('status') == 'consistent')):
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
        chain_numbers = [re.fullmatch(r'(?:[OP]-)?(\d+):(\d+)(?:CHO|COOH)?',str(v)) for v in binding.values()]
        exact_chains = len(binding) == 2 and all(chain_numbers)
        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            if refs and origin != 'candidate_enumeration_only':
                if origin == 'composition_balance_inference':
                    # Resolve dependencies only after actual observations below.
                    continue
                elif origin in ('direct_observation', 'precursor_transition_inference',
                                'shared_observation_and_composition_inference'):
                    by_origin = {}
                    for eid in refs:
                        for alias in usable[eid]:
                            if alias.get('semantic', {}).get('semantic_status') == 'unresolved':
                                continue
                            for part in alias.get('structure_contributions', []):
                                if part.get('site') == entry.get('site') and part.get('value') == entry.get('value'):
                                    by_origin.setdefault(part.get('origin',origin),set()).add(eid)
                    valid = bool(by_origin)
                else:
                    valid = False
                if valid:
                    for actual_origin, actual_refs in by_origin.items():
                        # Keep shared-observation multiplicity as inference,
                        # even if the underlying template is a direct product.
                        if origin == 'shared_observation_and_composition_inference':
                            actual_origin = origin
                        supported_entries.append({**entry,'origin':actual_origin,'evidence_ids':sorted(actual_refs)})
                        chain_refs.update(actual_refs)
        # A single physical observation cannot directly prove two different
        # chain values, even if several rule aliases bind that same peak.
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
            observed = {}
            for e in supported_entries:
                if e.get('origin') != 'composition_balance_inference':
                    observed.setdefault(e['site'],set()).update(e['evidence_ids'])
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            if (precursor_ok and dependencies and entry.get('site') not in dependencies
                    and dependencies <= observed.keys() and refs
                    and all(refs & observed[s] for s in dependencies)):
                supported_entries.append({**entry, 'evidence_ids': sorted(refs)})
                chain_refs.update(refs)
        chain_sites = {e.get('site') for e in supported_entries}
        chains_ok = exact_chains and chain_sites == set(binding) and all(
            e.get('value') == binding.get(e.get('site')) for e in supported_entries)
        scope_ok = _is_pc(c) and branch is not None
        # An XML ion filter is authoritative for the candidate branch.
        allowed = {a for group in ((c.get('rule_context') or {}).get('adducts') or []) for a in group.split(';')}
        scope_ok = scope_ok and (not allowed or adduct in allowed)
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': scope_ok and c.get('applicability', {}).get('status') != 'not_applicable',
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
            raise ValueError('invalid cyclic PC decision graph')
        if incompatible:
            level = 'unresolved'
        composition = ({'carbon': sum(int(v.group(1)) for v in chain_numbers),
                        'double_bonds': sum(int(v.group(2)) for v in chain_numbers)}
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
            'class': state(class_status, 'PC' if scope_ok else c.get('class_key'), class_refs,
                           ('shared_headgroup_does_not_establish_class_uniqueness',)),
            'sum_composition': state(sum_status, composition, class_refs,
                                     ('conditional_on_class_and_ion_form',)),
            'unordered_chain_composition': state(chain_status, sorted(binding.values()) if exact_chains else None,
                                                chain_refs, ('R1_R2_are_not_verified_sn_positions',)),
            'sn_position': state('method_not_covered'),
            'double_bond_position': state('method_not_covered'),
            'double_bond_geometry': state('method_not_covered')}
        if not composition and level in ('sum_composition', 'molecular_species'):
            level = 'class'
        coelution_status = 'not_assessed_without_chromatographic_or_isolation_evidence'
        results.append({'candidate_id': cid, 'name': c.get('name'), 'class_key': c.get('class_key'),
                        'rank': c.get('rank'), 'score': c.get('score'), 'adduct_hypothesis': adduct,
                        'subclass_key': (c.get('rule_context') or {}).get('subclass_key') or c.get('subclass_key'),
                        'modifications': c.get('modifications') or {},
                        'structural_context': {'subclass': (c.get('rule_context') or {}).get('subclass_key') or c.get('subclass_key'),
                                               'isotope_count': c.get('isotope_count'), 'isotope_sites': c.get('isotope_sites'),
                                               'linkage_uniqueness_established': False},
                        'evidence_dimensions': {'class': sorted(class_refs),
                          'direct_chain': sorted({eid for e in supported_entries if e.get('origin') == 'direct_observation' for eid in e['evidence_ids']}),
                          'transition_inference': sorted({eid for e in supported_entries if e.get('origin') == 'precursor_transition_inference' for eid in e['evidence_ids']}),
                          'composition_inference': sorted({eid for e in supported_entries if e.get('origin') in ('composition_balance_inference', 'shared_observation_and_composition_inference') for eid in e['evidence_ids']})},
                        'adduct_diagnostic_keys': sorted(matched_diag_keys),
                        'conditional_on_ion_form': not bool((profile.get('spectrum') or {}).get('adduct')),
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
    # Only structurally assigned observations can discriminate chains. Generic
    # hydrocarbon/class matches on a competitor do not erase chain specificity.
    chain_sets = {r['candidate_id']: set(r['chain_evidence_ids']) for r in results}
    exclusives = {cid: sorted(chain_sets[cid] - set().union(
        *(chain_sets[other] for other in ids if other != cid))) for cid in ids}
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai+1:]:
            better, dimension, refs = None, None, []
            reason = 'no_validated_discriminating_evidence'
            covered = all(r['method_coverage'] == 'covered' for r in (a,b))
            if not covered:
                reason = 'competitor_method_required'
            elif (a['adduct_hypothesis'],a['subclass_key'],a['modifications']) != (b['adduct_hypothesis'],b['subclass_key'],b['modifications']):
                reason = 'different_ion_or_linkage_forms_require_competition_method'
            elif a['structure_levels']['unordered_chain_composition']['value'] == b['structure_levels']['unordered_chain_composition']['value'] and a['structure_levels']['unordered_chain_composition']['value']:
                reason = 'same_unordered_chains_no_sn_discrimination'
            else:
                # A preference expresses relative positive support; a missing
                # product never excludes the other candidate or proves purity.
                for own, other in ((a,b),(b,a)):
                    distinguishing = set(own['chain_evidence_ids']) - chain_sets[other['candidate_id']]
                    if (own['supported_structure_level'] == 'molecular_species' and distinguishing
                            and other['supported_structure_level'] in ('class','sum_composition')
                            and own['structure_levels']['class']['status'] == 'supported_conditionally'
                            and other['structure_levels']['class']['status'] == 'supported_conditionally'):
                        better, refs = own['candidate_id'], sorted(distinguishing)
                        dimension = 'unordered_chain_composition' if own['structure_levels']['sum_composition']['value'] == other['structure_levels']['sum_composition']['value'] else 'sum_composition_supported_by_chains'
                        reason = 'candidate_specific_chain_support'
            pairs.append({'candidate_ids': [a['candidate_id'],b['candidate_id']],
                          'preferred_candidate_id': better, 'reason_code': reason, 'dimension': dimension,
                          'shared_evidence_ids': sorted(peak_sets[a['candidate_id']] & peak_sets[b['candidate_id']]),
                          'evidence_ids': refs, 'does_not_exclude_other_candidate': True})
    from .....analysis.pc_ranking import order_preferences
    order = order_preferences(candidates, pairs)
    engine_top = min(candidates, key=lambda c: c.get('rank') or 10**9)['candidate_id']
    preferred = order['unique_preferred_candidate_id']
    levels = ['unresolved','class','sum_composition','molecular_species']
    highest = max((r['supported_structure_level'] for r in results),key=levels.index)
    action = 'recommend_rerank' if preferred and preferred != engine_top else 'confirm_engine_top' if preferred else 'preserve'
    changed = order['ordered_candidate_ids'] != [c['candidate_id'] for c in sorted(candidates,key=lambda c:c.get('rank') or 10**9)]
    if changed and not preferred:
        action = 'recommend_partial_rerank'
    return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION, 'scope': profile.get('scope'),
            'review_scope': 'selected_saved_candidates',
            'status': 'no_applicable_candidate' if not any(_is_pc(c) for c in candidates) else 'better_supported_in_saved_pool' if action == 'recommend_rerank' else 'engine_top_confirmed' if action == 'confirm_engine_top' else 'retain_ambiguity',
            'candidates': results, 'supported_structure_level': highest,
            'preferred_candidate_id': preferred, 'recommended_top_candidate_id': preferred or engine_top,
            'engine_top_candidate_id': engine_top, 'ranking_action': action,
            'decision': action if changed or preferred else 'report_supported_levels',
            'original_ranking_preserved': not changed, 'pairwise_comparisons': pairs,
            'exclusive_chain_evidence_ids': exclusives, 'shared_chain_evidence_ids': sorted(set.intersection(*(set(r['chain_evidence_ids']) for r in results))),
            'decision_trace': [dict(candidate_id=r['candidate_id'],**n) for r in results for n in r['decision_trace']],
            'reasons': ['selected_candidates_include_non_pc_competitors'] if any(not _is_pc(c) for c in candidates) else [],
            'class_selectivity_established': False, 'unique_structure_confirmed': False,
            'coelution_details': None, 'ranking_analysis': order,
            'claim_limits': ['Positive support within saved pool is not exclusion or chemical uniqueness.',
                             'No sn, double-bond position/geometry, CE-dependent or coelution claims.',
                             'Ion and linkage forms remain conditional hypotheses.'],
            'new_confidence_score': None}
