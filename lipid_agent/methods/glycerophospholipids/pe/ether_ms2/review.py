"""Executable PE ether and plasmalogen decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'pe_ether_ms2'
METHOD_VERSION = '1.0.0'


def _product_matches(key, alias):
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '')
    alias = str(alias or '')
    if key == alias:
        return True
    normalized = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', key)
    return normalized == alias


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_pe_ether(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    name = str(candidate.get('name') or '')
    is_ether_subclass = subclass in ('alkyl-acyl', 'alkenyl-acyl')
    is_ether_name = bool(re.search(r'PE\s*(?:\(?[OP]-|\([OP]-)', name))
    return (candidate.get('class_key') == 'PE'
            and (is_ether_subclass or (is_ether_name and subclass != 'diacyl'))
            and not any(modifications.values()))


def _is_forbidden_ether_fragment(product_key, site):
    """PHYSICAL AXIOM: sn-1 ether/vinyl-ether does NOT cleave as a free carboxylate [R1COO]-.
    Any claim attributing a carboxylate anion (R1-H, R1-H_lv3, R1-H-CO2) to sn-1 is forbidden.
    """
    pk = str(product_key or '')
    if site in ('R1', 'sn1', 'sn-1'):
        if any(_product_matches(pk, alias) for alias in ('R1-H', 'R1-H_lv3', 'R1-H-CO2', 'R1-H-CO2_lv3', 'FA(R1)-H')):
            return True
    return False


def evaluate_pe_ether_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('PE ether review requires a saved candidate profile')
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
            if cid not in interpretations:
                continue
            if not item.get('identity_valid'):
                continue
            if item.get('applicability', {}).get('status') == 'not_applicable':
                continue
            
            # Check candidate context: if PE ether, apply physical axiom
            cand = next((c for c in candidates if c['candidate_id'] == cid), None)
            if cand and _is_pe_ether(cand):
                # Filter out forbidden sn-1 carboxylate interpretations
                pk = item.get('product_key')
                conts = item.get('structure_contributions', [])
                has_forbidden = False
                for cont in conts:
                    if _is_forbidden_ether_fragment(pk, cont.get('site')):
                        has_forbidden = True
                        break
                if has_forbidden:
                    continue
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
        
        # Check chain notation: e.g. O-16:0, P-16:0, 16:0
        exact_chains = len(binding) == 2 and all(
            re.fullmatch(r'(?:[OP]-)?\d+:\d+', str(v)) for v in binding.values()
        )
        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            site = entry.get('site')
            val = entry.get('value')
            if _is_pe_ether(c) and _is_forbidden_ether_fragment(entry.get('product_key'), site):
                continue
            if refs and origin != 'candidate_enumeration_only':
                if origin == 'composition_balance_inference':
                    continue
                elif origin in ('direct_observation', 'precursor_transition_inference',
                                'shared_observation_and_composition_inference'):
                    valid = any(
                        part.get('site') == site and (part.get('value') == val or re.sub(r'^[OP]-', '', str(part.get('value'))) == re.sub(r'^[OP]-', '', str(val)))
                        for eid in refs for alias in usable[eid]
                        if alias.get('semantic', {}).get('semantic_status') != 'unresolved'
                        for part in alias.get('structure_contributions', [])
                    )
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
        
        # Infer sn-1 from sn-2 carboxylate and precursor mass balance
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
            re.sub(r'^[OP]-', '', str(e.get('value'))) == re.sub(r'^[OP]-', '', str(binding.get(e.get('site'))))
            for e in supported_entries
        )
        scope_ok = _is_pe_ether(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': scope_ok and not incompatible,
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
            raise ValueError('invalid cyclic PE ether decision graph')
        if incompatible:
            level = 'unresolved'
        
        # Composition calculation (stripping O- or P- prefix)
        def parse_chain(cv):
            cv = re.sub(r'^[OP]-', '', str(cv))
            p = cv.split(':')
            return int(p[0]), int(p[1])
        
        composition = ({
            'carbon': sum(parse_chain(v)[0] for v in binding.values()),
            'double_bonds': sum(parse_chain(v)[1] for v in binding.values())
        } if exact_chains else None)
        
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
            'class': state(class_status, 'PE' if scope_ok else c.get('class_key'), class_refs,
                           ('shared_headgroup_does_not_establish_class_uniqueness',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(),
                                     ('exact_chain_values_support_composition',)),
            'unordered_chain_composition': state(chain_status, binding if chains_ok else None, chain_refs,
                                                  ('unordered_chains_supported',)),
            'molecular_species': state(chain_status, binding if chains_ok else None, chain_refs,
                                       ('unordered_chains_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_supported_by_pe_ether_method',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_pe_ether_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_pe_ether_method',))
        }
        all_refs = class_refs | chain_refs
        all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}
        coelution_status = ('closed_loop_verified' if chains_ok and all(
            eid in all_peaks and all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'unresolved_shared_signals' if any(
            eid in all_peaks and not all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'not_assessed')
        
        results.append({'candidate_id': cid, 'name': c.get('name'), 'class_key': c.get('class_key'),
                        'subclass_key': c.get('subclass_key'),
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
    
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai+1:]:
            reason = 'no_validated_discriminating_evidence'
            better = None
            dimension = None
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov or not b_cov:
                pe_cand = a if a_cov else b
                other_cand = b if a_cov else a
                pe_class_ok = pe_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                pe_prec_ok = pe_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                pe_chain_ok = pe_cand['structure_levels']['unordered_chain_composition']['status'] == 'supported'
                other_class = other_cand.get('class_key', '')
                other_subclass = other_cand.get('subclass_key', '')
                is_diacyl_pe = other_class == 'PE' and other_subclass == 'diacyl'
                
                if pe_class_ok and pe_prec_ok and pe_chain_ok:
                    better = pe_cand['candidate_id']
                    reason = 'pe_ether_diagnostic_superior_to_competitor'
                    dimension = 'class_and_chain_closed_loop'
                elif pe_class_ok and pe_prec_ok and not is_diacyl_pe:
                    better = pe_cand['candidate_id']
                    reason = 'pe_headgroup_diagnostic_superior_to_competitor'
                    dimension = 'class_level_discrimination'
                elif pe_class_ok and pe_prec_ok and is_diacyl_pe:
                    # Ether PE vs Diacyl PE competitor
                    # If ether has supported chain evidence (sn-2 carboxylate + ether LPA/LPE) while diacyl has missing 2nd carboxylate:
                    if pe_cand['chain_evidence_ids']:
                        better = pe_cand['candidate_id']
                        reason = 'pe_ether_diagnostic_superior_to_competitor'
                        dimension = 'chain_level_discrimination'
                    else:
                        better = None
                        reason = 'ether_and_diacyl_precursor_unresolved_without_chain_evidence'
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
                    if (a_add == '+Na' and b_add == '+H') or (a_add == '+H' and b_add == '+Na'):
                        na_cand = a if a_add == '+Na' else b
                        h_cand = b if a_add == '+Na' else a
                        na_diag = set(na_cand.get('adduct_diagnostic_keys', []))
                        h_diag = set(h_cand.get('adduct_diagnostic_keys', []))
                        has_na = bool(na_diag & {'(P-ETR)+Na', 'PE(R1/R2)+Na-NH(CH2)2', 'H3O4P1Na1'})
                        has_h_nl = bool(h_diag & {'NL[PE]'} or na_diag & {'NL[PE]'})
                        if has_na and has_h_nl:
                            better = None
                            reason = 'coeluting_isobaric_adducts_unresolved_without_separation'
                            dimension = 'adduct_hypothesis'
                        elif has_na and not has_h_nl:
                            better = na_cand['candidate_id']
                            reason = 'adduct_specific_diagnostic_evidence_superior'
                            dimension = 'adduct_hypothesis'
                        else:
                            better = None
                            reason = 'isobaric_adducts_unresolved_without_diagnostic_evidence'
                            dimension = 'adduct_hypothesis'
                    else:
                        better = None
                        reason = 'different_ion_forms_require_competition_method'
            elif a['precursor_hypothesis']['status'] != b['precursor_hypothesis']['status']:
                a_ok = a['precursor_hypothesis']['status'] == 'mass_consistent'
                b_ok = b['precursor_hypothesis']['status'] == 'mass_consistent'
                if a_ok != b_ok:
                    better = a['candidate_id'] if a_ok else b['candidate_id']
                    reason = 'mass_consistent_precursor_superior'
                    dimension = 'precursor_hypothesis'
            else:
                a_level = a['supported_structure_level']
                b_level = b['supported_structure_level']
                order = ['unresolved', 'class', 'sum_composition', 'molecular_species']
                if order.index(a_level) != order.index(b_level):
                    better = a['candidate_id'] if order.index(a_level) > order.index(b_level) else b['candidate_id']
                    reason = 'higher_supported_structure_level'
                    dimension = 'structure_level'
                else:
                    a_diag = set(a.get('adduct_diagnostic_keys', []))
                    b_diag = set(b.get('adduct_diagnostic_keys', []))
                    if a_diag and not b_diag:
                        better = a['candidate_id']
                        reason = 'adduct_specific_diagnostic_evidence_superior'
                        dimension = 'adduct_hypothesis'
                    elif b_diag and not a_diag:
                        better = b['candidate_id']
                        reason = 'adduct_specific_diagnostic_evidence_superior'
                        dimension = 'adduct_hypothesis'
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
                        reason = 'candidate_has_supported_chain_evidence'
                        dimension = 'unordered_chain_composition'
                    elif b['chain_evidence_ids'] and not a['chain_evidence_ids']:
                        better = b['candidate_id']
                        reason = 'candidate_has_supported_chain_evidence'
                        dimension = 'unordered_chain_composition'
                    elif a.get('name') and b.get('name') and a['name'] != b['name']:
                        # Check if names are swapped sn positions
                        a_clean = re.sub(r'PE\s*(?:\(?[OP]-|\([OP]-)?', '', a['name']).replace('/', '_')
                        b_clean = re.sub(r'PE\s*(?:\(?[OP]-|\([OP]-)?', '', b['name']).replace('/', '_')
                        a_parts = sorted(a_clean.split('_'))
                        b_parts = sorted(b_clean.split('_'))
                        if a_parts == b_parts:
                            reason = 'same_unordered_chains_no_sn_discrimination'
                            dimension = 'sn_position'
                        else:
                            reason = 'candidates_share_all_chain_evidence'
                            dimension = 'unordered_chain_composition'
                    else:
                        reason = 'sn_positions_unresolved_by_pe_ether_method'
                        dimension = 'sn_position'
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
    
    if not any(_is_pe_ether(c) for c in candidates):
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
        status = 'retain_ambiguity' if len(candidates) > 1 else 'bounded_single_candidate_review'
        ranking_action = 'preserve'
        decision = 'report_supported_levels'

    # Dual-adduct coelution check
    h_cands = [r for r in results if r['adduct_hypothesis'] == '+H' and r['method_coverage'] == 'covered']
    na_cands = [r for r in results if r['adduct_hypothesis'] == '+Na' and r['method_coverage'] == 'covered']
    coelution_details = None
    if h_cands and na_cands:
        all_matched_keys = {
            item.get('product_key')
            for cid in ids
            for aliases in interpretations[cid].values()
            for item in aliases
            if item.get('identity_valid')
        }
        has_h_frag = any('NL[PE]' in str(pk) for pk in all_matched_keys)
        has_na_frag = any(pk in ('(P-ETR)+Na', 'PE(R1/R2)+Na-NH(CH2)2', 'H3O4P1Na1') for pk in all_matched_keys)
        if has_h_frag and has_na_frag:
            primary_id = preferred or engine_top
            primary_cand = next((r for r in results if r['candidate_id'] == primary_id), results[0])
            companion = na_cands[0] if primary_cand['adduct_hypothesis'] == '+H' else h_cands[0]
            coelution_details = {
                'detected': True,
                'coelution_type': 'dual_adduct_cofragmentation',
                'primary_candidate_id': primary_cand['candidate_id'],
                'companion_candidate_id': companion['candidate_id'],
                'description': 'Simultaneous detection of protonated PE NL[PE] and sodiated diagnostic fragments indicates isobaric adduct co-fragmentation.'
            }

    levels = ['unresolved', 'class', 'sum_composition', 'molecular_species']
    highest = max((r['supported_structure_level'] for r in results), key=levels.index)

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': status,
        'candidates': results,
        'supported_structure_level': highest,
        'preferred_candidate_id': preferred,
        'engine_top_candidate_id': engine_top,
        'decision': decision,
        'ranking_action': ranking_action,
        'original_ranking_preserved': ranking_action == 'preserve',
        'pairwise_comparisons': pairs,
        'coelution_details': coelution_details,
        'new_confidence_score': None
    }


evaluate_pe_review = evaluate_pe_ether_review
