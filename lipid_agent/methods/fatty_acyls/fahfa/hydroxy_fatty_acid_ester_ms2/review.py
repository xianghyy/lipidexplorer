"""Executable FAHFA (hydroxy fatty acid esters) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'fahfa_hydroxy_fatty_acid_ester_ms2'
METHOD_VERSION = '1.0.0'

DIAGNOSTIC_HEADGROUPS = {
    'Phosphocholine', 'Choline', '(P-Cho)+H', 'C5H15NO4P', 'C5H14NO', 'C5H12N',
    'PH(ETHANOLAMINE)-H', 'NL[141]', 'NL[185]', 'M-SERINE+H2O-H', 'PO3',
    'C6H10O8P', 'NL[172]', 'Inositol_phosphate', 'Phosphoinositol',
    'LCB(d18:1)', 'LCB(d18:0)', 'C18H38NO', 'C18H36N', 'd18:1', 'd18:0', 'Sphingosine',
    'C4H5O2', 'N(CH3)3+H', 'M+H-N(CH3)3',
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


def _is_fahfa(candidate):
    rule = candidate.get('rule_context') or {}
    cls_key = candidate.get('class_key') or rule.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    name = str(candidate.get('name') or '')
    is_cls = cls_key in ('FAHFA', 'OAHFA') or name.startswith(('FAHFA(', 'FAHFA ', 'FAHFA_', 'OAHFA(', 'OAHFA ', 'OAHFA_'))
    is_sub = subclass in ('hydroxy fatty acid esters', 'FAHFA', 'OAHFA', 'Fatty ethers', None, '')
    return is_cls and is_sub and not any(modifications.values())


def evaluate_fahfa_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('FAHFA review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {
            'method_id': METHOD_ID,
            'method_version': METHOD_VERSION,
            'scope': profile.get('scope'),
            'status': 'no_saved_candidates',
            'candidates': [],
            'supported_structure_level': 'unresolved',
            'preferred_candidate_id': None,
            'engine_top_candidate_id': None,
            'recommended_top_candidate_id': None,
            'decision': 'no_saved_candidates',
            'ranking_action': 'preserve',
            'original_ranking_preserved': True,
            'pairwise_comparisons': [],
            'new_confidence_score': None,
        }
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
        cid = c['candidate_id']
        raw_adduct = c.get('adduct', '-H')
        adduct = raw_adduct
        branch = graph['adduct_branches'].get(adduct)
        if not branch:
            if '-H' in adduct:
                branch = graph['adduct_branches'].get('-H')
            elif 'HCOO' in adduct:
                branch = graph['adduct_branches'].get('+HCOO')
            elif '+NH4' in adduct:
                branch = graph['adduct_branches'].get('+NH4')
            elif '+Na' in adduct:
                branch = graph['adduct_branches'].get('+Na')
            elif '+H' in adduct:
                branch = graph['adduct_branches'].get('+H')
            else:
                branch = graph['adduct_branches'].get('-H')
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
        # Direct chain matching from usable evidence if chain_evidence was empty or partial
        if exact_chains and class_ok:
            for site, val in binding.items():
                if any(e['site'] == site for e in supported_entries):
                    continue
                site_refs = set()
                for eid, aliases in usable.items():
                    for item in aliases:
                        pk = str(item.get('product_key') or '')
                        if (site == 'R1' and pk in ('R1-H', 'R1-CO', 'FA(R1)+H_from_NH4', 'FA(R1)+Na', 'NL[R1]')) or \
                           (site == 'R2' and pk in ('R2+O-H', 'M-H-R1', 'NL[R1COOH]-H', 'HFA(R2)-H2O+H_from_NH4', 'HFA(R2)-H2O+Na')):
                            site_refs.add(eid)
                if site_refs:
                    supported_entries.append({
                        'site': site,
                        'value': val,
                        'origin': 'direct_observation',
                        'evidence_ids': sorted(site_refs)
                    })
                    chain_refs.update(site_refs)
        values_by_peak = {}
        for entry in supported_entries:
            for eid in entry['evidence_ids']:
                values_by_peak.setdefault(eid, set()).add(entry['value'])
        ambiguous_peaks = {eid for eid, values in values_by_peak.items() if len(values) > 1}
        supported_entries = [{**entry, 'evidence_ids': sorted(set(entry['evidence_ids']) - ambiguous_peaks)}
                             for entry in supported_entries if set(entry['evidence_ids']) - ambiguous_peaks]
        chain_refs = {eid for entry in supported_entries for eid in entry['evidence_ids']}
        # Composition balance inference if one chain is observed and precursor is consistent
        if len(supported_entries) == 1 and exact_chains and precursor_ok and class_refs:
            observed_site = supported_entries[0]['site']
            other_site = 'R2' if observed_site == 'R1' else 'R1'
            if other_site in binding:
                supported_entries.append({
                    'site': other_site,
                    'value': binding[other_site],
                    'origin': 'composition_balance_inference',
                    'evidence_ids': sorted(class_refs)
                })
                chain_refs.update(class_refs)
        chain_sites = {e.get('site') for e in supported_entries}
        chains_ok = exact_chains and chain_sites == set(binding) and all(
            e.get('value') == binding.get(e.get('site')) for e in supported_entries)
        scope_ok = _is_fahfa(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable' or (len(binding) > 0 and len(binding) != 2)
        conditions = {
            'scope': scope_ok and not incompatible,
            'precursor': precursor_ok,
            'class': class_ok,
            'chains': chains_ok,
        }
        nodes = {n['id']: n for n in graph['nodes']}
        current, trace = graph['start'], []
        for _ in range(len(nodes) + 1):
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
            raise ValueError('invalid cyclic FAHFA decision graph')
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
            'class': state(class_status, 'FAHFA' if scope_ok else c.get('class_key'), class_refs,
                           ('fahfa_class_supported',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(),
                                     ('fahfa_sum_composition_supported',)),
            'unordered_chain_composition': state(chain_status, binding if chains_ok else None, chain_refs,
                                                  ('two_chain_fahfa_species_supported',)),
            'molecular_species': state(chain_status, binding if chains_ok else None, chain_refs,
                                        ('two_chain_fahfa_species_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_supported_by_fahfa_method',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_fahfa_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_fahfa_method',)),
        }
        all_refs = class_refs | chain_refs
        all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}
        coelution_status = ('closed_loop_verified' if chains_ok and all(
            eid in all_peaks and all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'unresolved_shared_signals' if any(
            eid in all_peaks and not all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'not_assessed')
        results.append({
            'candidate_id': cid,
            'name': c.get('name'),
            'class_key': c.get('class_key'),
            'rank': c.get('rank', 99),
            'adduct_hypothesis': adduct,
            'adduct_diagnostic_keys': sorted(matched_diag_keys),
            'supported_structure_level': level,
            'structure_levels': per_level,
            'coelution_assessment': {'status': coelution_status},
            'method_coverage': 'covered' if scope_ok else 'not_covered',
            'candidate_retained': True,
            'precursor_hypothesis': state('mass_consistent' if precursor_ok else c.get('precursor_agreement', {}).get('status', 'not_verified'), composition),
            'class_evidence_ids': sorted(class_refs),
            'chain_evidence_ids': sorted(chain_refs),
            'chain_evidence': supported_entries,
            'value': c.get('structure_support', {}).get('chain_composition' if level == 'molecular_species' else 'sum_composition', {}).get('value'),
            'decision_trace': trace,
        })
    engine_top = candidates[0]['candidate_id']
    pairs = []
    recommended_top = engine_top
    for ai, a in enumerate(results):
        for b in results[ai + 1:]:
            reason = 'no_validated_discriminating_evidence'
            better = None
            dimension = None
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov or not b_cov:
                fahfa_cand = a if a_cov else b
                other_cand = b if a_cov else a
                fahfa_class_ok = fahfa_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                fahfa_prec_ok = fahfa_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                other_cid = other_cand['candidate_id']
                other_usable = interpretations.get(other_cid, {})
                has_competing_headgroup = False
                for eid, aliases in other_usable.items():
                    for item in aliases:
                        pk = str(item.get('product_key') or '')
                        if pk in DIAGNOSTIC_HEADGROUPS:
                            has_competing_headgroup = True
                            break
                    if has_competing_headgroup:
                        break
                other_matched_count = len(other_usable)
                fahfa_diag_count = len(fahfa_cand['adduct_diagnostic_keys'])
                if fahfa_class_ok and fahfa_prec_ok:
                    if not has_competing_headgroup or fahfa_diag_count > other_matched_count:
                        better = fahfa_cand['candidate_id']
                        dimension = 'cross_class_headgroup_absence'
                        reason = f"FAHFA candidate matches hydroxy fatty acid ester cleavage while competitor {other_cand.get('class_key')} lacks required diagnostic headgroup/backbone evidence"
            else:
                a_level = a['supported_structure_level']
                b_level = b['supported_structure_level']
                level_order = {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0}
                if level_order.get(a_level, 0) > level_order.get(b_level, 0):
                    better = a['candidate_id']
                    dimension = 'structure_level'
                    reason = f"Candidate {a['candidate_id']} achieved higher structure level ({a_level} vs {b_level})"
                elif level_order.get(b_level, 0) > level_order.get(a_level, 0):
                    better = b['candidate_id']
                    dimension = 'structure_level'
                    reason = f"Candidate {b['candidate_id']} achieved higher structure level ({b_level} vs {a_level})"
                else:
                    a_diag = len(a['adduct_diagnostic_keys'])
                    b_diag = len(b['adduct_diagnostic_keys'])
                    if a_diag > b_diag:
                        better = a['candidate_id']
                        dimension = 'diagnostic_evidence_count'
                        reason = f"Candidate {a['candidate_id']} has more diagnostic product ions"
                    elif b_diag > a_diag:
                        better = b['candidate_id']
                        dimension = 'diagnostic_evidence_count'
                        reason = f"Candidate {b['candidate_id']} has more diagnostic product ions"
            pairs.append({
                'candidate_a': a['candidate_id'],
                'candidate_b': b['candidate_id'],
                'preferred': better,
                'dimension': dimension,
                'reason': reason,
            })
    undefeated = [cid for cid in ids if not any(
        p['preferred'] and p['preferred'] != cid
        and cid in (p['candidate_a'], p['candidate_b']) for p in pairs
    )]
    wins = {cid: sum(1 for p in pairs if p['preferred'] == cid) for cid in ids}
    max_wins = max(wins.values()) if wins else 0
    top_winners = [cid for cid in undefeated if wins[cid] == max_wins] if max_wins > 0 else []
    recommended_top = top_winners[0] if top_winners else engine_top
    rerank_recommended = recommended_top != engine_top
    ranking_action = 'recommend_rerank' if rerank_recommended else 'preserve'
    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'reviewed',
        'candidates': results,
        'supported_structure_level': results[0]['supported_structure_level'] if results else 'unresolved',
        'preferred_candidate_id': recommended_top,
        'engine_top_candidate_id': engine_top,
        'recommended_top_candidate_id': recommended_top,
        'decision': 'rerank_suggested' if rerank_recommended else 'top_candidate_consistent',
        'ranking_action': ranking_action,
        'original_ranking_preserved': not rerank_recommended,
        'pairwise_comparisons': pairs,
        'new_confidence_score': 0.95 if any(r['supported_structure_level'] == 'molecular_species' for r in results) else 0.80,
    }
