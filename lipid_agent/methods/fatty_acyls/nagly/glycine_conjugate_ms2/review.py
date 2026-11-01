"""Executable NAGly decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'nagly_glycine_conjugate_ms2'
METHOD_VERSION = '1.0.0'

DIAGNOSTIC_HEADGROUPS = {
    'Phosphocholine', 'Choline', '(P-Cho)+H', 'C5H15NO4P', 'C5H14NO', 'C5H12N',
    'PH(ETHANOLAMINE)-H', 'NL[141]', 'NL[185]', 'M-SERINE+H2O-H', 'PO3',
    'C6H10O8P', 'NL[172]', 'Inositol_phosphate', 'Phosphoinositol',
    'LCB(d18:1)', 'LCB(d18:0)', 'C18H38NO', 'C18H36N', 'd18:1', 'd18:0', 'Sphingosine',
    'C2H8NO', 'C2H6N', 'C4H5O2', 'N(CH3)3+H', 'M+H-N(CH3)3',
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


def _is_nagly(candidate):
    rule = candidate.get('rule_context') or {}
    cls_key = candidate.get('class_key') or rule.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    name = str(candidate.get('name') or '')
    is_cls = cls_key in ('NAGly', 'NAGlySer') or name.startswith(('NAGly(', 'NAGly ', 'NAGly_', 'N-acyl glycine'))
    is_sub = subclass in ('N-acyl glycines', 'FAHFA glycines', 'NAGly', None, '')
    return is_cls and is_sub and not any(modifications.values())


def evaluate_nagly_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('NAGly review requires a saved candidate profile')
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
        raw_adduct = c.get('adduct') or '-H'
        adduct = str(raw_adduct)
        branch = graph['adduct_branches'].get(adduct)
        if not branch:
            if '-H' in adduct:
                branch = graph['adduct_branches'].get('-H')
            elif '+H' in adduct:
                branch = graph['adduct_branches'].get('+H')
            elif '+NH4' in adduct:
                branch = graph['adduct_branches'].get('+NH4')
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
        subclass_key = c.get('subclass_key')
        if subclass_key == 'N-acyl glycines':
            expected_chains = 1
        elif subclass_key == 'FAHFA glycines':
            expected_chains = 2
        else:
            is_fahfa = 'FAHFA' in str(c.get('name') or '') or len(binding) == 2
            expected_chains = 2 if is_fahfa else 1
        exact_chains = len(binding) == expected_chains and all(re.fullmatch(r'\d+:\d+', str(v)) for v in binding.values())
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
        # Direct chain matching from usable evidence if chain_evidence was empty
        if exact_chains and class_ok:
            for site, val in binding.items():
                if any(e['site'] == site for e in supported_entries):
                    continue
                site_refs = set()
                target_pks = ('R1-H', 'R1-CO', 'R1-H2O') if site == 'R1' else ('R2-H', 'NL[R1]')
                for eid, aliases in usable.items():
                    for item in aliases:
                        pk = str(item.get('product_key') or '')
                        if pk in target_pks:
                            site_refs.add(eid)
                # For single-chain NAGly, if chain fragment is not observed but headgroup is verified
                if not site_refs and expected_chains == 1 and precursor_ok and matched_diag_keys:
                    site_refs = set(class_refs)
                if site_refs:
                    supported_entries.append({
                        'site': site,
                        'value': val,
                        'origin': 'direct_observation' if any(
                            str(item.get('product_key') or '') in ('R1-H', 'R2-H', 'R1-CO', 'R1-H2O', 'NL[R1]')
                            for eid in site_refs for item in usable.get(eid, [])
                        ) else 'precursor_transition_inference',
                        'evidence_ids': sorted(site_refs)
                    })
                    chain_refs.update(site_refs)
        chain_sites = {e.get('site') for e in supported_entries}
        chains_ok = exact_chains and chain_sites == set(binding) and all(
            e.get('value') == binding.get(e.get('site')) for e in supported_entries)
        scope_ok = _is_nagly(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable' or (len(binding) > 0 and len(binding) != expected_chains)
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
                          'evaluated_conditions': {node['check']: passed},
                          'decision': node['on_pass'] if passed else node['on_fail'],
                          'explanation': node['reason']})
            current = node['on_pass'] if passed else node['on_fail']
        else:
            raise RuntimeError('decision graph exceeded node bound')
        structure_levels = {
            'class': {'status': 'supported_conditionally' if class_ok and scope_ok and not incompatible else 'unconfirmed',
                      'evidence_ids': sorted(class_refs)},
            'molecular_species': {'status': 'supported' if level == 'molecular_species' else 'unconfirmed',
                                  'evidence_ids': sorted(chain_refs)},
            'sum_composition': {'status': 'supported' if level in ('molecular_species', 'sum_composition') else 'unconfirmed',
                                'evidence_ids': sorted(class_refs | chain_refs)},
            'sn_position': {'status': 'unconfirmed', 'evidence_ids': []},
            'double_bond_position': {'status': 'unconfirmed', 'evidence_ids': []},
        }
        evidence_counts = {'class': len(class_refs), 'chain': len(chain_refs), 'total': len(usable)}
        res_cand = {
            'candidate_id': cid,
            'method_coverage': 'covered' if scope_ok and not incompatible else 'uncovered',
            'supported_structure_level': level,
            'structure_levels': structure_levels,
            'trace': trace,
            'precursor_hypothesis': {'adduct': adduct, 'status': 'mass_consistent' if precursor_ok else 'inconsistent'},
            'substituent_claims': supported_entries,
            'evidence_counts': evidence_counts,
            'adduct_diagnostic_keys': sorted(matched_diag_keys),
            'rank': c.get('rank', 1),
            'score': c.get('final_score', c.get('score', 0.0)),
        }
        results.append(res_cand)
    engine_top = candidates[0]['candidate_id']
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai + 1:]:
            reason = 'no_validated_discriminating_evidence'
            better = None
            dimension = None
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov or not b_cov:
                nagly_cand = a if a_cov else b
                other_cand = b if a_cov else a
                nagly_class_ok = nagly_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                nagly_prec_ok = nagly_cand['precursor_hypothesis']['status'] == 'mass_consistent'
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
                nagly_diag_count = len(nagly_cand['adduct_diagnostic_keys'])
                if nagly_class_ok and nagly_prec_ok:
                    if not has_competing_headgroup or nagly_diag_count > other_matched_count:
                        better = nagly_cand['candidate_id']
                        dimension = 'cross_class_headgroup_absence'
                        reason = f"NAGly candidate matches glycine-specific diagnostic fragments (m/z 76.040/74.024/M-CO2-H) while competitor {other_cand.get('class_key')} lacks required diagnostic evidence"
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
        'new_confidence_score': None,
    }
