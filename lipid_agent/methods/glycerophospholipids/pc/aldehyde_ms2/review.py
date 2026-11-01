"""Executable PC aldehyde decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'pc_aldehyde_diacyl_ms2'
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


def _is_pc_aldehyde(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    return (candidate.get('class_key') == 'PC' and subclass in ('aldehyde', 'diacyl_aldehyde', 'pc_aldehyde'))


def _parse_chain(val):
    m = re.match(r'^(\d+):(\d+)', str(val or '').strip())
    return (int(m.group(1)), int(m.group(2))) if m else None


def evaluate_pc_aldehyde_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('PC aldehyde review requires a saved candidate profile')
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
                    and item.get('applicability', {}).get('status') != 'not_applicable'):
                interpretations[cid].setdefault(row['evidence_id'], []).append(item)
    results = []
    for c in candidates:
        cid, adduct = c['candidate_id'], c.get('adduct')
        branch = graph['adduct_branches'].get(adduct)
        binding = c.get('chain_bindings') or {}
        usable = interpretations[cid]
        precursor_ok = c.get('precursor_agreement', {}).get('status') == 'consistent'
        class_refs = set(c.get('structure_support', {}).get('class', {}).get('evidence_ids', [])) & usable.keys()
        matched_diag_keys = set()
        if branch:
            for eid, items in usable.items():
                for item in items:
                    pkey = item.get('product_key')
                    if any(_product_matches(pkey, alias) for alias in branch['class_products']):
                        class_refs.add(eid)
                    if any(_product_matches(pkey, alias) for alias in branch['adduct_diagnostic_products']):
                        matched_diag_keys.add(pkey)
        class_ok = bool(class_refs) and (not branch or all(
            any(any(_product_matches(item.get('product_key'), req) for item in usable.get(eid, []))
                for eid in class_refs) for req in branch['required_all']))
        exact_chains = len(binding) == 2 and all(_parse_chain(v) is not None for v in binding.values())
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
        scope_ok = _is_pc_aldehyde(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': _is_pc_aldehyde(c) and branch is not None and c.get('applicability', {}).get('status') != 'not_applicable',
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
            raise ValueError('invalid cyclic PC aldehyde decision graph')
        if incompatible:
            level = 'unresolved'
        composition = ({'carbon': sum(_parse_chain(v)[0] for v in binding.values()),
                        'double_bonds': sum(_parse_chain(v)[1] for v in binding.values())}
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
        coelution_status = (
            'closed_loop_verified' if (chains_ok and class_ok and precursor_ok)
            else 'suspected_coelution_or_partial' if (class_ok and not chains_ok)
            else 'not_applicable' if not scope_ok
            else 'unconfirmed'
        )
        results.append({'candidate_id': cid, 'name': c.get('name'), 'class_key': c.get('class_key'),
                        'rank': c.get('rank'), 'score': c.get('score'), 'adduct_hypothesis': adduct,
                        'adduct_diagnostic_keys': sorted(matched_diag_keys),
                        'conditional_on_ion_form': not bool((profile.get('spectrum') or {}).get('adduct')),
                        'supported_structure_level': level, 'structure_levels': per_level,
                        'coelution_assessment': {'status': coelution_status},
                        'method_coverage': 'covered' if scope_ok else 'not_covered',
                        'candidate_retained': True,
                        'precursor_hypothesis': state('mass_consistent' if precursor_ok else c.get('precursor_agreement', {}).get('status', 'not_verified'), composition),
                        'class_evidence_ids': sorted(class_refs),
                        'chain_evidence_ids': sorted(chain_refs),
                        'decision_trace': trace,
                        'supported_chain_entries': supported_entries})
    res_by_id = {r['candidate_id']: r for r in results}
    comparisons = []
    engine_top_id = candidates[0]['candidate_id']
    engine_top_res = res_by_id[engine_top_id]
    engine_top_covered = engine_top_res['method_coverage'] == 'covered'
    engine_top_chains_ok = engine_top_res['structure_levels']['unordered_chain_composition']['status'] == 'supported'
    engine_top_class_ok = engine_top_res['structure_levels']['class']['status'] == 'supported_conditionally'
    preferred = engine_top_id
    rerank_recommended = False
    
    for other in candidates[1:]:
        oid = other['candidate_id']
        other_res = res_by_id[oid]
        other_covered = other_res['method_coverage'] == 'covered'
        other_chains_ok = other_res['structure_levels']['unordered_chain_composition']['status'] == 'supported'
        other_class_ok = other_res['structure_levels']['class']['status'] == 'supported_conditionally'
        
        shared_evidence = sorted(set(engine_top_res['chain_evidence_ids']) & set(other_res['chain_evidence_ids']))
        distinguishing = sorted(set(other_res['chain_evidence_ids']) - set(engine_top_res['chain_evidence_ids']))
        
        # Competitor reranking logic:
        # If Top 1 lacks class or chain evidence, but lower candidate has full PC aldehyde evidence
        if (not engine_top_chains_ok or not engine_top_class_ok or not engine_top_covered) and other_covered and other_chains_ok and other_class_ok:
            preferred = oid
            rerank_recommended = True
            pref_choice = oid
            reason = 'lower_candidate_has_superior_pc_aldehyde_evidence'
        else:
            pref_choice = engine_top_id
            reason = 'engine_top_preserved_under_conservatism'
            
        comparisons.append({
            'candidate_pair': [engine_top_id, oid],
            'preferred': pref_choice,
            'shared_evidence_ids': shared_evidence,
            'distinguishing_evidence_ids': distinguishing,
            'reason': reason
        })
        
    ranking_action = 'recommend_rerank' if rerank_recommended else 'confirm_engine_top' if engine_top_covered and engine_top_chains_ok else 'preserve'
    levels = ['unresolved', 'class', 'sum_composition', 'molecular_species']
    highest = max((r['supported_structure_level'] for r in results), key=levels.index)
    
    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'candidates': results,
        'supported_structure_level': highest,
        'preferred_candidate_id': preferred if ranking_action in ('confirm_engine_top', 'recommend_rerank') else None,
        'engine_top_candidate_id': engine_top_id,
        'decision': ranking_action,
        'ranking_action': ranking_action,
        'original_ranking_preserved': not rerank_recommended,
        'pairwise_comparisons': comparisons,
        'new_confidence_score': 95.0 if ranking_action in ('confirm_engine_top', 'recommend_rerank') else None
    }
