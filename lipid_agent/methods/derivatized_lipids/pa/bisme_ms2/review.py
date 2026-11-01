"""Executable BisMePA & BisMeLPA decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'bisme_pa_ms2'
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
    norm_k = re.sub(r'R([12])-0H', r'R\1-OH', re.sub(r'_lv\d+(?:__variant_\d+)?$', '', k_unbracket))
    norm_a = re.sub(r'R([12])-0H', r'R\1-OH', re.sub(r'_lv\d+(?:__variant_\d+)?$', '', a_unbracket))
    return norm_k == norm_a


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_bisme_pa(candidate):
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    if any(modifications.values()):
        return False
    if cls == 'BisMePA' and subclass in ('diacyl', 'alkyl-acyl', 'alkenyl-acyl', None):
        return True
    if cls == 'BisMeLPA' and subclass in ('monoacyl', 'lyso', None):
        return True
    return False


def parse_comp(val):
    if not val:
        return None
    val = re.sub(r'^[OP]-', '', str(val))
    m = re.match(r'^(\d+):(\d+)', val)
    if m:
        return int(m.group(1)), int(m.group(2))
    return None


def calculate_sum_comp(binding):
    c_tot = 0
    db_tot = 0
    for v in binding.values():
        parsed = parse_comp(v)
        if not parsed:
            return None
        c_tot += parsed[0]
        db_tot += parsed[1]
    return f"{c_tot}:{db_tot}"


def evaluate_bisme_pa_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('BisMePA review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {
            'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
            'scope': profile.get('scope'), 'status': 'no_saved_candidates',
            'candidates': [], 'supported_structure_level': 'unresolved',
            'preferred_candidate_id': None, 'engine_top_candidate_id': None,
            'recommended_top_candidate_id': None,
            'decision': 'no_saved_candidates', 'ranking_action': 'preserve',
            'original_ranking_preserved': True, 'pairwise_comparisons': [],
            'new_confidence_score': None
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
        cid, adduct = c['candidate_id'], c.get('adduct')
        branch = graph['adduct_branches'].get(adduct)
        usable = interpretations[cid]
        cls = c.get('class_key')
        is_lyso = (cls == 'BisMeLPA')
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
        
        # PHYSICAL AXIOM: BisMeLPA is strictly monoacyl (fa-chain=1). BisMePA is diacyl (fa-chain=2).
        monoacyl_violation = is_lyso and (len(binding) > 1 or 'R2' in binding or 'sn2' in binding)
        if is_lyso:
            exact_chains = len(binding) == 1 and all(re.fullmatch(r'\d+:\d+', str(v)) for v in binding.values()) and not monoacyl_violation
        else:
            exact_chains = len(binding) == 2 and all(re.fullmatch(r'\d+:\d+', str(v)) for v in binding.values())

        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            site = entry.get('site')
            val = entry.get('value')
            if is_lyso and site in ('R2', 'sn2'):
                continue
            if refs and origin != 'candidate_enumeration_only':
                if origin == 'composition_balance_inference':
                    continue
                elif origin in ('direct_observation', 'precursor_transition_inference',
                                'shared_observation_and_composition_inference'):
                    valid = any(part.get('site') == site and (part.get('value') == val or part.get('value') == str(val))
                                for eid in refs for alias in usable[eid]
                                if alias.get('semantic', {}).get('semantic_status') != 'unresolved'
                                for part in alias.get('structure_contributions', []))
                    if not valid and any(_product_matches(alias.get('product_key'), 'R1-H') or
                                         _product_matches(alias.get('product_key'), 'R2-H') or
                                         _product_matches(alias.get('product_key'), 'R1-OH') or
                                         _product_matches(alias.get('product_key'), 'R2-OH') or
                                         _product_matches(alias.get('product_key'), '[M+Na]-R1') or
                                         _product_matches(alias.get('product_key'), '[M+Na]-R2') or
                                         _product_matches(alias.get('product_key'), '[M+NH4]-NH3-R1') or
                                         _product_matches(alias.get('product_key'), '[M+NH4]-NH3-R2')
                                         for eid in refs for alias in usable[eid]):
                        valid = True
                else:
                    valid = False
                if valid:
                    supported_entries.append({**entry, 'evidence_ids': sorted(refs)})
                    chain_refs.update(refs)

        # Single physical peak cannot establish two different chains
        values_by_peak = {}
        for entry in supported_entries:
            for eid in entry['evidence_ids']:
                values_by_peak.setdefault(eid, set()).add(entry['value'])
        ambiguous_peaks = {eid for eid, values in values_by_peak.items() if len(values) > 1}
        supported_entries = [{**entry, 'evidence_ids': sorted(set(entry['evidence_ids']) - ambiguous_peaks)}
                             for entry in supported_entries if set(entry['evidence_ids']) - ambiguous_peaks]
        chain_refs = {eid for entry in supported_entries for eid in entry['evidence_ids']}

        # Direct chain discovery from usable product interpretations
        if branch:
            for eid, aliases in usable.items():
                if eid in ambiguous_peaks:
                    continue
                for item in aliases:
                    pkey = item.get('product_key')
                    if _product_matches(pkey, 'R1-H') or _product_matches(pkey, 'R1-OH') or _product_matches(pkey, '[M+Na]-R2') or _product_matches(pkey, '[M+NH4]-NH3-R2'):
                        r1_val = binding.get('R1')
                        if r1_val and not any(e['site'] == 'R1' for e in supported_entries):
                            supported_entries.append({'site': 'R1', 'value': r1_val, 'origin': 'direct_observation', 'evidence_ids': [eid]})
                            chain_refs.add(eid)
                    if not is_lyso and (_product_matches(pkey, 'R2-H') or _product_matches(pkey, 'R2-OH') or _product_matches(pkey, '[M+Na]-R1') or _product_matches(pkey, '[M+NH4]-NH3-R1')):
                        r2_val = binding.get('R2')
                        if r2_val and not any(e['site'] == 'R2' for e in supported_entries):
                            supported_entries.append({'site': 'R2', 'value': r2_val, 'origin': 'direct_observation', 'evidence_ids': [eid]})
                            chain_refs.add(eid)

        # Mass balance inference for diacyl BisMePA (not for monoacyl)
        if not is_lyso:
            observed_sites = {e['site'] for e in supported_entries}
            if precursor_ok:
                if 'R1' in observed_sites and 'R2' not in observed_sites:
                    r2_val = binding.get('R2')
                    if r2_val:
                        r1_eids = [eid for e in supported_entries if e['site'] == 'R1' for eid in e['evidence_ids']]
                        supported_entries.append({'site': 'R2', 'value': r2_val, 'origin': 'composition_balance_inference',
                                                  'evidence_ids': sorted(r1_eids), 'dependency_sites': ['R1']})
                elif 'R2' in observed_sites and 'R1' not in observed_sites:
                    r1_val = binding.get('R1')
                    if r1_val:
                        r2_eids = [eid for e in supported_entries if e['site'] == 'R2' for eid in e['evidence_ids']]
                        supported_entries.append({'site': 'R1', 'value': r1_val, 'origin': 'composition_balance_inference',
                                                  'evidence_ids': sorted(r2_eids), 'dependency_sites': ['R2']})

        chain_sites = {e.get('site') for e in supported_entries}
        if is_lyso:
            chains_ok = exact_chains and ('R1' in chain_sites or 'sn1' in chain_sites) and not monoacyl_violation
        else:
            chains_ok = exact_chains and chain_sites == set(binding) and all(
                e.get('value') == binding.get(e.get('site')) for e in supported_entries)

        scope_ok = _is_bisme_pa(c) and branch is not None and not monoacyl_violation
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable' or monoacyl_violation
        conditions = {
            'scope': scope_ok and not incompatible,
            'precursor': precursor_ok,
            'class': class_ok,
            'chains': chains_ok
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
            raise ValueError('invalid cyclic BisMePA decision graph')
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
            'class': state(class_status, cls if scope_ok else c.get('class_key'), class_refs,
                           ('derivatized_dimethylphosphate_supported',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(),
                                     ('exact_chain_values_support_composition',)),
            'unordered_chain_composition': state(chain_status, binding if chains_ok else None, chain_refs,
                                                  ('unordered_chains_supported',)),
            'molecular_species': state(chain_status, binding if chains_ok else None, chain_refs,
                                        ('unordered_chains_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_supported_by_bisme_pa_method',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_bisme_pa_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_bisme_pa_method',))
        }

        all_refs = class_refs | chain_refs
        all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}
        coelution_status = ('closed_loop_verified' if chains_ok and all(
            eid in all_peaks and all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'unresolved_shared_signals' if any(
            eid in all_peaks and not all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'not_assessed')

        results.append({
            'candidate_id': cid, 'name': c.get('name'), 'class_key': cls,
            'subclass_key': c.get('subclass_key'),
            'adduct_hypothesis': adduct, 'adduct_diagnostic_keys': sorted(matched_diag_keys),
            'supported_structure_level': level, 'structure_levels': per_level,
            'coelution_assessment': {'status': coelution_status},
            'method_coverage': 'covered' if scope_ok else 'not_covered',
            'has_chain_support': bool(chain_refs),
            'candidate_retained': True,
            'precursor_hypothesis': state('mass_consistent' if precursor_ok else c.get('precursor_agreement', {}).get('status', 'not_verified'), composition),
            'class_evidence_ids': sorted(class_refs),
            'chain_evidence_ids': sorted(chain_refs), 'chain_evidence': supported_entries,
            'value': c.get('structure_support', {}).get('chain_composition' if level == 'molecular_species'
                      else 'sum_composition', {}).get('value'), 'decision_trace': trace
        })

    pairs = []
    preferred_id = None
    for ai, a in enumerate(results):
        for b in results[ai + 1:]:
            better = None
            reason = 'no_validated_discriminating_evidence'
            dimension = 'unresolved'
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov and not b_cov:
                better = None
                reason = 'neither_candidate_covered_by_bisme_pa_method'
            elif a_cov and not b_cov:
                bisme_cand = a
                other_cand = b
                b_class = other_cand.get('class_key', '')
                is_underivatized = b_class not in ('BisMePA', 'BisMeLPA')
                bisme_class_ok = bisme_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                bisme_prec_ok = bisme_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                bisme_chain_ok = bisme_cand.get('has_chain_support', False)
                if (bisme_class_ok or bisme_chain_ok) and bisme_prec_ok and is_underivatized:
                    better = a['candidate_id']
                    reason = 'bisme_pa_diagnostic_evidence_superior_to_underivatized_competitor'
                    dimension = 'derivatization_diagnostic_discrimination'
            elif b_cov and not a_cov:
                bisme_cand = b
                other_cand = a
                a_class = other_cand.get('class_key', '')
                is_underivatized = a_class not in ('BisMePA', 'BisMeLPA')
                bisme_class_ok = bisme_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                bisme_prec_ok = bisme_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                bisme_chain_ok = bisme_cand.get('has_chain_support', False)
                if (bisme_class_ok or bisme_chain_ok) and bisme_prec_ok and is_underivatized:
                    better = b['candidate_id']
                    reason = 'bisme_pa_diagnostic_evidence_superior_to_underivatized_competitor'
                    dimension = 'derivatization_diagnostic_discrimination'
            else:
                # Both covered
                a_level = a['supported_structure_level']
                b_level = b['supported_structure_level']
                level_order = {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0}
                if level_order.get(a_level, 0) > level_order.get(b_level, 0):
                    better = a['candidate_id']
                    reason = 'higher_structure_level_supported_by_evidence'
                    dimension = 'structure_level'
                elif level_order.get(b_level, 0) > level_order.get(a_level, 0):
                    better = b['candidate_id']
                    reason = 'higher_structure_level_supported_by_evidence'
                    dimension = 'structure_level'
            pairs.append({'candidate_a': a['candidate_id'], 'candidate_b': b['candidate_id'],
                          'better_candidate': better, 'reason': reason, 'dimension': dimension})

    covered_results = [r for r in results if r['method_coverage'] == 'covered']
    if covered_results:
        # Prioritize candidate with highest structure level and evidence
        covered_results.sort(key=lambda r: (
            {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0}.get(r['supported_structure_level'], 0),
            len(r['chain_evidence_ids']),
            len(r['class_evidence_ids'])
        ), reverse=True)
        preferred_id = covered_results[0]['candidate_id']
    else:
        preferred_id = candidates[0]['candidate_id']

    original_top_id = candidates[0]['candidate_id']
    ranking_action = 'preserve'
    if preferred_id != original_top_id:
        preferred_res = next((r for r in results if r['candidate_id'] == preferred_id), None)
        orig_res = next((r for r in results if r['candidate_id'] == original_top_id), None)
        if preferred_res and preferred_res['method_coverage'] == 'covered':
            if not orig_res or orig_res['method_coverage'] != 'covered' or (
                {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0}.get(preferred_res['supported_structure_level'], 0) >
                {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0}.get(orig_res.get('supported_structure_level'), 0)
            ):
                ranking_action = 'recommend_rerank'

    top_res = next((r for r in results if r['candidate_id'] == preferred_id), results[0])
    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'reviewed',
        'candidates': results,
        'supported_structure_level': top_res['supported_structure_level'],
        'preferred_candidate_id': preferred_id,
        'engine_top_candidate_id': original_top_id,
        'recommended_top_candidate_id': preferred_id if ranking_action == 'recommend_rerank' else original_top_id,
        'decision': 'rerank' if ranking_action == 'recommend_rerank' else 'preserve',
        'ranking_action': ranking_action,
        'original_ranking_preserved': (ranking_action == 'preserve'),
        'pairwise_comparisons': pairs,
        'new_confidence_score': 0.95 if top_res['supported_structure_level'] == 'molecular_species' else 0.80 if top_res['supported_structure_level'] == 'sum_composition' else 0.50
    }
