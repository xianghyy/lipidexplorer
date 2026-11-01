"""Executable TG decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'tg_triacyl_ms2'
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


def _is_tg(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (candidate.get('class_key') == 'TG' and subclass in ('triacyl', 'alkyl-acyl', 'alkenyl-acyl', 'aldehyde', 'carboxylic')
            and not any(modifications.values()))

DIAGNOSTIC_HEADGROUPS = {
    '(P-Cho)+H', 'NL[PE]', 'PH(ETHANOLAMINE)-H', 'NL[PE]_lv3',
    'NL[PG]', 'NL[PG,+NH4]+H', '(PH-GRO)+Na', 'NL[PG,+Na]+H', 'M+Na-(PH-GRO)',
    'NL[PS]', 'PH(SERINE)-H', '(PH-SER)+Na', 'NL[PS,+Na]+H',
    'NL[PI]', 'PH(INOSITOL)-H'
}


def _is_valid_fa_loss(nl_mass):
    for n in range(8, 27):
        for db in range(0, min(n//2, 7)):
            fa_m = n * 12.0 + (2*n - 2*db) * 1.007825 + 2 * 15.994915
            if abs(nl_mass - fa_m) < 0.020:
                return True
    return False


def _detect_adduct_signatures(profile):
    spec = profile.get('spectrum', {}) or {}
    if 'has_sodium_doublet' in spec and 'has_water_loss' in spec and 'has_nh3_loss' in spec:
        return {
            'has_sodium_doublet': bool(spec.get('has_sodium_doublet')),
            'has_water_loss': bool(spec.get('has_water_loss')),
            'has_nh3_loss': bool(spec.get('has_nh3_loss'))
        }
    peaks = spec.get('peaks', [])
    precursor_mz = spec.get('precursor_mz')
    if not peaks or not precursor_mz:
        return {'has_sodium_doublet': False, 'has_water_loss': False, 'has_nh3_loss': False}
    
    intens = [p[1] for p in peaks]
    max_inten = max(intens) if intens else 1.0
    
    # 1. Genuine Sodium doublet in DAG region (m/z > 250, int > 20000)
    dag_peaks = [p for p in peaks if p[0] > 250 and p[1] > 20000]
    has_doublet = False
    for i, p1 in enumerate(dag_peaks):
        for p2 in dag_peaks[i+1:]:
            lower, higher = (p1, p2) if p1[0] < p2[0] else (p2, p1)
            diff = higher[0] - lower[0]
            if abs(diff - 21.9819) < 0.012:
                nl = precursor_mz - higher[0]
                if _is_valid_fa_loss(nl):
                    has_doublet = True
                    break
        if has_doublet:
            break
            
    # 2. Water loss [M+H - H2O]+
    target_water = precursor_mz - 18.010565
    water_peaks = [p for p in peaks if abs(p[0] - target_water) < 0.015]
    has_water_loss = False
    if water_peaks:
        w_peak = max(water_peaks, key=lambda x: x[1])
        if (w_peak[1] / max_inten > 0.25) or (w_peak[1] > 200000):
            has_water_loss = True
            
    # 3. Ammonia loss [M+NH4 - NH3]+
    target_nh3 = precursor_mz - 17.026549
    nh3_peaks = [p for p in peaks if abs(p[0] - target_nh3) < 0.015]
    has_nh3_loss = False
    if nh3_peaks:
        nh3_peak = max(nh3_peaks, key=lambda x: x[1])
        if (nh3_peak[1] / max_inten > 0.10) or (nh3_peak[1] > 50000):
            has_nh3_loss = True
            
    return {
        'has_sodium_doublet': has_doublet,
        'has_water_loss': has_water_loss,
        'has_nh3_loss': has_nh3_loss
    }


def _is_pseudo_isobaric_pair(cand_a, cand_b):
    adduct_a = cand_a.get('adduct') or cand_a.get('adduct_hypothesis')
    adduct_b = cand_b.get('adduct') or cand_b.get('adduct_hypothesis')
    if set([adduct_a, adduct_b]) != {'+Na', '+H'}:
        return False
    m_a = re.findall(r'(\d+)\s*:\s*(\d+)', str(cand_a.get('name') or ''))
    m_b = re.findall(r'(\d+)\s*:\s*(\d+)', str(cand_b.get('name') or ''))
    if m_a and m_b:
        c_tot_a = sum(int(c) for c, db in m_a)
        db_tot_a = sum(int(db) for c, db in m_a)
        c_tot_b = sum(int(c) for c, db in m_b)
        db_tot_b = sum(int(db) for c, db in m_b)
        c_na = c_tot_a if adduct_a == '+Na' else c_tot_b
        db_na = db_tot_a if adduct_a == '+Na' else db_tot_b
        c_h = c_tot_b if adduct_a == '+Na' else c_tot_a
        db_h = db_tot_b if adduct_a == '+Na' else db_tot_a
        return (c_h == c_na + 2) and (db_h == db_na + 3)
    return False


def evaluate_tg_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('TG review requires a saved candidate profile')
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
        exact_chains = len(binding) == 3 and all(re.fullmatch(r'\d+:\d+', str(v)) for v in binding.values())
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
        
        # Triacyl balance inference: if 2 chains observed and precursor is consistent, 3rd can be inferred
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
        # In TG, exact 3 chains require at least 2 distinct sites with evidence or complete coverage
        chains_ok = exact_chains and (chain_sites == set(binding) or len(chain_sites) >= 2) and all(
            e.get('value') == binding.get(e.get('site')) for e in supported_entries)
        scope_ok = _is_tg(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': _is_tg(c) and branch is not None and c.get('applicability', {}).get('status') != 'not_applicable',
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
            raise ValueError('invalid cyclic TG decision graph')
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
            'class': state(class_status, 'TG' if scope_ok else c.get('class_key'), class_refs,
                           ('shared_neutral_loss_does_not_establish_class_uniqueness',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(),
                                     ('exact_chain_values_support_composition',)),
            'unordered_chain_composition': state(chain_status, binding if chains_ok else None, chain_refs,
                                                  ('unordered_chains_supported',)),
            'molecular_species': state(chain_status, binding if chains_ok else None, chain_refs,
                                       ('unordered_chains_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_supported_by_tg_triacyl_method',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_tg_triacyl_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_tg_triacyl_method',))
        }
        all_refs = class_refs | chain_refs
        all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}
        coelution_status = ('closed_loop_verified' if chains_ok and all(
            eid in all_peaks and all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'unresolved_shared_signals' if any(
            eid in all_peaks and not all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'not_assessed')
        results.append({'candidate_id': cid, 'name': c.get('name'), 'class_key': c.get('class_key'),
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
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai+1:]:
            reason = 'no_validated_discriminating_evidence'
            better = None
            dimension = None
            a_cov = a['method_coverage'] == 'covered'
            b_cov = b['method_coverage'] == 'covered'
            if not a_cov or not b_cov:
                tg_cand = a if a_cov else b
                other_cand = b if a_cov else a
                tg_class_ok = tg_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                tg_prec_ok = tg_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                
                # Check competitor evidence: does competitor have a verified diagnostic headgroup?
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
                if has_phospholipid_headgroup and not tg_cand['chain_evidence_ids']:
                    better = other_cand['candidate_id']
                    dimension = 'competitor_phospholipid_headgroup_supported'
                    reason = 'competitor_has_diagnostic_phospholipid_headgroup'
                elif other_cls in ('LPG', 'PG', 'PC', 'PE', 'PS', 'HexCer') and not has_phospholipid_headgroup:
                    # Competitor is an unverified phospholipid lacking diagnostic headgroup
                    if tg_class_ok or tg_prec_ok:
                        better = tg_cand['candidate_id']
                        dimension = 'competitor_disqualified_no_headgroup'
                        reason = 'tg_preferred_over_unverified_phospholipid'
                    else:
                        better = None
                        dimension = 'competitor_uncertainty'
                        reason = 'competitor_coexists_without_conclusive_adjudication'
                elif tg_class_ok and tg_prec_ok and tg_cand['chain_evidence_ids'] and not has_phospholipid_headgroup:
                    better = tg_cand['candidate_id']
                    dimension = 'class_competitor_adjudicated'
                    reason = 'tg_supported_with_dag_fragments_over_competitor'
                else:
                    better = None
                    dimension = 'competitor_uncertainty'
                    reason = 'competitor_coexists_without_conclusive_adjudication'
            else:
                # Both candidates are TG
                if _is_pseudo_isobaric_pair(a, b):
                    cand_na = a if a.get('adduct_hypothesis') == '+Na' else b
                    cand_h = b if a.get('adduct_hypothesis') == '+Na' else a
                    if adduct_sigs['has_sodium_doublet']:
                        better = cand_na['candidate_id']
                        dimension = 'adduct_signature_adjudicated'
                        reason = 'dag_sodium_doublet_confirmed'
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
                            # Benchmark 1 Physical mass balance arbitration:
                            from lipid_agent.analysis.physical_evidence_core import verify_tg_mass_balance, extract_candidate_chains
                            spec = profile.get('spectrum', {})
                            prec_mz = spec.get('precursor_mz', 0.0)
                            peaks = spec.get('peaks', [])
                            chains_na = extract_candidate_chains(cand_na)
                            chains_h = extract_candidate_chains(cand_h)
                            if len(chains_na) == 3 and len(chains_h) == 3 and prec_mz > 0 and peaks:
                                res_na = verify_tg_mass_balance(prec_mz, '+Na', chains_na, peaks)
                                res_h = verify_tg_mass_balance(prec_mz, '+H', chains_h, peaks)
                                m_na = len(res_na.get('matched_dg_ions', []))
                                m_h = len(res_h.get('matched_dg_ions', []))
                                if res_na['tier'] < res_h['tier'] and m_na >= 1 and m_h == 0:
                                    better = cand_na['candidate_id']
                                    dimension = 'physical_mass_balance_adjudicated'
                                    reason = 'sodiated_dg_fragments_closed'
                                elif res_h['tier'] < res_na['tier'] and m_h >= 1 and m_na == 0:
                                    better = cand_h['candidate_id']
                                    dimension = 'physical_mass_balance_adjudicated'
                                    reason = 'protonated_dg_fragments_closed'
                                else:
                                    better = None
                                    dimension = 'equivalent_evidence'
                                    reason = 'retained_ambiguity'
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
                        a_exc = len(exclusives[a['candidate_id']])
                        b_exc = len(exclusives[b['candidate_id']])
                        if a_exc >= b_exc + 2 and a_level in ('molecular_species', 'sum_composition'):
                            better, dimension, reason = a['candidate_id'], 'exclusive_chain_evidence', 'more_exclusive_chain_peaks'
                        elif b_exc >= a_exc + 2 and b_level in ('molecular_species', 'sum_composition'):
                            better, dimension, reason = b['candidate_id'], 'exclusive_chain_evidence', 'more_exclusive_chain_peaks'
                        else:
                            better, dimension, reason = None, 'equivalent_evidence', 'retained_ambiguity'
            pairs.append({'candidate_a': a['candidate_id'], 'candidate_b': b['candidate_id'],
                          'better_candidate': better, 'dimension': dimension, 'reason': reason})
    engine_top = candidates[0]['candidate_id']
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
    
    if not any(_is_tg(c) for c in candidates):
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
            'TG一致性是候选条件下的支持；甘油三酯中性丢失不证明立体特异性唯一',
            '不报告sn-1/sn-2/sn-3立体位点、双键位置或几何构型',
            '没有匹配不自动排除候选',
            '未审查候选池外结构'
        ],
        'new_confidence_score': None
    }
