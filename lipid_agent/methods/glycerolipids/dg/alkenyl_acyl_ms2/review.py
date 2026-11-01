"""Executable alkenylacylglycerol (DG alkenyl-acyl / DG(P-) / Plasmenyl-DG) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dg_alkenyl_acyl_ms2'
METHOD_VERSION = '1.0.0'

DIAGNOSTIC_PHOSPHOLIPID_HEADGROUPS = {
    'Phosphocholine', 'Choline', 'Choline_phosphate', 'PC_headgroup',
    'C5H15NO4P', 'C5H14NO4P', 'C5H13NO',
    'NL[141]', 'NL[C2H8NO4P]', 'PE_headgroup', 'PH(ETHANOLAMINE)-H',
    'NL[185]', 'NL[C3H7NO6P]', 'PS_headgroup',
    'Phosphoinositol', 'Inositol_phosphate', 'C6H10O8P', 'PI_headgroup',
    'NL[172]', 'NL[C3H9O6P]', 'PG_headgroup',
}

DIAGNOSTIC_SPHINGOID_BASES = {
    'd18:1', 'd18:0', 't18:0', 'd16:1', 'd17:1', 'd19:1',
    'LCB', 'Sphingosine', 'Sphinganine', 'Phytosphingosine',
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
    return False


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_dg_alkenyl_acyl(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    ck = candidate.get('class_key')
    name = str(candidate.get('name') or '')
    kid = str(candidate.get('class_keyID') or '')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    is_dgp = (ck == 'DG' and (subclass in ('alkenyl-acyl', 'alkenylacylglycerols', 'PlasmenylDG', 'DG(P-)', 'plasmenyl')
                              or 'P-' in name or 'P-' in kid or 'p-' in name or 'p-' in kid))
    return is_dgp and not any(modifications.values())


def evaluate_dg_alkenyl_acyl_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('DG alkenyl-acyl review requires a saved candidate profile')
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
            if cid in interpretations:
                interpretations[cid].setdefault(row['evidence_id'], []).append(item)
    all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}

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
        exact_chains = len(binding) == 2 and all(re.fullmatch(r'\d+:\d+', str(v).replace('P-', '').replace('p-', '')) for v in binding.values())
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
        # In plasmenyl lipids, sn-1 vinyl ether chain does not release carboxylate; observing sn-2 or both yields molecular species
        chains_ok = exact_chains and (chain_sites == set(binding) or ('R2' in chain_sites and len(chain_sites) >= 1) or ('sn2' in chain_sites))
        scope_ok = _is_dg_alkenyl_acyl(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': _is_dg_alkenyl_acyl(c) and branch is not None and c.get('applicability', {}).get('status') != 'not_applicable',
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
            raise ValueError('invalid cyclic DG alkenyl-acyl decision graph')
        if incompatible:
            level = 'unresolved'
        composition = ({'carbon': sum(int(str(v).replace('P-', '').split(':')[0]) for v in binding.values()),
                        'double_bonds': sum(int(str(v).replace('P-', '').split(':')[1]) for v in binding.values())}
                       if exact_chains else None)
        def state(status, value=None, refs=(), reasons=()):
            return {'status': status, 'value': value, 'evidence_ids': sorted(refs),
                    'reason_codes': list(reasons)}
        unavailable = 'method_not_covered' if not scope_ok else 'contradicted' if incompatible else 'unconfirmed'
        class_status = 'supported_conditionally' if scope_ok and not incompatible and class_ok else unavailable
        sum_status = ('supported_conditionally' if class_status == 'supported_conditionally' and precursor_ok and composition
                      else 'contradicted' if scope_ok and (incompatible or c.get('precursor_agreement', {}).get('status') == 'contradicted')
                      else unavailable)
        chain_status = ('supported' if scope_ok and not incompatible and chains_ok
                        else 'partial' if scope_ok and not incompatible and supported_entries
                        else 'contradicted' if scope_ok and (incompatible or c.get('precursor_agreement', {}).get('status') == 'contradicted')
                        else unavailable)
        species_status = ('supported' if scope_ok and not incompatible and chains_ok
                          else 'partial' if scope_ok and not incompatible and supported_entries
                          else 'contradicted' if scope_ok and (incompatible or c.get('precursor_agreement', {}).get('status') == 'contradicted')
                          else unavailable)
        adduct_hyp_status = ('supported' if scope_ok and not incompatible and matched_diag_keys
                             else 'mass_consistent' if scope_ok and not incompatible and precursor_ok
                             else 'contradicted' if incompatible else 'unconfirmed')
        results.append({
            'candidate_id': cid,
            'method_coverage': 'covered' if scope_ok else 'not_covered',
            'supported_structure_level': level,
            'precursor_hypothesis': {'adduct': adduct, 'status': 'mass_consistent' if precursor_ok else 'contradicted',
                                     'reason_codes': ['adduct_matches_dg_alkenyl_acyl_pattern'] if precursor_ok else ['precursor_mass_mismatch']},
            'adduct_hypothesis': {'adduct': adduct, 'status': adduct_hyp_status,
                                  'evidence_ids': sorted(class_refs),
                                  'reason_codes': ['adduct_diagnostic_product_observed'] if matched_diag_keys else ['mass_consistent_adduct_assignment']},
            'structure_levels': {
                'class': state(class_status, 'DG(P-)', class_refs, ['alkenylacylglycerol_backbone_consistent']),
                'sum_composition': state(sum_status, composition, class_refs, ['exact_chain_values_support_composition'] if composition else []),
                'unordered_chain_composition': state(chain_status, None, chain_refs, ['sn2_ester_cleavage_and_mass_balance_support_composition'] if chains_ok else []),
                'molecular_species': state(species_status, None, chain_refs, ['sn2_ester_cleavage_and_mass_balance_support_composition'] if chains_ok else []),
                'sn_position': state('unconfirmed', None, chain_refs, ['sn1_alkenyl_sn2_acyl_asymmetry_distinguished']),
                'double_bond_position': state('unconfirmed', None, (), ['not_supported_by_dg_alkenyl_acyl_method']),
                'double_bond_geometry': state('unconfirmed', None, (), ['not_supported_by_dg_alkenyl_acyl_method']),
            },
            'decision_trace': trace,
            'class_evidence_ids': sorted(class_refs),
            'chain_evidence_ids': sorted(chain_refs),
        })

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
                dgp_cand = a if a_cov else b
                other_cand = b if a_cov else a
                dgp_class_ok = dgp_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                dgp_prec_ok = dgp_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                
                other_cid = other_cand['candidate_id']
                other_usable = interpretations.get(other_cid, {})
                has_phospholipid_headgroup = False
                has_sphingoid_base = False
                for eid, aliases in other_usable.items():
                    for item in aliases:
                        pk = str(item.get('product_key') or '')
                        if pk in DIAGNOSTIC_PHOSPHOLIPID_HEADGROUPS:
                            has_phospholipid_headgroup = True
                        if any(lcb in pk for lcb in DIAGNOSTIC_SPHINGOID_BASES):
                            has_sphingoid_base = True
                
                other_cls = other_cand.get('class_key', '')
                if has_phospholipid_headgroup and not dgp_cand['chain_evidence_ids']:
                    better = other_cand['candidate_id']
                    dimension = 'competitor_phospholipid_headgroup_supported'
                    reason = 'competitor_has_diagnostic_phospholipid_headgroup'
                elif other_cls == 'Cer' and not has_sphingoid_base:
                    better = dgp_cand['candidate_id']
                    dimension = 'class_competitor_adjudicated'
                    reason = 'dgp_supported_over_ceramide_lacking_lcb'
                elif other_cls in ('TG', 'MG', 'OxTG', 'ASM', 'SM', 'PC', 'PE', 'PS', 'PG', 'PI', 'PA', 'HexCer', 'MGDG', 'DGDG', 'SQDG', 'SL', 'LPC', 'LPE', 'LPS', 'LPA', 'LPI', 'LPG', 'CL', 'MLCL', 'DLCL', 'OxPA', 'OxPG', 'OxPE', 'OxPC', 'Cer') and not has_phospholipid_headgroup and not has_sphingoid_base:
                    if dgp_class_ok and dgp_prec_ok and dgp_cand['chain_evidence_ids']:
                        better = dgp_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'dgp_sn2_ester_loss_and_precursor_supported_over_competitor'
                    elif dgp_prec_ok and dgp_cand['chain_evidence_ids']:
                        better = dgp_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'dgp_chain_fragments_supported_over_competitor'
                    elif dgp_class_ok and dgp_prec_ok:
                        better = dgp_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'dgp_precursor_and_backbone_consistent_over_competitor'
                    else:
                        better = None
                        dimension = 'competitor_uncertainty'
                        reason = 'competitor_coexists_without_conclusive_adjudication'
                elif dgp_class_ok and dgp_prec_ok and (dgp_cand['chain_evidence_ids'] or dgp_cand['class_evidence_ids']):
                    better = dgp_cand['candidate_id']
                    dimension = 'class_competitor_adjudicated'
                    reason = 'dgp_preferred_over_competitor'
                else:
                    better = None
                    dimension = 'competitor_uncertainty'
                    reason = 'competitor_coexists_without_conclusive_adjudication'
            else:
                # Both candidates are DG alkenyl-acyl
                cand_a_adduct = a.get('adduct_hypothesis', {}).get('adduct') or a.get('adduct')
                cand_b_adduct = b.get('adduct_hypothesis', {}).get('adduct') or b.get('adduct')
                spec_adduct = profile.get('spectrum', {}).get('adduct')
                if set([cand_a_adduct, cand_b_adduct]) == set(['+Na', '+H']) and spec_adduct == '+H':
                    cand_h = a if cand_a_adduct == '+H' else b
                    better, dimension, reason = cand_h['candidate_id'], 'adduct_compatibility', 'protonated_adduct_matches_experimental_precursor_over_sodiated'
                elif set([cand_a_adduct, cand_b_adduct]) == set(['+Na', '+H']) and spec_adduct == '+Na':
                    cand_na = a if cand_a_adduct == '+Na' else b
                    better, dimension, reason = cand_na['candidate_id'], 'adduct_compatibility', 'sodiated_adduct_matches_experimental_precursor_over_protonated'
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
                        
                        if len(a_only) >= len(b_only) + 1 and a_inten > b_inten:
                            better, dimension, reason = a['candidate_id'], 'exclusive_chain_evidence', 'more_exclusive_chain_peaks'
                        elif len(b_only) >= len(a_only) + 1 and b_inten > a_inten:
                            better, dimension, reason = b['candidate_id'], 'exclusive_chain_evidence', 'more_exclusive_chain_peaks'
                        elif a_inten > b_inten * 2.0 and len(a_only) > 0:
                            better, dimension, reason = a['candidate_id'], 'exclusive_chain_intensity', 'stronger_chain_fragments'
                        elif b_inten > a_inten * 2.0 and len(b_only) > 0:
                            better, dimension, reason = b['candidate_id'], 'exclusive_chain_intensity', 'stronger_chain_fragments'
                        else:
                            better, dimension, reason = None, 'equivalent_evidence', 'retained_ambiguity'
            pairs.append({'candidate_a': a['candidate_id'], 'candidate_b': b['candidate_id'],
                          'better_candidate': better, 'dimension': dimension, 'reason': reason})
                          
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
        'new_confidence_score': None
    }
