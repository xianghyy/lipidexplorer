"""Executable Digalactosylmonoacylglycerol (DGMG) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dgmg_monoacyl_ms2'
METHOD_VERSION = '1.0.0'

DIAGNOSTIC_PHOSPHOLIPID_HEADGROUPS = {
    'Phosphocholine', 'Choline', 'Choline_phosphate', 'PC_headgroup',
    'C5H15NO4P', 'C5H14NO4P', 'C5H13NO',
    'NL[141]', 'NL[C2H8NO4P]', 'PE_headgroup', 'PH(ETHANOLAMINE)-H',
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


def _is_dgmg(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (candidate.get('class_key') == 'DGMG' and subclass in ('Digalactosylmonoacylglycerol', 'monoacyl', 'DGMG', 'Glycosylmonoradylglycerols')
            and not any(modifications.values()))


def _detect_adduct_signatures(profile: dict) -> dict:
    """Analyze MS2 spectrum for characteristic adduct signatures in DGMG."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    precursor_mz = spectrum.get('precursor_mz', 0.0)
    
    has_hex_loss = False
    has_gal_cation = False
    has_gal_gro_cation = False
    has_deacylated_backbone = False
    has_deacylated_minus_gal = False
    
    if precursor_mz > 0 and peaks:
        for p in peaks:
            mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)
            diff = precursor_mz - mz
            # Neutral loss of hexose (162 Da) or Hex+NH3 (179 Da)
            if abs(diff - 162.053) < 0.05 or abs(diff - 179.079) < 0.05:
                has_hex_loss = True
            if abs(mz - 163.060) < 0.05:
                has_gal_cation = True
            elif abs(mz - 253.092) < 0.05:
                has_gal_gro_cation = True
            elif abs(mz - 413.130) < 0.05 or abs(mz - 431.140) < 0.05:
                has_deacylated_backbone = True
            elif abs(mz - 251.077) < 0.05 or abs(mz - 269.088) < 0.05:
                has_deacylated_minus_gal = True
                
    return {
        'has_hex_loss': has_hex_loss,
        'has_gal_cation': has_gal_cation,
        'has_gal_gro_cation': has_gal_gro_cation,
        'has_deacylated_backbone': has_deacylated_backbone,
        'has_deacylated_minus_gal': has_deacylated_minus_gal
    }


def evaluate_dgmg_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('DGMG review requires a saved candidate profile')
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
        exact_chains = len(binding) == 1 and all(re.fullmatch(r'\d+:\d+', str(v)) for v in binding.values())
        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            if refs and origin != 'candidate_enumeration_only':
                if origin in ('direct_observation', 'precursor_transition_inference',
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
        
        chain_sites = {e.get('site') for e in supported_entries}
        chains_ok = exact_chains and chain_sites == set(binding) and all(
            e.get('value') == binding.get(e.get('site')) for e in supported_entries)
        scope_ok = _is_dgmg(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': _is_dgmg(c) and branch is not None and c.get('applicability', {}).get('status') != 'not_applicable',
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
            raise ValueError('invalid cyclic DGMG decision graph')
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
            'class': state(class_status, 'DGMG' if scope_ok else c.get('class_key'), class_refs,
                           ('digalactosyl_monoacylglycerol_headgroup_consistent',)),
            'sum_composition': state(sum_status, composition, (class_refs | chain_refs) if sum_status == 'supported_conditionally' else set(),
                                     ('exact_chain_values_support_composition',)),
            'unordered_chain_composition': state(chain_status, binding if chains_ok else None, chain_refs,
                                                  ('single_chain_supported',)),
            'molecular_species': state(chain_status, binding if chains_ok else None, chain_refs,
                                       ('single_chain_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_supported_by_dgmg_method',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_dgmg_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_dgmg_method',))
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
                dgmg_cand = a if a_cov else b
                other_cand = b if a_cov else a
                dgmg_class_ok = dgmg_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                dgmg_prec_ok = dgmg_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                
                other_cid = other_cand['candidate_id']
                other_usable = interpretations.get(other_cid, {})
                has_phospholipid_headgroup = False
                for eid, aliases in other_usable.items():
                    for item in aliases:
                        pk = str(item.get('product_key') or '')
                        if pk in DIAGNOSTIC_PHOSPHOLIPID_HEADGROUPS:
                            has_phospholipid_headgroup = True
                            break
                    if has_phospholipid_headgroup:
                        break
                
                other_cls = other_cand.get('class_key', '')
                if has_phospholipid_headgroup and not dgmg_cand['chain_evidence_ids']:
                    better = other_cand['candidate_id']
                    dimension = 'competitor_phospholipid_headgroup_supported'
                    reason = 'competitor_has_diagnostic_phospholipid_headgroup'
                elif other_cls in ('TG', 'DG', 'MG', 'OxTG', 'ASM', 'SM', 'PC', 'PE', 'PS', 'PG', 'PI', 'PA', 'HexCer', 'MGDG', 'DGDG', 'SQDG', 'LPC', 'LPE', 'LPS', 'LPA', 'LPI', 'LPG', 'CL', 'MLCL', 'DLCL', 'OxPA', 'OxPG', 'OxPE', 'OxPC') and not has_phospholipid_headgroup:
                    # Competitor is non-DGMG lacking headgroup
                    has_dgmg_evidence = (bool(dgmg_cand['chain_evidence_ids']) or bool(dgmg_cand['class_evidence_ids'])
                                         or adduct_sigs.get('has_hex_loss') or adduct_sigs.get('has_gal_cation')
                                         or adduct_sigs.get('has_gal_gro_cation') or adduct_sigs.get('has_deacylated_backbone')
                                         or adduct_sigs.get('has_deacylated_minus_gal'))
                    if (dgmg_class_ok or dgmg_prec_ok) and has_dgmg_evidence:
                        better = dgmg_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'dgmg_supported_with_digalactosyl_or_chain_fragments_over_competitor'
                    elif dgmg_class_ok and dgmg_prec_ok:
                        better = dgmg_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = 'dgmg_precursor_and_class_consistent_over_competitor'
                    else:
                        better = None
                        dimension = 'competitor_uncertainty'
                        reason = 'competitor_coexists_without_conclusive_adjudication'
                elif dgmg_class_ok and dgmg_prec_ok and (dgmg_cand['chain_evidence_ids'] or dgmg_cand['class_evidence_ids']):
                    better = dgmg_cand['candidate_id']
                    dimension = 'class_competitor_adjudicated'
                    reason = 'dgmg_preferred_over_competitor'
                else:
                    better = None
                    dimension = 'competitor_uncertainty'
                    reason = 'competitor_coexists_without_conclusive_adjudication'
            else:
                # Both candidates are DGMG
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
