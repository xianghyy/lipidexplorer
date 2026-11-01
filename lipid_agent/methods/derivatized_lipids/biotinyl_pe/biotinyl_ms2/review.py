"""Executable BiotinylPE decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'biotinyl_pe_ms2'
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
    if norm_k == norm_a:
        return True
    # Normalize FA1/FA2 vs R1/R2
    norm_k2 = re.sub(r'FA([12])', r'R\1', norm_k)
    norm_a2 = re.sub(r'FA([12])', r'R\1', norm_a)
    return norm_k2 == norm_a2


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_biotinyl_pe(candidate):
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    if any(modifications.values()):
        return False
    return cls == 'BiotinylPE' and subclass in ('diacyl', None)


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


def evaluate_biotinyl_pe_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('BiotinylPE review requires a saved candidate profile')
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
            site = entry.get('site')
            val = entry.get('value')
            if refs and origin != 'candidate_enumeration_only':
                if origin == 'composition_balance_inference':
                    supported_entries.append({
                        'site': site, 'value': val,
                        'support': 'supported_conditionally',
                        'evidence_ids': sorted(refs),
                        'direct_observation': False,
                        'origin': origin
                    })
                else:
                    chain_refs.update(refs)
                    supported_entries.append({
                        'site': site, 'value': val,
                        'support': 'supported',
                        'evidence_ids': sorted(refs),
                        'direct_observation': True,
                        'origin': origin
                    })
        
        # Check usable interpretations for direct chain products
        if branch:
            for eid, aliases in usable.items():
                for item in aliases:
                    pk = item.get('product_key', '')
                    if any(_product_matches(pk, cp) for cp in branch.get('chain_products', [])):
                        chain_refs.add(eid)

        covered_sites = {e['site'] for e in supported_entries if e.get('direct_observation')}
        if not covered_sites and chain_refs:
            covered_sites = {'R1', 'R2'}

        inferred_needed = exact_chains and len(covered_sites) == 1
        if inferred_needed:
            missing_site = ('R1' if 'R2' in covered_sites else 'R2')
            if missing_site in binding:
                supported_entries.append({
                    'site': missing_site,
                    'value': binding[missing_site],
                    'support': 'supported_conditionally',
                    'evidence_ids': sorted(chain_refs),
                    'direct_observation': False,
                    'origin': 'composition_balance_inference'
                })
                covered_sites.add(missing_site)

        all_chains_supported = exact_chains and (covered_sites == {'R1', 'R2'})
        scope_ok = _is_biotinyl_pe(c) and branch is not None

        trace = []
        if not scope_ok:
            level = 'unresolved'
            trace.append({'node': 'scope', 'result': 'fail', 'reason': 'out_of_scope_or_unknown_adduct'})
        elif not class_ok:
            level = 'unresolved'
            trace.append({'node': 'class', 'result': 'fail', 'reason': 'missing_class_diagnostic_ions'})
        elif not precursor_ok:
            level = 'class'
            trace.append({'node': 'class', 'result': 'pass'})
            trace.append({'node': 'precursor', 'result': 'fail', 'reason': 'precursor_agreement_failed'})
        elif all_chains_supported:
            level = 'molecular_species'
            trace.append({'node': 'class', 'result': 'pass'})
            trace.append({'node': 'precursor', 'result': 'pass'})
            trace.append({'node': 'chains', 'result': 'pass'})
            trace.append({'node': 'molecular_species', 'result': 'pass'})
        else:
            level = 'sum_composition'
            trace.append({'node': 'class', 'result': 'pass'})
            trace.append({'node': 'precursor', 'result': 'pass'})
            trace.append({'node': 'chains', 'result': 'fail', 'reason': 'incomplete_chain_evidence'})
            trace.append({'node': 'sum_composition', 'result': 'pass'})

        def state(s, val, eids, reasons):
            d = {'status': s, 'evidence_ids': sorted(eids), 'reason_codes': list(reasons)}
            if val is not None:
                d['value'] = val
            return d

        reasons = []
        if not scope_ok:
            reasons.append('out_of_scope')
        if not class_ok:
            reasons.append('class_evidence_missing')
        if not precursor_ok:
            reasons.append('precursor_inconsistent')
        if level == 'sum_composition':
            reasons.append('chain_evidence_incomplete')

        sum_val = calculate_sum_comp(binding) if exact_chains else None
        chain_val = f"{binding.get('R1')}_{binding.get('R2')}" if exact_chains else None

        results.append({
            'candidate_id': cid,
            'name': c.get('name'),
            'class_key': cls,
            'subclass_key': c.get('subclass_key', 'diacyl'),
            'method_id': METHOD_ID,
            'method_coverage': 'covered' if scope_ok else 'uncovered',
            'supported_structure_level': level,
            'structure_levels': {
                'class': state('supported' if class_ok else 'unresolved', cls, class_refs, () if class_ok else ('class_evidence_missing',)),
                'sum_composition': state('supported' if level in ('sum_composition', 'molecular_species') else 'unresolved',
                                         f"BiotinylPE {sum_val}" if sum_val else None, class_refs | chain_refs, () if level in ('sum_composition', 'molecular_species') else ('sum_composition_not_resolved',)),
                'unordered_chain_composition': state('supported' if level == 'molecular_species' and not inferred_needed else 'supported_conditionally' if level == 'molecular_species' and inferred_needed else 'unresolved',
                                                     f"BiotinylPE {chain_val}" if chain_val else None, class_refs | chain_refs, () if level == 'molecular_species' else ('chains_not_fully_resolved',)),
                'sn_position': state('unconfirmed', None, (), ('not_supported_by_biotinyl_pe_method',)),
                'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_biotinyl_pe_method',)),
                'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_biotinyl_pe_method',))
            },
            'precursor_hypothesis': {
                'status': 'mass_consistent' if precursor_ok else 'mass_inconsistent',
                'precursor_mz': c.get('precursor_mz') or profile.get('precursor_mz')
            },
            'class_evidence_ids': sorted(class_refs),
            'matched_diagnostic_keys': sorted(matched_diag_keys),
            'has_chain_support': bool(chain_refs),
            'chain_evidence_ids': sorted(chain_refs),
            'chain_evidence': supported_entries,
            'reason_codes': reasons,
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
                reason = 'neither_candidate_covered_by_biotinyl_method'
            elif a_cov and not b_cov:
                biotin_cand = a
                other_cand = b
                b_class = other_cand.get('class_key', '')
                is_underivatized = b_class != 'BiotinylPE'
                biotin_class_ok = biotin_cand['structure_levels']['class']['status'] == 'supported'
                biotin_prec_ok = biotin_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                biotin_chain_ok = biotin_cand.get('has_chain_support', False)
                if (biotin_class_ok or biotin_chain_ok) and biotin_prec_ok and is_underivatized:
                    better = a['candidate_id']
                    reason = 'biotinyl_pe_diagnostic_evidence_superior_to_underivatized_competitor'
                    dimension = 'derivatization_diagnostic_discrimination'
            elif b_cov and not a_cov:
                biotin_cand = b
                other_cand = a
                a_class = other_cand.get('class_key', '')
                is_underivatized = a_class != 'BiotinylPE'
                biotin_class_ok = biotin_cand['structure_levels']['class']['status'] == 'supported'
                biotin_prec_ok = biotin_cand['precursor_hypothesis']['status'] == 'mass_consistent'
                biotin_chain_ok = biotin_cand.get('has_chain_support', False)
                if (biotin_class_ok or biotin_chain_ok) and biotin_prec_ok and is_underivatized:
                    better = b['candidate_id']
                    reason = 'biotinyl_pe_diagnostic_evidence_superior_to_underivatized_competitor'
                    dimension = 'derivatization_diagnostic_discrimination'
            else:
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
