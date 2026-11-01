"""Executable PS ether and plasmalogen decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'ps_ether_ms2'
METHOD_VERSION = '1.0.0'


def _product_matches(key, alias):
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '')
    alias = str(alias or '')
    if key == alias:
        return True
    norm_key = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', key)
    norm_alias = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', alias)
    return norm_key == norm_alias or norm_key == alias or key == norm_alias


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_ps_ether(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (candidate.get('class_key') == 'PS'
            and subclass in ('alkyl-acyl', 'alkenyl-acyl', 'EtherPS')
            and not any(modifications.values()))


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


def evaluate_ps_ether_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('PS ether review requires a saved candidate profile')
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
        
        # PHYSICAL AXIOM: An ether linkage (sn-1) CANNOT cleave as a free fatty acid carboxylate [R1COO]^- (R1-H)
        has_forbidden_sn1_carboxylate = False
        sn2_carboxylate_refs = set()
        ether_chain_refs = set()
        
        if branch:
            forbidden_aliases = branch.get('forbidden_products', [])
            sn2_aliases = branch.get('sn2_carboxylate_products', [])
            ether_aliases = branch.get('ether_chain_products', [])
            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get('product_key')
                    if any(_product_matches(key, alias) for alias in forbidden_aliases):
                        has_forbidden_sn1_carboxylate = True
                    if any(_product_matches(key, alias) for alias in sn2_aliases):
                        sn2_carboxylate_refs.add(eid)
                    if any(_product_matches(key, alias) for alias in ether_aliases):
                        ether_chain_refs.add(eid)

        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            site = entry.get('site')
            val = entry.get('value')
            
            # If site is R1 and claims direct carboxylate, physical violation
            if site == 'R1' and has_forbidden_sn1_carboxylate:
                continue
                
            if refs and origin != 'candidate_enumeration_only':
                if origin == 'composition_balance_inference':
                    continue
                elif origin in ('direct_observation', 'precursor_transition_inference',
                                'shared_observation_and_composition_inference'):
                    valid = any(part.get('site') == entry.get('site') and (
                                    part.get('value') == val or
                                    part.get('value') == f"O-{val}" or
                                    part.get('value') == f"P-{val}" or
                                    f"O-{part.get('value')}" == val or
                                    f"P-{part.get('value')}" == val
                                )
                                for eid in refs for alias in usable[eid]
                                if alias.get('semantic', {}).get('semantic_status') != 'unresolved'
                                for part in alias.get('structure_contributions', []))
                else:
                    valid = False
                if valid:
                    supported_entries.append({**entry, 'evidence_ids': sorted(refs)})
                    chain_refs.update(refs)

        # In negative mode, sn-2 carboxylate provides direct observation of R2
        # sn-1 ether chain can be observed via ether-LPA fragment OR inferred via precursor mass balance
        if bool(sn2_carboxylate_refs) and not any(e['site'] == 'R2' for e in supported_entries):
            r2_val = binding.get('R2')
            if r2_val:
                supported_entries.append({
                    'site': 'R2',
                    'value': r2_val,
                    'origin': 'direct_observation',
                    'evidence_ids': sorted(sn2_carboxylate_refs)
                })
                chain_refs.update(sn2_carboxylate_refs)
                
        if bool(ether_chain_refs) and not any(e['site'] == 'R1' for e in supported_entries):
            r1_val = binding.get('R1')
            if r1_val:
                supported_entries.append({
                    'site': 'R1',
                    'value': r1_val,
                    'origin': 'direct_observation',
                    'evidence_ids': sorted(ether_chain_refs)
                })
                chain_refs.update(ether_chain_refs)

        observed_sites = {e['site'] for e in supported_entries}
        # If R2 (ester) is directly observed and precursor is consistent, infer R1 via mass balance
        if 'R2' in observed_sites and 'R1' not in observed_sites and precursor_ok and not has_forbidden_sn1_carboxylate:
            r1_val = binding.get('R1')
            if r1_val:
                supported_entries.append({
                    'site': 'R1',
                    'value': r1_val,
                    'origin': 'composition_balance_inference',
                    'evidence_ids': sorted(sn2_carboxylate_refs),
                    'dependency_sites': ['R2']
                })
                observed_sites.add('R1')

        # In positive mode, LPS(R1)+H provides direct observation of R1
        if 'R1' in observed_sites and 'R2' not in observed_sites and precursor_ok:
            r2_val = binding.get('R2')
            if r2_val:
                supported_entries.append({
                    'site': 'R2',
                    'value': r2_val,
                    'origin': 'composition_balance_inference',
                    'evidence_ids': sorted(ether_chain_refs or class_refs),
                    'dependency_sites': ['R1']
                })
                observed_sites.add('R2')

        is_ps = _is_ps_ether(c)
        if not is_ps:
            chain_support = 'unsupported'
        elif observed_sites >= {'R1', 'R2'} and not has_forbidden_sn1_carboxylate:
            chain_support = 'supported'
        elif observed_sites:
            chain_support = 'partial'
        else:
            chain_support = 'unsupported'

        cls_stat = 'supported' if is_ps and class_ok else ('unresolved' if is_ps else 'unsupported')
        sum_stat = 'supported' if is_ps and precursor_ok and class_ok else ('unresolved' if is_ps else 'unsupported')

        results.append({
            'candidate_id': cid,
            'class_key': c.get('class_key'),
            'subclass_key': c.get('subclass_key'),
            'name': c.get('name'),
            'adduct': adduct,
            'method_coverage': 'covered' if is_ps else 'out_of_scope',
            'structure_levels': {
                'class': {'status': cls_stat, 'evidence_ids': sorted(class_refs)},
                'sum_composition': {'status': sum_stat, 'evidence_ids': sorted(class_refs)},
                'unordered_chain_composition': {'status': chain_support, 'evidence_ids': sorted(chain_refs)},
                'molecular_species': {'status': chain_support, 'evidence_ids': sorted(chain_refs)},
                'sn_position': {'status': 'unsupported', 'evidence_ids': []},
                'double_bond_position': {'status': 'unsupported', 'evidence_ids': []},
                'double_bond_geometry': {'status': 'unsupported', 'evidence_ids': []},
            },
            'has_forbidden_sn1_carboxylate': has_forbidden_sn1_carboxylate,
            'matched_chain_count': len(observed_sites),
            'chain_evidence': supported_entries,
        })

    def rank_score(res):
        c = next(x for x in candidates if x['candidate_id'] == res['candidate_id'])
        is_cov = 1 if res['method_coverage'] == 'covered' else 0
        lvl_map = {'supported': 3, 'partial': 2, 'unresolved': 1, 'unsupported': 0}
        mol_score = lvl_map.get(res['structure_levels']['molecular_species']['status'], 0)
        sum_score = lvl_map.get(res['structure_levels']['sum_composition']['status'], 0)
        forbidden_penalty = -10 if res['has_forbidden_sn1_carboxylate'] else 0
        orig_score = float(c.get('final_score') or c.get('total_score') or c.get('score') or 0.0)
        return (forbidden_penalty, is_cov, mol_score, sum_score, orig_score)

    sorted_res = sorted(results, key=rank_score, reverse=True)
    preferred_id = sorted_res[0]['candidate_id'] if sorted_res else None
    engine_top_id = candidates[0]['candidate_id'] if candidates else None
    
    # Check if preferred candidate defeats engine top
    preferred_res = next((r for r in results if r['candidate_id'] == preferred_id), None)
    engine_top_res = next((r for r in results if r['candidate_id'] == engine_top_id), None)

    ranking_action = 'preserve'
    if preferred_id != engine_top_id:
        if preferred_res and preferred_res['method_coverage'] == 'covered':
            if (not engine_top_res or engine_top_res['method_coverage'] != 'covered'
                    or engine_top_res['has_forbidden_sn1_carboxylate']
                    or preferred_res['structure_levels']['molecular_species']['status'] == 'supported'):
                ranking_action = 'promote_ps_ether'

    highest_level = 'unresolved'
    if preferred_res and preferred_res['method_coverage'] == 'covered':
        for lvl in ('molecular_species', 'sum_composition', 'class'):
            if preferred_res['structure_levels'][lvl]['status'] == 'supported':
                highest_level = lvl
                break

    pairwise = []
    if len(candidates) > 1 and preferred_res:
        for other in candidates:
            if other['candidate_id'] == preferred_id:
                continue
            other_res = next(r for r in results if r['candidate_id'] == other['candidate_id'])
            pairwise.append({
                'preferred_candidate_id': preferred_id,
                'competitor_candidate_id': other['candidate_id'],
                'reason': 'closed_chain_and_no_physical_violation' if not preferred_res['has_forbidden_sn1_carboxylate'] else 'score_tie',
                'preferred_status': preferred_res['structure_levels']['molecular_species']['status'],
                'competitor_status': other_res['structure_levels']['molecular_species']['status'],
            })

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'reviewed',
        'supported_structure_level': highest_level,
        'preferred_candidate_id': preferred_id,
        'engine_top_candidate_id': engine_top_id,
        'decision': ranking_action,
        'ranking_action': ranking_action,
        'original_ranking_preserved': (ranking_action == 'preserve'),
        'candidates': results,
        'pairwise_comparisons': pairwise,
        'new_confidence_score': 0.95 if highest_level == 'molecular_species' else 0.70
    }
