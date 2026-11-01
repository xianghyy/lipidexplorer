"""Executable Tocopherol decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'tocopherol_ms2'
METHOD_VERSION = '1.0.0'

TOC_CLASSES = {'alpha-Tocopherol', 'gamma-Tocopherol', 'delta-Tocopherol', 'Tocopherol'}

DIAGNOSTIC_HEADGROUPS = {
    'Phosphocholine', 'Choline', 'Choline_phosphate', 'PC_headgroup',
    'C5H15NO4P', 'C5H14NO4P', 'C5H13NO',
    'NL[141]', 'NL[C2H8NO4P]', 'PE_headgroup',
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


def _is_tocopherol(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (candidate.get('class_key') in TOC_CLASSES and subclass in ('tocopherol', 'Tocopherol')
            and not any(modifications.values()))


def evaluate_tocopherol_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('Tocopherol review requires a saved candidate profile')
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

        scope_ok = _is_tocopherol(c) and branch is not None
        incompatible = c.get('applicability', {}).get('status') == 'not_applicable'
        conditions = {'scope': scope_ok and not incompatible,
                      'class': class_ok, 'precursor': precursor_ok}
        nodes = {n['id']: n for n in graph['nodes']}
        current, trace = graph['start'], []
        for _ in range(len(nodes)+1):
            node = nodes[current]
            if 'result' in node:
                level = node['result']
                break
            passed = conditions[node['check']]
            trace.append({'node_id': current, 'status': 'supported' if passed else 'insufficient',
                          'evidence_ids': sorted(class_refs if node['check'] == 'class' else [])})
            current = node['pass'] if passed else node['fail']
        else:
            raise ValueError('invalid cyclic Tocopherol decision graph')
        if incompatible:
            level = 'unresolved'

        def state(status, value=None, refs=(), reasons=()):
            return {'status': status, 'value': value, 'evidence_ids': sorted(refs),
                    'reason_codes': list(reasons)}
        unavailable = 'method_not_covered' if not scope_ok else 'contradicted' if incompatible else 'unconfirmed'
        class_status = 'supported_conditionally' if scope_ok and not incompatible and class_ok else unavailable
        mol_status = ('supported' if class_status == 'supported_conditionally' and precursor_ok
                      else 'contradicted' if scope_ok and (incompatible or c.get('precursor_agreement', {}).get('status') == 'contradicted')
                      else unavailable)
        per_level = {
            'class': state(class_status, c.get('class_key') if scope_ok else None, class_refs,
                           ('chroman_ring_diagnostic',)),
            'sum_composition': state(mol_status, c.get('name'), class_refs,
                                     ('tocopherol_intact_mass_consistent',)),
            'molecular_species': state(mol_status, c.get('name'), class_refs,
                                       ('tocopherol_isomer_methyl_pattern_supported',)),
            'sn_position': state('unconfirmed', None, (), ('not_applicable_for_non_acyl_lipid',)),
            'double_bond_position': state('unconfirmed', None, (), ('not_supported_by_tocopherol_method',)),
            'double_bond_geometry': state('unconfirmed', None, (), ('not_supported_by_tocopherol_method',))
        }
        all_refs = class_refs
        all_peaks = {row['evidence_id']: row for row in profile.get('evidence_rows', [])}
        coelution_status = ('closed_loop_verified' if class_ok and all(
            eid in all_peaks and all_peaks[eid].get('profile', {}).get('clean') for eid in all_refs)
            else 'not_assessed')
        results.append({'candidate_id': cid, 'name': c.get('name'), 'class_key': c.get('class_key'),
                        'rank': c.get('rank', 99),
                        'adduct_hypothesis': adduct, 'adduct_diagnostic_keys': sorted(matched_diag_keys),
                        'supported_structure_level': level, 'structure_levels': per_level,
                        'coelution_assessment': {'status': coelution_status},
                        'method_coverage': 'covered' if scope_ok else 'not_covered',
                        'candidate_retained': True,
                        'precursor_hypothesis': state('mass_consistent' if precursor_ok else c.get('precursor_agreement', {}).get('status', 'not_verified'), c.get('name')),
                        'class_evidence_ids': sorted(class_refs),
                        'chain_evidence_ids': [], 'chain_evidence': [],
                        'value': c.get('name'), 'decision_trace': trace})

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
                toc_cand = a if a_cov else b
                other_cand = b if a_cov else a
                toc_class_ok = toc_cand['structure_levels']['class']['status'] == 'supported_conditionally'
                toc_prec_ok = toc_cand['precursor_hypothesis']['status'] == 'mass_consistent'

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
                if has_phospholipid_headgroup and not toc_cand['class_evidence_ids']:
                    better = other_cand['candidate_id']
                    dimension = 'competitor_phospholipid_headgroup_supported'
                    reason = 'competitor_has_diagnostic_phospholipid_headgroup'
                elif other_cls in ('TG', 'DG', 'Cer', 'PC', 'PE', 'PI', 'PS', 'PG', 'SM', 'FA', 'WE'):
                    # Tocopherol requires diagnostic chroman ring to defeat competitor
                    if toc_class_ok and toc_prec_ok:
                        better = toc_cand['candidate_id']
                        dimension = 'class_competitor_adjudicated'
                        reason = f'tocopherol_chroman_ring_supported_over_{other_cls.lower()}'
                    else:
                        better = None
                        dimension = 'competitor_uncertainty'
                        reason = 'tocopherol_lacks_diagnostic_ring_to_defeat_competitor'
                elif toc_class_ok and toc_prec_ok:
                    better = toc_cand['candidate_id']
                    dimension = 'class_competitor_adjudicated'
                    reason = 'tocopherol_supported_over_competitor'
                else:
                    better = None
                    dimension = 'competitor_uncertainty'
                    reason = 'competitor_coexists_without_conclusive_adjudication'
            else:
                # Both candidates are Tocopherol (e.g. alpha vs gamma vs delta)
                a_level = a['supported_structure_level']
                b_level = b['supported_structure_level']
                order = ['unresolved', 'class', 'molecular_species']
                if order.index(a_level) > order.index(b_level):
                    better, dimension, reason = a['candidate_id'], 'structure_level', f"{a_level}_over_{b_level}"
                elif order.index(b_level) > order.index(a_level):
                    better, dimension, reason = b['candidate_id'], 'structure_level', f"{b_level}_over_{a_level}"
                else:
                    a_diag = len(a['adduct_diagnostic_keys'])
                    b_diag = len(b['adduct_diagnostic_keys'])
                    if a_diag > b_diag:
                        better, dimension, reason = a['candidate_id'], 'diagnostic_chroman_evidence', 'specific_chroman_isomer_peak'
                    elif b_diag > a_diag:
                        better, dimension, reason = b['candidate_id'], 'diagnostic_chroman_evidence', 'specific_chroman_isomer_peak'
                    else:
                        better, dimension, reason = None, 'equivalent_evidence', 'retained_ambiguity'
            pairs.append({'candidate_a': a['candidate_id'], 'candidate_b': b['candidate_id'],
                          'better_candidate': better, 'dimension': dimension, 'reason': reason})

    undefeated = [r['candidate_id'] for r in results if r['method_coverage'] == 'covered' and not any(
        p.get('better_candidate') and p['better_candidate'] != r['candidate_id']
        and r['candidate_id'] in (p.get('candidate_a'), p.get('candidate_b')) for p in pairs
    )]
    wins = {cid: sum(1 for p in pairs if p.get('better_candidate') == cid) for cid in ids}
    max_wins = max((wins[cid] for cid in undefeated), default=0)
    top_winners = [cid for cid in undefeated if wins[cid] == max_wins] if undefeated else []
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
        if not challenger_defeated_engine:
            preferred = engine_top

    levels = ['unresolved', 'class', 'molecular_species']
    highest = max((r['supported_structure_level'] for r in results), key=levels.index)

    if not any(_is_tocopherol(c) for c in candidates):
        status = 'no_applicable_candidate'
        ranking_action = 'preserve'
        decision = 'report_supported_levels'
    elif preferred and preferred != engine_top:
        status = 'better_supported_in_saved_pool'
        ranking_action = 'recommend_rerank'
        decision = 'recommend_rerank'
    elif preferred and preferred == engine_top:
        if any(r['candidate_id'] == engine_top and r['method_coverage'] == 'covered' for r in results):
            status = 'engine_top_confirmed'
            ranking_action = 'confirm_engine_top'
            decision = 'confirm_engine_top'
        else:
            status = 'retain_ambiguity' if len(candidates) > 1 else 'bounded_review'
            ranking_action = 'preserve'
            decision = 'retain_ambiguity'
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
        'pairwise_comparisons': pairs,
        'claim_limits': [
            'Tocopherol一致性是候选条件下的支持；Chroman环特征碎片确证甲基取代模式',
            '非酰基脂质：不报告任何脂肪酸链组成、sn立体位置或双键几何构型',
            '没有匹配不自动排除候选',
            '未审查候选池外结构'
        ],
        'new_confidence_score': None
    }
