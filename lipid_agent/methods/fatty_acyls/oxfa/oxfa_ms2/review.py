"""Executable Oxidized Fatty Acids (OxFA) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'oxfa_ms2'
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


def _is_oxfa(candidate):
    rule = candidate.get('rule_context') or {}
    class_key = candidate.get('class_key') or rule.get('class_key')
    name = candidate.get('name') or ''
    if class_key == 'OxFA':
        return True
    if name.startswith('OxFA(') or name.startswith('OxFA '):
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


def evaluate_oxfa_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('OxFA review requires a saved candidate profile')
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

        class_refs = set()
        matched_class_keys = set()
        oxidation_loss_refs = set()
        diag_refs = set()
        forbidden_refs = set()

        if branch:
            loss_aliases = branch.get('oxidation_loss_products', [])
            forbidden_aliases = branch.get('forbidden_products', [])
            diag_prefixes = branch.get('diagnostic_prefixes', ['diag_'])

            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get('product_key', '')
                    sem_status = item.get('semantic', {}).get('semantic_status')
                    if sem_status == 'unresolved':
                        continue

                    # Class products match
                    if any(_product_matches(key, alias) for alias in branch['class_products']):
                        class_refs.add(eid)
                        matched_class_keys.update(alias for alias in branch['class_products'] if _product_matches(key, alias))

                    # Oxidation loss match
                    if any(_product_matches(key, alias) for alias in loss_aliases):
                        oxidation_loss_refs.add(eid)

                    # Diagnostic fragment match
                    if any(key.startswith(pfx) for pfx in diag_prefixes):
                        diag_refs.add(eid)

                    # Forbidden products check
                    if any(_product_matches(key, alias) for alias in forbidden_aliases):
                        forbidden_refs.add(eid)

        class_ok = (bool(class_refs) and (not branch or not branch.get('required_any') or
                    any(req in matched_class_keys for req in branch['required_any']))) if branch else False
        precursor_ok = c.get('precursor_agreement', {}).get('status') == 'consistent'

        # PHYSICAL AXIOM 1: OxFA is strictly single-chain
        binding = c.get('chain_bindings') or {}
        has_multichain = len(binding) > 1 or any(k in binding for k in ('R2', 'R3', 'R4'))

        # Check coverage
        is_ox = _is_oxfa(c)
        if not is_ox:
            coverage = 'not_covered'
            status = 'unresolved'
            levels = {
                'class': {'status': 'unresolved', 'evidence_references': []},
                'sum_composition': {'status': 'unresolved', 'evidence_references': []},
                'molecular_species': {'status': 'unresolved', 'evidence_references': []}
            }
        elif has_multichain or forbidden_refs:
            coverage = 'covered'
            status = 'rejected'
            levels = {
                'class': {'status': 'rejected', 'evidence_references': []},
                'sum_composition': {'status': 'rejected', 'evidence_references': []},
                'molecular_species': {'status': 'rejected', 'evidence_references': []}
            }
        else:
            coverage = 'covered'
            # Structure level determination
            class_supported = class_ok and precursor_ok
            sum_comp_supported = class_supported and bool(oxidation_loss_refs)
            species_supported = sum_comp_supported and bool(diag_refs)

            if species_supported:
                status = 'molecular_species'
            elif sum_comp_supported:
                status = 'sum_composition'
            elif class_supported:
                status = 'class'
            else:
                status = 'unresolved'

            levels = {
                'class': {
                    'status': 'supported' if class_supported else 'unresolved',
                    'evidence_references': sorted(class_refs)
                },
                'sum_composition': {
                    'status': 'supported' if sum_comp_supported else 'unresolved',
                    'evidence_references': sorted(oxidation_loss_refs)
                },
                'molecular_species': {
                    'status': 'supported' if species_supported else 'unresolved',
                    'evidence_references': sorted(diag_refs)
                }
            }

        # Quality scoring
        diag_score = len(diag_refs) * 20.0
        loss_score = len(oxidation_loss_refs) * 10.0
        base_score = float(c.get('final_score') or c.get('total_score') or c.get('score') or 0.0)
        review_score = (base_score + diag_score + loss_score) if is_ox and not has_multichain and not forbidden_refs else 0.0

        results.append({
            'candidate_id': cid,
            'name': c.get('name'),
            'class_key': c.get('class_key'),
            'subclass_key': c.get('subclass_key'),
            'method_coverage': coverage,
            'status': status,
            'precursor_agreement': c.get('precursor_agreement', {}).get('status'),
            'class_rule_consistent': class_ok,
            'structure_levels': levels,
            'single_chain_axiom_passed': not has_multichain,
            'forbidden_evidence_found': bool(forbidden_refs),
            'oxidation_losses_count': len(oxidation_loss_refs),
            'diagnostic_fragments_count': len(diag_refs),
            'review_score': review_score
        })

    # Determine overall supported level and preferred candidate
    covered = [r for r in results if r['method_coverage'] == 'covered' and r['status'] != 'rejected']
    if any(r['status'] == 'molecular_species' for r in covered):
        overall_level = 'molecular_species'
    elif any(r['status'] == 'sum_composition' for r in covered):
        overall_level = 'sum_composition'
    elif any(r['status'] == 'class' for r in covered):
        overall_level = 'class'
    else:
        overall_level = 'unresolved'

    # Reranking / arbitration logic
    engine_top = candidates[0]['candidate_id'] if candidates else None
    top_result = next((r for r in results if r['candidate_id'] == engine_top), None)

    # Sort covered candidates by review score and evidence quality
    def _rank_key(item):
        st_priority = {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0, 'rejected': -1}
        return (
            st_priority.get(item['status'], 0),
            item['diagnostic_fragments_count'],
            item['oxidation_losses_count'],
            item['review_score']
        )

    best_candidate = None
    if covered:
        best_candidate = max(covered, key=_rank_key)

    top_is_covered_oxfa = (
        top_result is not None
        and top_result['method_coverage'] == 'covered'
        and top_result['single_chain_axiom_passed']
        and not top_result['forbidden_evidence_found']
    )
    top_has_solid_oxidation = top_is_covered_oxfa and top_result['status'] in ('molecular_species', 'sum_composition')

    pairwise = []
    if top_has_solid_oxidation:
        # Top 1 is already an OxFA with verified oxidation evidence!
        # Do not cause intra-class isomer oscillation without chiral chromatography; preserve top 1!
        action = 'preserve'
        preferred_id = engine_top
        preserved = True
    elif best_candidate and engine_top and best_candidate['candidate_id'] != engine_top:
        # Top 1 is a non-OxFA competitor (WE, TG, PS, MG, FA) or lacks verified oxidation evidence
        st_priority = {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0, 'rejected': -1}
        top_level = st_priority.get(top_result['status'], 0) if top_result else 0
        best_level = st_priority.get(best_candidate['status'], 0)

        if (not top_is_covered_oxfa) or (best_level > top_level):
            action = 'recommend_rerank'
            preferred_id = best_candidate['candidate_id']
            preserved = False
            pairwise.append({
                'challenger_id': best_candidate['candidate_id'],
                'top_id': engine_top,
                'outcome': 'challenger_preferred',
                'reason': 'challenger possesses specific oxidized fatty acid fragmentation and diagnostic evidence'
            })
        else:
            action = 'preserve'
            preferred_id = engine_top
            preserved = True
    else:
        action = 'preserve'
        preferred_id = engine_top
        preserved = True

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'reviewed',
        'supported_structure_level': overall_level,
        'preferred_candidate_id': preferred_id,
        'engine_top_candidate_id': engine_top,
        'decision': 'supported' if overall_level in ('molecular_species', 'sum_composition', 'class') else 'unresolved',
        'ranking_action': action,
        'original_ranking_preserved': preserved,
        'candidates': results,
        'pairwise_comparisons': pairwise,
        'new_confidence_score': best_candidate['review_score'] if best_candidate else None
    }
