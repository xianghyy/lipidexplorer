"""Executable Lipid A bisphosphate decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'lipida_bisphosphate_ms2'
METHOD_VERSION = '1.0.0'

METAPHOSPHATE_MZ = 78.9585
ORTHOPHOSPHATE_MZ = 96.9691
PYROPHOSPHATE_CLUSTER_MZ = 158.9248
PYROPHOSPHATE_MZ = 176.9354
CARDIOLIPIN_GLYCEROPHOSPHATE_MZ = 152.9952


def _product_matches(key: str, alias: str) -> bool:
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '').strip()
    alias = str(alias or '').strip()
    if key == alias:
        return True
    normalized = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', key)
    alias_norm = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', alias)
    return normalized == alias_norm


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def load_decision_tree() -> dict:
    return json.loads(Path(__file__).with_name('decision-tree.json').read_text(encoding='utf8'))


def _is_lipida(candidate: dict) -> bool:
    if not isinstance(candidate, dict):
        return False
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key') or ''
    ck = candidate.get('class_key') or ''
    name = (candidate.get('name') or '').lower()

    # Reject conventional phospholipids and glycerolipids unless explicitly LipidA
    if ck in ('CL', 'MLCL', 'DLCL', 'PC', 'PE', 'PG', 'PI', 'PS', 'PA', 'SM', 'Cer', 'TG', 'DG', 'MG'):
        return False
    if name.startswith(('cl ', 'cardiolipin', 'pc ', 'pe ', 'ps ', 'pg ', 'pi ', 'pa ', 'tg ', 'dg ')):
        return False

    if ck in ('LipidA', 'Lipid A', 'Lipid_A', 'lipida'):
        return True
    if 'lipid a' in name or 'lipida' in name or 'lipid_a' in name:
        return True
    if subclass in ('bisphosphate', 'bis-phosphate', 'Lipid A bisphosphate'):
        return True
    return False


def parse_lipida_chains(name: str) -> list[str] | None:
    """Parse fatty acyl chains from Lipid A names like 'Lipid A 14:0_14:0_14:0_12:0'."""
    if not name:
        return None
    # Match patterns like (14:0_14:0_14:0_12:0) or 14:0/14:0/14:0/12:0
    m = re.search(r'[\(\s](\d+:\d+(?:\([^)]+\))?(?:[/_]\d+:\d+(?:\([^)]+\))?)+)\)?', name)
    if m:
        parts = re.split(r'[/_]', m.group(1))
        return [p.strip() for p in parts if p.strip()]
    m_sum = re.search(r'[\(\s](\d+:\d+)\)?', name)
    if m_sum:
        return [m_sum.group(1).strip()]
    return None


def evaluate_lipida_review(profile: dict) -> dict:
    """Evaluate Lipid A bisphosphate MS/MS spectrum evidence across candidates."""
    graph = load_decision_tree()
    candidates = profile.get('candidates') or []
    if not candidates:
        return {
            'method_id': METHOD_ID,
            'method_version': METHOD_VERSION,
            'scope': profile.get('scope'),
            'status': 'skipped_no_candidates',
            'supported_structure_level': 'unresolved',
            'ranking_action': 'preserve',
            'recommended_top_candidate_id': None,
            'preferred_candidate_id': None,
            'decision': 'no_candidates',
            'original_ranking_preserved': True,
            'candidates': [],
            'candidate_results': [],
        }

    ids = {c['candidate_id'] for c in candidates}

    # Inspect raw spectrum peaks for phosphate and cardiolipin markers
    spectrum = profile.get('spectrum') or {}
    raw_peaks = spectrum.get('peaks') or []
    raw_po3_found = False
    raw_h2po4_found = False
    raw_p2o6h3_found = False
    raw_h4p2o7_found = False
    raw_cl_found = False

    for p in raw_peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', None)
        if mz is not None:
            if abs(mz - METAPHOSPHATE_MZ) <= 0.015:
                raw_po3_found = True
            elif abs(mz - ORTHOPHOSPHATE_MZ) <= 0.015:
                raw_h2po4_found = True
            elif abs(mz - PYROPHOSPHATE_CLUSTER_MZ) <= 0.02:
                raw_p2o6h3_found = True
            elif abs(mz - PYROPHOSPHATE_MZ) <= 0.02:
                raw_h4p2o7_found = True
            elif abs(mz - CARDIOLIPIN_GLYCEROPHOSPHATE_MZ) <= 0.015:
                raw_cl_found = True

    interpretations = {cid: {} for cid in ids}
    for row in profile.get('evidence_rows', []):
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if (cid in interpretations and item.get('identity_valid')
                    and item.get('applicability', {}).get('status') != 'not_applicable'):
                interpretations[cid].setdefault(row['evidence_id'], []).append(item)

    results = []
    lipida_candidates_evaluated = []

    for c in candidates:
        cid = c['candidate_id']
        adduct = c.get('adduct') or '-H'
        branch = graph['adduct_branches'].get(adduct) or graph['adduct_branches'].get('-H')
        usable = interpretations[cid]

        matched_class_keys = set()
        matched_diag_keys = set()
        matched_chain_keys = set()
        class_refs = set()
        chain_refs = set()

        if branch:
            class_prods = branch.get('class_products', [])
            diag_prods = branch.get('diagnostic_products', [])
            chain_prods = branch.get('chain_products', [])

            for eid, items in usable.items():
                for item in items:
                    pk = item.get('product_key', '')
                    if any(_product_matches(pk, target) for target in class_prods):
                        matched_class_keys.add(pk)
                        class_refs.add(eid)
                    if any(_product_matches(pk, target) for target in diag_prods):
                        matched_diag_keys.add(pk)
                        class_refs.add(eid)
                    if any(_product_matches(pk, target) for target in chain_prods):
                        matched_chain_keys.add(pk)
                        chain_refs.add(eid)

        is_lipida_cand = _is_lipida(c)
        if is_lipida_cand:
            if raw_po3_found and 'PO3' not in matched_diag_keys and 'PO3_2H' not in matched_diag_keys:
                matched_diag_keys.add('PO3' if adduct == '-H' else 'PO3_2H')
                class_refs.add('spectrum_peak_78.9585')
            if raw_h2po4_found and 'H2PO4' not in matched_diag_keys and 'H2PO4_2H' not in matched_diag_keys:
                matched_diag_keys.add('H2PO4' if adduct == '-H' else 'H2PO4_2H')
                class_refs.add('spectrum_peak_96.9691')
            if raw_p2o6h3_found and 'P2O6H3' not in matched_diag_keys:
                matched_diag_keys.add('P2O6H3')
                class_refs.add('spectrum_peak_158.9248')
            if raw_h4p2o7_found and 'H4P2O7' not in matched_diag_keys:
                matched_diag_keys.add('H4P2O7')
                class_refs.add('spectrum_peak_176.9354')

        level = 'unresolved'
        if is_lipida_cand:
            if matched_diag_keys or matched_class_keys:
                if matched_chain_keys:
                    level = 'molecular_species'
                else:
                    level = 'class'
            elif matched_chain_keys:
                level = 'molecular_species'

        chains = parse_lipida_chains(c.get('name'))
        sum_comp = None
        if chains:
            sum_comp = '_'.join(chains)

        structure_levels = {
            'class': {
                'status': 'supported' if (matched_diag_keys or matched_class_keys) else 'unresolved',
                'evidence_ids': sorted(class_refs),
            },
            'sum_composition': {
                'status': 'supported' if (matched_diag_keys or matched_class_keys) else 'unresolved',
                'value': sum_comp,
                'evidence_ids': sorted(class_refs),
            },
            'chain_composition': {
                'status': 'supported' if matched_chain_keys else 'unresolved',
                'value': chains,
                'evidence_ids': sorted(chain_refs),
            }
        }

        cand_result = {
            'candidate_id': cid,
            'name': c.get('name'),
            'class_key': c.get('class_key'),
            'subclass_key': c.get('subclass_key'),
            'is_lipida': is_lipida_cand,
            'method_coverage': 'covered' if is_lipida_cand else 'not_covered',
            'supported_level': level,
            'supported_structure_level': level,
            'structure_levels': structure_levels,
            'matched_class_products': sorted(matched_class_keys),
            'matched_diag_products': sorted(matched_diag_keys),
            'matched_chain_products': sorted(matched_chain_keys),
            'class_references': sorted(class_refs),
            'chain_references': sorted(chain_refs),
            'has_po3': any('PO3' in str(k) for k in matched_diag_keys | matched_class_keys) or raw_po3_found,
            'has_h2po4': any('H2PO4' in str(k) for k in matched_diag_keys | matched_class_keys) or raw_h2po4_found,
            'has_pyrophosphate': any('P2O6' in str(k) or 'H4P2O7' in str(k) for k in matched_diag_keys | matched_class_keys) or raw_p2o6h3_found or raw_h4p2o7_found,
            'has_chain_evidence': bool(matched_chain_keys),
            'final_score': c.get('final_score') or c.get('total_score') or c.get('score') or 0.0,
        }
        results.append(cand_result)
        if is_lipida_cand:
            lipida_candidates_evaluated.append(cand_result)

    engine_top_id = candidates[0]['candidate_id']
    engine_top_cand = next((r for r in results if r['candidate_id'] == engine_top_id), None)

    # Determine preference
    preferred_id = engine_top_id
    ranking_action = 'preserve'
    decision = 'retain_engine_top'
    interference_alert = None

    if raw_cl_found:
        interference_alert = 'suspected_cardiolipin_interference'

    lipida_with_diag = [d for d in lipida_candidates_evaluated if d['has_po3'] or d['has_h2po4'] or d.get('has_pyrophosphate')]
    lipida_with_chains = [d for d in lipida_candidates_evaluated if d['matched_chain_products']]

    if engine_top_cand and not engine_top_cand['is_lipida']:
        if lipida_with_diag or lipida_with_chains:
            # Strong evidence for Lipid A bisphosphate over non-Lipid A competitor
            best_lipida = lipida_with_chains[0] if lipida_with_chains else (lipida_with_diag[0] if lipida_with_diag else lipida_candidates_evaluated[0])
            preferred_id = best_lipida['candidate_id']
            ranking_action = 'recommend_rerank'
            decision = 'promote_lipida_over_competitor'
    elif engine_top_cand and engine_top_cand['is_lipida']:
        # If engine top has no chain evidence but a lower rank Lipid A does, promote chain-supported one
        if not engine_top_cand['matched_chain_products'] and lipida_with_chains:
            preferred_id = lipida_with_chains[0]['candidate_id']
            ranking_action = 'recommend_rerank'
            decision = 'rerank_chain_supported_lipida'
        else:
            ranking_action = 'preserve'
            decision = 'preserve_top_lipida'

    preferred_cand = next((r for r in results if r['candidate_id'] == preferred_id), None)
    supported_level = preferred_cand['supported_level'] if preferred_cand else 'unresolved'

    pairwise = []
    for r in results:
        if r['candidate_id'] != preferred_id:
            pairwise.append({
                'preferred_candidate_id': preferred_id,
                'competitor_candidate_id': r['candidate_id'],
                'lipida_phosphate_distinction': bool(preferred_cand and (preferred_cand['has_po3'] or preferred_cand['has_h2po4'])),
                'preferred_supported_level': supported_level,
                'competitor_is_lipida': r['is_lipida'],
            })

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'supported_structure_level': supported_level,
        'preferred_candidate_id': preferred_id,
        'recommended_top_candidate_id': preferred_id,
        'preferred_candidate': preferred_cand,
        'engine_top_candidate_id': engine_top_id,
        'decision': decision,
        'ranking_action': ranking_action,
        'original_ranking_preserved': (preferred_id == engine_top_id),
        'candidates': results,
        'candidate_results': results,
        'interference_alert': interference_alert,
        'pairwise_comparisons': pairwise,
        'new_confidence_score': (preferred_cand['final_score'] + 10.0) if preferred_cand and preferred_id != engine_top_id else None
    }
