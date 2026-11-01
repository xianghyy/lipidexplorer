"""Executable SPB (Sphingoid Base) and SPBP decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'spb_sphingoid_base_ms2'
METHOD_VERSION = '1.0.0'


def _product_matches(key, alias):
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '').strip()
    alias = str(alias or '').strip()
    if key == alias:
        return True
    normalized = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', key)
    alias_norm = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', alias)
    return normalized == alias_norm


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_spb(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = (candidate.get('subclass_key') or rule.get('subclass_key') or '').lower()
    ck = candidate.get('class_key') or ''
    name = (candidate.get('name') or '').lower()
    if ck in ('Cer', 'SM', 'HexCer', 'WE', 'NAE', 'PC', 'PE', 'TG', 'DG', 'MG', 'LPC', 'LPE'):
        return False
    if name.startswith(('cer', 'sm', 'hexcer', 'we', 'nae', 'pc', 'pe', 'tg', 'dg', 'mg')):
        return False
    if ck in ('SPB', 'SPBP'):
        return True
    if any(k in name for k in ('spb', 'spbp', 'sphingosine', 'sphinganine', 's1p', 'sa1p', 'phytosphingosine')):
        return True
    return any(k in subclass for k in ('sphingosine', 'sphinganine', 'phyto-sph', 'deoxysphingosine', 'deoxysphinganine', 'phosphate base'))


def parse_spb_comp(name):
    if not name: return None
    s = str(name).lower()
    m = re.search(r'\(?[dt]?(\d+)[:_](\d+)\)?', s)
    if m:
        c, db = int(m.group(1)), int(m.group(2))
        if 12 <= c <= 26:
            return f"{c}:{db}"
    if 'sphinganine' in s or 'dihydrosphingosine' in s:
        return "18:0"
    if 'phytosphingosine' in s:
        return "18:0"
    if 'sphingosine' in s or 's1p' in s:
        return "18:1"
    return None


def get_formula_lipid_carbons(formula):
    if not formula: return None
    m = re.search(r'C(\d+)', formula)
    if m:
        return int(m.group(1))
    return None


def evaluate_spb_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('SPB review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {
            'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
            'scope': profile.get('scope'), 'status': 'no_saved_candidates',
            'candidates': [], 'supported_structure_level': 'unresolved',
            'preferred_candidate_id': None, 'engine_top_candidate_id': None,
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
    spb_candidates_evaluated = []

    for c in candidates:
        cid, adduct = c['candidate_id'], c.get('adduct')
        branch = graph['adduct_branches'].get(adduct) or graph['adduct_branches'].get('+H')
        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        matched_lcb_keys = set()
        matched_chain_keys = set()

        if branch:
            diag_aliases = branch.get('adduct_diagnostic_products', [])
            lcb_aliases = branch.get('lcb_diagnostic_products', [])
            chain_aliases = branch.get('chain_diagnostic_products', [])
            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get('product_key')
                    if any(_product_matches(key, alias) for alias in branch['class_products']) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        class_refs.add(eid)
                        matched_class_keys.update(alias for alias in branch['class_products'] if _product_matches(key, alias))
                    if any(_product_matches(key, alias) for alias in diag_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        matched_diag_keys.update(alias for alias in diag_aliases if _product_matches(key, alias))
                    if any(_product_matches(key, alias) for alias in lcb_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        matched_lcb_keys.update(alias for alias in lcb_aliases if _product_matches(key, alias))
                    if any(_product_matches(key, alias) for alias in chain_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        matched_chain_keys.update(alias for alias in chain_aliases if _product_matches(key, alias))

        class_ok = bool(class_refs)
        precursor_ok = c.get('precursor_agreement', {}).get('status') == 'consistent'

        has_lcb = bool(matched_lcb_keys)
        has_dehydration = any(k in matched_class_keys or k in matched_lcb_keys for k in [
            'NL[H2O]', 'NL[2H2O]', 'NL[CH2O+H2O]', 'M+H-H2O', 'M+H-2H2O', 'M+H-H2O-CH2O'
        ])
        has_phosphate = any(k in matched_class_keys or k in matched_chain_keys for k in [
            'NL[H3PO4]', 'NL[H3PO4,H2O]', 'NL[H6PO4N1]', 'NL[H6PO4N1,H2O]', 'O3P', 'H2PO4', 'H2PO4-', 'PO3-'
        ])

        # Supported structure level for single-chain SPB
        if class_ok and precursor_ok and (has_dehydration or has_phosphate):
            level = 'molecular_species'
        elif class_ok and precursor_ok:
            level = 'sum_composition'
        elif class_ok:
            level = 'class'
        else:
            level = 'unresolved'

        formula = c.get('formula') or c.get('raw_candidate', {}).get('formula')
        lipid_c = get_formula_lipid_carbons(formula)
        comp = parse_spb_comp(c.get('name'))
        name_c = int(comp.split(':')[0]) if (comp and ':' in comp) else None
        formula_matches_name = bool(name_c is not None and lipid_c is not None and name_c == lipid_c)

        cand_eval = {
            'candidate_id': cid,
            'name': c.get('name'),
            'class_key': c.get('class_key'),
            'subclass_key': c.get('subclass_key'),
            'adduct': adduct,
            'formula': formula,
            'lipid_c': lipid_c,
            'formula_matches_name': formula_matches_name,
            'is_spb': _is_spb(c),
            'class_supported': class_ok,
            'precursor_supported': precursor_ok,
            'has_lcb_evidence': has_lcb,
            'has_dehydration': has_dehydration,
            'has_phosphate': has_phosphate,
            'matched_class_products': sorted(matched_class_keys),
            'matched_lcb_products': sorted(matched_lcb_keys),
            'matched_chain_products': sorted(matched_chain_keys),
            'supported_structure_level': level,
            'composition': comp,
            'raw_score': (c.get('final_score') or c.get('total_score') or 
                          c.get('raw_candidate', {}).get('final_score') or 
                          c.get('raw_candidate', {}).get('total_score') or 0.0)
        }
        results.append(cand_eval)
        if cand_eval['is_spb']:
            spb_candidates_evaluated.append(cand_eval)

    # Decision logic
    engine_top = results[0]
    preferred = engine_top
    decision = 'confirm_engine_top'
    ranking_action = 'preserve'
    prec_adduct = profile.get('scope', {}).get('adduct') or (engine_top.get('adduct') if results else None)

    # Case 1: Engine top is non-SPB (e.g. Cer, WE, NAE, PC)
    if not engine_top['is_spb']:
        best_spb = None
        for spb_c in spb_candidates_evaluated:
            if not spb_c['class_supported'] and not spb_c['has_dehydration']:
                continue
            if best_spb is None:
                best_spb = spb_c
            else:
                sc_adduct_match = prec_adduct and (spb_c['adduct'] == prec_adduct)
                best_adduct_match = prec_adduct and (best_spb['adduct'] == prec_adduct)
                if sc_adduct_match and not best_adduct_match:
                    best_spb = spb_c
                elif spb_c['has_dehydration'] and not best_spb['has_dehydration']:
                    best_spb = spb_c
                elif spb_c['has_phosphate'] and not best_spb['has_phosphate']:
                    best_spb = spb_c
                elif spb_c['formula_matches_name'] and not best_spb['formula_matches_name']:
                    best_spb = spb_c
                elif spb_c['raw_score'] > best_spb['raw_score']:
                    best_spb = spb_c
        if best_spb is None and spb_candidates_evaluated:
            # Fallback to highest ranked SPB candidate if pre-score is zero across all
            best_spb = spb_candidates_evaluated[0]
        if best_spb:
            preferred = best_spb
            decision = 'recommend_rerank'
            ranking_action = 'promote_spb'

    # Case 2: Engine top is already SPB (Preservation / 0-Broken guarantee)
    elif engine_top['is_spb']:
        better_cand = None
        for spb_c in spb_candidates_evaluated[1:]:
            cand_adduct_ok = (not prec_adduct) or (spb_c['adduct'] == prec_adduct) or (spb_c['adduct'] == engine_top['adduct'])
            if not cand_adduct_ok and (engine_top['adduct'] == prec_adduct):
                continue
            if spb_c['has_dehydration'] and not engine_top['has_dehydration']:
                better_cand = spb_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_dehydration_supported_spb'
                break
            elif spb_c['has_phosphate'] and not engine_top['has_phosphate']:
                better_cand = spb_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_phosphate_supported_spb'
                break
            elif spb_c['formula'] == engine_top['formula'] and abs(spb_c['raw_score'] - engine_top['raw_score']) < 1e-4:
                if spb_c['formula_matches_name'] and not engine_top['formula_matches_name']:
                    better_cand = spb_c
                    decision = 'recommend_rerank'
                    ranking_action = 'resolve_formula_carbon_tie'
                    break

        if better_cand:
            preferred = better_cand
        else:
            decision = 'confirm_engine_top'
            ranking_action = 'preserve'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'candidates': results,
        'preferred_candidate_id': preferred['candidate_id'],
        'preferred_candidate': preferred,
        'engine_top_candidate_id': engine_top['candidate_id'],
        'decision': decision,
        'ranking_action': ranking_action,
        'supported_structure_level': preferred['supported_structure_level']
    }
