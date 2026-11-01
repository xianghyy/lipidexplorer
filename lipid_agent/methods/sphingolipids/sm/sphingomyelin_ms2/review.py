"""Executable SM (Sphingomyelin) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'sm_sphingomyelin_ms2'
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


def _is_sm(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    ck = candidate.get('class_key')
    name = candidate.get('name', '')
    if ck != 'SM' or name.startswith('LSM') or name.startswith('ASM'):
        return False
    return subclass in ('sphingomyelin', 'dihydrosphingomyelins', 'phytosphingomyelins', 'acyl', None, '')


def parse_sm_comp(name):
    if not name: return None
    m2 = re.search(r'[dt]?(\d+):(\d+)[^0-9/_-]*[/_\-][dt]?(\d+):(\d+)', name)
    if m2:
        c = int(m2.group(1)) + int(m2.group(3))
        db = int(m2.group(2)) + int(m2.group(4))
        return f"{c}:{db}"
    m = re.search(r'SM\s*\(?[dt]?(\d+):(\d+)', name)
    if m:
        c, db = int(m.group(1)), int(m.group(2))
        return f"{c}:{db}"
    return None


def get_sm_lcb_type(candidate: dict) -> str:
    """Detect candidate LCB base type: 'd18:1' (sphingosine), 'd18:0' (dihydrosphingosine), 't18:0' (phytosphingosine)."""
    name = (candidate.get("name") or "").lower()
    subclass = (candidate.get("subclass_key") or candidate.get("rule_context", {}).get("subclass_key") or "").lower()
    bindings = candidate.get("chain_bindings") or {}
    r1 = str(bindings.get("R1") or "").lower()
    if "t18:" in name or "phsm" in name or "phytosphing" in subclass or r1.startswith("t") or ";3o" in name:
        return "t18:0"
    if "d18:0" in name or "dhsm" in name or "dihydro" in subclass or "d18:0" in r1 or (";2o" in name and "18:0" in name and "18:1" not in name):
        return "d18:0"
    return "d18:1"


def get_formula_lipid_carbons(formula):
    if not formula: return None
    m = re.search(r'C(\d+)', formula)
    if m:
        return int(m.group(1)) - 5  # 5 carbons in phosphocholine headgroup
    return None



def evaluate_sm_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('SM review requires a saved candidate profile')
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
    sm_candidates_evaluated = []

    for c in candidates:
        cid, adduct = c['candidate_id'], c.get('adduct')
        branch = graph['adduct_branches'].get(adduct) or graph['adduct_branches'].get('+H')
        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        matched_lcb_keys = set()

        if branch:
            diag_aliases = branch.get('adduct_diagnostic_products', [])
            lcb_aliases = branch.get('lcb_diagnostic_products', [])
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

        class_ok = bool(class_refs)
        precursor_ok = c.get('precursor_agreement', {}).get('status') == 'consistent'

        # Chain / LCB support
        chain_refs = set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            if refs:
                chain_refs.update(refs)

        has_lcb = bool(matched_lcb_keys)
        has_chain = bool(chain_refs)

        # Determine supported structure level
        if class_ok and precursor_ok and (has_lcb or has_chain):
            level = 'molecular_species'
        elif class_ok and precursor_ok:
            level = 'sum_composition'
        elif class_ok:
            level = 'class'
        else:
            level = 'unresolved'

        formula = c.get('formula') or c.get('raw_candidate', {}).get('formula')
        lipid_c = get_formula_lipid_carbons(formula)
        comp = parse_sm_comp(c.get('name'))
        name_c = int(comp.split(':')[0]) if (comp and ':' in comp) else None
        formula_matches_name = bool(name_c is not None and lipid_c is not None and name_c == lipid_c)

        cand_lcb = get_sm_lcb_type(c)
        lcb_matches = False
        if has_lcb:
            has_d180 = any(('d18:0' in k or 'dh' in k or '266' in k) for k in matched_lcb_keys)
            has_t180 = any(('t18:0' in k or 'ph' in k or '282' in k) for k in matched_lcb_keys)
            has_d181 = any(('d18:1' in k or '264' in k) for k in matched_lcb_keys)
            if cand_lcb == 'd18:0':
                lcb_matches = has_d180 or (not has_d181 and not has_t180 and bool(matched_lcb_keys))
            elif cand_lcb == 't18:0':
                lcb_matches = has_t180 or (not has_d181 and not has_d180 and bool(matched_lcb_keys))
            else:
                lcb_matches = has_d181 or (not has_d180 and not has_t180 and bool(matched_lcb_keys))

        cand_eval = {
            'candidate_id': cid,
            'name': c.get('name'),
            'class_key': c.get('class_key'),
            'subclass_key': c.get('subclass_key'),
            'adduct': adduct,
            'formula': formula,
            'lipid_c': lipid_c,
            'formula_matches_name': formula_matches_name,
            'is_sm': _is_sm(c),
            'class_supported': class_ok,
            'precursor_supported': precursor_ok,
            'has_lcb_evidence': has_lcb,
            'lcb_type': cand_lcb,
            'lcb_matches_candidate': lcb_matches,
            'matched_class_products': sorted(matched_class_keys),
            'matched_lcb_products': sorted(matched_lcb_keys),
            'supported_structure_level': level,
            'composition': comp,
            'raw_score': (c.get('final_score') or c.get('total_score') or 
                          c.get('raw_candidate', {}).get('final_score') or 
                          c.get('raw_candidate', {}).get('total_score') or 0.0)
        }
        results.append(cand_eval)
        if cand_eval['is_sm']:
            sm_candidates_evaluated.append(cand_eval)

    # Decision logic
    engine_top = results[0]
    preferred = engine_top
    decision = 'confirm_engine_top'
    ranking_action = 'preserve'
    prec_adduct = profile.get('scope', {}).get('adduct') or (engine_top.get('adduct') if results else None)

    # Case 1: Engine top is non-SM (e.g. PG, TG, DG, LPC, MGDG) but SM candidate has headgroup / LCB evidence
    if not engine_top['is_sm']:
        best_sm = None
        for sm_c in sm_candidates_evaluated:
            if not sm_c['class_supported']:
                continue
            if best_sm is None:
                best_sm = sm_c
            else:
                sc_adduct_match = prec_adduct and (sm_c['adduct'] == prec_adduct)
                best_adduct_match = prec_adduct and (best_sm['adduct'] == prec_adduct)
                if sc_adduct_match and not best_adduct_match and sm_c['raw_score'] >= best_sm['raw_score'] * 0.8:
                    best_sm = sm_c
                elif sm_c['has_lcb_evidence'] and not best_sm['has_lcb_evidence']:
                    best_sm = sm_c
                elif sm_c.get('lcb_matches_candidate') and not best_sm.get('lcb_matches_candidate'):
                    best_sm = sm_c
                elif sm_c['formula_matches_name'] and not best_sm['formula_matches_name'] and sm_c['formula'] == best_sm['formula']:
                    best_sm = sm_c
                elif sm_c['raw_score'] > best_sm['raw_score']:
                    if not (best_adduct_match and not sc_adduct_match and best_sm['raw_score'] >= sm_c['raw_score'] * 0.8):
                        best_sm = sm_c
        if best_sm:
            preferred = best_sm
            decision = 'recommend_rerank'
            ranking_action = 'promote_sm'

    # Case 2: Engine top is SM
    elif engine_top['is_sm']:
        better_cand = None
        for sm_c in sm_candidates_evaluated[1:]:
            # 2a: Distinct LCB evidence for candidate
            if sm_c['has_lcb_evidence'] and not engine_top['has_lcb_evidence']:
                better_cand = sm_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_lcb_supported_sm'
                break
            # 2b: Candidate specifically matches observed LCB variant while engine top does not
            elif sm_c['has_lcb_evidence'] and sm_c.get('lcb_matches_candidate') and not engine_top.get('lcb_matches_candidate'):
                better_cand = sm_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_lcb_supported_sm'
                break
            # 2c: Tied / near-tied score with same formula, but alternative correctly reflects formula carbon count
            elif sm_c['formula'] == engine_top['formula'] and abs(sm_c['raw_score'] - engine_top['raw_score']) < 1e-4:
                if sm_c['formula_matches_name'] and not engine_top['formula_matches_name']:
                    better_cand = sm_c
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
