"""Executable HexCer (Hexosylceramide) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'hexcer_hexosylceramide_ms2'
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


def _is_hexcer(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key') or ''
    ck = candidate.get('class_key') or ''
    name = candidate.get('name', '')
    if ck in ('SM', 'LSM', 'ASM', 'PC', 'LPC', 'PE', 'LPE', 'PG', 'PI', 'PS', 'TG', 'DG', 'MG', 'PIP3', 'LPIP3'):
        return False
    if name.startswith(('SM', 'LSM', 'PC', 'DG', 'TG', 'PE', 'PG', 'PI', 'PS', 'PIP3', 'LPIP3')):
        return False
    if ck in ('HexCer', 'Hex2Cer', 'Hex3Cer', 'GlcCer', 'GalCer'):
        return True
    if name.startswith(('HexCer', 'Hex2Cer', 'Hex3Cer', 'GlcCer', 'GalCer')):
        return True
    return 'monosaccharide' in subclass.lower() or 'disaccharide' in subclass.lower() or 'hexcer' in subclass.lower()


def get_hexcer_lcb_type(candidate: dict) -> str:
    """Detect candidate LCB base type: 'd18:1' (sphingosine), 'd18:0' (sphinganine/dihydro), 't18:0' (phytosphingosine)."""
    name = (candidate.get("name") or "").lower()
    subclass = (candidate.get("subclass_key") or candidate.get("rule_context", {}).get("subclass_key") or "").lower()
    bindings = candidate.get("chain_bindings") or {}
    r1 = str(bindings.get("R1") or "").lower()
    if "t18:" in name or "phcer" in name or "phytocer" in subclass or "t-cer" in subclass or r1.startswith("t") or ";3o" in name:
        return "t18:0"
    if "d18:0" in name or "dhcer" in name or "sphinganine" in subclass or "dihydro" in subclass or "d18:0" in r1 or (";2o" in name and "18:0" in name and "18:1" not in name):
        return "d18:0"
    return "d18:1"


def parse_hexcer_comp(name):
    if not name: return None
    s = str(name).split('|')[0]
    m_chains = re.findall(r'(?:[dt]|\b)(\d+)[:_](\d+)', s)
    if not m_chains:
        m_chains = re.findall(r'(\d+)[:_](\d+)', str(name))
    if not m_chains: return None
    if len(m_chains) >= 2:
        c = int(m_chains[0][0]) + int(m_chains[1][0])
        db = int(m_chains[0][1]) + int(m_chains[1][1])
        return f"{c}:{db}"
    elif len(m_chains) == 1:
        return f"{int(m_chains[0][0])}:{int(m_chains[0][1])}"
    return None


def get_formula_lipid_carbons(formula, ck="HexCer"):
    if not formula: return None
    m = re.search(r'C(\d+)', formula)
    if m:
        total_c = int(m.group(1))
        # Hexose adds 6 carbons per sugar unit
        if ck == "Hex2Cer":
            return total_c - 12
        elif ck == "Hex3Cer":
            return total_c - 18
        else:
            return total_c - 6
    return None


def evaluate_hexcer_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('HexCer review requires a saved candidate profile')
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
    hexcer_candidates_evaluated = []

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

        # Chain evidence
        chain_refs = set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            if refs:
                chain_refs.update(refs)

        has_lcb = bool(matched_lcb_keys)
        has_chain = bool(chain_refs) or bool(matched_chain_keys)
        has_hexose_loss = any(k in matched_class_keys or k in matched_diag_keys for k in [
            'NL[G1]', 'NL[G1,H2O]', 'M-1Glcb', 'M-1GLCB', 'NL[G2]', 'NL[G3]', 'NL[G]', 
            'Hexose-H', 'Hex+Na', 'NL[Hex]+Na', 'NL[Hex]_Na', 'NL[G,HCOOH]', 'NL[G,CH3COOH]',
            'C3H3O2', 'C4H5O2', 'C3H5O3', 'C4H5O3', 'C5H5O3', 'C4H7O4'
        ])

        # Determine supported structure level
        if class_ok and precursor_ok and (has_lcb and has_chain):
            level = 'molecular_species'
        elif class_ok and precursor_ok and (has_lcb or has_chain):
            level = 'molecular_species'
        elif class_ok and precursor_ok:
            level = 'sum_composition'
        elif class_ok:
            level = 'class'
        else:
            level = 'unresolved'

        formula = c.get('formula') or c.get('raw_candidate', {}).get('formula')
        ck = c.get('class_key', 'HexCer')
        lipid_c = get_formula_lipid_carbons(formula, ck)
        comp = parse_hexcer_comp(c.get('name'))
        name_c = int(comp.split(':')[0]) if (comp and ':' in comp) else None
        formula_matches_name = bool(name_c is not None and lipid_c is not None and name_c == lipid_c)

        cand_lcb = get_hexcer_lcb_type(c)
        lcb_matches = False
        if has_lcb:
            has_d180 = any(('d18:0' in k or 'dh' in k or '266' in k or '284' in k) for k in matched_lcb_keys)
            has_t180 = any(('t18:0' in k or 'ph' in k or '282' in k or '300' in k) for k in matched_lcb_keys)
            has_d181 = any(('d18:1' in k or '264' in k or 'sphingosine' in k) for k in matched_lcb_keys)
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
            'is_hexcer': _is_hexcer(c),
            'class_supported': class_ok,
            'precursor_supported': precursor_ok,
            'has_lcb_evidence': has_lcb,
            'has_chain_evidence': has_chain,
            'has_hexose_loss': has_hexose_loss,
            'lcb_type': cand_lcb,
            'lcb_matches_candidate': lcb_matches,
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
        if cand_eval['is_hexcer']:
            hexcer_candidates_evaluated.append(cand_eval)

    # Decision logic
    engine_top = results[0]
    preferred = engine_top
    decision = 'confirm_engine_top'
    ranking_action = 'preserve'
    prec_adduct = profile.get('scope', {}).get('adduct') or (engine_top.get('adduct') if results else None)

    # Case 1: Engine top is non-HexCer (e.g. Cer, PIP3, PC, PE, TG, DG)
    if not engine_top['is_hexcer']:
        best_hexcer = None
        for h_c in hexcer_candidates_evaluated:
            if not h_c['class_supported']:
                continue
            if best_hexcer is None:
                best_hexcer = h_c
            else:
                sc_adduct_match = prec_adduct and (h_c['adduct'] == prec_adduct)
                best_adduct_match = prec_adduct and (best_hexcer['adduct'] == prec_adduct)
                if sc_adduct_match and not best_adduct_match and h_c['raw_score'] >= best_hexcer['raw_score'] * 0.8:
                    best_hexcer = h_c
                elif h_c['has_hexose_loss'] and not best_hexcer['has_hexose_loss']:
                    best_hexcer = h_c
                elif h_c['has_lcb_evidence'] and not best_hexcer['has_lcb_evidence']:
                    best_hexcer = h_c
                elif h_c.get('lcb_matches_candidate') and not best_hexcer.get('lcb_matches_candidate'):
                    best_hexcer = h_c
                elif h_c['has_chain_evidence'] and not best_hexcer['has_chain_evidence']:
                    best_hexcer = h_c
                elif h_c['formula_matches_name'] and not best_hexcer['formula_matches_name'] and h_c['formula'] == best_hexcer['formula']:
                    best_hexcer = h_c
                elif h_c['raw_score'] > best_hexcer['raw_score']:
                    if not (best_adduct_match and not sc_adduct_match and best_hexcer['raw_score'] >= h_c['raw_score'] * 0.8):
                        best_hexcer = h_c
        if best_hexcer:
            preferred = best_hexcer
            decision = 'recommend_rerank'
            ranking_action = 'promote_hexcer'

    # Case 2: Engine top is already HexCer (Preservation / 0-Broken guarantee)
    elif engine_top['is_hexcer']:
        better_cand = None
        for h_c in hexcer_candidates_evaluated[1:]:
            cand_adduct_ok = (not prec_adduct) or (h_c['adduct'] == prec_adduct) or (h_c['adduct'] == engine_top['adduct'])
            if not cand_adduct_ok and (engine_top['adduct'] == prec_adduct):
                continue
            # 2a: Distinct hexose loss evidence for candidate
            if h_c['has_hexose_loss'] and not engine_top['has_hexose_loss']:
                better_cand = h_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_hexose_supported_hexcer'
                break
            # 2b: Distinct LCB evidence for candidate
            elif h_c['has_lcb_evidence'] and not engine_top['has_lcb_evidence']:
                better_cand = h_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_lcb_supported_hexcer'
                break
            # 2c: Candidate specifically matches observed LCB variant (e.g. d18:0 or t18:0) while engine top does not
            elif h_c['has_lcb_evidence'] and h_c.get('lcb_matches_candidate') and not engine_top.get('lcb_matches_candidate'):
                better_cand = h_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_lcb_supported_hexcer'
                break
            # 2d: Candidate has fatty acid chain evidence while engine top does not
            elif h_c['has_chain_evidence'] and not engine_top['has_chain_evidence']:
                better_cand = h_c
                decision = 'recommend_rerank'
                ranking_action = 'rerank_chain_supported_hexcer'
                break
            # 2e: Tied formula with same formula, but candidate carbon count matches formula while engine top does not
            elif h_c['formula'] == engine_top['formula'] and abs(h_c['raw_score'] - engine_top['raw_score']) < 1e-4:
                if h_c['formula_matches_name'] and not engine_top['formula_matches_name']:
                    better_cand = h_c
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
