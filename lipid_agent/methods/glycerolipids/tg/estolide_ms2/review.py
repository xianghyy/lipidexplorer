"""Executable Triacylglycerol estolide (TG TG-EST) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'tg_estolide_ms2'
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
    return normalized == a_unbracket


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_tg_estolide(candidate):
    """Check if candidate belongs to TG-EST (triacylglycerol estolides)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    
    # Must not be deuterium labeled
    if any(k in subclass or k in name.lower() or k in kid.lower() for k in ('dlabeled', 'd7', 'd5')):
        return False

    is_estolide = (
        'tg-est' in subclass or 'estolide' in subclass or 'tg_est' in subclass or
        'TG-EST' in name or 'TG-EST' in kid or 'TG_EST' in name or 'TG_EST' in kid or
        'ESTOLIDE' in name or 'ESTOLIDE' in kid
    )
    return ck == 'TG' and is_estolide and not any(modifications.values())


def _parse_tg_estolide_chains(candidate):
    """Extract chain info for TG TG-EST for R1, R2, R3, R4."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    r1_val = binding.get('R1') or binding.get('sn1')
    r2_val = binding.get('R2') or binding.get('sn2')
    r3_val = binding.get('R3') or binding.get('sn3')
    r4_val = binding.get('R4') or binding.get('sn4') or binding.get('estolide')
    
    if r1_val and r2_val and r3_val and r4_val:
        b = {'R1': str(r1_val), 'R2': str(r2_val), 'R3': str(r3_val), 'R4': str(r4_val)}
        return b, b

    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'TG-EST|TG_EST|TG|EST', '', name, flags=re.IGNORECASE)
    parts = [p.strip() for p in re.split(r'[/_()\[\]]', clean) if p.strip()]
    if len(parts) >= 4:
        b = {'R1': parts[0], 'R2': parts[1], 'R3': parts[2], 'R4': parts[3]}
        return b, b
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) >= 4:
        b = {'R1': f"{m[0][0]}:{m[0][1]}", 'R2': f"{m[1][0]}:{m[1][1]}", 'R3': f"{m[2][0]}:{m[2][1]}", 'R4': f"{m[3][0]}:{m[3][1]}"}
        return b, b
    return None, {}


def _resolve_candidate_products(candidate, library_path=None):
    """Compute theoretical m/z values for the 25 TG TG-EST XML products."""
    import sys
    try:
        parent_dir = str(Path(__file__).resolve().parents[6])
        if parent_dir not in sys.path:
            sys.path.insert(0, parent_dir)
        from LipidExplorer.loader import load_database_condition
        from LipidExplorer.ms2_match import ExprContext, _theoretical_mz_from_product_ion
        
        lib_p = library_path or Path(__file__).resolve().parents[6] / "libraryadd.xml"
        if Path(lib_p).is_file():
            db = load_database_condition(str(lib_p))
            rule = db.lipid_ion_conditions[517] # TG TG-EST rule (index 517, ordinal 518)
            
            bindings = candidate.get('variables_sub_key') or candidate.get('chain_bindings') or {}
            if not bindings or not all(k in bindings for k in ('R1', 'R2', 'R3', 'R4')):
                parsed, b = _parse_tg_estolide_chains(candidate)
                if b and all(k in b for k in ('R1', 'R2', 'R3', 'R4')):
                    bindings = b

            if bindings and all(k in bindings for k in ('R1', 'R2', 'R3', 'R4')):
                smiles = {}
                r1_obj = [s for s in db.substituent_groups['FA4'].substituents if s.sub_key == bindings['R1']]
                r2_obj = [s for s in db.substituent_groups['TG_EST_HFA_acyl'].substituents if s.sub_key == bindings['R2']]
                r3_obj = [s for s in db.substituent_groups['FA4'].substituents if s.sub_key == bindings['R3']]
                r4_obj = [s for s in db.substituent_groups['FA4'].substituents if s.sub_key == bindings['R4']]
                
                if r1_obj and r2_obj and r3_obj and r4_obj:
                    smiles['R1'] = r1_obj[0].right_structure
                    smiles['R2'] = r2_obj[0].left_structure
                    smiles['R3'] = r3_obj[0].left_structure
                    smiles['R4'] = r4_obj[0].left_structure
                    
                    products_by_adduct = {}
                    for add_key in ('+NH4', '+Na', '+H'):
                        adduct = db.adduct_ions.get(add_key)
                        if adduct:
                            ctx = ExprContext(
                                variables_sub_key=bindings,
                                variables_smiles=smiles,
                                adduct_ion=adduct,
                                parent_mass_by_key={}
                            )
                            prod_map = {}
                            for p in rule.product_ions:
                                mzs = _theoretical_mz_from_product_ion(p, ctx)
                                if mzs:
                                    prod_map[p.product_key] = mzs[0]
                            products_by_adduct[add_key] = prod_map
                    return products_by_adduct
    except Exception:
        pass

    # Analytical fallback for theoretical m/z calculation
    bindings = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if not bindings or not all(k in bindings for k in ('R1', 'R2', 'R3', 'R4')):
        _, bindings = _parse_tg_estolide_chains(candidate)
        
    return _compute_analytical_tg_estolide_products(bindings)


def _compute_analytical_tg_estolide_products(bindings):
    """Analytical exact-mass calculation fallback for TG TG-EST products."""
    if not bindings or not all(k in bindings for k in ('R1', 'R2', 'R3', 'R4')):
        return {}

    def parse_fa(chain_str):
        s = str(chain_str).strip()
        m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', s)
        if m:
            return int(m[0][0]), int(m[0][1])
        return 16, 0

    c1, d1 = parse_fa(bindings['R1'])
    c2, d2 = parse_fa(bindings['R2'])
    c3, d3 = parse_fa(bindings['R3'])
    c4, d4 = parse_fa(bindings['R4'])

    # TG-EST Neutral molecule: C_(c1+c2+c3+c4+3) H_(2C - 6 - 2*D) O_7
    tot_c = c1 + c2 + c3 + c4 + 3
    tot_d = d1 + d2 + d3 + d4
    tot_h = 2 * tot_c - 6 - 2 * tot_d
    tg_neutral = tot_c * 12.0 + tot_h * 1.007825032 + 7 * 15.99491462

    # Acyl groups [R-CO]+
    def acylium(c, d):
        return c * 12.0 + (2 * c - 1 - 2 * d) * 1.007825032 + 15.99491462 - 0.00054858

    r1_oh = acylium(c1, d1)
    r2_oh = c2 * 12.0 + (2 * c2 - 1 - 2 * d2) * 1.007825032 + 2 * 15.99491462 - 0.00054858  # HFA acylium has extra O
    r3_oh = acylium(c3, d3)
    r4_oh = acylium(c4, d4)

    # Free fatty acid neutrals
    def fa_neutral(c, d):
        return c * 12.0 + (2 * c - 2 * d) * 1.007825032 + 2 * 15.99491462

    fa1_n = fa_neutral(c1, d1)
    fa3_n = fa_neutral(c3, d3)
    fa4_n = fa_neutral(c4, d4)

    # FAHFA neutral and ions
    fahfa_c = c2 + c4
    fahfa_d = d2 + d4
    fahfa_h = 2 * fahfa_c - 2 * fahfa_d
    fahfa_neutral = fahfa_c * 12.0 + fahfa_h * 1.007825032 + 4 * 15.99491462
    fahfa_acyl = fahfa_c * 12.0 + (fahfa_h - 1) * 1.007825032 + 3 * 15.99491462 - 0.00054858
    fahfa_na = fahfa_neutral + 22.989218

    # Precursors
    m_h = tg_neutral + 1.007276
    m_nh4 = tg_neutral + 18.033826
    m_na = tg_neutral + 22.989218
    nl_nh3 = m_h

    # Loss of FAHFA: leaves [DG(R1/R3)+H]+
    dg_c = c1 + c3 + 3
    dg_d = d1 + d3
    dg_h = 2 * dg_c - 1 - 2 * dg_d
    m_fahfa_h = dg_c * 12.0 + dg_h * 1.007825032 + 4 * 15.99491462 - 0.00054858

    # Neutral losses in +NH4
    nl_r1_nh4 = tg_neutral - fa1_n + 18.033826
    nl_r3_nh4 = tg_neutral - fa3_n + 18.033826
    nl_r4_nh4 = tg_neutral - fa4_n + 18.033826
    nl_r2_r4_nh4 = tg_neutral - fahfa_neutral + 18.033826

    # M-RxOH ions (carbocations)
    m_r1oh = tg_neutral - fa1_n + 1.007276
    m_r3oh = tg_neutral - fa3_n + 1.007276
    m_r4oh = tg_neutral - fa4_n + 1.007276

    # Sodiated fatty acids
    def fa_acid_na(c, d):
        return fa_neutral(c, d) + 22.989218

    r1_acid_na = fa_acid_na(c1, d1)
    r2_acid_na = (c2 * 12.0 + (2 * c2 - 2 * d2) * 1.007825032 + 3 * 15.99491462) + 22.989218
    r3_acid_na = fa_acid_na(c3, d3)
    r4_acid_na = fa_acid_na(c4, d4)

    # Sodiated neutral losses
    nl_r1_na = tg_neutral - fa1_n + 22.989218
    nl_r3_na = tg_neutral - fa3_n + 22.989218
    nl_r4_na = tg_neutral - fa4_n + 22.989218
    nl_r2_r4_na = tg_neutral - fahfa_neutral + 22.989218

    c5h7 = 67.0542
    c6h9 = 81.0699
    c7h11 = 95.0855
    c8h13 = 109.1012

    return {
        '+NH4': {
            'M+H': m_h,
            'M+NH4': m_nh4,
            'NL[NH3]': nl_nh3,
            'NL[R1]': nl_r1_nh4,
            'NL[R3]': nl_r3_nh4,
            'NL[R4]': nl_r4_nh4,
            'NL[R2+R4]': nl_r2_r4_nh4,
            'M-R1OH': m_r1oh,
            'M-R3OH': m_r3oh,
            'M-R4OH': m_r4oh,
            'R1-OH': r1_oh,
            'R2-OH': r2_oh,
            'R3-OH': r3_oh,
            'R4-OH': r4_oh,
            'M-FAHFA+H': m_fahfa_h,
            'FAHFA-Acyl': fahfa_acyl,
            'C5H7': c5h7,
            'C6H9': c6h9,
            'C7H11': c7h11,
            'C8H13': c8h13,
        },
        '+Na': {
            'NL[R1]': nl_r1_na,
            'NL[R3]': nl_r3_na,
            'NL[R4]': nl_r4_na,
            'NL[R2+R4]': nl_r2_r4_na,
            'M-R1OH': m_r1oh,
            'M-R3OH': m_r3oh,
            'R1-OH': r1_oh,
            'R3-OH': r3_oh,
            'R4-OH': r4_oh,
            'M-FAHFA+H': m_fahfa_h,
            'FAHFA+Na': fahfa_na,
            'R1-acid+Na': r1_acid_na,
            'R3-acid+Na': r3_acid_na,
            'R4-acid+Na': r4_acid_na,
            'R2-acid+Na': r2_acid_na,
        },
        '+H': {
            'M+H': m_h,
            'NL[R1]': m_r1oh,
            'NL[R3]': m_r3oh,
            'NL[R4]': m_r4oh,
            'NL[R2+R4]': m_fahfa_h,
            'M-R1OH': m_r1oh,
            'M-R3OH': m_r3oh,
            'M-R4OH': m_r4oh,
            'R1-OH': r1_oh,
            'R2-OH': r2_oh,
            'R3-OH': r3_oh,
            'R4-OH': r4_oh,
            'C5H7': c5h7,
            'C6H9': c6h9,
            'C7H11': c7h11,
            'C8H13': c8h13,
        }
    }


def evaluate_tg_estolide_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('TG TG-EST review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
                'scope': profile.get('scope'), 'status': 'no_saved_candidates',
                'candidates': [], 'supported_structure_level': 'unresolved',
                'preferred_candidate_id': None, 'engine_top_candidate_id': None,
                'recommended_top_candidate_id': None,
                'decision': 'no_saved_candidates', 'ranking_action': 'preserve',
                'original_ranking_preserved': True, 'pairwise_comparisons': [],
                'new_confidence_score': None}

    candidates = [dict(c) for c in profile['candidates']]
    for c in candidates:
        c.setdefault('original_rank', c.get('rank', 999))
        c.setdefault('original_score', c.get('score', 0.0))

    engine_top = candidates[0]
    engine_top_is_estolide = _is_tg_estolide(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    exp_adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '+NH4')

    evidence_map = {}
    scored_candidates = []

    tol = 0.035

    for c in candidates:
        cid = c['candidate_id']
        is_est = _is_tg_estolide(c)
        c_adduct = c.get('adduct') or exp_adduct or '+NH4'
        c_score = float(c.get('score', 10.0))
        c_evidence = []

        matched_precursor = False
        matched_fahfa_diag = False
        matched_r4_loss = False
        matched_backbone_loss = False
        matched_acylium = False
        fahfa_matched_keys = []
        chain_matched_keys = []

        if is_est:
            prod_tables = _resolve_candidate_products(c)
            add_norm = c_adduct if c_adduct in prod_tables else ('+NH4' if '+NH4' in prod_tables else '+Na')
            theo_products = prod_tables.get(add_norm, {})

            for pkey, theo_mz in theo_products.items():
                for p in peaks:
                    pmz, pint = p[0], p[1]
                    if abs(pmz - theo_mz) <= tol:
                        if pkey in ('M+H', 'M+NH4', 'NL[NH3]'):
                            matched_precursor = True
                            c_evidence.append({'evidence_id': 'tg_estolide_precursor_mass', 'product_key': pkey, 'mz': pmz, 'intensity': pint})
                        elif pkey in ('M-FAHFA+H', 'NL[R2+R4]', 'FAHFA-Acyl', 'FAHFA+Na'):
                            # Estolide diagnostic signature
                            matched_fahfa_diag = True
                            fahfa_matched_keys.append(pkey)
                            c_evidence.append({'evidence_id': 'tg_estolide_fahfa_ion', 'product_key': pkey, 'mz': pmz, 'intensity': pint})
                        elif pkey in ('NL[R4]', 'M-R4OH'):
                            matched_r4_loss = True
                            chain_matched_keys.append(pkey)
                            c_evidence.append({'evidence_id': 'tg_estolide_r4_estolide_loss', 'product_key': pkey, 'mz': pmz, 'intensity': pint})
                        elif pkey in ('NL[R1]', 'NL[R3]', 'M-R1OH', 'M-R3OH'):
                            matched_backbone_loss = True
                            chain_matched_keys.append(pkey)
                            c_evidence.append({'evidence_id': 'tg_estolide_primary_chain_losses', 'product_key': pkey, 'mz': pmz, 'intensity': pint})
                        elif pkey in ('R1-OH', 'R2-OH', 'R3-OH', 'R4-OH'):
                            matched_acylium = True
                            chain_matched_keys.append(pkey)
                            c_evidence.append({'evidence_id': 'tg_estolide_acylium_ions', 'product_key': pkey, 'mz': pmz, 'intensity': pint})
                        elif pkey in ('R1-acid+Na', 'R2-acid+Na', 'R3-acid+Na', 'R4-acid+Na'):
                            chain_matched_keys.append(pkey)
                            c_evidence.append({'evidence_id': 'tg_estolide_sodiated_acids', 'product_key': pkey, 'mz': pmz, 'intensity': pint})

            if not matched_precursor and precursor_mz > 0:
                if any(abs(p[0] - precursor_mz) <= tol for p in peaks):
                    matched_precursor = True
                    c_evidence.append({'evidence_id': 'tg_estolide_precursor_mass', 'mz': precursor_mz})

            # Physical Scoring
            if matched_fahfa_diag:
                c_score += 35.0  # Core estolide FAHFA cleavage confirmed
            if matched_r4_loss:
                c_score += 15.0  # Branching fatty acid confirmed
            if matched_backbone_loss:
                c_score += 15.0  # Backbone fatty acid confirmed
            if matched_acylium:
                c_score += 10.0
            if matched_precursor:
                c_score += 10.0
        else:
            # Competitor demotions
            ck = str(c.get('class_key') or '').upper()
            if ck == 'TG':
                # Standard triacyl TG without estolide branch
                c_score -= 25.0
            elif ck in ('PC', 'PE', 'PS', 'PI', 'PG'):
                c_score -= 25.0
            elif ck in ('SM', 'CER', 'HEXCER'):
                c_score -= 25.0

        evidence_map[cid] = c_evidence
        scored_candidates.append({
            'candidate': c,
            'is_estolide': is_est,
            'score': c_score,
            'matched_fahfa': matched_fahfa_diag,
            'matched_r4': matched_r4_loss,
            'matched_backbone': matched_backbone_loss,
            'matched_precursor': matched_precursor,
            'fahfa_keys': fahfa_matched_keys,
            'chain_keys': chain_matched_keys,
        })

    # Sort candidates by revised score descending
    scored_candidates.sort(key=lambda x: x['score'], reverse=True)
    best_candidate_entry = scored_candidates[0]
    best_candidate = best_candidate_entry['candidate']

    # Structure level
    if best_candidate_entry['matched_fahfa'] and (best_candidate_entry['matched_r4'] or best_candidate_entry['matched_backbone']):
        structure_level = 'molecular_species'
    elif best_candidate_entry['matched_fahfa']:
        structure_level = 'sum_composition'
    elif best_candidate_entry['matched_precursor']:
        structure_level = 'class'
    else:
        structure_level = 'unresolved'

    # Ranking action
    if engine_top_is_estolide:
        ranking_action = 'preserve'
        decision = 'engine_top_validated'
        recommended_top_id = engine_top['candidate_id']
        preserved = True
    else:
        if best_candidate_entry['is_estolide'] and best_candidate['candidate_id'] != engine_top['candidate_id']:
            ranking_action = 'promote_tg_estolide'
            decision = 'promoted_authentic_tg_estolide'
            recommended_top_id = best_candidate['candidate_id']
            preserved = False
        else:
            ranking_action = 'preserve'
            decision = 'preserve_engine_ranking'
            recommended_top_id = engine_top['candidate_id']
            preserved = True

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'candidates': [sc['candidate'] for sc in scored_candidates],
        'supported_structure_level': structure_level,
        'preferred_candidate_id': recommended_top_id,
        'engine_top_candidate_id': engine_top['candidate_id'],
        'recommended_top_candidate_id': recommended_top_id,
        'decision': decision,
        'ranking_action': ranking_action,
        'original_ranking_preserved': preserved,
        'evidence_map': evidence_map,
        'new_confidence_score': round(best_candidate_entry['score'], 2),
    }
