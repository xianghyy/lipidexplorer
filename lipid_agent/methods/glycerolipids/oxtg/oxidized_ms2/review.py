"""Executable Oxidized triradylglycerol (OxTG oxidized) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'oxtg_oxidized_ms2'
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


def _is_oxtg(candidate):
    """Check if candidate belongs to OxTG (oxidized triradylglycerols)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    
    # Must not be deuterium labeled
    if any(k in subclass or k in name.lower() or k in kid.lower() for k in ('dlabeled', 'd7', 'd5')):
        return False

    is_oxtg_class = (
        ck == 'OXTG' or 'OXTG' in name or 'OXTG' in kid or
        'oxidized triradylglycerols' in subclass or
        (ck == 'TG' and ('oxidized' in subclass or 'oxtg' in subclass or '+o' in name.lower() or ';o' in name.lower()))
    )
    return is_oxtg_class and not any(modifications.values())


def _parse_oxtg_chains(candidate):
    """Extract chain info for OxTG for R1, R2, R3."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    r1_val = binding.get('R1') or binding.get('sn1')
    r2_val = binding.get('R2') or binding.get('sn2')
    r3_val = binding.get('R3') or binding.get('sn3')
    
    if r1_val and r2_val and r3_val:
        return {'R1': str(r1_val), 'R2': str(r2_val), 'R3': str(r3_val)}, {'R1': str(r1_val), 'R2': str(r2_val), 'R3': str(r3_val)}

    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'OxTG|TG', '', name, flags=re.IGNORECASE)
    parts = [p.strip() for p in re.split(r'[/_]', clean) if p.strip()]
    if len(parts) >= 3:
        b = {'R1': parts[0], 'R2': parts[1], 'R3': parts[2]}
        return b, b
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) >= 3:
        b = {'R1': f"{m[0][0]}:{m[0][1]}", 'R2': f"{m[1][0]}:{m[1][1]}", 'R3': f"{m[2][0]}:{m[2][1]};O"}
        return b, b
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'sum': (c, d)}, {'sum': f"{c}:{d};O"}
    return None, {}


def _resolve_candidate_products(candidate, library_path=None):
    """Compute theoretical m/z values for the 12 OxTG XML products."""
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
            rule = db.lipid_ion_conditions[309] # OxTG oxidized rule (index 309, ordinal 310)
            
            bindings = candidate.get('variables_sub_key') or candidate.get('chain_bindings') or {}
            if not bindings or 'R1' not in bindings or 'R2' not in bindings or 'R3' not in bindings:
                parsed, b = _parse_oxtg_chains(candidate)
                if b and 'R1' in b and 'R2' in b and 'R3' in b:
                    bindings = b

            if bindings and 'R1' in bindings and 'R2' in bindings and 'R3' in bindings:
                smiles = {}
                r1_obj = [s for s in db.substituent_groups['FA1'].substituents if s.sub_key == bindings['R1']]
                r2_obj = [s for s in db.substituent_groups['FA1'].substituents if s.sub_key == bindings['R2']]
                r3_obj = [s for s in db.substituent_groups['OxFA'].substituents if s.sub_key == bindings['R3']]
                
                if r1_obj and r2_obj and r3_obj:
                    smiles['R1'] = r1_obj[0].right_structure
                    smiles['R2'] = r2_obj[0].left_structure
                    smiles['R3'] = r3_obj[0].left_structure
                    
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
    if not bindings or 'R1' not in bindings or 'R2' not in bindings or 'R3' not in bindings:
        _, bindings = _parse_oxtg_chains(candidate)
        
    return _compute_analytical_oxtg_products(bindings)


def _compute_analytical_oxtg_products(bindings):
    """Analytical exact-mass calculation fallback for OxTG products."""
    if not bindings or 'R1' not in bindings or 'R2' not in bindings or 'R3' not in bindings:
        return {}

    def parse_fa(chain_str):
        # returns (C, H, O) in acyl group R-CO
        s = str(chain_str).strip()
        named_oxfa = {
            '9-OxoODE': (18, 29, 2), '13-OxoODE': (18, 29, 2),
            '5-OxoETE': (20, 29, 2), '12-OxoETE': (20, 29, 2), '15-OxoETE': (20, 29, 2),
            '9-HpODE': (18, 31, 3), '13-HpODE': (18, 31, 3),
            '5-HpETE': (20, 31, 3), '12-HpETE': (20, 31, 3), '15-HpETE': (20, 31, 3),
            '9,10-EpOME': (18, 31, 2), '12,13-EpOME': (18, 31, 2),
            '9,10-DiHOME': (18, 33, 3), '12,13-DiHOME': (18, 33, 3),
            '9-HODE': (18, 31, 2), '13-HODE': (18, 31, 2),
            '5-HETE': (20, 31, 2), '12-HETE': (20, 31, 2), '15-HETE': (20, 31, 2),
            '9:0CHO': (9, 15, 2),
        }
        if s in named_oxfa:
            return named_oxfa[s]
            
        m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', s)
        if m:
            c, d = int(m[0][0]), int(m[0][1])
            ox = 1
            if ';O2' in s or '(OH)2' in s or 'OOH' in s or '-OOH' in s:
                ox = 2
            elif ';O3' in s or '(OH)3' in s:
                ox = 3
            elif ';O' in s or '-OH' in s or '(OH)' in s or 'CHO' in s:
                ox = 1
            else:
                ox = 0
            h = 2 * c - 1 - 2 * d
            return (c, h, 1 + ox)
        return (18, 35, 1)

    r1_atoms = parse_fa(bindings['R1'])
    r2_atoms = parse_fa(bindings['R2'])
    r3_atoms = parse_fa(bindings['R3'])

    def mass_of(atoms, charge=1, adduct_mass=0.0):
        c, h, o = atoms
        return c * 12.0 + h * 1.007825032 + o * 15.99491462 + adduct_mass - 0.00054858

    # Acylium ions: [R-CO]+
    r1_oh = mass_of(r1_atoms, charge=1, adduct_mass=0.0)
    r2_oh = mass_of(r2_atoms, charge=1, adduct_mass=0.0)
    r3_oh = mass_of(r3_atoms, charge=1, adduct_mass=0.0)

    # Backbone C3H6O3 for DG formation: [DG+H]+ = R_a + R_b + C3H6O3 (with H+ and -e)
    def dg_plus_h(ra, rb):
        c = ra[0] + rb[0] + 3
        h = ra[1] + rb[1] + 6
        o = ra[2] + rb[2] + 2
        return mass_of((c, h, o), charge=1, adduct_mass=0.0)

    dg_r1_r2 = dg_plus_h(r1_atoms, r2_atoms)
    dg_r1_r3 = dg_plus_h(r1_atoms, r3_atoms)
    dg_r2_r3 = dg_plus_h(r2_atoms, r3_atoms)

    # Neutral TG molecule: R1 + R2 + R3 + C3H5O3
    tg_c = r1_atoms[0] + r2_atoms[0] + r3_atoms[0] + 3
    tg_h = r1_atoms[1] + r2_atoms[1] + r3_atoms[1] + 5
    tg_o = r1_atoms[2] + r2_atoms[2] + r3_atoms[2] + 3
    tg_neutral = tg_c * 12.0 + tg_h * 1.007825032 + tg_o * 15.99491462

    # Adduct precursors and neutral losses
    m_nh4_h2o = tg_neutral + 18.033826 - 18.010565
    m_h_h2o = tg_neutral + 1.007276 - 18.010565
    m_na = tg_neutral + 22.989218

    # Sodiated DG fragments (NL[Rx]+Na):
    # ra + rb + C3H5O3 + Na+
    def dg_plus_na(ra, rb):
        c = ra[0] + rb[0] + 3
        h = ra[1] + rb[1] + 5
        o = ra[2] + rb[2] + 2
        return c * 12.0 + h * 1.007825032 + o * 15.99491462 + 22.989218

    nl_r1_na = dg_plus_na(r2_atoms, r3_atoms)
    nl_r2_na = dg_plus_na(r1_atoms, r3_atoms)
    nl_r3_na = dg_plus_na(r1_atoms, r2_atoms)

    return {
        '+NH4': {
            'DG(R1/R2)+H': dg_r1_r2,
            'DG(R1/R3)+H': dg_r1_r3,
            'DG(R2/R3)+H': dg_r2_r3,
            'R1-OH': r1_oh,
            'R2-OH': r2_oh,
            'R3-OH': r3_oh,
            'M+NH4-H2O': m_nh4_h2o,
        },
        '+Na': {
            'M+Na': m_na,
            'NL[R1]+Na': nl_r1_na,
            'NL[R2]+Na': nl_r2_na,
            'NL[R3]+Na': nl_r3_na,
        },
        '+H': {
            'DG(R1/R2)+H': dg_r1_r2,
            'DG(R1/R3)+H': dg_r1_r3,
            'DG(R2/R3)+H': dg_r2_r3,
            'R1-OH': r1_oh,
            'R2-OH': r2_oh,
            'R3-OH': r3_oh,
            'M+H-H2O': m_h_h2o,
        }
    }


def evaluate_oxtg_oxidized_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('OxTG oxidized review requires a saved candidate profile')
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
    engine_top_is_oxtg = _is_oxtg(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    exp_adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '+NH4')

    evidence_map = {}
    scored_candidates = []

    tol = 0.035

    for c in candidates:
        cid = c['candidate_id']
        is_ox = _is_oxtg(c)
        c_adduct = c.get('adduct') or exp_adduct or '+NH4'
        c_score = float(c.get('score', 10.0))
        c_evidence = []

        matched_ox_chain = False
        matched_unox_chain = False
        matched_precursor = False
        ox_diag_matched_keys = []

        if is_ox:
            prod_tables = _resolve_candidate_products(c)
            # Find matching products for candidate adduct
            add_norm = c_adduct if c_adduct in prod_tables else ('+NH4' if '+NH4' in prod_tables else '+Na')
            theo_products = prod_tables.get(add_norm, {})

            for pkey, theo_mz in theo_products.items():
                for p in peaks:
                    pmz, pint = p[0], p[1]
                    if abs(pmz - theo_mz) <= tol:
                        # Check role
                        if pkey in ('M+NH4-H2O', 'M+H-H2O', 'M+Na'):
                            matched_precursor = True
                            c_evidence.append({'evidence_id': 'oxtg_precursor_mass', 'product_key': pkey, 'mz': pmz, 'intensity': pint})
                        elif pkey in ('DG(R1/R3)+H', 'DG(R2/R3)+H', 'R3-OH', 'NL[R3]+Na'):
                            # XML evidence condition targets
                            matched_ox_chain = True
                            ox_diag_matched_keys.append(pkey)
                            c_evidence.append({'evidence_id': 'oxtg_ox_chain_evidence', 'product_key': pkey, 'mz': pmz, 'intensity': pint})
                        elif pkey in ('DG(R1/R2)+H', 'R1-OH', 'R2-OH', 'NL[R1]+Na', 'NL[R2]+Na'):
                            matched_unox_chain = True
                            c_evidence.append({'evidence_id': 'oxtg_unox_chain_evidence', 'product_key': pkey, 'mz': pmz, 'intensity': pint})

            # Check if any peak matches precursor if not matched via water loss
            if not matched_precursor and precursor_mz > 0:
                if any(abs(p[0] - precursor_mz) <= tol for p in peaks):
                    matched_precursor = True
                    c_evidence.append({'evidence_id': 'oxtg_precursor_mass', 'mz': precursor_mz})

            # Evidence Condition Scoring
            if matched_ox_chain:
                c_score += 35.0  # XML evidenceCondition verified
            if matched_unox_chain:
                c_score += 15.0
            if matched_precursor:
                c_score += 10.0
            if len(ox_diag_matched_keys) >= 2:
                c_score += 10.0
        else:
            # Competitor demotions
            ck = str(c.get('class_key') or '').upper()
            if ck == 'TG':
                # False triacyl TG claiming isobaric mass
                c_score -= 25.0
            elif ck in ('PC', 'PE', 'PS', 'PI', 'PG'):
                c_score -= 25.0
            elif ck in ('SM', 'CER', 'HEXCER'):
                c_score -= 25.0

        evidence_map[cid] = c_evidence
        scored_candidates.append({
            'candidate': c,
            'is_oxtg': is_ox,
            'score': c_score,
            'matched_ox_chain': matched_ox_chain,
            'matched_unox_chain': matched_unox_chain,
            'matched_precursor': matched_precursor,
            'ox_diag_keys': ox_diag_matched_keys,
        })

    # Sort candidates by revised score descending
    scored_candidates.sort(key=lambda x: x['score'], reverse=True)
    best_candidate_entry = scored_candidates[0]
    best_candidate = best_candidate_entry['candidate']

    # Structure level
    if best_candidate_entry['matched_ox_chain'] and best_candidate_entry['matched_unox_chain']:
        structure_level = 'molecular_species'
    elif best_candidate_entry['matched_ox_chain']:
        structure_level = 'sum_composition'
    elif best_candidate_entry['matched_precursor']:
        structure_level = 'class'
    else:
        structure_level = 'unresolved'

    # Ranking action
    if engine_top_is_oxtg:
        ranking_action = 'preserve'
        decision = 'engine_top_validated'
        recommended_top_id = engine_top['candidate_id']
        preserved = True
    else:
        if best_candidate_entry['is_oxtg'] and best_candidate['candidate_id'] != engine_top['candidate_id']:
            ranking_action = 'promote_oxtg'
            decision = 'promoted_authentic_oxtg'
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
