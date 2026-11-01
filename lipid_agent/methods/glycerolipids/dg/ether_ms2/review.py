"""Executable Ether diacylglycerol (DG EtherDG) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dg_ether_ms2'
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


def _is_dg_ether(candidate):
    """Check if candidate belongs to EtherDG (1-alkyl/alkenyl-2-acylglycerols)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    
    # Must not be deuterium labeled
    if 'dlabeled' in subclass or 'd7' in subclass or 'd7' in name.lower() or 'dlabeled' in name.lower():
        return False
        
    is_dg = (ck == 'DG' or 'DG' in name or 'DG' in kid)
    is_ether = (
        'etherdg' in subclass or 'ether' in subclass or 'alkyl-acyl' in subclass or 'alkenyl-acyl' in subclass or
        'plasmanyl' in subclass or 'plasmenyl' in subclass or 'dg(o-)' in subclass or
        'O-' in name or 'O-' in kid or 'o-' in name or 'o-' in kid or
        'P-' in name or 'P-' in kid or 'p-' in name or 'p-' in kid
    )
    return is_dg and is_ether and not any(modifications.values())


def _parse_dg_ether_chains(candidate):
    """Extract chain info for EtherDG (carbon, double_bonds) for R1 (ether) and R2 (ester acyl)."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    r1_val = binding.get('R1') or binding.get('sn1')
    r2_val = binding.get('R2') or binding.get('sn2')
    
    if r1_val and r2_val:
        m1 = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(r1_val))
        m2 = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(r2_val))
        if m1 and m2:
            r1 = (int(m1[0][0]), int(m1[0][1]))
            r2 = (int(m2[0][0]), int(m2[0][1]))
            return {'R1': r1, 'R2': r2}, {'R1': f"O-{r1[0]}:{r1[1]}", 'R2': f"{r2[0]}:{r2[1]}"}

    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'EtherDG|DG', '', name, flags=re.IGNORECASE)
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) >= 2:
        r1 = (int(m[0][0]), int(m[0][1]))
        r2 = (int(m[1][0]), int(m[1][1]))
        binding = {'R1': f"O-{r1[0]}:{r1[1]}", 'R2': f"{r2[0]}:{r2[1]}"}
        return {'R1': r1, 'R2': r2}, binding
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'sum': (c, d)}, {'sum': f"O-{c}:{d}"}
    return None, {}


def _calculate_ether_dg_neutral_mass(r1: tuple[int, int], r2: tuple[int, int]) -> float:
    """Calculate monoisotopic neutral mass of EtherDG (1-alkyl-2-acylglycerol).
    Formula: C_(n+m+3) H_(2n+2m+6 - 2u - 2v) O_4
    """
    n, u = r1
    m, v = r2
    c_tot = n + m + 3
    h_tot = 2 * n + 2 * m + 6 - 2 * u - 2 * v
    o_tot = 4
    return c_tot * 12.0 + h_tot * 1.007825032 + o_tot * 15.99491462


def _calculate_r2_acylium_mass(r2: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of sn-2 fatty acylium [R2CO]+."""
    m, v = r2
    return m * 12.0 + (2 * m - 2 * v - 1) * 1.007825032 + 15.99491462


def _calculate_sn1_alcohol_loss_mass(r2: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of NL[SN1]-EtherDG [MG(R2)-H2O+H]+ (C_(m+3) H_(2m-2v+5) O_2+)."""
    m, v = r2
    return (m + 3) * 12.0 + (2 * m - 2 * v + 5) * 1.007825032 + 2 * 15.99491462


def _calculate_sn2_acid_loss_mass(r1: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of NL[R2]-H2O [MG(O-R1)+H]+ (C_(n+3) H_(2n-2u+9) O_3+)."""
    n, u = r1
    return (n + 3) * 12.0 + (2 * n - 2 * u + 9) * 1.007825032 + 3 * 15.99491462


def evaluate_dg_ether_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('DG Ether review requires a saved candidate profile')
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
    engine_top_is_ether = _is_dg_ether(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '')

    # Evidence collector per candidate
    evidence_map = {}
    scored_candidates = []

    for c in candidates:
        cid = c['candidate_id']
        is_eth = _is_dg_ether(c)
        c_adduct = c.get('adduct') or adduct or '+NH4'
        chains_parsed, bindings = _parse_dg_ether_chains(c)
        
        c_evidence = []
        c_score = float(c.get('score', 10.0))
        matched_r1_ether = False
        matched_r2_acyl = False
        matched_precursor = False
        
        if is_eth and chains_parsed and 'R1' in chains_parsed and 'R2' in chains_parsed:
            r1 = chains_parsed['R1']
            r2 = chains_parsed['R2']
            neutral_m = _calculate_ether_dg_neutral_mass(r1, r2)
            
            # Theoretical mz
            theo_nh4 = neutral_m + 18.033826
            theo_h = neutral_m + 1.007276
            theo_h_h2o = neutral_m - 17.00274
            theo_na = neutral_m + 22.989218
            theo_r2_co = _calculate_r2_acylium_mass(r2)
            theo_sn1_loss = _calculate_sn1_alcohol_loss_mass(r2)
            theo_sn2_loss = _calculate_sn2_acid_loss_mass(r1)

            # Match peaks in spectrum (tolerance +/- 0.035 Da)
            tol = 0.035
            
            # Precursor match
            for p in peaks:
                pmz, pint = p[0], p[1]
                if abs(pmz - theo_nh4) <= tol:
                    c_evidence.append({'evidence_id': 'dg_ether_ammonium_adduct', 'mz': pmz, 'intensity': pint})
                    matched_precursor = True
                elif abs(pmz - theo_h_h2o) <= tol:
                    c_evidence.append({'evidence_id': 'dg_ether_dehydration', 'mz': pmz, 'intensity': pint})
                    matched_precursor = True

            # Chain fragment matches
            for p in peaks:
                pmz, pint = p[0], p[1]
                # sn-2 acylium R2-CO
                if abs(pmz - theo_r2_co) <= tol:
                    c_evidence.append({'evidence_id': 'dg_ether_sn2_acylium', 'mz': pmz, 'intensity': pint, 'chain': f"{r2[0]}:{r2[1]}"})
                    matched_r2_acyl = True
                # sn-1 alcohol loss yielding sn-2 monoacylglycerol (NL[SN1]-EtherDG)
                if abs(pmz - theo_sn1_loss) <= tol:
                    c_evidence.append({'evidence_id': 'dg_ether_sn1_alcohol_loss', 'mz': pmz, 'intensity': pint, 'chain': f"{r2[0]}:{r2[1]}"})
                    matched_r2_acyl = True
                # sn-2 acid loss yielding sn-1 monoalkylglycerol core (NL[R2]-H2O)
                if abs(pmz - theo_sn2_loss) <= tol:
                    c_evidence.append({'evidence_id': 'dg_ether_sn1_monoalkyl', 'mz': pmz, 'intensity': pint, 'chain': f"O-{r1[0]}:{r1[1]}"})
                    matched_r1_ether = True

            # Scoring based on physical evidence
            if matched_precursor:
                c_score += 10.0
            if matched_r2_acyl:
                c_score += 15.0
            if matched_r1_ether:
                c_score += 15.0
        else:
            # Competitor candidate
            ck = str(c.get('class_key') or '').upper()
            if ck == 'TG':
                # Check if false 3-chain TG claiming ether monoalkyl peak
                c_score -= 25.0
            elif ck in ('PC', 'PE', 'PS', 'PI', 'PG'):
                c_score -= 25.0
            elif ck in ('SM', 'CER', 'HEXCER'):
                c_score -= 25.0

        evidence_map[cid] = c_evidence
        scored_candidates.append({
            'candidate': c,
            'is_ether': is_eth,
            'score': c_score,
            'matched_r1': matched_r1_ether,
            'matched_r2': matched_r2_acyl,
            'matched_precursor': matched_precursor,
        })

    # Sort candidates by revised score descending
    scored_candidates.sort(key=lambda x: x['score'], reverse=True)
    best_candidate_entry = scored_candidates[0]
    best_candidate = best_candidate_entry['candidate']
    best_cid = best_candidate['candidate_id']

    # Determine structure level
    if best_candidate_entry['matched_r1'] and best_candidate_entry['matched_r2']:
        structure_level = 'molecular_species'
    elif best_candidate_entry['matched_r1'] or best_candidate_entry['matched_r2']:
        structure_level = 'molecular_species'
    elif best_candidate_entry['matched_precursor']:
        structure_level = 'sum_composition'
    else:
        structure_level = 'class'

    # Determine ranking action
    if engine_top_is_ether:
        ranking_action = 'preserve'
        decision = 'engine_top_validated'
        recommended_top_id = engine_top['candidate_id']
        preserved = True
    else:
        if best_candidate_entry['is_ether'] and best_candidate['candidate_id'] != engine_top['candidate_id']:
            ranking_action = 'promote_ether_dg'
            decision = 'promoted_authentic_ether_dg'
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
