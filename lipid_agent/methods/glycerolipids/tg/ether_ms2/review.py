"""Executable Ether alkyldiacylglycerol (TG EtherTG) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'tg_ether_ms2'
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


def _is_tg_ether(candidate):
    """Check if candidate belongs to EtherTG (1-alkyl-2,3-diacylglycerols)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    
    # Must not be deuterium labeled
    if 'dlabeled' in subclass or 'd7' in subclass or 'd5' in subclass or 'd7' in name.lower() or 'dlabeled' in name.lower() or 'd5' in name.lower():
        return False
        
    is_tg = (ck == 'TG' or 'TG' in name or 'TG' in kid)
    is_ether = (
        'ethertg' in subclass or 'ether' in subclass or 'alkyl-acyl' in subclass or 'alkenyl-acyl' in subclass or
        'alkyldiacylglycerols' in subclass or 'plasmanyl' in subclass or 'tg(o-)' in subclass or
        'O-' in name or 'O-' in kid or 'o-' in name or 'o-' in kid or
        'P-' in name or 'P-' in kid or 'p-' in name or 'p-' in kid
    )
    return is_tg and is_ether and not any(modifications.values())


def _parse_tg_ether_chains(candidate):
    """Extract chain info for EtherTG (carbon, double_bonds) for R1 (ether), R2 (sn-2 acyl), R3 (sn-3 acyl)."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    r1_val = binding.get('R1') or binding.get('sn1')
    r2_val = binding.get('R2') or binding.get('sn2')
    r3_val = binding.get('R3') or binding.get('sn3')
    
    if r1_val and r2_val and r3_val:
        m1 = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(r1_val))
        m2 = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(r2_val))
        m3 = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(r3_val))
        if m1 and m2 and m3:
            r1 = (int(m1[0][0]), int(m1[0][1]))
            r2 = (int(m2[0][0]), int(m2[0][1]))
            r3 = (int(m3[0][0]), int(m3[0][1]))
            return {'R1': r1, 'R2': r2, 'R3': r3}, {'R1': f"O-{r1[0]}:{r1[1]}", 'R2': f"{r2[0]}:{r2[1]}", 'R3': f"{r3[0]}:{r3[1]}"}

    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'EtherTG|TG', '', name, flags=re.IGNORECASE)
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) >= 3:
        r1 = (int(m[0][0]), int(m[0][1]))
        r2 = (int(m[1][0]), int(m[1][1]))
        r3 = (int(m[2][0]), int(m[2][1]))
        binding = {'R1': f"O-{r1[0]}:{r1[1]}", 'R2': f"{r2[0]}:{r2[1]}", 'R3': f"{r3[0]}:{r3[1]}"}
        return {'R1': r1, 'R2': r2, 'R3': r3}, binding
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'sum': (c, d)}, {'sum': f"O-{c}:{d}"}
    return None, {}


def _calculate_ether_tg_neutral_mass(r1: tuple[int, int], r2: tuple[int, int], r3: tuple[int, int]) -> float:
    """Calculate monoisotopic neutral mass of EtherTG (1-alkyl-2,3-diacylglycerol).
    Formula: C_(n+m+k+3) H_(2n+2m+2k+4 - 2u - 2v - 2w) O_5
    """
    n, u = r1
    m, v = r2
    k, w = r3
    c_tot = n + m + k + 3
    h_tot = 2 * n + 2 * m + 2 * k + 4 - 2 * u - 2 * v - 2 * w
    o_tot = 5
    return c_tot * 12.0 + h_tot * 1.007825032 + o_tot * 15.99491462


def _calculate_sn1_alcohol_loss_nh4(r2: tuple[int, int], r3: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of NL[SN1]-EtherTG-NH4 (C_(m+k+3) H_(2m+2k+1-2v-2w) O_4+)."""
    m, v = r2
    k, w = r3
    c = m + k + 3
    h = 2 * m + 2 * k + 1 - 2 * v - 2 * w
    return c * 12.0 + h * 1.007825032 + 4 * 15.99491462


def _calculate_sn2_acid_loss_nh4(r1: tuple[int, int], r3: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of NL[SN2]-EtherTG-NH4 (C_(n+k+3) H_(2n+2k+4-2u-2w) O_3+)."""
    n, u = r1
    k, w = r3
    c = n + k + 3
    h = 2 * n + 2 * k + 4 - 2 * u - 2 * w
    return c * 12.0 + h * 1.007825032 + 3 * 15.99491462


def _calculate_sn3_acid_loss_nh4(r1: tuple[int, int], r2: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of NL[SN3]-EtherTG-NH4 (C_(n+m+3) H_(2n+2m+4-2u-2v) O_3+)."""
    n, u = r1
    m, v = r2
    c = n + m + 3
    h = 2 * n + 2 * m + 4 - 2 * u - 2 * v
    return c * 12.0 + h * 1.007825032 + 3 * 15.99491462


def _calculate_sn2_acid_loss_na(r1: tuple[int, int], r3: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of NL[SN2]-EtherTG-Na (C_(n+k+3) H_(2n+2k+3-2u-2w) O_3 Na+)."""
    n, u = r1
    k, w = r3
    c = n + k + 3
    h = 2 * n + 2 * k + 3 - 2 * u - 2 * w
    return c * 12.0 + h * 1.007825032 + 3 * 15.99491462 + 22.989218


def _calculate_sn3_acid_loss_na(r1: tuple[int, int], r2: tuple[int, int]) -> float:
    """Calculate monoisotopic mass of NL[SN3]-EtherTG-Na (C_(n+m+3) H_(2n+2m+3-2u-2v) O_3 Na+)."""
    n, u = r1
    m, v = r2
    c = n + m + 3
    h = 2 * n + 2 * m + 3 - 2 * u - 2 * v
    return c * 12.0 + h * 1.007825032 + 3 * 15.99491462 + 22.989218



def evaluate_tg_ether_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('TG Ether review requires a saved candidate profile')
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
    engine_top_is_ether = _is_tg_ether(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '+NH4')

    evidence_map = {}
    scored_candidates = []

    for c in candidates:
        cid = c['candidate_id']
        is_eth = _is_tg_ether(c)
        c_adduct = c.get('adduct') or adduct or '+NH4'
        chains_parsed, bindings = _parse_tg_ether_chains(c)
        
        c_evidence = []
        c_score = float(c.get('score', 10.0))
        matched_r1_loss = False
        matched_r2_loss = False
        matched_r3_loss = False
        matched_precursor = False
        
        if is_eth and chains_parsed and 'R1' in chains_parsed and 'R2' in chains_parsed and 'R3' in chains_parsed:
            r1 = chains_parsed['R1']
            r2 = chains_parsed['R2']
            r3 = chains_parsed['R3']
            neutral_m = _calculate_ether_tg_neutral_mass(r1, r2, r3)
            
            # Theoretical precursor masses
            theo_nh4 = neutral_m + 18.033826
            theo_na = neutral_m + 22.989218
            
            # Neutral losses from [M+NH4]+ (NL[SN1]-EtherTG-NH4, NL[SN2]-EtherTG-NH4, NL[SN3]-EtherTG-NH4)
            theo_sn1_nh4 = _calculate_sn1_alcohol_loss_nh4(r2, r3)
            theo_sn2_nh4 = _calculate_sn2_acid_loss_nh4(r1, r3)
            theo_sn3_nh4 = _calculate_sn3_acid_loss_nh4(r1, r2)
            
            # Neutral losses from [M+Na]+ (NL[SN2]-EtherTG-Na, NL[SN3]-EtherTG-Na)
            theo_sn2_na = _calculate_sn2_acid_loss_na(r1, r3)
            theo_sn3_na = _calculate_sn3_acid_loss_na(r1, r2)

            tol = 0.035
            
            # Match precursor
            for p in peaks:
                pmz, pint = p[0], p[1]
                if abs(pmz - theo_nh4) <= tol:
                    c_evidence.append({'evidence_id': 'tg_ether_ammonium_adduct', 'mz': pmz, 'intensity': pint})
                    matched_precursor = True
                elif abs(pmz - theo_na) <= tol:
                    c_evidence.append({'evidence_id': 'tg_ether_sodium_adduct', 'mz': pmz, 'intensity': pint})
                    matched_precursor = True

            # Match neutral loss fragments
            for p in peaks:
                pmz, pint = p[0], p[1]
                # SN1 ether alcohol loss (NL[SN1]-EtherTG-NH4)
                if abs(pmz - theo_sn1_nh4) <= tol:
                    c_evidence.append({'evidence_id': 'tg_ether_sn1_alcohol_loss', 'mz': pmz, 'intensity': pint, 'chain': f"O-{r1[0]}:{r1[1]}"})
                    matched_r1_loss = True
                # SN2 fatty acid loss (NL[SN2]-EtherTG-NH4 or NL[SN2]-EtherTG-Na)
                if abs(pmz - theo_sn2_nh4) <= tol or abs(pmz - theo_sn2_na) <= tol:
                    c_evidence.append({'evidence_id': 'tg_ether_sn2_acid_loss', 'mz': pmz, 'intensity': pint, 'chain': f"{r2[0]}:{r2[1]}"})
                    matched_r2_loss = True
                # SN3 fatty acid loss (NL[SN3]-EtherTG-NH4 or NL[SN3]-EtherTG-Na)
                if abs(pmz - theo_sn3_nh4) <= tol or abs(pmz - theo_sn3_na) <= tol:
                    c_evidence.append({'evidence_id': 'tg_ether_sn3_acid_loss', 'mz': pmz, 'intensity': pint, 'chain': f"{r3[0]}:{r3[1]}"})
                    matched_r3_loss = True

            # Scoring based on physical evidence
            if matched_precursor:
                c_score += 10.0
            if matched_r1_loss:
                c_score += 15.0
            if matched_r2_loss:
                c_score += 15.0
            if matched_r3_loss:
                c_score += 15.0
        else:
            # Competitor candidate
            ck = str(c.get('class_key') or '').upper()
            if ck == 'TG':
                # Triacyl TG claiming isobaric mass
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
            'matched_r1': matched_r1_loss,
            'matched_r2': matched_r2_loss,
            'matched_r3': matched_r3_loss,
            'matched_precursor': matched_precursor,
        })

    # Sort candidates by revised score descending
    scored_candidates.sort(key=lambda x: x['score'], reverse=True)
    best_candidate_entry = scored_candidates[0]
    best_candidate = best_candidate_entry['candidate']

    # Structure level
    losses_matched = sum([best_candidate_entry['matched_r1'], best_candidate_entry['matched_r2'], best_candidate_entry['matched_r3']])
    if losses_matched >= 2:
        structure_level = 'molecular_species'
    elif losses_matched == 1:
        structure_level = 'molecular_species'
    elif best_candidate_entry['matched_precursor']:
        structure_level = 'sum_composition'
    else:
        structure_level = 'class'

    # Ranking action
    if engine_top_is_ether:
        ranking_action = 'preserve'
        decision = 'engine_top_validated'
        recommended_top_id = engine_top['candidate_id']
        preserved = True
    else:
        if best_candidate_entry['is_ether'] and best_candidate['candidate_id'] != engine_top['candidate_id']:
            ranking_action = 'promote_ether_tg'
            decision = 'promoted_authentic_ether_tg'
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
