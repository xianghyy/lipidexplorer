"""Executable Monoacylglyceryl trimethylhomoserine (LDGTS monoacyl) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'ldgts_monoacyl_ms2'
METHOD_VERSION = '1.0.0'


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


def _is_ldgts(candidate):
    """Check if candidate belongs to LDGTS (lyso-DGTS / Monoacylglyceryl trimethylhomoserine)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    return (
        ck == 'LDGTS' or
        ('DGTS' in ck and ('mono' in subclass or 'lyso' in subclass or 'mono' in name.lower() or 'lyso' in name.lower())) or
        'LDGTS' in name or 'LDGTS' in kid or 'LYSODGTS' in name or 'LYSODGTS' in kid
    )


def _calculate_fa_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of free fatty acid C(c):D(db) H(2c-2db) O2."""
    return c * 12.0 + (2 * c - 2 * db) * 1.007825032 + 2 * 15.99491462


def _calculate_acylium_masses(c: int, db: int):
    """Calculate monoisotopic masses of fatty acylium cations:
    1. LipidExplorer XML substituent ion [R1-CO]+: c*12 + (2c+1-2db)*H + O
    2. Classical acylium cation [RCO]+: c*12 + (2c-1-2db)*H + O
    """
    h = 1.007825032
    o = 15.99491462
    c_m = 12.0
    xml_ion = c * c_m + (2 * c + 1 - 2 * db) * h + o
    classical_ion = c * c_m + (2 * c - 1 - 2 * db) * h + o
    return [xml_ion, classical_ion]


def _parse_ldgts_chain(candidate):
    """Extract single chain info for LDGTS (carbon, double_bonds)."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if binding and 'R1' in binding:
        m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(binding['R1']))
        if m:
            return (int(m[0][0]), int(m[0][1])), binding

    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'LDGTS|LysoDGTS|DGTS', '', name, flags=re.IGNORECASE)
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) >= 1:
        c, d = int(m[0][0]), int(m[0][1])
        return (c, d), {'R1': f"{c}:{d}"}
    return None, {}


def evaluate_ldgts_monoacyl_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('LDGTS monoacyl review requires a saved candidate profile')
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
    engine_top_is_ldgts = _is_ldgts(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '+H')

    # Map interpretations from evidence_rows if present
    evidence_rows = profile.get('evidence_rows', [])
    evidence_by_cand = {}
    for row in evidence_rows:
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if cid and item.get('identity_valid') and item.get('applicability', {}).get('status') != 'not_applicable':
                evidence_by_cand.setdefault(cid, []).append((row.get('evidence_id', ''), item.get('product_key', '')))

    # Physical Headgroup & Backbone detection in raw peaks:
    # 1. C7H14NO2+ (m/z 144.1019): Trimethylhomoserine (TMHS) headgroup cation
    # 2. C10H22NO5+ (m/z 236.1492): Deacylated glyceryl-TMHS backbone cation
    # 3. Minor betaine ions: 204.1230, 175.1203, 173.1046, 162.1125, 130.0863
    has_144 = False
    has_236 = False
    has_minor = False
    int_144 = 0.0
    int_236 = 0.0

    for p in peaks:
        mz, intensity = p[0], p[1]
        if abs(mz - 144.1019) <= 0.060:
            has_144 = True
            int_144 = max(int_144, intensity)
        elif abs(mz - 236.1492) <= 0.060:
            has_236 = True
            int_236 = max(int_236, intensity)
        elif any(abs(mz - m) <= 0.050 for m in [204.1230, 175.1203, 173.1046, 162.1125, 130.0863]):
            has_minor = True

    # Competitor diagnostic ions:
    # Phosphocholine: 184.0733 (for LPC)
    # Sphingoid base: 264.2686 (for Cer/HexCer)
    has_phosphocholine = False
    has_sphingoid_base = False
    for p in peaks:
        mz = p[0]
        if abs(mz - 184.0733) <= 0.030:
            has_phosphocholine = True
        elif abs(mz - 264.2686) <= 0.030:
            has_sphingoid_base = True

    betaine_confirmed = (has_144 and has_236) or (has_144 and int_144 > 50) or (has_236 and int_236 > 50)

    # Evaluate all candidates
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_ldgts = _is_ldgts(c)
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chain_info, bindings = _parse_ldgts_chain(c)
        cid = c.get('candidate_id')
        cand_evidence = evidence_by_cand.get(cid, [])

        if c_is_ldgts:
            if c_ppm <= 5.5:
                score += 30.0
            elif c_ppm <= 8.0:
                score += 15.0

            if betaine_confirmed:
                score += 25.0
            if has_144:
                score += 5.0
            if has_236:
                score += 5.0
            if has_minor:
                score += 3.0

            # Evidence row matches
            has_row_class = any(
                _product_matches(pk, 'C7H14NO2') or _product_matches(pk, 'C10H22NO5') or
                _product_matches(pk, 'M+H') or _product_matches(pk, 'M+Na')
                for _, pk in cand_evidence
            )
            if has_row_class:
                score += 10.0

            # Single chain verification:
            # 1. Acylium [R1CO]+ in peaks or evidence rows
            # 2. Precursor - 236.1492 = fa_mass
            chain_matched = False
            for _, pk in cand_evidence:
                if _product_matches(pk, 'R1-CO'):
                    chain_matched = True

            if chain_info and peaks and precursor_mz > 0:
                c_num, d_num = chain_info
                acyl_mzs = _calculate_acylium_masses(c_num, d_num)
                fa_m = _calculate_fa_mass(c_num, d_num)
                ketene_m = fa_m - 18.01056

                pos_acyl_match = any(abs(p[0] - ac) <= 0.050 for p in peaks for ac in acyl_mzs)
                ketene_loss_match = abs((precursor_mz - 236.1492) - ketene_m) <= 0.060 and has_236
                fa_loss_match = abs((precursor_mz - 218.1386) - fa_m) <= 0.060

                if pos_acyl_match or ketene_loss_match or fa_loss_match:
                    chain_matched = True

            if chain_matched:
                score += 20.0
                c['chain_status'] = 'molecular_species_matched'
            elif chain_info:
                score += 8.0
                c['chain_status'] = 'sum_composition'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (LPC, LPE, MG, diacyl DGTS, HexCer, Cer)
            ck = str(c.get('class_key') or '').upper()
            if betaine_confirmed:
                if ck in ('LPC', 'PC') and not has_phosphocholine:
                    score -= 30.0
                    c['demote_reason'] = 'lpc_demoted_lacks_phosphocholine'
                elif ck in ('LPE', 'PE'):
                    score -= 25.0
                    c['demote_reason'] = 'lpe_demoted_lacks_phosphoethanolamine'
                elif ck == 'MG':
                    score -= 25.0
                    c['demote_reason'] = 'mg_demoted_has_betaine_headgroup'
                elif ck == 'DGTS':
                    score -= 20.0
                    c['demote_reason'] = 'diacyl_dgts_demoted_for_monoacyl'
                elif ck in ('HEXCER', 'CER', 'SM') and not has_sphingoid_base:
                    score -= 30.0
                    c['demote_reason'] = 'sphingolipid_demoted_lacks_base'
                else:
                    score -= 15.0
                    c['demote_reason'] = 'competitor_demoted'

            if c_ppm > 6.0:
                score -= 15.0

        c['adjusted_score'] = score

    # Sort candidates by adjusted_score descending
    candidates.sort(key=lambda x: x.get('adjusted_score', 0.0), reverse=True)
    for idx, c in enumerate(candidates, start=1):
        c['new_rank'] = idx

    top_candidate = candidates[0]
    top_is_ldgts = _is_ldgts(top_candidate)

    # Group A preservation check:
    # If original top was already LDGTS, strictly maintain top ranking!
    if engine_top_is_ldgts:
        top_candidate = engine_top
        top_is_ldgts = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_ldgts:
        c_status = top_candidate.get('chain_status')
        if c_status == 'molecular_species_matched':
            supported_level = 'molecular_species'
        elif betaine_confirmed or top_candidate.get('chain_status') == 'sum_composition':
            supported_level = 'sum_composition'
        else:
            supported_level = 'class'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_ldgts else 'promote_ldgts'
    decision = 'accept' if top_is_ldgts and betaine_confirmed else 'demoted_false_positive'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'decision': decision,
        'ranking_action': ranking_action,
        'original_ranking_preserved': (ranking_action == 'preserve'),
        'supported_structure_level': supported_level,
        'preferred_candidate_id': top_candidate.get('candidate_id'),
        'engine_top_candidate_id': engine_top.get('candidate_id'),
        'recommended_top_candidate_id': top_candidate.get('candidate_id'),
        'candidates': candidates,
        'pairwise_comparisons': [
            {
                'baseline_top': engine_top.get('name'),
                'baseline_class': engine_top.get('class_key'),
                'recommended_top': top_candidate.get('name'),
                'recommended_class': top_candidate.get('class_key'),
                'has_144': has_144,
                'has_236': has_236,
                'action': ranking_action,
            }
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
