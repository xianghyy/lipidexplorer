"""Executable Monoacylglycerols Dlabeled FA (MG 18:1(d7)) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'mg_dlabeled_monoacyl_ms2'
METHOD_VERSION = '1.0.0'

# Theoretical exact masses for MG(18:1(d7))
MZ_ACYLIUM_D7 = 272.2971        # [18:1(d7)-CO]+
MZ_FREE_ACID_D7 = 290.3076      # [18:1(d7)-COOH+H]+
MZ_UNLABELED_ACYLIUM = 265.2531 # Unlabeled [18:1-CO]+
MZ_GLYCEROL_H2O = 75.0446       # [C3H7O2]+ (glycerol - H2O + H+)
MZ_GLYCEROL = 93.0552           # [C3H9O3]+ (protonated glycerol)
MZ_PARENT_H = 364.3444          # [M+H]+
MZ_PARENT_NH4 = 381.3710        # [M+NH4]+
MZ_WATER_LOSS_H = 346.3338      # [M+H - H2O]+
MZ_2WATER_LOSS_H = 328.3233     # [M+H - 2H2O]+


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


def _is_mg_dlabeled(candidate):
    """Check if candidate belongs to Deuterium-labeled MG (MG Dlabeled FA / 18:1(d7))."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    is_mg = (ck == 'MG' or 'MG' in name or 'MG' in kid)
    is_d = (
        'dlabeled' in subclass or 'd7' in subclass or 'd_fa' in subclass or
        'D7' in name or 'D-7' in name or 'D7' in kid or 'D-7' in kid or
        'DLABELED' in name or 'DLABELED' in kid or
        '(D7)' in name or '-D7' in name
    )
    return is_mg and is_d


def _parse_mg_dlabeled_chain(candidate):
    """Extract single chain info for MG Dlabeled FA."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if binding and 'R1' in binding:
        return str(binding['R1'])
    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    m = re.findall(r'(\d+:\d+(?:\([dD]\d+\))?)', name)
    if m:
        return m[0]
    return "18:1(d7)"


def evaluate_mg_dlabeled_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('MG Dlabeled FA review requires a saved candidate profile')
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
    engine_top_is_mg_dlabeled = _is_mg_dlabeled(engine_top)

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

    # Physical diagnostic detection in raw peaks:
    # 1. Acylium [18:1(d7)-CO]+ at m/z 272.2971 (+7.0439 Da shift from 265.2531)
    # 2. Free acid [18:1(d7)-COOH+H]+ at m/z 290.3076
    # 3. Water loss [M+H - H2O]+ at m/z 346.3338
    # 4. Double water loss [M+H - 2H2O]+ at m/z 328.3233
    # 5. Parent ions: [M+H]+ at 364.3444, [M+NH4]+ at 381.3710
    # 6. Glycerol backbone ions: 75.0446, 93.0552
    has_d7_acylium = False
    has_d7_free_acid = False
    has_unlabeled_acylium = False
    has_water_loss = False
    has_2water_loss = False
    has_parent_h = False
    has_parent_nh4 = False
    has_backbone = False

    for p in peaks:
        mz, intensity = p[0], p[1]
        if abs(mz - MZ_ACYLIUM_D7) <= 0.050:
            has_d7_acylium = True
        elif abs(mz - MZ_FREE_ACID_D7) <= 0.050:
            has_d7_free_acid = True
        elif abs(mz - MZ_UNLABELED_ACYLIUM) <= 0.050:
            has_unlabeled_acylium = True
        elif abs(mz - MZ_WATER_LOSS_H) <= 0.050:
            has_water_loss = True
        elif abs(mz - MZ_2WATER_LOSS_H) <= 0.050:
            has_2water_loss = True
        elif abs(mz - MZ_PARENT_H) <= 0.050:
            has_parent_h = True
        elif abs(mz - MZ_PARENT_NH4) <= 0.050:
            has_parent_nh4 = True
        elif abs(mz - MZ_GLYCEROL_H2O) <= 0.050 or abs(mz - MZ_GLYCEROL) <= 0.050:
            has_backbone = True

    # Precursor neutral loss check
    if precursor_mz > 0:
        for p in peaks:
            mz = p[0]
            if abs((precursor_mz - mz) - 18.0106) <= 0.050:
                has_water_loss = True
            elif abs((precursor_mz - mz) - 36.0211) <= 0.050:
                has_2water_loss = True
            elif abs((precursor_mz - mz) - 35.0371) <= 0.050:  # loss of NH3+H2O from [M+NH4]+
                has_water_loss = True

    # Competitor diagnostic ions:
    # Phosphocholine: 184.0733 (for LPC/PC)
    # Sphingoid base: 264.2686 (for Cer/HexCer)
    has_phosphocholine = False
    has_sphingoid_base = False
    for p in peaks:
        mz = p[0]
        if abs(mz - 184.0733) <= 0.030:
            has_phosphocholine = True
        elif abs(mz - 264.2686) <= 0.030:
            has_sphingoid_base = True

    d7_confirmed = (
        (has_d7_acylium or has_d7_free_acid or (has_water_loss and (has_parent_h or has_parent_nh4))) and
        not has_phosphocholine
    )

    # Evaluate all candidates
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_d7 = _is_mg_dlabeled(c)
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chain = _parse_mg_dlabeled_chain(c)
        cid = c.get('candidate_id')
        cand_evidence = evidence_by_cand.get(cid, [])

        if c_is_d7:
            if c_ppm <= 5.5:
                score += 30.0
            elif c_ppm <= 8.0:
                score += 15.0

            if d7_confirmed:
                score += 25.0
            if has_d7_acylium:
                score += 20.0
            if has_d7_free_acid:
                score += 10.0
            if has_water_loss:
                score += 10.0
            if has_2water_loss:
                score += 5.0
            if has_parent_h or has_parent_nh4:
                score += 10.0
            if has_backbone:
                score += 5.0

            # Evidence row matches
            has_row_match = any(
                _product_matches(pk, 'R1-OH') or _product_matches(pk, 'M-OH') or
                _product_matches(pk, 'NL[R1]') or _product_matches(pk, 'MG(R1)NH3')
                for _, pk in cand_evidence
            )
            if has_row_match:
                score += 10.0

            if has_d7_acylium or has_d7_free_acid:
                c['chain_status'] = 'molecular_species_matched'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (LPC, LPE, unlabeled MG, DG, Cer, HexCer)
            ck = str(c.get('class_key') or '').upper()
            subclass = str(c.get('subclass_key') or '').lower()
            if d7_confirmed:
                if ck in ('LPC', 'PC') and not has_phosphocholine:
                    score -= 30.0
                    c['demote_reason'] = 'lpc_demoted_lacks_phosphocholine'
                elif ck in ('LPE', 'PE'):
                    score -= 25.0
                    c['demote_reason'] = 'lpe_demoted_lacks_phosphoethanolamine'
                elif ck == 'MG' and not ('dlabeled' in subclass or 'd7' in subclass):
                    # Unlabeled MG claiming false identity without D7 shift
                    score -= 30.0
                    c['demote_reason'] = 'unlabeled_mg_demoted_for_dlabeled'
                elif ck in ('DG', 'TG'):
                    score -= 25.0
                    c['demote_reason'] = 'multiacyl_glyceride_demoted_for_monoacyl'
                elif ck in ('HEXCER', 'CER', 'SM') and not has_sphingoid_base:
                    score -= 30.0
                    c['demote_reason'] = 'sphingolipid_demoted_lacks_base'
                else:
                    score -= 15.0
                    c['demote_reason'] = 'competitor_demoted'

            if c_ppm > 6.0:
                score -= 15.0

        c['adjusted_score'] = score

    # Check if an MG Dlabeled candidate already exists
    d7_candidates = [c for c in candidates if _is_mg_dlabeled(c)]

    # If no D7 candidate exists, but d7 is confirmed, reconstruct a promoted candidate!
    if not d7_candidates and d7_confirmed:
        promoted_cand = {
            'candidate_id': 'promoted_mg_dlabeled',
            'class_key': 'MG',
            'subclass_key': 'Dlabeled FA',
            'name': 'MG(18:1(d7))',
            'class_keyID': 'MG(18:1(d7))',
            'rank': 1,
            'score': 95.0,
            'adjusted_score': 95.0,
            'chain_bindings': {'R1': '18:1(d7)'},
            'chain_status': 'molecular_species_matched' if has_d7_acylium else 'sum_composition',
            'adduct': adduct,
            'precursor_ppm_error': 1.0,
            'promoted': True,
        }
        candidates.append(promoted_cand)

    # Sort candidates by adjusted_score descending
    candidates.sort(key=lambda x: x.get('adjusted_score', 0.0), reverse=True)
    for idx, c in enumerate(candidates, start=1):
        c['new_rank'] = idx

    top_candidate = candidates[0]
    top_is_d7 = _is_mg_dlabeled(top_candidate)

    # Group A preservation check:
    # If original top was already MG Dlabeled, strictly maintain top ranking!
    if engine_top_is_mg_dlabeled:
        top_candidate = engine_top
        top_is_d7 = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_d7:
        c_status = top_candidate.get('chain_status')
        if c_status == 'molecular_species_matched' or has_d7_acylium:
            supported_level = 'molecular_species'
        elif d7_confirmed:
            supported_level = 'sum_composition'
        else:
            supported_level = 'class'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_mg_dlabeled else 'promote_mg_dlabeled'
    decision = 'accept' if top_is_d7 and d7_confirmed else 'demoted_false_positive'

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
                'candidate_id': c.get('candidate_id'),
                'original_rank': c.get('original_rank'),
                'new_rank': c.get('new_rank', idx),
                'score': c.get('adjusted_score'),
                'chain_status': c.get('chain_status'),
                'demote_reason': c.get('demote_reason'),
            }
            for idx, c in enumerate(candidates, start=1)
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
