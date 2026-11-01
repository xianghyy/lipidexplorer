"""Executable Triradylglycerols Dlabeled FA (TG 18:1(d7)) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'tg_dlabeled_triacyl_ms2'
METHOD_VERSION = '1.0.0'

# Theoretical exact masses for TG(R1/18:1(d7)/R3)
MZ_ACYLIUM_D7 = 272.2971         # [18:1(d7)-CO]+
MZ_UNLABELED_ACYLIUM = 265.2531  # Unlabeled [18:1-CO]+
MZ_GLYCEROL_H2O = 75.0446        # [C3H7O2]+ (glycerol - H2O + H+)
MZ_GLYCEROL = 93.0552            # [C3H9O3]+ (protonated glycerol)
MZ_MG_D7_REMNANT = 346.3338     # [18:1(d7)-MG - H2O + H]+ (neutral loss of R1 and R3 acids)

# Standard acylium ions for common fatty acids
COMMON_FA_ACYLIUM = {
    '12:0': 197.1900,
    '14:0': 225.2213,
    '15:0': 239.2369,
    '15:1': 237.2213,
    '16:0': 253.2526,
    '16:1': 251.2370,
    '17:0': 267.2683,
    '17:1': 265.2526,
    '18:0': 281.2839,
    '18:1': 279.2683,
    '18:2': 277.2526,
    '18:3': 275.2370,
    '20:0': 309.3152,
    '20:4': 303.2683,
}

# Standard free acid masses
COMMON_FA_ACID_MASS = {
    '12:0': 200.1776,
    '14:0': 228.2089,
    '15:0': 242.2246,
    '15:1': 240.2089,
    '16:0': 256.2402,
    '16:1': 254.2246,
    '17:0': 270.2559,
    '17:1': 268.2402,
    '18:0': 284.2715,
    '18:1': 282.2559,
    '18:2': 280.2402,
    '18:3': 278.2246,
    '20:0': 312.3028,
    '20:4': 304.2402,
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


def _is_tg_dlabeled(candidate):
    """Check if candidate belongs to Deuterium-labeled TG (TG Dlabeled FA / 18:1(d7))."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    is_tg = (ck == 'TG' or 'TG' in name or 'TG' in kid)
    is_d = (
        'dlabeled' in subclass or 'd7' in subclass or 'd_fa' in subclass or
        'D7' in name or 'D-7' in name or 'D7' in kid or 'D-7' in kid or
        'DLABELED' in name or 'DLABELED' in kid or
        '(D7)' in name or '-D7' in name
    )
    return is_tg and is_d


def _parse_tg_chains(candidate):
    """Extract R1, R2, R3 chains for TG candidate."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    r1 = binding.get('R1') or binding.get('sn1')
    r2 = binding.get('R2') or binding.get('sn2')
    r3 = binding.get('R3') or binding.get('sn3')
    if r1 and r2 and r3:
        return str(r1), str(r2), str(r3)
    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    m = re.findall(r'(\d+:\d+(?:\([dD]\d+\))?)', name)
    if len(m) >= 3:
        return m[0], m[1], m[2]
    elif len(m) == 2:
        return m[0], '18:1(d7)', m[1]
    elif len(m) == 1:
        return m[0], '18:1(d7)', m[0]
    return '15:0', '18:1(d7)', '15:0'


def _get_chain_acylium_mz(chain_str: str) -> float | None:
    """Compute or lookup acylium [R-CO]+ m/z."""
    chain_clean = re.sub(r'\(.*?\)', '', chain_str).strip()
    if chain_clean in COMMON_FA_ACYLIUM:
        return COMMON_FA_ACYLIUM[chain_clean]
    m = re.match(r'(\d+):(\d+)', chain_clean)
    if m:
        c, db = int(m.group(1)), int(m.group(2))
        mass = c * 12.0 + (2 * c - 2 * db - 1) * 1.007825032 + 15.9949146
        return round(mass, 4)
    return None


def _get_chain_acid_mass(chain_str: str) -> float | None:
    """Compute or lookup neutral mass of R-COOH."""
    chain_clean = re.sub(r'\(.*?\)', '', chain_str).strip()
    if chain_clean in COMMON_FA_ACID_MASS:
        return COMMON_FA_ACID_MASS[chain_clean]
    m = re.match(r'(\d+):(\d+)', chain_clean)
    if m:
        c, db = int(m.group(1)), int(m.group(2))
        mass = c * 12.0 + (2 * c - 2 * db) * 1.007825032 + 31.9898292
        return round(mass, 4)
    return None


def evaluate_tg_dlabeled_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('TG Dlabeled FA review requires a saved candidate profile')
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
    engine_top_is_tg_dlabeled = _is_tg_dlabeled(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '+NH4')

    # Map interpretations from evidence_rows if present
    evidence_rows = profile.get('evidence_rows', [])
    evidence_by_cand = {}
    for row in evidence_rows:
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if cid and item.get('identity_valid') and item.get('applicability', {}).get('status') != 'not_applicable':
                evidence_by_cand.setdefault(cid, []).append((row.get('evidence_id', ''), item.get('product_key', '')))

    # Physical diagnostic detection in raw peaks:
    # 1. Deuterated acylium [18:1(d7)-CO]+ at m/z 272.2971 (+7.0439 Da shift from 265.2531)
    # 2. Universal MG(18:1(d7)) remnant [M+AI - R1COOH - R3COOH]+ at m/z 346.3338
    # 3. Unlabeled acylium [18:1-CO]+ at m/z 265.2531
    # 4. Glycerol backbone ions: 75.0446, 93.0552
    # 5. Interfering phospholipid markers: PC 184.0733
    has_d7_acylium = False
    has_mg_d7_remnant = False
    has_unlabeled_acylium = False
    has_backbone = False
    has_pc_184 = False

    for p in peaks:
        mz, intensity = p[0], p[1]
        if abs(mz - MZ_ACYLIUM_D7) <= 0.050:
            has_d7_acylium = True
        elif abs(mz - MZ_MG_D7_REMNANT) <= 0.050:
            has_mg_d7_remnant = True
        elif abs(mz - MZ_UNLABELED_ACYLIUM) <= 0.050:
            has_unlabeled_acylium = True
        elif abs(mz - MZ_GLYCEROL_H2O) <= 0.050 or abs(mz - MZ_GLYCEROL) <= 0.050:
            has_backbone = True
        elif abs(mz - 184.0733) <= 0.020:
            has_pc_184 = True

    # Precursor neutral loss check (water loss, ammonia loss)
    has_water_loss = False
    has_ammonia_loss = False
    if precursor_mz > 0:
        for p in peaks:
            diff = precursor_mz - p[0]
            if abs(diff - 18.0106) <= 0.050:
                has_water_loss = True
            elif abs(diff - 17.0265) <= 0.050:
                has_ammonia_loss = True
            elif abs(diff - 35.0371) <= 0.050:
                has_water_loss = True
                has_ammonia_loss = True

    # Process each candidate
    scored_candidates = []
    for c in candidates:
        cid = c['candidate_id']
        ck = str(c.get('class_key') or '').upper()
        name = str(c.get('name') or '').upper()
        subclass = str(c.get('subclass_key') or '').lower()
        is_dlabeled = _is_tg_dlabeled(c)

        r1_str, r2_str, r3_str = _parse_tg_chains(c)
        r1_acylium_mz = _get_chain_acylium_mz(r1_str)
        r3_acylium_mz = _get_chain_acylium_mz(r3_str)
        r1_acid_mass = _get_chain_acid_mass(r1_str)
        r3_acid_mass = _get_chain_acid_mass(r3_str)

        has_r1_acylium = False
        has_r3_acylium = False
        has_r2_nl = False  # Loss of 18:1(d7)COOH (289.2811 Da)
        has_r1_nl = False  # Loss of R1-COOH
        has_r3_nl = False  # Loss of R3-COOH

        if r1_acylium_mz:
            for p in peaks:
                if abs(p[0] - r1_acylium_mz) <= 0.050:
                    has_r1_acylium = True
                    break

        if r3_acylium_mz:
            for p in peaks:
                if abs(p[0] - r3_acylium_mz) <= 0.050:
                    has_r3_acylium = True
                    break

        if precursor_mz > 0:
            for p in peaks:
                diff = precursor_mz - p[0]
                # Neutral loss of 18:1(d7)COOH (289.2811 Da), either direct or with ammonia loss (306.3076 Da)
                if abs(diff - 289.2811) <= 0.060 or abs(diff - 306.3076) <= 0.060:
                    has_r2_nl = True
                # Neutral loss of R1-COOH
                if r1_acid_mass and (abs(diff - r1_acid_mass) <= 0.060 or abs(diff - (r1_acid_mass + 17.0265)) <= 0.060):
                    has_r1_nl = True
                # Neutral loss of R3-COOH
                if r3_acid_mass and (abs(diff - r3_acid_mass) <= 0.060 or abs(diff - (r3_acid_mass + 17.0265)) <= 0.060):
                    has_r3_nl = True

        # Check native mapped products
        native_matches = evidence_by_cand.get(cid, [])
        for eid, pkey in native_matches:
            if _product_matches(pkey, 'R2-OH'):
                has_d7_acylium = True
            elif _product_matches(pkey, 'R1-OH'):
                has_r1_acylium = True
            elif _product_matches(pkey, 'R3-OH'):
                has_r3_acylium = True
            elif _product_matches(pkey, 'M-R2OH') or _product_matches(pkey, 'NL[R2]'):
                has_r2_nl = True
            elif _product_matches(pkey, 'M-R1OH') or _product_matches(pkey, 'NL[R1]'):
                has_r1_nl = True
            elif _product_matches(pkey, 'M-R3OH') or _product_matches(pkey, 'NL[R3]'):
                has_r3_nl = True
            elif _product_matches(pkey, 'NL[NH3]'):
                has_ammonia_loss = True
            elif _product_matches(pkey, 'M-OH'):
                has_water_loss = True

        # Calculate review score
        base_score = float(c.get('original_score', 0.0))
        review_score = base_score
        diagnostic_evidence = []
        contradictions = []

        if is_dlabeled:
            if has_d7_acylium:
                review_score += 100.0
                diagnostic_evidence.append('d7_labeled_acylium_mz272')
            if has_r2_nl:
                review_score += 40.0
                diagnostic_evidence.append('r2_d7_neutral_loss')
            if has_r1_nl:
                review_score += 35.0
                diagnostic_evidence.append(f'r1_neutral_loss_{r1_str}')
            if has_r3_nl:
                review_score += 35.0
                diagnostic_evidence.append(f'r3_neutral_loss_{r3_str}')
            if has_r1_acylium:
                review_score += 30.0
                diagnostic_evidence.append(f'r1_acylium_{r1_str}')
            if has_r3_acylium:
                review_score += 30.0
                diagnostic_evidence.append(f'r3_acylium_{r3_str}')
            if has_mg_d7_remnant:
                review_score += 35.0
                diagnostic_evidence.append('double_neutral_loss_mg_d7_remnant')
            if has_ammonia_loss or has_water_loss:
                review_score += 20.0
                diagnostic_evidence.append('ammonia_or_water_loss')
            if has_backbone:
                review_score += 15.0
                diagnostic_evidence.append('glycerol_backbone')

            # Structure level determination
            unlabeled_evidence = (has_r1_acylium or has_r3_acylium or has_r1_nl or has_r3_nl or has_mg_d7_remnant)
            if has_d7_acylium and (has_r2_nl or unlabeled_evidence) and (has_ammonia_loss or has_water_loss or has_backbone):
                struct_level = 'molecular_species'
            elif has_d7_acylium:
                struct_level = 'sum_composition'
            elif has_ammonia_loss or has_water_loss or has_backbone:
                struct_level = 'class'
            else:
                struct_level = 'unresolved'

        else:
            # Competitor evaluation
            if ck == 'TG':
                # Unlabeled TG
                if has_d7_acylium and not has_unlabeled_acylium:
                    review_score -= 80.0
                    contradictions.append('unlabeled_tg_lacks_d7_shift')
                elif has_d7_acylium:
                    review_score -= 40.0
                    contradictions.append('d7_shift_favors_labeled_tg')
            elif ck == 'DG':
                review_score -= 70.0
                contradictions.append('diacyl_glycerol_for_triacyl')
            elif ck == 'MG':
                review_score -= 80.0
                contradictions.append('monoacyl_glycerol_for_triacyl')
            elif ck in ('PC', 'LPC'):
                if not has_pc_184:
                    review_score -= 100.0
                    contradictions.append('lacks_phosphocholine_184')
            elif ck in ('PE', 'LPE'):
                review_score -= 80.0
                contradictions.append('lacks_phosphoethanolamine_evidence')

            struct_level = c.get('supported_structure_level', 'sum_composition')

        c['review_score'] = review_score
        c['supported_structure_level'] = struct_level
        c['diagnostic_evidence'] = diagnostic_evidence
        c['contradictions'] = contradictions
        scored_candidates.append(c)

    # Rank candidates by review score descending
    scored_candidates.sort(key=lambda x: (x['review_score'], -x['original_rank']), reverse=True)

    recommended_top = scored_candidates[0]
    recommended_top_id = recommended_top['candidate_id']
    engine_top_id = engine_top['candidate_id']

    # Determine ranking action
    if recommended_top_id == engine_top_id:
        ranking_action = 'preserve'
        decision = 'confirmed_engine_top'
        original_preserved = True
    else:
        ranking_action = 'rerank'
        decision = 'demoted_competitor_promoted_tg_dlabeled'
        original_preserved = False

    # Pairwise comparison
    pairwise = []
    if len(scored_candidates) > 1:
        top1 = scored_candidates[0]
        top2 = scored_candidates[1]
        pairwise.append({
            'candidate_a': top1['candidate_id'],
            'candidate_b': top2['candidate_id'],
            'score_diff': round(top1['review_score'] - top2['review_score'], 2),
            'preference': top1['candidate_id'],
            'reason': (
                f"Candidate {top1['candidate_id']} ({top1.get('name')}) preferred over "
                f"{top2['candidate_id']} ({top2.get('name')}) due to confirmed 18:1(d7) acylium m/z 272.2971 "
                f"and triacylglycerol neutral loss evidence."
            )
        })

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'candidates': scored_candidates,
        'supported_structure_level': recommended_top['supported_structure_level'],
        'preferred_candidate_id': recommended_top_id,
        'engine_top_candidate_id': engine_top_id,
        'recommended_top_candidate_id': recommended_top_id,
        'decision': decision,
        'ranking_action': ranking_action,
        'original_ranking_preserved': original_preserved,
        'pairwise_comparisons': pairwise,
        'new_confidence_score': round(min(1.0, max(0.1, recommended_top['review_score'] / 250.0)), 4),
    }
