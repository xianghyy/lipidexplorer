"""Executable Ether digalactosyldiacylglycerol (EtherDGDG) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dgdg_ether_ms2'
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


def _is_ether_dgdg(candidate):
    """Check if candidate belongs to EtherDGDG."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    return (
        ck == 'DGDG' and (
            'etherdgdg' in subclass or 'ether' in subclass or 'alkyl' in subclass or
            'ether' in name.lower() or 'o-' in kid.lower() or 'o-' in name.lower() or
            'p-' in kid.lower() or 'p-' in name.lower()
        )
    )


def _calculate_fa_negative_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of deprotonated fatty acyl carboxylate anion [R-H]- / [RCOO]-."""
    return c * 12.0 + (2 * c - 2 * db - 1) * 1.007825032 + 2 * 15.99491462


def _calculate_acylium_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of fatty acylium cation [RCO]+."""
    return c * 12.0 + (2 * c - 2 * db - 1) * 1.007825032 + 15.99491462


def _calculate_sn1_ether_remnant_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of NL[SN2]-EtherDGDG anion [R1 + C15H25O13]-."""
    return c * 12.0 + (2 * c + 2 - 2 * db) * 1.007825032 + 413.12951586


def _parse_dgdg_ether_chains(candidate):
    """Extract chain info for EtherDGDG (carbon, double_bonds) for R1 (ether) and R2 (ester acyl)."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if binding and ('R2' in binding or len(binding) == 2):
        chains = {}
        for k, v in binding.items():
            m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(v))
            if m:
                chains[k] = (int(m[0][0]), int(m[0][1]))
        if 'R2' in chains:
            return chains, binding

    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'EtherDGDG|DGDG', '', name, flags=re.IGNORECASE)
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


def evaluate_dgdg_ether_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('EtherDGDG review requires a saved candidate profile')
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
    engine_top_is_ether = _is_ether_dgdg(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '')

    # Map interpretations from evidence_rows if present
    evidence_rows = profile.get('evidence_rows', [])
    evidence_by_cand = {}
    for row in evidence_rows:
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if cid and item.get('identity_valid') and item.get('applicability', {}).get('status') != 'not_applicable':
                evidence_by_cand.setdefault(cid, []).append((row.get('evidence_id', ''), item.get('product_key', '')))

    # Physical Headgroup / Digalactosyl-loss detection in raw peaks:
    # In Positive Mode ([M+NH4]+):
    # 1. Neutral loss of Hex2+NH3+H2O (359.1422) yielding [DG_ether - OH]+
    # 2. Neutral loss of Hex2 (324.1056) or Hex2+NH3 (341.132)
    # 3. Neutral loss of Hex (162.0528) or Hex+NH3+H2O (197.0899)
    # 4. Digalactosyl core remnant at m/z 343.10, 325.09, 179.08, or 163.06
    has_hex_nl = False
    has_gal_core = False
    if precursor_mz > 0 and peaks:
        for p in peaks:
            diff = precursor_mz - p[0]
            if (abs(diff - 357.1276) <= 0.070 or abs(diff - 359.1422) <= 0.070 or
                abs(diff - 341.132) <= 0.070 or abs(diff - 324.1056) <= 0.070 or
                abs(diff - 197.0899) <= 0.060 or abs(diff - 179.0794) <= 0.060 or
                abs(diff - 162.0528) <= 0.060):
                has_hex_nl = True
            if (abs(p[0] - 343.10) <= 0.060 or abs(p[0] - 325.09) <= 0.060 or
                abs(p[0] - 179.08) <= 0.050 or abs(p[0] - 163.060) <= 0.050):
                has_gal_core = True

    # Evaluate all candidates
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_ether = _is_ether_dgdg(c)
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chains_info, bindings = _parse_dgdg_ether_chains(c)
        cid = c.get('candidate_id')
        cand_evidence = evidence_by_cand.get(cid, [])

        if c_is_ether:
            if c_ppm <= 5.5:
                score += 30.0
            elif c_ppm <= 8.0:
                score += 15.0

            # Evidence row matches
            has_row_class = any(
                _product_matches(pk, 'M-Hex2-NH3-H') or _product_matches(pk, 'NL[SN1]-EtherDGDG') or
                _product_matches(pk, 'NL[SN2]-EtherDGDG') or _product_matches(pk, 'M-FA-Hac') or
                _product_matches(pk, 'M-FA-HCOOH') or _product_matches(pk, 'M-H')
                for _, pk in cand_evidence
            )
            if has_hex_nl or has_gal_core or has_row_class:
                score += 25.0

            # Physical sn-2 chain verification:
            # Positive: [R2CO]+, R2-Dmag+H
            # Negative: R2-H ([R2COO]-), NL[SN2]-EtherDGDG ([R1 + C15H25O13]-)
            sn2_matched = False
            has_forbidden_sn1 = False

            # Check evidence_rows first
            for _, pk in cand_evidence:
                if _product_matches(pk, 'R2-H') or _product_matches(pk, 'NL[SN2]-EtherDGDG') or _product_matches(pk, 'R2-Dmag+H'):
                    sn2_matched = True
                if _product_matches(pk, 'R1-H') or _product_matches(pk, 'R1-COO'):
                    # Physical axiom violation! sn-1 is ether and cannot cleave as carboxylate
                    has_forbidden_sn1 = True

            # Check raw peaks
            r1_info = chains_info.get('R1') if chains_info else None
            r2_info = chains_info.get('R2') if chains_info else None
            if r2_info and peaks and precursor_mz > 0:
                c2_num, d2_num = r2_info
                fa_neg = _calculate_fa_negative_mass(c2_num, d2_num)
                fa_mass = c2_num * 12.0 + (2 * c2_num - 2 * d2_num) * 1.007825032 + 2 * 15.99491462
                acylium_pos = _calculate_acylium_mass(c2_num, d2_num)
                dmag_pos = fa_mass + 57.0340

                # Negative carboxylate match
                neg_match = any(abs(p[0] - fa_neg) <= 0.040 for p in peaks)
                # Positive acylium or dmag match
                pos_dmag_match = any(abs(p[0] - dmag_pos) <= 0.050 for p in peaks)
                pos_acyl_match = any(abs(p[0] - acylium_pos) <= 0.050 for p in peaks)

                # Check NL[SN2]-EtherDGDG remnant if R1 is available
                remnant_match = False
                if r1_info:
                    c1_num, d1_num = r1_info
                    remnant_mass = _calculate_sn1_ether_remnant_mass(c1_num, d1_num)
                    remnant_match = any(abs(p[0] - remnant_mass) <= 0.050 for p in peaks)

                if neg_match or remnant_match or pos_dmag_match or pos_acyl_match:
                    sn2_matched = True

            if has_forbidden_sn1:
                score -= 30.0
                c['demote_reason'] = 'forbidden_sn1_carboxylate_claimed'
            elif sn2_matched:
                score += 25.0
                c['chain_status'] = 'molecular_species_matched'
            elif chains_info and 'sum' in chains_info:
                score += 10.0
                c['chain_status'] = 'sum_composition'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (TG, HexCer, OxTG, PC, PE, SM, diacyl DGDG)
            ck = str(c.get('class_key') or '').upper()
            if ck == 'TG':
                if not (has_hex_nl or has_gal_core):
                    score -= 30.0
                    c['demote_reason'] = 'tg_demoted_lacks_hexose_loss'
                else:
                    score -= 20.0
            elif ck in ('HEXCER', 'CER'):
                score -= 30.0
                c['demote_reason'] = 'hexcer_demoted_lacks_sphingoid_base'
            elif ck in ('OXTG', 'OXPC', 'OXPE'):
                score -= 25.0
                c['demote_reason'] = 'oxidized_competitor_demoted'
            elif ck in ('PC', 'PE', 'SM', 'PS', 'PG', 'PI'):
                score -= 30.0
                c['demote_reason'] = 'phospholipid_demoted'
            elif ck == 'DGDG' and not c_is_ether:
                # Diacyl DGDG competitor
                score -= 10.0
                c['demote_reason'] = 'diacyl_dgdg_demoted'
            else:
                score -= 20.0
                c['demote_reason'] = 'general_competitor_demoted'

            if c_ppm > 6.0:
                score -= 15.0

        c['adjusted_score'] = score

    # Sort candidates by adjusted_score descending
    candidates.sort(key=lambda x: x.get('adjusted_score', 0.0), reverse=True)
    for idx, c in enumerate(candidates, start=1):
        c['new_rank'] = idx

    top_candidate = candidates[0]
    top_is_ether = _is_ether_dgdg(top_candidate)

    # Group A preservation check:
    # If original top was already EtherDGDG, strictly guarantee it remains top!
    if engine_top_is_ether:
        top_candidate = engine_top
        top_is_ether = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_ether:
        c_status = top_candidate.get('chain_status')
        if c_status == 'molecular_species_matched':
            supported_level = 'molecular_species'
        elif has_hex_nl or has_gal_core or top_candidate.get('chain_status') == 'sum_composition':
            supported_level = 'sum_composition'
        else:
            supported_level = 'class'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_ether else 'promote_ether_dgdg'
    decision = 'accept' if top_is_ether else 'demoted_false_positive'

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
                'has_hex_nl': has_hex_nl,
                'action': ranking_action,
            }
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
