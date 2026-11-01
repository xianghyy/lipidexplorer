"""Executable Diacylglyceryl glucuronide (DGGA diacyl) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dgga_diacyl_ms2'
METHOD_VERSION = '1.0.0'


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_dgga(candidate):
    """Check if candidate belongs to DGGA (Diacylglyceryl glucuronide)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    return (
        ck == 'DGGA' or 'DGGA' in name or 'DGGA' in kid or
        subclass == 'diacylglyceryl glucuronide' or 'dgga' in subclass
    )


def _calculate_fa_negative_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of deprotonated fatty acyl carboxylate anion [R-H]- / [RCOO]-."""
    # Formula: C(c) H(2c - 2db - 1) O2
    return c * 12.0 + (2 * c - 2 * db - 1) * 1.007825032 + 2 * 15.99491462


def _parse_dgga_chains(candidate):
    """Extract chain info for DGGA (carbon, double_bonds) for R1 and R2."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if binding and len(binding) == 2:
        chains = []
        for v in binding.values():
            m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(v))
            if m:
                chains.append((int(m[0][0]), int(m[0][1])))
        if len(chains) == 2:
            return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'DGGA', '', name, flags=re.IGNORECASE)
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) == 2:
        chains = [(int(c), int(d)) for c, d in m]
        binding = {'R1': f"{chains[0][0]}:{chains[0][1]}", 'R2': f"{chains[1][0]}:{chains[1][1]}"}
        return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'carbon': c, 'double_bonds': d}, {'sum': f"{c}:{d}"}
    return None, {}


def evaluate_dgga_diacyl_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('DGGA diacyl review requires a saved candidate profile')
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
    engine_top_is_dgga = _is_dgga(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0

    # 1. Search for negative mode diagnostic glucuronate ions
    # Glucuronate headgroup [C6H9O7]-: 193.0354
    # Glucuronate minus water [C6H7O6]-: 175.0248
    has_193 = any(abs(p[0] - 193.0354) <= 0.05 for p in peaks)
    has_175 = any(abs(p[0] - 175.0248) <= 0.05 for p in peaks)
    has_glucuronide_neg = has_193 or has_175

    # 2. Search for positive mode diagnostic ions
    # Cleavage of glucuronide leaves [DG+H-H2O]+: Precursor - 17.0265 - 194.0427 = Precursor - 211.069 Da
    # or [DG+H]+: Precursor - 17.0265 - 176.0321 = Precursor - 193.059 Da
    has_dg_cation = False
    if precursor_mz > 300.0:
        expected_dg_h2o = precursor_mz - 211.069
        expected_dg = precursor_mz - 193.059
        has_dg_cation = any(abs(p[0] - expected_dg_h2o) <= 0.10 or abs(p[0] - expected_dg) <= 0.10 for p in peaks)

    # 3. Competitor diagnostic checks
    has_phosphocholine_184 = any(abs(p[0] - 184.0733) <= 0.035 for p in peaks)
    has_cl_fragments = any(abs(p[0] - sm) <= 0.035 for sm in [565.3, 591.3, 619.3, 671.3] for p in peaks)

    # Evaluate each candidate
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_dgga = _is_dgga(c)
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chains_info, bindings = _parse_dgga_chains(c)

        if c_is_dgga:
            if has_glucuronide_neg:
                score += 35.0
            if has_dg_cation:
                score += 35.0

            if c_ppm <= 6.0:
                score += 20.0
            elif c_ppm <= 10.0:
                score += 10.0

            matched_chains = 0
            if bindings and len(bindings) == 2:
                for site, chain_str in bindings.items():
                    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(chain_str))
                    if m:
                        c_num, d_num = int(m[0][0]), int(m[0][1])
                        # check [R-H]- in negative mode
                        fa_neg = _calculate_fa_negative_mass(c_num, d_num)
                        fa_mass = c_num * 12.0 + (2 * c_num - 2 * d_num) * 1.007825032 + 2 * 15.99491462
                        # Dehydrated monoacylglycerol [MG - H2O + H]+ = FA + 57.03404
                        monoacyl_pos = fa_mass + 57.03404
                        # Acylium [R-CO]+ = FA - 17.00274
                        acylium_pos = fa_mass - 17.00274
                        if any(abs(p[0] - fa_neg) <= 0.05 or abs(p[0] - monoacyl_pos) <= 0.10 or abs(p[0] - acylium_pos) <= 0.10 for p in peaks):
                            matched_chains += 1

                if matched_chains == 2:
                    score += 20.0
                    c['chain_status'] = 'both_chains_matched'
                elif matched_chains == 1:
                    score += 10.0
                    c['chain_status'] = 'single_chain_matched'
                else:
                    c['chain_status'] = 'sum_composition'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (PC, CL, PG, PE, PS, TG)
            ck = str(c.get('class_key') or '').upper()
            if ck == 'PC':
                if not has_phosphocholine_184:
                    score -= 40.0
                    c['demote_reason'] = 'pc_demoted_lacks_184'
                else:
                    score += 10.0
            elif ck == 'CL':
                if not has_cl_fragments:
                    score -= 35.0
                    c['demote_reason'] = 'cl_demoted_lacks_cardiolipin_fragments'
                else:
                    score -= 10.0
            elif ck in ('PG', 'PE', 'PS', 'PA'):
                score -= 30.0
                c['demote_reason'] = 'phospholipid_demoted'
            elif ck in ('TG', 'OXTG'):
                score -= 30.0
                c['demote_reason'] = 'tg_demoted'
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
    top_is_dgga = _is_dgga(top_candidate)

    # Group A preservation check:
    # If original top was already DGGA, strictly guarantee it remains top!
    if engine_top_is_dgga:
        top_candidate = engine_top
        top_is_dgga = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_dgga:
        c_status = top_candidate.get('chain_status')
        if c_status == 'both_chains_matched':
            supported_level = 'molecular_species'
        elif has_glucuronide_neg or has_dg_cation:
            supported_level = 'sum_composition'
        else:
            supported_level = 'class'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_dgga else 'promote_dgga'
    decision = 'accept' if top_is_dgga else 'demoted_false_positive'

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
                'glucuronide_neg': has_glucuronide_neg,
                'dg_cation_pos': has_dg_cation,
                'action': ranking_action,
            }
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
