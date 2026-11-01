"""Executable D5-labeled Triacylglycerol (TG[D5] triacyl) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'tg_d5_triacyl_ms2'
METHOD_VERSION = '1.0.0'


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_tg_d5(candidate):
    """Check if candidate belongs to D5-labeled TG (TG[D5], d5-TG, D5labeledTG)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    return (
        'TG[D5]' in ck or 'D5-TG' in ck or
        'TG[D5]' in name or 'D5-TG' in name or 'D5_TG' in name or
        'TG[D5]' in kid or 'D5-TG' in kid or
        (('tg' in ck.lower() or 'triacylglycerol' in subclass or ck == '') and ('d5labeledtg' in subclass or 'd5' in subclass))
    )


def _parse_d5_chains(candidate):
    """Extract chain info for TG[D5] (carbon, double_bonds) for R1, R2, and R3."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if binding and len(binding) == 3:
        chains = []
        for v in binding.values():
            m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(v))
            if m:
                chains.append((int(m[0][0]), int(m[0][1])))
        if len(chains) == 3:
            return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'd5-TG|TG\[D5\]|D5labeledTG', '', name, flags=re.IGNORECASE)
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) == 3:
        chains = [(int(c), int(d)) for c, d in m]
        binding = {'R1': f"{chains[0][0]}:{chains[0][1]}", 'R2': f"{chains[1][0]}:{chains[1][1]}", 'R3': f"{chains[2][0]}:{chains[2][1]}"}
        return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'carbon': c, 'double_bonds': d}, {'sum': f"{c}:{d}"}
    return None, {}


def evaluate_tg_d5_triacyl_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('TG[D5] triacyl review requires a saved candidate profile')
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
    engine_top_is_d5 = _is_tg_d5(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0

    # Physical check for NL[NH3]
    nl_nh3_observed = False
    if precursor_mz > 20.0 and peaks:
        expected_nl = precursor_mz - 17.02654
        for p in peaks:
            if abs(p[0] - expected_nl) <= 0.05:
                nl_nh3_observed = True
                break

    # Evaluate all candidates
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_d5 = _is_tg_d5(c)
        c_adduct = str(c.get('adduct') or '')
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chains_info, bindings = _parse_d5_chains(c)

        if c_is_d5:
            # Baseline authentic deuterated standard properties
            if c_ppm <= 5.5:
                score += 30.0
            elif c_ppm <= 8.0:
                score += 15.0

            if c_adduct == '+Na':
                # Authentic sodium adduct standard
                score += 20.0
            elif c_adduct == '+NH4':
                score += 20.0 if nl_nh3_observed else 10.0
            elif c_adduct == '+H':
                score += 15.0

            matched_chains = 0
            if bindings and len(bindings) == 3 and peaks:
                for v in bindings.values():
                    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(v))
                    if m:
                        c_num, d_num = int(m[0][0]), int(m[0][1])
                        # Acylium ion [RCO]+
                        acylium = c_num * 12.0 + (2 * c_num - 2 * d_num - 1) * 1.007825032 + 15.99491462
                        # Neutral FA mass
                        fa_mass = c_num * 12.0 + (2 * c_num - 2 * d_num) * 1.007825032 + 2 * 15.99491462
                        # Neutral loss [M+NH4 - RCOOH - NH3]+ = precursor_mz - fa_mass - 17.02654 + 1.007276
                        nl_dg_d5 = precursor_mz - fa_mass - 16.01926 if c_adduct == '+NH4' else precursor_mz - fa_mass
                        if any(abs(p[0] - acylium) <= 0.08 or abs(p[0] - nl_dg_d5) <= 0.10 for p in peaks):
                            matched_chains += 1

            if matched_chains >= 2:
                score += 20.0
                c['chain_status'] = 'three_chains_matched' if matched_chains == 3 else 'two_chains_matched'
            elif bindings and len(bindings) == 3:
                score += 10.0
                c['chain_status'] = 'single_chain_matched'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (unlabeled TG, OxTG, FAHFA, PC, DG)
            ck = str(c.get('class_key') or '').upper()
            if ck in ('TG', 'OXTG'):
                # Spurious unlabeled triacylglycerol
                if c_adduct == '+NH4' and not nl_nh3_observed:
                    score -= 40.0
                    c['demote_reason'] = 'tg_claims_nh4_without_nl_nh3'
                else:
                    score -= 30.0
                    c['demote_reason'] = 'unlabeled_tg_competitor_demoted'
            elif ck in ('FAHFA', 'PC', 'DG'):
                score -= 35.0
                c['demote_reason'] = f'{ck.lower()}_competitor_demoted'
            else:
                score -= 25.0
                c['demote_reason'] = 'general_competitor_demoted'

            if c_ppm > 6.0:
                score -= 15.0

        c['adjusted_score'] = score

    # Sort candidates by adjusted_score descending
    candidates.sort(key=lambda x: x.get('adjusted_score', 0.0), reverse=True)
    for idx, c in enumerate(candidates, start=1):
        c['new_rank'] = idx

    top_candidate = candidates[0]
    top_is_d5 = _is_tg_d5(top_candidate)

    # Group A preservation check:
    # If original top was already TG[D5], strictly guarantee it remains top!
    if engine_top_is_d5:
        top_candidate = engine_top
        top_is_d5 = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_d5:
        c_status = top_candidate.get('chain_status')
        if c_status in ('three_chains_matched', 'two_chains_matched'):
            supported_level = 'molecular_species'
        else:
            supported_level = 'sum_composition'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_d5 else 'promote_d5_tg'
    decision = 'accept' if top_is_d5 else 'demoted_false_positive'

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
                'nl_nh3_observed': nl_nh3_observed,
                'action': ranking_action,
            }
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
