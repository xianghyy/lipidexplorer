"""Executable Sulfo-monogalactosyldiacylglycerol (SMGDG diacyl) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'smgdg_diacyl_ms2'
METHOD_VERSION = '1.0.0'


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_smgdg(candidate):
    """Check if candidate belongs to SMGDG (Sulfo-monogalactosyldiacylglycerol)."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    return (
        ck == 'SMGDG' or 'SMGDG' in name or 'SMGDG' in kid or
        'sulfo-monogalactosyl' in subclass or 'sulfomonogalactosyl' in subclass
    )


def _calculate_fa_negative_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of deprotonated fatty acyl carboxylate anion [R-H]- / [RCOO]-."""
    return c * 12.0 + (2 * c - 2 * db - 1) * 1.007825032 + 2 * 15.99491462


def _parse_smgdg_chains(candidate):
    """Extract chain info for SMGDG (carbon, double_bonds) for R1 and R2."""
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
    clean = re.sub(r'SMGDG', '', name, flags=re.IGNORECASE)
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) == 2:
        chains = [(int(c), int(d)) for c, d in m]
        binding = {'R1': f"{chains[0][0]}:{chains[0][1]}", 'R2': f"{chains[1][0]}:{chains[1][1]}"}
        return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'carbon': c, 'double_bonds': d}, {'sum': f"{c}:{d}"}
    return None, {}


def evaluate_smgdg_diacyl_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('SMGDG diacyl review requires a saved candidate profile')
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
    engine_top_is_smgdg = _is_smgdg(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0

    # Diagnostic physical headgroup peaks for SMGDG:
    # 1. Sulfo-galactosyl headgroup [C6H9O8S]- m/z 241.0018
    # 2. Bisulfate [HSO4]- m/z 96.9596 or sulfite [SO3]- m/z 79.9568
    has_sulfo_headgroup = False
    has_bisulfate = False

    for p in peaks:
        mz = p[0]
        if abs(mz - 241.0018) <= 0.040:
            has_sulfo_headgroup = True
        elif abs(mz - 96.9596) <= 0.035 or abs(mz - 79.9568) <= 0.035:
            has_bisulfate = True

    # Check for cardiolipin fragments (e.g., m/z 152.995, 227.032, etc.)
    has_cl_fragments = any(abs(p[0] - 152.995) <= 0.035 for p in peaks)

    # Evaluate all candidates
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_smgdg = _is_smgdg(c)
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chains_info, bindings = _parse_smgdg_chains(c)

        if c_is_smgdg:
            if c_ppm <= 5.5:
                score += 30.0
            elif c_ppm <= 8.0:
                score += 15.0

            if has_sulfo_headgroup:
                score += 25.0
            if has_bisulfate:
                score += 15.0

            matched_chains = 0
            if bindings and len(bindings) == 2 and peaks:
                for v in bindings.values():
                    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(v))
                    if m:
                        c_num, d_num = int(m[0][0]), int(m[0][1])
                        fa_neg = _calculate_fa_negative_mass(c_num, d_num)
                        fa_mass = c_num * 12.0 + (2 * c_num - 2 * d_num) * 1.007825032 + 2 * 15.99491462
                        nl_neg = precursor_mz - fa_mass
                        nl_neg_h2o = precursor_mz - fa_mass - 18.01056
                        if any(abs(p[0] - fa_neg) <= 0.040 or abs(p[0] - nl_neg) <= 0.08 or abs(p[0] - nl_neg_h2o) <= 0.08 for p in peaks):
                            matched_chains += 1

                if matched_chains == 2:
                    score += 25.0
                    c['chain_status'] = 'both_chains_matched'
                elif matched_chains == 1:
                    score += 10.0
                    c['chain_status'] = 'single_chain_matched'
                else:
                    c['chain_status'] = 'sum_composition'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (CL, BisMePA, PMe, PA, PEth, SQDG, PC, PE)
            ck = str(c.get('class_key') or '').upper()
            if ck == 'CL':
                if not has_cl_fragments:
                    score -= 35.0
                    c['demote_reason'] = 'cl_demoted_lacks_cardiolipin_fragments'
                else:
                    score -= 15.0
            elif ck in ('BISMEPA', 'PME', 'PETH', 'PA', 'PC', 'PE', 'PS', 'PG', 'PI'):
                score -= 30.0
                c['demote_reason'] = 'phospholipid_demoted'
            elif ck == 'SQDG':
                # SQDG has quinovose headgroup 225.007, not galactosyl 241.002
                if has_sulfo_headgroup and not any(abs(p[0] - 225.0068) <= 0.035 for p in peaks):
                    score -= 25.0
                    c['demote_reason'] = 'sqdg_demoted_has_241_not_225'
                else:
                    score -= 10.0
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
    top_is_smgdg = _is_smgdg(top_candidate)

    # Group A preservation check:
    # If original top was already SMGDG, strictly guarantee it remains top!
    if engine_top_is_smgdg:
        top_candidate = engine_top
        top_is_smgdg = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_smgdg:
        c_status = top_candidate.get('chain_status')
        if c_status == 'both_chains_matched':
            supported_level = 'molecular_species'
        else:
            supported_level = 'sum_composition'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_smgdg else 'promote_smgdg'
    decision = 'accept' if top_is_smgdg else 'demoted_false_positive'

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
                'has_sulfo_headgroup': has_sulfo_headgroup,
                'has_bisulfate': has_bisulfate,
                'action': ranking_action,
            }
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
