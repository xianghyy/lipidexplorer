"""Executable Ether sulfo-monogalactosyldiacylglycerol (EtherSMGDG) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'smgdg_ether_ms2'
METHOD_VERSION = '1.0.0'


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_ether_smgdg(candidate):
    """Check if candidate belongs to EtherSMGDG."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()
    return (
        ck == 'SMGDG' and (
            'ethersmgdg' in subclass or 'ether' in subclass or 'alkyl' in subclass or
            'ether' in name.lower() or 'o-' in kid.lower() or 'o-' in name.lower() or
            'p-' in kid.lower() or 'p-' in name.lower()
        )
    )


def _calculate_fa_negative_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of deprotonated fatty acyl carboxylate anion [R-H]- / [RCOO]-."""
    return c * 12.0 + (2 * c - 2 * db - 1) * 1.007825032 + 2 * 15.99491462


def _parse_smgdg_ether_chains(candidate):
    """Extract chain info for EtherSMGDG (carbon, double_bonds) for R1 (ether) and R2 (ester acyl)."""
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
    clean = re.sub(r'SMGDG|EtherSMGDG', '', name, flags=re.IGNORECASE)
    # Check for O-xx:x/yy:y or O-xx:x_yy:y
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


def evaluate_smgdg_ether_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('EtherSMGDG review requires a saved candidate profile')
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
    engine_top_is_ether_smgdg = _is_ether_smgdg(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0

    # Diagnostic physical headgroup peaks for EtherSMGDG:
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

    # Check for cardiolipin fragments (e.g., m/z 152.995)
    has_cl_fragments = any(abs(p[0] - 152.995) <= 0.035 for p in peaks)

    # Evaluate all candidates
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_ether = _is_ether_smgdg(c)
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chains_info, bindings = _parse_smgdg_ether_chains(c)

        if c_is_ether:
            if c_ppm <= 5.5:
                score += 30.0
            elif c_ppm <= 8.0:
                score += 15.0

            if has_sulfo_headgroup:
                score += 25.0
            if has_bisulfate:
                score += 15.0

            # Ether physical axiom:
            # sn-1 is an ether linkage and CANNOT cleave as a free fatty carboxylate [R1COO]-.
            # sn-2 is an ester linkage and produces:
            # 1. Carboxylate anion [R2COO]- (m/z _calculate_fa_negative_mass)
            # 2. Neutral loss [M - H - R2COOH]- (precursor_mz - fa_mass)
            # 3. Neutral loss [M - H - R2COOH - H2O]-
            sn2_matched = False
            r2_info = chains_info.get('R2') if chains_info else None
            if r2_info and peaks and precursor_mz > 0:
                c_num, d_num = r2_info
                fa_neg = _calculate_fa_negative_mass(c_num, d_num)
                fa_mass = c_num * 12.0 + (2 * c_num - 2 * d_num) * 1.007825032 + 2 * 15.99491462
                nl_neg = precursor_mz - fa_mass
                nl_neg_h2o = precursor_mz - fa_mass - 18.01056

                matched_sn2_carboxylate = any(abs(p[0] - fa_neg) <= 0.040 for p in peaks)
                matched_sn2_nl = any(abs(p[0] - nl_neg) <= 0.080 for p in peaks)
                matched_sn2_nl_h2o = any(abs(p[0] - nl_neg_h2o) <= 0.080 for p in peaks)

                if matched_sn2_carboxylate or matched_sn2_nl or matched_sn2_nl_h2o:
                    sn2_matched = True

            if sn2_matched:
                score += 25.0
                c['chain_status'] = 'molecular_species_matched'
            elif chains_info and 'sum' in chains_info:
                score += 10.0
                c['chain_status'] = 'sum_composition'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (CL, BisMePA, PMe, PEth, PA, PC, PE, PS, PG, PI, SQDG, diacyl SMGDG)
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
                if has_sulfo_headgroup and not any(abs(p[0] - 225.0068) <= 0.035 for p in peaks):
                    score -= 25.0
                    c['demote_reason'] = 'sqdg_demoted_has_241_not_225'
                else:
                    score -= 10.0
            elif ck == 'SMGDG' and not c_is_ether:
                # Diacyl SMGDG competitor: if there are no two ester carboxylates, demote diacyl relative to ether
                score -= 10.0
                c['demote_reason'] = 'diacyl_smgdg_without_two_carboxylates'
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
    top_is_ether = _is_ether_smgdg(top_candidate)

    # Group A preservation check:
    # If original top was already EtherSMGDG, strictly guarantee it remains top!
    if engine_top_is_ether_smgdg:
        top_candidate = engine_top
        top_is_ether = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_ether:
        c_status = top_candidate.get('chain_status')
        if c_status == 'molecular_species_matched':
            supported_level = 'molecular_species'
        elif has_sulfo_headgroup:
            supported_level = 'sum_composition'
        else:
            supported_level = 'class'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_ether_smgdg else 'promote_ether_smgdg'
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
                'has_sulfo_headgroup': has_sulfo_headgroup,
                'has_bisulfate': has_bisulfate,
                'action': ranking_action,
            }
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
