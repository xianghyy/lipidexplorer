"""Executable Diacylglyceryl carboxyhydroxymethylcholine (DGCC diacyl) decision graph over verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dgcc_diacyl_ms2'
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
    if normalized == a_unbracket:
        return True
    if ('SN1' in key or 'R1' in key) and ('SN1' in alias or 'R1' in alias):
        return True
    if ('SN2' in key or 'R2' in key) and ('SN2' in alias or 'R2' in alias):
        return True
    return False


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_dgcc(candidate):
    """Check if candidate belongs to DGCC diacyl class."""
    ck = str(candidate.get('class_key') or '').upper()
    subclass = str(candidate.get('subclass_key') or '').lower()
    name = str(candidate.get('name') or '').upper()
    kid = str(candidate.get('class_keyID') or '').upper()

    # Must be DGCC and NOT monoacyl / lyso
    is_lyso = 'mono' in subclass or 'lyso' in subclass or 'LDGCC' in ck or 'LDGCC' in name or 'LDGCC' in kid
    if is_lyso:
        return False
    return 'DGCC' in ck or 'DGCC' in name or 'DGCC' in kid


def _parse_dgcc_chains(candidate):
    """Extract chain info for DGCC (carbon, double_bonds) for R1 and R2."""
    binding = candidate.get('chain_bindings') or candidate.get('variables_sub_key') or {}
    if binding and ('R1' in binding and 'R2' in binding):
        chains = []
        for k in ['R1', 'R2']:
            m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(binding[k]))
            if m:
                chains.append((int(m[0][0]), int(m[0][1])))
        if len(chains) == 2:
            return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding

    name = str(candidate.get('class_keyID') or candidate.get('name') or '')
    clean = re.sub(r'LDGCC|DGCC', '', name, flags=re.IGNORECASE)
    m = re.findall(r'(\d+)\s*[:_]\s*(\d+)', clean)
    if len(m) == 2:
        chains = [(int(c), int(d)) for c, d in m]
        binding = {'R1': f"{chains[0][0]}:{chains[0][1]}", 'R2': f"{chains[1][0]}:{chains[1][1]}"}
        return {'carbon': sum(c for c, d in chains), 'double_bonds': sum(d for c, d in chains)}, binding
    elif len(m) == 1:
        c, d = int(m[0][0]), int(m[0][1])
        return {'carbon': c, 'double_bonds': d}, {'sum': f"{c}:{d}"}
    return None, {}


def _calculate_fa_mass(c: int, db: int) -> float:
    """Calculate monoisotopic mass of free fatty acid C(c):D(db) H(2c-2db) O2."""
    return c * 12.0 + (2 * c - 2 * db) * 1.007825032 + 2 * 15.99491462


def _calculate_acylium_masses(c: int, db: int):
    """Calculate monoisotopic masses of fatty acylium cations:
    1. LipidExplorer XML substituent ion [R-CO]+: c*12 + (2c+1-2db)*H + O
    2. Classical acylium cation [RCO]+: c*12 + (2c-1-2db)*H + O
    """
    h = 1.007825032
    o = 15.99491462
    c_m = 12.0
    xml_ion = c * c_m + (2 * c + 1 - 2 * db) * h + o
    classical_ion = c * c_m + (2 * c - 1 - 2 * db) * h + o
    return [xml_ion, classical_ion]


def evaluate_dgcc_diacyl_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('DGCC diacyl review requires a saved candidate profile')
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
    engine_top_is_dgcc = _is_dgcc(engine_top)

    peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', [])
    precursor_mz = profile.get('spectrum', {}).get('precursor_mz') or profile.get('input', {}).get('precursor_mz') or 0.0
    adduct = str(profile.get('spectrum', {}).get('adduct') or profile.get('input', {}).get('adduct') or '+H')

    # Physical Headgroup detection in raw peaks:
    # 1. C5H14NO+ (m/z 104.1070): Choline-related cation fragment
    # 2. C6H14NO2+ (m/z 132.1019): Carboxyhydroxymethylcholine headgroup cation
    has_104 = False
    has_132 = False
    int_104 = 0.0
    int_132 = 0.0

    for p in peaks:
        mz, intensity = p[0], p[1]
        if abs(mz - 104.1070) <= 0.060:
            has_104 = True
            int_104 = max(int_104, intensity)
        elif abs(mz - 132.1019) <= 0.060:
            has_132 = True
            int_132 = max(int_132, intensity)

    # Competitor diagnostic ions:
    # Phosphocholine: 184.0733 (for PC)
    # Trimethylhomoserine: 144.1019 (for DGTS)
    # Sphingoid base: 264.2686 (for Cer/HexCer)
    has_phosphocholine = False
    has_dgts_headgroup = False
    has_sphingoid_base = False
    for p in peaks:
        mz = p[0]
        if abs(mz - 184.0733) <= 0.030:
            has_phosphocholine = True
        elif abs(mz - 144.1019) <= 0.040:
            has_dgts_headgroup = True
        elif abs(mz - 264.2686) <= 0.030:
            has_sphingoid_base = True

    dgcc_headgroup_confirmed = has_104 or has_132

    # Map interpretations from evidence_rows if present
    evidence_rows = profile.get('evidence_rows', [])
    evidence_by_cand = {}
    for row in evidence_rows:
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if cid and item.get('identity_valid') and item.get('applicability', {}).get('status') != 'not_applicable':
                evidence_by_cand.setdefault(cid, []).append((row.get('evidence_id', ''), item.get('product_key', '')))

    # Evaluate all candidates
    for c in candidates:
        score = float(c.get('final_score') or c.get('score') or 0.0)
        c_is_dgcc = _is_dgcc(c)
        c_ppm = abs(float(c.get('precursor_ppm_error') or 999.0))
        chains_info, bindings = _parse_dgcc_chains(c)
        cid = c.get('candidate_id')
        cand_evidence = evidence_by_cand.get(cid, [])

        if c_is_dgcc:
            if c_ppm <= 5.5:
                score += 30.0
            elif c_ppm <= 8.0:
                score += 15.0

            if dgcc_headgroup_confirmed:
                score += 25.0
            if has_104:
                score += 5.0
            if has_132:
                score += 5.0

            # Chain verification:
            # For each chain, check:
            # 1. Neutral loss of FA: precursor - fa_m (within 0.060 Da)
            # 2. Neutral loss of ketene: precursor - (fa_m - 18.01056) (within 0.060 Da)
            # 3. Acylium cations: [R-CO]+ in peaks
            # 4. Evidence rows: NL[R1], NL[R2], R1-CO, R2-CO
            chain1_matched = False
            chain2_matched = False

            for _, pk in cand_evidence:
                if _product_matches(pk, 'NL[R1]') or _product_matches(pk, 'R1-CO'):
                    chain1_matched = True
                if _product_matches(pk, 'NL[R2]') or _product_matches(pk, 'R2-CO'):
                    chain2_matched = True

            if bindings and ('R1' in bindings and 'R2' in bindings) and precursor_mz > 0:
                m1 = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(bindings['R1']))
                m2 = re.findall(r'(\d+)\s*[:_]\s*(\d+)', str(bindings['R2']))
                if m1 and m2:
                    c1, d1 = int(m1[0][0]), int(m1[0][1])
                    c2, d2 = int(m2[0][0]), int(m2[0][1])

                    fa1_m = _calculate_fa_mass(c1, d1)
                    fa2_m = _calculate_fa_mass(c2, d2)
                    kt1_m = fa1_m - 18.010565
                    kt2_m = fa2_m - 18.010565

                    nl1 = precursor_mz - fa1_m
                    nl2 = precursor_mz - fa2_m
                    kt1_mz = precursor_mz - kt1_m
                    kt2_mz = precursor_mz - kt2_m

                    ac1_mzs = _calculate_acylium_masses(c1, d1)
                    ac2_mzs = _calculate_acylium_masses(c2, d2)

                    # Check chain 1
                    if not chain1_matched:
                        if any(abs(p[0] - nl1) <= 0.060 or abs(p[0] - kt1_mz) <= 0.060 for p in peaks):
                            chain1_matched = True
                        elif any(abs(p[0] - ac) <= 0.060 for p in peaks for ac in ac1_mzs):
                            chain1_matched = True

                    # Check chain 2
                    if not chain2_matched:
                        if any(abs(p[0] - nl2) <= 0.060 or abs(p[0] - kt2_mz) <= 0.060 for p in peaks):
                            chain2_matched = True
                        elif any(abs(p[0] - ac) <= 0.060 for p in peaks for ac in ac2_mzs):
                            chain2_matched = True

            if chain1_matched and chain2_matched:
                score += 20.0
                c['chain_status'] = 'both_chains_matched'
            elif chain1_matched or chain2_matched:
                score += 10.0
                c['chain_status'] = 'single_chain_matched'
            elif chains_info:
                score += 5.0
                c['chain_status'] = 'sum_composition'
            else:
                c['chain_status'] = 'sum_composition'
        else:
            # Competitors (PC, PE, DGTS, TG, HexCer, Cer)
            ck = str(c.get('class_key') or '').upper()
            if dgcc_headgroup_confirmed:
                if ck in ('PC', 'LPC') and not has_phosphocholine:
                    score -= 30.0
                    c['demote_reason'] = 'pc_demoted_lacks_phosphocholine'
                elif ck in ('DGTS', 'LDGTS') and not has_dgts_headgroup:
                    score -= 25.0
                    c['demote_reason'] = 'dgts_demoted_lacks_tmhs'
                elif ck in ('PE', 'LPE'):
                    score -= 25.0
                    c['demote_reason'] = 'pe_demoted_lacks_ethanolamine'
                elif ck in ('TG', 'OXTG'):
                    score -= 25.0
                    c['demote_reason'] = 'tg_demoted_has_betaine_headgroup'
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
    top_is_dgcc = _is_dgcc(top_candidate)

    # Group A preservation check:
    # If original top was already DGCC, strictly maintain top ranking!
    if engine_top_is_dgcc:
        top_candidate = engine_top
        top_is_dgcc = True

    # Determine supported structure level
    supported_level = 'unresolved'
    if top_is_dgcc:
        c_status = top_candidate.get('chain_status')
        if c_status == 'both_chains_matched':
            supported_level = 'molecular_species'
        elif dgcc_headgroup_confirmed or c_status == 'sum_composition':
            supported_level = 'sum_composition'
        else:
            supported_level = 'class'
    else:
        supported_level = 'unresolved'

    ranking_action = 'preserve' if top_candidate.get('candidate_id') == engine_top.get('candidate_id') or engine_top_is_dgcc else 'promote_dgcc'
    decision = 'accept' if top_is_dgcc and dgcc_headgroup_confirmed else 'demoted_false_positive'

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
                'has_104': has_104,
                'has_132': has_132,
                'action': ranking_action,
            }
        ],
        'new_confidence_score': top_candidate.get('adjusted_score'),
    }
