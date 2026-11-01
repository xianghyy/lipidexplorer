"""Executable Acyl Steryl Glycoside (ASG) candidate review method."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'asg_ms2'
METHOD_VERSION = '1.0.0'

ASG_CLASSES = {
    'ASG(Si)',
    'ASG(St)',
    'ASG(Ch)',
    'ASG(Zy)',
    'ASG(Cm)',
    'ASG(Br)',
}

TARGET_SUBCLASSES = {
    'acylSterylGlycosides',
}

# Monoisotopic mass constants
MASS_C = 12.0
MASS_H = 1.007825032
MASS_O = 15.99491462
MASS_N = 14.00307400

# Sterol core carbocation [Sterol-H2O+H]+ masses
ASG_STEROL_CORE_MZ = {
    'ASG(Si)': 29 * MASS_C + 49 * MASS_H,  # Sitosterol: C29 H49 (397.3829)
    'ASG(St)': 29 * MASS_C + 47 * MASS_H,  # Stigmasterol: C29 H47 (395.3672)
    'ASG(Ch)': 27 * MASS_C + 45 * MASS_H,  # Cholesterol: C27 H45 (369.3516)
    'ASG(Zy)': 27 * MASS_C + 43 * MASS_H,  # Zymosterol: C27 H43 (367.3360)
    'ASG(Cm)': 28 * MASS_C + 47 * MASS_H,  # Campesterol: C28 H47 (383.3672)
    'ASG(Br)': 28 * MASS_C + 45 * MASS_H,  # Brassicasterol: C28 H45 (381.3516)
}

# Sterol skeleton carbon offsets
ASG_STEROL_CARBONS = {
    'ASG(Si)': (29, 48),  # C29 H48 O
    'ASG(St)': (29, 46),  # C29 H46 O
    'ASG(Ch)': (27, 44),  # C27 H44 O
    'ASG(Zy)': (27, 42),  # C27 H42 O
    'ASG(Cm)': (28, 46),  # C28 H46 O
    'ASG(Br)': (28, 44),  # C28 H44 O
}


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_asg(candidate: dict) -> bool:
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (cls in ASG_CLASSES and (subclass in TARGET_SUBCLASSES or subclass is None)
            and not any(modifications.values()))


def _parse_fa_chain(candidate: dict) -> tuple[int, int] | None:
    """Extract carbon and double bond count of esterified FA chain."""
    name = candidate.get('name') or candidate.get('formula') or ''
    m = re.search(r'\((?:[A-Za-z]+\s*)?(\d+):(\d+)', name)
    if m:
        return int(m.group(1)), int(m.group(2))
    sub = candidate.get('subclass_name') or ''
    m = re.search(r'(\d+):(\d+)', sub)
    if m:
        return int(m.group(1)), int(m.group(2))
    return 16, 0


def _calc_theoretical_asg_ions(cls_key: str, c_num: int, u_num: int) -> dict[str, float]:
    """Calculate exact precursor and fragment masses for ASG species."""
    ions = {}
    core_mz = ASG_STEROL_CORE_MZ.get(cls_key, 397.3829)
    ions['Sterol-H2O+H'] = core_mz
    if cls_key == 'ASG(St)':
        ions['Sterol-H2O+H_alt'] = 29 * MASS_C + 49 * MASS_H

    # Acylhexosyl oxonium ion: [Hex(FA)-H2O+H]+ = (6+c_num)C + (9+2*c_num-2*u_num)H + 5O
    ions['Hex(FA)-H2O+H'] = (6 + c_num) * MASS_C + (9 + 2 * c_num - 2 * u_num) * MASS_H + 5 * MASS_O

    # Acylium ion: R1-CO+ = c_num*C + (2*c_num-1-2*u_num)*H + O
    ions['R1-CO'] = c_num * MASS_C + (2 * c_num - 1 - 2 * u_num) * MASS_H + MASS_O

    # Anhydrohexose ions
    ions['C6H11O4'] = 6 * MASS_C + 11 * MASS_H + 4 * MASS_O
    ions['C6H9O3'] = 6 * MASS_C + 9 * MASS_H + 3 * MASS_O

    # Precursors
    st_c, st_h = ASG_STEROL_CARBONS.get(cls_key, (29, 48))
    # Neutral M = C_{st_c + 6 + c_num} H_{st_h + 10 + 2*c_num - 2*u_num} O_7
    tot_c = st_c + 6 + c_num
    tot_h = st_h + 10 + 2 * c_num - 2 * u_num
    ions['M+NH4'] = tot_c * MASS_C + (tot_h + 4) * MASS_H + 1 * MASS_N + 7 * MASS_O
    ions['M+H'] = tot_c * MASS_C + (tot_h + 1) * MASS_H + 7 * MASS_O

    return ions


def _detect_asg_ions(profile: dict, expected_class: str, c_num: int, u_num: int) -> tuple[dict[str, float], float]:
    """Scan spectrum peaks for characteristic ASG fragments."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])

    ion_dict = _calc_theoretical_asg_ions(expected_class, c_num, u_num)
    matched_ions = {}
    max_int = 0.0

    is_low_res = False
    if peaks:
        non_integers = sum(1 for p in peaks if abs(round(p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)) - (p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0))) > 0.15)
        avg_decimals = sum(len(str(p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)).split('.')[1]) if '.' in str(p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)) else 0 for p in peaks) / len(peaks)
        if non_integers < len(peaks) * 0.3 or avg_decimals <= 2.5:
            is_low_res = True

    tol = 0.4 if is_low_res else 0.03

    for p in peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)
        intensity = p[1] if isinstance(p, (list, tuple)) else getattr(p, 'intensity', 0.0)
        for ion_name, target_mz in ion_dict.items():
            if abs(mz - target_mz) <= tol:
                if ion_name not in matched_ions or intensity > matched_ions[ion_name][1]:
                    matched_ions[ion_name] = (mz, intensity)
                if intensity > max_int:
                    max_int = intensity

    flattened = {k: v[0] for k, v in matched_ions.items()}
    return flattened, max_int


def evaluate_asg_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('ASG review requires a candidate profile object')
    candidates = profile.get('candidates') or []
    if not candidates:
        return {
            'method_id': METHOD_ID,
            'method_version': METHOD_VERSION,
            'scope': profile.get('scope'),
            'status': 'no_saved_candidates',
            'candidates': [],
            'supported_structure_level': 'unresolved',
        }

    scope = profile.get('scope') or {}
    expected_class = scope.get('class_key') or next((c.get('class_key') for c in candidates if _is_asg(c)), 'ASG(Si)')

    reviewed_candidates = []
    has_molecular_species = False

    for cand in candidates:
        c_copy = dict(cand)
        cls_key = cand.get('class_key')
        is_candidate_asg = _is_asg(cand)

        if is_candidate_asg and cls_key in ASG_CLASSES:
            chain_info = _parse_fa_chain(cand)
            c_num, u_num = chain_info if chain_info else (16, 0)

            matched_ions, max_int = _detect_asg_ions(profile, cls_key, c_num, u_num)
            has_core = ('Sterol-H2O+H' in matched_ions) or ('Sterol-H2O+H_alt' in matched_ions)
            has_chain = ('Hex(FA)-H2O+H' in matched_ions) or ('R1-CO' in matched_ions)

            if has_core and has_chain:
                c_copy['is_asg_verified'] = True
                c_copy['asg_evidence_support'] = [
                    'sterol_core_carbocation_direct',
                    'fatty_acyl_chain_direct',
                    'acyl_steryl_glycoside_rule_consistent',
                ]
                c_copy['matched_ions'] = matched_ions
                c_copy['diagnostic_intensity'] = max_int
                c_copy['review_weight'] = cand.get('score', 0.5) + 10.0
                has_molecular_species = True
            elif has_core:
                c_copy['is_asg_verified'] = True
                c_copy['asg_evidence_support'] = [
                    'sterol_core_carbocation_direct',
                    'acyl_steryl_glycoside_rule_consistent',
                ]
                c_copy['matched_ions'] = matched_ions
                c_copy['diagnostic_intensity'] = max_int
                c_copy['review_weight'] = cand.get('score', 0.5) + 5.0
            else:
                c_copy['is_asg_verified'] = False
                c_copy['asg_evidence_support'] = []
                c_copy['review_weight'] = cand.get('score', 0.5)
        else:
            c_copy['is_asg_verified'] = False
            c_copy['asg_evidence_support'] = []
            c_copy['review_weight'] = cand.get('score', 0.5)

        reviewed_candidates.append(c_copy)

    reviewed_candidates.sort(key=lambda x: -x['review_weight'])
    for idx, c in enumerate(reviewed_candidates, start=1):
        c['reviewed_rank'] = idx

    top1 = reviewed_candidates[0]
    supported_level = 'molecular_species' if has_molecular_species and top1.get('is_asg_verified') else ('sum_composition' if top1.get('is_asg_verified') else 'unresolved')

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': scope,
        'status': 'reviewed',
        'supported_structure_level': supported_level,
        'candidates': reviewed_candidates,
    }
