"""Executable Steryl Glycoside (SG) candidate review method."""
from __future__ import annotations

from pathlib import Path
import json

METHOD_ID = 'sg_ms2'
METHOD_VERSION = '1.0.0'

SG_CLASSES = {
    'SG(Si)',
    'SG(St)',
    'SG(Ch)',
    'SG(Zy)',
    'SG(Cm)',
}

TARGET_SUBCLASSES = {
    'sterylGlycosides',
}

# Monoisotopic mass constants
MASS_C = 12.0
MASS_H = 1.007825032
MASS_O = 15.99491462
MASS_N = 14.00307400

# Sterol core carbocation [Sterol-H2O+H]+ masses
SG_STEROL_CORE_MZ = {
    'SG(Si)': 29 * MASS_C + 49 * MASS_H,  # Sitosterol: C29 H49 (397.3829)
    'SG(St)': 29 * MASS_C + 47 * MASS_H,  # Stigmasterol: C29 H47 (395.3672)
    'SG(Ch)': 27 * MASS_C + 45 * MASS_H,  # Cholesterol: C27 H45 (369.3516)
    'SG(Zy)': 27 * MASS_C + 43 * MASS_H,  # Zymosterol: C27 H43 (367.3360)
    'SG(Cm)': 28 * MASS_C + 47 * MASS_H,  # Campesterol: C28 H47 (383.3672)
}

# Sterol formula (C, H) for intact sterol molecule (before glycosylation)
SG_STEROL_FORMULA = {
    'SG(Si)': (29, 50),  # C29 H50 O
    'SG(St)': (29, 48),  # C29 H48 O
    'SG(Ch)': (27, 46),  # C27 H46 O
    'SG(Zy)': (27, 44),  # C27 H44 O
    'SG(Cm)': (28, 48),  # C28 H48 O
}


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_sg(candidate: dict) -> bool:
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (cls in SG_CLASSES and (subclass in TARGET_SUBCLASSES or subclass is None)
            and not any(modifications.values()))


def _calc_theoretical_sg_ions(cls_key: str) -> dict[str, float]:
    """Calculate exact precursor and fragment masses for SG species."""
    ions = {}
    core_mz = SG_STEROL_CORE_MZ.get(cls_key, 397.3829)
    ions['Sterol-H2O+H'] = core_mz

    # Sterol intact protonated ion [Sterol+H]+ (after neutral loss of hexose 162.0528)
    st_c, st_h = SG_STEROL_FORMULA.get(cls_key, (29, 50))
    ions['Sterol+H'] = st_c * MASS_C + (st_h + 1) * MASS_H + MASS_O

    # Hexose related fragment ions
    ions['C6H11O4'] = 6 * MASS_C + 11 * MASS_H + 4 * MASS_O  # 147.0652
    ions['C6H9O3'] = 6 * MASS_C + 9 * MASS_H + 3 * MASS_O    # 129.0546
    ions['C6H9O4'] = 6 * MASS_C + 9 * MASS_H + 4 * MASS_O    # 145.0501
    ions['C6H7O3'] = 6 * MASS_C + 7 * MASS_H + 3 * MASS_O    # 127.0395
    ions['Hex-H2O+H'] = 6 * MASS_C + 11 * MASS_H + 5 * MASS_O  # 163.0601

    # Sterol hydrocarbon ring fragments
    ions['C21H35'] = 21 * MASS_C + 35 * MASS_H  # 287.2739
    ions['C18H27'] = 18 * MASS_C + 27 * MASS_H  # 243.2113

    # Intact precursor ions (Neutral M = C_{st_c + 6} H_{st_h + 10} O_6)
    tot_c = st_c + 6
    tot_h = st_h + 10
    ions['M+H'] = tot_c * MASS_C + (tot_h + 1) * MASS_H + 6 * MASS_O
    ions['M+NH4'] = tot_c * MASS_C + (tot_h + 4) * MASS_H + MASS_N + 6 * MASS_O

    return ions


def _detect_sg_ions(profile: dict, expected_class: str) -> tuple[dict[str, float], float]:
    """Scan spectrum peaks for characteristic SG fragments."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])

    ion_dict = _calc_theoretical_sg_ions(expected_class)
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


def evaluate_sg_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('SG review requires a candidate profile object')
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
    expected_class = scope.get('class_key') or next((c.get('class_key') for c in candidates if _is_sg(c)), 'SG(Si)')

    reviewed_candidates = []
    has_species_support = False

    for cand in candidates:
        c_copy = dict(cand)
        cls_key = cand.get('class_key')
        is_candidate_sg = _is_sg(cand)

        if is_candidate_sg and cls_key == expected_class:
            matched_ions, max_int = _detect_sg_ions(profile, cls_key)
            has_core = 'Sterol-H2O+H' in matched_ions
            has_hexose = any(k in matched_ions for k in ['Sterol+H', 'C6H11O4', 'C6H9O3', 'C6H9O4', 'C6H7O3', 'Hex-H2O+H', 'M+H', 'M+NH4'])

            if has_core and has_hexose:
                c_copy['is_sg_verified'] = True
                c_copy['sg_evidence_support'] = [
                    'sterol_core_carbocation_direct',
                    'hexosyl_head_direct',
                    'steryl_glycoside_rule_consistent',
                ]
                c_copy['matched_ions'] = matched_ions
                c_copy['diagnostic_intensity'] = max_int
                c_copy['review_weight'] = cand.get('score', 0.5) + 10.0
                has_species_support = True
            elif has_core:
                c_copy['is_sg_verified'] = True
                c_copy['sg_evidence_support'] = [
                    'sterol_core_carbocation_direct',
                    'steryl_glycoside_rule_consistent',
                ]
                c_copy['matched_ions'] = matched_ions
                c_copy['diagnostic_intensity'] = max_int
                c_copy['review_weight'] = cand.get('score', 0.5) + 5.0
            else:
                c_copy['is_sg_verified'] = False
                c_copy['sg_evidence_support'] = []
                c_copy['review_weight'] = cand.get('score', 0.5)
        else:
            c_copy['is_sg_verified'] = False
            c_copy['sg_evidence_support'] = []
            c_copy['review_weight'] = cand.get('score', 0.5)

        reviewed_candidates.append(c_copy)

    reviewed_candidates.sort(key=lambda x: -x['review_weight'])
    for idx, c in enumerate(reviewed_candidates, start=1):
        c['reviewed_rank'] = idx

    top1 = reviewed_candidates[0]
    supported_level = 'species' if has_species_support and top1.get('is_sg_verified') else ('class' if top1.get('is_sg_verified') else 'unresolved')

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': scope,
        'status': 'reviewed',
        'supported_structure_level': supported_level,
        'candidates': reviewed_candidates,
    }
