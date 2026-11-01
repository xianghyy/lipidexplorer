"""Executable Sterol Sulfate candidate review method."""
from __future__ import annotations

from pathlib import Path
import json

METHOD_ID = 'sterol_sulfate_ms2'
METHOD_VERSION = '1.0.0'

SSULFATE_CLASSES = {
    'SSulfate',
}

TARGET_SUBCLASSES = {
    'sterolSulfates',
}

# Monoisotopic mass constants
MASS_C = 12.0
MASS_H = 1.007825032
MASS_O = 15.99491462
MASS_S = 31.97207100
MASS_N = 14.00307400

# SSulfate (Cholesterol Sulfate): C27 H46 O4 S
# Neutral M = 27*C + 46*H + 4*O + S = 466.3117
SSULFATE_NEUTRAL_MASS = 27 * MASS_C + 46 * MASS_H + 4 * MASS_O + MASS_S

THEORETICAL_IONS = {
    'negative': {
        'HSO4-': MASS_H + MASS_S + 4 * MASS_O,          # 96.9596
        'SO3-': MASS_S + 3 * MASS_O,                   # 79.9568
        'M-H': SSULFATE_NEUTRAL_MASS - MASS_H,          # 465.3039
    },
    'positive': {
        'SterolCore': 27 * MASS_C + 45 * MASS_H,        # 369.3516 [Chol-H2SO4+H]+
        'C21H35': 21 * MASS_C + 35 * MASS_H,            # 287.2739
        'C18H27': 18 * MASS_C + 27 * MASS_H,            # 243.2113
        'M+NH4': SSULFATE_NEUTRAL_MASS + MASS_N + 4 * MASS_H,  # 484.3461
    }
}


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_sterol_sulfate(candidate: dict) -> bool:
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (cls in SSULFATE_CLASSES and (subclass in TARGET_SUBCLASSES or subclass is None)
            and not any(modifications.values()))


def _detect_sterol_sulfate_ions(profile: dict, polarity: str) -> tuple[dict[str, float], float]:
    """Scan spectrum peaks for characteristic sterol sulfate fragments."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    pol_key = 'positive' if polarity in ('positive', 'pos', '+') else 'negative'

    target_dict = THEORETICAL_IONS[pol_key]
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
        for ion_name, target_mz in target_dict.items():
            if abs(mz - target_mz) <= tol:
                if ion_name not in matched_ions or intensity > matched_ions[ion_name][1]:
                    matched_ions[ion_name] = (mz, intensity)
                if intensity > max_int:
                    max_int = intensity

    flattened = {k: v[0] for k, v in matched_ions.items()}
    return flattened, max_int


def evaluate_sterol_sulfate_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('Sterol sulfate review requires a candidate profile object')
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
    polarity = scope.get('polarity') or profile.get('spectrum', {}).get('polarity', 'negative')
    pol_key = 'positive' if polarity in ('positive', 'pos', '+') else 'negative'

    matched_ions, max_int = _detect_sterol_sulfate_ions(profile, pol_key)

    if pol_key == 'negative':
        has_diagnostic = ('HSO4-' in matched_ions) or ('SO3-' in matched_ions)
        evidence_tag = 'sulfate_headgroup_direct'
    else:
        has_diagnostic = 'SterolCore' in matched_ions
        evidence_tag = 'sterol_core_desulfation_direct'

    reviewed_candidates = []
    for cand in candidates:
        c_copy = dict(cand)
        is_candidate_ss = _is_sterol_sulfate(cand)
        cls_key = cand.get('class_key')

        if is_candidate_ss and cls_key == 'SSulfate' and has_diagnostic:
            c_copy['is_sterol_sulfate_verified'] = True
            c_copy['sterol_sulfate_evidence_support'] = [
                evidence_tag,
                'sterol_sulfate_rule_consistent',
            ]
            c_copy['matched_ions'] = matched_ions
            c_copy['diagnostic_intensity'] = max_int
            c_copy['review_weight'] = cand.get('score', 0.5) + 10.0
        else:
            c_copy['is_sterol_sulfate_verified'] = False
            c_copy['sterol_sulfate_evidence_support'] = []
            c_copy['review_weight'] = cand.get('score', 0.5)

        reviewed_candidates.append(c_copy)

    reviewed_candidates.sort(key=lambda x: -x['review_weight'])
    for idx, c in enumerate(reviewed_candidates, start=1):
        c['reviewed_rank'] = idx

    top1 = reviewed_candidates[0]
    supported_level = 'species' if top1.get('is_sterol_sulfate_verified') else 'unresolved'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': scope,
        'status': 'reviewed',
        'supported_structure_level': supported_level,
        'candidates': reviewed_candidates,
    }
