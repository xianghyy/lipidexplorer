"""Executable Free Sterol decision method over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'free_sterol_ms2'
METHOD_VERSION = '1.0.0'

FREE_STEROL_CORE_MZ = {
    'FC[D7]': 376.3955,
    'FC': 369.3516,
    'Zymosterol': 367.3360,
    'Stigmasterol': 395.3672,
    'Sitosterol': 397.3829,
    'Campesterol': 383.3672,
    'Ergosterol': 379.3360,
    'Brassicasterol': 381.3516,
    'Desmosterol': 367.3360,
    'Dihydrocholesterol': 371.3672,
    'Dehydroergosterol': 377.3203,
    'Vitamin D': 367.3360,
}

TARGET_CLASSES = set(FREE_STEROL_CORE_MZ.keys())

TARGET_SUBCLASSES = {
    'Dlabeled Ch',
    'cholesterol',
    'sterol',
    'calciferols',
}


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_free_sterol(candidate: dict) -> bool:
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (cls in TARGET_CLASSES and (subclass in TARGET_SUBCLASSES or subclass is None)
            and not any(modifications.values()))


def _detect_free_sterol_core(profile: dict, expected_class: str = 'FC[D7]') -> tuple[bool, float, dict[str, float]]:
    """Scan spectrum peaks for characteristic free sterol carbocation core."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    target_mz = FREE_STEROL_CORE_MZ.get(expected_class, 376.3955)
    matched_ions = {}
    max_int = 0.0
    hit = False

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
        if abs(mz - target_mz) <= tol:
            hit = True
            matched_ions['M+H-H2O'] = mz
            if intensity > max_int:
                max_int = intensity

        # D7 specific fragment (loss of C9H11D7)
        if expected_class == 'FC[D7]' and abs(mz - 261.2213) <= tol:
            matched_ions['C9H11D7_loss'] = mz

        # FC cholesterol specific fragments (loss of C6H10 / C9H18)
        if expected_class == 'FC':
            if abs(mz - 287.2739) <= tol:
                matched_ions['NL[C6H10]'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['NL[C9H18]'] = mz

        # Zymosterol specific fragments
        if expected_class == 'Zymosterol':
            if abs(mz - 287.2739) <= tol:
                matched_ions['C21H35'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['C18H27'] = mz
            if abs(mz - 385.3470) <= tol:
                matched_ions['M+H'] = mz

        # Stigmasterol specific fragments
        if expected_class == 'Stigmasterol':
            if abs(mz - 287.2739) <= tol:
                matched_ions['C21H35'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['C18H27'] = mz
            if abs(mz - 413.3778) <= tol:
                matched_ions['M+H'] = mz

        # Sitosterol specific fragments
        if expected_class == 'Sitosterol':
            if abs(mz - 287.2739) <= tol:
                matched_ions['C21H35'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['C18H27'] = mz
            if abs(mz - 415.3934) <= tol:
                matched_ions['M+H'] = mz

        # Campesterol specific fragments
        if expected_class == 'Campesterol':
            if abs(mz - 287.2739) <= tol:
                matched_ions['C21H35'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['C18H27'] = mz
            if abs(mz - 401.3778) <= tol:
                matched_ions['M+H'] = mz

        # Ergosterol specific fragments
        if expected_class == 'Ergosterol':
            if abs(mz - 287.2739) <= tol:
                matched_ions['C21H35'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['C18H27'] = mz
            if abs(mz - 397.3465) <= tol:
                matched_ions['M+H'] = mz

        # Brassicasterol specific fragments
        if expected_class == 'Brassicasterol':
            if abs(mz - 287.2739) <= tol:
                matched_ions['C21H35'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['C18H27'] = mz
            if abs(mz - 399.3621) <= tol:
                matched_ions['M+H'] = mz

        # Desmosterol specific fragments
        if expected_class == 'Desmosterol':
            if abs(mz - 287.2739) <= tol:
                matched_ions['C21H35'] = mz
            if abs(mz - 243.2113) <= tol:
                matched_ions['C18H27'] = mz
            if abs(mz - 385.3465) <= tol:
                matched_ions['M+H'] = mz

        # Vitamin D specific fragments
        if expected_class == 'Vitamin D':
            if abs(mz - 257.2264) <= tol:
                matched_ions['C19H29'] = mz
            if abs(mz - 385.3465) <= tol:
                matched_ions['M+H'] = mz
            if abs(mz - 407.3284) <= tol:
                matched_ions['M+Na'] = mz

        # Dihydrocholesterol specific fragments
        if expected_class == 'Dihydrocholesterol':
            if abs(mz - 389.3778) <= tol:
                matched_ions['M+H'] = mz
            if abs(mz - 411.3597) <= tol:
                matched_ions['M+Na'] = mz

        # Dehydroergosterol specific fragments
        if expected_class == 'Dehydroergosterol':
            if abs(mz - 395.3308) <= tol:
                matched_ions['M+H'] = mz
            if abs(mz - 417.3128) <= tol:
                matched_ions['M+Na'] = mz
            if abs(mz - 95.0855) <= tol:
                matched_ions['C7H11'] = mz
            if abs(mz - 81.0699) <= tol:
                matched_ions['C6H9'] = mz

    return hit, max_int, matched_ions


def evaluate_free_sterol_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('Free sterol review requires a candidate profile object')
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
    expected_class = scope.get('class_key') or next((c.get('class_key') for c in candidates if _is_free_sterol(c)), 'FC[D7]')

    core_hit, core_int, matched_ions = _detect_free_sterol_core(profile, expected_class)

    reviewed_candidates = []
    for cand in candidates:
        c_copy = dict(cand)
        is_fs = _is_free_sterol(cand)
        cls_key = cand.get('class_key')

        if is_fs and cls_key == expected_class and core_hit:
            c_copy['is_sterol_verified'] = True
            c_copy['sterol_evidence_support'] = [
                'sterol_core_carbocation_direct',
                'free_sterol_class_rule_consistent',
            ]
            if 'D7' in cls_key:
                c_copy['sterol_evidence_support'].append('d7_labeled_mass_shift_consistent')
            c_copy['matched_ions'] = matched_ions
            c_copy['diagnostic_intensity'] = core_int
            c_copy['review_weight'] = cand.get('score', 0.5) + 10.0
        else:
            c_copy['is_sterol_verified'] = False
            c_copy['sterol_evidence_support'] = []
            c_copy['review_weight'] = cand.get('score', 0.5)

        reviewed_candidates.append(c_copy)

    # Rank by review_weight descending
    reviewed_candidates.sort(key=lambda x: -x['review_weight'])
    for idx, c in enumerate(reviewed_candidates, start=1):
        c['reviewed_rank'] = idx

    top1 = reviewed_candidates[0]
    supported_level = 'species' if top1.get('is_sterol_verified') else 'unresolved'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': scope,
        'status': 'reviewed',
        'supported_structure_level': supported_level,
        'candidates': reviewed_candidates,
    }
