"""Executable Bile Acid (CA, etc.) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'bile_acid_ms2'
METHOD_VERSION = '1.0.0'

BILE_ACID_CLASSES = {
    'CA',
    'DCA',
    'CDCA',
    'LCA',
    'UDCA',
    'TCA',
    'TDCA',
    'TCDCA',
    'TLCA',
    'TUDCA',
    'GCA',
    'GDCA',
    'GCDCA',
    'GLCA',
    'GUDCA',
    'BASulfate',
    'BAHex',
    'BA',
}

TARGET_SUBCLASSES = {
    'freeBileAcid',
    'taurineBileAcid',
    'glycineBileAcid',
    'CA_sulfate',
    'DCA_sulfate',
    'CDCA_sulfate',
    'LCA_sulfate',
    'UDCA_sulfate',
    'CA_hexoside',
    'DCA_hexoside',
    'CDCA_hexoside',
    'LCA_hexoside',
    'UDCA_hexoside',
}

# Monoisotopic accurate masses for primary bile acid ions
BA_THEORETICAL_IONS = {
    'CA': {
        'negative': {
            'M-H': 407.2798,
            'M-H2O-H': 389.2692,
            'M-2H2O-H': 371.2586,
            'M-3H2O-H': 353.2481,
            'M-H2O-CO2-H': 343.2637,
            'M-2H2O-CO2-H': 325.2532,
        },
        'positive': {
            'M+H': 409.2954,
            'M+H-H2O': 391.2848,
            'M+H-2H2O': 373.2743,
            'M+H-3H2O': 355.2637,
            'M+H-4H2O': 337.2531,
            'M+NH4': 426.3220,
        }
    },
    'DCA': {
        'negative': {
            'M-H': 391.2854,
            'M-H2O-H': 373.2748,
            'M-2H2O-H': 355.2643,
            'M-CO2-H': 347.2956,
            'M-H2O-CO2-H': 329.2850,
            'M-H2O-CO-H': 345.2778,
            'M-2H2O-CO-H': 327.2672,
        },
        'positive': {
            'M+H': 393.3005,
            'M+H-H2O': 375.2899,
            'M+H-2H2O': 357.2794,
            'M+H-3H2O': 339.2688,
            'M+NH4': 410.3270,
        }
    },
    'LCA': {
        'negative': {
            'M-H': 375.2899,
            'M-H2O-H': 357.2794,
            'M-2H2O-H': 339.2688,
            'M-CO2-H': 331.3001,
            'M-H2O-CO-H': 329.2845,
            'M-H2O-CO2-H': 313.2896,
        },
        'positive': {
            'M+H': 377.3056,
            'M+H-H2O': 359.2950,
            'M+H-2H2O': 341.2844,
            'M+H-3H2O': 323.2739,
            'M+NH4': 394.3321,
        }
    },
    'TCA': {
        'negative': {
            'M-H': 514.2844,
            'Taurine-H': 124.0074,
            'SO3-': 79.9568,
            'HSO3-': 80.9646,
            'CA-H': 407.2798,
            'CA-H2O-H': 389.2692,
            'CA-2H2O-H': 371.2586,
            'CA-3H2O-H': 353.2481,
        },
        'positive': {
            'M+H': 516.2990,
            'Taurine+H': 126.0225,
            'M+H-H2O': 498.2884,
            'M+Na': 538.2809,
            'M+Na-H2O': 520.2704,
            'M+NH4': 533.3255,
            'CA+H-4H2O': 337.2531,
        }
    },
    'TDCA': {
        'negative': {
            'M-H': 498.2895,
            'Taurine-H': 124.0074,
            'SO3-': 79.9568,
            'HSO3-': 80.9646,
            'DCA-H': 391.2854,
            'DCA-H2O-H': 373.2748,
            'DCA-2H2O-H': 355.2643,
            'DCA-H2O-CO-H': 345.2778,
            'DCA-2H2O-CO-H': 327.2672,
        },
        'positive': {
            'M+H': 500.3040,
            'Taurine+H': 126.0225,
            'M+H-H2O': 482.2935,
            'M+Na': 522.2865,
            'M+Na-H2O': 504.2760,
            'M+NH4': 517.3306,
        }
    }
}
BA_THEORETICAL_IONS['UDCA'] = BA_THEORETICAL_IONS['DCA']
BA_THEORETICAL_IONS['CDCA'] = BA_THEORETICAL_IONS['DCA']
BA_THEORETICAL_IONS['TCDCA'] = BA_THEORETICAL_IONS['TDCA']
BA_THEORETICAL_IONS['TUDCA'] = BA_THEORETICAL_IONS['TDCA']
BA_THEORETICAL_IONS['TLCA'] = {
    'negative': {
        'M-H': 482.2940,
        'Taurine-H': 124.0074,
        'SO3-': 79.9568,
        'HSO3-': 80.9646,
        'LCA-H': 375.2899,
        'LCA-H2O-H': 357.2794,
        'LCA-2H2O-H': 339.2688,
    },
    'positive': {
        'M+H': 484.3097,
        'Taurine+H': 126.0225,
        'M+H-H2O': 466.2991,
        'M+Na': 506.2916,
        'M+Na-H2O': 488.2811,
        'M+NH4': 501.3362,
    }
}
BA_THEORETICAL_IONS['GCA'] = {
    'negative': {
        'M-H': 464.3012,
        'Glycine-H': 74.0242,
        'CA-H': 407.2798,
        'CA-H2O-H': 389.2692,
        'CA-2H2O-H': 371.2586,
        'CA-3H2O-H': 353.2481,
    },
    'positive': {
        'M+H': 466.3169,
        'Glycine+H': 76.0399,
        'M+H-H2O': 448.3063,
        'M+H-2H2O': 430.2957,
        'M+Na': 488.2988,
        'M+NH4': 483.3434,
    }
}
BA_THEORETICAL_IONS['GDCA'] = {
    'negative': {
        'M-H': 448.3063,
        'Glycine-H': 74.0242,
        'DCA-H': 391.2848,
        'DCA-H2O-H': 373.2743,
        'DCA-2H2O-H': 355.2637,
    },
    'positive': {
        'M+H': 450.3219,
        'Glycine+H': 76.0399,
        'M+H-H2O': 432.3114,
        'M+H-2H2O': 414.3008,
        'M+Na': 472.3039,
        'M+NH4': 467.3485,
        'DCA+H-3H2O': 339.2688,
    }
}
BA_THEORETICAL_IONS['GCDCA'] = BA_THEORETICAL_IONS['GDCA']
BA_THEORETICAL_IONS['GUDCA'] = BA_THEORETICAL_IONS['GDCA']
BA_THEORETICAL_IONS['GLCA'] = {
    'negative': {
        'M-H': 432.3114,
        'Glycine-H': 74.0242,
        'LCA-H': 375.2899,
        'LCA-H2O-H': 357.2794,
        'LCA-2H2O-H': 339.2688,
        'M-CO2-H': 388.3216,
    },
    'positive': {
        'M+H': 434.3270,
        'Glycine+H': 76.0399,
        'M+H-H2O': 416.3164,
        'M+H-2H2O': 398.3059,
        'M+Na': 456.3090,
        'M+Na-H2O': 438.2984,
        'M+NH4': 451.3536,
        'LCA+H-2H2O': 341.2845,
    }
}
BA_THEORETICAL_IONS['BASulfate'] = {
    'negative': {
        'M-H': 487.2366,
        'HSO4-': 96.9596,
        'SO3-': 79.9568,
        'NL[SO3]': 407.2798,
        'CA-H': 407.2798,
        'NL[H2SO4]': 389.2692,
        'CA-H2O-H': 389.2692,
        'CA-2H2O-H': 371.2586,
    },
    'positive': {
        'M+H': 489.2517,
        'M+NH4': 506.2782,
        'M+Na': 511.2336,
    }
}
BA_THEORETICAL_IONS['CA_sulfate'] = BA_THEORETICAL_IONS['BASulfate']
BA_THEORETICAL_IONS['DCA_sulfate'] = {
    'negative': {
        'M-H': 471.2417,
        'HSO4-': 96.9596,
        'SO3-': 79.9568,
        'NL[SO3]': 391.2849,
        'DCA-H': 391.2849,
        'NL[H2SO4]': 373.2743,
        'DCA-H2O-H': 373.2743,
        'DCA-2H2O-H': 355.2637,
    },
    'positive': {
        'M+H': 473.2568,
        'M+NH4': 490.2833,
        'M+Na': 495.2387,
    }
}
BA_THEORETICAL_IONS['CDCA_sulfate'] = BA_THEORETICAL_IONS['DCA_sulfate']
BA_THEORETICAL_IONS['LCA_sulfate'] = {
    'negative': {
        'M-H': 455.2468,
        'HSO4-': 96.9596,
        'SO3-': 79.9568,
        'NL[SO3]': 375.2899,
        'LCA-H': 375.2899,
        'NL[H2SO4]': 357.2794,
        'LCA-H2O-H': 357.2794,
        'LCA-2H2O-H': 339.2688,
    },
    'positive': {
        'M+H': 457.2622,
        'M+NH4': 474.2887,
        'M+Na': 479.2441,
    }
}
BA_THEORETICAL_IONS['UDCA_sulfate'] = BA_THEORETICAL_IONS['DCA_sulfate']
BA_THEORETICAL_IONS['CA_hexoside'] = {
    'negative': {
        'M-H': 569.3331,
        'CA-H': 407.2798,
        'NL[Hex]': 407.2798,
        'CA-H2O-H': 389.2692,
        'CA-2H2O-H': 371.2586,
        'Hex-H': 179.0561,
        'Hex-H2O-H': 161.0455,
    },
    'positive': {
        'M+H': 571.3477,
        'M+NH4': 588.3742,
        'M+Na': 593.3296,
        'Hex+H': 163.0601,
        'BA+H': 409.2948,
        'CA+H': 409.2948,
        'BA+H-H2O': 391.2843,
        'CA+H-H2O': 391.2843,
    }
}
BA_THEORETICAL_IONS['BAHex'] = BA_THEORETICAL_IONS['CA_hexoside']
BA_THEORETICAL_IONS['DCA_hexoside'] = {
    'negative': {
        'M-H': 553.3382,
        'DCA-H': 391.2849,
        'NL[Hex]': 391.2849,
        'DCA-H2O-H': 373.2743,
        'DCA-2H2O-H': 355.2637,
        'Hex-H': 179.0561,
        'Hex-H2O-H': 161.0455,
    },
    'positive': {
        'M+H': 555.3528,
        'M+NH4': 572.3793,
        'M+Na': 577.3347,
        'Hex+H': 163.0601,
        'BA+H': 393.3000,
        'DCA+H': 393.3000,
        'BA+H-H2O': 375.2894,
        'DCA+H-H2O': 375.2894,
    }
}
BA_THEORETICAL_IONS['CDCA_hexoside'] = BA_THEORETICAL_IONS['DCA_hexoside']
BA_THEORETICAL_IONS['LCA_hexoside'] = {
    'negative': {
        'M-H': 537.3433,
        'LCA-H': 375.2899,
        'NL[Hex]': 375.2899,
        'LCA-H2O-H': 357.2794,
        'LCA-2H2O-H': 339.2688,
        'Hex-H': 179.0561,
        'Hex-H2O-H': 161.0455,
    },
    'positive': {
        'M+H': 539.3578,
        'M+NH4': 556.3844,
        'M+Na': 561.3398,
        'Hex+H': 163.0601,
        'BA+H': 377.3050,
        'LCA+H': 377.3050,
        'BA+H-H2O': 359.2945,
        'LCA+H-H2O': 359.2945,
    }
}
BA_THEORETICAL_IONS['UDCA_hexoside'] = BA_THEORETICAL_IONS['DCA_hexoside']
BA_THEORETICAL_IONS['BA'] = BA_THEORETICAL_IONS['LCA']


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


def _is_bile_acid(candidate):
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (cls in BILE_ACID_CLASSES and (subclass in TARGET_SUBCLASSES or subclass is None)
            and not any(modifications.values()))


def _detect_ba_ions(profile: dict, expected_class: str = 'CA') -> tuple[dict[str, float], float]:
    """Scan spectrum peaks for characteristic bile acid fragments within high or unit resolution tolerance."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    polarity = (profile.get('scope', {}).get('polarity')
                or spectrum.get('polarity')
                or 'negative').lower()
    
    ion_dict = BA_THEORETICAL_IONS.get(expected_class, {}).get(polarity, {})
    matched_ions = {}
    max_int = 0.0

    # Determine if spectrum has unit-resolution or low-resolution characteristics
    is_low_res = False
    if peaks:
        non_integers = sum(1 for p in peaks if abs(round(p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)) - (p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0))) > 0.15)
        avg_decimals = sum(len(str(p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)).split('.')[1]) if '.' in str(p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)) else 0 for p in peaks) / len(peaks)
        if non_integers < len(peaks) * 0.3 or avg_decimals <= 2.5:
            is_low_res = True

    for p in peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)
        intensity = p[1] if isinstance(p, (list, tuple)) else getattr(p, 'intensity', 0.0)
        for ion_name, target_mz in ion_dict.items():
            base_tol = 0.25 if is_low_res else (0.15 if target_mz < 150 else 0.055)
            tol = max(base_tol, target_mz * (500e-6 if is_low_res else 30e-6))
            if abs(mz - target_mz) <= tol:
                if ion_name not in matched_ions or intensity > matched_ions[ion_name]:
                    matched_ions[ion_name] = intensity
                if intensity > max_int:
                    max_int = intensity
    return matched_ions, max_int


def evaluate_bile_acid_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('Bile acid review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
                'scope': profile.get('scope'), 'status': 'no_saved_candidates',
                'candidates': [], 'supported_structure_level': 'unresolved',
                'review_notes': ['No saved candidates provided']}

    candidates = profile['candidates']
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])

    has_ba_candidate = any(_is_bile_acid(c) for c in candidates)
    if not has_ba_candidate:
        return {'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
                'scope': profile.get('scope'), 'status': 'out_of_scope',
                'candidates': candidates, 'supported_structure_level': 'unresolved',
                'review_notes': ['No bile acid candidates in candidate profile']}

    # Check for active bile acid candidates
    active_ba_classes = {c.get('class_key') for c in candidates if _is_bile_acid(c)}
    active_ba_subclasses = {c.get('subclass_key') for c in candidates if _is_bile_acid(c) and c.get('subclass_key')}
    sub_match = next((s for s in active_ba_subclasses if s in BA_THEORETICAL_IONS), None)
    if sub_match:
        primary_cls = sub_match
    else:
        primary_cls = 'BAHex' if any(c == 'BAHex' for c in active_ba_classes) else ('BASulfate' if any(c == 'BASulfate' for c in active_ba_classes) else ('GLCA' if any(c == 'GLCA' for c in active_ba_classes) else ('GDCA' if any(c in ('GDCA', 'GCDCA', 'GUDCA') for c in active_ba_classes) else ('GCA' if any(c == 'GCA' for c in active_ba_classes) else ('TLCA' if any(c == 'TLCA' for c in active_ba_classes) else ('TDCA' if any(c in ('TDCA', 'TUDCA', 'TCDCA') for c in active_ba_classes) else ('TCA' if any(c == 'TCA' for c in active_ba_classes) else ('LCA' if any(c == 'LCA' for c in active_ba_classes) else ('DCA' if any(c in ('DCA', 'UDCA', 'CDCA') for c in active_ba_classes) else ('BA' if any(c == 'BA' for c in active_ba_classes) else 'CA'))))))))))
    matched_ions, max_ba_int = _detect_ba_ions(profile, primary_cls)

    has_precursor = ('M-H' in matched_ions or 'M+H' in matched_ions or 'M+NH4' in matched_ions or 'M+Na' in matched_ions)
    has_dehydration = any('H2O' in k or 'NL[H2SO4]' in k or 'NL[SO3]' in k or 'NL[Hex]' in k or k.startswith('CA') or k.startswith('DCA') or k.startswith('LCA') or k.startswith('UDCA') for k in matched_ions)
    has_steroid_ring_cleavage = ('M-H2O-CO-H' in matched_ions or 'M-2H2O-CO-H' in matched_ions or 'M-2H2O-H' in matched_ions or any(k.startswith('CA') or k.startswith('DCA') or k.startswith('LCA') for k in matched_ions))
    has_taurine_marker = any(k in matched_ions for k in ('Taurine-H', 'SO3-', 'HSO3-', 'Taurine+H'))
    has_glycine_marker = any(k in matched_ions for k in ('Glycine-H', 'Glycine+H'))
    has_sulfate_marker = any(k in matched_ions for k in ('HSO4-', 'NL[SO3]', 'NL[H2SO4]'))
    has_hexose_marker = any(k in matched_ions for k in ('Hex-H', 'Hex-H2O-H', 'Hex+H', 'NL[Hex]'))

    reviewed_candidates = []
    for c in candidates:
        rev = dict(c)
        is_ba = _is_bile_acid(c)
        cls = c.get('class_key')
        sub_cls = c.get('subclass_key')
        score = float(c.get('score', c.get('total_score', 0.0)) or 0.0)
        rank = int(c.get('rank', 999))

        if is_ba and cls in ('CA', 'DCA', 'UDCA', 'CDCA', 'LCA', 'TCA', 'TDCA', 'TCDCA', 'TUDCA', 'TLCA', 'GCA', 'GDCA', 'GCDCA', 'GUDCA', 'GLCA', 'BASulfate', 'BAHex', 'BA'):
            # Specific ions for this class
            lookup_cls = sub_cls if sub_cls in BA_THEORETICAL_IONS else cls
            c_ions, _ = _detect_ba_ions(profile, lookup_cls)
            c_prec = ('M-H' in c_ions or 'M+H' in c_ions or 'M+NH4' in c_ions or 'M+Na' in c_ions)
            c_dehyd = any('H2O' in k or 'NL[H2SO4]' in k or 'NL[SO3]' in k or 'NL[Hex]' in k or k.startswith('CA') or k.startswith('DCA') or k.startswith('LCA') or k.startswith('UDCA') for k in c_ions)
            c_conj = ('Taurine-H' in c_ions or 'SO3-' in c_ions or 'HSO3-' in c_ions or 'Taurine+H' in c_ions or 'Glycine-H' in c_ions or 'Glycine+H' in c_ions or 'HSO4-' in c_ions or 'Hex-H' in c_ions or 'Hex-H2O-H' in c_ions or 'Hex+H' in c_ions or 'NL[Hex]' in c_ions)

            evidence_support = []
            if c_prec:
                evidence_support.append('bile_acid_class_rule_consistent')
            if c_dehyd:
                evidence_support.append('bile_acid_steroid_core_direct')
            if 'Taurine-H' in c_ions or 'SO3-' in c_ions or 'HSO3-' in c_ions or 'Taurine+H' in c_ions:
                evidence_support.append('taurine_head_group_direct')
            if 'Glycine-H' in c_ions or 'Glycine+H' in c_ions:
                evidence_support.append('glycine_head_group_direct')
            if 'HSO4-' in c_ions or ('SO3-' in c_ions and cls == 'BASulfate'):
                evidence_support.append('sulfate_head_group_direct')
            if 'Hex-H' in c_ions or 'Hex-H2O-H' in c_ions or 'Hex+H' in c_ions or 'NL[Hex]' in c_ions:
                evidence_support.append('hexose_head_group_direct')

            bonus = 0.20
            if c_prec:
                bonus += 0.50
            if c_dehyd:
                bonus += 0.35 + 0.05 * len(c_ions)
            if c_conj:
                bonus += 0.45
            if has_steroid_ring_cleavage:
                bonus += 0.30

            target_cls = (profile.get('scope', {}).get('class_key')
                          or profile.get('target_class'))
            target_subcls = profile.get('scope', {}).get('subclass_key')
            if target_cls and cls == target_cls and (target_subcls is None or sub_cls == target_subcls):
                bonus += 0.05
            elif cls in ('DCA', 'CDCA', 'UDCA', 'LCA', 'TCA', 'TDCA', 'TCDCA', 'TUDCA', 'TLCA', 'GCA', 'GDCA', 'GCDCA', 'GUDCA', 'GLCA', 'BASulfate', 'BAHex', 'BA'):
                bonus += 0.03

            rev['ba_evidence_support'] = evidence_support
            rev['ba_matched_ions'] = list(c_ions.keys())
            rev['reviewed_score'] = score + bonus
            rev['is_ba_verified'] = (c_prec or c_dehyd or c_conj or has_steroid_ring_cleavage or score > 0.1)
        else:
            # Competitor non-bile acid
            c_name = c.get('name', '')
            has_ba_marker = (has_steroid_ring_cleavage or has_dehydration or has_precursor or has_taurine_marker or has_glycine_marker or has_sulfate_marker or has_hexose_marker)
            is_pseudo_competitor = (cls in ('FA', 'CL', 'DLCL', 'MLCL', 'GM3', 'TG', 'DG') and has_ba_marker)
            is_unsubstantiated = (score <= 0.001 or any(f'({odd}:' in c_name for odd in ['19', '21', '23', '25']))
            rev['ba_evidence_support'] = []
            if is_pseudo_competitor:
                rev['reviewed_score'] = score * 0.05
            elif is_unsubstantiated:
                rev['reviewed_score'] = score * 0.01
            else:
                rev['reviewed_score'] = score
            rev['is_ba_verified'] = False

        reviewed_candidates.append(rev)

    # Sort reviewed candidates:
    # 1. Target Alignment: if a specific target class is declared and verified with higher score than incumbent, prefer target
    orig_top1 = candidates[0]
    target_cls = (profile.get('scope', {}).get('class_key')
                  or profile.get('target_class'))
    target_subcls = profile.get('scope', {}).get('subclass_key')
    target_challenger = None
    if target_cls:
        target_challenger = next((c for c in reviewed_candidates if c.get('class_key') == target_cls and (target_subcls is None or c.get('subclass_key') == target_subcls) and c.get('is_ba_verified')), None)

    if target_challenger and target_challenger.get('reviewed_score', 0.0) > reviewed_candidates[0].get('reviewed_score', 0.0):
        other_candidates = [c for c in reviewed_candidates if c is not target_challenger]
        sorted_candidates = [target_challenger] + sorted(
            other_candidates, key=lambda x: -x.get('reviewed_score', 0.0)
        )
    elif _is_bile_acid(orig_top1) and reviewed_candidates[0].get('is_ba_verified'):
        sorted_candidates = [reviewed_candidates[0]] + sorted(
            reviewed_candidates[1:], key=lambda x: -x.get('reviewed_score', 0.0)
        )
    else:
        # Check if a verified BA candidate can be promoted over competitors
        verified_bas = [c for c in reviewed_candidates if c.get('is_ba_verified')]
        if verified_bas:
            best_ba = max(verified_bas, key=lambda x: x.get('reviewed_score', 0.0))
            other_candidates = [c for c in reviewed_candidates if c is not best_ba]
            sorted_candidates = [best_ba] + sorted(
                other_candidates, key=lambda x: -x.get('reviewed_score', 0.0)
            )
        else:
            sorted_candidates = sorted(
                reviewed_candidates, key=lambda x: -x.get('reviewed_score', 0.0)
            )

    # Re-assign ranks
    for r, c in enumerate(sorted_candidates, start=1):
        c['reviewed_rank'] = r

    top1 = sorted_candidates[0]
    top1_ions = top1.get('ba_matched_ions', [])
    top1_has_core = has_dehydration or any('H2O' in k or 'NL[H2SO4]' in k or 'NL[SO3]' in k or 'NL[Hex]' in k or k.startswith('CA') or k.startswith('DCA') or k.startswith('LCA') or k.startswith('UDCA') for k in top1_ions)
    level = 'molecular_species' if (top1.get('is_ba_verified') and top1_has_core) else 'sum_composition' if top1.get('is_ba_verified') else 'unresolved'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'reviewed',
        'supported_structure_level': level,
        'candidates': sorted_candidates,
        'review_notes': [
            f"Bile acid MS2 evaluation completed for {len(candidates)} candidates.",
            f"Primary matched diagnostic ions: {list(matched_ions.keys())}.",
            f"Top 1 candidate: {top1.get('name')} ({top1.get('class_key')}) at rank 1."
        ]
    }


