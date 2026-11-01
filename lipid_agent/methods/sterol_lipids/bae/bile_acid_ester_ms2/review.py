"""Executable Bile Acid Ester (DCAE, etc.) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'bile_acid_ester_ms2'
METHOD_VERSION = '1.0.0'

BAE_CLASSES = {
    'DCAE',
    'LCAE',
    'GDCAE',
    'GLCAE',
    'TDCAE',
    'TLCAE',
    'KLCAE',
    'KDCAE',
}

TARGET_SUBCLASSES = {
    'deoxycholic_esters',
    'lithocholic_esters',
    'glycodeoxycholic_esters',
    'glycolithocholic_esters',
    'taurodeoxycholic_esters',
    'taurolithocholic_esters',
    'ketolithocholic_esters',
    'ketodeoxycholic_esters',
}

# Monoisotopic mass constants
MASS_C = 12.0
MASS_H = 1.007825032
MASS_O = 15.99491462
MASS_N = 14.00307400
MASS_S = 31.97207100

# Theoretical core fragment ions for Bile Acid Esters
BAE_CORE_IONS = {
    'DCAE': {
        'negative': {
            'DCA-H2O-H': 24 * MASS_C + 37 * MASS_H + 3 * MASS_O,       # C24 H37 O3 (373.2743)
        },
        'positive': {
            'DCA-2H2O+H': 24 * MASS_C + 37 * MASS_H + 2 * MASS_O,      # C24 H37 O2 (357.2794)
        }
    },
    'LCAE': {
        'negative': {
            'LCA-H2O-H': 24 * MASS_C + 37 * MASS_H + 2 * MASS_O,       # C24 H37 O2 (357.2794)
        },
        'positive': {
            'LCA-H2O+H': 24 * MASS_C + 39 * MASS_H + 2 * MASS_O,       # C24 H39 O2 (359.2950)
        }
    },
    'GDCAE': {
        'negative': {
            'GDCA-H2O-H': 26 * MASS_C + 40 * MASS_H + 1 * MASS_N + 4 * MASS_O, # C26 H40 N O4 (430.2957)
        },
        'positive': {
            'GDCA-2H2O+H': 26 * MASS_C + 40 * MASS_H + 1 * MASS_N + 3 * MASS_O, # C26 H40 N O3 (414.3008)
        }
    },
    'GLCAE': {
        'negative': {
            'GLCA-H2O-H': 26 * MASS_C + 40 * MASS_H + 1 * MASS_N + 3 * MASS_O, # C26 H40 N O3 (414.3008)
        },
        'positive': {
            'GLCA-H2O+H': 26 * MASS_C + 42 * MASS_H + 1 * MASS_N + 3 * MASS_O, # C26 H42 N O3 (416.3165)
        }
    },
    'TDCAE': {
        'negative': {
            'TDCA-H2O-H': 26 * MASS_C + 42 * MASS_H + 1 * MASS_N + 5 * MASS_O + 1 * MASS_S, # C26 H42 N O5 S (480.2784)
        },
        'positive': {
            'TDCA-2H2O+H': 26 * MASS_C + 42 * MASS_H + 1 * MASS_N + 4 * MASS_O + 1 * MASS_S, # C26 H42 N O4 S (464.2835)
        }
    },
    'TLCAE': {
        'negative': {
            'TLCA-H2O-H': 26 * MASS_C + 42 * MASS_H + 1 * MASS_N + 4 * MASS_O + 1 * MASS_S, # C26 H42 N O4 S (464.2835)
        },
        'positive': {
            'TLCA-H2O+H': 26 * MASS_C + 44 * MASS_H + 1 * MASS_N + 4 * MASS_O + 1 * MASS_S, # C26 H44 N O4 S (466.2991)
        }
    },
    'KLCAE': {
        'negative': {
            'KLCA-H2O-H': 24 * MASS_C + 35 * MASS_H + 3 * MASS_O,      # C24 H35 O3 (371.2586)
        },
        'positive': {
            'KLCA-H2O+H': 24 * MASS_C + 37 * MASS_H + 3 * MASS_O,      # C24 H37 O3 (373.2743)
        }
    },
    'KDCAE': {
        'negative': {
            'KDCA-H2O-H': 24 * MASS_C + 35 * MASS_H + 4 * MASS_O,      # C24 H35 O4 (387.2535)
        },
        'positive': {
            'KDCA-2H2O+H': 24 * MASS_C + 35 * MASS_H + 3 * MASS_O,     # C24 H35 O3 (371.2586)
        }
    },
}


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_bile_acid_ester(candidate: dict) -> bool:
    rule = candidate.get('rule_context') or {}
    cls = candidate.get('class_key')
    subclass = candidate.get('subclass_key') or rule.get('subclass_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (cls in BAE_CLASSES and (subclass in TARGET_SUBCLASSES or subclass is None)
            and not any(modifications.values()))


def _parse_fa_chain(candidate: dict) -> tuple[int, int] | None:
    """Extract carbon and double bond count of the esterified FA chain."""
    name = candidate.get('name') or candidate.get('formula') or ''
    m = re.search(r'\((?:FA\s*)?(\d+):(\d+)', name)
    if m:
        return int(m.group(1)), int(m.group(2))
    sub = candidate.get('subclass_name') or ''
    m = re.search(r'(\d+):(\d+)', sub)
    if m:
        return int(m.group(1)), int(m.group(2))
    return None


def _calc_theoretical_bae_ions(cls_key: str, c_num: int, u_num: int, polarity: str) -> dict[str, float]:
    """Calculate exact precursor and fragment masses for a specific BAE species."""
    ions = {}
    cores = BAE_CORE_IONS.get(cls_key, {}).get(polarity, {})
    ions.update(cores)

    # Fatty acyl fragments
    if polarity == 'negative':
        # FA-H carboxylate ion: C_n H_{2n-1-2u} O_2 -
        fa_mz = c_num * MASS_C + (2 * c_num - 1 - 2 * u_num) * MASS_H + 2 * MASS_O
        ions['FA-H'] = fa_mz
        # Precursor M-H
        if cls_key == 'DCAE':
            # DCAE is DCA (C24H40O4) + FA(C_n H_{2n-2u} O2) - H2O = C_{24+n} H_{38+2n-2u} O5
            ions['M-H'] = (24 + c_num) * MASS_C + (37 + 2 * c_num - 2 * u_num) * MASS_H + 5 * MASS_O
        elif cls_key == 'LCAE':
            # LCAE is LCA (C24H40O3) + FA(C_n H_{2n-2u} O2) - H2O = C_{24+n} H_{38+2n-2u} O4
            ions['M-H'] = (24 + c_num) * MASS_C + (37 + 2 * c_num - 2 * u_num) * MASS_H + 4 * MASS_O
        elif cls_key == 'GDCAE':
            # GDCAE is GDCA (C26H43NO5) + FA(C_n H_{2n-2u} O2) - H2O = C_{26+n} H_{41+2n-2u} N O6
            ions['M-H'] = (26 + c_num) * MASS_C + (40 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 6 * MASS_O
        elif cls_key == 'GLCAE':
            # GLCAE is GLCA (C26H43NO4) + FA(C_n H_{2n-2u} O2) - H2O = C_{26+n} H_{41+2n-2u} N O5
            ions['M-H'] = (26 + c_num) * MASS_C + (40 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 5 * MASS_O
        elif cls_key == 'TDCAE':
            # TDCAE is TDCA (C26H45NO6S) + FA(C_n H_{2n-2u} O2) - H2O = C_{26+n} H_{43+2n-2u} N O7 S
            ions['M-H'] = (26 + c_num) * MASS_C + (42 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 7 * MASS_O + 1 * MASS_S
        elif cls_key == 'TLCAE':
            # TLCAE is TLCA (C26H45NO5S) + FA(C_n H_{2n-2u} O2) - H2O = C_{26+n} H_{43+2n-2u} N O6 S
            ions['M-H'] = (26 + c_num) * MASS_C + (42 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 6 * MASS_O + 1 * MASS_S
        elif cls_key == 'KLCAE':
            # KLCAE is KLCA (C24H38O4) + FA(C_n H_{2n-2u} O2) - H2O = C_{24+n} H_{36+2n-2u} O5
            ions['M-H'] = (24 + c_num) * MASS_C + (35 + 2 * c_num - 2 * u_num) * MASS_H + 5 * MASS_O
        elif cls_key == 'KDCAE':
            # KDCAE is KDCA (C24H38O5) + FA(C_n H_{2n-2u} O2) - H2O = C_{24+n} H_{36+2n-2u} O6
            ions['M-H'] = (24 + c_num) * MASS_C + (35 + 2 * c_num - 2 * u_num) * MASS_H + 6 * MASS_O
    elif polarity == 'positive':
        # Acylium ion R1-CO: C_n H_{2n-1-2u} O +
        acyl_mz = c_num * MASS_C + (2 * c_num - 1 - 2 * u_num) * MASS_H + MASS_O
        ions['R1-CO'] = acyl_mz
        if cls_key == 'DCAE':
            ions['M+NH4'] = (24 + c_num) * MASS_C + (42 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 5 * MASS_O
            ions['M+H'] = (24 + c_num) * MASS_C + (39 + 2 * c_num - 2 * u_num) * MASS_H + 5 * MASS_O
        elif cls_key == 'LCAE':
            ions['M+NH4'] = (24 + c_num) * MASS_C + (42 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 4 * MASS_O
            ions['M+H'] = (24 + c_num) * MASS_C + (39 + 2 * c_num - 2 * u_num) * MASS_H + 4 * MASS_O
        elif cls_key == 'GDCAE':
            ions['M+NH4'] = (26 + c_num) * MASS_C + (45 + 2 * c_num - 2 * u_num) * MASS_H + 2 * MASS_N + 6 * MASS_O
            ions['M+H'] = (26 + c_num) * MASS_C + (42 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 6 * MASS_O
        elif cls_key == 'GLCAE':
            ions['M+NH4'] = (26 + c_num) * MASS_C + (45 + 2 * c_num - 2 * u_num) * MASS_H + 2 * MASS_N + 5 * MASS_O
            ions['M+H'] = (26 + c_num) * MASS_C + (42 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 5 * MASS_O
        elif cls_key == 'TDCAE':
            ions['M+NH4'] = (26 + c_num) * MASS_C + (47 + 2 * c_num - 2 * u_num) * MASS_H + 2 * MASS_N + 7 * MASS_O + 1 * MASS_S
            ions['M+H'] = (26 + c_num) * MASS_C + (44 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 7 * MASS_O + 1 * MASS_S
        elif cls_key == 'TLCAE':
            ions['M+NH4'] = (26 + c_num) * MASS_C + (47 + 2 * c_num - 2 * u_num) * MASS_H + 2 * MASS_N + 6 * MASS_O + 1 * MASS_S
            ions['M+H'] = (26 + c_num) * MASS_C + (44 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 6 * MASS_O + 1 * MASS_S
        elif cls_key == 'KLCAE':
            ions['M+NH4'] = (24 + c_num) * MASS_C + (40 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 5 * MASS_O
            ions['M+H'] = (24 + c_num) * MASS_C + (37 + 2 * c_num - 2 * u_num) * MASS_H + 5 * MASS_O
        elif cls_key == 'KDCAE':
            ions['M+NH4'] = (24 + c_num) * MASS_C + (40 + 2 * c_num - 2 * u_num) * MASS_H + 1 * MASS_N + 6 * MASS_O
            ions['M+H'] = (24 + c_num) * MASS_C + (37 + 2 * c_num - 2 * u_num) * MASS_H + 6 * MASS_O

    return ions


def _detect_bae_ions(profile: dict, expected_class: str, c_num: int, u_num: int) -> tuple[dict[str, float], float]:
    """Scan spectrum peaks for characteristic bile acid ester fragments."""
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])
    polarity = (profile.get('scope', {}).get('polarity')
                or spectrum.get('polarity')
                or 'negative').lower()

    ion_dict = _calc_theoretical_bae_ions(expected_class, c_num, u_num, polarity)
    matched_ions = {}
    max_int = 0.0

    # Determine resolution tolerance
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


def evaluate_bile_acid_ester_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError('Bile acid ester review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {
            'method_id': METHOD_ID,
            'method_version': METHOD_VERSION,
            'scope': profile.get('scope'),
            'status': 'no_saved_candidates',
            'candidates': [],
            'supported_structure_level': 'unresolved',
            'review_notes': ['No saved candidates provided']
        }

    candidates = profile['candidates']
    spectrum = profile.get('spectrum', {})
    peaks = spectrum.get('peaks', [])

    has_bae_cand = any(_is_bile_acid_ester(c) for c in candidates)
    if not has_bae_cand:
        return {
            'method_id': METHOD_ID,
            'method_version': METHOD_VERSION,
            'scope': profile.get('scope'),
            'status': 'out_of_scope',
            'candidates': candidates,
            'supported_structure_level': 'unresolved',
            'review_notes': ['No bile acid ester candidates in candidate profile']
        }

    # Find the primary BAE class and first parseable FA chain
    bae_candidates = [c for c in candidates if _is_bile_acid_ester(c)]
    primary_cls = bae_candidates[0].get('class_key', 'DCAE')

    # Detect global core ions across all known BAE classes
    polarity = (profile.get('scope', {}).get('polarity')
                or spectrum.get('polarity')
                or 'negative').lower()
    
    known_cores = BAE_CORE_IONS.get(primary_cls, {}).get(polarity, {})
    has_global_core = False
    for p in peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', 0.0)
        for _, core_mz in known_cores.items():
            if abs(mz - core_mz) <= 0.06:
                has_global_core = True
                break

    reviewed_candidates = []
    for c in candidates:
        rev = dict(c)
        is_bae = _is_bile_acid_ester(c)
        cls = c.get('class_key')
        score = float(c.get('score', c.get('total_score', 0.0)) or 0.0)

        if is_bae and cls in BAE_CLASSES:
            fa_chain = _parse_fa_chain(c)
            c_num, u_num = fa_chain if fa_chain else (16, 0)
            c_ions, _ = _detect_bae_ions(profile, cls, c_num, u_num)

            c_prec = ('M-H' in c_ions or 'M+H' in c_ions or 'M+NH4' in c_ions)
            c_core = any(k in c_ions for k in ('DCA-H2O-H', 'DCA-2H2O+H', 'LCA-H2O-H', 'LCA-H2O+H', 'GDCA-H2O-H', 'GDCA-2H2O+H', 'GLCA-H2O-H', 'GLCA-H2O+H', 'TDCA-H2O-H', 'TDCA-2H2O+H', 'TLCA-H2O-H', 'TLCA-H2O+H', 'KLCA-H2O-H', 'KLCA-H2O+H', 'KDCA-H2O-H', 'KDCA-2H2O+H'))
            c_chain = ('FA-H' in c_ions or 'R1-CO' in c_ions)

            evidence_support = []
            if c_prec:
                evidence_support.append('bile_acid_ester_class_rule_consistent')
            if c_core:
                evidence_support.append('bile_acid_ester_core_direct')
            if c_chain:
                evidence_support.append('fatty_acyl_chain_direct')

            bonus = 0.20
            if c_prec:
                bonus += 0.50
            if c_core:
                bonus += 0.45
            if c_chain:
                bonus += 0.40

            target_cls = (profile.get('scope', {}).get('class_key')
                          or profile.get('target_class'))
            if target_cls and cls == target_cls:
                bonus += 0.05

            rev['bae_evidence_support'] = evidence_support
            rev['bae_matched_ions'] = list(c_ions.keys())
            rev['reviewed_score'] = score + bonus
            rev['is_bae_verified'] = (c_core and (c_chain or c_prec) or (c_chain and c_prec))
        else:
            # Competitor non-BAE (e.g. TG, DG, FA, Cer)
            c_name = c.get('name', '')
            has_chain = False
            # Check if competitor is falsely matching
            is_pseudo_competitor = (cls in ('FA', 'TG', 'DG', 'Cer', 'HexCer', 'CL') and has_global_core)
            rev['bae_evidence_support'] = []
            if is_pseudo_competitor:
                rev['reviewed_score'] = score * 0.05
            else:
                rev['reviewed_score'] = score
            rev['is_bae_verified'] = False

        reviewed_candidates.append(rev)

    # Re-rank: prioritize verified BAE candidate
    verified_baes = [c for c in reviewed_candidates if c.get('is_bae_verified')]
    if verified_baes:
        best_bae = max(verified_baes, key=lambda x: x.get('reviewed_score', 0.0))
        others = [c for c in reviewed_candidates if c is not best_bae]
        sorted_candidates = [best_bae] + sorted(others, key=lambda x: -x.get('reviewed_score', 0.0))
    else:
        sorted_candidates = sorted(reviewed_candidates, key=lambda x: -x.get('reviewed_score', 0.0))

    for r, c in enumerate(sorted_candidates, start=1):
        c['reviewed_rank'] = r

    top1 = sorted_candidates[0]
    top1_evidence = top1.get('bae_evidence_support', [])
    top1_has_chain = 'fatty_acyl_chain_direct' in top1_evidence
    top1_has_core = 'bile_acid_ester_core_direct' in top1_evidence

    if top1.get('is_bae_verified') and top1_has_chain and top1_has_core:
        level = 'molecular_species'
    elif top1.get('is_bae_verified') and (top1_has_core or top1_has_chain):
        level = 'sum_composition'
    else:
        level = 'unresolved'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'reviewed',
        'supported_structure_level': level,
        'candidates': sorted_candidates,
        'review_notes': [
            f"Bile acid ester MS2 evaluation completed for {len(candidates)} candidates.",
            f"Primary matched diagnostic ions for top candidate: {top1.get('bae_matched_ions', [])}.",
            f"Top 1 candidate: {top1.get('name')} ({top1.get('class_key')}) at rank 1 with structure level '{level}'."
        ]
    }
