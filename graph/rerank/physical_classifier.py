"""Physical Mass Spectrometry Evidence Classifier for Candidate Reranking.

Implements lipid MS/MS fragmentation evidence identification:
- Headgroup reporter ions (e.g., PC 184.07, PE 140.01, PI 241.01)
- Headgroup and class-specific neutral losses (e.g., PE 141.02, PS 87.03/185.01, PC 60.02)
- Acyl chain-specific ions (carboxylate anions [RCOO]- in negative mode, acylium/MG in positive mode)
- Precursor-derived ions
- Evidence completeness scoring (Headgroup, Neutral Loss, Chain Coverage, Base Peak Explained)
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Set, Tuple

import torch
from torch import Tensor

# Precompiled mass spectrometry constants
MASS_H = 1.007825032
MASS_C = 12.000000000
MASS_O = 15.994914620
MASS_N = 14.003074004
MASS_P = 30.973761630

try:
    from LipidExplorer.physical_evidence_core import (
        CLASS_DIAGNOSTICS,
        calc_carboxylate_mz,
        calc_acylium_mz,
        calc_mg_product_ion_mz,
        parse_chain_string as parse_chain_info,
        extract_candidate_chains,
    )
except ImportError:
    try:
        from physical_evidence_core import (
            CLASS_DIAGNOSTICS,
            calc_carboxylate_mz,
            calc_acylium_mz,
            calc_mg_product_ion_mz,
            parse_chain_string as parse_chain_info,
            extract_candidate_chains,
        )
    except ImportError:
        CLASS_DIAGNOSTICS = {}
        calc_carboxylate_mz = lambda c, db: (c * 12.0 + (2 * c - 2 * db) * 1.007825 + 2 * 15.994915) - 1.007825
        calc_acylium_mz = lambda c, db: (c * 12.0 + (2 * c - 2 * db - 1) * 1.007825 + 15.994915)
        calc_mg_product_ion_mz = lambda c, db: (c * 12.0 + (2 * c - 2 * db) * 1.007825 + 2 * 15.994915) + 57.034039
        parse_chain_info = lambda s: ('', 0, 0)
        extract_candidate_chains = lambda c: []


def classify_peak_semantics(
    mz: float,
    prec_mz: float,
    pol: int,
    class_key: str,
    adduct: str,
    chains_parsed: List[Tuple[str, int, int]],
    tol_da: float = 0.015,
    tol_ppm: float = 25.0,
) -> Tuple[List[float], int, float]:
    """Classify an experimental matched peak into a 12-dim fragment chemical vector.
    
    Features:
    0: is_chain_diagnostic
    1: is_neutral_loss
    2: is_headgroup
    3: is_precursor_derived
    4: has_parent
    5: is_level3
    6: norm_chains
    7: cat_c0 (Headgroup)
    8: cat_c1 (Chain)
    9: cat_c2 (Backbone)
    10: cat_c01 (Composite)
    11: cat_other
    """
    is_neg = (pol < 0)
    mode = "neg" if is_neg else "pos"
    diag_list = CLASS_DIAGNOSTICS.get(class_key, {}).get(mode, [])

    is_hg = 0.0
    is_nl = 0.0
    is_chain = 0.0
    is_prec = 0.0
    is_bb = 0.0
    matched_chain_idx = -1
    theo_matched = 0.0

    # 1. Check headgroup diagnostic ions and characteristic neutral losses
    for d in diag_list:
        role = d.get("role", "")
        if "mz" in d:
            t_mz = float(d["mz"])
            diff = abs(mz - t_mz)
            ppm = diff / t_mz * 1e6
            if diff <= tol_da or ppm <= tol_ppm:
                if role.startswith("headgroup"):
                    is_hg = 1.0
                elif role == "backbone":
                    is_bb = 1.0
                theo_matched = t_mz
                break
        elif "nl_mass" in d:
            theo_mz = prec_mz - float(d["nl_mass"])
            if theo_mz > 0:
                diff = abs(mz - theo_mz)
                ppm = diff / max(theo_mz, 1.0) * 1e6
                if diff <= tol_da or ppm <= tol_ppm:
                    is_nl = 1.0
                    if role.startswith("headgroup"):
                        is_hg = 1.0
                    theo_matched = theo_mz
                    break

    # 2. Check fatty acyl chains
    for ci, (pfx, c, db) in enumerate(chains_parsed):
        if c == 0:
            continue
        if is_neg:
            theo_c = calc_carboxylate_mz(c, db)
            diff = abs(mz - theo_c)
            ppm = diff / theo_c * 1e6
            if diff <= tol_da or ppm <= tol_ppm:
                is_chain = 1.0
                matched_chain_idx = ci
                theo_matched = theo_c
                break
        else:
            theo_mg = calc_mg_product_ion_mz(c, db)
            theo_acyl = calc_acylium_mz(c, db)
            diff_mg = abs(mz - theo_mg)
            diff_ac = abs(mz - theo_acyl)
            if diff_mg <= tol_da or (diff_mg / theo_mg * 1e6) <= tol_ppm:
                is_chain = 1.0
                matched_chain_idx = ci
                theo_matched = theo_mg
                break
            elif diff_ac <= tol_da or (diff_ac / theo_acyl * 1e6) <= tol_ppm:
                is_chain = 1.0
                matched_chain_idx = ci
                theo_matched = theo_acyl
                break

    # 3. Precursor derived
    diff_prec = abs(mz - prec_mz)
    if diff_prec <= tol_da or (prec_mz > 0 and (diff_prec / prec_mz * 1e6) <= tol_ppm):
        is_prec = 1.0
        if theo_matched == 0.0:
            theo_matched = prec_mz

    # Assign category flags
    cat_c0 = 1.0 if is_hg else 0.0
    cat_c1 = 1.0 if is_chain else 0.0
    cat_c2 = 1.0 if is_bb else 0.0
    cat_c01 = 1.0 if (is_nl and is_chain) else 0.0
    cat_other = 1.0 if (cat_c0 == 0.0 and cat_c1 == 0.0 and cat_c2 == 0.0 and cat_c01 == 0.0) else 0.0

    # Authentic continuous chain normalization and evidence flags
    n_chains_tot = max(1, len(chains_parsed))
    norm_chains = ((matched_chain_idx + 1.0) / float(n_chains_tot)) if is_chain and matched_chain_idx >= 0 else 0.0
    has_parent = 1.0 if (is_prec > 0.5 or is_nl > 0.5) else 0.0
    is_level3 = 1.0 if is_chain > 0.5 else 0.0

    feat = [
        is_chain,
        is_nl,
        is_hg,
        is_prec,
        has_parent,
        is_level3,
        norm_chains,
        cat_c0,
        cat_c1,
        cat_c2,
        cat_c01,
        cat_other,
    ]
    return feat, matched_chain_idx, theo_matched


def compute_candidate_evidence_vector(
    cand_frag_feats: List[List[float]],
    cand_matched_chains: Set[int],
    total_chains: int,
    matched_peak_indices: List[int],
    base_peak_index: int,
    explained_intensity: float,
    total_spectrum_intensity: float,
) -> List[float]:
    """Compute 6-dimensional physical evidence completeness vector for a candidate.
    
    Dimensions:
    0: has_headgroup (1.0 if matched headgroup reporter or headgroup NL, else 0.0)
    1: has_neutral_loss (1.0 if matched neutral loss, else 0.0)
    2: chain_coverage (observed chains / total chains, clamped [0, 1])
    3: has_base_peak (1.0 if candidate explains the spectrum's base peak)
    4: tic_ratio (explained intensity / total spectrum intensity, clamped [0, 1])
    5: joint_gate (has_headgroup * chain_coverage, requires both for 1.0)
    """
    if not cand_frag_feats or not matched_peak_indices:
        return [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

    has_hg = 1.0 if any(f[2] > 0.5 or f[7] > 0.5 for f in cand_frag_feats) else 0.0
    has_nl = 1.0 if any(f[1] > 0.5 for f in cand_frag_feats) else 0.0

    n_chains = max(1, total_chains)
    chain_coverage = min(1.0, len(cand_matched_chains) / float(n_chains))

    has_base = 1.0 if (base_peak_index in matched_peak_indices) else 0.0
    tic_ratio = min(1.0, max(0.0, explained_intensity / max(total_spectrum_intensity, 1e-6)))

    joint_gate = min(1.0, has_hg * chain_coverage)

    return [has_hg, has_nl, chain_coverage, has_base, tic_ratio, joint_gate]
