"""Physical and chemical validation routines for Lipid A bisphosphate MS/MS."""
from __future__ import annotations

import math
from typing import Sequence, Tuple, Dict, Any, List

METAPHOSPHATE_MZ = 78.9585
ORTHOPHOSPHATE_MZ = 96.9691
PYROPHOSPHATE_CLUSTER_MZ = 158.9248
PYROPHOSPHATE_MZ = 176.9354
CARDIOLIPIN_GLYCEROPHOSPHATE_MZ = 152.9952


def peak_matches(observed_mz: float, target_mz: float, tolerance_da: float = 0.015) -> bool:
    """Check if observed m/z matches target m/z within absolute Dalton tolerance."""
    return abs(observed_mz - target_mz) <= tolerance_da


def find_matching_peak(peaks: Sequence[Any], target_mz: float, tolerance_da: float = 0.015) -> Dict[str, Any] | None:
    """Find peak matching target m/z within tolerance."""
    best = None
    best_diff = float("inf")
    for p in peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, "mz", None)
        intensity = p[1] if isinstance(p, (list, tuple)) else getattr(p, "intensity", 1.0)
        if mz is None:
            continue
        diff = abs(mz - target_mz)
        if diff <= tolerance_da and diff < best_diff:
            best_diff = diff
            best = {"mz": mz, "intensity": intensity, "diff_da": diff}
    return best


def check_phosphate_core(peaks: Sequence[Any], tolerance_da: float = 0.015) -> Dict[str, Any]:
    """Verify presence of core phosphate anions (PO3- 78.96, H2PO4- 96.97, P2O6H3- 158.92, H4P2O7- 176.94)."""
    p_po3 = find_matching_peak(peaks, METAPHOSPHATE_MZ, tolerance_da)
    p_h2po4 = find_matching_peak(peaks, ORTHOPHOSPHATE_MZ, tolerance_da)
    p_p2o6h3 = find_matching_peak(peaks, PYROPHOSPHATE_CLUSTER_MZ, 0.02)
    p_h4p2o7 = find_matching_peak(peaks, PYROPHOSPHATE_MZ, 0.02)
    has_phosphate = (p_po3 is not None) or (p_h2po4 is not None) or (p_p2o6h3 is not None) or (p_h4p2o7 is not None)
    return {
        "has_phosphate": has_phosphate,
        "has_po3": p_po3 is not None,
        "has_h2po4": p_h2po4 is not None,
        "has_p2o6h3": p_p2o6h3 is not None,
        "has_h4p2o7": p_h4p2o7 is not None,
        "po3_peak": p_po3,
        "h2po4_peak": p_h2po4,
        "p2o6h3_peak": p_p2o6h3,
        "h4p2o7_peak": p_h4p2o7,
    }


def check_cardiolipin_interference(peaks: Sequence[Any], tolerance_da: float = 0.015) -> Dict[str, Any]:
    """Check for distinctive cardiolipin fragments (e.g. cyclic glycerophosphate m/z 152.995)."""
    cl_peak = find_matching_peak(peaks, CARDIOLIPIN_GLYCEROPHOSPHATE_MZ, tolerance_da)
    return {
        "suspected_cardiolipin": cl_peak is not None,
        "cardiolipin_marker_peak": cl_peak,
    }


def calculate_fatty_acyl_mz(carbon_count: int, db_count: int, hydroxy_count: int = 0) -> float:
    """Calculate exact [R-H]- carboxylate anion m/z for fatty acid C{c}:d(OH)_{h}."""
    # Free fatty acid formula: C_n H_{2n - 2d} O_{2 + h}
    # Carboxylate [M - H]-: C_n H_{2n - 2d - 1} O_{2 + h}
    # Atomic masses: C=12.0, H=1.007825032, O=15.99491462
    c = carbon_count
    h = 2 * carbon_count - 2 * db_count - 1
    o = 2 + hydroxy_count
    mz = c * 12.0 + h * 1.007825032 + o * 15.99491462
    return mz
