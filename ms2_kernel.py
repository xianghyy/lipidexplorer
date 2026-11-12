#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ms2_kernel.py
Numba JIT compiled kernel for MS2 peak tolerance matching and indexing.
Bit-for-bit mathematically identical to NumPy vector implementation.
"""
from __future__ import annotations
import numpy as np

try:
    from numba import njit
    _NUMBA_AVAILABLE = True
except Exception:
    njit = None
    _NUMBA_AVAILABLE = False


def _py_nearest_peaks(
    theory: np.ndarray,
    unique_observed: np.ndarray,
    unique_original: np.ndarray,
    observed: np.ndarray,
    tolerance_ppm: float,
    guard: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    N = len(theory)
    M = len(unique_observed)
    result = np.empty(N, dtype=np.int32)
    ambiguous = np.zeros(N, dtype=np.bool_)

    if M == 0:
        result.fill(-1)
        return result, ambiguous

    ppm_factor = tolerance_ppm * 1e-6

    for i in range(N):
        t = theory[i]
        if t <= 0.0:
            result[i] = -1
            continue

        g = guard[i]
        # Binary search (left bound)
        low = 0
        high = M
        while low < high:
            mid = (low + high) // 2
            if unique_observed[mid] < t:
                low = mid + 1
            else:
                high = mid
        pos = low

        left = pos - 1 if pos > 0 else 0
        right = pos if pos < M else M - 1

        left_val = unique_observed[left]
        right_val = unique_observed[right]
        left_dist = abs(left_val - t)
        right_dist = abs(right_val - t)

        take_right = False
        if right_dist < left_dist:
            take_right = True
        elif right_dist == left_dist:
            if unique_original[right] < unique_original[left]:
                take_right = True

        chosen = right if take_right else left
        orig_idx = unique_original[chosen]
        obs_val = observed[orig_idx]
        dist = abs(obs_val - t)
        tol_da = t * ppm_factor

        if dist <= tol_da:
            result[i] = orig_idx
        else:
            result[i] = -1

        # Ambiguity check
        both_sides = (pos > 0) and (pos < M)
        near_mid = both_sides and (abs(left_dist - right_dist) <= (2.0 * g))
        near_tol = abs(dist - tol_da) <= g
        ambiguous[i] = near_mid or near_tol

    return result, ambiguous


if _NUMBA_AVAILABLE:
    numba_nearest_peaks = njit(fastmath=False, nogil=True, cache=True)(_py_nearest_peaks)
else:
    numba_nearest_peaks = _py_nearest_peaks


def precompute_peaks_tuple(peaks) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Precompute sorted unique arrays once per spectrum or batch."""
    if not peaks:
        empty_f = np.empty(0, dtype=np.float64)
        empty_i = np.empty(0, dtype=np.int64)
        return empty_f, empty_i, empty_f

    observed = np.asarray([float(getattr(p, "mz", p[0] if isinstance(p, (tuple, list)) else p)) for p in peaks], dtype=np.float64)
    original = np.arange(len(observed), dtype=np.int64)
    order = np.lexsort((original, observed))
    sorted_observed = observed[order]
    unique_observed, starts = np.unique(sorted_observed, return_index=True)
    unique_original = np.minimum.reduceat(order, starts)
    return unique_observed, unique_original, observed


def _py_group_layouts(layout: np.ndarray, molecular_layout: np.ndarray):
    N = layout.shape[0]
    P = layout.shape[1]
    group_ids = np.empty(N, dtype=np.int32)
    table_size = 16384
    hash_table = np.full(table_size, -1, dtype=np.int32)
    rep_list = []
    FNV_OFFSET = np.uint64(14695981039346656037)
    FNV_PRIME = np.uint64(1099511628211)
    mask = table_size - 1

    for i in range(N):
        h = FNV_OFFSET
        for j in range(P):
            val = layout[i, j]
            m_val = 1 if molecular_layout[i, j] else 0
            combined = np.uint64((np.uint32(val) << np.uint32(1)) | np.uint32(m_val))
            h = (h ^ combined) * FNV_PRIME
        slot = int(h) & mask
        while True:
            entry = hash_table[slot]
            if entry == -1:
                new_rep_idx = len(rep_list)
                rep_list.append(i)
                hash_table[slot] = new_rep_idx
                group_ids[i] = new_rep_idx
                break
            else:
                cand_rep_row = rep_list[entry]
                is_equal = True
                for j in range(P):
                    if layout[i, j] != layout[cand_rep_row, j] or molecular_layout[i, j] != molecular_layout[cand_rep_row, j]:
                        is_equal = False
                        break
                if is_equal:
                    group_ids[i] = entry
                    break
                else:
                    slot = (slot + 1) & mask

    rep_indices = np.array(rep_list, dtype=np.int32)
    return rep_indices, group_ids


if _NUMBA_AVAILABLE:
    numba_group_layouts = njit(fastmath=False, nogil=True, cache=True)(_py_group_layouts)
else:
    numba_group_layouts = _py_group_layouts


# Warm-up JIT compilation on import
if _NUMBA_AVAILABLE:
    _d_th = np.array([100.0, 200.0], dtype=np.float64)
    _d_uobs = np.array([100.01, 200.02], dtype=np.float64)
    _d_uorig = np.array([0, 1], dtype=np.int64)
    _d_obs = np.array([100.01, 200.02], dtype=np.float64)
    _d_g = np.array([1e-6, 1e-6], dtype=np.float64)
    numba_nearest_peaks(_d_th, _d_uobs, _d_uorig, _d_obs, 20.0, _d_g)

    _d_lay = np.zeros((4, 2), dtype=np.int32)
    _d_mlay = np.zeros((4, 2), dtype=np.bool_)
    numba_group_layouts(_d_lay, _d_mlay)


