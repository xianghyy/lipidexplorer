"""Ordered gap-filling peak selection and integration from MS-DIAL."""
from __future__ import annotations
import numpy as np
from ..prossmzml.kernels import compile_scalar

@compile_scalar
def _is_broad_peak_top(values: np.ndarray, index: int) -> bool:
    """Port ``LcmsGapFiller.GetNearestPeak``/``Chromatogram.IsBroadPeakTop``.

    LC-MS gap filling uses the Chromatogram helper, whose outer-neighbour
    condition is inclusive.  This is different from the generic base
    ``GapFiller.GetPeakTopCandidates`` predicates used by GC-MS.
    """
    if index < 1 or index >= values.size - 1:
        return False
    return (
        values[index - 1] <= values[index]
        and values[index] >= values[index + 1]
        and ((index - 2 >= 0 and values[index - 2] <= values[index - 1])
             or (index + 2 < values.size and values[index + 1] >= values[index + 2]))
    )


@compile_scalar
def _search_left_edge(values: np.ndarray, start: int, limit: int, hard: bool) -> int:
    index = max(0, min(int(start), values.size - 1))
    limit = max(0, min(int(limit), index))
    while index > limit:
        # SearchLeftEdge uses `>`; SearchLeftEdgeHard uses `>=`.
        if (values[index - 1] >= values[index]) if hard else (values[index - 1] > values[index]):
            break
        index -= 1
    return index


@compile_scalar
def _search_right_edge(values: np.ndarray, start: int, limit: int, hard: bool) -> int:
    index = max(0, min(int(start), values.size - 1))
    limit = max(index, min(int(limit), values.size - 1))
    while index < limit:
        # SearchRightEdge uses `<`; SearchRightEdgeHard uses `<=`.
        if (values[index] <= values[index + 1]) if hard else (values[index] < values[index + 1]):
            break
        index += 1
    return index


@compile_scalar
def _nearest_gap_peak(
    rts: np.ndarray,
    values: np.ndarray,
    center: float,
    rt_tolerance: float,
    force_insert: bool,
) -> tuple[int, int, int] | None:
    """Exact port of ``LcmsGapFiller.GetNearestPeak``."""
    if values.size == 0:
        return None
    candidates: list[int] = []
    # LcmsGapFiller only evaluates broad-top candidates inside the RT
    # tolerance, but its force-insert fallback calls SearchNearestPoint over
    # the complete chromatogram. Keep those two searches separate.
    min_id = int(np.argmin(np.abs(rts - center)))
    for index in range(values.size):
        if index - 2 < 0 or index + 2 >= values.size:
            continue
        if float(rts[index]) < center - rt_tolerance:
            continue
        if center + rt_tolerance < float(rts[index]):
            break
        if _is_broad_peak_top(values, index):
            candidates.append(index)
    if min_id < 0:
        min_id = values.size // 2

    if not candidates:
        if not force_insert:
            return None
        top = min_id
        left = max(top - 1, 0)
        right = min(top + 1, values.size - 1)
        left_limit = max(top - 5, 0)
        right_limit = min(top + 5, values.size - 1)
        left = _search_left_edge(values, left, left_limit, False)
        right = _search_right_edge(values, right, right_limit, False)
        return top, left, right

    top = candidates[0]
    for candidate in candidates[1:]:
        if abs(float(rts[candidate]) - center) < abs(float(rts[top]) - center):
            top = candidate
    left = _search_left_edge(values, max(top - 2, 0), 0, True)
    right = _search_right_edge(values, min(top + 2, values.size - 1), values.size - 1, True)
    if not force_insert and (top - left < 2 or right - top < 2):
        return None
    for index in range(left + 1, right):
        if ((values[index - 1] <= values[index] and values[index] > values[index + 1])
                or (values[index - 1] < values[index] and values[index] >= values[index + 1])):
            if values[top] < values[index]:
                top = index
    return top, left, right


@compile_scalar
def integrate_gap(rts, smoothed, left, right):
    area = 0.0
    for scan_id in range(left, right):
        area += (float(smoothed[scan_id]) + float(smoothed[scan_id + 1])) * abs(
            float(rts[scan_id]) - float(rts[scan_id + 1])
        ) / 2.0
    area_above_zero = area * 60.0
    baseline = (
        (float(smoothed[left]) + float(smoothed[right]))
        * abs(float(rts[left]) - float(rts[right])) / 2.0 * 60.0
    )
    return area_above_zero - baseline
