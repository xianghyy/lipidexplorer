"""Compiled MSP scalar loops with unchanged bin boundaries and summation order."""
from __future__ import annotations
import math
import numpy as np
from ..prossmzml.kernels import compile_scalar, NUMBA_AVAILABLE

@compile_scalar
def _sum_bin(peaks: tuple[tuple[float, float], ...], pointer: int, focus: float, tolerance: float) -> tuple[float, int]:
    total = 0.0
    index = pointer
    while index < len(peaks):
        mass, intensity = peaks[index]
        if mass < focus - tolerance:
            index += 1
        elif mass < focus + tolerance:
            total += intensity
            index += 1
        else:
            return total, index
    # The C# loop leaves the remainder pointer unchanged when it reaches the
    # end of the list; callers rely on its last valid index for loop stepping.
    return total, pointer


@compile_scalar
def _weighted_dot(query, reference, tolerance, mass_begin, mass_end) -> float:
    if len(query) == 0 or len(reference) == 0:
        return -1.0
    minimum = max(min(query[0][0], reference[0][0]), mass_begin)
    # MS-DIAL's weighted-dot implementation scans through the union of both
    # spectra. The upper bound is ``Math.Max(last query, last reference)``
    # (then clipped by ``massEnd``), unlike the reverse and matched-peak
    # routines which are reference bounded. Keep the outer ``min`` only as
    # the massEnd clip; it must not become ``min(last_query, last_reference)``.
    maximum = min(max(query[-1][0], reference[-1][0]), mass_end)
    focus = minimum
    pm = pr = 0
    measured: list[list[float]] = []
    library: list[list[float]] = []
    base_m = base_r = -math.inf
    while focus <= maximum:
        sum_m, pm = _sum_bin(query, pm, focus, tolerance)
        sum_r, pr = _sum_bin(reference, pr, focus, tolerance)
        measured.append([focus, sum_m]); library.append([focus, sum_r])
        base_m = max(base_m, sum_m); base_r = max(base_r, sum_r)
        if focus + tolerance > max(query[-1][0], reference[-1][0]):
            break
        if focus + tolerance > reference[pr][0] and focus + tolerance <= query[pm][0]:
            focus = query[pm][0]
        elif focus + tolerance <= reference[pr][0] and focus + tolerance > query[pm][0]:
            focus = reference[pr][0]
        else:
            focus = min(query[pm][0], reference[pr][0])
    if base_m == 0.0 or base_r == 0.0:
        return 0.0
    sum_m = sum_r = 0.0
    e_count = l_count = 0
    for i in range(len(measured)):
        measured[i][1] /= base_m; library[i][1] /= base_r
        sum_m += measured[i][1]; sum_r += library[i][1]
        e_count += measured[i][1] > 0.1; l_count += library[i][1] > 0.1
    penalty = {1: 0.75, 2: 0.88, 3: 0.94, 4: 0.97}.get(l_count, 1.0)
    scalar_m = scalar_r = covariance = 0.0
    for (mz, intensity_m), (_, intensity_r) in zip(measured, library):
        if intensity_m < 0.01:
            continue
        scalar_m += intensity_m * mz
        scalar_r += intensity_r * mz
        covariance += math.sqrt(intensity_m * intensity_r) * mz
    if scalar_m == 0.0 or scalar_r == 0.0:
        return 0.0
    return math.pow(covariance, 2) / scalar_m / scalar_r * penalty


@compile_scalar
def _simple_dot(query, reference, tolerance, mass_begin, mass_end) -> float:
    if len(query) == 0 or len(reference) == 0:
        return -1.0
    pm = pr = 0
    # MS-DIAL initializes focusedMz before applying massBegin to minMz. The
    # first bins below massBegin are therefore still traversed, although the
    # final score is later limited by the requested mass range.
    focus = min(query[0][0], reference[0][0])
    maximum = min(max(query[-1][0], reference[-1][0]), mass_end)
    measured: list[list[float]] = []; library: list[list[float]] = []
    base_m = base_r = -math.inf
    while focus <= maximum:
        sum_m, pm = _sum_bin_incrementing(query, pm, focus, tolerance)
        sum_r, pr = _sum_bin_incrementing(reference, pr, focus, tolerance)
        measured.append([focus, sum_m]); library.append([focus, sum_r])
        base_m = max(base_m, sum_m); base_r = max(base_r, sum_r)
        if focus + tolerance > max(query[-1][0], reference[-1][0]):
            break
        if pm >= len(query) or pr >= len(reference):
            focus = query[pm][0] if pr >= len(reference) else reference[pr][0]
            continue
        if focus + tolerance > reference[pr][0] and focus + tolerance <= query[pm][0]:
            focus = query[pm][0]
        elif focus + tolerance <= reference[pr][0] and focus + tolerance > query[pm][0]:
            focus = reference[pr][0]
        else:
            focus = min(query[pm][0], reference[pr][0])
    if base_m == 0.0 or base_r == 0.0:
        return 0.0
    scalar_m = scalar_r = covariance = 0.0
    for (mz, intensity_m), (_, intensity_r) in zip(measured, library):
        intensity_m = intensity_m / base_m * 999.0
        intensity_r = intensity_r / base_r * 999.0
        scalar_m += intensity_m; scalar_r += intensity_r
        covariance += math.sqrt(intensity_m * intensity_r)
    if scalar_m == 0.0 or scalar_r == 0.0:
        return 0.0
    return math.pow(covariance, 2) / scalar_m / scalar_r


@compile_scalar
def _sum_bin_incrementing(peaks, pointer, focus, tolerance):
    total = 0.0
    while pointer < len(peaks):
        mass, intensity = peaks[pointer]
        if mass < focus - tolerance:
            pointer += 1
        elif mass < focus + tolerance:
            total += intensity
            pointer += 1
        else:
            break
    return total, pointer


@compile_scalar
def _reverse_dot(query, reference, tolerance, mass_begin, mass_end) -> float:
    if len(query) == 0 or len(reference) == 0:
        return -1.0
    minimum = max(reference[0][0], mass_begin)
    maximum = min(reference[-1][0], mass_end)
    focus = minimum
    pm = pr = 0
    measured: list[list[float]] = []; library: list[list[float]] = []
    base_m = base_r = -math.inf
    while focus <= maximum:
        sum_r, pr = _sum_bin(reference, pr, focus, tolerance)
        sum_m, pm = _sum_bin(query, pm, focus, tolerance)
        measured.append([focus, sum_m]); library.append([focus, sum_r])
        base_m = max(base_m, sum_m); base_r = max(base_r, sum_r)
        if focus + tolerance > reference[-1][0]:
            break
        focus = reference[pr][0]
    if base_m == 0.0 or base_r == 0.0:
        return 0.0
    for i in range(len(measured)):
        measured[i][1] /= base_m; library[i][1] /= base_r
    l_count = 0
    for item in library:
        l_count += item[1] > 0.1
    penalty = {1: 0.75, 2: 0.88, 3: 0.94, 4: 0.97}.get(l_count, 1.0)
    scalar_m = scalar_r = covariance = 0.0
    for (mz, intensity_m), (_, intensity_r) in zip(measured, library):
        if intensity_r < 0.01:
            continue
        scalar_m += intensity_m * mz
        scalar_r += intensity_r * mz
        covariance += math.sqrt(intensity_m * intensity_r) * mz
    if scalar_m == 0.0 or scalar_r == 0.0:
        return 0.0
    return math.pow(covariance, 2) / scalar_m / scalar_r * penalty


@compile_scalar
def _matched_peaks(query, reference, tolerance, mass_begin, mass_end) -> tuple[float, float]:
    if len(query) == 0 or len(reference) == 0:
        return -1.0, -1.0
    minimum = max(reference[0][0], mass_begin)
    maximum = min(reference[-1][0], mass_end)
    focus = minimum
    pm = pr = 0
    max_library_intensity = reference[0][1]
    for row in reference:
        max_library_intensity = max(max_library_intensity, row[1])
    matched = library_count = 0
    while focus <= maximum:
        sum_r, pr = _sum_bin(reference, pr, focus, tolerance)
        if sum_r >= 0.01 * max_library_intensity:
            library_count += 1
        sum_m, pm = _sum_bin(query, pm, focus, tolerance)
        if sum_m > 0.0 and sum_r >= 0.01 * max_library_intensity:
            matched += 1
        if focus + tolerance > reference[-1][0]:
            break
        focus = reference[pr][0]
    if library_count == 0:
        return 0.0, 0.0
    return matched / library_count, float(matched)



@compile_scalar
def spectrum_scores(query, reference, tolerance, mass_begin, mass_end):
    weighted = _weighted_dot(query, reference, tolerance, mass_begin, mass_end)
    simple = _simple_dot(query, reference, tolerance, mass_begin, mass_end)
    reverse = _reverse_dot(query, reference, tolerance, mass_begin, mass_end)
    percentage, count = _matched_peaks(query, reference, tolerance, mass_begin, mass_end)
    return weighted, simple, reverse, percentage, count
