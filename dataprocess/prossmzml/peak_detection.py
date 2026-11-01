"""Direct Python port of MS-DIAL5's chromatographic peak detector.

The implementation mirrors ``PeakPick.cs`` and
``ChromatogramGlobalProperty_temp2.cs``.  It deliberately keeps the same
index conventions as MS-DIAL: a peak range is ``[left, right]`` while the
internal end argument is exclusive.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

from .kernels import (
    linear_weighted_moving_average as _compiled_lwma,
    simple_moving_average as _compiled_sma,
    detect_peaks_compiled as _compiled_detect_peaks,
)


@dataclass(frozen=True)
class DetectedPeak:
    left: int
    top: int
    right: int
    height_left: float
    height_top: float
    height_right: float
    area_above_baseline: float
    area_above_zero: float
    estimated_noise: float
    signal_to_noise: float
    mass: float


def _linear_weighted_moving_average_python(values: Sequence[float], level: int) -> np.ndarray:
    """Reference port of ``Smoothing.LinearWeightedMovingAverage``."""
    source = np.asarray(values, dtype=float)
    n = int(source.size)
    level = int(level)
    normalization = float((level + 1) * (level + 1))
    size = n + level * 2 + 2
    work = np.zeros(size, dtype=float)
    for i in range(size):
        if i < n:
            work[i] += source[i]
        j = i - level - 1
        if 0 <= j < n:
            work[i] -= source[j] * 2.0
        j = i - level * 2 - 2
        if j >= 0:
            # C# intentionally does not check the upper bound here; the
            # allocated tail is exactly large enough for this access.
            work[i] += source[j] if j < n else 0.0
    for i in range(1, size):
        work[i] += work[i - 1]
    for i in range(1, size):
        work[i] += work[i - 1]
    limit = min(level, n)
    for i in range(limit):
        work[i + level] += source[i] * ((level - i + 1) * (level - i) / 2.0)
    for i in range(limit):
        work[n - 1 - i + level] += source[n - 1 - i] * ((level - i + 1) * (level - i) / 2.0)
    return work[level:level + n] / normalization


def _simple_moving_average_python(values: Sequence[float], level: int) -> np.ndarray:
    """Reference port of ``Smoothing.SimpleMovingAverage``."""
    source = np.asarray(values, dtype=float)
    n = int(source.size)
    level = int(level)
    normalization = float(2 * level + 1)
    size = n + level * 2 + 1
    work = np.zeros(size, dtype=float)
    for i in range(n):
        work[i] += source[i]
        work[i + level * 2 + 1] -= source[i]
    for i in range(1, size):
        work[i] += work[i - 1]
    limit = min(level, n)
    for i in range(limit):
        work[i + level] += source[i] * (level - i)
    for i in range(limit):
        work[n - 1 - i + level] += source[n - 1 - i] * (level - i)
    return work[level:level + n] / normalization


def linear_weighted_moving_average(values: Sequence[float], level: int) -> np.ndarray:
    """Apply MS-DIAL's LWMA recurrence, compiled when Numba is available."""
    source = np.asarray(values, dtype=float)
    if int(level) <= 0:
        return _linear_weighted_moving_average_python(source, level)
    compiled = _compiled_lwma(source, int(level))
    if compiled is not None:
        return compiled
    return _linear_weighted_moving_average_python(source, level)


def simple_moving_average(values: Sequence[float], level: int) -> np.ndarray:
    """Apply MS-DIAL's SMA recurrence, compiled when Numba is available."""
    source = np.asarray(values, dtype=float)
    if int(level) <= 0:
        return _simple_moving_average_python(source, level)
    compiled = _compiled_sma(source, int(level))
    if compiled is not None:
        return compiled
    return _simple_moving_average_python(source, level)


def _median(values: list[float]) -> float:
    # BasicMathematics.Median in MS-DIAL returns the upper middle element for
    # an even-sized collection (it does not average the two middle values).
    if not values:
        return 0.0
    ordered = sorted(float(value) for value in values)
    return ordered[len(ordered) // 2]


def _global_properties(signal: np.ndarray) -> tuple[np.ndarray, float, float, float, bool, float, float, float]:
    """Return the exact ChroChro global properties."""
    ss = linear_weighted_moving_average(linear_weighted_moving_average(signal, 1), 1)
    # Chromatogram.GetProperty uses one level-20 LWMA for the baseline;
    # it is not a pair of simple moving averages.  This distinction changes
    # the global noise threshold and therefore which weak EIC peaks survive.
    baseline = linear_weighted_moving_average(signal, 20)
    corrected = np.maximum(0.0, ss - baseline)
    ranges: list[float] = []
    for start in range(0, corrected.size, 50):
        chunk = corrected[start:start + 50]
        if chunk.size:
            lo = float(np.min(chunk))
            hi = float(np.max(chunk))
            if lo < hi:
                ranges.append(hi - lo)
    noise = _median(ranges) * 3.0 if len(ranges) >= 10 else 0.0
    median = _median(signal.tolist()) if signal.size else 0.0
    maximum = float(np.max(signal)) if signal.size else 0.0
    minimum = float(np.min(signal)) if signal.size else 0.0
    high_baseline = median > (maximum + minimum) * 0.5
    return ss, noise, median, maximum, minimum, high_baseline, corrected, baseline


def _differential_coefficients(smoothed: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    first_coeff = (-0.2, -0.1, 0.0, 0.1, 0.2)
    second_coeff = (0.14285714, -0.07142857, -0.1428571, -0.07142857, 0.14285714)
    n = int(smoothed.size)
    first = np.zeros(n, dtype=float)
    second = np.zeros(n, dtype=float)
    max_first = -np.inf
    max_second = -np.inf
    max_amplitude = -np.inf
    half = 2
    for i in range(n):
        if i < half or i >= n - half:
            continue
        first[i] = sum(first_coeff[j] * smoothed[i + j - half] for j in range(5))
        second[i] = sum(second_coeff[j] * smoothed[i + j - half] for j in range(5))
        max_first = max(max_first, abs(first[i]))
        if second[i] < 0:
            max_second = max(max_second, -second[i])
        max_amplitude = max(max_amplitude, abs(smoothed[i] - smoothed[i - 1]))
    # C# starts with Double.MinValue but uses a 0.0001 fallback when no
    # candidate exists.  Keep finite values for very short chromatograms.
    return first, second, max_amplitude, max_first, max_second


def _noise_values(smoothed: np.ndarray, first: np.ndarray, second: np.ndarray,
                  max_amplitude: float, max_first: float, max_second: float) -> tuple[float, float, float]:
    amplitude_threshold = max_amplitude * 0.05
    slope_threshold = max_first * 0.05
    top_threshold = max_second * 0.05
    amplitude: list[float] = []
    slope: list[float] = []
    top: list[float] = []
    for i in range(2, max(2, smoothed.size - 2)):
        diff = abs(smoothed[i + 1] - smoothed[i])
        if diff < amplitude_threshold and diff > 0:
            amplitude.append(float(diff))
        if abs(first[i]) < slope_threshold and abs(first[i]) > 0:
            slope.append(float(abs(first[i])))
        if second[i] < 0 and abs(second[i]) < top_threshold and abs(second[i]) > 0:
            top.append(float(abs(second[i])))
    return (_median(amplitude) if amplitude else 0.0001,
            _median(slope) if slope else 0.0001,
            _median(top) if top else 0.0001)


def _is_peak_top(values: np.ndarray, index: int) -> bool:
    return (index >= 1 and index < values.size - 1
            and values[index - 1] <= values[index]
            and values[index] >= values[index + 1]
            and (values[index - 1] != values[index] or values[index] != values[index + 1]))


def _is_large_peak_top(values: np.ndarray, index: int) -> bool:
    return (index - 2 >= 0 and index + 2 < values.size
            and values[index - 2] <= values[index - 1]
            and _is_peak_top(values, index)
            and values[index + 1] >= values[index + 2])


def _is_broad_peak_top(values: np.ndarray, index: int) -> bool:
    return (_is_peak_top(values, index)
            and ((index - 2 >= 0 and values[index - 2] <= values[index - 1])
                 or (index + 2 < values.size and values[index + 1] >= values[index + 2])))


def _is_bottom(values: np.ndarray, index: int) -> bool:
    return (index - 1 >= 0 and index + 1 < values.size
            and values[index - 1] >= values[index]
            and values[index] <= values[index + 1])


def _is_large_bottom(values: np.ndarray, index: int) -> bool:
    return (index - 2 >= 0 and index + 2 < values.size
            and values[index - 2] >= values[index - 1]
            and _is_bottom(values, index)
            and values[index + 1] <= values[index + 2])


def _is_broad_bottom(values: np.ndarray, index: int) -> bool:
    return (_is_bottom(values, index)
            and ((index - 2 >= 0 and values[index - 2] >= values[index - 1])
                 or (index + 2 < values.size and values[index + 1] <= values[index + 2])))


def _peak_result(signal: np.ndarray, mass_trace: np.ndarray, times: np.ndarray,
                 start: int, end: int, top: int, estimated_noise: float,
                 max_height: float) -> DetectedPeak | None:
    if end - start <= 3:
        return None
    left = float(signal[start])
    right = float(signal[end - 1])
    top_value = float(signal[top])
    # C# checks PeakHeightFromBounds(...).MaxHeight, i.e. top minus the
    # lower of the two boundaries. The minimum-amplitude gate has already
    # handled the stricter acceptance criterion.
    if top_value - min(left, right) < 0:
        return None
    peak_half_diff = float("inf")
    peak_five_diff = float("inf")
    left_half = left_five = -1
    left_shape = -float("inf")
    ideal = 0.0
    nonideal = 0.0
    for j in range(top, start - 1, -1):
        dtop = top_value - left
        dj = float(signal[j]) - left
        diff = abs(dtop / 2.0 - dj)
        if diff < peak_half_diff:
            peak_half_diff, left_half = diff, j
        diff = abs(dtop / 5.0 - dj)
        if diff < peak_five_diff:
            peak_five_diff, left_five = diff, j
        if j == top:
            continue
        denom = (top - j) * np.sqrt(top_value) if top_value > 0 else 0.0
        if denom:
            left_shape = max(left_shape, (top_value - float(signal[j])) / denom)
        diff = float(signal[j + 1]) - float(signal[j])
        if diff >= 0:
            ideal += abs(diff)
        else:
            nonideal += abs(diff)
    peak_half_diff = float("inf")
    peak_five_diff = float("inf")
    right_half = right_five = -1
    right_shape = -float("inf")
    for j in range(top, end):
        dtop = top_value - right
        dj = float(signal[j]) - right
        diff = abs(dtop / 2.0 - dj)
        if diff < peak_half_diff:
            peak_half_diff, right_half = diff, j
        diff = abs(dtop / 5.0 - dj)
        if diff < peak_five_diff:
            peak_five_diff, right_five = diff, j
        if j == top:
            continue
        denom = (j - top) * np.sqrt(top_value) if top_value > 0 else 0.0
        if denom:
            right_shape = max(right_shape, (top_value - float(signal[j])) / denom)
        diff = float(signal[j - 1]) - float(signal[j])
        if diff >= 0:
            ideal += abs(diff)
        else:
            nonideal += abs(diff)
    if left <= right:
        gaussian_normalize = top_value - left
        half_id = left_half
        base_value = abs((top_value - right) / (top_value - left)) if top_value != left else 0.0
    else:
        gaussian_normalize = top_value - right
        half_id = right_half
        base_value = abs((top_value - left) / (top_value - right)) if top_value != right else 0.0
    if left_five < 0 or right_five < 0 or half_id < 0:
        return None
    dt_left = abs(float(times[top]) - float(times[left_five]))
    dt_right = abs(float(times[top]) - float(times[right_five]))
    if dt_left <= dt_right:
        symmetry = dt_left / dt_right if dt_right else 0.0
    else:
        symmetry = dt_right / dt_left if dt_left else 0.0
    hwhm = abs(float(times[half_id]) - float(times[top]))
    sigma = hwhm / np.sqrt(2.0 * np.log(2.0))
    gaussian_area = gaussian_normalize * sigma * np.sqrt(2.0 * np.pi) / 2.0
    real_zero = left_area = right_area = 0.0
    for j in range(start, end - 1):
        real_zero += (float(signal[j]) + float(signal[j + 1])) * abs(float(times[j + 1]) - float(times[j])) / 2.0
        if j == top - 1:
            left_area = real_zero
        elif j == end - 2:
            right_area = real_zero - left_area
    real_baseline = real_zero - (left + right) * abs(float(times[end - 1]) - float(times[start])) / 2.0
    if left <= right:
        left_area -= left * abs(float(times[top]) - float(times[start]))
        right_area -= left * abs(float(times[end - 1]) - float(times[top]))
    else:
        right_baseline = right
        left_area -= right_baseline * abs(float(times[top]) - float(times[start]))
        right_area -= right_baseline * abs(float(times[end - 1]) - float(times[top]))
    left_similarity = left_area / gaussian_area if gaussian_area >= left_area else gaussian_area / left_area if left_area else 0.0
    right_similarity = right_area / gaussian_area if gaussian_area >= right_area else gaussian_area / right_area if right_area else 0.0
    gaussian_similarity = (left_similarity + right_similarity) / 2.0
    ideal_value = (ideal - nonideal) / ideal if ideal else 0.0
    ideal_value = max(0.0, ideal_value)
    pure = (gaussian_similarity + 1.2 * base_value + 0.8 * symmetry + ideal_value) / 4.0
    pure = min(1.0, max(0.0, pure))
    estimated_noise_f32 = float(np.float32(max(1.0, float(estimated_noise))))
    signal_to_noise_f32 = float(np.float32(max_height / max(1.0, estimated_noise_f32)))
    return DetectedPeak(
        left=start, top=top, right=end - 1,
        height_left=float(np.float32(left)),
        height_top=float(np.float32(top_value)),
        height_right=float(np.float32(right)),
        area_above_baseline=float(np.float32(real_baseline * 60.0)),
        area_above_zero=float(np.float32(real_zero * 60.0)),
        estimated_noise=estimated_noise_f32,
        signal_to_noise=signal_to_noise_f32,
        mass=float(mass_trace[top]),
    )


def _detect_peaks_python(signal: Sequence[float], mass_trace: Sequence[float], times: Sequence[float],
                 minimum_datapoints: float, minimum_amplitude: float) -> list[DetectedPeak]:
    """Reference Python port of ``ChroChroChromatogram.DetectPeaks``."""
    values = np.asarray(signal, dtype=float)
    masses = np.asarray(mass_trace, dtype=float)
    x = np.asarray(times, dtype=float)
    if values.size == 0:
        return []
    smoothed, noise, baseline_median, maximum, minimum, high_baseline, _corrected, _baseline = _global_properties(values)
    first, second, max_amp, max_first, max_second = _differential_coefficients(smoothed)
    amp_noise, slope_noise, top_noise = _noise_values(smoothed, first, second, max_amp, max_first, max_second)
    margin = max(int(minimum_datapoints), 2)
    results: list[DetectedPeak] = []
    infinite_check = False
    infinite_id = 0
    i = margin
    n = int(values.size)
    while i < n - margin:
        if not (first[i] > slope_noise * 2.0 and first[i + 1] > slope_noise * 2.0):
            i += 1
            continue
        start = i
        for j in range(6):
            if i - j - 1 < 0 or smoothed[i - j] <= smoothed[i - j - 1]:
                break
            start = i - j - 1
        j = i
        found_top = False
        top_checkpoint = j
        is_break = False
        while j + 2 != n - 1:
            j += 1
            # Keep the original C# operator precedence. The first branch
            # is gated by !foundPeakTop; the second (second-derivative)
            # branch is evaluated independently and may refresh the
            # checkpoint on a broad/flat top.
            if ((not found_top and first[j - 1] > 0 and first[j] < 0)
                    or (first[j - 1] > 0 and first[j + 1] < 0 and second[j] < -top_noise)):
                found_top = True
                top_checkpoint = j
            if not found_top and _is_large_peak_top(smoothed, j):
                found_top = True
                top_checkpoint = j
            if not found_top and minimum_datapoints < 1.5 and _is_broad_peak_top(smoothed, j):
                found_top = True
                top_checkpoint = j
            minimum_from_top = 1.0 if minimum_datapoints <= 3 else minimum_datapoints * 0.5
            if found_top and top_checkpoint + minimum_from_top <= j - 1:
                if first[j] > -slope_noise * 2.0:
                    break
                if (j - 2 >= 0 and j < n
                        # The C# call is IsFlat(j - 1), so its three samples
                        # are j-2, j-1, j. Checking j-1, j, j+1 shifts the
                        # stop condition one scan to the right.
                        and abs(smoothed[j - 2] - smoothed[j - 1]) < amp_noise
                        and abs(smoothed[j - 1] - smoothed[j]) < amp_noise):
                    break
                if _is_large_bottom(smoothed, j):
                    break
                if minimum_datapoints < 1.5 and _is_broad_bottom(smoothed, j):
                    found_top = True
                    top_checkpoint = j
        track = 0
        for k in range(6):
            if j - k - 1 < 0 or smoothed[j - k] <= smoothed[j - k - 1]:
                break
            track += 1
        if track:
            k = j - track
            if infinite_check and k == infinite_id and k > n - 10:
                is_break = True
            else:
                infinite_check = True
                infinite_id = k
            j = k
        else:
            for k in range(6):
                if j + k + 1 >= n or smoothed[j + k] <= smoothed[j + k + 1]:
                    break
                track += 1
            j += track
        if is_break:
            break
        i = max(i, j)
        if j - start + 1 < minimum_datapoints:
            i += 1
            continue
        # Chromatogram.ShrinkPeakRange, including its strict edge tests.
        # Chromatogram.ShrinkPeakRange is called on _chromatogram (the
        # original level-3 EIC), not on the differential detector trace.
        top = start
        top_intensity = -np.inf
        for k in range(start, min(j + 1, n)):
            if top_intensity < values[k]:
                top_intensity = values[k]
                top = k
        new_start = start
        for k in range(top - 20, start - 1, -1):
            if k - 1 < start:
                break
            if values[k - 1] >= values[k]:
                new_start = k
                break
        new_end = j + 1
        for k in range(top + 20, j + 1):
            if k + 1 >= j + 1:
                break
            if values[k] <= values[k + 1]:
                new_end = k + 1
                break
        start, end = new_start, new_end
        if end - start < minimum_datapoints:
            i += 1
            continue
        # ChroChro uses its smoothed chromatogram for differential/edge
        # search, but PeakHeightFromBounds and GetPeakDetectionResult read
        # the original level-3 chromatogram held by _chromatogram.
        min_height = values[top] - max(values[start], values[end - 1])
        max_height = values[top] - min(values[start], values[end - 1])
        # ``IsNoise`` calls Chromatogram.HasBoundaryBelowThreshold on the
        # original level-3 chromatogram. The detector's differential and edge
        # search use the twice-smoothed trace, but the high-baseline guard must
        # use the unsmoothed boundary intensities.
        if (max_height < noise or min_height < minimum_amplitude
                or min_height < amp_noise * 4.0
                or (high_baseline and min(values[start], values[end - 1]) < baseline_median)):
            i += 1
            continue
        peak = _peak_result(values, masses, x, start, end, top, noise / 3.0, max_height)
        if peak is not None and peak.right - peak.left + 1 >= minimum_datapoints:
            results.append(peak)
        i += 1
    return results


def detect_peaks(signal: Sequence[float], mass_trace: Sequence[float], times: Sequence[float],
                 minimum_datapoints: float, minimum_amplitude: float) -> list[DetectedPeak]:
    """Run the source-compatible detector, using the compiled numeric kernel."""
    values = np.asarray(signal, dtype=float)
    masses = np.asarray(mass_trace, dtype=float)
    x = np.asarray(times, dtype=float)
    compiled = _compiled_detect_peaks(values, masses, x, minimum_datapoints, minimum_amplitude)
    if compiled is None:
        return _detect_peaks_python(values, masses, x, minimum_datapoints, minimum_amplitude)
    rows, count = compiled
    return [
        DetectedPeak(
            left=int(rows[i, 0]), top=int(rows[i, 1]), right=int(rows[i, 2]),
            height_left=float(rows[i, 3]), height_top=float(rows[i, 4]),
            height_right=float(rows[i, 5]), area_above_baseline=float(rows[i, 6]),
            area_above_zero=float(rows[i, 7]), estimated_noise=float(rows[i, 8]),
            signal_to_noise=float(rows[i, 9]), mass=float(rows[i, 10]),
        )
        for i in range(count)
    ]


__all__ = ["DetectedPeak", "detect_peaks", "linear_weighted_moving_average", "simple_moving_average"]
