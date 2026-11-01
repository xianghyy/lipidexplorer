"""MS-DIAL scalar quantitation loops; compilation preserves operation order."""
from __future__ import annotations
import numpy as np
from .kernels import compile_scalar


@compile_scalar
def recalculate_peak(rts, smoothed, original_left, original_rt, original_right,
                     original_noise, minimum_datapoints, min_datapoint, minimum_amplitude):
    peak_width = max(0.0, original_right - original_left)
    # Closest point to the detector's original top. The C# loop stops at
    # Count - 1 (the final point is intentionally excluded) and updates
    # only on a strict improvement. Reproduce that indexed loop exactly.
    min_rt_id = 0
    min_rt_value = np.inf
    for i in range(max(0, len(smoothed) - 1)):
        diff = abs(float(rts[i]) - float(original_rt))
        if diff < min_rt_value:
            min_rt_value = diff
            min_rt_id = i
    max_id = -1
    max_int = -np.inf
    for i in range(max(1, min_rt_id - 2), min(len(smoothed) - 1, min_rt_id + 3)):
        if smoothed[i] > max_int and smoothed[i - 1] <= smoothed[i] and smoothed[i] >= smoothed[i + 1]:
            max_int = float(smoothed[i])
            max_id = i
    if max_id < 0:
        max_id = min_rt_id
        max_int = float(smoothed[max_id])
    top_rt = float(rts[max_id])

    min_left_int = float(smoothed[max_id])
    min_left_id = -1
    for i in range(max_id - min_datapoint, -1, -1):
        if i < max_id and min_left_int < smoothed[i]:
            break
        if top_rt - peak_width > rts[i]:
            break
        if min_left_int >= smoothed[i]:
            min_left_int = float(smoothed[i])
            min_left_id = i
    if min_left_id < 0:
        min_left_id = max_id - min_datapoint
        if min_left_id < 0:
            min_left_id = 0
        min_left_rt_diff = np.inf
        for i in range(max_id, -1, -1):
            diff = abs(float(rts[i]) - float(original_left))
            if diff < min_left_rt_diff:
                min_left_rt_diff = diff
                min_left_id = i

    min_right_int = float(smoothed[max_id])
    min_right_id = -1
    for i in range(max_id + min_datapoint, len(smoothed) - 1):
        if i > max_id and min_right_int < smoothed[i]:
            break
        if top_rt + peak_width < rts[i]:
            break
        if min_right_int >= smoothed[i]:
            min_right_int = float(smoothed[i])
            min_right_id = i
    if min_right_id < 0:
        min_right_id = max_id + min_datapoint
        if min_right_id > len(smoothed) - 1:
            min_right_id = len(smoothed) - 1
        min_right_rt_diff = np.inf
        for i in range(max_id, len(smoothed)):
            diff = abs(float(rts[i]) - float(original_right))
            if diff < min_right_rt_diff:
                min_right_rt_diff = diff
                min_right_id = i

    if max(smoothed[min_left_id], smoothed[min_right_id]) >= smoothed[max_id]:
        return None
    if smoothed[max_id] - min(smoothed[min_left_id], smoothed[min_right_id]) < minimum_amplitude:
        return None
    if min_right_id - min_left_id + 1 < minimum_datapoints:
        return None

    left = min_left_id
    right = min_right_id
    # MS-DIAL scans the full accepted interval with realMaxInt initially
    # Double.MinValue. Starting from the provisional local maximum can
    # pick a different point when another top has the same intensity.
    real_max_id = max_id
    real_max_int = -np.inf
    area_zero = 0.0
    for i in range(left, right):
        if real_max_int < smoothed[i]:
            real_max_int = float(smoothed[i])
            real_max_id = i
        area_zero += (smoothed[i] + smoothed[i + 1]) * abs(rts[i + 1] - rts[i]) * 0.5
    max_id = real_max_id
    area_baseline = area_zero - (smoothed[left] + smoothed[right]) * abs(rts[right] - rts[left]) * 0.5
    area_zero *= 60.0
    area_baseline *= 60.0
    height = float(smoothed[max_id])
    baseline_height = max(height - float(smoothed[left]), height - float(smoothed[right]))
    # PeakSpottingCore keeps the detector noise estimated on the full
    # mass-slice EIC. Recalculation only changes the peak boundaries and
    # height; using a short-window noise estimate here inflated S/N by
    # four orders of magnitude on the CB fixture.
    estimated_noise = max(1.0, float(original_noise))
    return (left, max_id, right, height, float(area_zero), float(area_baseline),
            float(np.float32(baseline_height / estimated_noise)), estimated_noise)
