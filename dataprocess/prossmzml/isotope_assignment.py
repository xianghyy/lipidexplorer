"""Sequential array execution of the original IsotopeEstimator decisions.

The C/H nominal profiles are supplied by the existing Python simulator; its
UInt64 arithmetic, libm powers and original summation order remain unchanged.
"""
import numpy as np

from .kernels import compile_scalar


@compile_scalar
def assign_weights(values, centroid_tolerance, ppm, max_charge, brcl, profiles):
    weights = np.full(len(values), -1, dtype=np.int64)
    local = np.empty(len(values), dtype=np.int64)
    c13 = 1.003354838
    bromine = 1.9979535
    rt_margin = float(np.float32(.06))
    max_trace = 15
    temp_mz = np.empty(max_trace + 1, dtype=np.float64)
    temp_height = np.empty(max_trace + 1, dtype=np.float64)
    temp_index = np.empty(max_trace + 1, dtype=np.int64)
    for mono in range(len(values)):
        if weights[mono] >= 0:
            continue
        mass, rt, height = values[mono]
        tolerance = max(centroid_tolerance,
                        float(np.float32(abs(mass) * ppm / 1e6)))
        local[0] = mono
        count = 1
        for index in range(mono + 1, len(values)):
            candidate_mass, candidate_rt, _ = values[index]
            if candidate_mass <= mass:
                continue
            if candidate_mass > mass + 8.1:
                break
            if candidate_rt < rt - .25 or candidate_rt > rt + .25:
                continue
            if weights[index] >= 0:
                continue
            local[count] = index
            count += 1
        weights[mono] = 0
        charge = 1
        for j in range(1, count):
            isotope_mass, isotope_rt, _ = values[local[j]]
            if isotope_mass > mass + c13 + tolerance:
                break
            delta_rt = abs(rt - isotope_rt)
            for candidate_charge in range(max_charge, 0, -1):
                expected = mass + c13 / candidate_charge
                delta = abs(expected - isotope_mass)
                if delta >= tolerance or delta_rt >= rt_margin:
                    continue
                charge = candidate_charge
                if candidate_charge <= 3:
                    break
                if candidate_charge == 4 or candidate_charge == 5:
                    next_delta = abs(mass + c13 / (candidate_charge - 1) - isotope_mass)
                    if delta > next_delta:
                        charge = candidate_charge - 1
                    break
                next_delta = abs(mass + c13 / (candidate_charge - 1) - isotope_mass)
                if delta > next_delta:
                    charge = candidate_charge - 1
                    delta = next_delta
                    next_delta = abs(mass + c13 / (candidate_charge - 2) - isotope_mass)
                    if delta > next_delta:
                        charge = candidate_charge - 2
                break
            if charge != 1:
                break
        temp_mz[0], temp_height[0], temp_index[0] = mass, height, 0
        for i in range(1, max_trace + 1):
            temp_mz[i] = mass + i * c13 / charge
            temp_height[i], temp_index[i] = 0., -1
        reminder = 1
        focused_mass, focused_rt = mass, rt
        finished = False
        for i in range(1, max_trace + 1):
            predicted = focused_mass + c13 / charge
            predicted_clbr = focused_mass + bromine * .5 / charge
            for j in range(reminder, count):
                isotope_mass, isotope_rt, isotope_height = values[local[j]]
                delta_mass = abs(predicted - isotope_mass)
                delta_clbr = abs(predicted_clbr - isotope_mass)
                delta_rt = abs(focused_rt - isotope_rt)
                if delta_rt < rt_margin and (delta_mass < tolerance or
                        (brcl and i % 2 == 0 and delta_clbr < tolerance)):
                    if temp_index[i] < 0:
                        temp_mz[i], temp_height[i], temp_index[i] = isotope_mass, isotope_height, j
                        focused_rt, focused_mass = isotope_rt, isotope_mass
                    elif abs(temp_mz[i] - predicted) > abs(isotope_mass - predicted):
                        temp_mz[i], temp_height[i], temp_index[i] = isotope_mass, isotope_height, j
                        focused_rt, focused_mass = isotope_rt, isotope_mass
                elif isotope_mass >= predicted + tolerance:
                    if j == count - 1:
                        break
                    reminder = j
                    if temp_index[i - 1] == -1 and temp_index[i] == -1:
                        finished = True
                    elif temp_index[i] == -1:
                        focused_mass += c13 / charge
                    break
            if finished:
                break
        mono_mass = mass * charge
        carbon = max(1, int(mono_mass / 14.0))
        isotope_detected = False
        for i in range(1, max_trace + 1):
            if temp_index[i] < 0:
                continue
            if mono_mass <= 800.0:
                if temp_height[i - 1] > temp_height[i] or brcl:
                    weights[local[temp_index[i]]] = i
                    isotope_detected = True
                else:
                    break
            else:
                if temp_height[i - 1] <= 0:
                    break
                expected_ratio = temp_height[i] / temp_height[i - 1]
                sim_ratio = (profiles[carbon, i] / profiles[carbon, i - 1]
                             if profiles[carbon, i - 1] > 0 else 0.)
                if abs(expected_ratio - sim_ratio) < 5.0:
                    weights[local[temp_index[i]]] = i
                    isotope_detected = True
                else:
                    break
        if not isotope_detected:
            weights[mono] = 0
    return weights
