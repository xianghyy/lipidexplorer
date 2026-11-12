"""MSDecHandler model extraction and MSDecProcess spectral fitting.

Port of the ValuePeak[] LC-MS branch, including all nine coelution patterns,
the original scaled-pivot LU routine, singular-pattern fallbacks and Single
conversion at the model-vector and output-spectrum boundaries. No BLAS solve
or approximate nonnegative fit is substituted for the source algorithm.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np

from .peak_detection import detect_peaks
from .kernels import compile_scalar, NUMBA_AVAILABLE

if NUMBA_AVAILABLE:
    import numba as _numba
    from .kernels import _detect_peaks_kernel, _detect_model_peaks_kernel

    @_numba.njit(cache=True, nogil=True)
    def _inverse_kernel(mat):
        n = mat.shape[0]
        a = mat.copy()
        scale = np.empty(n, dtype=np.float64)
        order = np.arange(n)
        reverse = 1.0
        for i in range(n):
            largest = 0.0
            for j in range(n):
                v = abs(a[i, j])
                if v > largest:
                    largest = v
            if largest == 0.0:
                return np.empty((0, 0), dtype=np.float64), False
            scale[i] = 1.0 / largest

        for j in range(n):
            imax = j
            for i in range(j):
                value = a[i, j]
                for k in range(i):
                    value -= a[i, k] * a[k, j]
                a[i, j] = value
            largest = 0.0
            for i in range(j, n):
                value = a[i, j]
                for k in range(j):
                    value -= a[i, k] * a[k, j]
                a[i, j] = value
                scaled = scale[i] * abs(value)
                if scaled >= largest:
                    largest = scaled
                    imax = i
            if j != imax:
                for k in range(n):
                    tmp = a[j, k]
                    a[j, k] = a[imax, k]
                    a[imax, k] = tmp
                tmp_s = scale[j]
                scale[j] = scale[imax]
                scale[imax] = tmp_s
                tmp_o = order[j]
                order[j] = order[imax]
                order[imax] = tmp_o
                reverse = -reverse
            if a[j, j] == 0.0:
                a[j, j] = 1e-10
            factor = 1.0 / a[j, j]
            for i in range(j + 1, n):
                a[i, j] *= factor

        determinant = reverse
        for i in range(n):
            determinant *= a[i, i]
        if determinant == 0.0:
            return np.empty((0, 0), dtype=np.float64), False

        inv = np.zeros((n, n), dtype=np.float64)
        x = np.empty(n, dtype=np.float64)
        for col in range(n):
            for i in range(n):
                x[i] = 1.0 if col == order[i] else 0.0
            for i in range(1, n):
                value = x[i]
                for j in range(i):
                    value -= a[i, j] * x[j]
                x[i] = value
            x[n - 1] /= a[n - 1, n - 1]
            for i in range(n - 2, -1, -1):
                value = x[i]
                for j in range(i + 1, n):
                    value -= a[i, j] * x[j]
                x[i] = value / a[i, i]
            for i in range(n):
                inv[i, col] = x[i]
        return inv, True

    @_numba.njit(cache=True, nogil=True)
    def _build_basis_matrix_kernel(basis: np.ndarray) -> np.ndarray:
        m = basis.shape[0]
        n = basis.shape[1]
        mat = np.empty((m, m), dtype=np.float64)
        for i in range(m):
            for j in range(m):
                total = 0.0
                if i == j:
                    for k in range(n):
                        total += math.pow(float(basis[i, k]), 2.0)
                else:
                    for k in range(n):
                        total += float(basis[i, k]) * float(basis[j, k])
                mat[i, j] = total
        return mat


def single(x):
    return float(np.float32(x))


def _inverse(matrix):
    """MatrixCalculate.MatrixDecompose / DeterminantA / MatrixInverse."""
    if NUMBA_AVAILABLE:
        inv, ok = _inverse_kernel(np.asarray(matrix, dtype=np.float64))
        if not ok:
            return None
        return inv.tolist()
    a = [list(row) for row in matrix]
    n = len(a)
    scale, order = [], list(range(n))
    reverse = 1.0
    for row in a:
        largest = max(abs(x) for x in row)
        if largest == 0.0:
            return None
        scale.append(1.0 / largest)
    for j in range(n):
        imax = j
        for i in range(j):
            value = a[i][j]
            for k in range(i):
                value -= a[i][k] * a[k][j]
            a[i][j] = value
        largest = 0.0
        for i in range(j, n):
            value = a[i][j]
            for k in range(j):
                value -= a[i][k] * a[k][j]
            a[i][j] = value
            scaled = scale[i] * abs(value)
            if scaled >= largest:
                largest, imax = scaled, i
        if j != imax:
            a[j], a[imax] = a[imax], a[j]
            scale[j], scale[imax] = scale[imax], scale[j]
            order[j], order[imax] = order[imax], order[j]
            reverse = -reverse
        if a[j][j] == 0.0:
            a[j][j] = math.pow(10.0, -10.0)
        factor = 1.0 / a[j][j]
        for i in range(j + 1, n):
            a[i][j] *= factor
    determinant = reverse
    for i in range(n):
        determinant *= a[i][i]
    if determinant == 0.0:
        return None
    inverse = [[0.0] * n for _ in range(n)]
    for col in range(n):
        x = [1.0 if col == order[i] else 0.0 for i in range(n)]
        for i in range(1, n):
            value = x[i]
            for j in range(i):
                value -= a[i][j] * x[j]
            x[i] = value
        x[-1] /= a[-1][-1]
        for i in range(n - 2, -1, -1):
            value = x[i]
            for j in range(i + 1, n):
                value -= a[i][j] * x[j]
            x[i] = value / a[i][i]
        for i in range(n):
            inverse[i][col] = x[i]
    return inverse


def _inner_scalar(a, b, square=False):
    total = 0.0
    for x, y in zip(a, b):
        total += math.pow(float(x), 2.0) if square else float(x) * float(y)
    return total


_inner_compiled = compile_scalar(_inner_scalar)


def _inner(a, b, square=False):
    return _inner_compiled(np.asarray(a, dtype=np.float64),
                           np.asarray(b, dtype=np.float64), square)


_NEIGHBORS = {
    'C': (), 'BC': ('B',), 'CD': ('D',), 'ABC': ('A', 'B'),
    'BCD': ('B', 'D'), 'CDE': ('D', 'E'), 'ABCD': ('A', 'B', 'D'),
    'BCDE': ('B', 'D', 'E'), 'ABCDE': ('A', 'B', 'D', 'E'),
}
_FALLBACK = {'BC': 'C', 'CD': 'C', 'ABC': 'BC', 'BCD': 'CD',
             'CDE': 'CD', 'ABCD': 'BCD', 'BCDE': 'BCD', 'ABCDE': 'BCD'}


def _fit_products_scalar(basis, inverse, top, chromatograms, masses, spike_gate,
                         baseline_times=None, amplitude_cutoff=0.0):
    """Fit independent product traces without changing any scalar reduction."""
    n = basis.shape[1]
    output = np.empty((len(masses), 2), dtype=np.float64)
    count = 0
    for row in range(len(masses)):
        chrom = chromatograms[row]
        if baseline_times is not None:
            chrom = _baseline_correct_compiled(baseline_times, chrom, top)
            if chrom[top] <= amplitude_cutoff:
                continue
        if spike_gate:
            spike = False
            for i in range(top - 1, max(0, top - 5), -1):
                if chrom[i] == 0 and chrom[i - 1] > 1000 and chrom[i + 1] > 1000:
                    spike = True
                    break
            if not spike:
                for i in range(top + 1, min(len(chrom) - 1, top + 5)):
                    if chrom[i] == 0 and chrom[i - 1] > 1000 and chrom[i + 1] > 1000:
                        spike = True
                        break
            if spike:
                continue
        products = np.empty(len(basis), dtype=np.float64)
        for j in range(len(basis)):
            products[j] = _inner_compiled(basis[j], chrom)
        coefficient = float(inverse[0, 0]) * float(products[0])
        for j in range(1, len(products)):
            coefficient += float(inverse[0, j]) * float(products[j])
        if coefficient <= 0.0:
            if top < 4 or top > n - 5:
                continue
            if not (chrom[top - 1] > chrom[top - 2] > chrom[top - 3] > chrom[top - 4]
                    and chrom[top + 1] > chrom[top + 2] > chrom[top + 3] > chrom[top + 4]):
                continue
            coefficient = float(chrom[top]) / float(basis[0, top])
        if float(chrom[top]) < coefficient * float(basis[0, top]):
            coefficient = float(chrom[top]) / float(basis[0, top])
        intensity = coefficient * float(basis[0, top])
        if intensity <= 0.0:
            continue
        output[count, 0] = float(np.float32(masses[row]))
        output[count, 1] = float(np.float32(intensity))
        count += 1
    return output[:count]


_fit_products_compiled = compile_scalar(_fit_products_scalar)


def fit_spectrum(vectors, pattern, top, chromatograms, masses, *, array_output=False,
                 baseline_times=None, amplitude_cutoff=0.0):
    """Return Single m/z/intensity pairs, or None for the raw-spectrum fallback."""
    target = np.asarray(vectors['C'], dtype=np.float32).astype(np.float64)
    n = len(target)
    basis = [target] + [np.asarray(vectors[key], dtype=np.float32).astype(np.float64)
                        for key in _NEIGHBORS[pattern]]
    basis += [[float(i) for i in range(n)], [1.0] * n]
    basis_arr = np.asarray(basis, dtype=np.float64)
    if NUMBA_AVAILABLE:
        matrix = _build_basis_matrix_kernel(basis_arr)
        inverse_arr, ok = _inverse_kernel(matrix)
        if not ok:
            if pattern == 'C':
                return None
            return fit_spectrum(vectors, _FALLBACK[pattern], top, chromatograms, masses,
                array_output=array_output, baseline_times=baseline_times, amplitude_cutoff=amplitude_cutoff)
        if not len(chromatograms):
            return None
        rows = _fit_products_compiled(basis_arr,
            inverse_arr, top,
            np.asarray(chromatograms, dtype=np.float64), np.asarray(masses, dtype=np.float64),
            pattern == 'ABCDE', baseline_times, amplitude_cutoff)
    else:
        matrix = [[_inner(a, b, i == j) for j, b in enumerate(basis)] for i, a in enumerate(basis)]
        inverse = _inverse(matrix)
        if inverse is None:
            if pattern == 'C':
                return None
            return fit_spectrum(vectors, _FALLBACK[pattern], top, chromatograms, masses,
                array_output=array_output, baseline_times=baseline_times, amplitude_cutoff=amplitude_cutoff)
        if not len(chromatograms):
            return None
        # Convert once for the whole spectrum rather than once per ion/basis dot.
        rows = _fit_products_compiled(basis_arr,
            np.asarray(inverse, dtype=np.float64), top,
            np.asarray(chromatograms, dtype=np.float64), np.asarray(masses, dtype=np.float64),
            pattern == 'ABCDE', baseline_times, amplitude_cutoff)
    if array_output and len(rows) and np.all(np.isfinite(rows[:, 0])):
        return rows[np.argsort(rows[:, 0], kind='mergesort')]
    spectrum = [(float(row[0]), float(row[1])) for row in rows]
    return sorted(spectrum, key=lambda p: p[0]) if spectrum else None


def _is_spike_noise(chromatogram, top):
    # Only the source's five-component ValuePeak branch applies this gate.
    for i in range(top - 1, max(0, top - 5), -1):
        if chromatogram[i] == 0 and chromatogram[i - 1] > 1000 and chromatogram[i + 1] > 1000:
            return True
    for i in range(top + 1, min(len(chromatogram) - 1, top + 5)):
        if chromatogram[i] == 0 and chromatogram[i - 1] > 1000 and chromatogram[i + 1] > 1000:
            return True
    return False


def _baseline_correct_scalar(times, values, top):
    left, right = 0, len(values) - 1
    smallest = math.inf
    for i in range(top, -1, -1):
        if values[i] < smallest:
            smallest, left = values[i], i
    smallest = math.inf
    for i in range(top, len(values)):
        if values[i] < smallest:
            smallest, right = values[i], i
    # C# casts NaN/out-of-range doubles to int.MinValue (unchecked).
    delta = np.float64(times[right] - times[left])
    slope = np.float64(values[right] - values[left]) / delta
    intercept = (np.float64(times[right]) * values[left] - np.float64(times[left]) * values[right]) / delta
    corrected = np.empty(len(values), dtype=np.float64)
    for i in range(len(values)):
        base = float(slope) * float(times[i]) + float(intercept)
        integer = int(base) if math.isfinite(base) and -2147483648 <= base < 2147483648 else -2147483648
        corrected[i] = max(0.0, float(values[i]) - integer)
    return corrected


# IEEE division reproduces the original NumPy errstate branch when the two
# baseline anchors share a time. NaN/Inf then use the same int.MinValue gate.
_baseline_correct_compiled = compile_scalar(_baseline_correct_scalar, error_model="numpy")


def baseline_correct(times, values, top):
    with np.errstate(divide='ignore', invalid='ignore'):
        return _baseline_correct_compiled(np.asarray(times, dtype=np.float64),
                                          np.asarray(values, dtype=np.float64), top)


def _baseline_batch_scalar(times, values, top):
    output = np.empty(values.shape, dtype=np.float64)
    for row in range(len(values)):
        output[row] = _baseline_correct_compiled(times, values[row], top)
    return output


_baseline_batch_compiled = compile_scalar(_baseline_batch_scalar, error_model="numpy")


def baseline_correct_batch(times, values, top):
    with np.errstate(divide='ignore', invalid='ignore'):
        return _baseline_batch_compiled(np.asarray(times, dtype=np.float64),
                                       np.asarray(values, dtype=np.float64), top)


def _peak_quality_scalar(signal, peak_left, peak_top, peak_right):
    ideal = nonideal = 0.0
    left = right = -np.finfo(np.float64).max
    top, height = peak_top, float(signal[peak_top])
    root = math.sqrt(height)
    for j in range(top - 1, peak_left - 1, -1):
        left = max(left, (height - float(signal[j])) / (top - j) / root)
        diff = float(signal[j + 1]) - float(signal[j])
        if diff >= 0: ideal += abs(diff)
        else: nonideal += abs(diff)
    for j in range(top + 1, peak_right + 1):
        right = max(right, (height - float(signal[j])) / (j - top) / root)
        diff = float(signal[j - 1]) - float(signal[j])
        if diff >= 0: ideal += abs(diff)
        else: nonideal += abs(diff)
    slope = float(np.float32(max(0.0, (ideal - nonideal) / ideal))) if ideal else math.nan
    return float(np.float32((left + right) / 2.0)), slope


_peak_quality_compiled = compile_scalar(_peak_quality_scalar)


def peak_quality(signal, peak):
    return _peak_quality_compiled(np.asarray(signal, dtype=np.float64),
                                  peak.left, peak.top, peak.right)


def _collect_model_peaks_python(times, chromatograms, masses, minimum_datapoints, minimum_amplitude):
    output = []
    for chrom_id, (chrom, mass) in enumerate(zip(chromatograms, masses)):
        for peak in detect_peaks(chrom, np.full(len(times), mass), times,
                                 minimum_datapoints, minimum_amplitude):
            sharp, ideal = peak_quality(chrom, peak)
            quality = 2 if ideal > .999 else 1 if ideal > .9 else 0
            output.append((peak.top, quality, sharp, chrom_id, peak.left, peak.right))
    return output


if NUMBA_AVAILABLE:
    @compile_scalar
    def _collect_model_peaks_compiled(times, chromatograms, masses, minimum_datapoints, minimum_amplitude):
        output = []
        # Irregular inputs retain the quantitative path and its exceptions.
        workspace = np.empty((6, len(times)), dtype=np.float64)
        safe_times = True
        for i in range(len(times)):
            if not np.isfinite(times[i]) or (i and times[i] <= times[i - 1]):
                safe_times = False
                break
        # Chromatogram and peak order are the original order of insertion into
        # each scan bin, including equal sharpness/quality candidates.
        for chrom_id in range(len(chromatograms)):
            chrom = chromatograms[chrom_id]
            safe_trace = safe_times and len(chrom) == len(times)
            if safe_trace:
                for value in chrom:
                    if not np.isfinite(value) or value < 0.0:
                        safe_trace = False
                        break
            if safe_trace:
                rows, count = _detect_model_peaks_kernel(chrom, times,
                    minimum_datapoints, minimum_amplitude, workspace)
            else:
                rows, count = _detect_peaks_kernel(chrom, np.full(len(times), masses[chrom_id]),
                    times, minimum_datapoints, minimum_amplitude)
            for i in range(count):
                left, top, right = int(rows[i, 0]), int(rows[i, 1]), int(rows[i, 2])
                sharp, ideal = _peak_quality_compiled(chrom, left, top, right)
                quality = 2 if ideal > .999 else 1 if ideal > .9 else 0
                output.append((top, quality, sharp, chrom_id, left, right))
        return output
else:
    _collect_model_peaks_compiled = _collect_model_peaks_python


@compile_scalar
def _average_traces_scalar(traces):
    average = np.zeros(traces.shape[1], dtype=np.float64)
    for i in range(len(average)):
        value = 0.0
        for row in range(len(traces)):
            value += float(traces[row, i])
        average[i] = value / len(traces)
    return average


def matched_filter(sharpness, sigma):
    weights = [(1.0 - math.pow((-10.0 + i) / sigma, 2.0))
               * math.exp(-0.5 * math.pow((-10.0 + i) / sigma, 2.0)) for i in range(21)]
    output = []
    for i in range(len(sharpness)):
        value = 0.0
        for j in range(-10, 11):
            if 0 <= i + j < len(sharpness):
                value += sharpness[i + j] * weights[j + 10]
        output.append(value)
    return output


def regions(filtered):
    start = None
    output = []
    i = 5
    while i < len(filtered) - 5:
        if filtered[i] > 0 and filtered[i - 1] < filtered[i] and start is None:
            start = i
        elif start is not None:
            if filtered[i] <= 0:
                output.append((start, i - 1))
                start = None
                i += 1
                continue
            if filtered[i - 1] > filtered[i] and filtered[i] < filtered[i + 1] and filtered[i] >= 0:
                output.append((start, i))
                start = i + 1
                i += 1
        i += 1
    return output


@dataclass
class Model:
    left: int
    top: int
    right: int
    intensities: np.ndarray
    masses: list[float]


def _extract_models_python(times, chromatograms, masses, options):
    bins = [[] for _ in times]
    sharpness = [0.0] * len(times)
    chromatograms = np.asarray(chromatograms, dtype=np.float64)
    for top, quality, sharp, chrom_id, left, right in _collect_model_peaks_compiled(
            times, chromatograms, np.asarray(masses, dtype=np.float64),
            float(options.minimum_datapoints), float(options.minimum_amplitude)):
        bins[top].append((quality, sharp, chrom_id, (left, top, right)))
        if quality >= 1 and sharpness[top] < sharp:
            sharpness[top] = sharp
    models = []
    filtered = matched_filter(sharpness, single(options.ms2_sigma_window))
    for begin, end in regions(filtered):
        candidates = [p for scan in bins[begin:end + 1] for p in scan]
        if not candidates:
            continue
        quality = max(p[0] for p in candidates)
        candidates = [p for p in candidates if p[0] == quality]
        best = max(p[1] for p in candidates)
        selected = sorted((p for p in candidates if p[1] >= best * .9), key=lambda p: -p[1])
        left, top, right = selected[0][3]
        traces = baseline_correct_batch(times[left:right + 1],
            chromatograms[[p[2] for p in selected], left:right + 1], top - left)
        average = _average_traces_scalar(traces)
        local_top = int(np.argmax(average))
        new_left, new_right = 0, len(average) - 1
        halfwidth = single(single(options.ms2_average_peak_width) * .5)
        for i in range(local_top, 0, -1):
            if local_top - i < halfwidth:
                continue
            if average[i - 1] >= average[i]:
                new_left = i
                break
        for i in range(local_top, len(average) - 1):
            if i - local_top < halfwidth:
                continue
            if average[i] <= average[i + 1]:
                new_right = i
                break
        if local_top - new_left < 3 or new_right - local_top < 3:
            continue
        models.append(Model(left + new_left, left + local_top, left + new_right,
                            average[new_left:new_right + 1], [single(masses[p[2]]) for p in selected]))
    return models


@compile_scalar
def _matched_filter_values(sharpness, weights):
    """Apply Python/libm weights in the original scan/weight order."""
    filtered = np.empty(len(sharpness), dtype=np.float64)
    for i in range(len(sharpness)):
        value = 0.0
        for j in range(-10, 11):
            if 0 <= i + j < len(sharpness):
                value += sharpness[i + j] * weights[j + 10]
        filtered[i] = value
    return filtered


@compile_scalar
def _regions_compiled(filtered):
    # Integer sentinel represents the original None/start state. The tests,
    # increments and inclusive region boundaries are otherwise identical.
    start = -1
    output = []
    i = 5
    while i < len(filtered) - 5:
        if filtered[i] > 0 and filtered[i - 1] < filtered[i] and start < 0:
            start = i
        elif start >= 0:
            if filtered[i] <= 0:
                output.append((start, i - 1))
                start = -1
                i += 1
                continue
            if filtered[i - 1] > filtered[i] and filtered[i] < filtered[i + 1] and filtered[i] >= 0:
                output.append((start, i))
                start = i + 1
                i += 1
        i += 1
    return output


if NUMBA_AVAILABLE:

    @compile_scalar
    def model_peak_rows(times, chromatograms, masses, minimum_datapoints, minimum_amplitude):
        peaks = _collect_model_peaks_compiled(times, chromatograms, masses,
                                              minimum_datapoints, minimum_amplitude)
        rows = np.empty((len(peaks), 6), dtype=np.float64)
        for i in range(len(peaks)):
            rows[i, 0] = peaks[i][0]
            rows[i, 1] = peaks[i][1]
            rows[i, 2] = peaks[i][2]
            rows[i, 3] = peaks[i][3]
            rows[i, 4] = peaks[i][4]
            rows[i, 5] = peaks[i][5]
        return rows

    @compile_scalar
    def _extract_models_from_peaks_compiled(times, chromatograms, masses, peaks, weights, halfwidth):
        # Keep candidate rows inside compiled code. Stable top ordering is
        # exactly the source's scan bins, whose insertion order is ion/peak.
        count = len(peaks)
        offsets = np.zeros(len(times) + 1, dtype=np.int64)
        sharpness = np.zeros(len(times), dtype=np.float64)
        models = []
        for i in range(count):
            top, quality, sharp = int(peaks[i, 0]), peaks[i, 1], peaks[i, 2]
            # Python max/sort have special order-dependent NaN behavior. Keep
            # the original body for these unusual candidates rather than
            # silently substituting NumPy/Numba ordering rules.
            if not np.isfinite(sharp):
                return models, False
            offsets[top + 1] += 1
            if quality >= 1 and sharpness[top] < sharp:
                sharpness[top] = sharp
        for i in range(len(times)):
            offsets[i + 1] += offsets[i]
        positions = offsets[:-1].copy()
        order = np.empty(count, dtype=np.int64)
        for i in range(count):
            top = int(peaks[i, 0])
            order[positions[top]] = i
            positions[top] += 1
        filtered = _matched_filter_values(sharpness, weights)
        for begin, end in _regions_compiled(filtered):
            start, stop = offsets[begin], offsets[end + 1]
            if start == stop:
                continue
            quality = peaks[order[start]][1]
            for j in range(start + 1, stop):
                if peaks[order[j]][1] > quality:
                    quality = peaks[order[j]][1]
            best = -np.inf
            for j in range(start, stop):
                peak = peaks[order[j]]
                if peak[1] == quality and peak[2] > best:
                    best = peak[2]
            indices = np.empty(stop - start, dtype=np.int64)
            sharp = np.empty(stop - start, dtype=np.float64)
            selected_count = 0
            for j in range(start, stop):
                peak = peaks[order[j]]
                if peak[1] == quality and peak[2] >= best * .9:
                    indices[selected_count] = order[j]
                    sharp[selected_count] = -peak[2]
                    selected_count += 1
            if selected_count == 0:
                return models, False
            # Both sorts must be stable: equal sharpness retains scan-bin
            # order, which determines the first model's boundaries.
            selected_order = np.argsort(sharp[:selected_count], kind='mergesort')
            first = peaks[indices[selected_order[0]]]
            left, top, right = int(first[4]), int(first[0]), int(first[5])
            traces = np.empty((selected_count, right - left + 1), dtype=np.float64)
            selected_masses = np.empty(selected_count, dtype=np.float64)
            for j in range(selected_count):
                peak = peaks[indices[selected_order[j]]]
                chrom_id = int(peak[3])
                traces[j] = _baseline_correct_compiled(times[left:right + 1],
                    chromatograms[chrom_id, left:right + 1], top - left)
                selected_masses[j] = float(np.float32(masses[chrom_id]))
            average = _average_traces_scalar(traces)
            local_top = int(np.argmax(average))
            new_left, new_right = 0, len(average) - 1
            for i in range(local_top, 0, -1):
                if local_top - i < halfwidth:
                    continue
                if average[i - 1] >= average[i]:
                    new_left = i
                    break
            for i in range(local_top, len(average) - 1):
                if i - local_top < halfwidth:
                    continue
                if average[i] <= average[i + 1]:
                    new_right = i
                    break
            if local_top - new_left < 3 or new_right - local_top < 3:
                continue
            models.append((left + new_left, left + local_top, left + new_right,
                           average[new_left:new_right + 1], selected_masses))
        return models, True

    @compile_scalar
    def _extract_models_compiled(times, chromatograms, masses, minimum_datapoints,
                                 minimum_amplitude, weights, halfwidth):
        peaks = model_peak_rows(times, chromatograms, masses, minimum_datapoints, minimum_amplitude)
        return _extract_models_from_peaks_compiled(times, chromatograms, masses, peaks, weights, halfwidth)


def extract_models(times, chromatograms, masses, options, *, model_peaks=None):
    if not NUMBA_AVAILABLE:
        return _extract_models_python(times, chromatograms, masses, options)
    sigma = single(options.ms2_sigma_window)
    # Weight construction remains Python math.pow/math.exp, avoiding a new
    # transcendental implementation or altered float rounding at this gate.
    weights = np.asarray([(1.0 - math.pow((-10.0 + i) / sigma, 2.0))
                * math.exp(-0.5 * math.pow((-10.0 + i) / sigma, 2.0))
                for i in range(21)], dtype=np.float64)
    times = np.asarray(times, dtype=np.float64)
    chromatograms = np.asarray(chromatograms, dtype=np.float64)
    masses = np.asarray(masses, dtype=np.float64)
    halfwidth = single(single(options.ms2_average_peak_width) * .5)
    if model_peaks is None:
        rows, supported = _extract_models_compiled(times, chromatograms, masses,
            float(options.minimum_datapoints), float(options.minimum_amplitude), weights, halfwidth)
    else:
        rows, supported = _extract_models_from_peaks_compiled(times, chromatograms, masses,
            model_peaks, weights, halfwidth)
    if not supported:
        return _extract_models_python(times, chromatograms, masses, options)
    return [Model(left, top, right, intensities, [float(m) for m in model_masses])
            for left, top, right, intensities, model_masses in rows]


@compile_scalar
def _amplitude_rows(corrected, top, cutoff):
    selected = np.empty(len(corrected), dtype=np.int64)
    count = 0
    for i in range(len(corrected)):
        # <= is deliberately retained: replacing it by > would reject NaN,
        # unlike the original source's continue test.
        if corrected[i, top] <= cutoff:
            continue
        selected[count] = i
        count += 1
    return selected[:count]


@compile_scalar
def _refine_spectrum_rows(spectrum, relative_cutoff, absolute_cutoff):
    refined = np.empty(spectrum.shape, dtype=np.float64)
    refined[0] = spectrum[0]
    count = 1
    for i in range(1, len(spectrum)):
        if round(refined[count - 1, 0] * 10000.0) != round(spectrum[i, 0] * 10000.0):
            refined[count] = spectrum[i]
            count += 1
        elif refined[count - 1, 1] < spectrum[i, 1]:
            refined[count - 1] = spectrum[i]
    maximum = refined[0, 1]
    for i in range(1, count):
        if maximum < refined[i, 1]:
            maximum = refined[i, 1]
    cutoff = max(maximum * relative_cutoff, absolute_cutoff)
    kept = 0
    for i in range(count):
        if refined[i, 1] > cutoff:
            refined[kept] = refined[i]
            kept += 1
    return refined[:kept]


def deconvolve_chromatograms(times, chromatograms, masses, target_scan, options, diagnostics=None, *, model_peaks=None, array_output=False):
    if not len(chromatograms) or not len(times):
        return None
    times = np.asarray(times, dtype=np.float64)
    chromatograms = np.asarray(chromatograms, dtype=np.float64)
    models = extract_models(times, chromatograms, masses, options, model_peaks=model_peaks)
    if diagnostics is not None:
        diagnostics['models'] = [(m.left, m.top, m.right, m.masses) for m in models]
    if not models:
        return None
    target_id = min(range(len(models)), key=lambda i: abs(target_scan - models[i].top))
    target = models[target_id]
    if abs(target_scan - target.top) > 2:
        return None
    included = {'C': target}
    for delta, letter in [(-2, 'A'), (-1, 'B'), (2, 'E'), (1, 'D')]:
        i = target_id + delta
        if 0 <= i < len(models):
            model = models[i]
            if (model.right > target.left if delta < 0 else model.left < target.right):
                included[letter] = model
    flags = ''.join(sorted(included))
    pattern = flags if flags in _NEIGHBORS else 'C'
    if 'A' in included: included['B'] = models[target_id - 1]
    if 'E' in included: included['D'] = models[target_id + 1]
    left = min(m.left for k, m in included.items() if k in 'ABC')
    right = max(m.right for k, m in included.items() if k in 'CDE')
    vectors = {}
    for key, model in included.items():
        vectors[key] = [single(model.intensities[i - model.left]) if model.left <= i <= model.right else 0.0
                        for i in range(left, right + 1)]
    top = target.top - left
    if diagnostics is not None:
        diagnostics['pattern'] = pattern
    if NUMBA_AVAILABLE and diagnostics is None:
        # Correct, gate and fit each independent product in one compiled loop.
        # The scalar baseline and dot-product bodies are unchanged. Avoid the
        # full corrected matrix and the advanced-indexing copy of its rows.
        spectrum = fit_spectrum(vectors, pattern, top, chromatograms[:, left:right + 1],
            np.asarray(masses, dtype=np.float64), array_output=True,
            baseline_times=times[left:right + 1], amplitude_cutoff=single(options.ms2_amplitude_cutoff))
    else:
        corrected = baseline_correct_batch(times[left:right + 1], chromatograms[:, left:right + 1], top)
        selected = _amplitude_rows(corrected, top, single(options.ms2_amplitude_cutoff))
        if not len(selected):
            return None
        spectrum = fit_spectrum(vectors, pattern, top, corrected[selected],
            np.asarray(masses, dtype=np.float64)[selected], array_output=True)
    if spectrum is None:
        return None
    if (isinstance(spectrum, np.ndarray) and np.all(np.isfinite(spectrum))
            and np.all(np.abs(spectrum[:, 0]) < 9.0e14)):
        rows = _refine_spectrum_rows(spectrum, single(options.ms2_relative_amplitude_cutoff),
                                    single(options.ms2_amplitude_cutoff))
        return rows if array_output else [(float(p[0]), float(p[1])) for p in rows]
    refined = [spectrum[0]]
    for peak in spectrum[1:]:
        if round(refined[-1][0] * 10000.0) != round(peak[0] * 10000.0):
            refined.append(peak)
        elif refined[-1][1] < peak[1]:
            refined[-1] = peak
    cutoff = max(max(p[1] for p in refined) * single(options.ms2_relative_amplitude_cutoff),
                 single(options.ms2_amplitude_cutoff))
    result = [p for p in refined if p[1] > cutoff]
    return np.asarray(result, dtype=np.float64).reshape(-1, 2) if array_output else result
