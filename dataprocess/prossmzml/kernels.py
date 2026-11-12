"""Optional compiled kernels for the native MS-DIAL-compatible path.

The kernels keep the scalar update order of the reference Python code.  They
are deliberately conservative: no ``fastmath`` and no reduction reassociation
are enabled.  If Numba is unavailable, callers use the reference Python loop.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

try:  # Optional performance dependency; the reference path stays available.
    import numba as _numba
except Exception:  # pragma: no cover - depends on the deployment environment
    _numba = None


NUMBA_AVAILABLE = _numba is not None


def compile_scalar(function, *, error_model="python"):
    """Keep one Python reference body and an optional exact compiled version."""
    if _numba is None:
        return function
    return _numba.njit(cache=True, nogil=True, fastmath=False,
                       error_model=error_model)(function)


if NUMBA_AVAILABLE:

    @_numba.njit(cache=True, nogil=True, inline="always")
    def _lower_bound(values: np.ndarray, target: float) -> int:
        lo = 0
        hi = values.size
        while lo < hi:
            mid = (lo + hi) // 2
            if values[mid] < target:
                lo = mid + 1
            else:
                hi = mid
        return lo


    @_numba.njit(cache=True, nogil=True, inline="always")
    def _upper_bound(values: np.ndarray, target: float) -> int:
        lo = 0
        hi = values.size
        while lo < hi:
            mid = (lo + hi) // 2
            if values[mid] <= target:
                lo = mid + 1
            else:
                hi = mid
        return lo


    @_numba.njit(cache=True, nogil=True, parallel=True, fastmath=False)
    def _extract_mass_slice_matrices_kernel(
        mz_values: np.ndarray,
        intensity_values: np.ndarray,
        offsets: np.ndarray,
        centers: np.ndarray,
        radius: float,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Compile the reference scan -> centroid -> slice loop.

        Each scan writes a disjoint row, so parallelizing the outer scan loop
        cannot change the floating-point order within any EIC.  The inner
        operations remain in the same centroid and bin order as the Python
        implementation.
        """
        n_scans = offsets.size - 1
        n_centers = centers.size
        intensities = np.zeros((n_scans, n_centers), dtype=np.float64)
        masses = np.empty((n_scans, n_centers), dtype=np.float64)
        base_intensities = np.zeros((n_scans, n_centers), dtype=np.float64)

        for row in _numba.prange(n_scans):
            for bin_id in range(n_centers):
                masses[row, bin_id] = centers[bin_id]
            begin = offsets[row]
            end = offsets[row + 1]
            for peak_index in range(begin, end):
                mass = mz_values[peak_index]
                abundance = intensity_values[peak_index]
                if not (np.isfinite(mass) and np.isfinite(abundance)):
                    continue
                if mass < centers[0] - radius or mass > centers[n_centers - 1] + radius:
                    continue
                first = _lower_bound(centers, mass - radius)
                last = _upper_bound(centers, mass + radius)
                if first >= n_centers or last <= 0:
                    continue
                if first < 0:
                    first = 0
                if last > n_centers:
                    last = n_centers
                for bin_id in range(first, last):
                    center = centers[bin_id]
                    if mass < center - radius or mass > center + radius:
                        continue
                    # Keep the exact update order and strict tie behavior.
                    intensities[row, bin_id] += abundance
                    if abundance > base_intensities[row, bin_id]:
                        base_intensities[row, bin_id] = abundance
                        masses[row, bin_id] = mass
        return intensities, masses



if NUMBA_AVAILABLE:

    @_numba.njit(cache=True, nogil=True, fastmath=False)
    def _moving_average_kernel(source: np.ndarray, level: int) -> np.ndarray:
        n = source.size
        if level <= 0 or n == 0:
            return source.copy()
        normalization = float((level + 1) ** 2)
        size = n + level * 2 + 2
        work = np.zeros(size, dtype=np.float64)
        for i in range(size):
            if i < n:
                work[i] += source[i]
            j = i - level - 1
            if 0 <= j < n:
                work[i] -= source[j] * 2.0
            j = i - level * 2 - 2
            if j >= 0 and j < n:
                work[i] += source[j]
        total = 0.0
        for i in range(size):
            total += work[i]
            work[i] = total
        total = 0.0
        for i in range(size):
            total += work[i]
            work[i] = total
        limit = min(level, n)
        for i in range(limit):
            work[i + level] += source[i] * ((level - i + 1) * (level - i) / 2.0)
        for i in range(limit):
            work[n - 1 - i + level] += source[n - 1 - i] * ((level - i + 1) * (level - i) / 2.0)
        out = np.empty(n, dtype=np.float64)
        for i in range(n):
            out[i] = work[level + i] / normalization
        return out


    @_numba.njit(cache=True, nogil=True, fastmath=False)
    def _linear_weighted_moving_average_kernel(source: np.ndarray, level: int) -> np.ndarray:
        n = source.size
        if level <= 0 or n == 0:
            return source.copy()
        normalization = float((level + 1) * (level + 1))
        size = n + level * 2 + 2
        work = np.zeros(size, dtype=np.float64)
        for i in range(size):
            if i < n:
                work[i] += source[i]
            j = i - level - 1
            if 0 <= j < n:
                work[i] -= source[j] * 2.0
            j = i - level * 2 - 2
            if j >= 0:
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
        out = np.empty(n, dtype=np.float64)
        for i in range(n):
            out[i] = work[level + i] / normalization
        return out


    @_numba.njit(cache=True, nogil=True, fastmath=False)
    def _simple_moving_average_kernel(source: np.ndarray, level: int) -> np.ndarray:
        n = source.size
        if level <= 0 or n == 0:
            return source.copy()
        normalization = float(2 * level + 1)
        size = n + level * 2 + 1
        work = np.zeros(size, dtype=np.float64)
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
        out = np.empty(n, dtype=np.float64)
        for i in range(n):
            out[i] = work[level + i] / normalization
        return out



if NUMBA_AVAILABLE:

    @_numba.njit(cache=True, nogil=True, fastmath=False)
    def _extract_tolerance_trace_kernel(
        mz_values: np.ndarray,
        intensity_values: np.ndarray,
        offsets: np.ndarray,
        sorted_rows: np.ndarray,
        mass: float,
        tolerance: float,
        row_begin: int,
        row_end: int,
    ) -> np.ndarray:
        """Sum one centroid tolerance window per packed MS1 spectrum.

        The inner sum is deliberately scalar and follows the reference order;
        this kernel changes dispatch overhead only, not floating point
        reassociation or the inclusive C# window.
        """
        row_begin = max(0, row_begin)
        row_end = min(offsets.size - 1, row_end)
        n_rows = max(0, row_end - row_begin)
        values = np.zeros(n_rows, dtype=np.float64)
        lower = mass - tolerance
        upper = mass + tolerance
        for output_row in range(n_rows):
            row = row_begin + output_row
            begin = offsets[row]
            end = offsets[row + 1]
            total = 0.0
            if sorted_rows[row]:
                left = _lower_bound(mz_values[begin:end], lower)
                right = _upper_bound(mz_values[begin:end], upper)
                for position in range(left, right):
                    total += intensity_values[begin + position]
            else:
                for position in range(begin, end):
                    mz = mz_values[position]
                    intensity = intensity_values[position]
                    if np.isfinite(mz) and np.isfinite(intensity) and lower <= mz <= upper:
                        total += intensity
            values[output_row] = total
        return values


def pack_tolerance_spectra(
    spectra: Sequence[object],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Pack spectra and mark rows safe for binary centroid lookup."""
    mz_values, intensity_values, offsets = _pack_spectra(spectra)
    sorted_rows = np.zeros(len(spectra), dtype=np.bool_)
    for row in range(len(spectra)):
        begin = int(offsets[row])
        end = int(offsets[row + 1])
        mz = mz_values[begin:end]
        if end - begin <= 1:
            sorted_rows[row] = bool(np.all(np.isfinite(mz)))
            continue
        sorted_rows[row] = bool(
            np.all(np.isfinite(mz)) and np.all(mz[:-1] <= mz[1:])
        )
    return mz_values, intensity_values, offsets, sorted_rows


def extract_tolerance_trace(
    mz_values: np.ndarray,
    intensity_values: np.ndarray,
    offsets: np.ndarray,
    sorted_rows: np.ndarray,
    mass: float,
    tolerance: float,
    row_begin: int = 0,
    row_end: int | None = None,
) -> np.ndarray | None:
    if _numba is None:
        return None
    if row_end is None:
        row_end = int(np.asarray(offsets).size - 1)
    return _extract_tolerance_trace_kernel(
        np.asarray(mz_values, dtype=np.float64),
        np.asarray(intensity_values, dtype=np.float64),
        np.asarray(offsets, dtype=np.int64),
        np.asarray(sorted_rows, dtype=np.bool_),
        float(mass), float(tolerance), int(row_begin), int(row_end),
    )

def moving_average(values: np.ndarray, level: int) -> np.ndarray | None:
    if _numba is None:
        return None
    source = np.asarray(values, dtype=np.float64)
    return _moving_average_kernel(source, int(level))


def linear_weighted_moving_average(values: np.ndarray, level: int) -> np.ndarray | None:
    if _numba is None:
        return None
    source = np.asarray(values, dtype=np.float64)
    return _linear_weighted_moving_average_kernel(source, int(level))


def simple_moving_average(values: np.ndarray, level: int) -> np.ndarray | None:
    if _numba is None:
        return None
    source = np.asarray(values, dtype=np.float64)
    return _simple_moving_average_kernel(source, int(level))


def _pack_spectra(spectra: Sequence[object]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pack variable-length mzML arrays without changing their values."""
    arrays: list[tuple[np.ndarray, np.ndarray]] = []
    total = 0
    for spectrum in spectra:
        mz = np.asarray(getattr(spectrum, "mz"), dtype=np.float64)
        intensity = np.asarray(getattr(spectrum, "intensity"), dtype=np.float64)
        size = min(mz.size, intensity.size)
        mz = mz[:size]
        intensity = intensity[:size]
        arrays.append((mz, intensity))
        total += size

    offsets = np.empty(len(arrays) + 1, dtype=np.int64)
    offsets[0] = 0
    for index, (mz, _intensity) in enumerate(arrays):
        offsets[index + 1] = offsets[index] + mz.size
    mz_values = np.empty(total, dtype=np.float64)
    intensity_values = np.empty(total, dtype=np.float64)
    cursor = 0
    for mz, intensity in arrays:
        end = cursor + mz.size
        mz_values[cursor:end] = mz
        intensity_values[cursor:end] = intensity
        cursor = end
    return mz_values, intensity_values, offsets


def extract_mass_slice_matrices(
    spectra: Sequence[object],
    centers: np.ndarray,
    width: float,
    *,
    num_threads: int = 1,
    packed_spectra: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray] | None:
    """Run the compiled kernel, returning ``None`` when Numba is unavailable."""
    if _numba is None or centers.size == 0:
        return None
    mz_values, intensity_values, offsets = (_pack_spectra(spectra)
        if packed_spectra is None else packed_spectra)
    # Numba's parallel scheduler is used only across independent scan rows.
    # Restore the process-global setting after the call so callers do not
    # unexpectedly change thread behavior in later pipeline stages.
    previous_threads = _numba.get_num_threads()
    requested = max(1, min(int(num_threads), _numba.get_num_threads()))
    try:
        _numba.set_num_threads(requested)
        return _extract_mass_slice_matrices_kernel(
            mz_values,
            intensity_values,
            offsets,
            np.asarray(centers, dtype=np.float64),
            float(np.float32(width)),
        )
    finally:
        _numba.set_num_threads(previous_threads)


__all__ = [
    "NUMBA_AVAILABLE", "extract_mass_slice_matrices", "pack_tolerance_spectra",
    "extract_tolerance_trace", "moving_average",
    "linear_weighted_moving_average", "simple_moving_average",
]

if NUMBA_AVAILABLE:

    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _median_upper(values: np.ndarray, count: int) -> float:
        if count <= 0:
            return 0.0
        # These are private noise-candidate work arrays, consumed only by
        # this median. Sort the same input with the same algorithm in place.
        ordered = values[:count]
        ordered.sort()
        return ordered[count // 2]


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _is_peak_top_kernel(values: np.ndarray, index: int) -> bool:
        n = values.size
        return (index >= 1 and index < n - 1
                and values[index - 1] <= values[index]
                and values[index] >= values[index + 1]
                and (values[index - 1] != values[index] or values[index] != values[index + 1]))


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _is_large_peak_top_kernel(values: np.ndarray, index: int) -> bool:
        return (index - 2 >= 0 and index + 2 < values.size
                and values[index - 2] <= values[index - 1]
                and _is_peak_top_kernel(values, index)
                and values[index + 1] >= values[index + 2])


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _is_broad_peak_top_kernel(values: np.ndarray, index: int) -> bool:
        return (_is_peak_top_kernel(values, index)
                and ((index - 2 >= 0 and values[index - 2] <= values[index - 1])
                     or (index + 2 < values.size and values[index + 1] >= values[index + 2])))


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _is_bottom_kernel(values: np.ndarray, index: int) -> bool:
        return (index - 1 >= 0 and index + 1 < values.size
                and values[index - 1] >= values[index]
                and values[index] <= values[index + 1])


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _is_large_bottom_kernel(values: np.ndarray, index: int) -> bool:
        return (index - 2 >= 0 and index + 2 < values.size
                and values[index - 2] >= values[index - 1]
                and _is_bottom_kernel(values, index)
                and values[index + 1] <= values[index + 2])


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _is_broad_bottom_kernel(values: np.ndarray, index: int) -> bool:
        return (_is_bottom_kernel(values, index)
                and ((index - 2 >= 0 and values[index - 2] >= values[index - 1])
                     or (index + 2 < values.size and values[index + 1] <= values[index + 2])))


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _detect_peaks_core(
        values: np.ndarray, masses: np.ndarray, times: np.ndarray,
        minimum_datapoints: float, minimum_amplitude: float,
        quantify: bool,
        workspace=None,
    ) -> tuple[np.ndarray, int]:
        n = values.size
        # Output columns: left, top, right, left-height, top-height,
        # right-height, baseline-area, zero-area, noise, S/N, mass.
        out = np.zeros((n, 11 if quantify else 3), dtype=np.float64)
        if n == 0:
            return out, 0

        maximum = values[0]
        minimum = values[0]
        finite_values = True
        if quantify:
            finite_values = np.isfinite(values[0])
        for q in range(1, n):
            if values[q] > maximum:
                maximum = values[q]
            if values[q] < minimum:
                minimum = values[q]
            if quantify and not np.isfinite(values[q]):
                finite_values = False
        # Every possible min_height is bounded by this same-input range.
        # Move the original strict amplitude rejection ahead of smoothing
        # and noise estimation. Constant finite traces also fail the original
        # strictly positive amp_noise * 4 gate, even with amplitude cutoff 0.
        # Nonfinite inputs retain the complete original execution path.
        if quantify and finite_values and (maximum - minimum < minimum_amplitude or maximum == minimum):
            return out, 0

        ss = _linear_weighted_moving_average_kernel(
            _linear_weighted_moving_average_kernel(values, 1), 1,
        )
        baseline = _linear_weighted_moving_average_kernel(values, 20)
        work = np.empty((6, n), dtype=np.float64) if workspace is None else workspace[:, :n]
        corrected = work[0]
        for q in range(n):
            corrected[q] = max(0.0, ss[q] - baseline[q])
        ranges = np.empty((n + 49) // 50, dtype=np.float64)
        range_count = 0
        for start in range(0, n, 50):
            stop = min(start + 50, n)
            lo = values[0]  # overwritten below for nonempty chunks
            hi = values[0]
            if start < stop:
                lo = corrected[start]
                hi = corrected[start]
                for q in range(start + 1, stop):
                    if corrected[q] < lo:
                        lo = corrected[q]
                    if corrected[q] > hi:
                        hi = corrected[q]
                if lo < hi:
                    ranges[range_count] = hi - lo
                    range_count += 1
        noise = _median_upper(ranges, range_count) * 3.0 if range_count >= 10 else 0.0
        sorted_values = values.copy()
        sorted_values.sort()
        baseline_median = sorted_values[n // 2]
        high_baseline = baseline_median > (maximum + minimum) * 0.5

        first = work[1]
        second = work[2]
        first.fill(0.0)
        second.fill(0.0)
        max_first = -np.inf
        max_second = -np.inf
        max_amplitude = -np.inf
        first_coeff = (-0.2, -0.1, 0.0, 0.1, 0.2)
        second_coeff = (0.14285714, -0.07142857, -0.1428571, -0.07142857, 0.14285714)
        for q in range(2, n - 2):
            fv = 0.0
            sv = 0.0
            for j in range(5):
                fv += first_coeff[j] * ss[q + j - 2]
                sv += second_coeff[j] * ss[q + j - 2]
            first[q] = fv
            second[q] = sv
            if abs(fv) > max_first:
                max_first = abs(fv)
            if sv < 0 and -sv > max_second:
                max_second = -sv
            av = abs(ss[q] - ss[q - 1])
            if av > max_amplitude:
                max_amplitude = av
        amp_threshold = max_amplitude * 0.05
        slope_threshold = max_first * 0.05
        top_threshold = max_second * 0.05
        amp_candidates = work[3]
        slope_candidates = work[4]
        top_candidates = work[5]
        amp_count = 0
        slope_count = 0
        top_count = 0
        for q in range(2, max(2, n - 2)):
            diff = abs(ss[q + 1] - ss[q])
            if diff < amp_threshold and diff > 0:
                amp_candidates[amp_count] = diff
                amp_count += 1
            af = abs(first[q])
            if af < slope_threshold and af > 0:
                slope_candidates[slope_count] = af
                slope_count += 1
            if second[q] < 0 and -second[q] < top_threshold and -second[q] > 0:
                top_candidates[top_count] = -second[q]
                top_count += 1
        amp_noise = _median_upper(amp_candidates, amp_count) if amp_count else 0.0001
        slope_noise = _median_upper(slope_candidates, slope_count) if slope_count else 0.0001
        peak_top_noise = _median_upper(top_candidates, top_count) if top_count else 0.0001

        margin = max(int(minimum_datapoints), 2)
        infinite_check = False
        infinite_id = 0
        i = margin
        result_count = 0
        while i < n - margin:
            if not (first[i] > slope_noise * 2.0 and first[i + 1] > slope_noise * 2.0):
                i += 1
                continue
            start = i
            for j in range(6):
                if i - j - 1 < 0 or ss[i - j] <= ss[i - j - 1]:
                    break
                start = i - j - 1
            j = i
            found_top = False
            top_checkpoint = j
            is_break = False
            while j + 2 != n - 1:
                j += 1
                if ((not found_top and first[j - 1] > 0 and first[j] < 0)
                        or (first[j - 1] > 0 and first[j + 1] < 0 and second[j] < -peak_top_noise)):
                    found_top = True
                    top_checkpoint = j
                if not found_top and _is_large_peak_top_kernel(ss, j):
                    found_top = True
                    top_checkpoint = j
                if not found_top and minimum_datapoints < 1.5 and _is_broad_peak_top_kernel(ss, j):
                    found_top = True
                    top_checkpoint = j
                minimum_from_top = 1.0 if minimum_datapoints <= 3 else minimum_datapoints * 0.5
                if found_top and top_checkpoint + minimum_from_top <= j - 1:
                    if first[j] > -slope_noise * 2.0:
                        break
                    if (j - 2 >= 0 and j < n and abs(ss[j - 2] - ss[j - 1]) < amp_noise
                            and abs(ss[j - 1] - ss[j]) < amp_noise):
                        break
                    if _is_large_bottom_kernel(ss, j):
                        break
                    if minimum_datapoints < 1.5 and _is_broad_bottom_kernel(ss, j):
                        found_top = True
                        top_checkpoint = j
            track = 0
            for k in range(6):
                if j - k - 1 < 0 or ss[j - k] <= ss[j - k - 1]:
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
                    if j + k + 1 >= n or ss[j + k] <= ss[j + k + 1]:
                        break
                    track += 1
                j += track
            if is_break:
                break
            if j > i:
                i = j
            if j - start + 1 < minimum_datapoints:
                i += 1
                continue
            top = start
            top_intensity = -np.inf
            stop = min(j + 1, n)
            for k in range(start, stop):
                if top_intensity < values[k]:
                    top_intensity = values[k]
                    top = k
            new_start = start
            kstart = max(top - 20, start)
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
            start = new_start
            end = new_end
            if end - start < minimum_datapoints:
                i += 1
                continue
            min_height = values[top] - max(values[start], values[end - 1])
            max_height = values[top] - min(values[start], values[end - 1])
            boundary_min = min(values[start], values[end - 1])
            if (max_height < noise or min_height < minimum_amplitude
                    or min_height < amp_noise * 4.0
                    or (high_baseline and boundary_min < baseline_median)):
                i += 1
                continue

            left = values[start]
            right = values[end - 1]
            top_value = values[top]
            if end - start <= 3 or top_value - min(left, right) < 0:
                i += 1
                continue
            half_diff = np.inf
            five_diff = np.inf
            left_half = -1
            left_five = -1
            left_shape = -np.inf
            ideal = 0.0
            nonideal = 0.0
            for q in range(top, start - 1, -1):
                dtop = top_value - left
                dq = values[q] - left
                diff = abs(dtop / 2.0 - dq)
                if diff < half_diff:
                    half_diff = diff
                    left_half = q
                diff = abs(dtop / 5.0 - dq)
                if diff < five_diff:
                    five_diff = diff
                    left_five = q
                if q == top:
                    continue
                denom = (top - q) * np.sqrt(top_value) if top_value > 0 else 0.0
                if denom:
                    shape = (top_value - values[q]) / denom
                    if shape > left_shape:
                        left_shape = shape
                diff = values[q + 1] - values[q]
                if diff >= 0:
                    ideal += abs(diff)
                else:
                    nonideal += abs(diff)
            half_diff = np.inf
            five_diff = np.inf
            right_half = -1
            right_five = -1
            right_shape = -np.inf
            for q in range(top, end):
                dtop = top_value - right
                dq = values[q] - right
                diff = abs(dtop / 2.0 - dq)
                if diff < half_diff:
                    half_diff = diff
                    right_half = q
                diff = abs(dtop / 5.0 - dq)
                if diff < five_diff:
                    five_diff = diff
                    right_five = q
                if q == top:
                    continue
                denom = (q - top) * np.sqrt(top_value) if top_value > 0 else 0.0
                if denom:
                    shape = (top_value - values[q]) / denom
                    if shape > right_shape:
                        right_shape = shape
                diff = values[q - 1] - values[q]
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
                i += 1
                continue
            if not quantify:
                # MS2 models consume only boundaries. Keep all acceptance
                # tests above, including half/fifth-height sentinel checks.
                out[result_count, 0] = start
                out[result_count, 1] = top
                out[result_count, 2] = end - 1
                result_count += 1
                i += 1
                continue
            dt_left = abs(times[top] - times[left_five])
            dt_right = abs(times[top] - times[right_five])
            symmetry = dt_left / dt_right if dt_left > 0 and dt_right > 0 else 0.0
            hwhm = abs(times[half_id] - times[top])
            sigma = hwhm / np.sqrt(2.0 * np.log(2.0))
            gaussian_area = gaussian_normalize * sigma * np.sqrt(2.0 * np.pi) / 2.0
            real_zero = 0.0
            left_area = 0.0
            right_area = 0.0
            for q in range(start, end - 1):
                real_zero += (values[q] + values[q + 1]) * abs(times[q + 1] - times[q]) / 2.0
                if q == top - 1:
                    left_area = real_zero
                elif q == end - 2:
                    right_area = real_zero - left_area
            real_baseline = real_zero - (left + right) * abs(times[end - 1] - times[start]) / 2.0
            if left <= right:
                left_area -= left * abs(times[top] - times[start])
                right_area -= left * abs(times[end - 1] - times[top])
            else:
                left_area -= right * abs(times[top] - times[start])
                right_area -= right * abs(times[end - 1] - times[top])
            left_similarity = gaussian_area / left_area if gaussian_area >= left_area else left_area / gaussian_area if gaussian_area != 0 else 0.0
            right_similarity = gaussian_area / right_area if gaussian_area >= right_area else right_area / gaussian_area if gaussian_area != 0 else 0.0
            gaussian_similarity = (left_similarity + right_similarity) / 2.0
            ideal_value = (ideal - nonideal) / ideal if ideal else 0.0
            if ideal_value < 0:
                ideal_value = 0.0
            pure = (gaussian_similarity + 1.2 * base_value + 0.8 * symmetry + ideal_value) / 4.0
            if pure < 0:
                pure = 0.0
            elif pure > 1:
                pure = 1.0
            estimated_noise = np.float32(max(1.0, noise / 3.0))
            sn = np.float32(max_height / max(1.0, float(estimated_noise)))
            out[result_count, 0] = start
            out[result_count, 1] = top
            out[result_count, 2] = end - 1
            out[result_count, 3] = np.float32(left)
            out[result_count, 4] = np.float32(top_value)
            out[result_count, 5] = np.float32(right)
            out[result_count, 6] = np.float32(real_baseline * 60.0)
            out[result_count, 7] = np.float32(real_zero * 60.0)
            out[result_count, 8] = np.float32(estimated_noise)
            out[result_count, 9] = np.float32(sn)
            out[result_count, 10] = masses[top]
            result_count += 1
            i += 1
        return out, result_count


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _detect_peaks_kernel(values, masses, times, minimum_datapoints, minimum_amplitude):
        return _detect_peaks_core(values, masses, times, minimum_datapoints,
                                  minimum_amplitude, True)


    @_numba.njit(cache=True, nogil=True, fastmath=False, inline="always")
    def _detect_model_peaks_kernel(values, times, minimum_datapoints, minimum_amplitude, workspace=None):
        return _detect_peaks_core(values, np.empty(0, dtype=np.float64), times,
                                  minimum_datapoints, minimum_amplitude, False, workspace)


def detect_peaks_compiled(values: np.ndarray, masses: np.ndarray, times: np.ndarray,
                          minimum_datapoints: float, minimum_amplitude: float):
    if _numba is None:
        return None
    return _detect_peaks_kernel(
        np.asarray(values, dtype=np.float64),
        np.asarray(masses, dtype=np.float64),
        np.asarray(times, dtype=np.float64),
        float(minimum_datapoints), float(minimum_amplitude),
    )


@compile_scalar
def _background_filter_kernel(
    signal: np.ndarray,
    left: int,
    top: int,
    right: int,
    feature_signal: np.ndarray | None = None,
) -> bool:
    """Literal port of ``GetBackgroundSubtractedPeaks(Chromatogram)``."""
    size = int(signal.size)
    if not (top - 1 >= 0 and top + 1 <= size - 1):
        return False
    if signal[top - 1] <= 0 or signal[top + 1] <= 0:
        return False
    feature_signal = signal if feature_signal is None else feature_signal
    tracking = 10 * (right - left)
    if tracking > 50:
        tracking = 50
    # PeakDetectionResult stores these heights as C# ``float`` before the
    # background-spike filter reads them.
    top_height = np.float32(feature_signal[top])
    left_height = np.float32(feature_signal[left])
    right_height = np.float32(feature_signal[right])
    # The result heights are first rounded to C# Single, then stored in
    # BaseChromatogramPeakFeature's double properties. GetBackgroundSubtractedPeaks
    # subtracts those promoted doubles; only the source values are Single.
    amp_diff = max(float(top_height) - float(left_height),
                   float(top_height) - float(right_height))

    def count_spikes(left_id: int, right_id: int, threshold: float) -> int:
        left_bound = max(int(left_id), 1)
        right_bound = min(int(right_id), size - 2)
        counter = 0
        spike_max: float | None = None
        spike_min: float | None = None
        for i in range(left_bound, right_bound + 1):
            is_top = (
                signal[i - 1] <= signal[i] and signal[i] >= signal[i + 1]
                and (signal[i - 1] != signal[i] or signal[i] != signal[i + 1])
            )
            is_bottom = signal[i - 1] >= signal[i] and signal[i] <= signal[i + 1]
            if is_top:
                spike_max = float(signal[i])
            elif is_bottom:
                spike_min = float(signal[i])
            if spike_max is not None and spike_min is not None:
                if abs(spike_max - spike_min) / 2.0 > threshold:
                    counter += 1
                spike_max = None
                spike_min = None
        return counter

    counter = count_spikes(left - tracking, left, amp_diff / 3.0)
    counter += count_spikes(right, right + tracking, amp_diff / 3.0)
    return counter < 15



if NUMBA_AVAILABLE:
    @_numba.njit(cache=True, nogil=True, fastmath=False)
    def _detect_bin_block_kernel(signals, masses, times, level, minimum_datapoints, minimum_amplitude):
        output = []
        for bin_id in range(signals.shape[0]):
            signal = signals[bin_id]
            max_v = 0.0
            for k in range(signal.shape[0]):
                if signal[k] > max_v:
                    max_v = signal[k]
            if max_v < minimum_amplitude:
                output.append(np.empty((0, 11), dtype=np.float64))
                continue
            smoothed = _moving_average_kernel(signal, level)
            rows, count = _detect_peaks_kernel(smoothed, masses[bin_id], times, minimum_datapoints, minimum_amplitude)
            kept = 0
            for i in range(count):
                if _background_filter_kernel(signal, int(rows[i, 0]), int(rows[i, 1]), int(rows[i, 2]), smoothed):
                    rows[kept, :] = rows[i, :]
                    kept += 1
            output.append(rows[:kept].copy())
        return output


def detect_bin_block(signals, masses, times, level, minimum_datapoints, minimum_amplitude):
    if _numba is None:
        return None
    return _detect_bin_block_kernel(signals, masses, times, int(level), float(minimum_datapoints), float(minimum_amplitude))
