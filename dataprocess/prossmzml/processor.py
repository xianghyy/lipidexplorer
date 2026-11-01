"""Native Python implementation of the MS-DIAL5 LC-MS data path.

The module keeps the existing :class:`MzmlProcessingResult` contract so
rulelib and rerank receive the same feature/MS2 shape.  The code is organized
by the corresponding MS-DIAL5 stages: mzML decoding, mass-slice EICs, VS1
peak detection, MS1 tolerance recalculation, isotope assignment, and DDA
MS2Dec curation. Acquisition-dependent CE assignment and chromatographic
deconvolution are implemented in acquisition.py and ms2_model.py.
"""

from __future__ import annotations

from bisect import bisect_left
from dataclasses import asdict, dataclass, replace
import hashlib
import json
import os
from pathlib import Path
import pickle
import tempfile
from typing import Callable, Sequence

try:
    import numpy as np
except ImportError as exc:  # pragma: no cover - deployment diagnostic
    raise ImportError(
        "The native LipidExplorer mzML backend requires numpy. "
        "Install the project dependencies before using it."
    ) from exc

from ..execution import available_cpus, worker_count

from .contracts import (
    Ms2Peak,
    MzmlFeature,
    MzmlProcessingOptions,
    MzmlProcessingResult,
)
from .reader import MzmlRun, MzmlSpectrum, read_mzml
from .peak_detection import detect_peaks
from .quantitation import recalculate_peak
from .acquisition import acquisition_type, chromatographic_deconvolution, needs_extended_assignment
from .kernels import (
    compile_scalar,
    extract_mass_slice_matrices as _compiled_mass_slice_matrices,
    detect_bin_block as _compiled_detect_bin_block,
    NUMBA_AVAILABLE,
    moving_average as _compiled_moving_average,
    pack_tolerance_spectra as _pack_tolerance_spectra,
    extract_tolerance_trace as _compiled_tolerance_trace,
)


C13_C12 = 1.003354838  # CommonStandard.FormulaGenerator.MassDiffDictionary.C13_C12

# Forked workers inherit these read-only NumPy arrays without serializing the
# full chromatogram matrix.  The worker returns only one bin's detected peaks;
# the parent preserves map order and performs the sequential redundancy pass.
_DETECT_EICS: np.ndarray | None = None
_DETECT_MZ_TRACES: np.ndarray | None = None
_DETECT_TIMES: np.ndarray | None = None
_DETECT_OPTIONS: tuple[float, float, float] | None = None
_DETECT_SCAN_INDICES: tuple[int, ...] | None = None
_DETECT_ION_MODE: str = ""


@dataclass(frozen=True)
class _Ms2WorkerContext:
    index: _Ms2AssignmentIndex
    ms1: tuple[MzmlSpectrum, ...]
    ms1_rt: np.ndarray
    options: MzmlProcessingOptions
    acquisition: str
    tolerance: float


_MS2_CONTEXT: _Ms2WorkerContext | None = None


def _init_ms2_worker(context: _Ms2WorkerContext) -> None:
    global _MS2_CONTEXT
    _MS2_CONTEXT = context


def _init_detection_worker(eics, masses, times, options, scan_indices, ion_mode) -> None:
    # Set state only inside the child. Concurrent callers never swap a shared
    # parent-process context while another job is starting workers.
    global _DETECT_EICS, _DETECT_MZ_TRACES, _DETECT_TIMES
    global _DETECT_OPTIONS, _DETECT_SCAN_INDICES, _DETECT_ION_MODE
    _DETECT_EICS, _DETECT_MZ_TRACES, _DETECT_TIMES = eics, masses, times
    _DETECT_OPTIONS, _DETECT_SCAN_INDICES, _DETECT_ION_MODE = options, scan_indices, ion_mode


def _pool_context():
    import multiprocessing as mp
    import threading
    # Forking after TBB initialization from a different thread is unsafe.
    method = "fork" if threading.current_thread() is threading.main_thread() else "spawn"
    return mp.get_context(method if method in mp.get_all_start_methods() else "spawn")



_Ms2Update = tuple[int, tuple[Ms2Peak, ...]] | None


def _find_ms2_update(
    rt_left: float,
    rt: float,
    rt_right: float,
    ms1_scan: int,
    precursor_mz: float,
    context: _Ms2WorkerContext,
) -> _Ms2Update:
    """Find an MS2 replacement while carrying only scalar feature fields.

    A complete ``MzmlFeature`` can contain the full curated MS2 tuple. Sending
    that object through multiprocessing is especially expensive on the second
    historical assignment pass. This helper keeps the same lookup and curation
    operations but returns only the two fields that can change.
    """
    index = context.index
    ms1 = context.ms1
    if ms1:
        left_scan = _nearest_scan_by_rt(ms1, context.ms1_rt, rt_left)
        top_scan = _nearest_scan_by_rt(ms1, context.ms1_rt, rt)
        right_scan = _nearest_scan_by_rt(ms1, context.ms1_rt, rt_right)
        begin_scan, end_scan = sorted((left_scan, right_scan))
    else:
        top_scan = ms1_scan
        begin_scan = end_scan = top_scan
    tolerance = context.tolerance if precursor_mz <= 500 else precursor_mz * (context.tolerance / 500.0)
    begin = int(np.searchsorted(index.scan_indices, begin_scan, side="left"))
    end = int(np.searchsorted(index.scan_indices, end_scan, side="right"))
    best: MzmlSpectrum | None = None
    best_distance: int | None = None
    for row in range(begin, end):
        if not index.valid_precursor[row] or not index.nonempty[row]:
            continue
        spectrum = index.spectra[row]
        if context.acquisition == "DDA":
            in_window = abs(float(index.precursor_mz[row]) - precursor_mz) < tolerance
        else:
            lower = spectrum.isolation_lower or 0.0
            upper = spectrum.isolation_upper or 0.0
            target = float(index.precursor_mz[row])
            in_window = target - lower <= precursor_mz < target + upper
        if not in_window:
            continue
        distance = abs(int(index.scan_indices[row]) - top_scan)
        if best_distance is None or distance < best_distance:
            best = spectrum
            best_distance = distance
    if best is None:
        return None
    curated = _curate_ms2_peaks(best, precursor_mz, context.options)
    if not curated:
        return None
    return best.index, curated


def _assign_ms2_feature(
    feature: MzmlFeature,
    context: _Ms2WorkerContext,
) -> MzmlFeature:
    update = _find_ms2_update(
        feature.rt_left, feature.rt, feature.rt_right,
        feature.ms1_scan, feature.precursor_mz, context,
    )
    if update is None:
        return feature
    ms2_scan, ms2 = update
    return replace(feature, ms2_scan=ms2_scan, ms2=ms2)


def _assign_ms2_payload_worker(
    payload: tuple[int, float, float, float, int, float],
) -> tuple[int, _Ms2Update]:
    """Process a compact scalar payload in a forked MS2 worker."""
    if _MS2_CONTEXT is None:
        raise RuntimeError("MS2 assignment worker was not initialized")
    position, rt_left, rt, rt_right, ms1_scan, precursor_mz = payload
    return position, _find_ms2_update(
        rt_left, rt, rt_right, ms1_scan, precursor_mz, _MS2_CONTEXT,
    )


def _detect_mass_bin_worker(bin_id: int) -> tuple[int, list[MzmlFeature]]:
    if (_DETECT_EICS is None or _DETECT_MZ_TRACES is None
            or _DETECT_TIMES is None or _DETECT_OPTIONS is None):
        raise RuntimeError("peak detection worker was not initialized")
    minimum_datapoints, minimum_amplitude, smoothing_level = _DETECT_OPTIONS
    signal = _DETECT_EICS[:, bin_id]
    smoothed = _moving_average(signal, int(smoothing_level))
    detected = detect_peaks(
        smoothed, _DETECT_MZ_TRACES[:, bin_id], _DETECT_TIMES,
        minimum_datapoints, minimum_amplitude,
    )
    output: list[MzmlFeature] = []
    for peak in detected:
        left, top, right = peak.left, peak.top, peak.right
        if not _passes_background_filter(signal, left, top, right, feature_signal=smoothed):
            continue
        output.append(MzmlFeature(
            peak_id=-1, precursor_mz=peak.mass,
            rt_left=_csharp_float(_DETECT_TIMES[left]),
            rt=_csharp_float(_DETECT_TIMES[top]),
            rt_right=_csharp_float(_DETECT_TIMES[right]),
            height=peak.height_top, area=peak.area_above_zero,
            area_above_baseline=peak.area_above_baseline,
            signal_to_noise=peak.signal_to_noise,
            estimated_noise=peak.estimated_noise,
            ms1_scan=int(_DETECT_SCAN_INDICES[top]) if _DETECT_SCAN_INDICES is not None else -1,
            ms2_scan=-1, ion_mode=_DETECT_ION_MODE,
        ))
    return bin_id, output




def _csharp_float(value: float) -> float:
    """Round a parameter through the C# ``float`` representation."""
    return float(np.float32(value))


@dataclass(frozen=True)
class _ChromatogramPoint:
    scan_offset: int
    intensity: float
    mz: float


@dataclass(frozen=True)
class _ToleranceTraceIndex:
    spectra: tuple[MzmlSpectrum, ...]
    rts: np.ndarray
    scan_ids: np.ndarray
    mz_values: np.ndarray
    intensity_values: np.ndarray
    offsets: np.ndarray
    sorted_rows: np.ndarray
    monotonic_rt: bool


def _build_tolerance_trace_index(
    spectra: Sequence[MzmlSpectrum],
) -> _ToleranceTraceIndex:
    ordered = tuple(spectra)
    mz_values, intensity_values, offsets, sorted_rows = _pack_tolerance_spectra(ordered)
    rts = np.asarray([spectrum.rt for spectrum in ordered], dtype=np.float64)
    scan_ids = np.asarray([spectrum.index for spectrum in ordered], dtype=np.int64)
    monotonic_rt = bool(np.all(rts[:-1] <= rts[1:])) if len(rts) > 1 else True
    return _ToleranceTraceIndex(
        spectra=ordered,
        rts=rts,
        scan_ids=scan_ids,
        mz_values=mz_values,
        intensity_values=intensity_values,
        offsets=offsets,
        sorted_rows=sorted_rows,
        monotonic_rt=monotonic_rt,
    )


def _validate_options(options: MzmlProcessingOptions) -> None:
    acquisition = acquisition_type(options)
    mode = str(options.ion_mode).strip().lower()
    if mode not in {"positive", "negative"}:
        raise ValueError("MS-DIAL5 LC-MS processing requires ion_mode='Positive' or 'Negative'")
    if acquisition not in {"DDA", "SWATH", "AIF"}:
        raise ValueError("acquisition_type must be DDA, DIA/SWATH or AIF")
    if options.ms2_data_type.lower() not in {"auto", "centroid", "profile"}:
        raise ValueError("ms2_data_type must be Auto, Centroid or Profile")
    if options.ms2_collection_mode.lower() not in {"auto", "single"}:
        raise ValueError("ms2_collection_mode must be auto or single")
    if options.collision_energy_source.lower() not in {"auto", "provider", "precursor"}:
        raise ValueError("collision_energy_source must be auto, provider or precursor")
    if options.ms2_sigma_window <= 0 or options.ms2_average_peak_width <= 0:
        raise ValueError("MS2 model sigma and average peak width must be positive")
    if options.retention_time_begin >= options.retention_time_end:
        raise ValueError("retention_time_begin must be smaller than retention_time_end")
    if options.mass_range_begin >= options.mass_range_end:
        raise ValueError("mass_range_begin must be smaller than mass_range_end")
    if options.ms2_mass_range_begin >= options.ms2_mass_range_end:
        raise ValueError("ms2_mass_range_begin must be smaller than ms2_mass_range_end")
    if options.minimum_amplitude < 0 or options.minimum_datapoints < 1:
        raise ValueError("minimum amplitude must be non-negative and datapoints at least one")
    if options.mass_slice_width <= 0 or options.centroid_ms1_tolerance <= 0:
        raise ValueError("mass slice width and MS1 tolerance must be positive")
    if options.centroid_ms2_tolerance <= 0 or options.smoothing_level < 0:
        raise ValueError("MS2 tolerance must be positive and smoothing level non-negative")
    if options.max_charge_number < 1 or options.num_threads < 1:
        raise ValueError("max charge number and num_threads must be positive")


def _wanted_polarity(options: MzmlProcessingOptions) -> set[str]:
    # RetentionTimeTypedSpectra selects exactly one ScanPolarity and does not
    # treat missing polarity metadata as either positive or negative.
    return {"Positive"} if options.ion_mode.strip().lower() == "positive" else {"Negative"}


def _moving_average_python(values: np.ndarray, level: int) -> np.ndarray:
    """Reference port of CommonStandard.Algorithm.ChromSmoothing.Smoothing."""
    level = int(level)
    n = int(values.size)
    if level <= 0 or n == 0:
        return values.astype(float, copy=True)
    normalization = float((level + 1) ** 2)
    size = n + level * 2 + 2
    work = np.zeros(size, dtype=float)
    source = values.astype(float, copy=False)
    for i in range(size):
        if i < n:
            work[i] += source[i]
        j = i - level - 1
        if 0 <= j < n:
            work[i] -= source[j] * 2.0
        j = i - level * 2 - 2
        if j >= 0:
            work[i] += source[j]
    np.cumsum(work, out=work)
    np.cumsum(work, out=work)
    limit = min(level, n)
    for i in range(limit):
        work[i + level] += source[i] * ((level - i + 1) * (level - i) / 2.0)
    for i in range(limit):
        work[n - 1 - i + level] += source[n - 1 - i] * ((level - i + 1) * (level - i) / 2.0)
    return work[level:level + n] / normalization


def _moving_average(values: np.ndarray, level: int) -> np.ndarray:
    """Run the exact moving-average recurrence in compiled code when present."""
    compiled = _compiled_moving_average(values, int(level))
    if compiled is not None:
        return compiled
    return _moving_average_python(values, level)


def _peak_ranges(
    signal: np.ndarray,
    minimum_amplitude: float,
    minimum_datapoints: int,
    global_noise: float = 0.0,
    feature_signal: np.ndarray | None = None,
) -> list[tuple[int, int, int]]:
    """Port ChroChroChromatogram.DetectPeaks and its edge helpers."""
    n = int(signal.size)
    feature_signal = signal if feature_signal is None else feature_signal
    if n < max(5, minimum_datapoints):
        return []
    first_coeff = np.asarray([-0.2, -0.1, 0.0, 0.1, 0.2])
    second_coeff = np.asarray([0.14285714, -0.07142857, -0.1428571, -0.07142857, 0.14285714])
    # C# uses sum(coeff[j] * signal[i + j - 2]), which is correlation.
    first = np.convolve(signal, first_coeff[::-1], mode="same")
    second = np.convolve(signal, second_coeff[::-1], mode="same")
    first[:2] = first[-2:] = 0.0
    second[:2] = second[-2:] = 0.0
    valid = slice(2, n - 2)
    max_amplitude = float(np.max(np.abs(np.diff(signal[1:-1])))) if n > 3 else 0.0
    max_first = float(np.max(np.abs(first[valid]))) if n > 4 else 0.0
    max_second = float(np.max(np.maximum(-second[valid], 0.0))) if n > 4 else 0.0
    amplitude_candidates = np.abs(np.diff(signal))
    amplitude_candidates = amplitude_candidates[
        (amplitude_candidates < max_amplitude * 0.05) & (amplitude_candidates > 0)
    ]
    slope_candidates = np.abs(first[valid])
    slope_candidates = slope_candidates[
        (slope_candidates < max_first * 0.05) & (slope_candidates > 0)
    ]
    top_candidates = -second[valid]
    top_candidates = top_candidates[
        (top_candidates > 0) & (top_candidates < max_second * 0.05)
    ]
    amplitude_noise = float(np.median(amplitude_candidates)) if amplitude_candidates.size else 0.0001
    slope_noise = float(np.median(slope_candidates)) if slope_candidates.size else 0.0001
    peak_top_noise = float(np.median(top_candidates)) if top_candidates.size else 0.0001
    slope_threshold = slope_noise * 2.0
    high_baseline = float(np.median(feature_signal)) > (float(np.max(feature_signal)) + float(np.min(feature_signal))) * 0.5
    results: list[tuple[int, int, int]] = []
    margin = max(int(minimum_datapoints), 2)
    i = margin
    while i < n - margin:
        if not (first[i] > slope_threshold and first[i + 1] > slope_threshold):
            i += 1
            continue
        start = i
        for j in range(6):
            if i - j - 1 < 0 or signal[i - j] <= signal[i - j - 1]:
                break
            # SearchRealLeftEdge inserts every monotonically increasing point.
            start = i - j - 1
        j = i
        found_top = False
        top_checkpoint = j
        while j + 2 != n - 1 and j + 1 < n:
            j += 1
            if not found_top and (
                (first[j - 1] > 0 and first[j] < 0)
                or (first[j - 1] > 0 and j + 1 < n and first[j + 1] < 0 and second[j] < -peak_top_noise)
            ):
                found_top = True
                top_checkpoint = j
            if not found_top and j - 2 >= 0 and j + 2 < n:
                if signal[j - 2] <= signal[j - 1] and signal[j - 1] <= signal[j] and signal[j] >= signal[j + 1] and signal[j + 1] >= signal[j + 2]:
                    found_top = True
                    top_checkpoint = j
            if not found_top and minimum_datapoints < 1.5 and j - 2 >= 0 and j + 2 < n:
                if (signal[j - 1] <= signal[j] >= signal[j + 1]
                        and (signal[j - 2] <= signal[j - 1] or signal[j + 1] >= signal[j + 2])):
                    found_top = True
                    top_checkpoint = j
            minimum_from_top = 1 if minimum_datapoints <= 3 else minimum_datapoints * 0.5
            if found_top and top_checkpoint + minimum_from_top <= j - 1:
                if first[j] > -slope_threshold:
                    break
                # IsFlat(j - 1, amplitudeNoise).
                if (j - 2 >= 0 and j < n
                        and abs(signal[j - 2] - signal[j - 1]) < amplitude_noise
                        and abs(signal[j - 1] - signal[j]) < amplitude_noise):
                    break
                # IsLargeBottom(j).
                if (j - 2 >= 0 and j + 2 < n
                        and signal[j - 2] >= signal[j - 1]
                        and signal[j - 1] >= signal[j] <= signal[j + 1]
                        and signal[j + 1] <= signal[j + 2]):
                    break
                if (minimum_datapoints < 1.5 and j - 1 >= 0 and j + 1 < n
                        and signal[j - 1] >= signal[j] <= signal[j + 1]
                        and (j - 2 < 0 or signal[j - 2] >= signal[j - 1]
                             or j + 2 >= n or signal[j + 1] <= signal[j + 2])):
                    found_top = True
                    top_checkpoint = j
        # SearchRealRightEdge: correct an edge that is a few samples too far
        # right, or extend it when the decreasing slope continues.
        track = 0
        for k in range(6):
            if j - k - 1 < 0 or signal[j - k] - signal[j - k - 1] <= 0:
                break
            track += 1
        if track:
            j -= track
        else:
            for k in range(6):
                if j + k + 1 >= n or signal[j + k] - signal[j + k + 1] <= 0:
                    break
                track += 1
            j += track
        i = max(i + 1, j)
        if j - start + 1 < minimum_datapoints:
            continue
        end = min(n, j + 1)
        # ShrinkPeakRange is applied to the level-3 chromatogram passed to
        # PeakDetection, while the derivative search above uses its two
        # additional level-1 smoothings.
        top = start + int(np.argmax(feature_signal[start:end]))
        new_start = start
        for k in range(top - 20, start - 1, -1):
            if k - 1 < start:
                break
            if feature_signal[k - 1] >= feature_signal[k]:
                new_start = k
                break
        new_end = end
        for k in range(top + 20, end):
            if k + 1 >= end:
                break
            if feature_signal[k] <= feature_signal[k + 1]:
                new_end = k + 1
                break
        start, end = new_start, new_end
        if end - start < minimum_datapoints:
            continue
        top = start + int(np.argmax(feature_signal[start:end]))
        left_height = feature_signal[top] - feature_signal[start]
        right_height = feature_signal[top] - feature_signal[end - 1]
        min_height = feature_signal[top] - max(feature_signal[start], feature_signal[end - 1])
        max_height = feature_signal[top] - min(feature_signal[start], feature_signal[end - 1])
        if max_height < global_noise or min_height < minimum_amplitude or min_height < amplitude_noise * 4:
            continue
        if high_baseline and min(feature_signal[start], feature_signal[end - 1]) < float(np.median(feature_signal)):
            continue
        results.append((start, top, end - 1))
    # The C# detector advances i to the right edge, but adjacent starts can
    # still overlap after edge correction. Retain the stronger one.
    accepted: list[tuple[int, int, int]] = []
    for candidate in sorted(results, key=lambda item: (-float(signal[item[1]]), item[1])):
        left, _, right = candidate
        if any(not (right < old_left or left > old_right) for old_left, _, old_right in accepted):
            continue
        accepted.append(candidate)
    return sorted(accepted, key=lambda item: item[1])


def _passes_background_filter(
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


def _provider_ms1_range(spectra: Sequence[MzmlSpectrum]) -> tuple[float, float] | None:
    """Mirror IDataProvider.GetMs1Range's per-scan float casts."""
    minima: list[float] = []
    maxima: list[float] = []
    for spectrum in spectra:
        if spectrum.ms_level != 1:
            continue
        mz = np.asarray(spectrum.mz, dtype=float)
        if mz.size == 0:
            continue
        finite = mz[np.isfinite(mz)]
        if finite.size == 0:
            continue
        minima.append(_csharp_float(float(np.min(finite))))
        maxima.append(_csharp_float(float(np.max(finite))))
    if not minima or not maxima:
        return None
    return min(minima), max(maxima)


def _mass_bins(
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
    *,
    observed_spectra: Sequence[MzmlSpectrum] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build sparse MS-DIAL style mass-slice chromatograms.

    ``GetMS1ExtractedChromatogram`` treats the supplied ``MassSliceWidth`` as
    the half width of a slice. A centroid can therefore contribute to nearby
    slice centers. We retain summed intensity per scan/slice and the m/z of
    the strongest centroid, then process each EIC independently.
    """
    width = _csharp_float(options.mass_slice_width)
    # IDataProvider.GetMs1Range supplies the observed MS1 range first; the
    # configured limits only clamp it. This means a run whose lowest observed
    # ion is above the configured lower bound starts its Single mass grid at
    # that observed value, exactly as PeakSpottingCore does.
    # GetMs1Range in MS-DIAL is evaluated on the provider's complete MS1
    # collection, while the chromatogram range only controls which points
    # are emitted into each EIC. Keep those two domains separate: using a
    # shortened RT subset here shifts the Single mass grid and changes which
    # overlapping slices survive redundancy removal.
    range_spectra = observed_spectra if observed_spectra is not None else spectra
    observed_range = _provider_ms1_range(range_spectra)
    if observed_range is not None:
        begin = max(_csharp_float(options.mass_range_begin), observed_range[0])
        end = min(_csharp_float(options.mass_range_end), observed_range[1])
    else:
        begin = _csharp_float(options.mass_range_begin)
        end = _csharp_float(options.mass_range_end)
    # PeakSpottingCore.GetFocusedMassList uses C# Single values and adds
    # MassSliceWidth repeatedly. Reproduce that accumulation instead of
    # computing centers from a double formula; the small float drift changes
    # borderline centroid membership at high m/z.
    begin_single = np.float32(begin)
    step_single = np.float32(width)
    end_single = np.float32(end)
    focused = begin_single
    centers_single: list[np.float32] = []
    while focused <= end_single:
        centers_single.append(focused)
        focused = np.float32(focused + step_single)
    centers = np.asarray(centers_single, dtype=float)
    max_bin = len(centers) - 1
    values: dict[tuple[int, int], list[float]] = {}
    for scan_row, spectrum in enumerate(spectra):
        mz = np.asarray(spectrum.mz, dtype=float)
        intensity = np.asarray(spectrum.intensity, dtype=float)
        size = min(mz.size, intensity.size)
        if size == 0:
            continue
        mz = mz[:size]
        intensity = intensity[:size]
        valid = np.isfinite(mz) & np.isfinite(intensity) & (intensity > 0)
        valid &= (mz >= begin - width) & (mz <= end + width)
        for mass, abundance in zip(mz[valid], intensity[valid]):
            insertion = int(np.searchsorted(centers, float(mass), side="left"))
            first = max(0, insertion - 2)
            last = min(max_bin, insertion + 1)
            for bin_id in range(first, last + 1):
                center_mz = float(centers[bin_id])
                if abs(float(mass) - center_mz) > width:
                    continue
                key = (scan_row, bin_id)
                amount = float(abundance)
                current = values.get(key)
                if current is None:
                    values[key] = [amount, amount, float(mass)]
                else:
                    current[0] += amount
                    if amount > current[1]:
                        current[1] = amount
                        current[2] = float(mass)
    if not values:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty, np.empty(0, dtype=float), np.empty(0, dtype=float), centers
    items = sorted(values.items(), key=lambda item: (item[0][1], item[0][0]))
    rows = np.fromiter((key[0][0] for key in items), dtype=np.int64)
    cols = np.fromiter((key[0][1] for key in items), dtype=np.int64)
    intensities = np.fromiter((value[0] for _, value in items), dtype=float)
    masses = np.fromiter((value[2] for _, value in items), dtype=float)
    return rows, cols, intensities, masses, centers



def _mass_grid(
    options: MzmlProcessingOptions,
    observed_spectra: Sequence[MzmlSpectrum],
) -> np.ndarray:
    """Return the C# Single-precision focused-mass grid."""
    width = _csharp_float(options.mass_slice_width)
    observed_range = _provider_ms1_range(observed_spectra)
    if observed_range is not None:
        begin = max(_csharp_float(options.mass_range_begin), observed_range[0])
        end = min(_csharp_float(options.mass_range_end), observed_range[1])
    else:
        begin = _csharp_float(options.mass_range_begin)
        end = _csharp_float(options.mass_range_end)
    focused = np.float32(begin)
    step = np.float32(width)
    end_single = np.float32(end)
    centers: list[np.float32] = []
    while focused <= end_single:
        centers.append(focused)
        focused = np.float32(focused + step)
    return np.asarray(centers, dtype=float)


def _extract_mass_trace(
    spectra: Sequence[MzmlSpectrum],
    center: float,
    width: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Port Spectrum.RetrieveBin for one focused mass."""
    signal = np.zeros(len(spectra), dtype=float)
    masses = np.full(len(spectra), float(center), dtype=float)
    lower = float(center) - float(width)
    upper = float(center) + float(width)
    for row, spectrum in enumerate(spectra):
        mz = np.asarray(spectrum.mz, dtype=float)
        intensity = np.asarray(spectrum.intensity, dtype=float)
        size = min(mz.size, intensity.size)
        if size == 0:
            continue
        mz = mz[:size]
        intensity = intensity[:size]
        # MS-DIAL's raw provider supplies sorted centroid arrays and uses a
        # lower-bound plus an inclusive upper bound.  Searchsorted preserves
        # that behavior without materializing all mass slices at once.
        left = int(np.searchsorted(mz, lower, side="left"))
        right = int(np.searchsorted(mz, upper, side="right"))
        if right <= left:
            continue
        # Spectrum.RetrieveBin adds centroid intensities sequentially in
        # sorted-array order. NumPy's reduction may use a different summation
        # tree and change low-order bits at feature cutoffs.
        total = 0.0
        for peak_index in range(left, right):
            total += float(intensity[peak_index])
        signal[row] = total
        window = intensity[left:right]
        best = int(np.argmax(window))
        masses[row] = float(mz[left + best])
    return signal, masses


def _features_from_trace(
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
    signal: np.ndarray,
    mass_trace: np.ndarray,
) -> list[MzmlFeature]:
    # Follow the source path: smoothing and peak detection own the datapoint
    # decision; raw nonzero counts are not an equivalent precondition.
    smoothed = _moving_average(signal, options.smoothing_level)
    times = np.asarray([spectrum.rt for spectrum in spectra], dtype=float)
    detected = detect_peaks(
        smoothed, mass_trace, times,
        options.minimum_datapoints, options.minimum_amplitude,
    )
    output: list[MzmlFeature] = []
    for peak in detected:
        left, top, right = peak.left, peak.top, peak.right
        if not _passes_background_filter(signal, left, top, right, feature_signal=smoothed):
            continue
        output.append(MzmlFeature(
            peak_id=-1,
            precursor_mz=peak.mass,
            # PeakDetectionResult stores the three chromatographic axes as
            # C# Single values before constructing ChromXs. Preserve that
            # rounding because tolerance recalculation derives its extraction
            # window from these initial boundaries.
            rt_left=_csharp_float(spectra[left].rt),
            rt=_csharp_float(spectra[top].rt),
            rt_right=_csharp_float(spectra[right].rt),
            height=peak.height_top,
            area=peak.area_above_zero,
            area_above_baseline=peak.area_above_baseline,
            signal_to_noise=peak.signal_to_noise,
            estimated_noise=peak.estimated_noise,
            ms1_scan=spectra[top].index,
            ms2_scan=-1,
            ion_mode=options.ion_mode,
        ))
    return output


def _extract_mass_slice_matrices_python(
    spectra: Sequence[MzmlSpectrum],
    centers: np.ndarray,
    width: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct focused-mass EICs in MS-DIAL's operation order.

    The original ``Spectrum.RetrieveBins`` walks each focused-mass center,
    then each scan, then the sorted centroid array.  The old implementation
    used ``numpy.add.at`` over a vectorized list of overlapping bins.  That is
    mathematically equivalent in most cases, but it changes the order of
    floating point additions and can change a base-peak tie at the detector
    boundary.  The scalar loop below deliberately mirrors the original
    update order while retaining NumPy arrays for storage.
    """
    n_scans, n_centers = len(spectra), len(centers)
    intensities = np.zeros((n_scans, n_centers), dtype=np.float64)
    masses = np.broadcast_to(centers, (n_scans, n_centers)).copy()
    base_intensities = np.zeros((n_scans, n_centers), dtype=np.float64)
    radius = _csharp_float(width)
    if n_centers == 0:
        return intensities, masses

    # A centroid can hit at most four 0.05-Da centers for this backend.  The
    # bounds are found with the same inclusive upper edge as RetrieveBins.
    for row, spectrum in enumerate(spectra):
        mz_values = np.asarray(spectrum.mz, dtype=np.float64)
        intensity_values = np.asarray(spectrum.intensity, dtype=np.float64)
        size = min(mz_values.size, intensity_values.size)
        if size == 0:
            continue
        mz_values = mz_values[:size]
        intensity_values = intensity_values[:size]
        for mass, abundance in zip(mz_values, intensity_values):
            if not (np.isfinite(mass) and np.isfinite(abundance)):
                continue
            if mass < float(centers[0]) - radius or mass > float(centers[-1]) + radius:
                continue
            first = int(np.searchsorted(centers, mass - radius, side="left"))
            last = int(np.searchsorted(centers, mass + radius, side="right"))
            if first >= n_centers or last <= 0:
                continue
            first = max(0, first)
            last = min(n_centers, last)
            for bin_id in range(first, last):
                center = float(centers[bin_id])
                if mass < center - radius or mass > center + radius:
                    continue
                # C# double accumulation and strict base-peak replacement.
                intensities[row, bin_id] += float(abundance)
                if float(abundance) > base_intensities[row, bin_id]:
                    base_intensities[row, bin_id] = float(abundance)
                    masses[row, bin_id] = float(mass)
    return intensities, masses


def _extract_mass_slice_matrices(
    spectra: Sequence[MzmlSpectrum],
    centers: np.ndarray,
    width: float,
    *,
    num_threads: int = 1,
    packed_spectra=None,
) -> tuple[np.ndarray, np.ndarray]:
    """Use the compiled kernel when available, with a reference fallback.

    The compiled implementation keeps the same per-scan/per-centroid/per-bin
    update order as ``_extract_mass_slice_matrices_python``.  The fallback is
    retained for environments that do not install the optional Numba extra.
    """
    compiled = _compiled_mass_slice_matrices(
        spectra, centers, width, num_threads=num_threads, packed_spectra=packed_spectra,
    )
    if compiled is not None:
        return compiled
    return _extract_mass_slice_matrices_python(spectra, centers, width)


def _features_from_mass_grid(
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
    centers: np.ndarray,
    *, packed_spectra=None,
) -> list[MzmlFeature]:
    """Detect peaks in focused-mass order, preserving MS-DIAL redundancy rules."""
    groups: list[list[MzmlFeature]] = []
    eics, mz_traces = _extract_mass_slice_matrices(
        spectra, centers, float(options.mass_slice_width),
        num_threads=options.num_threads,
        packed_spectra=packed_spectra,
    )
    times = np.asarray([spectrum.rt for spectrum in spectra], dtype=float)

    def run(bin_id: int) -> list[MzmlFeature]:
        signal = eics[:, bin_id]
        # MS-DIAL sends every nonempty mass-slice chromatogram through
        # smoothing and peak detection. A raw nonzero-point prefilter is not
        # equivalent: smoothing may expand sparse scans into a qualifying
        # peak, so keep the detector's own post-smoothing datapoint checks.
        smoothed = _moving_average(signal, options.smoothing_level)
        detected = detect_peaks(
            smoothed, mz_traces[:, bin_id], times,
            options.minimum_datapoints, options.minimum_amplitude,
        )
        output: list[MzmlFeature] = []
        for peak in detected:
            left, top, right = peak.left, peak.top, peak.right
            if not _passes_background_filter(signal, left, top, right, feature_signal=smoothed):
                continue
            output.append(MzmlFeature(
                peak_id=-1,
                precursor_mz=peak.mass,
                rt_left=_csharp_float(spectra[left].rt),
                rt=_csharp_float(spectra[top].rt),
                rt_right=_csharp_float(spectra[right].rt),
                height=peak.height_top,
                area=peak.area_above_zero,
                area_above_baseline=peak.area_above_baseline,
                signal_to_noise=peak.signal_to_noise,
                estimated_noise=peak.estimated_noise,
                ms1_scan=spectra[top].index,
                ms2_scan=-1,
                ion_mode=options.ion_mode,
            ))
        return output

    # Only independent bins run concurrently. Blocks carry contiguous traces;
    # workers return compact numeric rows, with no feature-object pickling.
    if NUMBA_AVAILABLE and len(centers):
        from concurrent.futures import ThreadPoolExecutor
        starts = list(range(0, len(centers), 128))
        def detect_block(begin):
            end = min(begin + 128, len(centers))
            return _compiled_detect_bin_block(
                np.ascontiguousarray(eics[:, begin:end].T),
                np.ascontiguousarray(mz_traces[:, begin:end].T), times,
                options.smoothing_level, options.minimum_datapoints, options.minimum_amplitude,
            )
        # Compile once in the caller before starting threads. Results from this
        # first real block are retained, so no sample is calculated twice.
        first = detect_block(starts[0])
        workers = worker_count(options.num_threads, len(starts))
        if workers > 1:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                blocks = [first, *pool.map(detect_block, starts[1:])]
        else:
            blocks = [first, *(detect_block(begin) for begin in starts[1:])]
        detected_groups = []
        for block in blocks:
            for rows in block:
                group = []
                for row in rows:
                    left, top, right = int(row[0]), int(row[1]), int(row[2])
                    group.append(MzmlFeature(
                        peak_id=-1, precursor_mz=float(row[10]),
                        rt_left=_csharp_float(times[left]), rt=_csharp_float(times[top]),
                        rt_right=_csharp_float(times[right]), height=float(row[4]),
                        area=float(row[7]), area_above_baseline=float(row[6]),
                        estimated_noise=float(row[8]), signal_to_noise=float(row[9]),
                        ms1_scan=spectra[top].index, ms2_scan=-1, ion_mode=options.ion_mode,
                    ))
                detected_groups.append(group)
    # Detection is independent per mass slice.  Use forked processes to avoid
    # the GIL; workers inherit the read-only matrices, while map() preserves
    # the exact slice order required by the sequential redundancy cleanup.
    elif options.num_threads > 1 and len(centers) > 1:
        ctx = _pool_context()
        if os.name == 'nt' or ctx.get_start_method() == 'spawn':
            # On Windows / spawn mode, multi-hundred MB array serialization across anonymous
            # pipes triggers Win32 pipe failures (OSError: [Errno 22] Invalid argument).
            # Use multi-threaded execution to share matrices in-process without pipe IPC.
            try:
                from concurrent.futures import ThreadPoolExecutor
                workers = worker_count(options.num_threads, len(centers))
                with ThreadPoolExecutor(max_workers=workers) as pool:
                    detected_groups = list(pool.map(run, range(len(centers)), chunksize=64))
            except Exception:
                detected_groups = [run(i) for i in range(len(centers))]
        else:
            import multiprocessing as mp
            workers = worker_count(options.num_threads, len(centers))
            context_args = (
                eics, mz_traces, times,
                (float(options.minimum_datapoints), float(options.minimum_amplitude), float(options.smoothing_level)),
                tuple(int(spectrum.index) for spectrum in spectra), options.ion_mode,
            )
            # Linux fork inherits initargs copy-on-write; only a spawn fallback
            # serializes them. Never assign worker globals in the parent.
            with ctx.Pool(processes=workers, initializer=_init_detection_worker, initargs=context_args) as pool:
                indexed = pool.map(_detect_mass_bin_worker, range(len(centers)))
            detected_groups = [group for _bin_id, group in indexed]
            del indexed
            import gc
            gc.collect()
    else:
        detected_groups = [run(i) for i in range(len(centers))]
    mass_step = float(np.float32(options.mass_slice_width))
    for current in detected_groups:
        if not current:
            continue
        filtered = _remove_peak_area_redundancy(groups, current, mass_step)
        if filtered:
            groups.append(filtered)
    return [feature for group in groups for feature in group]


def _features_from_chromatograms(
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
    rows: np.ndarray,
    cols: np.ndarray,
    intensities: np.ndarray,
    masses: np.ndarray,
    centers: np.ndarray,
) -> list[MzmlFeature]:
    if rows.size == 0:
        return []
    n_scans = len(spectra)
    unique_bins, starts = np.unique(cols, return_index=True)
    ends = np.r_[starts[1:], cols.size]
    def process_group(group: tuple[int, int, int]) -> list[MzmlFeature]:
        bin_id, begin, end = group
        signal = np.zeros(n_scans, dtype=float)
        mass_trace = np.full(n_scans, float(centers[int(bin_id)]))
        signal[rows[begin:end]] = intensities[begin:end]
        mass_trace[rows[begin:end]] = masses[begin:end]
        # No raw sparsity shortcut: MS-DIAL smooths each mass slice before
        # applying its minimum-datapoint criterion.
        smoothed = _moving_average(signal, options.smoothing_level)
        # PeakDetectionVS1 receives the level-3 chromatogram. Its
        # ChroChroChromatogram then performs the two level-1 smoothings,
        # SimpleMovingAverage baseline, differential coefficients, edge
        # search and peak-shape calculation internally.
        times = np.asarray([spectrum.rt for spectrum in spectra], dtype=float)
        detected = detect_peaks(
            smoothed, mass_trace, times,
            options.minimum_datapoints, options.minimum_amplitude,
        )
        output: list[MzmlFeature] = []
        for peak in detected:
            left, top, right = peak.left, peak.top, peak.right
            # Background filtering uses the raw EIC, matching
            # GetBackgroundSubtractedPeaks(features, chromatogram).
            if not _passes_background_filter(signal, left, top, right, feature_signal=smoothed):
                continue
            output.append(MzmlFeature(
                peak_id=-1,
                precursor_mz=peak.mass,
                rt_left=_csharp_float(spectra[left].rt),
                rt=_csharp_float(spectra[top].rt),
                rt_right=_csharp_float(spectra[right].rt),
                height=peak.height_top,
                area=peak.area_above_zero,
                area_above_baseline=peak.area_above_baseline,
                signal_to_noise=peak.signal_to_noise,
                estimated_noise=peak.estimated_noise,
                ms1_scan=spectra[top].index,
                ms2_scan=-1,
                ion_mode=options.ion_mode,
            ))
        return output

    groups = list(zip(unique_bins.tolist(), starts.tolist(), ends.tolist()))
    def run_group(group: tuple[int, int, int]) -> list[MzmlFeature]:
        return process_group(group)
    if options.num_threads > 1 and len(groups) > 1:
        from concurrent.futures import ThreadPoolExecutor
        import os
        workers = worker_count(options.num_threads, len(groups))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            grouped = list(pool.map(run_group, groups))
    else:
        grouped = [run_group(group) for group in groups]

    # MS-DIAL removes redundancies only against the immediately preceding
    # mass slice, in slice order. This is intentionally not a global
    # m/z/RT deduplication: the overlap and HWHM conditions are part of the
    # original algorithm and affect which representative survives.
    retained_groups: list[list[MzmlFeature]] = []
    for group_features in grouped:
        if not group_features:
            continue
        # MS-DIAL passes the configured ``MassSliceWidth`` float to the
        # redundancy checker. The focused-mass centers themselves are
        # accumulated as C# Single values, so taking a median of adjacent
        # center differences would introduce a different (and drifting)
        # threshold at the end of the grid.
        filtered = _remove_peak_area_redundancy(
            retained_groups, group_features, _csharp_float(options.mass_slice_width),
        )
        if filtered:
            retained_groups.append(filtered)
    return [feature for group in retained_groups for feature in group]




def _remove_peak_area_redundancy(
    previous_groups: list[list[MzmlFeature]],
    current: list[MzmlFeature],
    mass_step: float,
) -> list[MzmlFeature] | None:
    """Direct port of PeakSpottingCore.RemovePeakAreaBeanRedundancy."""
    if not previous_groups:
        return current
    parent = previous_groups[-1]
    i = 0
    while i < len(current):
        j = 0
        removed_current = False
        while j < len(parent):
            parent_feature = parent[j]
            current_feature = current[i]
            if abs(parent_feature.precursor_mz - current_feature.precursor_mz) <= mass_step * 0.5:
                if parent_feature.rt > current_feature.rt:
                    overlapped = parent_feature.rt_left < current_feature.rt
                else:
                    overlapped = current_feature.rt_left < parent_feature.rt
                if overlapped:
                    hwhm = ((parent_feature.rt_right - parent_feature.rt_left)
                            + (current_feature.rt_right - current_feature.rt_left)) * 0.25
                    tolerance = min(hwhm, 0.03)
                    if abs(parent_feature.rt - current_feature.rt) <= tolerance:
                        if current_feature.height > parent_feature.height:
                            parent.pop(j)
                            j -= 1
                        else:
                            current.pop(i)
                            i -= 1
                            removed_current = True
                            break
            j += 1
        if not parent or not current:
            return current
        i += 1
    return current

def _rt_window_indices(
    spectra: Sequence[MzmlSpectrum],
    rt_begin: float,
    rt_end: float,
) -> tuple[int, int]:
    """Find an inclusive RT window in the RT-sorted provider sequence."""
    n = len(spectra)
    if n == 0:
        return 0, 0
    # MS-DIAL's RetentionTimeTypedSpectra is RT sorted. Keep a defensive
    # linear fallback for unusual mzML exporters that do not preserve order.
    sample = min(n, 64)
    monotonic = all(float(spectra[i - 1].rt) <= float(spectra[i].rt)
                    for i in range(1, sample))
    if not monotonic:
        return -1, -1
    lo, hi = 0, n
    while lo < hi:
        mid = (lo + hi) // 2
        if float(spectra[mid].rt) < rt_begin:
            lo = mid + 1
        else:
            hi = mid
    begin = lo
    lo, hi = begin, n
    while lo < hi:
        mid = (lo + hi) // 2
        if float(spectra[mid].rt) <= rt_end:
            lo = mid + 1
        else:
            hi = mid
    return begin, lo


def _extract_tolerance_trace(
    spectra: Sequence[MzmlSpectrum],
    mass: float,
    tolerance: float,
    rt_begin: float,
    rt_end: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract one centroid EIC using MS-DIAL's summed tolerance window."""
    begin, end = _rt_window_indices(spectra, rt_begin, rt_end)
    if begin < 0:
        selected = tuple(s for s in spectra if rt_begin <= float(s.rt) <= rt_end)
    else:
        selected = spectra[begin:end]
    rts = np.asarray([s.rt for s in selected], dtype=float)
    ids = np.asarray([s.index for s in selected], dtype=np.int64)
    values = np.zeros(len(selected), dtype=float)
    lower = float(mass) - float(tolerance)
    upper = float(mass) + float(tolerance)
    for row, spectrum in enumerate(selected):
        mz = np.asarray(spectrum.mz, dtype=float)
        intensity = np.asarray(spectrum.intensity, dtype=float)
        size = min(mz.size, intensity.size)
        if not size:
            continue
        mz = mz[:size]
        intensity = intensity[:size]
        # Raw mzML centroid arrays are sorted in the same way as
        # Spectrum.RetrieveBin. The mask fallback preserves behavior for a
        # non-conforming exporter rather than silently dropping points.
        if size > 1 and bool(np.all(mz[:-1] <= mz[1:])):
            left = int(np.searchsorted(mz, lower, side="left"))
            right = int(np.searchsorted(mz, upper, side="right"))
            total = 0.0
            for peak_index in range(left, right):
                total += float(intensity[peak_index])
            values[row] = total
        else:
            mask = np.isfinite(mz) & np.isfinite(intensity)
            mask &= (mz >= lower) & (mz <= upper)
            total = 0.0
            for peak_index in np.flatnonzero(mask):
                total += float(intensity[int(peak_index)])
            values[row] = total
    return rts, ids, values


def _estimated_noise(raw: np.ndarray, smoothing_level: int) -> float:
    """MS-DIAL GetMinimumNoiseLevel on the detector baseline-corrected trace."""
    smoothed = _moving_average(raw, smoothing_level)
    detector = _moving_average(_moving_average(smoothed, 1), 1)
    baseline = _moving_average(raw, 20)
    corrected = np.maximum(detector - baseline, 0.0)
    ranges: list[float] = []
    for start in range(0, corrected.size, 50):
        chunk = corrected[start:start + 50]
        if chunk.size:
            difference = float(np.max(chunk) - np.min(chunk))
            if difference > 0:
                ranges.append(difference)
    if len(ranges) < 10:
        return 1.0
    # MS-DIAL divides the median range by NoiseFactor=3 before assigning
    # PeakShape.EstimatedNoise.
    ordered = sorted(ranges)
    return max(1.0, float(ordered[len(ordered) // 2]) / 3.0)


def _recalculate_features_by_ms1_tolerance(
    features: Sequence[MzmlFeature],
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
    *, trace_index: _ToleranceTraceIndex | None = None,
) -> list[MzmlFeature]:
    """Port PeakSpottingCore.GetRecalculatedChromPeakFeaturesByMs1MsTolerance."""
    if not features:
        return []
    minimum_datapoints = max(1, int(np.ceil(options.minimum_datapoints)))
    min_datapoint = max(3, int(np.ceil((minimum_datapoints - 1) * 0.5)))
    recalculated: list[MzmlFeature] = []
    trace_index = trace_index or _build_tolerance_trace_index(spectra)
    tolerance = _csharp_float(options.centroid_ms1_tolerance)
    for feature in features:
        peak_width = max(0.0, feature.rt_right - feature.rt_left)
        margin = peak_width * 0.5
        rt_begin = feature.rt_left - margin
        rt_end = feature.rt_right + margin
        begin, end = _rt_window_indices(spectra, rt_begin, rt_end)
        if begin >= 0 and trace_index.monotonic_rt:
            rts = trace_index.rts[begin:end]
            scan_ids = trace_index.scan_ids[begin:end]
            raw = _compiled_tolerance_trace(
                trace_index.mz_values, trace_index.intensity_values,
                trace_index.offsets, trace_index.sorted_rows,
                feature.precursor_mz, tolerance, begin, end,
            )
            if raw is None:
                rts, scan_ids, raw = _extract_tolerance_trace(
                    spectra, feature.precursor_mz, tolerance, rt_begin, rt_end,
                )
        else:
            rts, scan_ids, raw = _extract_tolerance_trace(
                spectra, feature.precursor_mz, tolerance, rt_begin, rt_end,
            )
        if raw.size == 0:
            continue
        smoothed = _moving_average(raw, options.smoothing_level)
        measured = recalculate_peak(
            rts, smoothed, feature.rt_left, feature.rt, feature.rt_right,
            feature.estimated_noise, minimum_datapoints, min_datapoint, options.minimum_amplitude,
        )
        if measured is None:
            continue
        left, max_id, right, height, area_zero, area_baseline, sn, estimated_noise = measured
        result = replace(
            feature,
            precursor_mz=float(feature.precursor_mz),
            rt_left=float(rts[left]),
            rt=float(rts[max_id]),
            rt_right=float(rts[right]),
            height=height,
            area=float(area_zero),
            area_above_baseline=float(area_baseline),
            # PeakShape.SignalToNoise is a C# float field; the recalculation
            # assigns a double quotient back into that field and rounds once.
            signal_to_noise=sn,
            estimated_noise=estimated_noise,
            ms1_scan=int(scan_ids[max_id]),
            # SetMS2RawSpectrumIDs2ChromatogramPeakFeature mutates the same
            # feature and does not clear an earlier valid MS2 ID.
            ms2_scan=feature.ms2_scan,
            ms2=feature.ms2,
            ms1_eic={
                "rt": rts.tolist(), "scan_ids": scan_ids.tolist(),
                "raw_intensity": raw.tolist(), "intensity": smoothed.tolist(),
                "extraction_mz": float(feature.precursor_mz),
                "mass_tolerance_da": float(tolerance),
                "smoothing_level": options.smoothing_level,
                "rt_unit": "min", "integration_indices": [int(left), int(right)],
                "area": float(area_zero), "area_above_baseline": float(area_baseline),
                "area_basis": "above_zero", "source": "native_final_recalculation",
            },
        )
        recalculated.append(result)
    return recalculated


def _final_cleanup(features: Sequence[MzmlFeature], options: MzmlProcessingOptions) -> list[MzmlFeature]:
    """Port PeakSpottingCore.GetFurtherCleanupedChromPeakFeatures."""
    ordered = sorted(features, key=lambda item: (item.precursor_mz, item.rt))
    excluded: set[int] = set()
    tolerance = _csharp_float(options.centroid_ms1_tolerance) * 0.5
    for i, target in enumerate(ordered):
        for j in range(i + 1, len(ordered)):
            searched = ordered[j]
            if searched.precursor_mz - target.precursor_mz > tolerance:
                break
            if abs(target.rt - searched.rt) >= 0.03:
                continue
            if target.height > searched.height:
                excluded.add(j)
            else:
                excluded.add(i)
    return [item for i, item in enumerate(ordered) if i not in excluded]


def _nominal_alkane_profile(mass: float, max_trace: int = 15) -> np.ndarray:
    """IsotopeCalculator C/H path, including UInt64 arithmetic and summation."""
    from .isotope_profile import alkane_nominal_profile
    return np.asarray(alkane_nominal_profile(max(1, int(mass / 14.0)), max_trace + 1))


def _assign_isotopes_reference(features: list[MzmlFeature], options: MzmlProcessingOptions) -> list[MzmlFeature]:
    """Port ``IsotopeEstimator.Process`` including charge and isotope traces."""
    if not features:
        return features
    ordered = sorted(features, key=lambda item: item.precursor_mz)
    weights = [-1] * len(ordered)
    c13_c12 = C13_C12
    br81_br79 = 1.9979535
    x_margin_candidates = 0.25
    x_margin_trace = _csharp_float(0.06)
    max_trace = 15
    centroid_tolerance = _csharp_float(options.centroid_ms1_tolerance)
    ppm = abs(round(((200.0 + centroid_tolerance) - 200.0) / 200.0 * 1e6, 4))

    def tolerance_for(mass: float) -> float:
        # IsotopeEstimator uses PpmCalculator (rounded to 4 decimals), casts
        # the converted mass window back to Single, then applies the original
        # Single tolerance as a lower bound.
        accuracy = float(np.float32(abs(float(mass)) * ppm / 1e6))
        return max(centroid_tolerance, accuracy)

    for mono_index, mono in enumerate(ordered):
        if weights[mono_index] >= 0:
            continue
        focused_mass = float(mono.precursor_mz)
        focused_rt = float(mono.rt)
        tolerance = tolerance_for(focused_mass)
        # This is the contiguous candidate list passed to EstimateIsotopes in
        # the C# implementation. It is sorted by m/z and excludes used peaks.
        local_indices = [mono_index]
        for index in range(mono_index + 1, len(ordered)):
            candidate = ordered[index]
            if candidate.precursor_mz <= focused_mass:
                continue
            if candidate.precursor_mz > focused_mass + 8.1:
                break
            if candidate.rt < focused_rt - x_margin_candidates or candidate.rt > focused_rt + x_margin_candidates:
                continue
            if weights[index] >= 0:
                continue
            local_indices.append(index)
        local = [ordered[index] for index in local_indices]
        weights[mono_index] = 0

        charge = 1
        # Charge is inferred from the first candidate up to M+1+tolerance;
        # the high-charge tie correction is copied from IsotopeEstimator.
        for j in range(1, len(local)):
            isotope = local[j]
            if isotope.precursor_mz > focused_mass + c13_c12 + tolerance:
                break
            diff_x = abs(focused_rt - float(isotope.rt))
            for candidate_charge in range(int(options.max_charge_number), 0, -1):
                expected = focused_mass + c13_c12 / candidate_charge
                diff = abs(expected - float(isotope.precursor_mz))
                if diff >= tolerance or diff_x >= x_margin_trace:
                    continue
                charge = candidate_charge
                if candidate_charge <= 3:
                    break
                if candidate_charge in (4, 5):
                    next_diff = abs(focused_mass + c13_c12 / (candidate_charge - 1) - float(isotope.precursor_mz))
                    if diff > next_diff:
                        charge = candidate_charge - 1
                    break
                next_diff = abs(focused_mass + c13_c12 / (candidate_charge - 1) - float(isotope.precursor_mz))
                if diff > next_diff:
                    charge = candidate_charge - 1
                    diff = next_diff
                    next_diff = abs(focused_mass + c13_c12 / (candidate_charge - 2) - float(isotope.precursor_mz))
                    if diff > next_diff:
                        charge = candidate_charge - 2
                break
            if charge != 1:
                break

        class _Temp:
            __slots__ = ("mz", "mz_clbr", "intensity", "local_index")
            def __init__(self, mz: float, intensity: float, local_index: int, mz_clbr: float | None = None):
                self.mz = mz
                self.mz_clbr = mz if mz_clbr is None else mz_clbr
                self.intensity = intensity
                self.local_index = local_index

        temps: list[_Temp | None] = [None] * (max_trace + 1)
        temps[0] = _Temp(focused_mass, float(mono.height), 0)
        for i in range(1, max_trace + 1):
            predicted = focused_mass + i * c13_c12 / charge
            clbr = predicted if i % 2 == 0 else focused_mass + i * br81_br79 * 0.5 / charge
            temps[i] = _Temp(predicted, 0.0, -1, clbr)

        reminder = 1
        mz_focused = focused_mass
        x_focused = focused_rt
        finished = False
        for i in range(1, max_trace + 1):
            predicted = mz_focused + c13_c12 / charge
            predicted_clbr = mz_focused + br81_br79 * 0.5 / charge
            for j in range(reminder, len(local)):
                isotope = local[j]
                isotope_mz = float(isotope.precursor_mz)
                diff_mz = abs(predicted - isotope_mz)
                diff_clbr = abs(predicted_clbr - isotope_mz)
                diff_x = abs(x_focused - float(isotope.rt))
                if diff_x < x_margin_trace and (diff_mz < tolerance or
                        (options.consider_br_cl_isotopes and i % 2 == 0 and diff_clbr < tolerance)):
                    current = temps[i]
                    if current is None or current.local_index < 0:
                        temps[i] = _Temp(isotope_mz, float(isotope.height), j)
                        x_focused = float(isotope.rt)
                        mz_focused = isotope_mz
                    elif abs(current.mz - predicted) > abs(isotope_mz - predicted):
                        temps[i] = _Temp(isotope_mz, float(isotope.height), j)
                        x_focused = float(isotope.rt)
                        mz_focused = isotope_mz
                elif isotope_mz >= predicted + tolerance:
                    # IsotopeEstimator tests the missing PeakID sentinel, not
                    # a null object. Every trace slot is already initialized.
                    if j == len(local) - 1:
                        break
                    reminder = j
                    if temps[i - 1].local_index == -1 and temps[i].local_index == -1:
                        finished = True
                    elif temps[i].local_index == -1:
                        mz_focused += c13_c12 / charge
                    break
            if finished:
                break

        mono_mass = focused_mass * charge
        simulated = _nominal_alkane_profile(mono_mass, max_trace) if mono_mass > 800.0 else None
        isotope_detected = False
        for i in range(1, max_trace + 1):
            current = temps[i]
            if current is None or current.local_index < 0:
                continue
            previous = temps[i - 1]
            if previous is None or current is None:
                break
            if mono_mass <= 800.0:
                if float(previous.intensity) > float(current.intensity) or options.consider_br_cl_isotopes:
                    global_index = local_indices[current.local_index]
                    weights[global_index] = i
                    isotope_detected = True
                else:
                    break
            else:
                if previous.intensity <= 0:
                    break
                expected_ratio = float(current.intensity) / float(previous.intensity)
                sim_ratio = float(simulated[i]) / float(simulated[i - 1]) if simulated is not None and simulated[i - 1] > 0 else 0.0
                if abs(expected_ratio - sim_ratio) < 5.0:
                    global_index = local_indices[current.local_index]
                    weights[global_index] = i
                    isotope_detected = True
                else:
                    break
        if not isotope_detected:
            # C# resets the mono charge to one; charge is not part of the
            # LipidExplorer contract, so the equivalent observable is weight 0.
            weights[mono_index] = 0

    by_identity = {id(feature): weight for feature, weight in zip(ordered, weights)}
    return [replace(feature, isotope_weight_number=max(0, by_identity.get(id(feature), 0))) for feature in features]


def _assign_isotopes(features: list[MzmlFeature], options: MzmlProcessingOptions) -> list[MzmlFeature]:
    if not features or not NUMBA_AVAILABLE:
        return _assign_isotopes_reference(features, options)
    ordered = sorted(features, key=lambda item: item.precursor_mz)
    values = np.asarray([(f.precursor_mz, f.rt, f.height) for f in ordered], dtype=np.float64)
    charge = int(options.max_charge_number)
    tolerance = _csharp_float(options.centroid_ms1_tolerance)
    # Bound temporary storage and retain the original Python behavior for
    # nonfinite values, unusual charges or masses outside normal LC-MS input.
    if (not np.all(np.isfinite(values)) or not np.isfinite(tolerance)
            or charge < 1 or charge > 32 or np.max(np.abs(values[:, 0])) * charge > 140000.):
        return _assign_isotopes_reference(features, options)
    from .isotope_assignment import assign_weights
    from .isotope_profile import alkane_nominal_profile
    carbons = set()
    for mass in values[:, 0]:
        for candidate_charge in range(1, charge + 1):
            mono_mass = float(mass) * candidate_charge
            if mono_mass > 800.0:
                carbons.add(max(1, int(mono_mass / 14.0)))
    profiles = np.zeros((max(carbons, default=0) + 1, 16), dtype=np.float64)
    for carbon in sorted(carbons):
        profiles[carbon] = alkane_nominal_profile(carbon, 16)
    ppm = abs(round(((200.0 + tolerance) - 200.0) / 200.0 * 1e6, 4))
    weights = assign_weights(values, tolerance, ppm, charge, options.consider_br_cl_isotopes, profiles)
    by_identity = {id(f): max(0, int(weight)) for f, weight in zip(ordered, weights)}
    return [replace(f, isotope_weight_number=by_identity[id(f)]) for f in features]


def _curate_ms2_peaks(
    spectrum: MzmlSpectrum,
    precursor_mz: float,
    options: MzmlProcessingOptions,
) -> tuple[Ms2Peak, ...]:
    """Port ``Ms2Dec.GetMS2DecResult`` for the DDA/raw-spectrum branch.

    MS-DIAL first applies the configured MS2 m/z range and amplitude cutoff,
    then requires intensity strictly above ``max(top*relative, absolute, .1)``
    and optionally removes ions more than ``KeptIsotopeRange`` above the
    precursor.  The returned order is the original sorted centroid order.
    """
    mz = np.asarray(spectrum.mz, dtype=np.float64)
    intensity = np.asarray(spectrum.intensity, dtype=np.float64)
    size = min(mz.size, intensity.size)
    if size == 0:
        return ()
    mz = mz[:size]
    intensity = intensity[:size]
    finite = np.isfinite(mz) & np.isfinite(intensity)
    in_range = finite & (mz >= _csharp_float(options.ms2_mass_range_begin)) & (mz <= _csharp_float(options.ms2_mass_range_end))
    if not np.any(in_range):
        return ()
    # Ms2Dec's intensityTop is computed from the complete raw spectrum, while
    # GetCentroidMassSpectra applies the cutoff only inside the m/z range.
    raw_top = float(np.max(intensity[finite])) if np.any(finite) else 0.0
    initial_cutoff = max(float(np.float32(np.float32(raw_top) * np.float32(options.ms2_relative_amplitude_cutoff))),
                         _csharp_float(options.ms2_amplitude_cutoff))
    profile = options.ms2_data_type.lower() == "profile" or (
        options.ms2_data_type.lower() == "auto" and spectrum.centroided is False)
    if profile:
        from .centroiding import centroid_profile
        mz, intensity = centroid_profile(mz[in_range], intensity[in_range], initial_cutoff)
        size = len(mz)
        selected = np.ones(size, dtype=bool)
    else:
        selected = in_range & (intensity > initial_cutoff)
    if not np.any(selected):
        return ()
    amplitude_top = float(np.max(intensity[selected]))
    final_cutoff = max(
        amplitude_top * _csharp_float(options.ms2_relative_amplitude_cutoff),
        _csharp_float(options.ms2_amplitude_cutoff),
        0.1,
    )
    selected &= intensity > final_cutoff
    if options.remove_after_precursor:
        selected &= mz <= float(precursor_mz) + _csharp_float(options.kept_isotope_range)
    # This option reproduces a separate legacy export quirk. The normal
    # MS-DIAL5 provider-compatible path has already dropped the terminal raw
    # centroid before curation; leave this disabled for source parity.
    if options.ms2_terminal_point_compat and size and bool(selected[-1]):
        selected[-1] = False
    return tuple(
        Ms2Peak(float(mass), float(abundance))
        for mass, abundance in zip(mz[selected], intensity[selected])
    )


@dataclass(frozen=True)
class _Ms2AssignmentIndex:
    """Read-only MS2 lookup arrays preserving the provider sequence order."""

    spectra: tuple[MzmlSpectrum, ...]
    scan_indices: np.ndarray
    precursor_mz: np.ndarray
    valid_precursor: np.ndarray
    nonempty: np.ndarray
    sorted_by_scan: bool


def _nearest_scan_by_rt(
    ms1: Sequence[MzmlSpectrum],
    rt_values: Sequence[float],
    target: float,
) -> int:
    """Return the same nearest scan as ``Enumerable.Min`` on RT-sorted MS1.

    ``min`` keeps the first item on an equal-distance tie.  ``bisect_left``
    therefore compares the item immediately to the left first and uses ``<=``
    for the tie, preserving the stable provider order.  A non-finite target
    or a non-monotonic RT sequence falls back to the reference scan.
    """
    if not ms1:
        return -1
    value = float(target)
    if not np.isfinite(value):
        return min(ms1, key=lambda item: abs(float(item.rt) - value)).index
    position = bisect_left(rt_values, value)
    if position <= 0:
        return ms1[0].index
    if position >= len(ms1):
        last_value = float(rt_values[-1])
        return ms1[bisect_left(rt_values, last_value)].index
    left = position - 1
    right = position
    left_value = float(rt_values[left])
    right_value = float(rt_values[right])
    left_distance = abs(left_value - value)
    right_distance = abs(right_value - value)
    if left_distance <= right_distance:
        # Enumerable.Min keeps the first element of a tied RT group.
        return ms1[bisect_left(rt_values, left_value)].index
    return ms1[right].index


def _build_ms2_assignment_index(ms2: Sequence[MzmlSpectrum]) -> _Ms2AssignmentIndex:
    spectra = tuple(ms2)
    scan_indices = np.asarray([int(spectrum.index) for spectrum in spectra], dtype=np.int64)
    precursor = np.empty(len(spectra), dtype=np.float64)
    valid = np.zeros(len(spectra), dtype=bool)
    nonempty = np.zeros(len(spectra), dtype=bool)
    for row, spectrum in enumerate(spectra):
        value = spectrum.precursor_mz
        if value is not None:
            precursor[row] = float(value)
            # The reference comparison naturally rejects NaN; retain that
            # behavior in the indexed path.
            valid[row] = bool(np.isfinite(precursor[row]))
        else:
            precursor[row] = np.nan
        nonempty[row] = min(len(spectrum.mz), len(spectrum.intensity)) > 0
    sorted_by_scan = bool(np.all(scan_indices[:-1] <= scan_indices[1:])) if len(scan_indices) > 1 else True
    return _Ms2AssignmentIndex(
        spectra=spectra,
        scan_indices=scan_indices,
        precursor_mz=precursor,
        valid_precursor=valid,
        nonempty=nonempty,
        sorted_by_scan=sorted_by_scan,
    )


def _build_ms2_worker_context(
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
) -> _Ms2WorkerContext | None:
    """Build the read-only MS2 lookup state once per mzML run.

    ``process_single`` assigns MS2 before and after the MS1 tolerance
    recalculation. The two assignments must remain separate, but their scan
    filters, RT array, and precursor index are identical and can be reused.
    ``None`` keeps the original reference path for empty or non-monotonic
    inputs.
    """
    wanted = _wanted_polarity(options)
    ms1 = tuple(s for s in spectra if s.ms_level == 1 and s.polarity in wanted)
    ms2 = tuple(s for s in spectra if s.ms_level == 2 and s.polarity in wanted)
    if not ms2:
        return None
    ms1_rt = np.asarray([float(spectrum.rt) for spectrum in ms1], dtype=np.float64)
    ms1_monotonic = bool(np.all(ms1_rt[:-1] <= ms1_rt[1:])) if len(ms1_rt) > 1 else True
    index = _build_ms2_assignment_index(ms2)
    if not ms1_monotonic or not index.sorted_by_scan:
        return None
    return _Ms2WorkerContext(
        index=index,
        ms1=ms1,
        ms1_rt=ms1_rt,
        options=options,
        acquisition=str(options.acquisition_type).upper(),
        tolerance=_csharp_float(options.centroid_ms2_tolerance),
    )


@compile_scalar
def _nearest_rt_scan_scalar(times, scans, value):
    position = np.searchsorted(times, value, side="left")
    if position <= 0:
        return scans[0]
    if position >= len(times):
        return scans[np.searchsorted(times, times[-1], side="left")]
    left = position - 1
    if abs(times[left] - value) <= abs(times[position] - value):
        return scans[np.searchsorted(times, times[left], side="left")]
    return scans[position]


@compile_scalar
def _select_dda_ms2_rows_scalar(values, fallback_scans, ms1_times, ms1_scans,
                               ms2_scans, precursor, valid, nonempty, tolerance):
    """Original indexed scan selection, without per-feature Python dispatch."""
    result = np.full(len(values), -1, dtype=np.int64)
    for i in range(len(values)):
        left_rt, top_rt, right_rt, mass = values[i]
        if len(ms1_times):
            left = _nearest_rt_scan_scalar(ms1_times, ms1_scans, left_rt)
            top = _nearest_rt_scan_scalar(ms1_times, ms1_scans, top_rt)
            right = _nearest_rt_scan_scalar(ms1_times, ms1_scans, right_rt)
        else:
            left = top = right = fallback_scans[i]
        begin = np.searchsorted(ms2_scans, min(left, right), side="left")
        end = np.searchsorted(ms2_scans, max(left, right), side="right")
        accuracy = tolerance if mass <= 500.0 else mass * (tolerance / 500.0)
        best_distance = 0
        for row in range(begin, end):
            if not valid[row] or not nonempty[row]:
                continue
            if not abs(precursor[row] - mass) < accuracy:
                continue
            distance = abs(ms2_scans[row] - top)
            if result[i] < 0 or distance < best_distance:
                best_distance = distance
                result[i] = row
    return result


def _attach_dda_ms2_compiled(features, context, curation):
    if not NUMBA_AVAILABLE or context.acquisition != "DDA":
        return None
    values = np.asarray([(f.rt_left, f.rt, f.rt_right, f.precursor_mz)
                         for f in features], dtype=np.float64)
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(context.ms1_rt)):
        return None
    fallback = np.asarray([f.ms1_scan for f in features], dtype=np.int64)
    ms1_scans = np.asarray([s.index for s in context.ms1], dtype=np.int64)
    index = context.index
    # Scalar Python subtracts arbitrary-size integers. Only use int64
    # subtraction when every possible scan distance is representable.
    scans = [int(x) for x in index.scan_indices]
    scans.extend(int(x) for x in (ms1_scans if len(ms1_scans) else fallback))
    if scans and max(scans) - min(scans) > np.iinfo(np.int64).max:
        return None
    rows = _select_dda_ms2_rows_scalar(values, fallback, context.ms1_rt, ms1_scans,
        index.scan_indices, index.precursor_mz, index.valid_precursor,
        index.nonempty, context.tolerance)
    if curation is None:
        from .acquisition import Ms2CurationIndex
        curation = Ms2CurationIndex(context.options)
    output = list(features)
    for i, row in enumerate(rows):
        if row < 0:
            continue
        spectrum = index.spectra[row]
        peaks = curation.curate(spectrum, features[i].precursor_mz)
        if peaks:
            output[i] = replace(features[i], ms2_scan=spectrum.index, ms2=peaks)
    return output


def _attach_ms2_reference(
    features: list[MzmlFeature],
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
) -> list[MzmlFeature]:
    """Reference implementation retained for unsafe/non-monotonic inputs."""
    if not features:
        return features
    wanted = _wanted_polarity(options)
    ms1 = [s for s in spectra if s.ms_level == 1 and s.polarity in wanted]
    ms2 = [s for s in spectra if s.ms_level == 2 and s.polarity in wanted]

    def ms2_tolerance(mass: float) -> float:
        ms2_tolerance = _csharp_float(options.centroid_ms2_tolerance)
        ppm = abs(ms2_tolerance) / 500.0 * 1e6
        return ms2_tolerance if mass <= 500 else mass * ppm * 1e-6

    result: list[MzmlFeature] = []
    for feature in features:
        if ms1:
            left_scan = min(ms1, key=lambda item: abs(float(item.rt) - feature.rt_left)).index
            top_scan = min(ms1, key=lambda item: abs(float(item.rt) - feature.rt)).index
            right_scan = min(ms1, key=lambda item: abs(float(item.rt) - feature.rt_right)).index
            begin_scan, end_scan = sorted((left_scan, right_scan))
        else:
            top_scan = feature.ms1_scan
            begin_scan = end_scan = top_scan
        tolerance = ms2_tolerance(feature.precursor_mz)
        best: MzmlSpectrum | None = None
        best_distance: int | None = None
        for spectrum in ms2:
            if spectrum.index < begin_scan or spectrum.index > end_scan:
                continue
            if spectrum.precursor_mz is None:
                continue
            if str(options.acquisition_type).upper() == "DDA":
                in_window = abs(float(spectrum.precursor_mz) - feature.precursor_mz) < tolerance
            else:
                lower = spectrum.isolation_lower or 0.0
                upper = spectrum.isolation_upper or 0.0
                target = float(spectrum.precursor_mz)
                in_window = target - lower <= feature.precursor_mz < target + upper
            if not in_window:
                continue
            if min(len(spectrum.mz), len(spectrum.intensity)) == 0:
                continue
            distance = abs(spectrum.index - top_scan)
            if best_distance is None or distance < best_distance:
                best = spectrum
                best_distance = distance
        if best is None:
            result.append(feature)
            continue
        curated = _curate_ms2_peaks(best, feature.precursor_mz, options)
        if not curated:
            result.append(feature)
            continue
        result.append(replace(feature, ms2_scan=best.index, ms2=curated))
    return result


def _open_ms2_pool(
    context: _Ms2WorkerContext | None,
    options: MzmlProcessingOptions,
    feature_count: int,
):
    """Fork one MS2 pool after the read-only context has been assembled."""
    if context is None or options.num_threads <= 1 or feature_count <= 1:
        return None
    import multiprocessing as mp
    import os

    workers = worker_count(options.num_threads, feature_count)
    try:
        return _pool_context().Pool(
            processes=workers, initializer=_init_ms2_worker, initargs=(context,),
        )
    except (AttributeError, OSError, ValueError):
        return None


def _close_ms2_pool(pool) -> None:
    if pool is not None:
        pool.close()
        pool.join()


def _compact_ms2_payloads(
    features: Sequence[MzmlFeature],
) -> list[tuple[int, float, float, float, int, float]]:
    return [
        (
            position, feature.rt_left, feature.rt, feature.rt_right,
            feature.ms1_scan, feature.precursor_mz,
        )
        for position, feature in enumerate(features)
    ]


def _apply_ms2_updates(
    features: list[MzmlFeature],
    indexed: Sequence[tuple[int, _Ms2Update]],
) -> list[MzmlFeature]:
    result = list(features)
    for position, update in indexed:
        if update is None:
            continue
        ms2_scan, ms2 = update
        result[position] = replace(result[position], ms2_scan=ms2_scan, ms2=ms2)
    return result


def _attach_ms2(
    features: list[MzmlFeature],
    spectra: Sequence[MzmlSpectrum],
    options: MzmlProcessingOptions,
    *,
    context: _Ms2WorkerContext | None = None,
    pool=None,
    curation=None,
) -> list[MzmlFeature]:
    """Assign and curate MS2 with bounded, deterministic parallel lookup.

    ``context`` is reusable between the two historical assignment passes.
    When ``pool`` is supplied, the same forked workers are reused as well.
    Workers receive only scalar feature fields and return only an optional
    ``(ms2_scan, ms2_peaks)`` replacement, so the parent retains all other
    feature fields and exact first-on-tie ordering.
    """
    if not features:
        return features
    if needs_extended_assignment(spectra, options):
        from .acquisition import assign_ms2
        return assign_ms2(features, spectra, options, curation=curation)
    context = context or _build_ms2_worker_context(spectra, options)
    if context is None:
        return _attach_ms2_reference(features, spectra, options)
    compiled = _attach_dda_ms2_compiled(features, context, curation)
    if compiled is not None:
        return compiled

    # Every feature is independent. ``Pool.map`` is ordered, so process
    # scheduling cannot change feature order or any strict first-on-tie choice.
    active_pool = pool
    created_pool = False
    if active_pool is None and options.num_threads > 1 and len(features) > 1:
        active_pool = _open_ms2_pool(context, options, len(features))
        created_pool = active_pool is not None
    if active_pool is not None:
        try:
            indexed = active_pool.map(
                _assign_ms2_payload_worker, _compact_ms2_payloads(features),
            )
            return _apply_ms2_updates(features, indexed)
        except (AttributeError, OSError, ValueError):
            # Platforms without fork use the exact same deterministic serial
            # helper rather than falling back to an approximate implementation.
            pass
        finally:
            if created_pool:
                _close_ms2_pool(active_pool)

    return [_assign_ms2_feature(feature, context) for feature in features]


class NativeMzmlProcessor:
    """Pure Python replacement for the single-file MS-DIAL processing call."""

    def process_single(
        self,
        mzml_path: str | Path,
        options: MzmlProcessingOptions | None = None,
        progress: Callable[[int], None] | None = None,
        *, _trace_contexts: dict[str, _ToleranceTraceIndex] | None = None,
    ) -> MzmlProcessingResult:
        opts = options or MzmlProcessingOptions()
        _validate_options(opts)
        opts = replace(opts, num_threads=worker_count(opts.num_threads))
        run = read_mzml(mzml_path, msdial_provider_compat=True)
        if _trace_contexts is not None and run.polarity == "Mixed":
            raise ValueError("alignment inputs must contain one polarity per file")
        # RetentionTimeTypedSpectra applies LINQ OrderBy(ScanStartTime), a
        # stable sort. Keep original scan indices while matching the provider's
        # RT order for binary range searches, EICs, and MS2 assignment.
        from .acquisition import prepare_collision_energies
        spectra = tuple(sorted(prepare_collision_energies(run.spectra, opts), key=lambda spectrum: spectrum.rt))
        wanted = _wanted_polarity(opts)
        all_ms1 = tuple(
            spectrum for spectrum in spectra
            if spectrum.is_ms1 and spectrum.polarity in wanted
        )
        ms1 = tuple(
            spectrum for spectrum in all_ms1
            if _csharp_float(opts.retention_time_begin) <= spectrum.rt <= _csharp_float(opts.retention_time_end)
        )
        if not ms1:
            return MzmlProcessingResult(str(Path(mzml_path).resolve()), ())
        # The official provider first computes the observed MS1 range over
        # the entire file, then clamps it by the configured mass range. The
        # RT range below affects chromatogram points, not this grid.
        effective_begin = _csharp_float(opts.mass_range_begin)
        effective_end = _csharp_float(opts.mass_range_end)
        if effective_begin >= effective_end:
            return MzmlProcessingResult(str(Path(mzml_path).resolve()), ())
        opts = replace(opts, mass_range_begin=effective_begin, mass_range_end=effective_end)
        if progress:
            progress(10)
        centers = _mass_grid(opts, all_ms1)
        if progress:
            progress(55)
        # The provider computes the mass grid from the complete MS1 range;
        # chromatogram points themselves are restricted to the requested RT
        # range, exactly as GetMS1ExtractedChromatograms receives it.
        # One full MS1 packing is shared by mass slices, tolerance
        # recalculation and alignment gap filling. RT clipping uses views and
        # rebased offsets; each kernel retains its original accumulation order.
        trace_index = _build_tolerance_trace_index(all_ms1)
        packed_ms1 = None
        if trace_index.monotonic_rt:
            first = int(np.searchsorted(trace_index.rts, _csharp_float(opts.retention_time_begin), side='left'))
            last = int(np.searchsorted(trace_index.rts, _csharp_float(opts.retention_time_end), side='right'))
            begin, end = int(trace_index.offsets[first]), int(trace_index.offsets[last])
            packed_ms1 = (trace_index.mz_values[begin:end], trace_index.intensity_values[begin:end],
                          trace_index.offsets[first:last+1] - begin)
        features = _features_from_mass_grid(ms1, opts, centers, packed_spectra=packed_ms1)
        # Official PeakSpottingCore assigns the nearest MS2 before the MS1
        # tolerance recalculation. This assignment is retained if the refined
        # window no longer contains a scan.
        # Both assignments share lookup and curation state. The compiled DDA
        # selector works on arrays; the original worker path remains available
        # for unsupported inputs and installations without Numba. Recalculated
        # MS1 boundaries still require the original second assignment.
        ms2_context = _build_ms2_worker_context(spectra, opts)
        extended_ms2 = needs_extended_assignment(spectra, opts)
        from .acquisition import Ms2CurationIndex
        ms2_curation = Ms2CurationIndex(opts)
        ms2_pool = (None if extended_ms2 or NUMBA_AVAILABLE
                    else _open_ms2_pool(ms2_context, opts, len(features)))
        try:
            features = _attach_ms2(
                features, spectra, opts, context=ms2_context, pool=ms2_pool, curation=ms2_curation,
            )
            # MS-DIAL recalculates every candidate against a fresh EIC at the
            # centroid tolerance before its final cleanup. This step is what
            # removes slice duplicates and fixes RT edges/area/height.
            # Recalculation uses RawSpectra.LoadMs1Spectrums() without the
            # initial ChromatogramRange clip. A widened peak window may therefore
            # include scans just outside the configured 0--20 min detection range,
            # exactly as PeakSpottingCore does.
            features = _recalculate_features_by_ms1_tolerance(features, all_ms1, opts, trace_index=trace_index)
            if _trace_contexts is not None:
                _trace_contexts[str(Path(mzml_path).resolve())] = trace_index
            # The recalculated setter may replace an earlier scan when a closer
            # candidate exists, but never clears a valid earlier assignment.
            features = _attach_ms2(
                features, spectra, opts, context=ms2_context, pool=ms2_pool, curation=ms2_curation,
            )
        finally:
            _close_ms2_pool(ms2_pool)
        features = _final_cleanup(features, opts)
        features = _assign_isotopes(features, opts)
        # GetOtherChromPeakFeatureProperties orders IDs by RT, then m/z.
        # This ordering is part of the historical rulelib filenames.
        # GetOtherChromPeakFeatureProperties uses only RT then m/z.  Python's
        # sort is stable, so equal keys retain the detector's source order just
        # like LINQ OrderBy(...).ThenBy(...).
        features.sort(key=lambda feature: (feature.rt, feature.precursor_mz))
        features = [
            MzmlFeature(
                peak_id=index,
                precursor_mz=feature.precursor_mz,
                rt_left=feature.rt_left,
                rt=feature.rt,
                rt_right=feature.rt_right,
                height=feature.height,
                area=feature.area,
                area_above_baseline=feature.area_above_baseline,
                signal_to_noise=feature.signal_to_noise,
                estimated_noise=feature.estimated_noise,
                ms1_scan=feature.ms1_scan,
                ms2_scan=feature.ms2_scan,
                ion_mode=feature.ion_mode,
                precursor_type=feature.precursor_type,
                name=feature.name,
                ms2=feature.ms2,
                isotope_weight_number=getattr(feature, "isotope_weight_number", 0),
                ms2_scan_ce=feature.ms2_scan_ce,
                ms1_eic=feature.ms1_eic,
            )
            for index, feature in enumerate(features)
        ]
        from .acquisition import deconvolve_collections, MissingCollisionEnergyError
        features, collections, primary_ce = deconvolve_collections(features, spectra, opts, curation=ms2_curation)
        if features is None:
            raise MissingCollisionEnergyError(
                "AIF has no positive spectrum collision energy; the deployed MS-DIAL "
                "auto CE workflow also produces no collection for this input. "
                "For mzML activation energies, explicitly set collision_energy_source='precursor'.")
        if progress:
            progress(100)
        return MzmlProcessingResult(str(Path(mzml_path).resolve()), tuple(features), collections, primary_ce)


_FEATURE_CACHE_VERSION = 8


def _feature_cache_path(
    mzml_path: str | Path,
    options: MzmlProcessingOptions,
    *, alignment_input: bool = False,
) -> tuple[Path | None, str]:
    """Build a cache key for the full single-file feature/MS2 result."""
    if os.environ.get("LIPIDEXPLORER_FEATURE_CACHE", "0").strip().lower() in {
        "0", "false", "off", "no",
    }:
        return None, ""
    root_value = os.environ.get("LIPIDEXPLORER_FEATURE_CACHE_DIR")
    root = Path(root_value).expanduser() if root_value else Path(tempfile.gettempdir()) / "lipidexplorer_feature_cache"
    source = Path(mzml_path).expanduser().resolve()
    stat = source.stat()
    parameters = asdict(options)
    # Worker count only changes scheduling, not the data result. Excluding it
    # lets serial and parallel runs share the same validated feature cache.
    parameters.pop("num_threads", None)
    identity = {
        "source": str(source), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns,
        "provider_compat": True, "version": _FEATURE_CACHE_VERSION,
        "options": parameters, "alignment_input": alignment_input,
    }
    encoded = json.dumps(identity, sort_keys=True, separators=(",", ":")).encode("utf-8")
    digest = hashlib.sha256(encoded).hexdigest()
    return root / f"{digest}.pickle", digest


def _load_feature_cache(cache_path: Path | None, key: str) -> MzmlProcessingResult | None:
    if cache_path is None or not cache_path.is_file():
        return None
    try:
        with cache_path.open("rb") as handle:
            payload = pickle.load(handle)
        result = payload.get("result")
        if payload.get("version") == _FEATURE_CACHE_VERSION and payload.get("key") == key and isinstance(result, MzmlProcessingResult):
            return result
    except (OSError, EOFError, pickle.PickleError, AttributeError, KeyError, TypeError, ValueError):
        return None
    return None


def _store_feature_cache(
    cache_path: Path | None,
    key: str,
    result: MzmlProcessingResult,
) -> None:
    if cache_path is None:
        return
    temporary: Path | None = None
    try:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="wb", dir=cache_path.parent, prefix=cache_path.name + ".",
            suffix=".tmp", delete=False,
        ) as handle:
            temporary = Path(handle.name)
            pickle.dump(
                {"version": _FEATURE_CACHE_VERSION, "key": key, "result": result},
                handle, protocol=pickle.HIGHEST_PROTOCOL,
            )
        os.replace(temporary, cache_path)
    except (OSError, pickle.PickleError, TypeError, ValueError):
        if temporary is not None:
            try:
                temporary.unlink(missing_ok=True)
            except OSError:
                pass


def process_mzml_native(
    mzml_path: str | Path,
    options: MzmlProcessingOptions | None = None,
    *,
    progress: Callable[[int], None] | None = None,
    _trace_contexts: dict[str, _ToleranceTraceIndex] | None = None,
) -> MzmlProcessingResult:
    opts = options or MzmlProcessingOptions()
    _validate_options(opts)
    cache_path, cache_key = _feature_cache_path(mzml_path, opts, alignment_input=_trace_contexts is not None)
    cached = _load_feature_cache(cache_path, cache_key)
    if cached is not None:
        if progress:
            progress(100)
        return cached
    result = NativeMzmlProcessor().process_single(mzml_path, opts, progress, _trace_contexts=_trace_contexts)
    _store_feature_cache(cache_path, cache_key, result)
    return result


def _process_file_with_trace(path, options):
    contexts: dict[str, _ToleranceTraceIndex] = {}
    result = process_mzml_native(path, options, _trace_contexts=contexts)
    return result, contexts


def process_many_native(
    mzml_paths: Sequence[str | Path],
    options: MzmlProcessingOptions | None = None,
    *,
    max_parallel_files: int = 1,
    _trace_contexts: dict[str, _ToleranceTraceIndex] | None = None,
) -> tuple[MzmlProcessingResult, ...]:
    """Process files in parallel while preserving input order."""
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    from functools import partial

    paths = tuple(mzml_paths)
    if not paths:
        return ()
    if max_parallel_files < 1:
        raise ValueError("max_parallel_files must be at least one")
    active_files = min(max_parallel_files, len(paths), available_cpus())
    opts = options or MzmlProcessingOptions()
    options = replace(opts, num_threads=min(opts.num_threads, max(1, available_cpus() // active_files)))
    if active_files == 1:
        processed_results = []
        for path in paths:
            processed_results.append(process_mzml_native(path, options, _trace_contexts=_trace_contexts))
            import gc
            gc.collect()
        return tuple(processed_results)
    # Isolate Numba and per-file workers in a process with its own main thread.
    # Callers launching multiple files from a script must use a __main__ guard.
    with ProcessPoolExecutor(max_workers=active_files,
                             mp_context=mp.get_context("spawn")) as pool:
        if _trace_contexts is None:
            return tuple(pool.map(partial(process_mzml_native, options=options), paths))
        results = []
        for result, contexts in pool.map(partial(_process_file_with_trace, options=options), paths):
            _trace_contexts.update(contexts)
            results.append(result)
        return tuple(results)



__all__ = ["NativeMzmlProcessor", "process_many_native", "process_mzml_native"]
