"""Pure Python multi-file alignment for the native mzML backend."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from dataclasses import dataclass, replace
from math import exp
import multiprocessing as mp
import os
from pathlib import Path
from typing import Sequence

import numpy as np

from ..execution import worker_count
from ..prossmzml.contracts import MzmlFeature, MzmlProcessingOptions, MzmlProcessingResult
from ..prossmzml.processor import (
    _build_tolerance_trace_index,
    _compiled_tolerance_trace,
    _extract_tolerance_trace,
    _moving_average,
    _rt_window_indices,
    _wanted_polarity,
    _pool_context,
    process_many_native,
)
from ..prossmzml.reader import MzmlRun, read_mzml
def _csharp_float(value: float) -> float:
    """Alignment parameters are C# ``float`` fields in MS-DIAL."""
    return float(np.float32(value))


from .msp_scoring import MatchResultContainer, MspLibrary, MspMatch
from .quantitation import _is_broad_peak_top, _search_left_edge, _search_right_edge, _nearest_gap_peak, integrate_gap
from .contracts import (
    MzmlAlignedFeature,
    MzmlAlignedValue,
    MzmlAlignmentOptions,
    MzmlAlignmentResult,
    MzmlAlignmentSample,
    Ms2CollisionEnergySpectrum,
)


# MSP scoring is a pure read-only operation. The worker context is populated
# immediately before a fork, so the 55 MB library and the already-decoded
# feature objects are inherited copy-on-write instead of being pickled for
# every query. Tasks contain only two integer indexes and Pool.map preserves
# their input order, so candidate selection and output ordering remain the
# same as the serial loop.
_MSP_LIBRARY_CONTEXT: MspLibrary | None = None
_MSP_FEATURE_CONTEXT: tuple[tuple[MzmlFeature, ...], ...] = ()
_MSP_CE_CONTEXT = ()


def _init_msp_worker(library, features, ce_spectra=()) -> None:
    global _MSP_LIBRARY_CONTEXT, _MSP_FEATURE_CONTEXT, _MSP_CE_CONTEXT
    _MSP_LIBRARY_CONTEXT, _MSP_FEATURE_CONTEXT = library, features
    _MSP_CE_CONTEXT = ce_spectra


def _annotate_feature(library, feature, ce_spectra):
    if feature.peak_id in ce_spectra:
        return library.annotate_collision_energies(feature, ce_spectra[feature.peak_id])
    return library.annotate(feature)


def _ce_spectra_by_peak(result):
    if not result.ms2_collections or (len(result.ms2_collections) == 1
                                     and result.ms2_collections[0].collision_energy <= 0):
        return {}
    grouped = {}
    for collection in result.ms2_collections:
        for spectrum in collection.spectra:
            grouped.setdefault(spectrum.peak_id,[]).append(
                (collection.collision_energy,spectrum.raw_spectrum_id,spectrum.spectrum))
    return {peak_id:tuple(values) for peak_id,values in grouped.items()}


def _score_msp_worker(task: tuple[int, int]) -> tuple[int, int, MspMatch | None]:
    file_id, feature_index = task
    library = _MSP_LIBRARY_CONTEXT
    if library is None:
        raise RuntimeError("MSP worker context was not initialized")
    feature = _MSP_FEATURE_CONTEXT[file_id][feature_index]
    return file_id, feature.peak_id, _annotate_feature(library, feature,
                                _MSP_CE_CONTEXT[file_id] if _MSP_CE_CONTEXT else {})


def _annotate_msp_matches(
    results: Sequence[MzmlProcessingResult],
    options: MzmlAlignmentOptions,
    library: MspLibrary,
    worker_count: int,
) -> dict[tuple[int, int], MspMatch]:
    """Annotate all features with deterministic serial or forked scoring.

    Each query is independent. File processing finishes before scoring;
    its CPU budget can be reused without nesting the two phases. Explicit
    LIPIDEXPLORER_MSP_PARALLEL=0 retains serial scoring.
    """
    feature_lists = tuple(
        tuple(_sorted_features(result, options)) for result in results
    )
    ce_spectra = tuple(_ce_spectra_by_peak(result) for result in results)
    tasks = tuple(
        (file_id, feature_index)
        for file_id, features in enumerate(feature_lists)
        for feature_index in range(len(features))
    )
    if not tasks:
        return {}

    use_parallel = (
        worker_count > 1
        and os.environ.get("LIPIDEXPLORER_MSP_PARALLEL", "1").strip().lower()
        not in {"0", "false", "off", "no"}
    )
    scored: list[tuple[int, int, MspMatch | None]]
    if not use_parallel:
        scored = [
            (
                file_id,
                feature_lists[file_id][feature_index].peak_id,
                _annotate_feature(library, feature_lists[file_id][feature_index], ce_spectra[file_id]),
            )
            for file_id, feature_index in tasks
        ]
    else:
        chunksize = max(1, len(tasks) // (worker_count * 8))
        with _pool_context().Pool(processes=worker_count, initializer=_init_msp_worker,
                                  initargs=(library, feature_lists, ce_spectra)) as pool:
            scored = pool.map(_score_msp_worker, tasks, chunksize)

    return {
        (file_id, peak_id): match
        for file_id, peak_id, match in scored
        if match is not None
    }


def _detect_file_polarity(path: Path) -> str | None:
    # Scan metadata tokens without decoding binary arrays. A prefix cannot prove
    # a file is single-polarity when opposite scans appear later in the run.
    negative=positive=False
    previous=b''
    with path.open("rb") as handle:
        while chunk:=handle.read(1024*1024):
            data=previous+chunk
            negative=negative or b'MS:1000129' in data
            positive=positive or b'MS:1000130' in data
            if negative and positive: break
            previous=data[-32:]
    if negative and positive:
        return "Mixed"
    if negative:
        return "Negative"
    if positive:
        return "Positive"
    return None


@dataclass
class _Master:
    anchor: MzmlFeature
    values: list[MzmlFeature | None]
    representative: MzmlFeature | None = None
    representative_file_id: int = -1
    center_mz: float = 0.0
    center_rt: float = 0.0
    height_average: float = 0.0
    msp_match: MspMatch | None = None
    match_results: MatchResultContainer = MatchResultContainer()


def _sorted_features(result: MzmlProcessingResult, options: MzmlAlignmentOptions) -> list[MzmlFeature]:
    # LcmsDataAccessor.GetMSScanProperties sorts each file by precursor m/z,
    # then RT, before GetMasterList and AlignPeaksToMaster consume the peaks.
    # This order decides which same-file target wins when targets compete for
    # one master, so preserve the C# accessor order explicitly. PeakID itself
    # is assigned by RT/mz during single-file processing and is not the order
    # used by the alignment accessor.
    features = result.features if options.include_ms1_only else result.ms2_features
    return sorted(features, key=lambda feature: (feature.precursor_mz, feature.rt))


def _bucket(feature: MzmlFeature, options: MzmlAlignmentOptions) -> tuple[int, int]:
    rt_tol = _csharp_float(options.retention_time_tolerance)
    mz_tol = _csharp_float(options.ms1_tolerance)
    return (
        int(np.ceil(feature.rt / (rt_tol * 2.0))),
        int(np.ceil(feature.precursor_mz / (mz_tol * 2.0))),
    )


def _similar(x: MzmlFeature, y: MzmlFeature, options: MzmlAlignmentOptions) -> bool:
    mz_tol = _csharp_float(options.ms1_tolerance)
    rt_tol = _csharp_float(options.retention_time_tolerance)
    return (
        abs(x.precursor_mz - y.precursor_mz) <= mz_tol
        and abs(x.rt - y.rt) <= rt_tol
    )


def _score(x: MzmlFeature, y: MzmlFeature, options: MzmlAlignmentOptions) -> float:
    if not _similar(x, y, options):
        return -1.0
    mz_tol = _csharp_float(options.ms1_tolerance)
    rt_tol = _csharp_float(options.retention_time_tolerance)
    mz_delta = (x.precursor_mz - y.precursor_mz) / mz_tol
    rt_delta = (x.rt - y.rt) / rt_tol
    mz_score = exp(-0.5 * (mz_delta * mz_delta))
    rt_score = exp(-0.5 * (rt_delta * rt_delta))
    return (_csharp_float(options.ms1_factor) * float(mz_score)
            + _csharp_float(options.retention_time_factor) * float(rt_score))


def _nearby_masters(
    buckets: dict[tuple[int, int], list[int]],
    feature: MzmlFeature,
    options: MzmlAlignmentOptions,
):
    rt_key, mz_key = _bucket(feature, options)
    for rt in range(rt_key - 1, rt_key + 2):
        for mz in range(mz_key - 1, mz_key + 2):
            yield from buckets.get((rt, mz), ())


def _build_masters(
    results: Sequence[MzmlProcessingResult],
    options: MzmlAlignmentOptions,
) -> list[_Master]:
    """Port ``LcmsPeakJoiner.GetMasterList`` and ``JoinAll``.

    MS-DIAL first groups reference features into bucket lists, appends
    non-reference features to those lists when they do not match an existing
    member, then flattens the dictionary values and sorts the resulting master
    list by ``(PrecursorMz, RT)`` before alignment. The bucket dictionary
    insertion order is observable for equal masses during the later refiner,
    so the grouping step is kept explicit instead of replacing it with a flat
    list append.
    """
    groups: dict[tuple[int, int], list[MzmlFeature]] = {}
    reference = options.reference_file_index

    def add_to_group(feature: MzmlFeature) -> None:
        groups.setdefault(_bucket(feature, options), []).append(feature)

    for feature in _sorted_features(results[reference], options):
        add_to_group(feature)

    for file_id, result in enumerate(results):
        if file_id == reference:
            continue
        for feature in _sorted_features(result, options):
            if any(
                _similar(candidate, feature, options)
                for candidate in _nearby_masters(groups, feature, options)
            ):
                continue
            add_to_group(feature)

    # LcmsPeakJoiner.JoinAll sorts the flattened master list immediately
    # before constructing AlignmentSpotProperty objects and assigning targets.
    flattened = [feature for bucket in groups.values() for feature in bucket]
    flattened.sort(key=lambda feature: (feature.precursor_mz, feature.rt))
    masters = [_Master(feature, [None] * len(results)) for feature in flattened]
    buckets: dict[tuple[int, int], list[int]] = {}
    for index, master in enumerate(masters):
        buckets.setdefault(_bucket(master.anchor, options), []).append(index)

    # This follows the score update rule used by the existing C# processor.
    for file_id, result in enumerate(results):
        maximum_scores = np.full(len(masters), -np.inf, dtype=float)
        matched: list[MzmlFeature | None] = [None] * len(masters)
        for target in _sorted_features(result, options):
            match_index = -1
            match_score = -np.inf
            for index in sorted(set(_nearby_masters(buckets, target, options))):
                score = _score(masters[index].anchor, target, options)
                # The C# LcmsPeakJoiner skips candidates outside the strict
                # mass/RT tolerances before evaluating their similarity.
                if score < 0.0:
                    continue
                if score > maximum_scores[index] and score > match_score:
                    match_index = index
                    match_score = score
                    maximum_scores[index] = score
            if match_index >= 0:
                matched[match_index] = target
        for index, master in enumerate(masters):
            master.values[file_id] = matched[index]
    return masters

def _representative_feature(
    master: _Master,
    msp_matches: dict[tuple[int, int], MspMatch],
) -> tuple[int, MzmlFeature]:
    """Port ``DataObjConverter.GetRepresentativePeak`` for LC-MS alignment.

    MS2-bearing detected peaks are preferred; within that set, MS-DIAL compares
    the best match-result total score and then peak height. An absent annotation
    container contributes score zero in this data-only contract.
    """
    candidates = [
        (file_id, value)
        for file_id, value in enumerate(master.values)
        if value is not None
    ]
    return max(
        candidates,
        key=lambda item: (
            item[1].ms2_scan >= 0,
            (
                (msp_matches[(item[0], item[1].peak_id)].result_total_score
                 if (item[0], item[1].peak_id) in msp_matches else 0.0)
            ),
            item[1].height,
        ),
    )


def _filter_masters_for_alignment(
    masters: Sequence[_Master],
    sample_count: int,
    options: MzmlAlignmentOptions,
) -> list[_Master]:
    """PeakAligner.FilterAlignments, including sample classes and QC metadata."""
    from .filtering import metadata, detection_passes
    classes, types = metadata(options, sample_count)
    filtered: list[_Master] = []
    for master in masters:
        detected_count = sum(value is not None for value in master.values)
        if detected_count == 0:
            continue
        if not detection_passes(tuple(v is not None for v in master.values), options, classes, types):
            continue
        filtered.append(master)
    return filtered


def _refine_masters(
    masters: Sequence[_Master],
    sample_count: int,
    options: MzmlAlignmentOptions,
    msp_matches: dict[tuple[int, int], MspMatch] | None = None,
) -> list[_Master]:
    """Port the standard ``LcmsAlignmentRefiner`` passes for MSP-backed runs.

    The production reference used ``PeakAligner.Alignment`` and the standard
    refiner, not the optional light runner. Final equal-mass ID ordering still
    differs from .NET ``List.Sort`` and remains under parity investigation.
    """
    del sample_count  # retained in the public helper signature for callers
    msp_matches = msp_matches or {}
    for master in masters:
        detected = [value for value in master.values if value is not None]
        if not detected:
            continue
        representative_file_id, representative = _representative_feature(master, msp_matches)
        master.representative = representative
        master.representative_file_id = representative_file_id
        master.msp_match = msp_matches.get((representative_file_id, representative.peak_id))
        master.match_results = (
            master.msp_match.container if master.msp_match is not None
            else MatchResultContainer()
        )
        # AlignmentSpotProperty.HeightAverage is a C# Single field.
        height_sum = 0.0
        rt_sum = 0.0
        for value in detected:
            height_sum += value.height
            rt_sum += value.rt
        master.height_average = float(np.float32(height_sum / len(detected)))
        master.center_rt = rt_sum / len(detected)
        # DataObjConverter.SetRepresentativeProperty uses the mass of the
        # highest detected member, independent of which member is representative.
        master.center_mz = max(detected, key=lambda value: value.height).precursor_mz

    rt_tolerance = min(_csharp_float(options.retention_time_tolerance), 0.1)
    # Keep the acceptance order used by the standard refiner while maintaining
    # a separate mass-sorted search index for TryMergeToMaster checks.
    refined: list[_Master] = []
    accepted_by_mass: list[_Master] = []
    mass_centers: list[float] = []

    def try_merge(master: _Master) -> None:
        if master.representative is None:
            return
        mz_tolerance = _csharp_float(options.ms1_tolerance)
        if master.center_mz > 500.0:
            # LcmsAlignmentRefiner.TryMergeToMaster calls FixMassTolerance:
            # round ppm at m/z 500 to four decimals, convert back to Da, then
            # assign the tolerance to a C# Single.
            ppm = abs(round(
                ((500.0 + mz_tolerance) - 500.0) / 500.0 * 1_000_000.0, 4,
            ))
            mz_tolerance = float(np.float32(ppm * master.center_mz / 1_000_000.0))
        lo = bisect_left(mass_centers, master.center_mz - mz_tolerance)
        hi = bisect_right(mass_centers, master.center_mz + mz_tolerance)
        if any(
            abs(accepted.center_mz - master.center_mz) < mz_tolerance
            and abs(accepted.center_rt - master.center_rt) < rt_tolerance * 0.5
            for accepted in accepted_by_mass[lo:hi]
        ):
            return
        insertion = bisect_right(mass_centers, master.center_mz)
        mass_centers.insert(insertion, master.center_mz)
        accepted_by_mass.insert(insertion, master)
        refined.append(master)

    # The source first accepts MSP reference matches by the best MSP result's
    # score, then all reference-matched spots by MatchResults.Representative.
    # Use the migrated container for both predicates and scores. ``msp_match``
    # is retained only as the compact source record used to populate it.
    msp_reference_matches = [
        item for item in masters
        if item.representative is not None
        and item.match_results.msp_based_match_result is not None
        and item.match_results.is_reference_matched
    ]
    for master in sorted(
        msp_reference_matches,
        key=lambda item: -item.match_results.msp_based_match_result.total_score,
    ):
        try_merge(master)

    reference_matches = [
        item for item in masters
        if item.representative is not None
        and item.match_results.representative is not None
        and item.match_results.is_reference_matched
    ]
    for master in sorted(
        reference_matches,
        key=lambda item: -item.match_results.representative.total_score,
    ):
        try_merge(master)

    # No TextDB is configured by the Website method used for this baseline.
    # Remaining features enter C#'s unmatched pass in decreasing height order.
    unmatched = [
        item for item in masters
        if item.representative is not None
        and not item.match_results.is_reference_matched
    ]
    for master in sorted(unmatched, key=lambda item: -item.height_average):
        if master.representative is None:
            continue
        if master.representative.isotope_weight_number > 0:
            continue
        try_merge(master)
    # Keep the input order for equal MassCenter values.  The old Website
    # runner's refiner receives a different pre-sort sequence (its internal
    # annotation containers are not part of the native contract), so applying
    # a standalone .NET sort here would make ties less reproducible.
    return sorted(refined, key=lambda item: item.center_mz)


def _aligned_values(master: _Master, sample_count: int) -> tuple[MzmlAlignedValue, ...]:
    result: list[MzmlAlignedValue] = []
    for file_id in range(sample_count):
        value = master.values[file_id]
        if value is None:
            result.append(MzmlAlignedValue(file_id=file_id, detected=False, gap_filled=False, peak_id=-1,
                                            precursor_mz=0.0, rt_left=0.0, rt=0.0, rt_right=0.0,
                                            height=0.0, area=0.0, signal_to_noise=0.0,
                                            ms1_scan=-1, ms2_scan=-1, estimated_noise=1.0))
        else:
            result.append(MzmlAlignedValue(file_id=file_id, detected=True, gap_filled=False,
                                            peak_id=value.peak_id, precursor_mz=value.precursor_mz,
                                            rt_left=value.rt_left, rt=value.rt, rt_right=value.rt_right,
                                            height=value.height,
                                            area=(value.area_above_baseline
                                                  if value.area_above_baseline is not None
                                                  else value.area),
                                            signal_to_noise=value.signal_to_noise,
                                            ms1_scan=value.ms1_scan, ms2_scan=value.ms2_scan,
                                            estimated_noise=value.estimated_noise,
                                            ms1_eic=value.ms1_eic))
    return tuple(result)


def _build_aligned(
    masters: Sequence[_Master],
    sample_count: int,
) -> list[MzmlAlignedFeature]:
    output: list[MzmlAlignedFeature] = []
    for alignment_id, master in enumerate(masters):
        assert master.representative is not None
        detected = [value for value in master.values if value is not None]
        output.append(MzmlAlignedFeature(
            alignment_id=alignment_id,
            precursor_mz=master.center_mz,
            rt=master.center_rt,
            representative_file_id=master.representative_file_id,
            representative_peak_id=master.representative.peak_id,
            detected_count=len(detected),
            fill_percentage=float(np.float32(len(detected) / sample_count)),
            ms2=master.representative.ms2,
            values=_aligned_values(master, sample_count),
        ))
    return output


def _detected_rt_mean(values: Sequence[MzmlAlignedValue]) -> float:
    # Enumerable.Average(selector) accumulates doubles in sample order.
    # NumPy may use a different reduction tree on larger sample groups.
    total = 0.0
    for value in values:
        total += value.rt
    return total / len(values)


def _gap_fill(
    features: list[MzmlAlignedFeature],
    paths: Sequence[Path],
    processing_options: MzmlProcessingOptions,
    alignment_options: MzmlAlignmentOptions,
    *, trace_contexts: dict | None = None,
) -> list[MzmlAlignedFeature]:
    """Port ``LcmsGapFiller`` from MS-DIAL.

    MS-DIAL first extracts a summed MS1 EIC around the aligned centre, smooths
    it, looks for a broad local top, and integrates the selected left/right
    edges. Gap-filled values are never counted as detected peaks and never
    receive an MS2 spectrum.
    """
    runs: dict[int, MzmlRun] = {}
    ms1_cache: dict[int, tuple] = {}
    # The old path rebuilt/iterated the raw centroid arrays for every missing
    # feature. Build the packed tolerance index once per file and reuse it;
    # the compiled kernel keeps the same row and centroid accumulation order.
    trace_cache: dict[int, object] = {}
    for file_id, path in enumerate(paths):
        context = (trace_contexts or {}).get(str(path.resolve()))
        if context is not None:
            ms1_cache[file_id] = context.spectra
            trace_cache[file_id] = context
    updated: list[MzmlAlignedFeature] = []
    for feature in features:
        detected_values = [value for value in feature.values if value.detected]
        if not detected_values:
            updated.append(feature)
            continue
        center_rt = _detected_rt_mean(detected_values)
        strongest = max(detected_values, key=lambda value: value.height)
        center_mz = float(strongest.precursor_mz or feature.precursor_mz)
        width = max([value.rt_right - value.rt_left for value in detected_values] or [0.2])
        width = max(float(np.float32(0.2)), float(width))
        rt_tolerance = _csharp_float(alignment_options.retention_time_tolerance)
        estimated_noise = max(
            [value.estimated_noise for value in detected_values
             if value.estimated_noise > 0] or [1.0]
        )
        values = list(feature.values)
        for file_id, value in enumerate(values):
            if value.detected:
                continue
            if file_id not in ms1_cache:
                runs[file_id] = read_mzml(paths[file_id], msdial_provider_compat=True)
                ms1_cache[file_id] = tuple(sorted(
                    (spectrum for spectrum in runs[file_id].spectra
                     if spectrum.ms_level == 1
                     and spectrum.polarity in _wanted_polarity(processing_options)),
                    key=lambda spectrum: spectrum.rt,
                ))
            ms1 = ms1_cache[file_id]
            if file_id not in trace_cache:
                trace_cache[file_id] = _build_tolerance_trace_index(ms1)
            trace_index = trace_cache[file_id]
            # FromTimes(center, max(width, .2)).ExtendRelative(1) gives a
            # half-width of 1.5 * max(width, .2).
            half_window = 1.5 * width
            rt_begin = center_rt - half_window
            rt_end = center_rt + half_window
            begin, end = _rt_window_indices(ms1, rt_begin, rt_end)
            if begin >= 0 and trace_index.monotonic_rt:
                rts = trace_index.rts[begin:end]
                scan_ids = trace_index.scan_ids[begin:end]
                raw = _compiled_tolerance_trace(
                    trace_index.mz_values, trace_index.intensity_values,
                    trace_index.offsets, trace_index.sorted_rows,
                    center_mz, _csharp_float(processing_options.centroid_ms1_tolerance),
                    begin, end,
                )
            else:
                rts, scan_ids, raw = _extract_tolerance_trace(
                    ms1, center_mz, _csharp_float(processing_options.centroid_ms1_tolerance),
                    rt_begin, rt_end,
                )
            if raw is None:
                rts, scan_ids, raw = _extract_tolerance_trace(
                    ms1, center_mz, _csharp_float(processing_options.centroid_ms1_tolerance),
                    rt_begin, rt_end,
                )
            smoothed = _moving_average(raw, processing_options.smoothing_level)
            nearest = _nearest_gap_peak(
                rts, smoothed, center_rt, rt_tolerance,
                force_insert=alignment_options.force_insert_for_gap_filling,
            )
            if nearest is None:
                values[file_id] = MzmlAlignedValue(
                    file_id=file_id, detected=False, gap_filled=True, peak_id=-1,
                    precursor_mz=center_mz, rt_left=0.0, rt=0.0, rt_right=0.0,
                    height=0.0, area=0.0, signal_to_noise=0.0,
                    ms1_scan=0, ms2_scan=-1, estimated_noise=estimated_noise,
                )
                continue
            top, left, right = nearest
            if right <= left or top < left or top > right:
                values[file_id] = MzmlAlignedValue(
                    file_id=file_id, detected=False, gap_filled=True, peak_id=-1,
                    precursor_mz=center_mz, rt_left=0.0, rt=0.0, rt_right=0.0,
                    height=0.0, area=0.0, signal_to_noise=0.0,
                    ms1_scan=0, ms2_scan=-1, estimated_noise=estimated_noise,
                )
                continue
            # Mirror Chromatogram.CalculateArea and LcmsGapFiller's ordered
            # loop so we do not change the summation tree with np.sum.
            area_above_baseline = integrate_gap(rts, smoothed, left, right)
            height = float(smoothed[top])
            values[file_id] = MzmlAlignedValue(
                file_id=file_id, detected=False, gap_filled=True, peak_id=-2,
                precursor_mz=center_mz, rt_left=float(rts[left]), rt=float(rts[top]),
                rt_right=float(rts[right]), height=height, area=area_above_baseline,
                signal_to_noise=(
                    float(np.float32(np.float32(height) / np.float32(estimated_noise)))
                    if estimated_noise > 0 else 0.0
                ),
                ms1_scan=0, ms2_scan=-1, estimated_noise=estimated_noise,
                ms1_eic={
                    "rt": rts.tolist(), "scan_ids": scan_ids.tolist(),
                    "raw_intensity": raw.tolist(), "intensity": smoothed.tolist(),
                    "extraction_mz": center_mz,
                    "mass_tolerance_da": _csharp_float(processing_options.centroid_ms1_tolerance),
                    "smoothing_level": processing_options.smoothing_level,
                    "rt_unit": "min", "integration_indices": [int(left), int(right)],
                    "area_above_baseline": area_above_baseline,
                    "area_basis": "above_baseline", "source": "native_gap_filling",
                },
            )
        # Keep detected_count/fill_percentage as the pre-gap-fill detection
        # statistics, matching the existing C# result contract.
        updated.append(MzmlAlignedFeature(
            alignment_id=feature.alignment_id,
            precursor_mz=feature.precursor_mz,
            rt=feature.rt,
            representative_file_id=feature.representative_file_id,
            representative_peak_id=feature.representative_peak_id,
            detected_count=feature.detected_count,
            fill_percentage=feature.fill_percentage,
            ms2=feature.ms2,
            values=tuple(values),
        ))
    return updated




class NativeAlignmentProcessor:
    """Pure Python replacement for the multi-file alignment processor."""

    def process(
        self,
        mzml_paths: Sequence[str | Path],
        processing_options: MzmlProcessingOptions | None = None,
        alignment_options: MzmlAlignmentOptions | None = None,
    ) -> MzmlAlignmentResult:
        input_paths = tuple(Path(path).expanduser().resolve() for path in mzml_paths)
        if len(input_paths) < 2:
            raise ValueError("at least two mzML files are required for alignment")
        if any(not path.is_file() for path in input_paths):
            missing = next(path for path in input_paths if not path.is_file())
            raise FileNotFoundError(missing)
        process_opts = processing_options or MzmlProcessingOptions()
        align_opts = alignment_options or MzmlAlignmentOptions()
        if align_opts.reference_file_index < 0 or align_opts.reference_file_index >= len(input_paths):
            raise ValueError("reference_file_index is outside the input file list")
        if align_opts.legacy_file_order:
            # Directory.GetFiles in the archived Website runner produced the
            # reverse lexical order observed in its samples array.  Reorder
            # paths before assigning file IDs. reference_file_index refers
            # to this effective sample order, as in the archived runner.
            # To use caller-provided order, set legacy_file_order=False.
            paths = tuple(sorted(input_paths, key=lambda path: (path.name.casefold(), str(path).casefold()), reverse=True))
        else:
            paths = input_paths
        from .filtering import metadata, blank_decision
        _, sample_types = metadata(align_opts, len(paths))
        if align_opts.max_parallel_files < 1:
            raise ValueError("max_parallel_files must be at least one")
        if align_opts.retention_time_tolerance <= 0 or align_opts.ms1_tolerance <= 0:
            raise ValueError("alignment tolerances must be positive")
        if align_opts.retention_time_factor < 0 or align_opts.ms1_factor < 0:
            raise ValueError("alignment factors must be non-negative")
        if align_opts.retention_time_factor == 0 and align_opts.ms1_factor == 0:
            raise ValueError("at least one alignment factor must be positive")

        # A mixed file can contribute the explicitly selected polarity. The
        # single-file processor filters its scans before alignment; separate
        # positive-only and negative-only files cannot share one matrix.
        modes = {_detect_file_polarity(path) for path in paths}
        modes.discard(None)
        modes.discard("Unknown")
        single_modes=modes-{'Mixed'}
        if len(single_modes) > 1:
            raise ValueError(f"alignment inputs contain mixed ion modes: {sorted(modes)}")
        if single_modes and process_opts.ion_mode not in single_modes:
            raise ValueError(f"input polarity is {next(iter(modes))}, but processing uses {process_opts.ion_mode}")
        # Reuse this job's decoded/packed MS1 data. This also accelerates the
        # first encounter with a file, with all persistent data caches off.
        trace_contexts = {}
        results = process_many_native(
            paths, process_opts, max_parallel_files=align_opts.max_parallel_files,
            _trace_contexts=trace_contexts,
        )
        if trace_contexts:
            actual_modes = {spectrum.polarity for context in trace_contexts.values() for spectrum in context.spectra}
            actual_modes.discard("Unknown")
            if len(actual_modes) > 1:
                raise ValueError("alignment inputs contain mixed ion modes")
        msp_matches: dict[tuple[int, int], MspMatch] = {}
        if align_opts.msp_library_path:
            library_path = Path(align_opts.msp_library_path).expanduser().resolve()
            if not library_path.is_file():
                raise FileNotFoundError(library_path)
            library = MspLibrary.read(library_path)
            # Scoring is independent for every feature. Keep Pool.map's task
            # order and the same serial annotator for exact deterministic
            # candidate selection, while avoiding repeated library/query
            # pickling through the forked read-only context.
            msp_workers = worker_count(process_opts.num_threads * min(align_opts.max_parallel_files, len(paths)))
            msp_matches = _annotate_msp_matches(
                results, align_opts, library, msp_workers,
            )
        masters = _build_masters(results, align_opts)
        masters = _filter_masters_for_alignment(masters, len(paths), align_opts)
        refined = _refine_masters(masters, len(paths), align_opts, msp_matches)
        features = _build_aligned(refined, len(paths))
        if align_opts.gap_filling:
            features = _gap_fill(features, paths, process_opts, align_opts, trace_contexts=trace_contexts)
        trace_contexts.clear()
        import gc
        gc.collect()
        if align_opts.blank_filter_enabled:
            kept = []
            for feature, master in zip(features, refined):
                match = master.match_results.representative
                keep, tag = blank_decision([v.height for v in feature.values], sample_types, align_opts,
                    reference=bool(match and match.reference_matched),
                    suggested=bool(match and match.annotation_suggested))
                if keep:
                    kept.append(replace(feature, alignment_id=len(kept), blank_filtered=tag))
            features = kept
        ce_lookup = tuple(_ce_spectra_by_peak(result) for result in results)
        features = [replace(feature, ms2_by_collision_energy=tuple(
                        Ms2CollisionEnergySpectrum(ce,raw_id,spectrum)
                        for ce,raw_id,spectrum in ce_lookup[feature.representative_file_id].get(
                            feature.representative_peak_id,())),
                            primary_collision_energy=results[feature.representative_file_id].primary_collision_energy
                            if ce_lookup[feature.representative_file_id] else None)
                    if ce_lookup[feature.representative_file_id] else feature for feature in features]
        del results, ce_lookup
        gc.collect()
        samples = tuple(
            MzmlAlignmentSample(file_id=i, file_name=path.stem, input_path=str(path))
            for i, path in enumerate(paths)
        )
        mode = process_opts.ion_mode if 'Mixed' in modes else next(iter(modes), process_opts.ion_mode)
        return MzmlAlignmentResult(
            ion_mode=mode,
            reference_file_id=align_opts.reference_file_index,
            samples=samples,
            features=tuple(features),
            alignment_parameters={
                "rt_tolerance": _csharp_float(align_opts.retention_time_tolerance),
                "rt_factor": _csharp_float(align_opts.retention_time_factor),
                "ms1_tolerance": _csharp_float(align_opts.ms1_tolerance),
                "ms1_factor": _csharp_float(align_opts.ms1_factor),
                "spectrum_similarity_tolerance": _csharp_float(align_opts.spectrum_similarity_tolerance),
                "spectrum_similarity_factor": _csharp_float(align_opts.spectrum_similarity_factor),
                "gap_filling": bool(align_opts.gap_filling),
                "peak_count_filter": float(align_opts.peak_count_filter_percent),
                "detected_in_one_group": float(align_opts.minimum_detected_in_one_group_percent),
            },
        )


def align_mzml_native(
    mzml_paths: Sequence[str | Path],
    processing_options: MzmlProcessingOptions | None = None,
    alignment_options: MzmlAlignmentOptions | None = None,
) -> MzmlAlignmentResult:
    return NativeAlignmentProcessor().process(mzml_paths, processing_options, alignment_options)


__all__ = ["NativeAlignmentProcessor", "align_mzml_native"]
