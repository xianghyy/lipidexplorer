"""MS-DIAL LC-MS acquisition windows, CE assignment and chromatogram MS2Dec."""
from __future__ import annotations

from dataclasses import dataclass, replace
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, wait, FIRST_COMPLETED
from collections import deque
import math
from threading import Lock, current_thread, main_thread
import numpy as np

from .contracts import Ms2Peak, Ms2DeconvolutionSpectrum, Ms2DeconvolutionCollection
from .kernels import compile_scalar, NUMBA_AVAILABLE, _pack_spectra
from ..execution import worker_count
from .ms2_model import deconvolve_chromatograms, single

if NUMBA_AVAILABLE:
    from .kernels import _moving_average_kernel


class Ms2CurationIndex:
    """Share precursor-independent curation within one freshly decoded run.

    Peak objects are immutable. All cutoffs and centroiding precede the
    precursor boundary in the source; only that final boundary varies between
    features. This index neither persists data nor changes a selected ion.
    """
    def __init__(self, options):
        self.options = options
        self.base_options = replace(options, remove_after_precursor=False)
        self.rows = {}
        self.lock = Lock()

    def curate(self, spectrum, precursor_mz):
        from .processor import _curate_ms2_peaks
        # The optional terminal export quirk is applied after the precursor
        # mask and has a different profile-array boundary. Keep its source path.
        if self.options.ms2_terminal_point_compat:
            return _curate_ms2_peaks(spectrum, precursor_mz, self.options)
        key = id(spectrum)
        row = self.rows.get(key)
        if row is None:
            with self.lock:
                row = self.rows.get(key)
                if row is None:
                    peaks = _curate_ms2_peaks(spectrum, precursor_mz, self.base_options)
                    masses = np.asarray([p.mz for p in peaks], dtype=np.float64)
                    ordered = bool(np.all(masses[:-1] <= masses[1:]))
                    # Hold the spectrum itself so its identity cannot be reused
                    # while this per-run index is still alive.
                    row = (spectrum, peaks, masses, ordered)
                    self.rows[key] = row
        _, peaks, masses, ordered = row
        if not self.options.remove_after_precursor:
            return peaks
        boundary = float(precursor_mz) + single(self.options.kept_isotope_range)
        if math.isnan(boundary):
            return ()
        if ordered:
            return peaks[:int(np.searchsorted(masses, boundary, side='right'))]
        return tuple(p for p in peaks if p.mz <= boundary)


def acquisition_type(options):
    value = options.acquisition_type.strip().upper()
    return 'SWATH' if value == 'DIA' else value


def chromatographic_deconvolution(options):
    if options.do_ms2_chrom_deconvolution is not None:
        return options.do_ms2_chrom_deconvolution
    return acquisition_type(options) != 'DDA'


def mass_window(spectrum, mass, tolerance, acquisition, *, assignment=False):
    target = spectrum.precursor_mz if assignment else spectrum.isolation_target_mz
    if target is None:
        target = spectrum.precursor_mz
    if target is None:
        return False
    if acquisition == 'DDA':
        # PeakSpotting and DataAccess deliberately use different inequalities.
        return abs(target - mass) < tolerance if assignment else abs(target - mass) <= tolerance
    if assignment:
        # PeakSpotting uses SelectedIonMz, strict boundaries and an expanded
        # MS2 tolerance. Product EIC extraction uses IsolationTargetMz and the
        # unexpanded, left-inclusive window (DataAccess). They are distinct.
        return (target - (spectrum.isolation_lower or 0.0) - tolerance < mass
                < target + (spectrum.isolation_upper or 0.0) + tolerance)
    return target - (spectrum.isolation_lower or 0.0) <= mass < target + (spectrum.isolation_upper or 0.0)


def needs_extended_assignment(spectra, options):
    return (acquisition_type(options) != 'DDA' or options.target_collision_energy >= 0
            or options.ms2_data_type.lower() == 'profile'
            or any(s.ms_level == 2 and s.centroided is False for s in spectra))


class MissingCollisionEnergyError(ValueError):
    """AIF auto processing cannot create any positive CE collection."""


def prepare_collision_energies(spectra, options):
    source = options.collision_energy_source.lower()
    if source == 'provider' or (source == 'auto' and acquisition_type(options) != 'AIF'):
        return spectra
    if source == 'auto':
        # Preserve a positive provider CE; fill only missing/nonpositive values.
        # No rounding, CE merging, or spectrum changes in this input adapter.
        return tuple(replace(s, collision_energy=s.precursor_collision_energy)
                     if s.ms_level >= 2 and s.collision_energy <= 0
                     and s.precursor_collision_energy > 0 else s for s in spectra)
    return tuple(replace(s, collision_energy=s.precursor_collision_energy)
                 if s.ms_level >= 2 else s for s in spectra)


def collision_energy_targets(spectra):
    # SpectrumParser rounds before Distinct, preserving provider scan order.
    # spectra is RT-ordered by the EIC provider, so restore raw scan order.
    return list(dict.fromkeys(round(s.collision_energy * 100.0) / 100.0
                             for s in sorted(spectra,key=lambda s:s.index) if s.ms_level >= 2))


def deconvolve_collections(features, spectra, options, *, curation=None):
    """SpectrumDeconvolutionProcess, followed by the minimum-CE base view."""
    targets = collision_energy_targets(spectra)
    explicit = options.ms2_collection_mode.lower() == 'single' or options.target_collision_energy >= 0
    if explicit:
        jobs = [(options.target_collision_energy, options.target_collision_energy)]
    elif acquisition_type(options) == 'AIF':
        jobs = [(round(ce * 100.0) / 100.0, round(ce * 100.0) / 100.0)
                for ce in targets if round(ce * 100.0) / 100.0 > 0.0]
    else:
        jobs = [(targets[0] if targets else -1.0, -1.0)]
    collections = []
    primary_features, primary_ce = None, None
    context = None
    executor = None
    try:
        for ce, target in jobs:
            method = replace(options, target_collision_energy=target)
            if chromatographic_deconvolution(method) or target >= 0:
                if context is None and features:
                    context = _deconvolution_context(features, spectra, method, curation=curation)
                    executor = _open_deconvolution_executor(context, features, method)
                processed = finalize_ms2(features, spectra, method, _context=context, _executor=executor)
            else:
                processed = features
            collection = Ms2DeconvolutionCollection(ce, tuple(
                Ms2DeconvolutionSpectrum(f.peak_id,
                    f.ms2_raw_spectrum_id if f.ms2_raw_spectrum_id >= 0 else f.ms2_scan, f.ms2)
                for f in processed))
            collections.append(collection)
            if primary_ce is None or ce < primary_ce:
                primary_features, primary_ce = processed, ce
    finally:
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=True)
    return primary_features, tuple(collections), primary_ce


def _assign_ms2_reference(features, spectra, options, *, curation=None):
    from .processor import _nearest_scan_by_rt, _wanted_polarity
    wanted = _wanted_polarity(options)
    ms1 = tuple(s for s in spectra if s.ms_level == 1 and s.polarity in wanted)
    times = np.asarray([s.rt for s in ms1])
    ms2 = sorted((s for s in spectra if s.ms_level == 2 and s.polarity in wanted), key=lambda s:s.index)
    indices = np.asarray([s.index for s in ms2])
    acquisition = acquisition_type(options)
    curation = curation or Ms2CurationIndex(options)
    output = []
    for f in features:
        top = _nearest_scan_by_rt(ms1, times, f.rt) if ms1 else f.ms1_scan
        left = _nearest_scan_by_rt(ms1, times, f.rt_left) if ms1 else top
        right = _nearest_scan_by_rt(ms1, times, f.rt_right) if ms1 else top
        tolerance = single(options.centroid_ms2_tolerance)
        if f.precursor_mz > 500:
            # MolecularFormulaUtility computes ppm through subtraction first.
            ppm = abs(((500.0 + tolerance) - 500.0) / 500.0 * 1000000.0)
            tolerance = single(f.precursor_mz * ppm / 1000000.0)
        candidates = dict(f.ms2_scan_ce)
        ce_distance = {}
        best, distance = None, math.inf
        begin = int(np.searchsorted(indices, min(left,right), side='left'))
        end = int(np.searchsorted(indices, max(left,right), side='right'))
        for spectrum in ms2[begin:end]:
            if not len(spectrum.mz) or not mass_window(spectrum,f.precursor_mz,tolerance,acquisition,assignment=True):
                continue
            d = abs(spectrum.index - top)
            ce = spectrum.collision_energy
            rounded = round(ce * 100.0) / 100.0
            if acquisition != 'AIF' or rounded not in ce_distance or ce_distance[rounded] > d:
                ce_distance[rounded] = d
                candidates[spectrum.index] = ce
            if distance > d:
                best, distance = spectrum, d
        if best is not None:
            f = replace(f, ms2_scan=best.index, ms2=curation.curate(best, f.precursor_mz))
        output.append(replace(f,ms2_scan_ce=tuple(candidates.items())))
    return output


@compile_scalar
def _select_extended_rows(values, fallback, times, ms1_scans, scans, targets,
                          lower, upper, ce, nonempty, valid, tolerance, ppm,
                          dda, aif):
    from_rows = np.full(len(values), -1, dtype=np.int64)
    candidates = []
    for i in range(len(values)):
        left_rt, rt, right_rt, mass = values[i]
        if len(times):
            left = _nearest_rt_scan_compiled(times, ms1_scans, left_rt)
            top = _nearest_rt_scan_compiled(times, ms1_scans, rt)
            right = _nearest_rt_scan_compiled(times, ms1_scans, right_rt)
        else:
            left = top = right = fallback[i]
        accuracy = tolerance
        if mass > 500.0:
            accuracy = float(np.float32(mass * ppm / 1000000.0))
        begin = np.searchsorted(scans, min(left, right), side='left')
        end = np.searchsorted(scans, max(left, right), side='right')
        energies = []
        distances = []
        best_distance = 0
        for row in range(begin, end):
            if not nonempty[row] or not valid[row]:
                continue
            if dda:
                in_window = abs(targets[row] - mass) < accuracy
            else:
                in_window = targets[row] - lower[row] - accuracy < mass < targets[row] + upper[row] + accuracy
            if not in_window:
                continue
            distance = abs(scans[row] - top)
            energy = round(ce[row] * 100.0) / 100.0
            found = -1
            if aif:
                for j in range(len(energies)):
                    if energies[j] == energy:
                        found = j
                        break
            if not aif or found < 0 or distances[found] > distance:
                if found < 0:
                    energies.append(energy)
                    distances.append(distance)
                else:
                    distances[found] = distance
                # Retain every accepted historical scan; a later closer CE
                # candidate does not remove the previous dictionary entry.
                candidates.append((i, row))
            if from_rows[i] < 0 or best_distance > distance:
                from_rows[i], best_distance = row, distance
    return from_rows, candidates


# Keep the finite array helper here to avoid a processor/acquisition import
# cycle. It matches processor._nearest_scan_by_rt's first-on-tie decisions.
@compile_scalar
def _nearest_rt_scan_compiled(times, scans, value):
    position = np.searchsorted(times, value, side='left')
    if position <= 0:
        return scans[0]
    if position >= len(times):
        return scans[np.searchsorted(times, times[-1], side='left')]
    left = position - 1
    if abs(times[left] - value) <= abs(times[position] - value):
        return scans[np.searchsorted(times, times[left], side='left')]
    return scans[position]


def assign_ms2(features, spectra, options, *, curation=None):
    if not features or not NUMBA_AVAILABLE:
        return _assign_ms2_reference(features, spectra, options, curation=curation)
    from .processor import _wanted_polarity
    wanted = _wanted_polarity(options)
    ms1 = [s for s in spectra if s.ms_level == 1 and s.polarity in wanted]
    ms2 = sorted((s for s in spectra if s.ms_level == 2 and s.polarity in wanted), key=lambda s:s.index)
    values = np.asarray([(f.rt_left, f.rt, f.rt_right, f.precursor_mz) for f in features])
    times = np.asarray([s.rt for s in ms1], dtype=np.float64)
    ce = np.asarray([s.collision_energy for s in ms2], dtype=np.float64)
    if (not np.all(np.isfinite(values)) or not np.all(np.isfinite(times))
            or not np.all(times[:-1] <= times[1:]) or not np.all(np.isfinite(ce))
            or np.any(np.abs(ce) > 1e12)):
        return _assign_ms2_reference(features, spectra, options, curation=curation)
    scans = np.asarray([s.index for s in ms2], dtype=np.int64)
    ms1_scans = np.asarray([s.index for s in ms1], dtype=np.int64)
    fallback = np.asarray([f.ms1_scan for f in features], dtype=np.int64)
    all_scans = [int(s) for s in scans]
    all_scans.extend(int(s) for s in (ms1_scans if len(ms1_scans) else fallback))
    if all_scans and max(all_scans) - min(all_scans) > np.iinfo(np.int64).max:
        return _assign_ms2_reference(features, spectra, options, curation=curation)
    targets = np.asarray([s.precursor_mz if s.precursor_mz is not None else np.nan for s in ms2])
    lower = np.asarray([s.isolation_lower or 0.0 for s in ms2])
    upper = np.asarray([s.isolation_upper or 0.0 for s in ms2])
    valid = np.asarray([s.precursor_mz is not None for s in ms2])
    nonempty = np.asarray([bool(len(s.mz)) for s in ms2])
    tolerance = single(options.centroid_ms2_tolerance)
    ppm = abs(((500.0 + tolerance) - 500.0) / 500.0 * 1000000.0)
    mode = acquisition_type(options)
    rows, candidates = _select_extended_rows(values, fallback, times, ms1_scans, scans,
        targets, lower, upper, ce, nonempty, valid, tolerance, ppm, mode == 'DDA', mode == 'AIF')
    dictionaries = [dict(f.ms2_scan_ce) for f in features]
    for i, row in candidates:
        dictionaries[i][ms2[row].index] = ms2[row].collision_energy
    curation = curation or Ms2CurationIndex(options)
    output = []
    for i, feature in enumerate(features):
        row = rows[i]
        if row >= 0:
            feature = replace(feature, ms2_scan=ms2[row].index,
                              ms2=curation.curate(ms2[row], feature.precursor_mz))
        output.append(replace(feature, ms2_scan_ce=tuple(dictionaries[i].items())))
    return output


def _retrieve_product_intensities_scalar(masses, spectrum_mz, spectrum_intensity, tolerance):
    """The archived scalar loop, with array arguments for optional compilation."""
    output = np.zeros(len(masses), dtype=np.float64)
    pointer = 0
    for i, mass in enumerate(masses):
        value = 0.0
        for j in range(pointer, len(spectrum_mz)):
            mz = float(spectrum_mz[j])
            if mz < mass - tolerance:
                continue
            if abs(mass - mz) < tolerance:
                value += float(spectrum_intensity[j])
            else:
                pointer = j
                break
        output[i] = value
        if pointer == len(spectrum_mz) - 1:
            break
    return output


_retrieve_product_intensities_compiled = compile_scalar(_retrieve_product_intensities_scalar)


def retrieve_product_intensities(masses, spectrum, tolerance):
    """DataAccess.RetrieveIntensitiesFromMzValues; same shared forward pointer.

    Compile only the original scalar operations. No prefix sums, binary-search
    substitution, fastmath, changed window boundaries or reordered additions.
    The same function body runs in Python when Numba is unavailable.
    """
    return _retrieve_product_intensities_compiled(
        np.asarray(masses, dtype=np.float64),
        np.asarray(spectrum.mz, dtype=np.float64),
        np.asarray(spectrum.intensity, dtype=np.float64), float(tolerance))


def width_summary(features):
    widths = [f.rt_right - f.rt_left for f in features]
    total = 0.0
    for width in widths:
        total += width
    mean = total / len(widths)
    variance = 0.0
    for width in widths:
        variance += math.pow(width - mean,2.0)
    std = math.sqrt(variance / (len(widths)-1)) if len(widths)>1 else math.nan
    middle = sorted(widths)
    size = len(middle)
    # BasicMathematics.Median selects the upper middle for even counts.
    median = middle[size//2]
    # The source expression is entirely Single arithmetic before promotion.
    maximum = single(np.float32(mean) + np.float32(np.float32(std)*np.float32(3)))
    return maximum,single(median)


@dataclass
class _DeconvolutionContext:
    by_scan: dict
    ms1: list
    times: np.ndarray
    maximum: float
    median: float
    packed_mz: np.ndarray
    packed_intensity: np.ndarray
    offsets: np.ndarray
    rows_by_scan: dict
    curation: Ms2CurationIndex


def _deconvolution_context(features, spectra, options, *, curation=None):
    from .processor import _wanted_polarity
    by_scan = {s.index:s for s in spectra}
    ms1 = [s for s in spectra if s.ms_level==1 and s.polarity in _wanted_polarity(options)]
    times = np.asarray([s.rt for s in ms1])
    # Summary MUST use all features, never a worker's subset.
    maximum, median = width_summary(features)
    ms2 = [s for s in spectra if s.ms_level == 2] if chromatographic_deconvolution(options) else []
    packed_mz, packed_intensity, offsets = _pack_spectra(ms2)
    return _DeconvolutionContext(by_scan, ms1, times, maximum, median,
        packed_mz, packed_intensity, offsets, {s.index:i for i,s in enumerate(ms2)},
        curation or Ms2CurationIndex(options))


if NUMBA_AVAILABLE:
    @compile_scalar
    def _product_traces_compiled(products, mz, intensity, offsets, scan_rows, tolerance, level):
        traces = np.empty((len(products), len(scan_rows)), dtype=np.float64)
        for col in range(len(scan_rows)):
            row = scan_rows[col]
            begin, end = offsets[row], offsets[row + 1]
            values = _retrieve_product_intensities_compiled(products, mz[begin:end], intensity[begin:end], tolerance)
            for ion in range(len(products)):
                traces[ion, col] = values[ion]
        for ion in range(len(products)):
            traces[ion] = _moving_average_kernel(traces[ion], level)
        return traces


def _product_traces(products, scans, context, options):
    if NUMBA_AVAILABLE:
        return _product_traces_compiled(np.asarray(products, dtype=np.float64),
            context.packed_mz, context.packed_intensity, context.offsets,
            np.asarray([context.rows_by_scan[s.index] for s in scans], dtype=np.int64),
            single(options.centroid_ms2_tolerance), int(options.smoothing_level))
    from .processor import _moving_average
    rows = [retrieve_product_intensities(products, s, single(options.centroid_ms2_tolerance)) for s in scans]
    return np.asarray([_moving_average(np.asarray([row[i] for row in rows]), options.smoothing_level)
                       for i in range(len(products))])


def _feature_ms2_plan(f, context, options):
    by_scan, ms1, times = context.by_scan, context.ms1, context.times
    maximum, median = context.maximum, context.median
    acquisition = acquisition_type(options)
    use_model = chromatographic_deconvolution(options)
    target = f.ms2_scan
    if options.target_collision_energy >= 0:
        for scan,ce in f.ms2_scan_ce:
            if abs(ce-options.target_collision_energy)<.01:
                target=scan
    spectrum = by_scan.get(target)
    if spectrum is None:
        return None
    raw = context.curation.curate(spectrum, f.precursor_mz)
    if not raw or not use_model:
        return target, raw, (), 0
    width = f.rt_right - f.rt_left
    if width >= maximum:
        width=maximum
    elif width <= median:
        width=median
    begin = int(np.searchsorted(times,f.rt-width*1.5,side='left'))
    end = int(np.searchsorted(times,f.rt+width*1.5,side='right'))
    ms1_window = ms1[begin:end]
    if not ms1_window:
        raise ValueError('MS2Dec peak window contains no MS1 scan')
    top = min(range(len(ms1_window)),key=lambda i:abs(ms1_window[i].rt-f.rt))
    first,last=ms1_window[0].index,ms1_window[-1].index
    scans=[]
    for scan_id in range(first,last+1):
        scan=by_scan.get(scan_id)
        if scan is None:
            raise ValueError('MS-DIAL MS2Dec requires contiguous provider scan indices')
        if scan.ms_level!=2 or scan.precursor_mz is None:
            continue
        ce=options.target_collision_energy
        if ce>=0 and scan.collision_energy>=0 and abs(ce-scan.collision_energy)>1:
            continue
        if not mass_window(scan,f.precursor_mz,single(options.centroid_ms1_tolerance),acquisition):
            continue
        scans.append(scan)
    if not scans:
        return target, raw, (), 0
    if 1<len(scans)<len(ms1_window)-1:
        top=min(range(len(scans)),key=lambda i:abs(scans[i].rt-f.rt))
    return target, raw, scans, top


def _finalize_feature(f, context, options, diagnostics=None, *, numerics=None):
    plan = _feature_ms2_plan(f, context, options)
    if plan is None:
        return f
    target, raw, scans, top = plan
    f = replace(f, ms2_raw_spectrum_id=f.ms2_scan)
    if not scans:
        return replace(f, ms2=raw)
    products = [p.mz for p in raw]
    model_peaks = None
    if numerics is None:
        traces = _product_traces(products, scans, context, options)
    else:
        traces, peaks = numerics
        traces = traces[:len(raw)]
        # Peak rows are generated in increasing product-index order. Each
        # product's EIC, smoothing and peak detection are precursor independent.
        stop = int(np.searchsorted(peaks[:, 3], len(raw), side='left'))
        model_peaks = peaks[:stop]
    detail={} if diagnostics is not None else None
    arguments = ([s.rt for s in scans], traces, products, top, options, detail)
    keywords = {'array_output': True} if diagnostics is None else {}
    if model_peaks is not None:
        keywords['model_peaks'] = model_peaks
    result = deconvolve_chromatograms(*arguments, **keywords)
    if diagnostics is not None:
        diagnostics[f.peak_id]={'result':'raw_fallback' if result is None else 'deconvolved',
            'times':[s.rt for s in scans], 'scans':[s.index for s in scans],
            'masses':products, 'traces':[t.tolist() for t in traces], 'top':top, **detail}
    if result is None:
        return replace(f, ms2=raw)
    if options.keep_original_precursor_isotopes:
        boundary=f.precursor_mz-single(options.centroid_ms2_tolerance)
        result=[p for p in result if p[0]<boundary]+[(p.mz,p.intensity) for p in raw if p.mz>=boundary]
        result.sort(key=lambda p:p[0])
    return replace(f,ms2=tuple(Ms2Peak(float(mz),float(abundance)) for mz,abundance in result), ms2_raw_spectrum_id=target)


def _dense_deconvolution_groups(features, context, options):
    """Group only identical raw targets and exact provider scan sequences.

    This shares numerical work inside this run, even for a never-seen mzML.
    No cross-file cache, RT rounding, approximate spectrum match or model
    selection is used. Irregular mass order keeps the individual source path.
    """
    if len(features) < 64 or options.ms2_terminal_point_compat:
        return None
    sizes = [len(row[1]) for row in context.curation.rows.values()]
    if not sizes or sorted(sizes)[len(sizes) // 2] <= 512:
        return None
    grouped = {}
    for index, feature in enumerate(features):
        plan = _feature_ms2_plan(feature, context, options)
        if plan is None:
            grouped[('individual', index)] = [index]
            continue
        target, raw, scans, top = plan
        spectrum = context.by_scan[target]
        row = context.curation.rows.get(id(spectrum))
        if not scans or row is None or not row[3] or len(raw) * len(scans) * 8 > 64 * 1024**2:
            grouped[('individual', index)] = [index]
            continue
        grouped.setdefault((target, tuple(s.index for s in scans)), []).append(index)
    jobs = list(grouped.values())
    return jobs if any(len(job) > 1 for job in jobs) else None


def _prepare_group_numerics(indices, features, context, options):
    if len(indices) == 1:
        return None
    largest = None
    for index in indices:
        plan = _feature_ms2_plan(features[index], context, options)
        if largest is None or len(plan[1]) > len(largest[1]):
            largest = plan
    _, raw, scans, _ = largest
    products = np.asarray([p.mz for p in raw], dtype=np.float64)
    traces = _product_traces(products, scans, context, options)
    from .ms2_model import model_peak_rows
    peaks = model_peak_rows(np.asarray([s.rt for s in scans]), traces, products,
                           float(options.minimum_datapoints), float(options.minimum_amplitude))
    # Each active group holds one bounded matrix. Individual feature models
    # still use their own product prefix, target scan and original cutoffs.
    return traces, peaks


def _deconvolve_group_block(indices, features, context, options, numerics):
    return [(index, _finalize_feature(features[index], context, options, numerics=numerics))
            for index in indices]


def _deconvolve_group(indices, features, context, options):
    return _deconvolve_group_block(indices, features, context, options,
        _prepare_group_numerics(indices, features, context, options))


def _finalize_dense_groups(groups, features, context, options, executor):
    output = [None] * len(features)
    if executor is None:
        for group in groups:
            for index, feature in _deconvolve_group(group, features, context, options):
                output[index] = feature
        return output
    workers = worker_count(options.num_threads, len(features))
    pending, active = {}, {}
    ready = deque()
    jobs = iter(enumerate(groups))
    exhausted = False
    # The same pool prepares numerical groups and fits feature blocks. No
    # worker waits on another future. At most one live matrix per worker is
    # retained, and a large coeluting group can use all available workers.
    while pending or ready or not exhausted:
        while len(pending) < workers * 2:
            if ready:
                token, block, numerics = ready.popleft()
                future = executor.submit(_deconvolve_group_block, block, features, context, options, numerics)
                pending[future] = ('block', token, None)
            elif not exhausted and len(active) < workers:
                job = next(jobs, None)
                if job is None:
                    exhausted = True
                    break
                token, group = job
                active[token] = 1
                if len(group) == 1:
                    future = executor.submit(_deconvolve_group_block, group, features, context, options, None)
                    pending[future] = ('block', token, None)
                else:
                    future = executor.submit(_prepare_group_numerics, group, features, context, options)
                    pending[future] = ('prepare', token, group)
            else:
                break
        if not pending:
            break
        completed, _ = wait(pending, return_when=FIRST_COMPLETED)
        for future in completed:
            kind, token, group = pending.pop(future)
            result = future.result()
            if kind == 'prepare':
                size = max(1, (len(group) + workers * 2 - 1) // (workers * 2))
                blocks = [group[start:start + size] for start in range(0, len(group), size)]
                active[token] = len(blocks)
                ready.extend((token, block, result) for block in blocks)
            else:
                for index, feature in result:
                    output[index] = feature
                active[token] -= 1
                if active[token] == 0:
                    del active[token]
    return output


_MS2_DEC_CONTEXT = None
_MS2_DEC_FEATURES = ()


def _init_deconvolution_worker(context, features):
    global _MS2_DEC_CONTEXT, _MS2_DEC_FEATURES
    _MS2_DEC_CONTEXT, _MS2_DEC_FEATURES = context, features
    context.curation.lock = Lock()


def _deconvolution_worker(index, options):
    feature = _MS2_DEC_FEATURES[index]
    result = _finalize_feature(feature, _MS2_DEC_CONTEXT, options)
    # Keep all precursor, RT and quantitation metadata in the parent. A sparse
    # DIA spectrum is inexpensive to return; raw arrays never enter a task.
    return None if result is feature else (result.ms2_raw_spectrum_id, result.ms2)


def _open_deconvolution_executor(context, features, options):
    workers = worker_count(options.num_threads, len(features))
    if not NUMBA_AVAILABLE or workers <= 1 or not chromatographic_deconvolution(options):
        return None
    import multiprocessing as mp
    # Sparse spectra leave more Python model bookkeeping than numerical work.
    # Use the same forked read-only context strategy as DDA on a safe main
    # thread. Dense AIF uses nogil threads to avoid copying huge output spectra.
    sizes = [len(row[1]) for row in context.curation.rows.values()]
    if not sizes:
        sizes = np.diff(context.offsets).tolist()
    sparse = bool(sizes) and sorted(sizes)[len(sizes) // 2] <= 512
    if sparse and len(features) >= 64 and current_thread() is main_thread() and 'fork' in mp.get_all_start_methods():
        return ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork'),
            initializer=_init_deconvolution_worker, initargs=(context, tuple(features)))
    return ThreadPoolExecutor(max_workers=workers, thread_name_prefix='ms2dec')


def finalize_ms2(features, spectra, options, diagnostics=None, *, _context=None, _executor=None):
    """Run unchanged feature calculations with bounded, ordered scheduling.

    Dense spectra use nogil threads sharing raw arrays and immutable peaks.
    Sparse spectra use a forked context and return only compact MS2 updates.
    """
    if not features:
        return features
    context = _context or _deconvolution_context(features, spectra, options)
    workers = worker_count(options.num_threads, len(features))
    groups = (_dense_deconvolution_groups(features, context, options)
              if NUMBA_AVAILABLE and diagnostics is None and chromatographic_deconvolution(options)
              else None)
    if groups is not None and (workers == 1 or isinstance(_executor, ThreadPoolExecutor) or _executor is None):
        executor = _executor if workers > 1 else None
        owned = workers > 1 and executor is None
        if owned:
            executor = ThreadPoolExecutor(max_workers=workers, thread_name_prefix='ms2dec')
        try:
            return _finalize_dense_groups(groups, features, context, options, executor)
        finally:
            if owned:
                executor.shutdown(wait=True, cancel_futures=True)
    if not NUMBA_AVAILABLE or workers == 1 or diagnostics is not None or not chromatographic_deconvolution(options):
        return [_finalize_feature(f, context, options, diagnostics) for f in features]
    executor = _executor or _open_deconvolution_executor(context, features, options)
    process_executor = isinstance(executor, ProcessPoolExecutor)
    pending = deque()
    items = iter(enumerate(features))
    output = []

    def submit(item):
        index, f = item
        future = (executor.submit(_deconvolution_worker, index, options) if process_executor else
                  executor.submit(_finalize_feature, f, context, options))
        return f, future

    try:
        # Bound live trace matrices even when a late feature finishes first.
        for _ in range(workers * 2):
            item = next(items, None)
            if item is None:
                break
            pending.append(submit(item))
        while pending:
            f, future = pending.popleft()
            result = future.result()
            if process_executor:
                output.append(f if result is None else replace(f, ms2_raw_spectrum_id=result[0], ms2=result[1]))
            else:
                output.append(result)
            item = next(items, None)
            if item is not None:
                pending.append(submit(item))
    finally:
        if _executor is None:
            executor.shutdown(wait=True, cancel_futures=True)
    return output
