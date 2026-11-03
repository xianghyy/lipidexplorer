"""Exact scalar/batch and scheduling regressions for dense DIA/AIF spectra."""
from dataclasses import asdict, replace
from types import SimpleNamespace

import numpy as np
import pytest

from LipidExplorer.dataprocess.prossmzml import acquisition, ms2_model
from LipidExplorer.dataprocess.prossmzml.contracts import MzmlProcessingOptions
from LipidExplorer.dataprocess.prossmzml.processor import _curate_ms2_peaks, _moving_average
from LipidExplorer.dataprocess.prossmzml.reader import MzmlSpectrum


@pytest.mark.parametrize('seed', range(16))
def test_curation_index_preserves_every_source_peak(seed):
    rng = np.random.default_rng(seed)
    mz = np.sort(rng.uniform(50, 1500, 200))
    intensity = rng.uniform(0, 1e6, len(mz))
    for profile in (False, True):
        for terminal in (False, True):
            for remove in (False, True):
                options = MzmlProcessingOptions(acquisition_type='AIF',
                    ms2_data_type='Profile' if profile else 'Centroid',
                    ms2_relative_amplitude_cutoff=.03, ms2_amplitude_cutoff=1000,
                    remove_after_precursor=remove, ms2_terminal_point_compat=terminal)
                index = acquisition.Ms2CurationIndex(options)
                for order in (np.arange(len(mz)), rng.permutation(len(mz))):
                    spectrum = MzmlSpectrum(0, 'scan=1', 1, 2, 1., 'Positive',
                        mz[order], intensity[order], precursor_mz=500., centroided=not profile)
                    for mass in (50., 500., 1000., 2000., np.nan):
                        assert index.curate(spectrum, mass) == _curate_ms2_peaks(spectrum, mass, options)


@pytest.mark.parametrize('seed', range(12))
def test_batch_baseline_and_model_candidates_preserve_scalar_bits(seed):
    rng = np.random.default_rng(seed)
    times = np.arange(73, dtype=float) * .05
    traces = rng.uniform(0, 1e8, (9, len(times)))
    masses = np.linspace(100, 800, len(traces))
    for top in (0, 36, 72):
        expected = np.asarray([ms2_model.baseline_correct(times, row, top) for row in traces])
        actual = ms2_model.baseline_correct_batch(times, traces, top)
        np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))
    expected = ms2_model._collect_model_peaks_python(times, traces, masses, 3., 1000.)
    actual = ms2_model._collect_model_peaks_compiled(times, traces, masses, 3., 1000.)
    np.testing.assert_array_equal(np.asarray(actual).view(np.uint64), np.asarray(expected).view(np.uint64))


@pytest.mark.parametrize('seed', range(12))
def test_product_trace_batch_keeps_pointer_and_smoothing_order(seed, monkeypatch):
    rng = np.random.default_rng(seed)
    spectra = [SimpleNamespace(index=i, mz=np.sort(rng.uniform(50, 1000, 100)),
        intensity=rng.uniform(0, 1e12, 100)) for i in range(8)]
    products = np.sort(rng.uniform(49, 1001, 30))
    x, y, offsets = acquisition._pack_spectra(spectra)
    context = SimpleNamespace(packed_mz=x, packed_intensity=y, offsets=offsets,
                              rows_by_scan={s.index:i for i,s in enumerate(spectra)})
    for level in (0, 1, 3, 20):
        options = MzmlProcessingOptions(smoothing_level=level)
        scans = spectra[::-1]
        rows = [acquisition.retrieve_product_intensities(products, s,
            float(np.float32(options.centroid_ms2_tolerance))) for s in scans]
        expected = np.asarray([_moving_average(np.asarray([row[i] for row in rows]), level)
                               for i in range(len(products))])
        actual = acquisition._product_traces(products, scans, context, options)
        np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))
        with monkeypatch.context() as m:
            m.setattr(acquisition, 'NUMBA_AVAILABLE', False)
            fallback = acquisition._product_traces(products, scans, context, options)
        np.testing.assert_array_equal(fallback.view(np.uint64), expected.view(np.uint64))


@pytest.mark.parametrize('mode', ['swath', 'aif', 'profile'])
def test_parallel_ce_processing_matches_serial_full_result(mode, tmp_path, monkeypatch):
    from scripts.generate_dataprocess_modes import build
    from LipidExplorer.dataprocess import process_mzml
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    monkeypatch.setenv('LIPIDEXPLORER_FEATURE_CACHE', '0')
    build(tmp_path, mode, ms2_baseline=1200.)
    options = MzmlProcessingOptions(acquisition_type='AIF' if mode == 'aif' else 'SWATH',
        ion_mode='Positive', mass_range_begin=499, mass_range_end=502,
        collision_energy_source='precursor', num_threads=1,
        ms2_data_type='Profile' if mode == 'profile' else 'Auto')
    serial = process_mzml(tmp_path / (mode + '_a.mzML'), options)
    assert serial.features and serial.ms2_features
    for workers in (2, 4):
        parallel = process_mzml(tmp_path / (mode + '_a.mzML'), replace(options, num_threads=workers))
        assert asdict(parallel) == asdict(serial)


def test_sparse_process_workers_use_the_global_width_summary(tmp_path, monkeypatch):
    from scripts.generate_dataprocess_modes import build
    from LipidExplorer.dataprocess import process_mzml
    from LipidExplorer.dataprocess.prossmzml.reader import read_mzml
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    monkeypatch.setenv('LIPIDEXPLORER_FEATURE_CACHE', '0')
    build(tmp_path, 'swath', ms2_baseline=1200.)
    options = MzmlProcessingOptions(acquisition_type='SWATH', ion_mode='Positive',
        mass_range_begin=499, mass_range_end=502, num_threads=1)
    result = process_mzml(tmp_path / 'swath_a.mzML', options)
    spectra = read_mzml(tmp_path / 'swath_a.mzML', msdial_provider_compat=True).spectra
    # Unequal widths and reordered IDs exercise summary and ordered merging.
    features = [replace(result.features[i % len(result.features)], peak_id=1000-i,
        rt_left=result.features[i % len(result.features)].rt_left - .001 * i)
        for i in range(80)]
    expected = acquisition.finalize_ms2(features, spectra, options)
    actual = acquisition.finalize_ms2(features, spectra, replace(options, num_threads=2))
    assert actual == expected
    assert [f.peak_id for f in actual] == [f.peak_id for f in features]


def _assert_models_equal(actual, expected):
    assert len(actual) == len(expected)
    for a, b in zip(actual, expected):
        assert (a.left, a.top, a.right) == (b.left, b.top, b.right)
        np.testing.assert_array_equal(a.intensities.view(np.uint64), b.intensities.view(np.uint64))
        np.testing.assert_array_equal(np.asarray(a.masses).view(np.uint64), np.asarray(b.masses).view(np.uint64))


@pytest.mark.parametrize('seed', range(24))
def test_fused_model_selection_preserves_original_bins_ties_and_model_bits(seed):
    rng = np.random.default_rng(seed)
    times = np.arange(173, dtype=float) * .013
    traces = []
    points = np.arange(len(times), dtype=float)
    for index in range(11):
        signal = rng.uniform(1000., 5000.) + rng.uniform(0, 100, len(times))
        for top in (37, 71, 114):
            signal += rng.uniform(2000, 1e6) * np.exp(-.5 * ((points - top) / rng.uniform(3, 14)) ** 2)
        traces.append(signal)
    # Duplicate rows create ties in sharpness/quality. Permutation changes the
    # source insertion order, which the two stable compiled sorts must retain.
    traces = np.asarray(traces + [traces[0].copy(), traces[0].copy(), traces[5].copy()])
    permute = rng.permutation(len(traces))
    traces = traces[permute]
    masses = np.linspace(101.123456789, 812.987654321, len(traces))[permute]
    options = MzmlProcessingOptions(minimum_amplitude=100.,
        minimum_datapoints=(1., 1.49, 3., 6.)[seed % 4],
        ms2_sigma_window=(.01, .5, 2.5)[seed % 3],
        ms2_average_peak_width=(.25, 10., 30.)[seed % 3])
    expected = ms2_model._extract_models_python(times, traces, masses, options)
    actual = ms2_model.extract_models(times, traces, masses, options)
    _assert_models_equal(actual, expected)


def test_fused_model_special_sharpness_uses_python_order(monkeypatch):
    if not ms2_model.NUMBA_AVAILABLE:
        pytest.skip('optional compiled body not installed')
    rows, supported = ms2_model._extract_models_from_peaks_compiled.py_func(np.arange(9.),
        np.ones((1, 9)), np.asarray([500.]), np.asarray([(3, 1, np.nan, 0, 1, 6)]), np.ones(21), 15.)
    assert not supported and rows == []


def test_model_extraction_without_compilation_keeps_original_body(monkeypatch):
    times = np.arange(70.)
    traces = np.asarray([1000 + 1e5 * np.exp(-.5 * ((times - 35) / 5) ** 2)])
    masses = np.asarray([500.123456789])
    options = MzmlProcessingOptions()
    expected = ms2_model._extract_models_python(times, traces, masses, options)
    monkeypatch.setattr(ms2_model, 'NUMBA_AVAILABLE', False)
    _assert_models_equal(ms2_model.extract_models(times, traces, masses, options), expected)


@pytest.mark.parametrize('workers', [1, 2, 4])
def test_dense_groups_preserve_individual_product_prefix_and_global_summary(workers, tmp_path, monkeypatch):
    from scripts.generate_dataprocess_modes import build
    from LipidExplorer.dataprocess import process_mzml
    from LipidExplorer.dataprocess.prossmzml.reader import read_mzml
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    monkeypatch.setenv('LIPIDEXPLORER_FEATURE_CACHE', '0')
    build(tmp_path, 'swath', ms2_baseline=1200.)
    options = MzmlProcessingOptions(acquisition_type='SWATH', ion_mode='Positive',
        mass_range_begin=499, mass_range_end=502, num_threads=workers)
    result = process_mzml(tmp_path / 'swath_a.mzML', options)
    run = read_mzml(tmp_path / 'swath_a.mzML', msdial_provider_compat=True)
    spectra = tuple(replace(s, mz=np.linspace(50., 750., 650),
        intensity=np.full(650, max(1200., float(s.intensity[0]))),
        isolation_target_mz=500., isolation_lower=500., isolation_upper=500.)
        if s.ms_level == 2 else s for s in run.spectra)
    features = [replace(result.features[0], peak_id=1000-i, precursor_mz=80. + i * 7.,
        rt_left=result.features[0].rt_left - (i % 3) * .001) for i in range(80)]
    context = acquisition._deconvolution_context(features, spectra, options)
    for s in spectra:
        if s.ms_level == 2:
            context.curation.curate(s, 900.)
    groups = acquisition._dense_deconvolution_groups(features, context, options)
    assert groups is not None and any(len(group) > 1 for group in groups)
    expected = [acquisition._finalize_feature(f, context, options) for f in features]
    actual = acquisition.finalize_ms2(features, spectra, options, _context=context)
    assert actual == expected
    assert [f.peak_id for f in actual] == [f.peak_id for f in features]


@pytest.mark.parametrize('seed', range(8))
def test_precomputed_peak_rows_preserve_every_prefix_model(seed):
    if not ms2_model.NUMBA_AVAILABLE:
        pytest.skip('optional compiled body not installed')
    rng = np.random.default_rng(seed)
    times = np.arange(99.) * .01
    traces = rng.uniform(1000., 2000., (12, 99))
    traces += np.exp(-.5 * ((np.arange(99.) - 40.) / 9.) ** 2) * rng.uniform(1e4, 1e6, (12, 1))
    masses = np.linspace(100., 500., len(traces))
    options = MzmlProcessingOptions()
    rows = ms2_model.model_peak_rows(times, traces, masses, 3., 1000.)
    for count in (1, 4, 9, 12):
        stop = np.searchsorted(rows[:, 3], count, side='left')
        expected = ms2_model.extract_models(times, traces[:count], masses[:count], options)
        actual = ms2_model.extract_models(times, traces[:count], masses[:count], options,
                                         model_peaks=rows[:stop])
        _assert_models_equal(actual, expected)


@pytest.mark.parametrize('seed', range(16))
def test_compiled_spectrum_refinement_preserves_rounding_ties_and_cutoff_bits(seed):
    rng = np.random.default_rng(seed)
    masses = np.sort(rng.integers(-20, 20, 130) * .0001 + 100.00005)
    rows = np.column_stack([masses, rng.integers(0, 1_000_000, len(masses)).astype(float)])
    original = rows.copy()
    for relative, absolute in [(0., 0.), (.013, 250.), (2., 0.)]:
        refined = [tuple(rows[0])]
        for peak in rows[1:]:
            if round(float(refined[-1][0]) * 10000.) != round(float(peak[0]) * 10000.):
                refined.append(tuple(peak))
            elif refined[-1][1] < peak[1]:
                refined[-1] = tuple(peak)
        cutoff = max(max(float(p[1]) for p in refined) * relative, absolute)
        expected = np.asarray([p for p in refined if p[1] > cutoff]).reshape(-1, 2)
        actual = ms2_model._refine_spectrum_rows(rows, relative, absolute)
        np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))
        np.testing.assert_array_equal(rows.view(np.uint64), original.view(np.uint64))


def test_compiled_amplitude_gate_preserves_nan_and_strict_boundary():
    rows = np.asarray([[1., 1000.], [1., np.nan], [1., 1000.00001], [1., np.inf], [1., -np.inf]])
    expected = [i for i, trace in enumerate(rows) if not trace[1] <= 1000.]
    assert list(ms2_model._amplitude_rows(rows, 1, 1000.)) == expected
