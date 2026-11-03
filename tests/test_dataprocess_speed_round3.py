"""Exact numerical and execution-boundary regressions for speed round three."""
from dataclasses import replace

import numpy as np
import pytest

from LipidExplorer.dataprocess.prossmzml import acquisition, kernels, processor
from LipidExplorer.dataprocess.prossmzml.contracts import MzmlFeature, MzmlProcessingOptions
from LipidExplorer.dataprocess.prossmzml.reader import MzmlSpectrum


@pytest.mark.parametrize('seed', range(24))
def test_model_boundaries_equal_full_quantitative_kernel(seed):
    if not kernels.NUMBA_AVAILABLE:
        pytest.skip('optional compiled kernels unavailable')
    rng = np.random.default_rng(seed)
    times = np.cumsum(rng.uniform(.001, .02, 173))
    points = np.arange(len(times))
    values = rng.uniform(0, 200, len(times))
    for top in (17, 54, 79, 131, 165):
        values += rng.uniform(1000, 1e7) * np.exp(-.5 * ((points-top)/rng.uniform(1, 14))**2)
    minimum = (1., 1.49, 3., 6.)[seed % 4]
    full, count = kernels._detect_peaks_kernel(values, np.full(len(times), 500.123), times, minimum, 100.)
    boundaries, found = kernels._detect_model_peaks_kernel(values, times, minimum, 100.)
    assert found == count
    np.testing.assert_array_equal(boundaries[:found].view(np.uint64), full[:count, :3].copy().view(np.uint64))


def _feature(index, mass, rt):
    return MzmlFeature(index, mass, rt-.07, rt, rt+.07, 2e5, 1e6, 100.,
                       0, -1, 'Positive')


@pytest.mark.parametrize('seed', range(24))
def test_batched_dda_selection_curation_and_retained_assignment(seed):
    rng = np.random.default_rng(seed)
    options = MzmlProcessingOptions(ion_mode='Positive', num_threads=4,
        ms2_relative_amplitude_cutoff=.03, ms2_amplitude_cutoff=100.,
        ms2_terminal_point_compat=bool(seed % 2))
    spectra = []
    for i in range(90):
        level = 1 if i % 3 == 0 else 2
        # Duplicate RT groups exercise first-on-tie selection.
        rt = (i // 6) * .02
        spectrum = MzmlSpectrum(i, f'scan={i}', i+1, level, rt, 'Positive',
            np.sort(rng.uniform(50, 1000, 70)), rng.uniform(0, 1e6, 70),
            precursor_mz=(499., 500., 501., 800.)[i % 4] if level == 2 else None)
        spectra.append(spectrum)
    context = processor._build_ms2_worker_context(spectra, options)
    features = [_feature(i, (499., 500., 501., 800.)[i % 4]+rng.uniform(-.027, .027),
                         rng.uniform(-.1, .4)) for i in range(80)]
    for _ in range(2):
        expected = [processor._assign_ms2_feature(f, context) for f in features]
        actual = processor._attach_dda_ms2_compiled(features, context, acquisition.Ms2CurationIndex(options))
        if processor.NUMBA_AVAILABLE:
            assert actual == expected
        else:
            assert actual is None
        features = [replace(f, rt_left=f.rt-.001, rt_right=f.rt+.001) for f in expected]


def test_batched_dda_preserves_integer_distances_above_float_exact_range():
    start = 2**53
    spectra = [MzmlSpectrum(start+i, str(i), i, 2, 0., 'Positive',
        np.asarray([100.]), np.asarray([2000.]), precursor_mz=500.) for i in (0, 1)]
    for index, rt in ((0, -1.), (2*start, 0.), (3*start, 1.)):
        spectra.append(MzmlSpectrum(index, str(index), index, 1, rt, 'Positive',
            np.asarray([500.]), np.asarray([2000.])))
    options = MzmlProcessingOptions(ion_mode='Positive')
    context = processor._build_ms2_worker_context(spectra, options)
    features = [replace(_feature(0, 500., 0.), rt_left=-1., rt_right=1., ms1_scan=2*start)]
    actual = processor._attach_dda_ms2_compiled(features, context, None)
    if processor.NUMBA_AVAILABLE:
        assert actual == [processor._assign_ms2_feature(features[0], context)]


def test_batched_dda_nonfinite_feature_uses_original_path():
    spectrum = MzmlSpectrum(0, '0', 0, 2, 0., 'Positive',
        np.asarray([100.]), np.asarray([2000.]), precursor_mz=500.)
    context = processor._build_ms2_worker_context([spectrum], MzmlProcessingOptions(ion_mode='Positive'))
    assert processor._attach_dda_ms2_compiled([_feature(0, 500., np.nan)], context, None) is None


@pytest.mark.parametrize('seed', range(64))
def test_compiled_isotope_weights_match_original_sequential_algorithm(seed):
    rng = np.random.default_rng(seed)
    options = MzmlProcessingOptions(max_charge_number=(1, 2, 4, 8)[seed % 4],
        consider_br_cl_isotopes=bool(seed % 2), centroid_ms1_tolerance=(.001, .01, .1)[seed % 3])
    features = []
    for group in range(20):
        mass = rng.uniform(200, 1500)
        rt = rng.uniform(0, 5)
        height = rng.uniform(1000, 1e8)
        charge = int(rng.integers(1, options.max_charge_number + 1))
        for i in range(6):
            isotope = mass + i * processor.C13_C12 / charge + rng.uniform(-.006, .006)
            feature = _feature(len(features), isotope, rt + rng.uniform(-.04, .04))
            features.append(replace(feature, height=height*rng.uniform(.1, 1.5)**i))
    # Equal mass and reused identities preserve stable traversal and mapping.
    features.extend([features[0], replace(features[0], peak_id=10000)])
    rng.shuffle(features)
    assert processor._assign_isotopes(features, options) == processor._assign_isotopes_reference(features, options)


@pytest.mark.parametrize('mode', ['DDA', 'SWATH', 'AIF'])
@pytest.mark.parametrize('seed', range(12))
def test_extended_assignment_exact_scan_ce_order_and_two_passes(mode, seed):
    rng = np.random.default_rng(seed)
    options = MzmlProcessingOptions(acquisition_type=mode, ion_mode='Positive')
    spectra = []
    for i in range(90):
        level = 1 if i % 3 == 0 else 2
        mass = (499., 500., 501., 800.)[i % 4]
        spectrum = MzmlSpectrum(i, str(i), i+1, level, (i // 6)*.02, 'Positive',
            np.sort(rng.uniform(50, 1000, 40)), rng.uniform(0, 1e6, 40),
            precursor_mz=mass if level == 2 else None, isolation_lower=.5,
            isolation_upper=.5, collision_energy=(10., 10.001, 20., 20.005)[i % 4])
        spectra.append(spectrum)
    features = [_feature(i, (499., 500., 501., 800.)[i % 4]+rng.uniform(-.027, .027),
                         rng.uniform(-.1, .4)) for i in range(80)]
    for _ in range(2):
        expected = acquisition._assign_ms2_reference(features, spectra, options)
        assert acquisition.assign_ms2(features, spectra, options) == expected
        features = [replace(f, rt_left=f.rt-.001, rt_right=f.rt+.001) for f in expected]


@pytest.mark.parametrize('line', [
    '123.456789123 9999.9876543', '  .001\t000123. ', '123. 4.',
    '123 4 "ion with 56 numbers"', '12"comment"34 56', '1e3 4e2',
    '-123 -456', '1.2.3 4 5', 'NaN Inf 123 456', '"comment" 123 456',
    '123 456"comment"7', '123 456,789', '１２３ ４５６', '', '.',
])
def test_msp_fast_tokens_preserve_archived_numeric_parser(line):
    from LipidExplorer.dataprocess.align import msp_scoring
    assert msp_scoring._parse_msp_peak(line) == msp_scoring._parse_msp_peak_reference(line)


@pytest.mark.parametrize('groups', [False, True])
@pytest.mark.parametrize('namespace', ['http://psi.hupo.org/ms/mzml', '', 'urn:custom'])
def test_filtered_xml_matches_original_values_and_dtypes(tmp_path, monkeypatch, groups, namespace):
    from tests.test_dataprocess_exactness import mzml
    from LipidExplorer.dataprocess.prossmzml import reader
    path = tmp_path/'sample.mzML'
    xml = mzml(groups=groups, compressed=True, bits=32)
    if namespace:
        xml = xml.replace('http://psi.hupo.org/ms/mzml', namespace)
    else:
        xml = xml.replace(' xmlns="http://psi.hupo.org/ms/mzml"', '')
    path.write_text(xml)
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    monkeypatch.setenv('LIPIDEXPLORER_XML_BACKEND', 'etree')
    expected = reader.read_mzml(path, msdial_provider_compat=True).spectra[0]
    monkeypatch.setenv('LIPIDEXPLORER_XML_BACKEND', 'auto')
    actual = reader.read_mzml(path, msdial_provider_compat=True).spectra[0]
    for key in actual.__dataclass_fields__:
        a, b = getattr(actual, key), getattr(expected, key)
        if isinstance(a, np.ndarray):
            assert a.dtype == b.dtype and a.flags.writeable == b.flags.writeable
            assert a.tobytes() == b.tobytes()
        else:
            assert a == b


@pytest.mark.parametrize('seed', range(12))
def test_fused_baseline_gate_fit_matches_materialized_matrices(seed):
    from LipidExplorer.dataprocess.prossmzml import ms2_model
    rng = np.random.default_rng(seed)
    points = np.arange(61.)
    top = 30
    times = points * .013
    traces = rng.uniform(0, 5000, (23, len(points)))
    traces += rng.uniform(1e3, 1e7, (len(traces), 1)) * np.exp(-.5*((points-top)/7)**2)
    masses = rng.uniform(50, 1500, len(traces))
    vectors = {key: np.exp(-.5*((points-(top+(i-2)*5))/6)**2)
               for i, key in enumerate('ABCDE')}
    if seed % 3 == 0:
        vectors.update({key:vectors['C'] for key in 'ABCDE'})
    cutoff = (0., 1e4, 1e9)[seed % 3]
    corrected = ms2_model.baseline_correct_batch(times, traces, top)
    selected = ms2_model._amplitude_rows(corrected, top, cutoff)
    for pattern in ms2_model._NEIGHBORS:
        expected = ms2_model.fit_spectrum(vectors, pattern, top, corrected[selected],
            masses[selected], array_output=True)
        actual = ms2_model.fit_spectrum(vectors, pattern, top, traces, masses,
            array_output=True, baseline_times=times, amplitude_cutoff=cutoff)
        if expected is None:
            assert actual is None
        else:
            np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))


@pytest.mark.parametrize('encoding', ['utf-8', 'utf-16'])
def test_dtd_and_entity_xml_keep_original_parser(tmp_path, encoding, monkeypatch):
    from tests.test_dataprocess_exactness import mzml
    from LipidExplorer.dataprocess.prossmzml import reader
    path = tmp_path/'entities.mzML'
    xml = mzml().replace('value="120"', 'value="&rt;"')
    xml = '<!DOCTYPE mzML [<!ENTITY rt "120">]>' + xml
    path.write_text(xml, encoding=encoding)
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    with path.open('rb') as handle:
        assert not reader._can_filter_xml_events(handle)
        assert handle.tell() == 0
    assert reader.read_mzml(path).spectra[0].rt == 2.


@pytest.mark.parametrize('seed', range(16))
def test_scoped_cv_lookup_keeps_aliases_and_last_value_precedence(seed):
    from xml.etree import ElementTree as ET
    from LipidExplorer.dataprocess.prossmzml import reader
    rng = np.random.default_rng(seed)
    element = ET.Element('spectrum')
    keys = list(reader._SPECTRUM_CV | reader._RT_CV | reader._PRECURSOR_CV)
    for i in range(120):
        attrs = {'accession':str(rng.choice(keys + ['MS:unknown', ''])),
                 'name':str(rng.choice(keys + ['irrelevant', ''])).upper(),
                 'value':str(i), 'unitName':'second'}
        ET.SubElement(element, 'cvParam', attrs)
    all_params = reader._cv_params(element)
    for wanted in (reader._SPECTRUM_CV, reader._RT_CV, reader._PRECURSOR_CV):
        assert reader._cv_params(element, wanted) == {k:v for k,v in all_params.items() if k in wanted}


@pytest.mark.parametrize('seed', range(12))
def test_model_workspace_reuse_does_not_leak_previous_noise_or_boundaries(seed):
    if not kernels.NUMBA_AVAILABLE:
        pytest.skip('optional kernels unavailable')
    rng = np.random.default_rng(seed)
    times = np.arange(131.) * .007
    workspace = rng.uniform(-1e30, 1e30, (6, len(times)))
    for scale in (1e7, 1e3, 0., 1e12):
        values = rng.uniform(0, 100, len(times))
        values += scale*np.exp(-.5*((np.arange(len(times))-rng.uniform(20, 110))/7)**2)
        full, count = kernels._detect_peaks_kernel(values, np.full(len(times), 500.), times, 3., 100.)
        rows, found = kernels._detect_model_peaks_kernel(values, times, 3., 100., workspace)
        assert found == count
        np.testing.assert_array_equal(rows[:found].view(np.uint64), full[:count, :3].copy().view(np.uint64))


@pytest.mark.parametrize('seed', range(24))
def test_amplitude_range_rejection_matches_original_python_detector(seed):
    from LipidExplorer.dataprocess.prossmzml.peak_detection import _detect_peaks_python
    rng = np.random.default_rng(seed)
    times = np.arange(101.) * .013
    points = np.arange(len(times))
    baseline = (0., 1e5, 1e12, 1e15)[seed % 4]
    values = baseline + rng.uniform(0, 30, len(times))
    values += (100., 1000., 10000.)[seed % 3]*np.exp(-.5*((points-50)/8)**2)
    masses = np.full(len(times), 500.123456789)
    extent = float(values.max()-values.min())
    for cutoff in (np.nextafter(extent, np.inf), extent, np.nextafter(extent, -np.inf), 0.):
        expected = _detect_peaks_python(values, masses, times, 3., cutoff)
        rows, count = kernels._detect_peaks_kernel(values, masses, times, 3., cutoff)
        assert [(int(p[0]), int(p[1]), int(p[2])) for p in rows[:count]] == [(p.left,p.top,p.right) for p in expected]
    for value in (0., -0., 1e-300, 1., 1e100):
        constant = np.full(len(times), value)
        assert _detect_peaks_python(constant, masses, times, 3., 0.) == []
        assert kernels._detect_peaks_kernel(constant, masses, times, 3., 0.)[1] == 0
