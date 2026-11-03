"""Bitwise regression of the original shared-pointer MS2 EIC loop."""
from types import SimpleNamespace
from dataclasses import asdict
import json

import numpy as np
import pytest

from LipidExplorer.dataprocess.prossmzml.acquisition import (
    _retrieve_product_intensities_scalar,
    retrieve_product_intensities,
)
from LipidExplorer.dataprocess.prossmzml.ms2_model import (
    _inner, _inner_scalar, peak_quality, _peak_quality_scalar,
    baseline_correct, _baseline_correct_scalar,
)
from LipidExplorer.dataprocess.prossmzml.contracts import MzmlProcessingResult


def original_loop(masses, spectrum, tolerance):
    # Pre-compilation source body, including the final-pointer early exit.
    output = np.zeros(len(masses), dtype=np.float64)
    pointer = 0
    for i, mass in enumerate(masses):
        value = 0.0
        for j in range(pointer, len(spectrum.mz)):
            mz = float(spectrum.mz[j])
            if mz < mass - tolerance:
                continue
            if abs(mass - mz) < tolerance:
                value += float(spectrum.intensity[j])
            else:
                pointer = j
                break
        output[i] = value
        if pointer == len(spectrum.mz) - 1:
            break
    return output


@pytest.mark.parametrize('seed', range(24))
def test_product_kernel_preserves_original_bits(seed):
    rng = np.random.default_rng(seed)
    mz = np.sort(rng.uniform(50, 2000, 200))
    intensity = rng.uniform(0, 1e12, len(mz))
    targets = np.sort(rng.uniform(49, 2001, 100))
    tolerance = float(np.float32(.025))
    cases = [
        (targets, mz, intensity, tolerance),
        (targets[::-1], mz, intensity, tolerance),
        ([], mz, intensity, tolerance),
        (targets, [], [], tolerance),
        ([1., 1., 2., 2., 3.], [1., 2.], [3., 7.], tolerance),
        ([100.], [100. - tolerance, 100., 100. + tolerance], [9., 3., 7.], tolerance),
        ([100., 100.], [99.999, 100., 100.001], [2.**53, 1., -(2.**53)], tolerance),
        ([100.], [np.nextafter(100. - tolerance, np.inf),
                   np.nextafter(100. + tolerance, -np.inf)], [2., 7.], tolerance),
        (targets, mz, intensity, 0.),
    ]
    for masses, x, y, tol in cases:
        masses = [float(v) for v in masses]
        spectrum = SimpleNamespace(mz=np.asarray(x, dtype=np.float64),
                                   intensity=np.asarray(y, dtype=np.float64))
        expected = original_loop(masses, spectrum, tol)
        actual = retrieve_product_intensities(masses, spectrum, tol)
        fallback = _retrieve_product_intensities_scalar(
            np.asarray(masses), spectrum.mz, spectrum.intensity, tol)
        np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))
        np.testing.assert_array_equal(fallback.view(np.uint64), expected.view(np.uint64))


@pytest.mark.parametrize('seed', range(24))
def test_ms2_model_scalar_kernels_preserve_bits(seed):
    rng = np.random.default_rng(seed)
    for length in (0, 1, 7, 33, 236):
        a = rng.uniform(-1e8, 1e8, length)
        b = rng.uniform(-1e8, 1e8, length)
        for square in (False, True):
            expected = _inner_scalar(a.tolist(), b, square)
            actual = _inner(a.tolist(), b, square)
            assert np.asarray(actual).view(np.uint64) == np.asarray(expected).view(np.uint64)
    signal = rng.uniform(1000, 1e8, 236)
    for top in (1, 117, 234):
        peak = SimpleNamespace(left=0, top=top, right=235)
        expected = _peak_quality_scalar(signal, peak.left, peak.top, peak.right)
        actual = peak_quality(signal, peak)
        np.testing.assert_array_equal(np.asarray(actual).view(np.uint64),
                                      np.asarray(expected).view(np.uint64))


@pytest.mark.parametrize('seed', range(24))
def test_baseline_kernel_preserves_bits_and_unchecked_int_edges(seed):
    rng = np.random.default_rng(seed)
    times = np.sort(rng.uniform(0, 20, 236))
    values = rng.uniform(0, 1e12, 236)
    cases = [(times, values, top) for top in (0, 117, 235)]
    cases += [
        (np.zeros(5), np.full(5, 100.), 2),
        (np.arange(5.), np.zeros(5), 2),
        (np.arange(5.), np.full(5, 2.**31), 2),
        (np.arange(5.), np.full(5, -(2.**31)), 2),
        (np.array([1.]), np.array([10.]), 0),
    ]
    for x, y, top in cases:
        with np.errstate(divide='ignore', invalid='ignore'):
            expected = _baseline_correct_scalar(x, y, top)
        actual = baseline_correct(x, y, top)
        np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))


@pytest.mark.parametrize('indent', (None, 2))
def test_streamed_single_json_matches_original_bytes(tmp_path, indent):
    from LipidExplorer.dataprocess.prossmzml.contracts import (
        MzmlFeature, Ms2Peak, Ms2DeconvolutionSpectrum, Ms2DeconvolutionCollection,
    )
    feature = MzmlFeature(0, 500., 1., 2., 3., 1000., 5000., 50., 5, 6, 'Positive',
                          name='血清', ms2=(Ms2Peak(100.123, 52.4),), estimated_noise=0.)
    collections = tuple(Ms2DeconvolutionCollection(ce, (
        Ms2DeconvolutionSpectrum(0, 6, feature.ms2),)) for ce in (20., 40.))
    result = MzmlProcessingResult('input.mzML', (feature,), collections, 20.)
    target = tmp_path / 'native.json'
    target.write_text('previous')
    target.chmod(0o640)
    result.write_json(target, indent=indent)
    assert target.read_text() == json.dumps(asdict(result), ensure_ascii=False,
                                            indent=indent, allow_nan=False) + '\n'
    assert target.stat().st_mode & 0o777 == 0o640


def test_streamed_json_error_keeps_previous_output(tmp_path):
    target = tmp_path / 'native.json'
    target.write_text('previous')
    result = MzmlProcessingResult('input.mzML', (), primary_collision_energy=float('nan'))
    with pytest.raises(ValueError):
        result.write_json(target)
    assert target.read_text() == 'previous'
    assert list(tmp_path.iterdir()) == [target]
