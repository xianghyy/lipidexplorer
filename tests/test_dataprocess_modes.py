"""Exact (no tolerance) old-DLL regressions for profile and DIA/AIF MS2Dec."""
import json
from pathlib import Path

import pytest

from LipidExplorer.dataprocess.prossmzml.acquisition import (
    acquisition_type, chromatographic_deconvolution, mass_window,
)
from LipidExplorer.dataprocess.prossmzml.centroiding import centroid_profile
from LipidExplorer.dataprocess.prossmzml.contracts import MzmlProcessingOptions
from LipidExplorer.dataprocess.prossmzml.ms2_model import fit_spectrum, deconvolve_chromatograms
from LipidExplorer.dataprocess.prossmzml.reader import MzmlSpectrum, read_mzml


REFERENCE = json.loads((Path(__file__).parent / 'data/dataprocess_modes_reference.json').read_text())


@pytest.mark.parametrize('case', REFERENCE['centroid'])
def test_profile_centroid_old_dll(case):
    data = case['input']
    mz, heights = centroid_profile([p[0] for p in data['peaks']],
                                  [p[1] for p in data['peaks']], data['threshold'])
    assert list(map(list, zip(mz, heights))) == case['expected']


@pytest.mark.parametrize('case', REFERENCE['fit-model'])
def test_nine_model_patterns_old_dll(case):
    data = case['input']
    result = fit_spectrum(data['vectors'], data['pattern'], data['top'], data['traces'], data['masses'])
    assert (None if result is None else list(map(list, result))) == case['expected']


@pytest.mark.parametrize('case', REFERENCE['deconvolve'])
def test_model_detection_and_deconvolution_old_dll(case):
    data = case['input']
    options = MzmlProcessingOptions(minimum_amplitude=data['minimum_amplitude'],
                                    ms2_sigma_window=data.get('sigma', .5),
                                    ms2_average_peak_width=data.get('width', 30.))
    result = deconvolve_chromatograms(data['times'], data['traces'], data['masses'], data['top'], options)
    assert (None if result is None else list(map(list, result))) == case['expected']


@pytest.mark.parametrize('mode', ['SWATH', 'DIA', 'AIF'])
def test_acquisition_windows_and_default_deconvolution(mode):
    options = MzmlProcessingOptions(acquisition_type=mode)
    assert chromatographic_deconvolution(options)
    spectrum = MzmlSpectrum(0, 'scan=1', 1, 2, 1., 'Positive', [], [],
                            precursor_mz=501., isolation_target_mz=500.,
                            isolation_lower=10., isolation_upper=15.)
    assert mass_window(spectrum, 490., .01, acquisition_type(options))
    assert mass_window(spectrum, 514.99, .01, acquisition_type(options))
    assert not mass_window(spectrum, 515., .01, acquisition_type(options))
    assert not mass_window(spectrum, 489.99, .01, acquisition_type(options))
    assert not chromatographic_deconvolution(MzmlProcessingOptions())


def test_activation_energy_retained_separately_from_old_provider_spectrum_ce(tmp_path, monkeypatch):
    from tests.test_dataprocess_exactness import mzml
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    path = tmp_path / 'ce.mzML'
    path.write_text(mzml().replace('<binaryDataArrayList>', '<precursorList><precursor><activation>'
        '<cvParam accession="MS:1000045" value="40"/></activation></precursor></precursorList><binaryDataArrayList>'))
    original = read_mzml(path).spectra[0]
    compatible = read_mzml(path, msdial_provider_compat=True).spectra[0]
    assert original.collision_energy == original.precursor_collision_energy == 40.
    assert compatible.collision_energy == 0.
    assert compatible.precursor_collision_energy == 40.


def test_cli_method_auto_and_explicit_controls():
    pairs = MzmlProcessingOptions(acquisition_type='AIF', target_collision_energy=40.).to_cli_args()
    args = dict(zip(pairs[::2], pairs[1::2]))
    assert args['--do-ms2-chrom-deconvolution'] == 'True'
    assert args['--target-collision-energy'] == '40.0'


@pytest.mark.parametrize('case', REFERENCE['pipeline'], ids=lambda c:c['name'])
def test_complete_pipeline_old_dll(case, tmp_path, monkeypatch):
    from dataclasses import asdict
    from scripts.generate_dataprocess_modes import build
    from LipidExplorer.dataprocess import process_mzml
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    monkeypatch.setenv('LIPIDEXPLORER_FEATURE_CACHE', '0')
    build(tmp_path, case['mode'])
    # Historical fixture predates the auto activation adapter; its oracle used
    # the archived provider's zero spectrum CE. Pin that input convention.
    result = process_mzml(tmp_path/(case['mode']+'_a.mzML'), MzmlProcessingOptions(
        **({'collision_energy_source': 'provider'} | case['options'])))
    assert len(result.features) == len(case['expected'])
    for feature, expected in zip(result.features, case['expected']):
        actual = asdict(feature)
        actual['ms2'] = [{'mz':p.mz, 'intensity':p.intensity} for p in feature.ms2]
        assert {key:actual[key] for key in expected} == expected


@pytest.mark.parametrize('case', REFERENCE['alignment'], ids=lambda c:c['mode'])
def test_alignment_gap_and_representative_ms2_old_dll(case, tmp_path, monkeypatch):
    from scripts.generate_dataprocess_modes import build
    from scripts.benchmark_dataprocess import compare_alignment, compare_alignment_internal
    from LipidExplorer.dataprocess import align_mzml, MzmlAlignmentOptions
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    monkeypatch.setenv('LIPIDEXPLORER_FEATURE_CACHE', '0')
    build(tmp_path, case['mode']); build(tmp_path, case['mode'], variant=True)
    paths = [tmp_path/(s['name']+'.mzML') for s in case['legacy']['samples']]
    result = align_mzml(paths, MzmlProcessingOptions(**case['options']), MzmlAlignmentOptions(legacy_file_order=False))
    for comparison in (compare_alignment(case['legacy'], result), compare_alignment_internal(case['internal'], result)):
        assert not comparison['field_differences']
        assert not comparison['reference_only'] and not comparison['python_only']
        assert not any(v for k,v in comparison.items() if k.startswith('duplicate_'))
    assert sum(v.gap_filled for feature in result.features for v in feature.values) == 1
