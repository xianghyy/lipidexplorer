"""Independent Numpress decoding and full encoded mzML processing regressions."""
import base64
from dataclasses import replace
import json
from pathlib import Path
import struct
import zlib

import numpy as np
import pytest

from LipidExplorer.dataprocess import MzmlProcessingOptions, MzmlAlignmentOptions, process_mzml, align_mzml
from LipidExplorer.dataprocess.prossmzml import reader
from LipidExplorer.dataprocess.prossmzml.numpress import NumpressError, decode_numpress
from LipidExplorer.dataprocess.prossmzml.acquisition import prepare_collision_energies
from scripts.benchmark_dataprocess import compare_single, compare_alignment, compare_alignment_internal
from scripts.verify_dataprocess_completion import assert_equal_comparison
from scripts.generate_dataprocess_modes import build
from LipidExplorer.dataprocess.prossmzml.ms2_model import deconvolve_chromatograms
from LipidExplorer.dataprocess.prossmzml.acquisition import mass_window, width_summary
from LipidExplorer.dataprocess import MzmlFeature

REFERENCE = json.loads((Path(__file__).parent/'data/dataprocess_inputs_reference.json').read_text())
REAL = json.loads((Path(__file__).parent/'data/dataprocess_real_ms2_reference.json').read_text())
REAL_MODELS = json.loads(zlib.decompress(base64.b64decode(REAL['cases_zlib'])))


@pytest.fixture(autouse=True)
def no_caches(monkeypatch):
    for kind in ('MZML', 'FEATURE', 'MSP'):
        monkeypatch.setenv(f'LIPIDEXPLORER_{kind}_CACHE', '0')


@pytest.mark.parametrize('case', REFERENCE['numpress'])
def test_decoder_matches_unmodified_official_cpp(case):
    raw = base64.b64decode(case['binary'])
    assert list(decode_numpress(raw, case['mode'])) == case['expected']
    for compressed in (False, True):
        encoded = zlib.compress(raw) if compressed else raw
        value = reader._decode_array(base64.b64encode(encoded).decode(), bits=64,
                                     compressed=compressed, numpress=case['mode'])
        assert list(value) == case['expected']


@pytest.mark.parametrize('case', REFERENCE['pipeline'], ids=lambda x:x['encoding']+str(x['compressed']))
def test_encoded_single_and_alignment_match_old_algorithms(case, tmp_path):
    paths = [tmp_path/f'swath_{sample}.mzML' for sample in ('a', 'b')]
    for p, encoded in zip(paths, case['input_xml_zlib']):
        p.write_bytes(zlib.decompress(base64.b64decode(encoded)))
    options = MzmlProcessingOptions(**case['options'])
    assert_equal_comparison(compare_single(case['single'], process_mzml(paths[0], options)))
    result = align_mzml(paths, options, MzmlAlignmentOptions(max_parallel_files=1, legacy_file_order=False))
    assert_equal_comparison(compare_alignment(case['alignment']['legacy'], result))
    assert_equal_comparison(compare_alignment_internal(case['alignment']['internal_rows'], result))


@pytest.mark.parametrize('bits,values', [(32, [-2147483648, -1, 0, 2147483647]),
    (64, [-9223372036854775808, -1, 0, 9223372036854775807])])
@pytest.mark.parametrize('compressed', [False, True])
def test_signed_integer_arrays_and_tuple_fallback(monkeypatch, bits, values, compressed):
    raw = struct.pack('<'+('i' if bits==32 else 'q')*len(values), *values)
    if compressed: raw = zlib.compress(raw)
    encoded = base64.b64encode(raw).decode()
    assert list(reader._decode_array(encoded, compressed=compressed, bits=bits, integer=True)) == values
    monkeypatch.setattr(reader, 'np', None)
    assert reader._decode_array(encoded, compressed=compressed, bits=bits, integer=True) == tuple(values)


@pytest.mark.parametrize('mode,payload', [('linear', b''), ('linear', b'12345678x'),
    ('linear', struct.pack('>d', 0.)+b'1234'), ('slof', struct.pack('>d', 1.)+b'x'),
    ('pic', b'\x00'), ('pic', b'\x10'), ('unknown', b'')])
def test_malformed_numpress_rejected(mode, payload):
    with pytest.raises(NumpressError): decode_numpress(payload, mode)


def test_base64_and_conflicting_cv_fail(tmp_path):
    from tests.test_dataprocess_exactness import mzml
    for xml in [mzml().replace('<binary>', '<binary>!'),
        mzml().replace('MS:1000523', 'MS:1000519"/><cvParam accession="MS:1000523'),
        mzml().replace('MS:1000576', 'MS:1002312"/><cvParam accession="MS:1002313')]:
        path=tmp_path/'bad.mzML';path.write_text(xml)
        with pytest.raises(reader.MzmlFormatError): reader.read_mzml(path)


def test_auto_aif_and_explicit_adapter_equal(tmp_path):
    build(tmp_path, 'aif', ms2_baseline=50.)
    options = MzmlProcessingOptions(ion_mode='Positive', acquisition_type='AIF',
                                  mass_range_begin=490, mass_range_end=510, retention_time_end=5, num_threads=1)
    auto = process_mzml(tmp_path/'aif_a.mzML', options)
    explicit = process_mzml(tmp_path/'aif_a.mzML', replace(options, collision_energy_source='precursor'))
    assert auto == explicit
    assert [c.collision_energy for c in auto.ms2_collections] == [20., 40.]


def test_auto_preserves_existing_provider_ce_and_non_aif():
    s = reader.MzmlSpectrum(0, 'scan=1', 1, 2, 1., 'Positive', np.array([100.]), np.array([1.]),
                            collision_energy=30., precursor_collision_energy=40.)
    options = MzmlProcessingOptions(acquisition_type='AIF')
    assert prepare_collision_energies((s,), options) == (s,)
    missing = replace(s, collision_energy=0.)
    assert prepare_collision_energies((missing,), options)[0].collision_energy == 40.
    for mode in ('DDA', 'SWATH', 'DIA'):
        assert prepare_collision_energies((missing,), replace(options, acquisition_type=mode)) == (missing,)


@pytest.mark.parametrize('case', REAL_MODELS, ids=lambda c:str(c['input']['peak_id']))
def test_real_dia_models_match_archived_handler(case):
    q = case['input']
    result = deconvolve_chromatograms(q['times'], [np.array(t) for t in q['traces']],
                                     q['masses'], q['top'], MzmlProcessingOptions())
    assert (None if result is None else [list(p) for p in result]) == case['expected']


def test_real_dia_summary_uses_source_upper_middle():
    widths = json.loads(zlib.decompress(base64.b64decode(REAL['widths_zlib'])))
    features = [MzmlFeature(i, 100., 0., 0., w, 1., 1., 1., -1, -1, 'Negative') for i,w in enumerate(widths)]
    # The old JSON serializes a Single with its shortest roundtrip decimal.
    assert width_summary(features)[1] == float(np.float32(REAL['source_median_width']))


def test_assignment_and_product_windows_have_distinct_source_boundaries():
    spectrum = reader.MzmlSpectrum(0, 'scan=1', 1, 2, 1., 'Negative', (), (),
        precursor_mz=330., isolation_target_mz=330., isolation_lower=10., isolation_upper=10.)
    assert mass_window(spectrum, 340.01, .025, 'SWATH', assignment=True)
    assert not mass_window(spectrum, 340.01, .025, 'SWATH')
    assert mass_window(spectrum, 320., .025, 'SWATH')
    assert not mass_window(spectrum, 320.-.025, .025, 'SWATH', assignment=True)


@pytest.mark.parametrize('noise', [0., float(np.float32(1./3)), 1.e-35, 1.])
def test_complete_json_roundtrip_preserves_explicit_noise(noise):
    from dataclasses import asdict
    from LipidExplorer.dataprocess.prossmzml.contracts import (
        MzmlProcessingResult, result_from_json, _noise_from_json,
    )
    from LipidExplorer.dataprocess.align.contracts import (
        MzmlAlignedFeature, MzmlAlignedValue, MzmlAlignmentResult,
        MzmlAlignmentSample, alignment_from_json,
    )
    feature = MzmlFeature(0, 100., 1., 1.1, 1.2, 1000., 500.,
                          float(np.float32(1./3)), 1, -1, 'Negative', estimated_noise=noise)
    single = MzmlProcessingResult('sample.mzML', (feature,))
    assert result_from_json(json.loads(json.dumps(asdict(single)))) == single
    value = MzmlAlignedValue(0, True, False, 0, 100., 1., 1.1, 1.2,
                             1000., 500., feature.signal_to_noise, 1, -1, noise)
    aligned = MzmlAlignmentResult('Negative', 0, (MzmlAlignmentSample(0, 'sample', 'sample.mzML'),),
        (MzmlAlignedFeature(0, 100., 1.1, 0, 0, 1, float(np.float32(100./3)), (), (value,)),),
        alignment_parameters={})
    for camel_case in (False, True):
        assert alignment_from_json(json.loads(json.dumps(aligned.to_dict(camel_case=camel_case)))) == aligned
    # Missing legacy fields and explicit null still use the old default.
    assert _noise_from_json({}) == _noise_from_json({'EstimatedNoise': None}) == 1.
