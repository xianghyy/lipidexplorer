"""Focused migration boundaries and deterministic optimization regressions."""
import base64
import struct
import zlib

import numpy as np
import pytest

from LipidExplorer.dataprocess.prossmzml.reader import MzmlFormatError, read_mzml
from LipidExplorer.dataprocess.prossmzml.contracts import MzmlProcessingOptions
from LipidExplorer.dataprocess.prossmzml.processor import NativeMzmlProcessor
from LipidExplorer.dataprocess.prossmzml.quantitation import recalculate_peak
from LipidExplorer.dataprocess.align.quantitation import _nearest_gap_peak, integrate_gap
from LipidExplorer.dataprocess.align import msp_scoring as msp
from LipidExplorer.dataprocess.align.native import _detected_rt_mean
from LipidExplorer.dataprocess import execution


def mzml(bits=64, compressed=False, groups=False, unit_name=False, profile=False):
    dtype = 'f' if bits == 32 else 'd'
    arrays = []
    for kind, data in [('MS:1000514', [100., 101., 102.]), ('MS:1000515', [10., 20., 30.])]:
        raw = struct.pack('<3' + dtype, *data)
        if compressed:
            raw = zlib.compress(raw)
        flags = f'<cvParam accession="MS:100052{1 if bits == 32 else 3}"/><cvParam accession="MS:100057{4 if compressed else 6}"/>'
        if groups:
            flags = '<referenceableParamGroupRef ref="encoding"/>'
        arrays.append(f'<binaryDataArray><cvParam accession="{kind}"/>{flags}<binary>{base64.b64encode(raw).decode()}</binary></binaryDataArray>')
    reference = ''
    if groups:
        reference = f'<referenceableParamGroupList><referenceableParamGroup id="encoding"><cvParam accession="MS:100052{1 if bits == 32 else 3}"/><cvParam accession="MS:100057{4 if compressed else 6}"/></referenceableParamGroup></referenceableParamGroupList>'
    unit = 'unitName="second"' if unit_name else 'unitAccession="UO:0000010"'
    return f'<mzML xmlns="http://psi.hupo.org/ms/mzml">{reference}<run><spectrumList><spectrum id="scan=1" index="0" defaultArrayLength="3"><cvParam accession="MS:1000511" value="1"/><cvParam accession="MS:1000129"/><cvParam accession="MS:100012{8 if profile else 7}"/><scanList><scan><cvParam accession="MS:1000016" value="120" {unit}/></scan></scanList><binaryDataArrayList>{"".join(arrays)}</binaryDataArrayList></spectrum></spectrumList></run></mzML>'


@pytest.fixture(autouse=True)
def disable_data_caches(monkeypatch):
    monkeypatch.setenv('LIPIDEXPLORER_MZML_CACHE', '0')
    monkeypatch.setenv('LIPIDEXPLORER_FEATURE_CACHE', '0')


@pytest.mark.parametrize('bits', [32, 64])
@pytest.mark.parametrize('compressed', [False, True])
@pytest.mark.parametrize('groups', [False, True])
def test_decode_encodings_and_reference_groups(tmp_path, bits, compressed, groups):
    path = tmp_path / 'sample.mzML'
    path.write_text(mzml(bits, compressed, groups, unit_name=True))
    s = read_mzml(path).spectra[0]
    assert s.rt == 2.0 and s.centroided is True and s.polarity == 'Negative'
    assert np.array_equal(s.mz, [100., 101., 102.])
    assert np.array_equal(s.intensity, [10., 20., 30.])
    compatible = read_mzml(path, msdial_provider_compat=True).spectra[0]
    assert np.array_equal(compatible.mz, s.mz[:-1])


def test_decode_fails_on_unsupported_or_malformed_input(tmp_path):
    path = tmp_path / 'sample.mzML'
    for xml in [mzml().replace('MS:1000576', 'MS:1002312'),
                mzml().replace('defaultArrayLength="3"', 'defaultArrayLength="4"'),
                mzml(groups=True).replace('ref="encoding"', 'ref="absent"')]:
        path.write_text(xml)
        with pytest.raises(MzmlFormatError):
            read_mzml(path)


def test_profile_and_dia_enter_supported_paths(tmp_path):
    path = tmp_path / 'profile.mzML'
    path.write_text(mzml(profile=True))
    # A one-scan file contains no chromatographic feature. Both paths must
    # accept the encoding; non-empty source-oracle cases live in modes tests.
    assert not NativeMzmlProcessor().process_single(path).features
    assert not NativeMzmlProcessor().process_single(
        path, MzmlProcessingOptions(acquisition_type='DIA')).features


def test_full_file_mixed_polarity_validation(tmp_path):
    from xml.etree import ElementTree as ET
    root = ET.fromstring(mzml())
    ns = '{http://psi.hupo.org/ms/mzml}'
    spectra = root.find('.//' + ns + 'spectrumList')
    second = ET.fromstring(ET.tostring(spectra[0]).decode().replace('MS:1000129', 'MS:1000130'))
    second.set('index', '1'); second.set('id', 'scan=2'); spectra.append(second)
    path = tmp_path / 'mixed.mzML'; path.write_bytes(ET.tostring(root))
    with pytest.raises(ValueError, match='one polarity'):
        NativeMzmlProcessor().process_single(path, _trace_contexts={})


def py(function):
    return getattr(function, 'py_func', function)


@pytest.mark.parametrize('seed', range(6))
def test_compiled_quantitation_exact(seed):
    rng = np.random.default_rng(seed)
    rts = np.cumsum(rng.uniform(.001, .05, 47))
    for heights in [rng.integers(0, 15000, 47).astype(float), np.zeros(47), np.ones(47)]:
        args = (rts, heights, rts[6], rts[20], rts[37], 3.125, 3, 3, 1000.)
        assert recalculate_peak(*args) == py(recalculate_peak)(*args)
        for force in [False, True]:
            assert _nearest_gap_peak(rts, heights, rts[20], .1, force) == py(_nearest_gap_peak)(rts, heights, rts[20], .1, force)
        assert integrate_gap(rts, heights, 5, 40) == py(integrate_gap)(rts, heights, 5, 40)


def test_msp_compilation_keeps_final_scores_and_flags(monkeypatch):
    rng = np.random.default_rng(77)
    for size in [0, 1, 2, 7, 80]:
        query = tuple(zip(sorted(rng.uniform(50, 500, size)), rng.uniform(1, 100, size)))
        ref = msp.MspReference(0, 'reference', 500., 'key', tuple(zip(sorted(rng.uniform(50, 500, 15)), rng.uniform(1, 100, 15))))
        compiled = msp._score_reference(500., query, ref, .01)
        with monkeypatch.context() as ctx:
            ctx.setattr(msp, 'NUMBA_AVAILABLE', False)
            reference = msp._score_reference(500., query, ref, .01)
        assert compiled == reference


def test_container_keeps_three_and_separates_sample_score():
    candidates = (
        msp.MspCandidate(0, 'suggestion', 1.9, False, True, 5),
        msp.MspCandidate(1, 'reference', 1.8, True, False, 6),
        msp.MspCandidate(2, 'suggestion2', 1.7, False, True, 5),
        msp.MspCandidate(3, 'excluded', 1.6, True, False, 6),
    )
    match = msp.MspMatch(1, 'reference', 1.8, True, False, 6, 1.9, candidates)
    assert match.container.candidates == candidates[:3]
    assert match.container.representative == candidates[1]
    assert match.result_total_score == 1.9
    assert match.container.msp_based_match_result is None


def test_affinity_caps_workers(monkeypatch):
    monkeypatch.setattr(execution.os, 'sched_getaffinity', lambda pid: {0, 1})
    assert execution.worker_count(64) <= 2
    assert execution.worker_count(64, 1) == 1


def test_gap_center_preserves_sample_addition_order():
    from types import SimpleNamespace
    values = [SimpleNamespace(rt=1.0)] + [SimpleNamespace(rt=2.0 ** -54)] * 8
    assert _detected_rt_mean(values) == 1.0 / 9.0
