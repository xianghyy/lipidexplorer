"""Independent encoding/CE regressions. No downloads or production .NET calls.

Numpress expected bytes/values come from the unmodified official C++ source.
The archived MS-DIAL reader lacks these encodings: compare its algorithms on
lossless float64 representations of the exact decoded arrays instead.
"""
from __future__ import annotations

import argparse
import base64
import ctypes
from dataclasses import asdict, replace
import hashlib
import json
import os
from pathlib import Path
import random
import struct
import subprocess
import sys
from xml.etree import ElementTree as ET
import zlib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from LipidExplorer.dataprocess import MzmlProcessingOptions, MzmlAlignmentOptions, process_mzml, align_mzml
from LipidExplorer.dataprocess.prossmzml.numpress import decode_numpress
from LipidExplorer.dataprocess.prossmzml.reader import read_mzml
from scripts.generate_dataprocess_modes import build
from scripts.benchmark_dataprocess import compare_single, compare_alignment, compare_alignment_internal
from scripts.verify_dataprocess_completion import assert_equal_comparison, collections_dict

NS = '{http://psi.hupo.org/ms/mzml}'
ET.register_namespace('', NS[1:-1])
MODES = ['linear', 'pic', 'slof']


class OfficialNumpress:
    def __init__(self, output):
        source = ROOT/'scripts/dataprocess_numpress_oracle'
        library = output/'libnumpress_reference.so'
        subprocess.run(['g++', '-shared', '-fPIC', '-O2', source/'MSNumpress.cpp',
                        source/'wrapper.cpp', '-o', library], check=True)
        self.lib = ctypes.CDLL(str(library))
        self.lib.np_encode.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double),
                                      ctypes.c_size_t, ctypes.POINTER(ctypes.c_ubyte)]
        self.lib.np_decode.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_ubyte),
                                      ctypes.c_size_t, ctypes.POINTER(ctypes.c_double)]
        self.lib.np_encode.restype = self.lib.np_decode.restype = ctypes.c_long

    def encoded(self, values, mode):
        data = (ctypes.c_double*len(values))(*values)
        buffer = (ctypes.c_ubyte*(len(values)*12+32))()
        size = self.lib.np_encode(MODES.index(mode), data, len(values), buffer)
        if size < 0:
            raise ValueError('official encoder rejected input')
        result = (ctypes.c_double*max(1, size*2))()
        count = self.lib.np_decode(MODES.index(mode), buffer, size, result)
        if count < 0:
            raise ValueError('official decoder rejected its encoded input')
        return bytes(buffer[:size]), list(result[:count])


def fixtures(oracle):
    rng = random.Random(20260930)
    rows = []
    special = [[], [0.], [1.], [100., 101.], [100., 101., 101.],
               [0.]*13, [0., 1., 15., 16., 255., 256., 65535., 1000000.],
               [1000., 900., 910., 100., 50., 51.]]
    for mode in MODES:
        cases = special + [[rng.random()*1500 for _ in range(n)] for n in (3, 4, 7, 31, 100, 513)]
        if mode == 'pic':
            cases += [[0., 2147483646.], [float(16**i-1) for i in range(1, 8)]]
        for values in cases:
            raw, expected = oracle.encoded(values, mode)
            assert list(decode_numpress(raw, mode)) == expected
            rows.append({'mode': mode, 'input': values,
                         'binary': base64.b64encode(raw).decode(), 'expected': expected})
    return rows


def convert_encoding(source, target, normalized, encoding, compressed, oracle):
    """Expected normalization uses only the independent decoder, never Python."""
    tree = ET.parse(source)
    expected_arrays = []
    for array in tree.iter(NS+'binaryDataArray'):
        binary = array.find(NS+'binary')
        values = list(struct.unpack('<'+'d'*(len(base64.b64decode(binary.text))//8),
                                    base64.b64decode(binary.text)))
        is_mz = any(p.get('accession') == 'MS:1000514' for p in array.findall(NS+'cvParam'))
        for p in list(array.findall(NS+'cvParam')):
            if p.get('accession') not in {'MS:1000514', 'MS:1000515'}:
                array.remove(p)
        if encoding.startswith('int'):
            bits = int(encoding[3:]); expected = [round(x) for x in values]
            raw = struct.pack('<'+('i' if bits == 32 else 'q')*len(values), *expected)
            terms = [('MS:1000519' if bits == 32 else 'MS:1000522', f'{bits}-bit integer'),
                     ('MS:1000574' if compressed else 'MS:1000576',
                      'zlib compression' if compressed else 'no compression')]
        else:
            mode = 'linear' if is_mz else encoding.split('_')[1]
            raw, expected = oracle.encoded(values, mode)
            i = MODES.index(mode)
            accession = f'MS:100{2746+i if compressed else 2312+i}'
            name = ['linear prediction', 'positive integer', 'short logged float'][i]
            terms = [(accession, 'MS-Numpress '+name+' compression'+
                      (' followed by zlib compression' if compressed else ''))]
        if compressed:
            raw = zlib.compress(raw)
        for accession, name in terms:
            ET.SubElement(array, NS+'cvParam', {'cvRef': 'MS', 'accession': accession, 'name': name})
        binary.text = base64.b64encode(raw).decode()
        array.set('encodedLength', str(len(binary.text)))
        array.remove(binary); array.append(binary)  # mzML schema puts binary last
        expected_arrays.append(expected)
    target.parent.mkdir(parents=True, exist_ok=True)
    tree.write(target, encoding='utf-8', xml_declaration=True)
    # Same values, represented as IEEE double for the archived decoder.
    for array, expected in zip(tree.iter(NS+'binaryDataArray'), expected_arrays):
        for p in list(array.findall(NS+'cvParam')):
            if p.get('accession') not in {'MS:1000514', 'MS:1000515'}:
                array.remove(p)
        for accession, name in [('MS:1000523', '64-bit float'), ('MS:1000576', 'no compression')]:
            ET.SubElement(array, NS+'cvParam', {'cvRef': 'MS', 'accession': accession, 'name': name})
        raw = struct.pack('<'+'d'*len(expected), *expected)
        binary = array.find(NS+'binary')
        binary.text = base64.b64encode(raw).decode()
        array.set('encodedLength', str(len(binary.text)))
        array.remove(binary); array.append(binary)
    normalized.parent.mkdir(parents=True, exist_ok=True)
    tree.write(normalized, encoding='utf-8', xml_declaration=True)
    run = read_mzml(target)
    for s, mz, intensity in zip(run.spectra, expected_arrays[::2], expected_arrays[1::2]):
        assert list(s.mz) == mz and list(s.intensity) == intensity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--write-fixtures', type=Path)
    args = parser.parse_args()
    output = args.output.resolve(); output.mkdir(parents=True, exist_ok=True)
    for kind in ('MZML', 'FEATURE', 'MSP'):
        os.environ[f'LIPIDEXPLORER_{kind}_CACHE'] = '0'
    official = OfficialNumpress(output)
    rows = fixtures(official)
    expected = {'numpress': rows, 'pipeline': []}
    report = {'decoder_cases': len(rows), 'pipeline': {}, 'data_cache': False}
    generated = output/'generated'; generated.mkdir(exist_ok=True)
    build(generated, 'swath'); build(generated, 'swath', variant=True)
    dotnet = ROOT/'web/LipidExploreBE/algorithms/msdial/.dotnet-linux/dotnet'
    dll = ROOT/'scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll'
    options = MzmlProcessingOptions(ion_mode='Positive', acquisition_type='SWATH',
                                  mass_range_begin=490., mass_range_end=510., retention_time_end=5., num_threads=1)
    method = generated/'swath_method.json'

    def run(arguments, log):
        with log.open('w') as handle:
            subprocess.run([str(x) for x in [dotnet, dll, *arguments]], check=True,
                           stdout=handle, stderr=subprocess.STDOUT, timeout=300)

    for encoding in ('int32', 'int64', 'linear_pic', 'linear_slof'):
        for compressed in (False, True):
            name = encoding+('_zlib' if compressed else '')
            directory = output/name; native = directory/'native'; normalized = directory/'normalized'
            paths = []
            for sample in ('a', 'b'):
                path = native/f'swath_{sample}.mzML'; norm = normalized/path.name
                convert_encoding(generated/path.name, path, norm, encoding, compressed, official)
                paths.append(path)
            reference_path = directory/'single.json'
            run([normalized/paths[0].name, reference_path, 'Positive', method], directory/'single.log')
            reference = json.loads(reference_path.read_text())
            result = process_mzml(paths[0], options)
            single = compare_single(reference, result); assert_equal_comparison(single)
            aligned_path = directory/'aligned.json'
            run(['align-mode', 'swath', *(normalized/p.name for p in paths), aligned_path], directory/'align.log')
            aligned = json.loads(aligned_path.read_text())
            result = align_mzml(paths, options, MzmlAlignmentOptions(max_parallel_files=1, legacy_file_order=False))
            alignment = compare_alignment(aligned['legacy'], result); assert_equal_comparison(alignment)
            internal = compare_alignment_internal(aligned['internal_rows'], result); assert_equal_comparison(internal)
            report['pipeline'][name] = {'single': single, 'alignment': alignment, 'internal': internal}
            expected['pipeline'].append({'encoding': encoding, 'compressed': compressed,
                'options': asdict(options), 'single': reference, 'alignment': aligned,
                'input_xml_zlib': [base64.b64encode(zlib.compress(p.read_bytes())).decode() for p in paths]})
            print(name, json.dumps(report['pipeline'][name]), flush=True)
    # Automatic AIF must give the same full CE collections as the explicit adapter.
    build(generated, 'aif', ms2_baseline=50.)
    options = replace(options, acquisition_type='AIF')
    auto = process_mzml(generated/'aif_a.mzML', options)
    explicit = process_mzml(generated/'aif_a.mzML', replace(options, collision_energy_source='precursor'))
    assert auto == explicit
    report['auto_aif'] = {'collision_energies': [c.collision_energy for c in auto.ms2_collections],
                          'equal_to_explicit_adapter': True}
    report['source_sha256'] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (ROOT/'LipidExplorer/dataprocess').rglob('*.py')}
    report['numpress_provenance'] = json.loads((ROOT/'scripts/dataprocess_numpress_oracle/provenance.json').read_text())
    (output/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    if args.write_fixtures:
        expected['provenance'] = report['numpress_provenance']
        expected['oracle_dll_sha256'] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (ROOT/'web/LipidExploreBE/algorithms/msdial/runner-net8').glob('*.dll')}
        args.write_fixtures.write_text(json.dumps(expected, indent=2)+'\n')


if __name__ == '__main__':
    main()
