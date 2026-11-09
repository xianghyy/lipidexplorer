"""Recheck the two retained real DIA/AIF runs against the archived DLL.

Development only; no downloads. The optional duplicate alignment reuses the
independently verified Python single-file result, then runs the real aligner.
It checks complex real input features, not a distinct biological sample batch,
and must not be used to benchmark end-to-end alignment performance.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict, replace
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from LipidExplorer.dataprocess import (
    MzmlAlignmentOptions, MzmlProcessingOptions, align_mzml, process_mzml,
)
from LipidExplorer.dataprocess.align.contracts import alignment_from_json
from scripts.benchmark_dataprocess import (
    compare_alignment, compare_alignment_internal, compare_single,
)
from scripts.verify_dataprocess_completion import (
    assert_equal_comparison, collections_dict,
)


def compare_real_alignment(reference, result):
    legacy = compare_alignment(reference['legacy'], result)
    internal = compare_alignment_internal(reference['internal_rows'], result)
    assert_equal_comparison(legacy)
    assert_equal_comparison(internal)
    # Pair by detected members, never by the permitted differing output IDs.
    members = {
        tuple((v['file_id'], v['peak_id']) for v in row['values'] if v['detected']): row['alignment_id']
        for row in reference['legacy']['features']
    }
    ce_rows = {row['alignment_id']: row for row in reference['ce_rows']}
    positive_ce_rows = 0
    for feature in result.features:
        signature = tuple((v.file_id, v.peak_id) for v in feature.values if v.detected)
        expected = ce_rows[members[signature]]
        actual = [{'collision_energy': c.collision_energy,
                   'raw_spectrum_id': c.raw_spectrum_id,
                   'spectrum': [{'mz': p.mz, 'intensity': p.intensity} for p in c.spectrum]}
                  for c in feature.ms2_by_collision_energy]
        if actual:
            assert actual == expected['collections'], signature
            positive_ce_rows += len(actual)
        else:
            # An ordinary nonpositive core collection has no CE metadata in
            # the native aligned contract. Its entire representative spectrum
            # is already checked above; do not invent a raw scan field here.
            assert len(expected['collections']) == 1, signature
            assert expected['collections'][0]['collision_energy'] <= 0, signature
            assert expected['collections'][0]['spectrum'] == [
                {'mz': p.mz, 'intensity': p.intensity} for p in feature.ms2], signature
        assert feature.blank_filtered == expected['blank_filtered'], signature
    for camel_case in (False, True):
        assert alignment_from_json(json.loads(json.dumps(result.to_dict(camel_case=camel_case)))) == result
    return {'legacy': legacy, 'internal': internal,
            'representative_ce_field_differences': 0,
            'checked_positive_ce_representative_rows': positive_ce_rows,
            'serialization_roundtrip': True}


def verify_rulelib_export(reference, result, output):
    """Compare the files actually delivered to rulelib with the old spectra."""
    rows = {r['peak_id']: r for r in reference['features']}
    collections = {c['collision_energy']: {s['peak_id']: s for s in c['spectra']}
                   for c in reference['collections']}
    manifest = result.write_rulelib_json(output, all_collision_energies=True)
    count = 0
    expected_count = 0
    for ce_row in json.loads(manifest.read_text()):
        energy = ce_row['collision_energy']
        folder = output / Path(ce_row['manifest']).parent
        expected_count += sum(bool(s['spectrum']) for s in collections[energy].values())
        for filename in folder.glob('*.json'):
            payload = json.loads(filename.read_text())
            meta = payload['metadata']
            row = rows[meta['peak_id']]
            spectrum = collections[energy][meta['peak_id']]
            assert payload['ms2'] == spectrum['spectrum']
            assert payload['precursor_mz'] == row['precursor_mz']
            for name in ('rt', 'rt_left', 'rt_right', 'area', 'height', 'estimated_noise', 'ms1_scan', 'ms2_scan'):
                assert meta[name] == row[name], (filename, name)
            assert meta['sn'] == row['signal_to_noise']
            assert meta['collision_energy'] == energy
            assert meta['ms2_raw_spectrum_id'] == spectrum['raw_spectrum_id']
            count += 1
    assert count == expected_count
    return {'checked_rulelib_payloads': count, 'field_differences': 0,
            'collision_energies': list(collections)}


def verify_alignment_rulelib_export(reference, result, output):
    manifest = result.write_rulelib_json(output, all_collision_energies=True)
    old = {r['alignment_id']: r for r in reference['legacy']['features']}
    old_ce = {r['alignment_id']: r for r in reference['ce_rows']}
    members = {tuple((v['file_id'], v['peak_id']) for v in r['values'] if v['detected']):
               r['alignment_id'] for r in old.values()}
    actual = {f.alignment_id: f for f in result.features}
    count = 0
    expected_count = 0
    energies = []
    for ce_row in json.loads(manifest.read_text()):
        energy = ce_row['collision_energy']
        energies.append(energy)
        expected_count += sum(bool(c['spectrum']) for row in old_ce.values()
                              for c in row['collections'] if c['collision_energy'] == energy)
        directory = output / Path(ce_row['manifest']).parent
        for filename in directory.glob('*.json'):
            payload = json.loads(filename.read_text())
            meta = payload['metadata']
            feature = actual[meta['alignment_id']]
            signature = tuple((v.file_id, v.peak_id) for v in feature.values if v.detected)
            old_id = members[signature]
            row = old[old_id]
            spectrum = next(c for c in old_ce[old_id]['collections'] if c['collision_energy'] == energy)
            assert payload['ms2'] == spectrum['spectrum']
            assert payload['precursor_mz'] == row['precursor_mz']
            assert payload['rt'] == meta['rt'] == row['rt']
            for name in ('representative_file_id', 'representative_peak_id', 'detected_count'):
                assert meta[name] == row[name]
            assert meta['collision_energy'] == energy
            assert meta['ms2_raw_spectrum_id'] == spectrum['raw_spectrum_id']
            count += 1
    assert count == expected_count
    return {'checked_rulelib_payloads': count, 'field_differences': 0,
            'collision_energies': energies}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--mode', choices=('dia', 'aif', 'both'), default='both')
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--technical-alignment', action='store_true')
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    for kind in ('MZML', 'FEATURE', 'MSP'):
        os.environ[f'LIPIDEXPLORER_{kind}_CACHE'] = '0'
    dotnet = ROOT / 'web/LipidExploreBE/algorithms/msdial/.dotnet-linux/dotnet'
    oracle = ROOT / 'scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll'
    sources = json.loads((ROOT / 'experiments/dataprocess_real_modes/sources.json').read_text())
    report = {'sources': sources, 'data_caches': False, 'runs': {},
              'source_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in (ROOT / 'LipidExplorer/dataprocess').rglob('*.py')},
              'dll_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in (ROOT / 'web/LipidExploreBE/algorithms/msdial/runner-net8').glob('*.dll')}}

    def run_oracle(arguments, log):
        with log.open('w') as handle:
            subprocess.run([str(x) for x in (dotnet, oracle, *arguments)], check=True,
                           stdout=handle, stderr=subprocess.STDOUT, timeout=3600)

    for source in sources['downloaded_files']:
        mode = source['mode'].lower()
        if args.mode not in ('both', mode):
            continue
        path = ROOT / source['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest() == source['sha256'], path
        directory = output / mode
        directory.mkdir(exist_ok=True)
        aif = mode == 'aif'
        options = MzmlProcessingOptions(
            ion_mode='Positive' if aif else 'Negative', acquisition_type='AIF' if aif else 'SWATH',
            mass_range_begin=50 if aif else 200, mass_range_end=1100 if aif else 400,
            retention_time_end=20 if aif else 30, num_threads=args.threads)
        method = {'MassRangeBegin': options.mass_range_begin, 'MassRangeEnd': options.mass_range_end,
                  'RetentionTimeEnd': options.retention_time_end, 'NumThreads': args.threads,
                  'IonMode': options.ion_mode}
        if aif:
            method['CollisionEnergySource'] = 'precursor'
        else:
            method['AcquisitionType'] = 'SWATH'
        method_path = directory / 'method.json'
        method_path.write_text(json.dumps(method, indent=2))
        reference_path = directory / 'reference.json'
        arguments = ['multi-ce', path, reference_path, method_path] if aif else [path, reference_path, 'Negative', method_path]
        run_oracle(arguments, directory / 'oracle.log')
        reference = json.loads(reference_path.read_text())
        start = time.perf_counter()
        result = process_mzml(path, options)
        elapsed = time.perf_counter() - start
        comparison = compare_single(reference['features'] if aif else reference, result)
        assert_equal_comparison(comparison)
        result.write_json(directory / 'python.json', indent=None)
        row = {'processing_options': asdict(options), 'features': len(result.features),
               'ms2_features': len(result.ms2_features), 'python_seconds': elapsed, 'comparison': comparison}
        if aif:
            assert collections_dict(result) == reference['collections']
            assert result.primary_collision_energy == reference['primary_collision_energy']
            row['collections'] = [{'collision_energy': c.collision_energy,
                                   'nonempty': sum(bool(s.spectrum) for s in c.spectra)}
                                  for c in result.ms2_collections]
            row['collections_field_differences'] = 0
            row['rulelib'] = verify_rulelib_export(reference, result, directory / 'rulelib')
            row['reference_input_adapter'] = 'same activation->spectrum CE mapping on old DLL'
        if args.technical_alignment:
            paths = [directory / f'{mode}_{sample}.mzML' for sample in ('a', 'b')]
            for target in paths:
                shutil.copyfile(path, target)
            align_method = {k: v for k, v in method.items() if k != 'AcquisitionType'}
            if aif:
                align_method['MultiCe'] = True
            align_method_path = directory / 'alignment_method.json'
            align_method_path.write_text(json.dumps(align_method, indent=2))
            align_reference_path = directory / 'alignment_reference.json'
            run_oracle(['align-mode', 'aif' if aif else 'swath', *paths, align_reference_path, align_method_path],
                       directory / 'alignment_oracle.log')
            def verified_singles(paths, *_args, **_kwargs):
                return [replace(result, input_path=str(p)) for p in paths]
            with patch('LipidExplorer.dataprocess.align.native.process_many_native', verified_singles):
                aligned = align_mzml(paths, options, MzmlAlignmentOptions(legacy_file_order=False))
            aligned.write_json(directory / 'alignment_python.json', indent=None)
            align_reference = json.loads(align_reference_path.read_text())
            row['technical_duplicate_alignment'] = compare_real_alignment(align_reference, aligned)
            row['technical_duplicate_alignment']['features_input'] = 'independently verified single result reused'
            if aif:
                row['aligned_rulelib'] = verify_alignment_rulelib_export(
                    align_reference, aligned, directory / 'alignment_rulelib')
        report['runs'][mode] = row
        (output / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
        print(mode, comparison, flush=True)


if __name__ == '__main__':
    main()
