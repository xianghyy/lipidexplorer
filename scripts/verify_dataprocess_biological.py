"""Validate downloaded biological mzMLs against the deployed MS-DIAL DLL.

No downloads. One complete invocation of each data pipeline is compared at
both its single-file and aligned boundary. Observation wrappers call the real
Python functions and retain their outputs; they do not replace processing or
inject precomputed features. Scientific comparisons have no numeric tolerance.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from threading import Lock
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--case', required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--oracle', type=Path, help='Optional separately built development oracle DLL')
    parser.add_argument('--reference', type=Path, help='Previously generated actual old-DLL JSON; reruns the entire Python pipeline, not cached features')
    parser.add_argument('--skip-full-json', action='store_true', help='Compare every scientific field and rulelib export without duplicating large diagnostic JSON files')
    parser.add_argument('--python-root', type=Path, default=ROOT, help='Optional preserved pre-change source root')
    parser.add_argument('--warmup', type=int, default=0, help='Unmeasured full scientific runs before timing; input caches stay disabled')
    args = parser.parse_args()
    if args.warmup < 0:
        parser.error('--warmup must be non-negative')
    sys.path.insert(0, str(args.python_root.resolve()))
    from LipidExplorer.dataprocess import MzmlProcessingOptions, MzmlAlignmentOptions, process_mzml, align_mzml
    from scripts.benchmark_dataprocess import compare_single
    from scripts.verify_dataprocess_completion import assert_equal_comparison
    from scripts.verify_dataprocess_real_modes import compare_real_alignment, verify_rulelib_export
    manifest = json.loads(args.manifest.read_text())
    case = next(c for c in manifest['cases'] if c['name'] == args.case)
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    for kind in ('MZML', 'FEATURE', 'MSP'):
        os.environ[f'LIPIDEXPLORER_{kind}_CACHE'] = '0'
    options = MzmlProcessingOptions(**case['processing_options'])
    paths = [ROOT / name for name in case['inputs']]
    method = case['old_method']
    source_sha256 = {str(p.relative_to(args.python_root)): hashlib.sha256(p.read_bytes()).hexdigest()
                     for p in (args.python_root / 'LipidExplorer/dataprocess').rglob('*.py')}
    method_path = out / 'method.json'
    method_path.write_text(json.dumps(method, indent=2))
    reference_path = args.reference.resolve() if args.reference else out / 'reference.json'
    dotnet = ROOT / 'web/LipidExploreBE/algorithms/msdial/.dotnet-linux/dotnet'
    oracle = args.oracle.resolve() if args.oracle else ROOT / 'scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll'
    arguments = (['multi-ce', paths[0], reference_path, method_path] if len(paths) == 1 else
                 ['align-mode', options.acquisition_type.lower(), *paths, reference_path, method_path])
    oracle_seconds = None
    if args.reference:
        assert json.loads((reference_path.parent / 'method.json').read_text()) == method
    else:
        begin = time.perf_counter()
        with (out / 'oracle.log').open('w') as log:
            subprocess.run([str(x) for x in [dotnet, oracle, *arguments]], check=True,
                           stdout=log, stderr=subprocess.STDOUT, timeout=3600)
        oracle_seconds = time.perf_counter() - begin
    if args.reference:
        print('Using independently generated actual old-DLL reference:', reference_path, flush=True)
    else:
        print('Actual old DLL pipeline finished:', args.case, oracle_seconds, 'seconds', flush=True)
    from LipidExplorer.dataprocess.prossmzml import acquisition
    from LipidExplorer.dataprocess.align import native
    deconvolve = acquisition.deconvolve_chromatograms
    process_many = native.process_many_native
    singles = []
    progress = 0
    progress_lock = Lock()
    stage_seconds = {}
    for index in range(args.warmup):
        if len(paths) == 1:
            warm = process_mzml(paths[0], options)
        else:
            warm = align_mzml(paths, options, MzmlAlignmentOptions(**case['alignment_options']))
        print('Unmeasured complete warmup finished:', index + 1, len(warm.features), flush=True)
        del warm
    begin = time.perf_counter()

    def observe_deconvolution(*values, **kwargs):
        nonlocal progress
        result = deconvolve(*values, **kwargs)
        with progress_lock:
            progress += 1
            if progress % 100 == 0:
                print('MS2 models completed:', progress, 'elapsed:', round(time.perf_counter() - begin, 2), flush=True)
        return result

    def observe_processing(*values, **kwargs):
        result = process_many(*values, **kwargs)
        singles.extend(result)
        return result

    from contextlib import ExitStack
    from LipidExplorer.dataprocess.prossmzml import processor

    def timer(name, function):
        def timed(*values, **kwargs):
            start = time.perf_counter()
            try:
                return function(*values, **kwargs)
            finally:
                stage_seconds.setdefault(name, []).append(time.perf_counter() - start)
        return timed

    with ExitStack() as stack:
        stack.enter_context(patch.object(acquisition, 'deconvolve_chromatograms', observe_deconvolution))
        stack.enter_context(patch.object(native, 'process_many_native', observe_processing))
        for module, names in [(processor, ('read_mzml', '_features_from_mass_grid', '_attach_ms2',
                '_recalculate_features_by_ms1_tolerance', '_assign_isotopes')),
                (acquisition, ('deconvolve_collections',)),
                (native, ('_annotate_msp_matches', '_build_masters', '_refine_masters', '_gap_fill'))]:
            for name in names:
                stack.enter_context(patch.object(module, name, timer(name, getattr(module, name))))
        stack.enter_context(patch.object(native.MspLibrary, 'read', timer('read_msp_library', native.MspLibrary.read)))
        if len(paths) == 1:
            result = process_mzml(paths[0], options)
            singles.append(result)
        else:
            result = align_mzml(paths, options, MzmlAlignmentOptions(**case['alignment_options']))
    python_seconds = time.perf_counter() - begin
    print('Actual complete Python pipeline finished:', args.case, python_seconds,
          'seconds', len(result.features), 'features', len(result.ms2_features), 'MS2', flush=True)
    if not args.skip_full_json:
        result.write_json(out / 'python.json', indent=None)
    # The serum reference is >1.6 GB. Do not retain its expanded Python
    # dictionary during the actual scientific calculation and JSON export.
    reference = json.loads(reference_path.read_text())
    report = {'case': case, 'old_pipeline_seconds_including_export': oracle_seconds,
              'python_pipeline_seconds_excluding_export': python_seconds,
              'stage_seconds': stage_seconds,
              'full_diagnostic_json_written': not args.skip_full_json,
              'warmup_runs': args.warmup,
              'old_reference': {'path': str(reference_path),
                                'sha256': hashlib.sha256(reference_path.read_bytes()).hexdigest(),
                                'generated_in_separate_actual_old_pipeline': bool(args.reference)},
              'data_caches': False, 'single': [],
              'source_sha256': source_sha256,
              'dll_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in (ROOT / 'web/LipidExploreBE/algorithms/msdial/runner-net8').glob('*.dll')},
              'inputs': [{'path': str(p.relative_to(ROOT)), 'bytes': p.stat().st_size,
                          'sha256': hashlib.sha256(p.read_bytes()).hexdigest()} for p in paths]}
    expected = [reference] if len(paths) == 1 else reference['single_rows']
    assert len(expected) == len(singles) == len(paths)
    for index, (old, new) in enumerate(zip(expected, singles)):
        comparison = compare_single(old['features'], new)
        if not args.skip_full_json:
            new.write_json(out / f'single_{index}.json', indent=None)
        # Compare one spectrum at a time without building another dictionary
        # for every ion in every CE collection simultaneously.
        collections_exact = len(new.ms2_collections) == len(old['collections'])
        for actual, expected_collection in zip(new.ms2_collections, old['collections']):
            collections_exact &= actual.collision_energy == expected_collection['collision_energy']
            collections_exact &= len(actual.spectra) == len(expected_collection['spectra'])
            for spectrum, expected_spectrum in zip(actual.spectra, expected_collection['spectra']):
                collections_exact &= spectrum.peak_id == expected_spectrum['peak_id']
                collections_exact &= spectrum.raw_spectrum_id == expected_spectrum['raw_spectrum_id']
                collections_exact &= len(spectrum.spectrum) == len(expected_spectrum['spectrum'])
                collections_exact &= all((p.mz, p.intensity) == (q['mz'], q['intensity'])
                    for p, q in zip(spectrum.spectrum, expected_spectrum['spectrum']))
        row = {'features': len(new.features), 'ms2_features': len(new.ms2_features),
               'comparison': comparison, 'collections_exact': bool(collections_exact)}
        report['single'].append(row)
        (out / 'report.json').write_text(json.dumps(report, indent=2))
        assert_equal_comparison(comparison)
        assert row['collections_exact']
        assert new.primary_collision_energy == old['primary_collision_energy']
        if options.acquisition_type == 'AIF':
            row['rulelib'] = verify_rulelib_export(old, new, out / f'rulelib_single_{index}')
    if len(paths) > 1:
        report['alignment'] = compare_real_alignment(reference, result)
        report['alignment']['masters'] = len(result.features)
        report['alignment']['ms2_features'] = len(result.ms2_features)
        report['alignment']['gap_values'] = sum(v.gap_filled for f in result.features for v in f.values)
        # Ordinary -1 CE spectra have no positive CE metadata in this export.
        result.write_rulelib_json(out / 'rulelib_alignment')
        files = list((out / 'rulelib_alignment').glob('alignment_*.json'))
        assert len(files) == len(result.ms2_features)
        for filename in files:
            payload = json.loads(filename.read_text())
            feature = result.features[payload['metadata']['alignment_id']]
            assert payload['ms2'] == [{'mz': p.mz, 'intensity': p.intensity} for p in feature.ms2]
            assert payload['precursor_mz'] == feature.precursor_mz and payload['rt'] == feature.rt
        report['alignment']['checked_rulelib_payloads'] = len(files)
    report['field_differences'] = 0
    (out / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    print('Exact biological-input comparison passed:', args.case,
          [(r['features'], r['ms2_features']) for r in report['single']], flush=True)


if __name__ == '__main__':
    main()
