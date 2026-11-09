"""Measure new-file Python processing and compare exported MS-DIAL fields.

Data caches are disabled. Numba code and the shared MSP library may be warm;
first-compilation measurements should be labelled separately. Timing excludes
result serialization, which is measured separately. No .NET runtime is used.
"""
from __future__ import annotations
import argparse
from collections import Counter
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
import time
from contextlib import ExitStack
from unittest.mock import patch


def compare_single(reference, result):
    expected = {x['peak_id']: x for x in reference}
    actual = {x.peak_id: x for x in result.features}
    errors = Counter(); examples = []
    for peak_id in expected.keys() & actual.keys():
        row = asdict(actual[peak_id]); row['ms2'] = [{'mz':p['mz'], 'intensity':p['intensity']} for p in row['ms2']]
        for key, value in expected[peak_id].items():
            if value != row[key]:
                errors[key] += 1
                if len(examples) < 12: examples.append({'peak_id':peak_id, 'field':key})
    return {'reference_features':len(expected),'python_features':len(actual),
            'reference_only':len(expected.keys()-actual.keys()),'python_only':len(actual.keys()-expected.keys()),
            'duplicate_reference_ids':len(reference)-len(expected),'duplicate_python_ids':len(result.features)-len(actual),
            'field_differences':dict(errors),'examples':examples}


def compare_alignment(reference, result):
    signature = lambda f: tuple((v['file_id'],v['peak_id']) for v in f['values'] if v['detected'])
    expected = {signature(x):x for x in reference['features']}
    payload = result.to_legacy_dict(); actual = {signature(x):x for x in payload['features']}
    errors = Counter(); ids = 0
    for sig in expected.keys() & actual.keys():
        a,b = expected[sig], actual[sig]
        ids += a['alignment_id'] != b['alignment_id']
        for key in ('precursor_mz','rt','representative_file_id','representative_peak_id','detected_count','fill_percentage','ms2','values'):
            if a[key] != b[key]: errors[key] += 1
    if reference['reference_file_id'] != payload['reference_file_id']: errors['reference_file_id'] += 1
    # Only repeated .mzML extensions differ between these archived filenames.
    def name(value):
        while value.lower().endswith('.mzml'): value = value[:-5]
        return value
    if [(x['file_id'],name(x['name'])) for x in reference['samples']] != [(x['file_id'],name(x['name'])) for x in payload['samples']]: errors['sample_manifest'] += 1
    return {'reference_features':len(expected),'python_features':len(actual),
            'reference_only':len(expected.keys()-actual.keys()),'python_only':len(actual.keys()-expected.keys()),
            'duplicate_reference_signatures':len(reference['features'])-len(expected),
            'duplicate_python_signatures':len(payload['features'])-len(actual),
            'field_differences':dict(errors),'ignored_alignment_ids':ids}


def compare_alignment_internal(reference, result):
    """Compare the oracle's explicitly mapped .arf2 fields at full precision."""
    signature = lambda values: tuple((v['file_id'], v['peak_id']) for v in values if v['peak_id'] >= 0)
    expected = {signature(x['values']): x for x in reference}
    actual = {signature(asdict(v) for v in x.values): x for x in result.features}
    errors = Counter()
    for sig in expected.keys() & actual.keys():
        old, new = expected[sig], actual[sig]
        for key in ('precursor_mz', 'rt', 'representative_file_id'):
            if old[key] != getattr(new, key): errors[key] += 1
        values = {v.file_id: v for v in new.values}
        if {v['file_id'] for v in old['values']} != set(values):
            errors['sample_ids'] += 1
            continue
        for row in old['values']:
            for key, value in row.items():
                if value != getattr(values[row['file_id']], key): errors['values.' + key] += 1
    return {'reference_features': len(expected), 'python_features': len(actual),
            'reference_only': len(expected.keys() - actual.keys()), 'python_only': len(actual.keys() - expected.keys()),
            'duplicate_reference_signatures': len(reference) - len(expected),
            'duplicate_python_signatures': len(result.features) - len(actual),
            'field_differences': dict(errors)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mzml', nargs='+', type=Path)
    parser.add_argument('--polarity', choices=['Negative','Positive'], default='Negative')
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--parallel-files', type=int, default=1)
    parser.add_argument('--msp', type=Path)
    parser.add_argument('--processing-options', type=Path, help='JSON object of MzmlProcessingOptions overrides')
    parser.add_argument('--reference', type=Path, help='Full-precision oracle feature array or old alignment JSON')
    parser.add_argument('--internal-reference', type=Path, help='Mapped full-precision aligned-mode oracle JSON; requires multiple inputs')
    parser.add_argument('--repeat', type=int, default=1)
    parser.add_argument('--warmup', type=int, default=0, help='Unmeasured full processing runs before timed repetitions')
    parser.add_argument('--stage-timing', action='store_true', help='Record numerical stages and effective CPU/worker limits')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--save-results', action='store_true')
    parser.add_argument('--python-root', type=Path, default=Path(__file__).resolve().parents[1], help='Source root, optionally a preserved pre-change checkout')
    args = parser.parse_args()
    if args.repeat < 1: parser.error('--repeat must be positive')
    if args.warmup < 0: parser.error('--warmup must be non-negative')
    if args.internal_reference and len(args.mzml) < 2: parser.error('--internal-reference requires multiple inputs')
    os.environ['LIPIDEXPLORER_FEATURE_CACHE'] = '0'
    os.environ['LIPIDEXPLORER_MZML_CACHE'] = '0'
    sys.path.insert(0,str(args.python_root.resolve()))
    import LipidExplorer.dataprocess.prossmzml.processor as p
    import LipidExplorer.dataprocess.align.native as a
    from LipidExplorer.dataprocess.prossmzml import acquisition
    from LipidExplorer.dataprocess.execution import available_cpus, worker_count
    from LipidExplorer.dataprocess import MzmlProcessingOptions, MzmlAlignmentOptions
    overrides = json.loads(args.processing_options.read_text()) if args.processing_options else {}
    options = MzmlProcessingOptions(**({'ion_mode':args.polarity,'num_threads':args.threads} | overrides))
    align_options = MzmlAlignmentOptions(max_parallel_files=args.parallel_files,msp_library_path=str(args.msp.resolve()) if args.msp else None)
    args.output.mkdir(parents=True,exist_ok=True)
    manifest = {'inputs':[{ 'path':str(path.resolve()),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()} for path in args.mzml],
                'processing_options':asdict(options),'alignment_options':asdict(align_options),
                'feature_cache':False,'mzml_cache':False,'os_page_cache':'uncontrolled',
                'numba_cache_dir':os.environ.get('NUMBA_CACHE_DIR'),
                'source_sha256':{str(f.relative_to(args.python_root)):hashlib.sha256(f.read_bytes()).hexdigest() for f in (args.python_root/'LipidExplorer/dataprocess').rglob('*.py')},
                'affinity':sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None,
                'available_cpus':available_cpus(),
                'effective_parallel_files':worker_count(args.parallel_files, len(args.mzml)),
                'effective_processing_workers':worker_count(min(options.num_threads,
                    max(1, available_cpus() // worker_count(args.parallel_files, len(args.mzml))))),
                'warmup_runs':args.warmup}
    if args.msp:
        manifest['msp_sha256'] = hashlib.sha256(args.msp.read_bytes()).hexdigest()
    reference = json.loads(args.reference.read_text()) if args.reference else None
    internal_reference = json.loads(args.internal_reference.read_text()) if args.internal_reference else None
    rows = []
    def process():
        return (p.process_mzml_native(args.mzml[0],options) if len(args.mzml)==1 else
                a.align_mzml_native(args.mzml,options,align_options))
    for _ in range(args.warmup):
        process()
    for run in range(args.repeat):
        stages = {}
        def timed(name, function):
            def wrapped(*values, **kwargs):
                start = time.perf_counter()
                try:
                    return function(*values, **kwargs)
                finally:
                    stages.setdefault(name, []).append(time.perf_counter() - start)
            return wrapped
        with ExitStack() as stack:
            if args.stage_timing:
                for module,names in [(p, ('read_mzml','_features_from_mass_grid','_attach_ms2',
                        '_recalculate_features_by_ms1_tolerance','_assign_isotopes')),
                        (acquisition, ('deconvolve_collections',)),
                        (a, ('_annotate_msp_matches','_build_masters','_refine_masters','_gap_fill'))]:
                    for name in names:
                        stack.enter_context(patch.object(module,name,timed(name,getattr(module,name))))
                stack.enter_context(patch.object(a.MspLibrary,'read',timed('read_msp_library',a.MspLibrary.read)))
            begin=time.perf_counter()
            result = process()
            elapsed=time.perf_counter()-begin
        report={'run':run,'processing_seconds':elapsed,'features':len(result.features),'ms2_features':len(result.ms2_features),
                'parent_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
        if args.stage_timing:
            report['stage_seconds'] = stages
        if reference is not None:
            report['comparison'] = compare_single(reference,result) if len(args.mzml)==1 else compare_alignment(reference,result)
        if internal_reference is not None:
            report['internal_comparison'] = compare_alignment_internal(internal_reference, result)
        if args.save_results:
            begin=time.perf_counter();payload=asdict(result) if len(args.mzml)==1 else result.to_dict()
            (args.output/f'result_{run}.json').write_text(json.dumps(payload,separators=(',',':')))
            report['export_seconds']=time.perf_counter()-begin
        rows.append(report);print(json.dumps(report),flush=True)
    (args.output/'report.json').write_text(json.dumps({'manifest':manifest,'runs':rows},indent=2))
    for row in rows:
        for key in ('comparison', 'internal_comparison'):
            comparison=row.get(key,{})
            if comparison.get('field_differences') or comparison.get('reference_only') or comparison.get('python_only') or any(v for k,v in comparison.items() if k.startswith('duplicate_')):
                raise SystemExit('MS-DIAL parity comparison failed; see report.json')


if __name__ == '__main__':
    main()
