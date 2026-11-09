"""Differential validation against archived DLLs; never used by production.

Generate tiny controlled mzMLs; optionally include the two already downloaded
public excerpts. All data caches are disabled. The script downloads nothing.
Run from the repository root after building scripts/dataprocess_oracle.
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
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmark_dataprocess import compare_single, compare_alignment, compare_alignment_internal
from generate_dataprocess_modes import build
from LipidExplorer.dataprocess import MzmlProcessingOptions, MzmlAlignmentOptions, process_mzml, align_mzml


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command, log):
    with log.open('w') as handle:
        subprocess.run([str(x) for x in command], stdout=handle, stderr=subprocess.STDOUT,
                       check=True, timeout=180)


def failed(comparison):
    return bool(comparison['field_differences'] or comparison['reference_only'] or comparison['python_only']
                or any(v for k,v in comparison.items() if k.startswith('duplicate_')))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--public-dir', type=Path, help='Optional experiments/dataprocess_modes/input directory')
    parser.add_argument('--alignment', action='store_true', help='Also run all three controlled alignment pairs')
    parser.add_argument('--dotnet', type=Path, default=ROOT/'web/LipidExploreBE/algorithms/msdial/.dotnet-linux/dotnet')
    parser.add_argument('--runner-dir', type=Path, default=ROOT/'web/LipidExploreBE/algorithms/msdial/runner-net8')
    parser.add_argument('--oracle', type=Path, default=ROOT/'scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll')
    args = parser.parse_args()
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    os.environ['LIPIDEXPLORER_FEATURE_CACHE'] = '0'
    os.environ['LIPIDEXPLORER_MZML_CACHE'] = '0'
    generated = args.output/'generated'; generated.mkdir(exist_ok=True)
    for mode in ('profile', 'swath', 'aif'):
        build(generated, mode); build(generated, mode, variant=True)
    base = MzmlProcessingOptions(ion_mode='Positive', mass_range_begin=490, mass_range_end=510,
                                 retention_time_end=5, num_threads=1, ms2_collection_mode="single",
                                 collision_energy_source="provider")
    cases = []
    for mode in ('profile', 'swath', 'aif'):
        method = json.loads((generated/f'{mode}_method.json').read_text())
        cases.append((mode, generated/f'{mode}_a.mzML', replace(base, acquisition_type=method['AcquisitionType']), method))
    for name, mode, changes, method_changes in [
        ('swath_keep', 'swath', {'keep_original_precursor_isotopes':True}, {'KeepOriginalPrecursorIsotopes':True}),
        ('aif40', 'aif', {'target_collision_energy':40., 'keep_original_precursor_isotopes':True}, {'TargetCE':40., 'KeepOriginalPrecursorIsotopes':True}),
        ('aif0', 'aif', {'target_collision_energy':0.}, {'TargetCE':0.}),
        ('profile_swath', 'profile', {'acquisition_type':'SWATH'}, {'AcquisitionType':'SWATH'}),
        ('swath_cutoff', 'swath', {'ms2_amplitude_cutoff':50., 'ms2_relative_amplitude_cutoff':.07}, {'AmplitudeCutoff':50., 'ChromDecBaseParam.RelativeAmplitudeCutoff':.07}),
    ]:
        _, source, options, method = next(c for c in cases if c[0] == mode)
        cases.append((name, source, replace(options, **changes), method | method_changes))
    public_provenance = []
    if args.public_dir:
        metadata = json.loads((args.public_dir.parent/'sources.json').read_text())
        for source in metadata:
            path = args.public_dir/source['file']
            if digest(path) != source['sha256']:
                raise ValueError(f'Public excerpt checksum differs: {path}')
        public_provenance = metadata
        # The OpenMS excerpt lacks polarity. Add an explicit validation
        # assumption to a derived copy; never change the downloaded original.
        ns = 'http://psi.hupo.org/ms/mzml'; ET.register_namespace('', ns)
        tree = ET.parse(args.public_dir/'swath.mzML')
        for spectrum in tree.iter(f'{{{ns}}}spectrum'):
            ET.SubElement(spectrum, f'{{{ns}}}cvParam', {'cvRef':'MS', 'accession':'MS:1000130', 'name':'positive scan'})
        derived = args.output/'swath_public_positive_assumption.mzML'
        tree.write(derived, encoding='utf-8', xml_declaration=True)
        for name, path, mode in [('swath_public', derived, 'SWATH'), ('profile_public', args.public_dir/'profile.mzML', 'DDA')]:
            cases.append((name, path, MzmlProcessingOptions(ion_mode='Positive', acquisition_type=mode, minimum_amplitude=100., retention_time_end=120., num_threads=1),
                          {'AcquisitionType':mode, 'MinimumAmplitude':100., 'RetentionTimeEnd':120., 'MSDataType':'Profile' if mode=='DDA' else 'Centroid'}))
    report = {'public_sources':public_provenance, 'data_cache':False, 'os_page_cache':'uncontrolled',
              'dll_sha256':{p.name:digest(p) for p in args.runner_dir.glob('*.dll')},
              'source_sha256':{str(p.relative_to(ROOT)):digest(p) for p in (ROOT/'LipidExplorer/dataprocess').rglob('*.py')},
              'single':{}, 'alignment':{}}
    pipeline_fixtures = []
    for name, path, options, method in cases:
        method_path = args.output/f'{name}_method.json'; method_path.write_text(json.dumps(method))
        reference_path = args.output/f'{name}_reference.json'
        run([args.dotnet, args.oracle, path, reference_path, 'Positive', method_path], args.output/f'{name}_oracle.log')
        reference = json.loads(reference_path.read_text())
        start = time.perf_counter(); result = process_mzml(path, options); elapsed = time.perf_counter()-start
        comparison = compare_single(reference, result)
        report['single'][name] = {'input_sha256':digest(path), 'options':asdict(options), 'method':method,
                                  'features':len(result.features), 'ms2_features':len(result.ms2_features),
                                  'python_seconds':elapsed, 'comparison':comparison}
        print(name, json.dumps(report['single'][name]), flush=True)
        if not name.endswith('_public'):
            pipeline_fixtures.append({'name':name, 'mode':path.stem.split('_')[0], 'options':asdict(options), 'expected':reference})
    (args.output/'pipeline_fixtures.json').write_text(json.dumps(pipeline_fixtures, indent=2))
    if args.alignment:
        for mode in ('profile', 'swath', 'aif'):
            directory = args.output/f'{mode}_align'; inputs = directory/'input'; outputs = directory/'output'
            inputs.mkdir(parents=True, exist_ok=True); outputs.mkdir(exist_ok=True)
            for sample in ('a','b'):
                shutil.copyfile(generated/f'{mode}_{sample}.mzML', inputs/f'{mode}_{sample}.mzML')
            _,_,options,method = next(c for c in cases if c[0]==mode)
            parameter = '\n'.join([
                'Ion mode: Positive', f'Acquisition type: {method["AcquisitionType"]}',
                f'MS1 data type: {method["MSDataType"]}', f'MS2 data type: {method["MS2DataType"]}',
                'MS1 mass range begin: 490', 'MS1 mass range end: 510', 'MS2 mass range begin: 50', 'MS2 mass range end: 1500',
                'MS1 tolerance for centroid: 0.01', 'MS2 tolerance for centroid: 0.025',
                'Retention time begin: 0', 'Retention time end: 5', 'Minimum peak width: 3', 'Minimum peak height: 1000',
                'Mass slice width: 0.05', 'MaxChargeNumber: 2', 'Retention time tolerance for alignment: 0.1',
                'Retention time factor for alignment: 0.5', 'MS1 tolerance for alignment: 0.015', 'MS1 factor for alignment: 0.5',
                'Spectrum similarity tolerance for alignment: 0.8', 'Spectrum similarity factor for alignment: 0.5',
                'Force insert peaks in gap filling: True', 'Peak count filter: 0', 'N percent detected in one group: 0', 'Alignment reference file ID: 0',
            ])+'\n'
            param_path = directory/'param.txt'; param_path.write_text(parameter)
            website_status = 'passed'
            try:
                run([args.dotnet, args.runner_dir/'MSDIAL_Linux_Runner.dll', 'lcms-align', '-i', inputs, '-o', outputs, '-m', param_path], directory/'oracle.log')
            except subprocess.CalledProcessError:
                if mode != 'aif' or 'No correct CE information in AIF-MSDEC' not in (directory/'oracle.log').read_text():
                    raise
                website_status = 'failed: old mzML provider exposes no positive spectrum CE'
            if website_status == 'passed':
                exported = max(outputs.glob('*.alignment.json'), key=lambda p:p.stat().st_mtime_ns)
                reference = json.loads(exported.read_text())
                arf = max(inputs.glob('*.arf2'), key=lambda p:p.stat().st_mtime_ns)
                internal = directory/'internal.json'
                # Archived loader resolves the container from .arf to .arf2,
                # but uses .arf for the separate PeakProperties stream.
                run([args.dotnet,args.oracle,'aligned',arf.with_suffix('.arf'),internal], directory/'internal.log')
                internal_reference = json.loads(internal.read_text())
            else:
                core = directory/'core_reference.json'
                run([args.dotnet,args.oracle,'align-mode',mode,inputs/f'{mode}_a.mzML',inputs/f'{mode}_b.mzML',core], directory/'core.log')
                core_result = json.loads(core.read_text())
                reference, internal_reference = core_result['legacy'], core_result['internal_rows']
            # Match the actual old manifest. Directory enumeration is not a
            # portable substitute for identical file IDs and reference order.
            paths = [inputs/(sample['name']+'.mzML') for sample in reference['samples']]
            start = time.perf_counter()
            result = align_mzml(paths, options, MzmlAlignmentOptions(legacy_file_order=False))
            elapsed = time.perf_counter()-start
            report['alignment'][mode] = {'features':len(result.features), 'ms2_features':len(result.ms2_features),
                'gap_values':sum(v.gap_filled for f in result.features for v in f.values),
                'website_status':website_status,
                'comparison_reference':'Website' if website_status=='passed' else 'Direct old DLL core, explicit default target CE=-1',
                'python_seconds':elapsed, 'comparison':compare_alignment(reference,result),
                'internal_comparison':compare_alignment_internal(internal_reference,result)}
            print(mode+'_align', json.dumps(report['alignment'][mode]), flush=True)
    (args.output/'report.json').write_text(json.dumps(report, indent=2))
    if any(failed(case[key]) for group in ('single','alignment') for case in report[group].values()
           for key in ('comparison','internal_comparison') if key in case):
        raise SystemExit('Parity failure; see report.json')


if __name__ == '__main__':
    main()
