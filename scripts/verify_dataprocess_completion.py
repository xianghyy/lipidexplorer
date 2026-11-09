"""Old-DLL differential oracle for multi CE, isotope and alignment filters.

No downloads. Production uses Python only; this developer verifier runs the
archived DLL to obtain independent full-precision reference values.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict, replace
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.generate_dataprocess_modes import build
from scripts.benchmark_dataprocess import compare_single, compare_alignment, compare_alignment_internal
from LipidExplorer.dataprocess import process_mzml, align_mzml, MzmlProcessingOptions, MzmlAlignmentOptions, MzmlFeature
from LipidExplorer.dataprocess.prossmzml.acquisition import collision_energy_targets, prepare_collision_energies
from LipidExplorer.dataprocess.prossmzml.processor import _assign_isotopes, _nominal_alkane_profile
from LipidExplorer.dataprocess.prossmzml.reader import read_mzml
from LipidExplorer.dataprocess.align.msp_scoring import MspLibrary
from LipidExplorer.dataprocess.align.filtering import detection_passes, blank_decision

FILTER_KEYS = {'BlankFiltering':'blank_filter_mode',
    'IsKeepRemovableFeaturesAndAssignedTagForChecking':'keep_removable_features',
    'IsKeepRefMatchedMetaboliteFeatures':'keep_reference_matched_features',
    'IsKeepSuggestedMetaboliteFeatures':'keep_suggested_features',
    'NPercentDetectedInOneGroup':'minimum_detected_in_one_group_percent',
    'PeakCountFilter':'peak_count_filter_percent','QcAtLeastFilter':'qc_at_least_filter',
    'FoldChangeForBlankFiltering':'blank_fold_change',
    'IsRemoveFeatureBasedOnBlankPeakHeightFoldChange':'blank_filter_enabled'}


def msp_text():
    lines=[]
    for mass in (500.2,500.8):
        for i in range(6):
            lines.extend([f'Name: controlled_{mass}_{i}',f'PrecursorMZ: {mass+i*.0002}',
                'Num Peaks: 4',f'100.1234 {50+i*10}',f'150.3456 {50+i*3}',
                f'250.2222 {50+i*20}',f'300.7777 {5000+i*100}',''])
    return '\n'.join(lines)


def isotope_cases():
    cases=[]
    for mass in (300.,500.,800.,800.001,1000.,1500.,2500.):
        for brcl in (False,True):
            for delta in (1.0033548378,.99897675):
                for heights in ([10000,3000,1000,100],[10000,15000,3000,100]):
                    cases.append({'max_charge':2,'brcl':brcl,
                        'peaks':[[mass+i*delta,h,1.] for i,h in enumerate(heights)]})
    rng=random.Random(934)
    for _ in range(64):
        mass=rng.choice([500,800,801,1000,2000]);charge=rng.choice([1,2,3,4]);rt=rng.random()
        cases.append({'max_charge':charge,'brcl':rng.choice([False,True]),
            'peaks':[[mass+i*1.0033548378/charge+rng.uniform(-.008,.008),
                rng.uniform(100,50000),rt+rng.uniform(-.08,.08)] for i in range(10)]})
    # Preserve input order at equal m/z; an extra RT sort changes the parent.
    cases.append({'max_charge':2,'brcl':False,'peaks':[[500,10000,1.04],
        [500,15000,1.0],[501.0033548378,3000,1.02],[502.0067096756,1000,1.02]]})
    return cases


def filter_cases():
    cases=[]
    for mode in ('SampleMaxOverBlankAve','SampleAveOverBlankAve'):
        for keep in (False,True):
            for ref,sug in ((False,False),(True,False),(False,True)):
                for heights in ([100,10,25],[0,0,0],[.00001,0,.00002],[100,40,25],[200,50,50]):
                    cases.append({'types':['Sample','Blank','Sample'],'classes':['A','B','A'],
                        'heights':heights,'detected':[True,True,False], 'reference':ref,'suggested':sug,
                        'method':{'BlankFiltering':mode,'IsKeepRemovableFeaturesAndAssignedTagForChecking':keep,
                        'NPercentDetectedInOneGroup':100.,'PeakCountFilter':66.66666412353516}})
    rng=random.Random(882)
    for i in range(80):
        count=rng.randrange(2,9)
        cases.append({'types':[rng.choice(['Sample','Blank','QC','Standard']) for _ in range(count)],
            'classes':[rng.choice(['A','B','C']) for _ in range(count)],
            'heights':[rng.choice([0.,.00001,50.,100.,500.]) for _ in range(count)],
            'detected':[rng.choice([False,True]) for _ in range(count)],
            'reference':rng.choice([False,True]),'suggested':False,
            'method':{'PeakCountFilter':rng.choice([0.,40.,50.,66.66667,100.]),
                'NPercentDetectedInOneGroup':rng.choice([0.,25.,50.,100.]),'QcAtLeastFilter':bool(i%2),
                'IsKeepRemovableFeaturesAndAssignedTagForChecking':bool(i%3),
                'IsKeepRefMatchedMetaboliteFeatures':bool(i%3)}})
    return cases


def collections_dict(result):
    return [{'collision_energy':c.collision_energy,'spectra':[
        {'peak_id':s.peak_id,'raw_spectrum_id':s.raw_spectrum_id,
         'spectrum':[{'mz':p.mz,'intensity':p.intensity} for p in s.spectrum]} for s in c.spectra]}
        for c in result.ms2_collections]


def assert_equal_comparison(comparison):
    assert not comparison['field_differences'] and not comparison['reference_only'] and not comparison['python_only'], comparison
    assert not any(v for k,v in comparison.items() if k.startswith('duplicate_')),comparison


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--write-fixtures',type=Path)
    p.add_argument('--dotnet',type=Path,default=ROOT/'web/LipidExploreBE/algorithms/msdial/.dotnet-linux/dotnet')
    p.add_argument('--oracle',type=Path,default=ROOT/'scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll')
    args=p.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    os.environ['LIPIDEXPLORER_FEATURE_CACHE']='0';os.environ['LIPIDEXPLORER_MZML_CACHE']='0'
    os.environ['LIPIDEXPLORER_MSP_CACHE']='0'
    def oracle(name, command, data=None):
        target=out/(name+'.json')
        if data is not None:
            source=out/(name+'_input.json');source.write_text(json.dumps(data));command=[command,source]
        with (out/(name+'.log')).open('w') as log:
            subprocess.run([str(args.dotnet),str(args.oracle),*[str(v) for v in command],str(target)],
                stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180)
        return json.loads(target.read_text())
    def pipeline_oracle(name, command, method):
        method_path=out/(name+'_method.json');method_path.write_text(json.dumps(method))
        target=out/(name+'.json')
        with (out/(name+'.log')).open('w') as log:
            subprocess.run([str(args.dotnet),str(args.oracle),*[str(v) for v in command],str(target),str(method_path)],
                stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180)
        return json.loads(target.read_text())
    fixtures={'nominal':[],'isotopes':[],'filters':[],'multi_ce':None,'single_ce':None,'alignment':[],'targets':[]}
    digest=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    runner=ROOT/'web/LipidExploreBE/algorithms/msdial/runner-net8'
    report={'data_caches':False,'dll_sha256':{f.name:digest(f) for f in runner.glob('*.dll')},
        'source_sha256':{str(f.relative_to(ROOT)):digest(f) for f in (ROOT/'LipidExplorer/dataprocess').rglob('*.py')}}
    nominal=[{'mass':m,'filter_mass':n} for m in (14,28,280,800,801,1000,1500,2000,5000,10000,20000) for n in (1,8,16,32)]
    expected=oracle('nominal','nominal',nominal)
    for q,row in zip(nominal,expected['profiles']):
        assert _nominal_alkane_profile(q['mass'],q['filter_mass']-1).tolist()==row['profile'],q
        fixtures['nominal'].append({'input':q,'expected':row['profile']})
    report['iupac_C_H']=expected['elements']
    cases=isotope_cases();expected=oracle('isotopes','isotopes',cases)
    for q,row in zip(cases,expected):
        features=[MzmlFeature(i,m,rt,rt,rt,h,0.,1.,-1,-1,'Positive') for i,(m,h,rt) in enumerate(q['peaks'])]
        result=_assign_isotopes(features,MzmlProcessingOptions(max_charge_number=q['max_charge'],consider_br_cl_isotopes=q['brcl']))
        assert [f.isotope_weight_number for f in result]==[v['weight'] for v in row],q
        fixtures['isotopes'].append({'input':q,'expected':row})
    cases=filter_cases();expected=oracle('filters','filters',cases)
    for q,row in zip(cases,expected):
        options=MzmlAlignmentOptions(**{FILTER_KEYS[k]:v for k,v in q['method'].items()})
        keep,tag=blank_decision(q['heights'],q['types'],options,reference=q['reference'],suggested=q['suggested'])
        assert {'detected':detection_passes(q['detected'],options,q['classes'],q['types']),
            'keep':keep,'blank_filtered':tag}==row,q
        fixtures['filters'].append({'input':q,'expected':row})
    inputs=out/'input';inputs.mkdir(exist_ok=True)
    build(inputs,'aif',ms2_baseline=50.);build(inputs,'aif',variant=True,ms2_baseline=50.)
    msp=out/'controlled.msp';msp.write_text(msp_text())
    options=MzmlProcessingOptions(ion_mode='Positive',mass_range_begin=490,mass_range_end=510,
        retention_time_end=5,num_threads=1,acquisition_type='AIF',collision_energy_source='precursor')
    method={'CollisionEnergySource':'precursor','MspPath':str(msp)}
    expected=pipeline_oracle('multi_ce',['multi-ce',inputs/'aif_a.mzML'],method)
    result=process_mzml(inputs/'aif_a.mzML',options)
    assert_equal_comparison(compare_single(expected['features'],result))
    assert collections_dict(result)==expected['collections']
    assert result.primary_collision_energy==expected['primary_collision_energy']
    assert [len(c.spectra) for c in result.ms2_collections]==[4,4]
    assert all(s.spectrum for c in result.ms2_collections for s in c.spectra)
    library=MspLibrary.read(msp)
    for f,row in zip(result.features,expected['annotations']):
        spectra=[(c.collision_energy,c.spectra[f.peak_id].raw_spectrum_id,c.spectra[f.peak_id].spectrum) for c in result.ms2_collections]
        match=library.annotate_collision_energies(f,spectra)
        candidates=[] if match is None else [{k:asdict(c)[k] for k in row['candidates'][0]} for c in match.container.candidates]
        assert candidates==row['candidates'],row
    fixtures['multi_ce']={'options':asdict(options),'msp':msp_text(),'expected':expected}
    provider=pipeline_oracle('aif_provider',['multi-ce',inputs/'aif_a.mzML'],{})
    assert provider['targets']==[0] and provider['collections']==[]
    report['aif_provider_default']='Old wrapper produces no CE collections; Python raises MissingCollisionEnergyError'
    single_dir=inputs/'single_ce';single_dir.mkdir(exist_ok=True)
    for variant in ('a','b'):
        text=(inputs/f'aif_{variant}.mzML').read_text().replace('name="collision energy" value="40"','name="collision energy" value="20"')
        (single_dir/f'aif_{variant}.mzML').write_text(text)
    single_expected=pipeline_oracle('single_ce',['multi-ce',single_dir/'aif_a.mzML'],method)
    single_result=process_mzml(single_dir/'aif_a.mzML',options)
    assert_equal_comparison(compare_single(single_expected['features'],single_result))
    assert collections_dict(single_result)==single_expected['collections']
    fixtures['single_ce']={'expected':single_expected}
    for ms3 in (False,True):
        source=inputs/'aif_a.mzML'
        values=[40.004,20.004,40.001,-3,0,20.005]
        if ms3:
            text=source.read_text().replace('name="ms level" value="2"','name="ms level" value="3"',1)
            source=inputs/'aif_ms3.mzML';source.write_text(text);values=[99,20,40]
        expected=pipeline_oracle('targets_'+str(ms3),['multi-ce',source],{'SpectrumCEValues':values})
        spectra=list(read_mzml(source,msdial_provider_compat=True).spectra);i=0
        for k,s in enumerate(spectra):
            if s.ms_level>=2:
                spectra[k]=replace(s,collision_energy=values[i%len(values)]);i+=1
        assert collision_energy_targets(spectra)==expected['targets']
        fixtures['targets'].append({'ms3':ms3,'values':values,'expected':expected['targets']})
    for name,method,align_options in [
        ('multi_ce',{'MultiCe':True,**method},MzmlAlignmentOptions(legacy_file_order=False,msp_library_path=str(msp))),
        ('single_ce',{'MultiCe':True,**method},MzmlAlignmentOptions(legacy_file_order=False,msp_library_path=str(msp))),
        ('group',{'MultiCe':True,'CollisionEnergySource':'precursor','SampleClasses':['A','B'],'NPercentDetectedInOneGroup':100.},
            MzmlAlignmentOptions(legacy_file_order=False,sample_classes=('A','B'),minimum_detected_in_one_group_percent=100.)),
        ('qc',{'MultiCe':True,'CollisionEnergySource':'precursor','SampleTypes':['Sample','QC'],'QcAtLeastFilter':True},
            MzmlAlignmentOptions(legacy_file_order=False,sample_types=('Sample','QC'),qc_at_least_filter=True)),
        ('blank_remove',{'MultiCe':True,'CollisionEnergySource':'precursor','SampleTypes':['Sample','Blank'],
            'IsRemoveFeatureBasedOnBlankPeakHeightFoldChange':True,'IsKeepRemovableFeaturesAndAssignedTagForChecking':False},
            MzmlAlignmentOptions(legacy_file_order=False,sample_types=('Sample','Blank'),blank_filter_enabled=True,keep_removable_features=False)),
        ('blank_tag',{'MultiCe':True,'CollisionEnergySource':'precursor','SampleTypes':['Sample','Blank'],
            'IsRemoveFeatureBasedOnBlankPeakHeightFoldChange':True},
            MzmlAlignmentOptions(legacy_file_order=False,sample_types=('Sample','Blank'),blank_filter_enabled=True))]:
        directory=single_dir if name=='single_ce' else inputs
        expected=pipeline_oracle('align_'+name,['align-mode','aif',directory/'aif_a.mzML',directory/'aif_b.mzML'],method)
        result=align_mzml([directory/'aif_a.mzML',directory/'aif_b.mzML'],options,align_options)
        scientific=compare_alignment(expected['legacy'],result);internal=compare_alignment_internal(expected['internal_rows'],result)
        assert_equal_comparison(scientific);assert_equal_comparison(internal)
        # Small controlled masters have identical IDs. Full files may differ
        # in row order, and the benchmark pairs those by their membership.
        for f,row in zip(result.features,expected['ce_rows']):
            actual=[{'collision_energy':s.collision_energy,'raw_spectrum_id':s.raw_spectrum_id,
                'spectrum':[{'mz':p.mz,'intensity':p.intensity} for p in s.spectrum]} for s in f.ms2_by_collision_energy]
            assert actual==row['collections'] and f.blank_filtered==row['blank_filtered']
        options_row=asdict(align_options);options_row['msp_library_path']='controlled.msp' if align_options.msp_library_path else None
        fixtures['alignment'].append({'name':name,'options':options_row,'expected':expected})
        print(name,scientific,internal,flush=True)
    report['counts']={key:len(value) if isinstance(value,list) else 1 for key,value in fixtures.items()}
    report['field_differences']=0;report['scope']='Controlled fixtures; no new real AIF/DIA experiment'
    fixtures['provenance']=report
    (out/'report.json').write_text(json.dumps(report,indent=2))
    if args.write_fixtures:
        args.write_fixtures.write_text(json.dumps(fixtures,indent=2)+'\n')
    print('Exact old-DLL checks passed:',report['counts'],flush=True)


if __name__=='__main__':main()
