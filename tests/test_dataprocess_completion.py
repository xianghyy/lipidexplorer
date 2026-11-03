"""Exact regressions for the remaining port, based on independent old DLLs."""
from dataclasses import asdict, replace
import json
from pathlib import Path
import pytest

from LipidExplorer.dataprocess import (
    MzmlFeature, MzmlProcessingOptions, MzmlAlignmentOptions,
    process_mzml, align_mzml, MissingCollisionEnergyError,
)
from LipidExplorer.dataprocess.prossmzml.contracts import result_from_json
from LipidExplorer.dataprocess.align.contracts import alignment_from_json
from LipidExplorer.dataprocess.prossmzml.processor import _assign_isotopes, _nominal_alkane_profile
from LipidExplorer.dataprocess.prossmzml.acquisition import collision_energy_targets
from LipidExplorer.dataprocess.prossmzml.reader import read_mzml
from LipidExplorer.dataprocess.align.msp_scoring import MspLibrary
from LipidExplorer.dataprocess.align.filtering import detection_passes, blank_decision
from scripts.verify_dataprocess_completion import FILTER_KEYS, collections_dict, assert_equal_comparison
from scripts.benchmark_dataprocess import compare_single, compare_alignment, compare_alignment_internal
from scripts.generate_dataprocess_modes import build

REFERENCE=json.loads((Path(__file__).parent/'data/dataprocess_completion_reference.json').read_text())


@pytest.fixture(autouse=True)
def no_data_cache(monkeypatch):
    for name in ('FEATURE','MZML','MSP'):
        monkeypatch.setenv(f'LIPIDEXPLORER_{name}_CACHE','0')


@pytest.mark.parametrize('case',REFERENCE['nominal'])
def test_nominal_profile_including_uint64_overflow(case):
    q=case['input']
    assert _nominal_alkane_profile(q['mass'],q['filter_mass']-1).tolist()==case['expected']


@pytest.mark.parametrize('case',REFERENCE['isotopes'])
def test_source_isotope_assignment_and_br_cl(case):
    q=case['input']
    features=[MzmlFeature(i,m,rt,rt,rt,h,0.,1.,-1,-1,'Positive') for i,(m,h,rt) in enumerate(q['peaks'])]
    actual=_assign_isotopes(features,MzmlProcessingOptions(max_charge_number=q['max_charge'],consider_br_cl_isotopes=q['brcl']))
    assert [f.isotope_weight_number for f in actual]==[row['weight'] for row in case['expected']]


@pytest.mark.parametrize('case',REFERENCE['filters'])
def test_source_filters_single_threshold_and_zero_blank(case):
    q=case['input'];options=MzmlAlignmentOptions(**{FILTER_KEYS[k]:v for k,v in q['method'].items()})
    keep,tag=blank_decision(q['heights'],q['types'],options,reference=q['reference'],suggested=q['suggested'])
    assert {'detected':detection_passes(q['detected'],options,q['classes'],q['types']),
            'keep':keep,'blank_filtered':tag}==case['expected']


@pytest.fixture
def controlled_inputs(tmp_path):
    build(tmp_path,'aif',ms2_baseline=50.);build(tmp_path,'aif',variant=True,ms2_baseline=50.)
    msp=tmp_path/'controlled.msp';msp.write_text(REFERENCE['multi_ce']['msp'])
    return tmp_path,msp


def test_multi_ce_complete_nonempty_spectra_and_annotation(controlled_inputs):
    root,msp=controlled_inputs;case=REFERENCE['multi_ce']
    result=process_mzml(root/'aif_a.mzML',MzmlProcessingOptions(**case['options']))
    assert_equal_comparison(compare_single(case['expected']['features'],result))
    assert collections_dict(result)==case['expected']['collections']
    assert all(s.spectrum for c in result.ms2_collections for s in c.spectra)
    assert result.primary_collision_energy==case['expected']['primary_collision_energy']
    library=MspLibrary.read(msp)
    for f,row in zip(result.features,case['expected']['annotations']):
        match=library.annotate_collision_energies(f,[(c.collision_energy,c.spectra[f.peak_id].raw_spectrum_id,
            c.spectra[f.peak_id].spectrum) for c in result.ms2_collections])
        candidates=[] if match is None else [{k:asdict(c)[k] for k in row['candidates'][0]} for c in match.container.candidates]
        assert candidates==row['candidates']
    assert result_from_json(json.loads(result.write_json(root/'full.json').read_text()))==result
    result.write_rulelib_json(root/'rulelib',all_collision_energies=True)
    for c in result.ms2_collections:
        selected=result.for_collision_energy(c.collision_energy)
        assert selected.features[0].ms2==c.spectra[0].spectrum
        files=sorted((root/'rulelib'/('ce_'+c.suffix)).glob('peak_*.json'))
        assert len(files)==4
        for path in files:
            payload=json.loads(path.read_text());spectrum=c.spectra[payload['metadata']['peak_id']].spectrum
            assert payload['ms2']==[{'mz':p.mz,'intensity':p.intensity} for p in spectrum]
            assert payload['metadata']['collision_energy']==c.collision_energy


@pytest.mark.parametrize('case',REFERENCE['targets'])
def test_ce_round_before_distinct_and_ms3_targets(case,controlled_inputs):
    root,_=controlled_inputs;path=root/'aif_a.mzML'
    if case['ms3']:
        path.write_text(path.read_text().replace('name="ms level" value="2"','name="ms level" value="3"',1))
    spectra=list(read_mzml(path,msdial_provider_compat=True).spectra);i=0
    for k,s in enumerate(spectra):
        if s.ms_level>=2:
            spectra[k]=replace(s,collision_energy=case['values'][i%len(case['values'])]);i+=1
    assert collision_energy_targets(spectra)==case['expected']


def test_auto_aif_does_not_silently_promote_activation_ce(controlled_inputs):
    root,_=controlled_inputs
    options=MzmlProcessingOptions(**REFERENCE['multi_ce']['options'])
    with pytest.raises(MissingCollisionEnergyError,match='no positive spectrum collision energy'):
        process_mzml(root/'aif_a.mzML',replace(options,collision_energy_source='provider'))


def test_single_positive_ce_retains_collection(controlled_inputs):
    root,_=controlled_inputs;path=root/'aif_a.mzML'
    path.write_text(path.read_text().replace('name="collision energy" value="40"','name="collision energy" value="20"'))
    result=process_mzml(path,MzmlProcessingOptions(**REFERENCE['multi_ce']['options']))
    assert_equal_comparison(compare_single(REFERENCE['single_ce']['expected']['features'],result))
    assert collections_dict(result)==REFERENCE['single_ce']['expected']['collections']


def test_legacy_result_without_ce_metadata_keeps_rulelib_features(controlled_inputs):
    root,_=controlled_inputs
    result=process_mzml(root/'aif_a.mzML',MzmlProcessingOptions(**REFERENCE['multi_ce']['options']))
    legacy=replace(result,ms2_collections=(),primary_collision_energy=None)
    manifest=legacy.write_rulelib_json(root/'legacy_rulelib',all_collision_energies=True)
    assert manifest.name=='manifest.tsv'
    assert len(list(manifest.parent.glob('peak_*.json')))==len(legacy.ms2_features)


@pytest.mark.parametrize('case',REFERENCE['alignment'],ids=lambda c:c['name'])
def test_multice_alignment_with_group_qc_blank_filters(case,controlled_inputs):
    root,msp=controlled_inputs
    if case['name']=='single_ce':
        for name in ('aif_a.mzML','aif_b.mzML'):
            path=root/name
            path.write_text(path.read_text().replace('name="collision energy" value="40"','name="collision energy" value="20"'))
    options=case['options']|{'msp_library_path':str(msp) if case['options']['msp_library_path'] else None}
    result=align_mzml([root/'aif_a.mzML',root/'aif_b.mzML'],
        MzmlProcessingOptions(**REFERENCE['multi_ce']['options']),MzmlAlignmentOptions(**options))
    assert_equal_comparison(compare_alignment(case['expected']['legacy'],result))
    assert_equal_comparison(compare_alignment_internal(case['expected']['internal_rows'],result))
    for f,row in zip(result.features,case['expected']['ce_rows']):
        actual=[{'collision_energy':c.collision_energy,'raw_spectrum_id':c.raw_spectrum_id,
            'spectrum':[{'mz':p.mz,'intensity':p.intensity} for p in c.spectrum]} for c in f.ms2_by_collision_energy]
        assert actual==row['collections'] and f.blank_filtered==row['blank_filtered']
    for camel in (False,True):
        parsed=alignment_from_json(result.to_dict(camel_case=camel))
        assert parsed==result
        for old,new in zip(result.features,parsed.features):
            assert old.ms2_by_collision_energy==new.ms2_by_collision_energy
            assert old.primary_collision_energy==new.primary_collision_energy and old.blank_filtered==new.blank_filtered
    manifest=result.write_rulelib_json(root/'aligned_rulelib',all_collision_energies=True)
    if result.features:
        assert manifest.name=='collision_energies.json'
        for ce in sorted({c.collision_energy for f in result.features for c in f.ms2_by_collision_energy}):
            paths=sorted((manifest.parent/f'ce_{round(ce*100)}').glob('alignment_*.json'))
            for path in paths:
                payload=json.loads(path.read_text());feature=result.features[payload['metadata']['alignment_id']]
                spectrum=next(s.spectrum for s in feature.ms2_by_collision_energy if s.collision_energy==ce)
                assert payload['ms2']==[{'mz':p.mz,'intensity':p.intensity} for p in spectrum]
                assert payload['precursor_mz']==feature.precursor_mz and payload['metadata']['collision_energy']==ce
