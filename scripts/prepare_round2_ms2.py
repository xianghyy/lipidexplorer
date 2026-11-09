#!/usr/bin/env python3
"""Freeze real numeric MS2 records and separate truth labels from API inputs."""
from pathlib import Path
from collections import Counter
import hashlib
import json
import re
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.formula import Formula,parse_formula,ion_mz_from_neutral_mass
F=ROOT/'LipidExplorer/docs/validation/library_repair_round2_20261001'
OLD=ROOT/'LipidExplorer/docs/validation/library_repair_20260930'
LM=ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json'


def main():
    data=json.loads((OLD/'experimental_dataset.json').read_text())
    ids={s['id'] for s in data};excluded=[];notes=[]
    mapping={
        '1,2-Dipalmitoyl-rac-glycerol':('DG','diacyl',[]),
        'Tripalmitin':('TG','triacyl',[]),
        '1,2-dipalmitoyl-sn-glycero-3-phosphocholine':('PC','diacyl',[]),
        '1,2-dihexadecanoyl-sn-glycero-3-phosphoethanolamine':('PE','diacyl',[]),
        'Cholesteryl linoleate':('CE','sterolEsters',[]),
        'Cholesteryl Myristate':('CE','sterolEsters',[]),
        'Cholesteryl oleate':('CE','sterolEsters',[]),
        'Cholesteryl palmitate':('CE','sterolEsters',[]),
        'Resolvin D2-[d5]':('OxFA','d_SPM',['Resolvin_D2-d5']),
    }
    adducts={'[M+H]+':'+H','[M-H]-':'-H','[M+Na]+':'+Na','[M+NH4]+':'+NH4',
        '[M-H2O+H]+':'+H-H2O','[M+CH3COO]-':'+CH3COO'}
    deltas={'+H':'H1','-H':'H-1','+Na':'Na1','+NH4':'N1 H4','+H-H2O':'H-1 O-1','+CH3COO':'C2 H3 O2'}
    for path in sorted((F/'references').glob('MSBNK-*.json')):
        s=json.loads(path.read_text());sid=s['accession'];c=s.get('compound',{});name=(c.get('names')or[''])[0]
        acq=s.get('acquisition',{});inst=acq.get('instrument_type','')
        reason=None
        if name not in mapping:reason='No curated matching repair target identity'
        elif not re.search('QTOF|QFT|TOF|ORBITRAP|ITFT',inst,re.I):reason='Not high-resolution numeric MS2'
        focus={v['subtag']:v['value'] for v in s.get('mass_spectrometry',{}).get('focused_ion',[])}
        adduct=adducts.get(focus.get('PRECURSOR_TYPE',focus.get('ION_TYPE')))
        if not reason and not adduct:reason='Unsupported source precursor adduct'
        if reason:excluded.append(dict(id=sid,name=name,reason=reason));continue
        atoms={e:int(n or 1) for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',c['formula'])}
        corrected=None
        if name=='Resolvin D2-[d5]':
            # Source names and measured precursor are labelled, but its formula,
            # SMILES and external links mistakenly describe unlabelled RvD2.
            # Only evaluation metadata is reconciled, never measured peaks/mz.
            assert atoms=={'C':22,'H':32,'O':5}
            atoms['H']-=5;atoms['D']=5;corrected='C22H27D5O5'
            notes.append(dict(id=sid,raw_formula=c['formula'],reference_formula=corrected,
                basis='Explicit Resolvin D2-[d5] source name; LIPID MAPS LMFA04030020; measured precursor unchanged',
                reference_url='https://www.lipidmaps.org/databases/lmsd/LMFA04030020'))
        for e,n in parse_formula(deltas[adduct]).atoms.items():atoms[e]=atoms.get(e,0)+n
        polarity=acq['mass_spectrometry']['ion_mode'].lower();charge=-1 if polarity=='negative' else 1
        observed=float(focus['PRECURSOR_M/Z']);theo=ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),charge)
        ppm=(observed-theo)/theo*1e6
        if abs(ppm)>8:excluded.append(dict(id=sid,name=name,reason='Source precursor/formula outside 8 ppm',ppm=ppm));continue
        klass,sub,members=mapping[name]
        st={v['subtag']:v['value'] for v in acq['mass_spectrometry'].get('subtags',[])}
        data.append(dict(id=sid,source='MassBank',reference_name=name,reference_url='https://massbank.eu/MassBank/RecordDisplay?id='+sid,
            source_file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),source_license=s.get('license'),
            expected_classes=[klass],expected_subclasses=[sub],expected_members=members,expected_adduct=adduct,
            instrument=inst,resolution=st.get('RESOLUTION'),collision_energy=st.get('COLLISION_ENERGY'),
            precursor_ppm=ppm,reference_formula_override=corrected,cohort='new_corresponding_ms2',
            payload=dict(precursor_mz=observed,polarity=polarity,
                ms2=[dict(mz=p['mz'],intensity=p['intensity']) for p in s['peak']['peak']['values']])))
        ids.add(sid)
    lmhash=hashlib.sha256(LM.read_bytes()).hexdigest()
    lm_mapping={
        '11-dehydro-TXB2':('TXB_11_dehydro',['11-dehydro-TXB2']),
        '11-dehydro-TXB3':('TXB_11_dehydro',['11-dehydro-TXB3']),
        '11-dehydro-2,3-dinor-TXB2':('TXB_11_dehydro',['11-dehydro-23-dinor-TXB2']),
        'LTC4':('LTC4',['LTC4']), 'LTD4':('LTC4',['LTD4']), 'LTE4':('LTC4',['LTE4']),
        'Resolvin D2-d5':('d_SPM',['Resolvin_D2-d5']),
        'LTC4-d5':('d_LTC4',['LTC4-d5']), 'LTD4-d5':('d_LTC4',['LTD4-d5']),
        'LTE4-d5':('d_LTC4',['LTE4-d5']),
    }
    for s in json.loads(LM.read_text()):
        name=s.get('lm_name')or'';sid='LM_'+str(s['id'])
        if sid in ids or name not in lm_mapping:continue
        if not re.search('Orbitrap|QExactive|QTOF|Q-?TOF',s.get('instrument')or'',re.I):
            excluded.append(dict(id=sid,name=name,reason='Target standard is not a high-resolution acquisition'));continue
        if not s.get('mz') or not s.get('spectra'):continue
        sub,members=lm_mapping[name];adduct=adducts.get(s.get('adduct'))
        if not adduct:continue
        data.append(dict(id=sid,source='LIPID MAPS',reference_name=name,
            reference_url='https://www.lipidmaps.org/databases/standardspectraDB/components/'+s['lm_id'].lower(),
            source_file_sha256=lmhash,expected_classes=['OxFA'],expected_subclasses=[sub],expected_members=members,
            expected_adduct=adduct,instrument=s['instrument'],resolution=s.get('resolution'),cohort='new_corresponding_ms2',
            payload=dict(precursor_mz=float(s['mz']),polarity='positive' if adduct=='+H' else 'negative',ms2=s['spectra'])))
        ids.add(sid)
    for s in data:
        s.setdefault('cohort','previous_493_regression')
        s['payload'].update(precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=10)
        assert 'adduct' not in s['payload'] and 'class_key' not in s['payload']
    assert len(ids)==len(data)
    for name,value in [('experimental_dataset',data),('experimental_excluded',excluded),('source_metadata_reconciliations',notes)]:
        (F/(name+'.json')).write_text(json.dumps(value,ensure_ascii=False,indent=2))
    print(json.dumps(dict(records=len(data),new=len(data)-493,classes=dict(Counter(s['expected_classes'][0] for s in data)),
        excluded=len(excluded),reconciled_metadata=len(notes)),ensure_ascii=False,indent=2))


if __name__=='__main__':main()
