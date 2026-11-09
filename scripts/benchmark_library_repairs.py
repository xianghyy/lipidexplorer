#!/usr/bin/env python3
"""Frozen experimental spectra, blind all-class identification, old/new parity.

Reference names supply evaluation labels only, never class/adduct constraints.
This is a repair regression set, not an independent population accuracy study.
"""
from __future__ import annotations
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse
import hashlib
import json
import multiprocessing
import re
import sys
import time
from argparse import Namespace
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import build_rule_mz_ranges
from LipidExplorer.prediction import identify_record
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass
from audit_library_coverage import write_csv

FOLDER=ROOT/'LipidExplorer/docs/validation/library_repair_20260930'
OLD=ROOT/'LipidExplorer/docs/validation/library_20260930'
DB=RANGES=ARGS=None
INCLUDE_LABELED=False
PRECURSOR_GATE_PPM=10.


def prepare():
    spectra=json.loads((OLD/'references/lipidmaps_standards.json').read_text())
    source={s['id']:s for s in spectra}
    mappings=defaultdict(list)
    for row in json.loads((OLD/'standard_comparison.json').read_text()):
        mappings[row['spectrum_id']].append(row)
    dataset=[]
    for sid, rows in sorted(mappings.items()):
        s=source[sid]
        dataset.append(dict(id='LM_'+str(sid),source='LIPID MAPS',reference_name=s['lm_name'],
            reference_url='https://www.lipidmaps.org/databases/standardspectraDB/components/'+s['lm_id'].lower(),
            expected_classes=['OxFA'],expected_subclasses=sorted({r['subclass_key'] for r in rows}),
            expected_adduct='-H',instrument=s['instrument'],resolution=s['resolution'],
            payload=dict(precursor_mz=float(s['mz']),polarity='negative',ms2=s['spectra'])))
    excluded=[]
    adducts={'[M+H]+':'+H','[M-H]-':'-H','[M+Na]+':'+Na','[M+NH4]+':'+NH4',
        '[M-H2O+H]+':'+H-H2O','[M+H-H2O]+':'+H-H2O','[M+CH3COO]-':'+CH3COO'}
    for path in sorted((FOLDER/'references').glob('MSBNK-*.json')):
        s=json.loads(path.read_text());c=s.get('compound',{});names=c.get('names') or []
        name=names[0] if names else ''
        acquisition=s.get('acquisition',{}); instrument=acquisition.get('instrument_type','')
        if not re.search(r'QTOF|QFT|TOF|ORBITRAP|ITFT',instrument,re.I):
            excluded.append(dict(id=s.get('accession'),reason='Not a high-resolution numeric MS2 record',instrument=instrument));continue
        focus={v['subtag']:v['value'] for v in s.get('mass_spectrometry',{}).get('focused_ion',[])}
        rawadduct=focus.get('PRECURSOR_TYPE',focus.get('ION_TYPE'))
        adduct=adducts.get(rawadduct)
        source_ion = rawadduct=='[M]+' and c.get('formula','').startswith('[')
        if not adduct and not source_ion:
            excluded.append(dict(id=s.get('accession'),reason='Unsupported source adduct',adduct=rawadduct));continue
        try:
            atoms={e:int(n or 1) for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',c['formula'])}
            delta={} if source_ion else parse_formula({'+H':'H1','-H':'H-1','+Na':'Na1','+NH4':'N1 H4',
                '+H-H2O':'H-1 O-1','+CH3COO':'C2 H3 O2'}[adduct]).atoms
            for e,n in delta.items():atoms[e]=atoms.get(e,0)+n
            polarity=acquisition.get('mass_spectrometry',{}).get('ion_mode','').lower()
            charge=-1 if polarity=='negative' else 1
            theo=ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),charge)
            observed=float(focus['PRECURSOR_M/Z']);ppm=(observed-theo)/theo*1e6
        except Exception as e:
            excluded.append(dict(id=s.get('accession'),reason='Unusable precursor metadata',error=str(e)));continue
        if abs(ppm)>8:
            excluded.append(dict(id=s.get('accession'),reason='Source formula/adduct/precursor differ by >8 ppm',ppm=ppm));continue
        classes=subclasses=None
        if name=='Maresin 1':classes=['OxFA'];subclasses=['Maresin_1']
        elif name=='Cholesterol' and c['formula']=='C27H46O':classes=['FC'];subclasses=['cholesterol']
        elif 'sphingosine' in name.lower() or re.search(r'Ceramide \(d18:1/',name):
            classes=['Cer'];subclasses=['acylsphingosines']
        elif c['formula']=='C42H82NO8P' and 'phosphocholine' in name.lower():
            classes=['PC'];subclasses=['diacyl']
        elif 'decanoyl' in name.lower() and 'phospho' in name.lower():
            classes=['LPC'];subclasses=['monoacyl']
        if classes is None:
            excluded.append(dict(id=s.get('accession'),reason='No unambiguous curated identity mapping',name=name));continue
        peaks=s.get('peak',{}).get('peak',{}).get('values',[])
        if not peaks:
            excluded.append(dict(id=s.get('accession'),reason='No numeric peaks'));continue
        conditions={v['subtag']:v['value'] for v in acquisition.get('mass_spectrometry',{}).get('subtags',[])}
        dataset.append(dict(id=s['accession'],source='MassBank',reference_name=name,
            reference_url='https://massbank.eu/MassBank/RecordDisplay?id='+s['accession'],
            source_file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),expected_classes=classes,
            expected_subclasses=subclasses,expected_adduct=adduct,
            instrument=instrument,collision_energy=conditions.get('COLLISION_ENERGY'),
            resolution=conditions.get('RESOLUTION'),precursor_ppm=ppm,
            payload=dict(precursor_mz=observed,polarity=polarity,ms2=[dict(mz=p['mz'],intensity=p['intensity']) for p in peaks])))
    # All records use identical raw peaks in the paired run. Precursor peaks are
    # retained for identification; peak-coverage analysis excludes them separately.
    for s in dataset:
        s['payload'].update(precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=10)
    (FOLDER/'experimental_dataset.json').write_text(json.dumps(dataset,ensure_ascii=False,indent=2),encoding='utf-8')
    (FOLDER/'experimental_excluded.json').write_text(json.dumps(excluded,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(dict(records=len(dataset),sources=dict(Counter(s['source'] for s in dataset)),
        classes=dict(Counter(s['expected_classes'][0] for s in dataset)),excluded_massbank=len(excluded)),ensure_ascii=False,indent=2))


def run_one(task):
    sample,folder,library_hash,dataset_hash,engine_hash=task
    path=folder/(sample['id']+'.json')
    if path.exists():
        result=json.loads(path.read_text())
        if result.get('library_sha256')==library_hash and result.get('dataset_sha256')==dataset_hash and result.get('engine_sha256')==engine_hash:return result['metrics']
    start=time.monotonic()
    try:
        out=identify_record(sample['payload'],ARGS,DB,RANGES)
        candidates=out.get('results',[])
        ranks=[i for i,r in enumerate(candidates,1) if r['class_key'] in sample['expected_classes']]
        identity=[i for i,r in enumerate(candidates,1) if r['class_key'] in sample['expected_classes']
            and r['subclass_key'] in sample['expected_subclasses']]
        paired=[i for i,r in enumerate(candidates,1) if r['class_key'] in sample['expected_classes']
            and (sample['expected_adduct'] is None or r['adduct']==sample['expected_adduct'])]
        first=candidates[0] if candidates else {}
        expected_members=sample.get('expected_members',[])
        member_ranks=[i for i,r in enumerate(candidates,1) if r['class_key'] in sample['expected_classes']
            and any(m in str(r.get('class_keyID','')) for m in expected_members)] if expected_members else []
        metrics=dict(id=sample['id'],source=sample['source'],name=sample['reference_name'],
            expected_classes=sample['expected_classes'],expected_subclasses=sample['expected_subclasses'],
            expected_adduct=sample['expected_adduct'],class_rank=min(ranks) if ranks else None,
            subclass_rank=min(identity) if identity else None,class_adduct_rank=min(paired) if paired else None,
            top_class=first.get('class_key'),top_subclass=first.get('subclass_key'),top_name=first.get('name'),
            top_adduct=first.get('adduct'),top_score=first.get('final_score'),candidate_count=len(candidates),seconds=time.monotonic()-start,
            expected_members=expected_members,member_rank=min(member_ranks) if member_ranks else None,
            top_identity=first.get('class_keyID'))
        result=dict(library_sha256=library_hash,dataset_sha256=dataset_hash,engine_sha256=engine_hash,reference=sample,
            metrics=metrics,prediction=out)
    except Exception as e:
        metrics=dict(id=sample['id'],source=sample['source'],name=sample['reference_name'],error=str(e))
        result=dict(library_sha256=library_hash,dataset_sha256=dataset_hash,engine_sha256=engine_hash,metrics=metrics)
    path.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    return metrics


def benchmark(library,output,workers,limit):
    global DB,RANGES,ARGS
    dataset_path=FOLDER/'experimental_dataset.json'
    data=json.loads(dataset_path.read_text())
    if limit:data=data[:limit]
    output.mkdir(parents=True,exist_ok=True); predictions=output/'predictions';predictions.mkdir(exist_ok=True)
    library_hash=hashlib.sha256(library.read_bytes()).hexdigest();dataset_hash=hashlib.sha256(dataset_path.read_bytes()).hexdigest()
    runtime_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}
    # Cache identity covers the entire actual project runtime and search setting.
    cache_settings=dict(runtime=runtime_hashes,include_labeled=INCLUDE_LABELED)
    if PRECURSOR_GATE_PPM!=10.:cache_settings['precursor_wide_tol_ppm']=PRECURSOR_GATE_PPM
    engine_hash=hashlib.sha256(json.dumps(cache_settings,sort_keys=True).encode()).hexdigest()
    DB=load_database_condition(str(library));RANGES=build_rule_mz_ranges(DB)
    ARGS=Namespace(class_key=None,n_workers=1,chain_mode='auto',include_labeled=INCLUDE_LABELED,
        precursor_wide_tol_ppm=PRECURSOR_GATE_PPM,polarity=None,ignore_input_polarity=False,debug=False,
        max_per_class=30,max_per_class_subclass_adduct=2,evidence_file=None,evidence_dir=None)
    tasks=[(s,predictions,library_hash,dataset_hash,engine_hash) for s in data]
    rows=[];start=time.monotonic()
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('fork')) as pool:
        futures=[pool.submit(run_one,t) for t in tasks]
        for f in as_completed(futures):
            rows.append(f.result())
            if len(rows)%25==0:print(f'{library.name}: {len(rows)}/{len(tasks)} ({time.monotonic()-start:.1f}s)',flush=True)
    rows.sort(key=lambda r:r['id'])
    groups={}
    for name,part in [('all',rows)]+[(source,[r for r in rows if r['source']==source]) for source in sorted({r['source'] for r in rows})]:
        groups[name]=dict(records=len(part),errors=sum('error' in r for r in part),
            class_top1=sum(r.get('class_rank')==1 for r in part),class_top10=sum(r.get('class_rank') is not None and r['class_rank']<=10 for r in part),
            subclass_top1=sum(r.get('subclass_rank')==1 for r in part),subclass_top10=sum(r.get('subclass_rank') is not None and r['subclass_rank']<=10 for r in part),
            class_top_n=sum(r.get('class_rank') is not None for r in part),
            subclass_top_n=sum(r.get('subclass_rank') is not None for r in part),
            class_adduct_top1=sum(r.get('class_adduct_rank')==1 for r in part))
    # Report the actual per-record settings, including exploratory nominal
    # spectra whose product tolerance is deliberately wider than 8 ppm.
    def effective_settings(field, default):
        values=sorted({s['payload'].get(field,default) for s in data})
        return values[0] if len(values)==1 else values
    summary=dict(library=str(library.resolve()),library_sha256=library_hash,dataset_sha256=dataset_hash,engine_sha256=engine_hash,
        seconds=time.monotonic()-start,groups=groups,
        runtime_sha256=runtime_hashes,
        parameters=dict(precursor_ppm=effective_settings('precursor_tol_ppm',8.),
            actual_precursor_search_gate_ppm=PRECURSOR_GATE_PPM,
            product_ppm=effective_settings('product_tol_ppm',8.),
            known_adduct_supplied=False,class_constraint=None,top_n=effective_settings('top_n',10),include_labeled=INCLUDE_LABELED),
        limitations='Selected reference regression set; exact rule/subclass match is not positional/stereochemical validation. Raw source peaks retained. Acquisition methods and mass accuracy differ between contributors; no RT or decoy/FDR evaluation.')
    (output/'benchmark_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    (output/'benchmark_rows.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
    write_csv(output/'benchmark_rows.csv',rows)
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepare',action='store_true')
    p.add_argument('--library',type=Path)
    p.add_argument('--output',type=Path)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--limit',type=int)
    p.add_argument('--dataset-folder',type=Path)
    p.add_argument('--include-labeled',action='store_true')
    p.add_argument('--precursor-wide-tol-ppm',type=float,default=10.,help='Actual project candidate search tolerance; separate from the payload tolerance used to set score sigma.')
    a=p.parse_args()
    if a.dataset_folder:FOLDER=a.dataset_folder
    INCLUDE_LABELED=a.include_labeled
    PRECURSOR_GATE_PPM=a.precursor_wide_tol_ppm
    if a.prepare:prepare()
    else:
        assert a.library and a.output
        benchmark(a.library,a.output,a.workers,a.limit)
