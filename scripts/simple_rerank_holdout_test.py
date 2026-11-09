"""Fixed-checkpoint diagnostic on fresh validation leakage groups.

Class/source-stratified, one record per leakage group; no test/calibration use,
no training or checkpoint selection on this probe, no outcome-based sampling.
"""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import duckdb
import torch
from graph.rerank.labels import chains_from_annotation
from graph.rerank.model import CandidateRelationReranker
from graph.rerank.provenance import PROJECT_ROOT,engine_fingerprint,file_sha256
from graph.rerank.train import load_checkpoint
from graph.training.protocol import deterministic_group_split
from graph.training.research import (load_study,cohort,code_fingerprint,build_record,
                                     evaluate_model,paired_bootstrap,write_json)


def token(value):
    return hashlib.sha256(f'20261013-independent-probe:{value}'.encode()).hexdigest()


def freeze_probe(directory,parent,n):
    parent,source_study=load_study(parent)
    directory=Path(directory).resolve();directory.mkdir(parents=True,exist_ok=True)
    path=directory/'probe_manifest.json'
    if path.exists():
        m=json.loads(path.read_text())
        if file_sha256(directory/'cohort.jsonl')!=m['cohort_sha256']:raise ValueError('Probe cohort changed')
        if m['code_sha256']!=code_fingerprint() or m['engine_sha256']!=engine_fingerprint():raise ValueError('Probe code changed')
        if m['script_sha256']!=file_sha256(__file__):raise ValueError('Probe script changed')
        return directory,m
    references={name:parent/f'scratch_{name}_s17/best.pt' for name in ('full','spectrum_candidate','typed_pool')}
    for checkpoint in references.values():
        if not checkpoint.exists():raise FileNotFoundError(checkpoint)
    old=cohort(parent);excluded_groups={r['leakage_group_id'] for r in old};excluded_spectra={r['spectrum_key'] for r in old}
    source=PROJECT_ROOT/'graph/data_cleaned_v2/manifests/rerank_candidates.parquet'
    rows=duckdb.connect().execute("SELECT record_uid,spectrum_uid,spectrum_key,leakage_group_id,csa_json,lipid_id,identity_resolution,label_status,source_dataset,resolution,cleaned_path,identity_count,cleaned_sha256 FROM read_parquet(?) WHERE split='val' AND rerank_record_candidate=true ORDER BY record_uid",[str(source)]).fetchall()
    groups=defaultdict(list)
    for r in rows:
        if deterministic_group_split(r[3],seed=42)!='val_model_selection':continue
        if r[3] in excluded_groups or r[2] in excluded_spectra:continue
        groups[r[3]].append(r)
    buckets=defaultdict(list)
    for group,members in groups.items():
        # Prefer a supported molecular reference as the group representative;
        # this is annotation-level sampling, never a generated-candidate filter.
        def supported(r):return bool(chains_from_annotation(r[5])) and r[6]=='molecular_species' and r[7]=='verified_taxonomy' and r[11]==1
        members.sort(key=lambda r:(not supported(r),token(r[0])))
        r=members[0];buckets[(json.loads(r[4])[0],r[8])].append(r)
    for members in buckets.values():members.sort(key=lambda r:token(r[3]))
    selected=[];keys=sorted(buckets)
    while len(selected)<n:
        advanced=False
        for key in keys:
            if buckets[key] and len(selected)<n:
                selected.append(buckets[key].pop(0));advanced=True
        if not advanced:raise ValueError('Insufficient fresh leakage groups')
    records=[]
    for r in selected:
        p=Path(r[10]);prefix='/data/hyxiang/software/'
        if not p.exists() and str(p).startswith(prefix):p=PROJECT_ROOT/str(p)[len(prefix):]
        sha=file_sha256(p)
        if r[12] and sha!=r[12]:raise ValueError('Source annotation/input file changed')
        chains=chains_from_annotation(r[5]) if r[6]=='molecular_species' and r[7]=='verified_taxonomy' and r[11]==1 else ()
        records.append(dict(record_uid=r[0],spectrum_uid=r[1],spectrum_key=r[2],leakage_group_id=r[3],
            split='val_model_selection',csa=json.loads(r[4]),chains=list(chains),
            label_resolution='source_molecular_annotation' if chains else 'csa',label_provenance=f'{r[8]}:{r[5]}:{r[7]}',
            source=r[8],resolution=r[9],cleaned_path=str(p),cleaned_sha256=sha))
    (directory/'assets').mkdir(exist_ok=True)
    shutil.copyfile(parent/'assets/library.xml',directory/'assets/library.xml')
    shutil.copyfile(parent/'model_config.json',directory/'model_config.json')
    (directory/'cohort.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in records))
    m=dict(schema='rerank_fresh_group_probe/1',parent_study=str(parent),records=n,
        sampling='class/source round-robin; one member per fresh leakage group; molecular annotation preferred within group',
        scope='targeted internal diagnostic; not representative population accuracy',split_seed=42,trained_epochs=2,model_seed=17,
        library_sha256=file_sha256(directory/'assets/library.xml'),model_config_sha256=file_sha256(directory/'model_config.json'),
        engine_sha256=engine_fingerprint(),code_sha256=code_fingerprint(),cohort_sha256=file_sha256(directory/'cohort.jsonl'),
        source_manifest_sha256=file_sha256(source),script_sha256=file_sha256(__file__),
        checkpoints={name:dict(path=str(p),sha256=file_sha256(p)) for name,p in references.items()},
        classes=dict(Counter(r['csa'][0] for r in records)),sources=dict(Counter(r['source'] for r in records)),
        molecular_labels=sum(bool(r['chains']) for r in records),unique_groups=len({r['leakage_group_id'] for r in records}),
        development_overlap_groups=0,development_overlap_spectra=0)
    write_json(path,m);print(json.dumps(m,indent=2),flush=True)
    return directory,m


def run(directory,parent,n=64,workers=4):
    torch.set_num_threads(1)
    directory,m=freeze_probe(directory,parent,n)
    for reference in m['checkpoints'].values():
        if file_sha256(reference['path'])!=reference['sha256']:raise ValueError('Frozen checkpoint changed')
    members=cohort(directory);(directory/'evidence').mkdir(exist_ok=True)
    tasks=[(str(directory),m,r) for r in members]
    with ProcessPoolExecutor(max_workers=workers) as executor:
        results=[]
        for r in executor.map(build_record,tasks,chunksize=1):
            results.append(r)
            if len(results)%8==0 or r['status']=='error':print(f'build {len(results)}/{len(members)} {r["status"]}',flush=True)
    write_json(directory/'build_report.json',results)
    failures=[r for r in results if r['status']=='error']
    if failures:raise RuntimeError(f'{len(failures)} build failures; retain denominator and inspect build_report')
    ledger={r['record_uid']:file_sha256(directory/'evidence'/f'{r["record_uid"]}.evidence.json') for r in members}
    ledger_path=directory/'evidence_manifest.json'
    if ledger_path.exists() and json.loads(ledger_path.read_text())!=ledger:raise ValueError('Evidence ledger changed')
    write_json(ledger_path,ledger)
    reports={};tables={}
    for name,reference in m['checkpoints'].items():
        model,cfg,_,_=load_checkpoint(reference['path'])
        metrics,rows=evaluate_model(directory,m,model,cfg)
        molecular=[dict(record_uid=r['record_uid'],leakage_group_id=r['leakage_group_id'],model=r['molecular'],baseline=r['molecular_baseline']) for r in rows if r['molecular'] is not None]
        reports[name]=dict(metrics=metrics,paired_bootstrap=paired_bootstrap(rows),
                           molecular_paired_bootstrap=paired_bootstrap(molecular) if molecular else None)
        tables[name]=rows;write_json(directory/f'{name}_predictions.json',rows)
        print(name,json.dumps(metrics),flush=True)
    _,cfg,_,_=load_checkpoint(m['checkpoints']['full']['path'])
    random_model=CandidateRelationReranker(cfg);random_model.set_baseline_scale(cfg.pooling_fusion.baseline_scale)
    initial,_=evaluate_model(directory,m,random_model,cfg)
    if initial['top1']!=initial['baseline']['top1'] or initial['mrr']!=initial['baseline']['mrr']:
        raise AssertionError('Zero-residual model changed rule baseline ranking')
    controls={}
    for name in ('spectrum_candidate','typed_pool'):
        compare=[]
        for a,b in zip(tables['full'],tables[name]):
            if a['record_uid']!=b['record_uid']:raise ValueError('Control cohort mismatch')
            compare.append(dict(record_uid=a['record_uid'],leakage_group_id=a['leakage_group_id'],model=a['model'],baseline=b['model']))
        controls[name]=paired_bootstrap(compare)
    report=dict(manifest=m,reports=reports,graph_controls=controls,zero_residual_baseline_preserved=True,
                no_training_on_probe=True,no_checkpoint_selection_on_probe=True,test_opened=False)
    write_json(directory/'report.json',report);print('PROBE COMPLETE',directory,flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',required=True);p.add_argument('--parent',required=True);p.add_argument('--records',type=int,default=64);p.add_argument('--workers',type=int,default=4)
    args=p.parse_args();run(args.output,args.parent,args.records,args.workers)
