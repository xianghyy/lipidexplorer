"""Frozen, reference-labelled reranking experiments.

python -m graph.training.research --help
"""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import tempfile
from types import SimpleNamespace

import duckdb
import numpy as np
import torch

from graph.rerank.config import RerankConfig
from graph.rerank.dataset import EvidenceDataset, collate_evidence_batch
from graph.rerank.evidence import EvidenceSnapshot
from graph.rerank.infer import RerankInferenceEngine
from graph.rerank.labels import ReferenceLabel, chains_from_annotation, candidate_molecular_identity, molecular_identity
from graph.rerank.loss import ListwiseRankingLoss
from graph.rerank.model import CandidateRelationReranker
from graph.rerank.provenance import PROJECT_ROOT, engine_fingerprint, file_sha256, validate_evidence_contract
from graph.rerank.ranking import ranking_metrics
from graph.rerank.train import compute_batch_loss, load_checkpoint
from graph.training.protocol import deterministic_group_split


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False))
    tmp.replace(path)


def code_fingerprint():
    files = sorted((PROJECT_ROOT/'graph/rerank').glob('*.py')) + sorted((PROJECT_ROOT/'graph/training').glob('*.py'))
    return hashlib.sha256(json.dumps({str(p.relative_to(PROJECT_ROOT)):file_sha256(p) for p in files},sort_keys=True).encode()).hexdigest()


def load_study(directory, verify_code=True):
    directory = Path(directory).resolve()
    manifest = json.loads((directory/'study.json').read_text())
    if file_sha256(directory/'assets/library.xml') != manifest['library_sha256']:
        raise ValueError('Frozen library changed')
    if file_sha256(directory/'cohort.jsonl') != manifest['cohort_sha256']:
        raise ValueError('Frozen cohort changed')
    if file_sha256(directory/'model_config.json') != manifest['model_config_sha256']:
        raise ValueError('Frozen model configuration changed')
    if verify_code and (engine_fingerprint()!=manifest['engine_sha256'] or code_fingerprint()!=manifest['code_sha256']):
        raise ValueError('Scientific code changed since freeze; create a new study')
    return directory, manifest


def cohort(directory, split=None):
    name='test_cohort.jsonl' if split=='test' else 'cohort.jsonl'
    rows = [json.loads(line) for line in (Path(directory)/name).read_text().splitlines()]
    return [r for r in rows if split is None or r['split']==split]


def freeze(directory, limit=None, split_seed=42, config_path=None):
    if limit is not None and limit <= 0:
        raise ValueError('Development subset limit must be positive')
    directory = Path(directory).resolve()
    if (directory/'study.json').exists():
        raise FileExistsError('A study is immutable; choose a new directory')
    directory.mkdir(parents=True, exist_ok=True)
    assets = directory/'assets'; assets.mkdir(exist_ok=True)
    shutil.copyfile(PROJECT_ROOT/'libraryadd.xml', assets/'library.xml')
    source = PROJECT_ROOT/'graph/data_cleaned_v2/manifests/rerank_candidates.parquet'
    con = duckdb.connect()
    rows = con.execute("SELECT record_uid,spectrum_uid,spectrum_key,leakage_group_id,split,csa_json,lipid_id,identity_resolution,label_status,source_dataset,resolution,cleaned_path,identity_count,cleaned_sha256 FROM read_parquet(?) WHERE split IN ('train','val') AND rerank_record_candidate=true ORDER BY record_uid",[str(source)]).fetchall()
    if limit:
        selected=[]
        for split in ('train','val_model_selection','val_calibration'):
            members=[r for r in rows if (r[4] if r[4]=='train' else deterministic_group_split(r[3],seed=split_seed))==split]
            members.sort(key=lambda r:hashlib.sha256(f'{split_seed}:{r[0]}'.encode()).hexdigest())
            selected.extend(members[:limit])
        rows=selected
    records=[]
    for r in rows:
        split=r[4] if r[4]=='train' else deterministic_group_split(r[3],seed=split_seed)
        path=Path(r[11])
        if not path.exists():
            old='/data/hyxiang/software/'
            if str(path).startswith(old):path=PROJECT_ROOT/str(path)[len(old):]
        if not path.exists():raise FileNotFoundError(path)
        source_sha = file_sha256(path)
        if r[13] and source_sha != r[13]:
            raise ValueError(f'Cleaned record differs from source manifest: {r[0]}')
        csa=tuple(json.loads(r[5]))
        # Taxonomy verification is not experimental molecular confirmation.
        # Retain that distinction in the label and every published report.
        chains=chains_from_annotation(r[6]) if r[7]=='molecular_species' and r[8]=='verified_taxonomy' and r[12]==1 else ()
        records.append(dict(record_uid=r[0],spectrum_uid=r[1],spectrum_key=r[2],leakage_group_id=r[3],split=split,
                            csa=list(csa),chains=list(chains),label_resolution='source_molecular_annotation' if chains else 'csa',
                            label_provenance=f'{r[9]}:{r[6]}:{r[8]}',source=r[9],resolution=r[10],shared_identity_count=r[12],
                            cleaned_path=str(path),cleaned_sha256=source_sha))
    if limit:
        selected=[]
        for split in ('train','val_model_selection','val_calibration'):
            members=[r for r in records if r['split']==split]
            members.sort(key=lambda r:hashlib.sha256(f'{split_seed}:{r["record_uid"]}'.encode()).hexdigest())
            selected.extend(members[:limit])
        records=selected
    # Different members of a shared spectrum cannot cross training boundaries.
    seen={}
    for r in records:
        for tag,key in [('spectrum',r['spectrum_key']),('group',r['leakage_group_id'])]:
            identity=(tag,key)
            if identity in seen and seen[identity]!=r['split']:
                raise ValueError(f'Cross-split leakage: {identity}')
            seen[identity]=r['split']
    (directory/'cohort.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in records))
    cfg=RerankConfig.from_dict(json.loads(Path(config_path).read_text())) if config_path else RerankConfig()
    from LipidExplorer.loader import load_database_condition
    rules=load_database_condition(str(assets/'library.xml'))
    cfg.candidate_vocabulary={
        'class':sorted({r.class_key for r in rules.lipid_ion_conditions}),
        'subclass':sorted({r.subclass_key for r in rules.lipid_ion_conditions}),
        'adduct':sorted(rules.adduct_ions),
    }
    cfg.save_json(directory/'model_config.json')
    manifest=dict(schema='rerank_study/1',architecture_version=cfg.architecture_version,split_seed=split_seed,
                  library_sha256=file_sha256(assets/'library.xml'),engine_sha256=engine_fingerprint(),code_sha256=code_fingerprint(),
                  source_manifest_sha256=file_sha256(source),cohort_sha256=file_sha256(directory/'cohort.jsonl'),
                  population='historically_filtered_internal',development_subset=limit is not None,
                  counts={s:sum(r['split']==s for r in records) for s in ('train','val_model_selection','val_calibration')},
                  molecular_label_policy='source annotation; taxonomy verified; independent chemical confirmation not assumed',
                  model_config_sha256=file_sha256(directory/'model_config.json'))
    manifest['predeclared_variants']=['full','spectrum_candidate','typed_pool','no_parent','no_chain','no_unexplained','no_chemistry','shuffled_parent','matched_only']
    write_json(directory/'study.json',manifest)
    print(json.dumps(manifest,indent=2),flush=True)
    return directory


_DB=None
_RANGES=None
_DB_LIBRARY_SHA=None


def build_record(task):
    global _DB,_RANGES,_DB_LIBRARY_SHA
    directory,manifest,record=task
    from LipidExplorer.loader import load_database_condition
    from LipidExplorer.precursor_candidate import prewarm_smiles_cache,build_rule_mz_ranges
    from LipidExplorer.prediction import identify_record
    from graph.rerank.audit import audit_evidence_snapshot
    directory=Path(directory); library=directory/'assets/library.xml'
    output=directory/'evidence'/f'{record["record_uid"]}.evidence.json'
    try:
        if file_sha256(record['cleaned_path'])!=record['cleaned_sha256']:
            raise ValueError('Source record changed after cohort freeze')
        if output.exists():
            snapshot=EvidenceSnapshot.load_json(output)
            validate_evidence_contract(snapshot,manifest['library_sha256'],manifest['engine_sha256'])
            if snapshot.spectrum.metadata.get('source_record_sha256')!=record['cleaned_sha256']:
                raise ValueError('Cached source fingerprint mismatch')
            if snapshot.spectrum.metadata.get('model_config_sha256')!=manifest['model_config_sha256']:
                raise ValueError('Cached evidence budget/config mismatch')
            return dict(record_uid=record['record_uid'],status='cached')
        if _DB is None or _DB_LIBRARY_SHA!=manifest['library_sha256']:
            _DB=load_database_condition(str(library));prewarm_smiles_cache(_DB)
            _RANGES=build_rule_mz_ranges(_DB,gate_ppm=10.0,fixed_slop_da=1.0)
            _DB_LIBRARY_SHA=manifest['library_sha256']
        payload=json.loads(Path(record['cleaned_path']).read_text())
        payload.pop('ground_truth',None)
        inp=dict(payload['input']);inp.pop('ground_truth',None);inp['adduct']=None
        payload={'input':inp}
        params=dict(inp.get('parameters',{}));params['precursor_tol_ppm']=10.0;inp['parameters']=params
        args=SimpleNamespace(input=record['record_uid']+'.json',output='',format='json',n_workers=1,
                             library=str(library),predict_library=str(library),chain_mode='auto',include_labeled=True,
                             precursor_wide_tol_ppm=10.0,polarity=None,ignore_input_polarity=False,debug=False,
                             class_key=None,max_per_class=30,max_per_class_subclass_adduct=2,
                             evidence_file=str(output),evidence_dir=None,
                             rerank_config=json.loads((directory/'model_config.json').read_text()))
        identify_record(payload,args,_DB,_RANGES)
        if not output.exists():raise RuntimeError('Engine did not export evidence')
        snapshot=EvidenceSnapshot.load_json(output)
        validate_evidence_contract(snapshot,manifest['library_sha256'],manifest['engine_sha256'])
        report=audit_evidence_snapshot(snapshot,manifest['library_sha256'])
        if not report['ok']:raise ValueError(report['errors'])
        snapshot.spectrum.metadata.update(record_uid=record['record_uid'],source_record_sha256=record['cleaned_sha256'],
                                         model_config_sha256=manifest['model_config_sha256'])
        snapshot.effective_parameters['engine_options']={'chain_mode':'auto','include_labeled':True,'precursor_wide_tol_ppm':10.0}
        snapshot.save_json(output)
        return dict(record_uid=record['record_uid'],status='built',inventory=len(snapshot.candidate_inventory))
    except Exception as exc:
        return dict(record_uid=record['record_uid'],status='error',error=f'{type(exc).__name__}: {exc}')


def build(directory, workers=1, test=False):
    if workers < 1:raise ValueError('Workers must be positive')
    directory,manifest=load_study(directory)
    if test:verify_test_opening(directory)
    (directory/'evidence').mkdir(exist_ok=True)
    members=cohort(directory,'test') if test else [r for r in cohort(directory) if r['split'] in ('train','val_model_selection')]
    tasks=[(str(directory),manifest,r) for r in members]
    results=[]
    executor=ProcessPoolExecutor(max_workers=workers) if workers>1 else None
    iterator=executor.map(build_record,tasks,chunksize=1) if executor else map(build_record,tasks)
    try:
        for result in iterator:
            results.append(result)
            if len(results)%10==0 or result['status']=='error':print(f'build {len(results)}/{len(tasks)} {result["status"]}',flush=True)
    finally:
        if executor:executor.shutdown()
    report=dict(expected=len(members),built=sum(r['status']=='built' for r in results),cached=sum(r['status']=='cached' for r in results),
                failures=[r for r in results if r['status']=='error'])
    write_json(directory/('test_build_report.json' if test else 'build_report.json'),report)
    if report['failures']:raise RuntimeError(f'{len(report["failures"])} evidence failures; see build_report.json')
    ledger={r['record_uid']:file_sha256(directory/'evidence'/f'{r["record_uid"]}.evidence.json') for r in members}
    ledger_path=directory/('test_evidence_manifest.json' if test else 'evidence_manifest.json')
    if ledger_path.exists() and json.loads(ledger_path.read_text())!=ledger:
        raise ValueError('Evidence files changed after the evidence manifest was frozen')
    write_json(ledger_path,ledger)
    label_audit=[]
    for r in members:
        snapshot=EvidenceSnapshot.load_json(directory/'evidence'/f'{r["record_uid"]}.evidence.json')
        truth=molecular_identity(r['chains'])
        matching=[c for c in snapshot.candidate_inventory if truth is not None and candidate_molecular_identity(c)==truth
                  and c.csa_key[0]==r['csa'][0] and c.csa_key[2]==r['csa'][2]]
        label_audit.append(dict(record_uid=r['record_uid'],source=r['source'],label_resolution=r['label_resolution'],
                               full_csa_present=any(c.csa_key==tuple(r['csa']) for c in snapshot.candidate_inventory),
                               molecular_annotation_available=truth is not None,
                               matching_binding_csa_keys=[list(k) for k in sorted({c.csa_key for c in matching})],
                               taxonomy_review_required=bool(matching and not any(c.csa_key==tuple(r['csa']) for c in matching))))
    write_json(directory/('test_label_audit.json' if test else 'label_audit.json'),label_audit)
    return report


def dataset_for(directory,manifest,split,cfg,molecular=True):
    members=cohort(directory,split)
    labels={r['record_uid']:ReferenceLabel(tuple(r['csa']),tuple(r['chains']) if molecular else (),r['label_resolution'],r['label_provenance']) for r in members}
    files=[Path(directory)/'evidence'/f'{r["record_uid"]}.evidence.json' for r in members]
    missing=[str(p) for p in files if not p.exists()]
    if missing:raise ValueError(f'{len(missing)} missing evidence records; rebuild without filtering the evaluation denominator')
    ledger_name='test_evidence_manifest.json' if split=='test' else 'evidence_manifest.json'
    ledger=json.loads((Path(directory)/ledger_name).read_text())
    for path in files:
        if ledger.get(path.name.removesuffix('.evidence.json'))!=file_sha256(path):
            raise ValueError(f'Evidence content changed: {path.name}')
        validate_evidence_contract(EvidenceSnapshot.load_json(path),manifest['library_sha256'],manifest['engine_sha256'])
    return EvidenceDataset(files,labels=labels,budget=cfg.budget,expected_library_sha256=manifest['library_sha256'],require_semantics=True,
                           expected_evidence_hashes=ledger),members


def summarize(rows):
    n=len(rows)
    if not n:raise ValueError('Empty evaluation cohort')
    metrics={k:sum(r['model'][k] for r in rows)/n for k in ('top1','top3','top5','mrr','recall','top_score_set_hit','top_score_set_size','tie_expected_mrr')}
    metrics['baseline']={k:sum(r['baseline'][k] for r in rows)/n for k in metrics}
    metrics.update(records=n,corrected=sum(r['model']['top1']>r['baseline']['top1'] for r in rows),damaged=sum(r['model']['top1']<r['baseline']['top1'] for r in rows))
    for name in ('spectrum_key','source'):
        groups={}
        for r in rows:groups.setdefault(r[name],[]).append(r)
        metrics[name+'_equal_weight']={k:sum(sum(r['model'][k] for r in g)/len(g) for g in groups.values())/len(groups) for k in ('top1','mrr')}
        metrics[name+'_equal_weight_baseline']={k:sum(sum(r['baseline'][k] for r in g)/len(g) for g in groups.values())/len(groups) for k in ('top1','mrr')}
    molecular=[r for r in rows if r.get('molecular') is not None]
    metrics['molecular']={k:sum(r['molecular'][k] for r in molecular)/len(molecular) for k in ('top1','mrr','recall')} if molecular else None
    metrics['molecular_label_records']=len(molecular)
    metrics['molecular_baseline']={k:sum(r['molecular_baseline'][k] for r in molecular)/len(molecular) for k in ('top1','mrr','recall')} if molecular else None
    metrics['full_csa_recall']=sum(r['full_csa_recall'] for r in rows)/n
    metrics['full_molecular_recall']=sum(r['full_molecular_recall'] for r in molecular)/len(molecular) if molecular else None
    strata={}
    for key in ('source','resolution','class'):
        strata[key]={}
        for value in sorted({r[key] for r in rows}):
            selected=[r for r in rows if r[key]==value]
            strata[key][value]=dict(n=len(selected),top1=np.mean([r['model']['top1'] for r in selected]),baseline_top1=np.mean([r['baseline']['top1'] for r in selected]),
                                   mrr=np.mean([r['model']['mrr'] for r in selected]),baseline_mrr=np.mean([r['baseline']['mrr'] for r in selected]),
                                   candidate_recall=np.mean([r['model']['recall'] for r in selected]))
    metrics['strata']=strata
    return metrics


def paired_bootstrap(rows, resamples=2000, seed=42):
    if not rows or resamples < 1:raise ValueError('Bootstrap requires records and positive resamples')
    if len({r['record_uid'] for r in rows}) != len(rows):
        raise ValueError('Duplicate record IDs in paired comparison')
    groups={}
    for r in rows:groups.setdefault(r['leakage_group_id'],[]).append(r)
    values=np.array([[len(g),sum(r['model']['top1']-r['baseline']['top1'] for r in g),sum(r['model']['mrr']-r['baseline']['mrr'] for r in g)] for g in groups.values()],dtype=float)
    rng=np.random.default_rng(seed);deltas=[]
    for _ in range(resamples):
        draw=values[rng.integers(0,len(values),size=len(values))].sum(axis=0)
        deltas.append(draw[1:]/draw[0])
    deltas=np.asarray(deltas)
    return dict(clusters=len(values),resamples=resamples,delta_top1=float(values[:,1].sum()/values[:,0].sum()),
                delta_mrr=float(values[:,2].sum()/values[:,0].sum()),delta_top1_ci95=np.percentile(deltas[:,0],[2.5,97.5]).tolist(),
                delta_mrr_ci95=np.percentile(deltas[:,1],[2.5,97.5]).tolist())


def evaluate_model(directory,manifest,model,cfg,split='val_model_selection'):
    if split=='test':verify_test_opening(directory)
    elif split!='val_model_selection':raise ValueError('Calibration is reserved for a separate calibration study')
    dataset,members=dataset_for(directory,manifest,split,cfg)
    engine=RerankInferenceEngine(model,cfg,device=next(model.parameters()).device)
    rows=[]
    for i,r in enumerate(members):
        snapshot=dataset._get_snapshot(i)
        prediction=engine.rerank_snapshot(snapshot)
        selected,baselines=dataset[i][1:3]
        keys=list(baselines)
        model_scores={tuple(x['csa_key']):x['fused_score'] for x in prediction['reranked_csa_order']}
        scores=[model_scores[k] for k in keys]
        base=[baselines[k] for k in keys]
        expected=[tuple(r['csa'])]
        row={k:r[k] for k in ('record_uid','spectrum_key','leakage_group_id','source','resolution')}
        row.update(class_=r['csa'][0],baseline=ranking_metrics(keys,base,expected),
                   model=ranking_metrics(keys,scores,expected,base),molecular=None)
        row['full_csa_recall']=int(any(c.csa_key==tuple(r['csa']) for c in snapshot.candidate_inventory))
        row['class']=row.pop('class_')
        if r['chains']:
            ids=[c.candidate_uid for c in selected]
            truth=molecular_identity(r['chains'])
            accepted=[c.candidate_uid for c in selected if c.csa_key==tuple(r['csa']) and candidate_molecular_identity(c)==truth]
            score_map={x['candidate_uid']:x['fused_score'] for x in prediction['reranked_candidates']}
            row['molecular']=ranking_metrics(ids,[score_map[c] for c in ids],accepted,
                                             [c.baseline_final_score for c in selected],[c.baseline_order for c in selected])
            row['molecular_baseline']=ranking_metrics(ids,[c.baseline_final_score for c in selected],accepted,
                                                      baseline_orders=[c.baseline_order for c in selected])
            row['full_molecular_recall']=int(any(c.csa_key==tuple(r['csa']) and candidate_molecular_identity(c)==truth for c in snapshot.candidate_inventory))
        rows.append(row)
    return summarize(rows),rows


def train(directory,seed=17,epochs=20,batch_size=16,device='cpu',init_encoder=None,molecular=True,variant='full',run_name=None,resume=False):
    if epochs < 1 or batch_size < 1:raise ValueError('Epochs and batch size must be positive')
    directory,manifest=load_study(directory)
    cfg=RerankConfig.load_json(directory/'model_config.json')
    if variant not in manifest['predeclared_variants']:raise ValueError('Variant was not predeclared at freeze')
    if variant=='matched_only':cfg.budget.fragment_scope='matched_only'
    else:cfg.gnn.variant=variant
    random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
    if device.startswith('cuda') and not torch.cuda.is_available():raise ValueError('Requested CUDA is unavailable')
    destination=directory/(run_name or (f'model_s{seed}' if variant=='full' else f'model_{variant}_s{seed}'))
    if destination.parent!=directory:raise ValueError('Run name must be a directory name, not a path')
    destination.mkdir(exist_ok=True)
    if (destination/'last.pt').exists() and not resume:raise FileExistsError('Model run exists; use --resume or a new run name')
    if resume and not (destination/'last.pt').exists():raise FileNotFoundError('No last.pt available for resume')
    model=CandidateRelationReranker(cfg).to(device)
    if init_encoder:
        model.spectrum_encoder.load_state_dict(torch.load(init_encoder,map_location='cpu',weights_only=True),strict=True)
    model.provenance={k:manifest[k] for k in ('library_sha256','engine_sha256','code_sha256','cohort_sha256')}
    model.provenance['evidence_manifest_sha256']=file_sha256(directory/'evidence_manifest.json')
    dataset,members=dataset_for(directory,manifest,'train',cfg,molecular=molecular)
    if not len(dataset):raise ValueError('No training references')
    # Empty searches carry zero end-to-end accuracy in evaluation. They have no
    # ranking logits to supervise during training; keep their exclusion explicit.
    trainable=[i for i in range(len(dataset)) if dataset[i][1]]
    if not trainable:raise ValueError('All training searches are empty')
    write_json(destination/'training_population.json',dict(total=len(dataset),nonempty_searches=len(trainable),empty_searches=len(dataset)-len(trainable)))
    loader=torch.utils.data.DataLoader(torch.utils.data.Subset(dataset,trainable),batch_size=batch_size,shuffle=True,num_workers=0,
                                       collate_fn=lambda items:collate_evidence_batch(items,cfg.budget))
    # Fit scale only on training candidates, never on validation or saved ranks.
    baseline=[]
    for i in range(len(dataset)):
        baseline.extend(abs(s) for s in dataset[i][2].values())
    scale=max(float(np.percentile(baseline,99)) if baseline else 1.0,1e-4)
    cfg.pooling_fusion.baseline_scale=scale;model.set_baseline_scale(scale)
    optimizer=torch.optim.AdamW(model.parameters(),lr=cfg.training.lr,weight_decay=cfg.training.weight_decay)
    loss_fn=ListwiseRankingLoss(temperature=cfg.training.temperature)
    run_config=dict(epochs=epochs,batch_size=batch_size,device=device,seed=seed,molecular_supervision=molecular,variant=variant)
    best=-float('inf');history=[];start_epoch=0
    if resume:
        saved=torch.load(destination/'last.pt',map_location='cpu',weights_only=True)
        if saved.get('run_config')!=run_config or saved.get('provenance')!=model.provenance:
            raise ValueError('Resume requires identical run settings, code, cohort and evidence')
        if saved.get('init_encoder_sha256')!=(file_sha256(init_encoder) if init_encoder else None):
            raise ValueError('Resume encoder initialization mismatch')
        if saved.get('model_config')!=cfg.to_dict():raise ValueError('Resume model configuration mismatch')
        model.load_state_dict(saved['model_state'],strict=True);optimizer.load_state_dict(saved['optimizer_state'])
        start_epoch=int(saved['epoch']);best=float(saved['best_metric'])
        history=json.loads((destination/'history.json').read_text())
        if len(history)<start_epoch:raise ValueError('Resume history/checkpoint mismatch')
        history=history[:start_epoch]
        state=saved['rng_state'];random.setstate(state['python']);torch.set_rng_state(state['torch'])
        np.random.set_state((state['numpy'][0],np.array(state['numpy'][1],dtype=np.uint32),*state['numpy'][2:]))
        if device.startswith('cuda'):torch.cuda.set_rng_state_all(state['cuda'])
    for epoch in range(start_epoch,epochs):
        model.train();pf=cfg.pooling_fusion
        model.set_temperature(pf.tau_start*(pf.tau_end/pf.tau_start)**(epoch/max(epochs-1,1)))
        total=0.;steps=0;valid=0;mol=0
        for batch in loader:
            optimizer.zero_grad(set_to_none=True)
            _,result=compute_batch_loss(model,batch,loss_fn,torch.device(device))
            if result.num_valid_spectra+result.num_molecular_spectra==0:continue
            if not torch.isfinite(result.loss):raise FloatingPointError('Nonfinite training loss')
            result.loss.backward()
            norm=torch.nn.utils.clip_grad_norm_(model.parameters(),cfg.training.grad_clip_norm,error_if_nonfinite=True)
            optimizer.step();total+=float(result.loss);steps+=1
            valid+=result.num_valid_spectra;mol+=result.num_molecular_spectra
        if not steps:raise ValueError('No supervised updates; inspect label resolution and candidate recall')
        metrics,rows=evaluate_model(directory,manifest,model,cfg)
        record=dict(epoch=epoch+1,loss=total/steps,updates=steps,csa_supervised=valid,molecular_supervised=mol,
                    temperature=model.csa_pool.tau,val=metrics)
        history.append(record);write_json(destination/'history.json',history)
        checkpoint=dict(checkpoint_schema='rerank_checkpoint/2',model_config=cfg.to_dict(),config=cfg.to_dict(),
                        model_state=model.state_dict(),optimizer_state=optimizer.state_dict(),epoch=epoch+1,
                        best_metric=max(best,metrics['mrr']),provenance=model.provenance,model_seed=seed,split_seed=manifest['split_seed'],
                        init_encoder_sha256=file_sha256(init_encoder) if init_encoder else None,
                        run_config=run_config,
                        rng_state=dict(python=random.getstate(),torch=torch.get_rng_state(),
                                       numpy=(np.random.get_state()[0],np.random.get_state()[1].tolist(),*np.random.get_state()[2:]),
                                       cuda=torch.cuda.get_rng_state_all() if device.startswith('cuda') else []),
                        label_policy=manifest['molecular_label_policy'] if molecular else 'csa_only')
        temp=destination/'last.tmp';torch.save(checkpoint,temp);temp.replace(destination/'last.pt')
        if metrics['mrr']>best:
            best=metrics['mrr'];shutil.copyfile(destination/'last.pt',destination/'best.tmp');(destination/'best.tmp').replace(destination/'best.pt')
            write_json(destination/'validation_predictions.json',rows)
        print(f'epoch {epoch+1}/{epochs} loss={total/steps:.5f} val_top1={metrics["top1"]:.4f} val_mrr={metrics["mrr"]:.4f}',flush=True)
    return destination/'best.pt'


def benchmark(directory,seeds,epochs,batch_size,device,variants,theory_encoder=None,adapt_encoder=None,resume=False):
    results={}
    initializations={'scratch':None}
    if theory_encoder:initializations['theory']=theory_encoder
    if adapt_encoder:initializations['adapt']=adapt_encoder
    for initialization,encoder in initializations.items():
        for variant in variants:
            for seed in seeds:
                name=f'{initialization}_{variant}_s{seed}'
                ckpt=train(directory,seed,epochs,batch_size,device,encoder,True,variant,name,resume and (Path(directory)/name/'last.pt').exists())
                results[name]=evaluate(directory,ckpt)
                write_json(Path(directory)/'benchmark_summary.json',results)
    return results


def evaluate(directory,checkpoint):
    directory,manifest=load_study(directory)
    model,cfg,_,_=load_checkpoint(checkpoint)
    if model.provenance.get('cohort_sha256')!=manifest['cohort_sha256']:raise ValueError('Checkpoint cohort mismatch')
    if model.provenance.get('evidence_manifest_sha256')!=file_sha256(directory/'evidence_manifest.json'):
        raise ValueError('Checkpoint evidence manifest mismatch')
    metrics,rows=evaluate_model(directory,manifest,model,cfg)
    report=dict(study=manifest,checkpoint_sha256=file_sha256(checkpoint),metrics=metrics,paired_bootstrap=paired_bootstrap(rows),
                conclusion='development subset; no generalization claim' if manifest['development_subset'] else 'internal validation; external confirmation required')
    molecular_rows=[dict(record_uid=r['record_uid'],leakage_group_id=r['leakage_group_id'],model=r['molecular'],baseline=r['molecular_baseline']) for r in rows if r['molecular'] is not None]
    report['molecular_paired_bootstrap']=paired_bootstrap(molecular_rows) if molecular_rows else None
    write_json(Path(checkpoint).parent/'evaluation.json',report)
    write_json(Path(checkpoint).parent/'evaluation_predictions.json',rows)
    print(json.dumps(report['metrics'],indent=2),flush=True)
    return report


def verify_test_opening(directory):
    directory=Path(directory)
    path=directory/'test_opening.json'
    if not path.exists():raise ValueError('Test is sealed: provide a frozen test-opening protocol')
    opening=json.loads(path.read_text())
    if file_sha256(directory/'test_cohort.jsonl')!=opening['test_cohort_sha256']:
        raise ValueError('Frozen test cohort changed')
    for checkpoint in opening['checkpoints']:
        if file_sha256(checkpoint['path'])!=checkpoint['sha256']:
            raise ValueError('Checkpoint changed after test opening')
    return opening


def open_test(directory,checkpoints):
    directory,manifest=load_study(directory)
    if manifest['development_subset']:
        raise ValueError('A development subset cannot open the publication test set')
    if (directory/'test_opening.json').exists():raise FileExistsError('Test-opening protocol is immutable')
    selected=[]
    for path in checkpoints:
        path=Path(path).resolve()
        report_path=path.parent/'evaluation.json'
        if not report_path.exists():raise ValueError('Each model requires its completed validation report before test opening')
        report=json.loads(report_path.read_text())
        if report['checkpoint_sha256']!=file_sha256(path) or report['study']['cohort_sha256']!=manifest['cohort_sha256']:
            raise ValueError('Validation report/checkpoint/study mismatch')
        model,cfg,_,_=load_checkpoint(path)
        if model.provenance.get('cohort_sha256')!=manifest['cohort_sha256']:raise ValueError('Checkpoint cohort mismatch')
        selected.append(dict(path=str(path),sha256=file_sha256(path),model_config=cfg.to_dict()))
    if not selected:raise ValueError('No models selected for the frozen test protocol')
    source=PROJECT_ROOT/'graph/data_cleaned_v2/manifests/rerank_candidates.parquet'
    if file_sha256(source)!=manifest['source_manifest_sha256']:raise ValueError('Source manifest changed')
    con=duckdb.connect()
    rows=con.execute("SELECT record_uid,spectrum_uid,spectrum_key,leakage_group_id,csa_json,lipid_id,identity_resolution,label_status,source_dataset,resolution,cleaned_path,identity_count,cleaned_sha256 FROM read_parquet(?) WHERE split='test' AND rerank_record_candidate=true ORDER BY record_uid",[str(source)]).fetchall()
    development=cohort(directory)
    known_spectra={r['spectrum_key'] for r in development}
    known_groups={r['leakage_group_id'] for r in development}
    records=[]
    for r in rows:
        if r[2] in known_spectra or r[3] in known_groups:raise ValueError('Test overlaps a development leakage group')
        path=Path(r[10]);old='/data/hyxiang/software/'
        if not path.exists() and str(path).startswith(old):path=PROJECT_ROOT/str(path)[len(old):]
        source_sha=file_sha256(path)
        if r[12] and source_sha!=r[12]:raise ValueError(f'Test source record differs from manifest: {r[0]}')
        chains=chains_from_annotation(r[5]) if r[6]=='molecular_species' and r[7]=='verified_taxonomy' and r[11]==1 else ()
        records.append(dict(record_uid=r[0],spectrum_uid=r[1],spectrum_key=r[2],leakage_group_id=r[3],split='test',csa=json.loads(r[4]),
                            chains=list(chains),label_resolution='source_molecular_annotation' if chains else 'csa',
                            label_provenance=f'{r[8]}:{r[5]}:{r[7]}',source=r[8],resolution=r[9],cleaned_path=str(path),cleaned_sha256=source_sha))
    (directory/'test_cohort.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in records))
    opening=dict(schema='rerank_test_opening/1',checkpoints=selected,test_cohort_sha256=file_sha256(directory/'test_cohort.jsonl'),
                 selection_frozen=True,metrics=['strict_top1','mrr','tie_expected_mrr','candidate_recall','corrected','damaged','molecular_top1'],
                 clustered_by='leakage_group_id',bootstrap_resamples=2000)
    write_json(directory/'test_opening.json',opening)
    return opening


def evaluate_test(directory):
    directory,manifest=load_study(directory)
    opening=verify_test_opening(directory)
    if (directory/'test_results.json').exists():raise FileExistsError('Final test results already exist; do not iterate model selection on test')
    results={}
    for reference in opening['checkpoints']:
        model,cfg,_,_=load_checkpoint(reference['path'])
        metrics,rows=evaluate_model(directory,manifest,model,cfg,split='test')
        name=str(Path(reference['path']).parent.name)
        results[name]=dict(checkpoint_sha256=reference['sha256'],metrics=metrics,paired_bootstrap=paired_bootstrap(rows))
        write_json(directory/f'test_predictions_{name}.json',rows)
    write_json(directory/'test_results.json',dict(opening=opening,results=results,test_evidence_sha256=file_sha256(directory/'test_evidence_manifest.json')))
    return results


def reference_smoke(device='cpu'):
    """Real references, separate train/validation, no publication claim."""
    torch.set_num_threads(1)
    parent=PROJECT_ROOT/'graph/artifacts/development_20261013'
    parent.mkdir(parents=True,exist_ok=True)
    directory=Path(tempfile.mkdtemp(prefix='reference_smoke_',dir=parent))
    cfg=RerankConfig();cfg.budget.max_encoder_peaks=128
    cfg.save_json(directory/'smoke_config.json')
    freeze(directory,limit=8,config_path=directory/'smoke_config.json')
    build(directory,workers=1)
    checkpoint=train(directory,seed=17,epochs=2,batch_size=4,device=device)
    report=evaluate(directory,checkpoint)
    assert report['metrics']['records']==8
    assert report['study']['development_subset']
    print(f'Reference-labelled integration PASS: {directory}; development verification only',flush=True)
    return directory


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('freeze');p.add_argument('--study',required=True);p.add_argument('--limit',type=int);p.add_argument('--split-seed',type=int,default=42);p.add_argument('--model-config')
    p=sub.add_parser('build');p.add_argument('--study',required=True);p.add_argument('--workers',type=int,default=1);p.add_argument('--test',action='store_true')
    p=sub.add_parser('train');p.add_argument('--study',required=True);p.add_argument('--seed',type=int,default=17);p.add_argument('--epochs',type=int,default=20);p.add_argument('--batch-size',type=int,default=16);p.add_argument('--device',default='cpu');p.add_argument('--init-encoder');p.add_argument('--csa-only',action='store_true');p.add_argument('--variant',default='full');p.add_argument('--run-name');p.add_argument('--resume',action='store_true')
    p=sub.add_parser('evaluate');p.add_argument('--study',required=True);p.add_argument('--checkpoint',required=True)
    p=sub.add_parser('benchmark');p.add_argument('--study',required=True);p.add_argument('--seeds',type=int,nargs='+',default=[17,29,43]);p.add_argument('--epochs',type=int,default=20);p.add_argument('--batch-size',type=int,default=16);p.add_argument('--device',default='cpu');p.add_argument('--variants',nargs='+',default=['full','spectrum_candidate','typed_pool','no_parent','no_chain','shuffled_parent']);p.add_argument('--theory-encoder');p.add_argument('--adapt-encoder');p.add_argument('--resume',action='store_true')
    p=sub.add_parser('open-test');p.add_argument('--study',required=True);p.add_argument('--checkpoints',nargs='+',required=True)
    p=sub.add_parser('evaluate-test');p.add_argument('--study',required=True)
    args=parser.parse_args()
    if args.command=='freeze':freeze(args.study,args.limit,args.split_seed,args.model_config)
    elif args.command=='build':build(args.study,args.workers,args.test)
    elif args.command=='train':train(args.study,args.seed,args.epochs,args.batch_size,args.device,args.init_encoder,not args.csa_only,args.variant,args.run_name,args.resume)
    elif args.command=='benchmark':benchmark(args.study,args.seeds,args.epochs,args.batch_size,args.device,args.variants,args.theory_encoder,args.adapt_encoder,args.resume)
    elif args.command=='open-test':open_test(args.study,args.checkpoints)
    elif args.command=='evaluate-test':evaluate_test(args.study)
    else:evaluate(args.study,args.checkpoint)


if __name__=='__main__':main()
