"""Aggregate matched-cohort seeds and compare graph controls without opening test.

Cluster confidence intervals are conditional on the trained seeds; seed variation
is reported separately. No independent chemical confirmation is inferred.
"""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import torch
from graph.training.research import load_study, paired_bootstrap, write_json
from graph.rerank.provenance import file_sha256


def aligned_rows(rows, expected):
    lookup={r['record_uid']:r for r in rows}
    if len(lookup)!=len(rows) or set(lookup)!=set(expected):
        raise ValueError('Comparison requires identical, unique frozen record IDs')
    return [lookup[k] for k in expected]


def report(study):
    directory, manifest=load_study(study)
    runs={}; groups={}
    for path in sorted(directory.glob('*/evaluation.json')):
        result=json.loads(path.read_text()); checkpoint=path.parent/'best.pt'
        if result['checkpoint_sha256']!=file_sha256(checkpoint):raise ValueError('Changed evaluated checkpoint')
        for key in ('cohort_sha256','code_sha256','library_sha256','model_config_sha256'):
            if result['study'][key]!=manifest[key]:raise ValueError('Mixed study provenance')
        saved=torch.load(checkpoint,map_location='cpu',weights_only=True)
        if saved['provenance']['evidence_manifest_sha256']!=file_sha256(directory/'evidence_manifest.json'):
            raise ValueError('Changed evidence ledger')
        run=saved['run_config']; rows=json.loads((path.parent/'evaluation_predictions.json').read_text())
        key=(saved.get('init_encoder_sha256') or 'scratch',run['variant'],run['molecular_supervision'])
        if any(r['seed']==run['seed'] for r in groups.get(key,[])):raise ValueError('Duplicate seed within architecture/initialization group')
        item=dict(name=path.parent.name,seed=run['seed'],metrics=result['metrics'],rows=rows,
                  checkpoint_sha256=result['checkpoint_sha256'],epochs=run['epochs'])
        groups.setdefault(key,[]).append(item);runs[item['name']]=item
    if not runs:raise ValueError('No completed validation reports')
    aggregates={}; controls={}
    for key,items in groups.items():
        expected=[r['record_uid'] for r in items[0]['rows']]
        tables=[aligned_rows(item['rows'],expected) for item in items]
        averaged=[]
        for position in range(len(expected)):
            first=tables[0][position]
            if any(t[position]['leakage_group_id']!=first['leakage_group_id'] or t[position]['baseline']!=first['baseline'] for t in tables):
                raise ValueError('Matched record baseline/group changed across seeds')
            averaged.append(dict(record_uid=first['record_uid'],leakage_group_id=first['leakage_group_id'],baseline=first['baseline'],
                                 model={metric:float(np.mean([t[position]['model'][metric] for t in tables])) for metric in ('top1','mrr')}))
        name=':'.join(map(str,key))
        aggregates[name]=dict(seeds=[x['seed'] for x in items],records=len(expected),
            mean={metric:float(np.mean([x['metrics'][metric] for x in items])) for metric in ('top1','mrr')},
            seed_std={metric:float(np.std([x['metrics'][metric] for x in items],ddof=1)) if len(items)>1 else None for metric in ('top1','mrr')},
            baseline=items[0]['metrics']['baseline'],paired_group_bootstrap=paired_bootstrap(averaged))
        if key[1]!='full':continue
        for control in ('spectrum_candidate','typed_pool','no_parent','no_chain','no_unexplained','no_chemistry','shuffled_parent','matched_only'):
            alternatives=groups.get((key[0],control,key[2]),[])
            if not alternatives:continue
            by_seed={x['seed']:x for x in alternatives}
            if set(by_seed)!={x['seed'] for x in items}:raise ValueError('Graph control has different model seeds')
            comparison=[]; individual=[]
            for full in items:
                other=by_seed[full['seed']]
                if other['epochs']!=full['epochs']:raise ValueError('Control epoch budget differs')
                ordered=aligned_rows(other['rows'],expected);main=aligned_rows(full['rows'],expected)
                individual.append([dict(record_uid=a['record_uid'],leakage_group_id=a['leakage_group_id'],model=a['model'],baseline=b['model'])
                                   for a,b in zip(main,ordered)])
            for position in range(len(expected)):
                first=individual[0][position]
                comparison.append(dict(record_uid=first['record_uid'],leakage_group_id=first['leakage_group_id'],
                    **{side:{metric:float(np.mean([t[position][side][metric] for t in individual])) for metric in ('top1','mrr')} for side in ('model','baseline')}))
            controls[name+'_vs_'+control]=paired_bootstrap(comparison)
    result=dict(schema='rerank_matched_validation_report/1',study_sha256=file_sha256(directory/'study.json'),
        development_subset=manifest['development_subset'],aggregates=aggregates,graph_controls=controls,
        interpretation='Internal source-labelled validation. Graph efficacy requires controlled gains; external validation remains necessary.')
    write_json(directory/'matched_validation_report.json',result)
    print(json.dumps(result,indent=2));return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--study',required=True)
    args=parser.parse_args();report(args.study)
