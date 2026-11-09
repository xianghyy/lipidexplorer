"""Check a completed frozen development study through SDK and engine integration.

Uses source labels only for evaluation; search inputs never contain ground truth.
"""
import argparse
import copy
import json
from pathlib import Path
from types import SimpleNamespace
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

import torch

from graph.rerank.evidence import EvidenceSnapshot
from graph.rerank.infer import RerankInferenceEngine
from graph.rerank.provenance import file_sha256
from graph.training.research import load_study, cohort, train, evaluate, write_json
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import prewarm_smiles_cache, build_rule_mz_ranges
from LipidExplorer.prediction import identify_record


def verify(study, checkpoint):
    torch.set_num_threads(1)
    directory, manifest = load_study(study)
    checkpoint = Path(checkpoint).resolve()
    engine = RerankInferenceEngine.from_checkpoint(str(checkpoint))
    record = cohort(directory, 'val_model_selection')[0]
    snapshot = EvidenceSnapshot.load_json(directory/'evidence'/f'{record["record_uid"]}.evidence.json')
    prediction = engine.rerank_snapshot(snapshot)
    assert prediction['status'] in ('scored', 'no_candidates')
    serialized = json.dumps(prediction, allow_nan=False)
    assert len(serialized)>0
    # Repeat reload must produce the same entire deterministic ranking.
    again = RerankInferenceEngine.from_checkpoint(str(checkpoint)).rerank_snapshot(snapshot)
    assert prediction == again

    payload = json.loads(Path(record['cleaned_path']).read_text())
    inp = dict(payload['input']); inp.pop('ground_truth', None); inp['adduct']=None
    inp['parameters']=dict(inp.get('parameters', {}), precursor_tol_ppm=10.)
    payload={'input': inp}
    library=directory/'assets/library.xml'
    db=load_database_condition(str(library)); prewarm_smiles_cache(db)
    ranges=build_rule_mz_ranges(db, gate_ppm=10., fixed_slop_da=1.)
    args=SimpleNamespace(input=record['record_uid']+'.json', output='', format='json', n_workers=1,
        library=str(library), predict_library=str(library), chain_mode='auto', include_labeled=True,
        precursor_wide_tol_ppm=10., polarity=None, ignore_input_polarity=False, debug=False,
        class_key=None, max_per_class=30, max_per_class_subclass_adduct=2)
    baseline=identify_record(copy.deepcopy(payload), args, db, ranges)
    args.rerank_checkpoint=str(checkpoint);args.rerank_device='cpu'
    fused=identify_record(copy.deepcopy(payload), args, db, ranges)
    integration_prediction=fused.pop('rerank')
    assert fused==baseline, 'Rerank integration changed the original baseline output'
    assert integration_prediction['status']==prediction['status']
    assert integration_prediction['reranked_candidates']==prediction['reranked_candidates']
    args.rerank_checkpoint=str(directory/'missing_checkpoint.pt')
    fallback=identify_record(copy.deepcopy(payload), args, db, ranges)
    assert fallback.pop('rerank')['status']=='baseline_fallback'
    assert fallback==baseline

    # Completed-run resume validates settings/provenance without changing weights.
    saved=torch.load(checkpoint.parent/'last.pt', map_location='cpu', weights_only=True)
    run=saved['run_config']; before=file_sha256(checkpoint)
    restored=train(directory, seed=run['seed'],epochs=run['epochs'],batch_size=run['batch_size'],
        device=run['device'],molecular=run['molecular_supervision'],variant=run['variant'],
        run_name=checkpoint.parent.name,resume=True)
    assert file_sha256(restored)==before
    report=evaluate(directory, checkpoint)
    assert report['metrics']['records']==manifest['counts']['val_model_selection']
    result=dict(status='PASS',study=str(directory),checkpoint_sha256=before,
        source_label_records=report['metrics']['records'],checkpoint_reload=True,completed_resume=True,
        engine_baseline_preserved=True,engine_matches_sdk=True,explicit_fallback=True,
        scope='development integration; not efficacy or independent structure confirmation')
    write_json(directory/'integration_verification.json', result)
    print(json.dumps(result, indent=2))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--study', required=True); p.add_argument('--checkpoint', required=True)
    args=p.parse_args();verify(args.study,args.checkpoint)
