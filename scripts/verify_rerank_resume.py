"""Verify interrupted training replay against an uninterrupted CPU reference."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import torch
from graph.training import research


def verify(study, reference_checkpoint):
    torch.set_num_threads(1)
    directory,manifest=research.load_study(study)
    if not manifest['development_subset']:raise ValueError('Resume verification must use a development subset')
    saved=torch.load(Path(reference_checkpoint).parent/'last.pt',map_location='cpu',weights_only=True)
    run=saved['run_config']
    if run['epochs']<2 or saved.get('init_encoder_sha256') or run['device']!='cpu':
        raise ValueError('Use a scratch CPU reference with at least two epochs')
    original=research.evaluate_model;calls=0
    def interrupted(*args,**kwargs):
        nonlocal calls
        calls+=1
        if calls==2:raise InterruptedError('Controlled interruption after unsaved epoch updates')
        return original(*args,**kwargs)
    settings=dict(seed=run['seed'],epochs=run['epochs'],batch_size=run['batch_size'],device='cpu',
                  molecular=run['molecular_supervision'],variant=run['variant'],run_name='controlled_resume_verification')
    research.evaluate_model=interrupted
    try:
        try:research.train(directory,**settings)
        except InterruptedError:pass
        else:raise AssertionError('Interruption was not exercised')
    finally:research.evaluate_model=original
    before=torch.load(directory/settings['run_name']/'last.pt',map_location='cpu',weights_only=True)
    assert before['epoch']==1
    research.train(directory,**settings,resume=True)
    after=torch.load(directory/settings['run_name']/'last.pt',map_location='cpu',weights_only=True)
    assert after['epoch']==run['epochs']
    differences=[key for key,value in saved['model_state'].items() if not torch.equal(value,after['model_state'][key])]
    if differences:raise AssertionError(f'Interrupted replay changed model tensors: {differences}')
    assert torch.equal(saved['rng_state']['torch'],after['rng_state']['torch'])
    result=dict(status='PASS',saved_epoch=1,resumed_epoch=after['epoch'],model_tensors_identical=True,
                torch_rng_identical=True,scope='CPU development verification')
    research.write_json(directory/'interrupted_resume_verification.json',result)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--study',required=True);p.add_argument('--reference-checkpoint',required=True)
    args=p.parse_args();verify(args.study,args.reference_checkpoint)
