"""Regression tests for scientific correctness of evidence and ranking."""
import copy
from dataclasses import replace
import json
from pathlib import Path
import pytest
import torch

from graph.rerank.chain_chemistry import parse_chain_string, extract_chain_features
from graph.rerank.config import RerankConfig, BudgetConfig
from graph.rerank.dataset import EvidenceDataset, collate_evidence_batch
from graph.rerank.evidence import EvidenceSnapshot, SpectrumRecord, PeakRecord, CandidateRecord, CandidateSummary, FragmentRecord, build_peak_uid
from graph.rerank.fragment_chemistry import extract_fragment_chemistry_vector
from graph.rerank.graph import build_candidate_local_graph
from graph.rerank.infer import RerankInferenceEngine
from graph.rerank.labels import ReferenceLabel, chains_from_annotation
from graph.rerank.loss import ListwiseRankingLoss
from graph.rerank.model import CandidateRelationReranker
from graph.rerank.pool_and_fuse import CSAPoolingDispatcher
from graph.rerank.provenance import validate_evidence_contract
from graph.rerank.ranking import ranking_metrics, ranked_indices
from graph.rerank.train import compute_batch_loss, save_checkpoint, load_checkpoint


@pytest.fixture(autouse=True)
def small_threads():
    torch.set_num_threads(1)


@pytest.fixture
def snapshot():
    uid='reference_spec'
    peak=PeakRecord(build_peak_uid(uid,0),0,100.123456789,100.)
    spec=SpectrumRecord(uid,'source',0,500.123456789,1,10.,[peak])
    candidates=[]
    for i,chain in enumerate(['16:0','18:0']):
        c=f'cand{i}'
        frag=FragmentRecord('frag'+c,c,0,0,'',peak.mz,1,'${R1}','R1+H','generated',peak.peak_uid,0.,None,'none',('R1',),(),(),
                            semantics={'schema':'fragment_semantics/1','features':[1.,0.,0.,0.,0.,0.,1/3,0.,1.,0.,0.,0.]})
        candidates.append(CandidateRecord(c,'rule',('PC','diacyl','+H'),'unspecified',(),(),False,.5-i*.1,i,[frag],{'R1':chain}))
    inv=[CandidateSummary(c.candidate_uid,c.csa_key,c.baseline_final_score,c.baseline_order) for c in candidates]
    return EvidenceSnapshot('1.1.0','frozen_library','frozen_engine',{'input_sha256':'input'},spec,inv,candidates)


def pool(scores,valid=None,mode='hardmax',mapping=None):
    scores=torch.tensor(scores,dtype=torch.float32)
    return CSAPoolingDispatcher()(s_C=scores,b_bar_C=scores,r_C=torch.zeros_like(scores),q_C=torch.zeros_like(scores),
                                  graph_to_csa=torch.tensor(mapping or [0]*len(scores)),num_csas=max(mapping or [0])+1,
                                  candidate_uids=[str(i) for i in range(len(scores))],mode=mode,
                                  graph_neural_valid=torch.tensor(valid) if valid is not None else None)


def test_zero_residual_preserves_baseline_during_training_and_inference():
    a=pool([.9,.1,.85],mode='baseline_relative_logmeanexp',mapping=[0,0,1])[0]
    b=pool([.9,.1,.85],mapping=[0,0,1])[0]
    assert torch.allclose(a,b,atol=1e-7)
    assert a.argmax()==0


def test_invalid_best_candidate_keeps_its_baseline():
    result=pool([.9,.6],valid=[False,True])
    assert result[0].item()==pytest.approx(.9)
    assert result[5]==['0']


def test_all_invalid_does_not_assume_sorted_input():
    assert pool([.3,.9],valid=[False,False])[0].item()==pytest.approx(.9)


def test_unmaterialized_candidate_retains_baseline(snapshot):
    snapshot.candidate_inventory.append(CandidateSummary('missing',('PE','diacyl','+H'),.9,2))
    selected=EvidenceDataset([snapshot])[0][1]
    missing=next(c for c in selected if c.candidate_uid=='missing')
    assert missing.fragments==[]
    result=RerankInferenceEngine(CandidateRelationReranker()).rerank_snapshot(snapshot)
    assert result['reranked_csa_order'][0]['csa_key'][0]=='PE'


def test_empty_and_mixed_inference_preserves_cardinality(snapshot):
    empty=copy.deepcopy(snapshot);empty.candidate_inventory=[];empty.materialized_candidates=[]
    result=RerankInferenceEngine(CandidateRelationReranker()).batch_rerank([empty,snapshot,empty])
    assert [r['status'] for r in result]==['no_candidates','scored','no_candidates']
    assert len(result)==3


def test_corrupt_file_never_substitutes_another_reference(snapshot,tmp_path):
    bad=tmp_path/'bad.json';bad.write_text('{')
    ds=EvidenceDataset([bad,snapshot])
    with pytest.raises(ValueError,match='no sample substitution'):ds[0]


def test_frozen_semantics_do_not_depend_on_working_directory(snapshot,tmp_path,monkeypatch):
    fragment=snapshot.materialized_candidates[0].fragments[0]
    before=extract_fragment_chemistry_vector(fragment)
    (tmp_path/'libraryadd.xml').write_text('<unrelated/>');monkeypatch.chdir(tmp_path)
    assert extract_fragment_chemistry_vector(fragment)==before


def test_legacy_semantics_does_not_load_live_xml(snapshot,tmp_path,monkeypatch):
    fragment=replace(snapshot.materialized_candidates[0].fragments[0],semantics={})
    before=extract_fragment_chemistry_vector(fragment)
    (tmp_path/'libraryadd.xml').write_text('<broken>');monkeypatch.chdir(tmp_path)
    assert extract_fragment_chemistry_vector(fragment)==before
    assert before[-1]==1.0


def test_mass_precision_survives_collation(snapshot):
    b=collate_evidence_batch([EvidenceDataset([snapshot])[0]])
    assert b.peak_mz.dtype==b.precursor_mz.dtype==torch.float64
    assert b.peak_mz[0,0].item()==snapshot.spectrum.peaks[0].mz


def test_nonphysical_fragment_is_not_matching_evidence(snapshot):
    candidate=copy.deepcopy(snapshot.materialized_candidates[0])
    candidate.fragments[0].theoretical_mz=-20
    g=build_candidate_local_graph(candidate,snapshot)
    assert g.num_fragments==g.num_peaks==0
    assert not g.neural_valid


def test_chain_hydroxyl_and_ether_identity_are_preserved():
    assert extract_chain_features('d18:1')!=extract_chain_features('t18:1')
    assert extract_chain_features('m18:1')!=extract_chain_features('d18:1')
    assert parse_chain_string('16:0e')['is_ether_alkyl']==1
    assert parse_chain_string('16:0p')['is_ether_alkenyl']==1
    assert parse_chain_string('unresolved_name')['carbon']==0
    assert parse_chain_string('unresolved_name')['parse_valid']==0


def test_only_supported_molecular_annotation_is_decomposed():
    assert chains_from_annotation('PC(16:0_18:1)')==('16:0','18:1')
    assert chains_from_annotation('PC 34:1')==()
    assert chains_from_annotation('PC(unresolved_18:1)')==()


def test_molecular_supervision_can_train_one_csa(snapshot):
    label=ReferenceLabel(('PC','diacyl','+H'),('18:0',),'source_molecular_annotation','reference_library')
    ds=EvidenceDataset([snapshot],labels={snapshot.spectrum.spectrum_uid:label})
    batch=collate_evidence_batch([ds[0]])
    assert batch.is_valid_for_loss==[False]
    assert batch.molecular_target_indices_per_spectrum==[[1]]
    model=CandidateRelationReranker()
    _,loss=compute_batch_loss(model,batch,ListwiseRankingLoss(),torch.device('cpu'))
    assert loss.num_molecular_spectra==1
    assert torch.isfinite(loss.loss)
    loss.loss.backward()
    assert model.candidate_head.mlp2[3].weight.grad.abs().sum()>0


def test_strict_top1_and_tie_set_are_separate():
    r=ranking_metrics(['wrong','truth'],[0.,0.],['truth'])
    assert r['top1']==0 and r['top_score_set_hit']==1
    assert r['top_score_set_size']==2
    assert r['tie_expected_mrr']==pytest.approx(.75)
    assert ranked_indices([0.,0.],identities=['a','b'])==[0,1]


def test_checkpoint_roundtrip_preserves_model_contract(tmp_path,snapshot):
    cfg=RerankConfig();model=CandidateRelationReranker(cfg)
    model.provenance={'library_sha256':'frozen_library','engine_sha256':'frozen_engine'}
    path=tmp_path/'model.pt';opt=torch.optim.AdamW(model.parameters())
    save_checkpoint(model,opt,cfg,2,.5,path)
    loaded,config,epoch,_=load_checkpoint(path)
    assert epoch==2 and config.architecture_version=='rerank_v4'
    assert loaded.provenance==model.provenance
    RerankInferenceEngine(loaded,config).rerank_snapshot(snapshot)
    snapshot.library_sha256='another_library'
    with pytest.raises(ValueError,match='fingerprint mismatch'):
        RerankInferenceEngine(loaded,config).rerank_snapshot(snapshot)


def test_formal_contract_rejects_legacy_evidence(snapshot):
    snapshot.schema_version='1.0.0'
    with pytest.raises(ValueError,match='Legacy evidence'):validate_evidence_contract(snapshot)


@pytest.mark.parametrize('variant',['full','typed_pool','spectrum_candidate','no_parent','no_chain','no_unexplained','no_chemistry','shuffled_parent'])
def test_architecture_variants_preserve_finite_baseline_and_train(snapshot,variant):
    cfg=RerankConfig();cfg.gnn.variant=variant
    cfg.candidate_vocabulary={'class':['PC'],'subclass':['diacyl'],'adduct':['+H']}
    label=ReferenceLabel(('PC','diacyl','+H'),('18:0',),'source_molecular_annotation','source')
    batch=collate_evidence_batch([EvidenceDataset([snapshot],labels={snapshot.spectrum.spectrum_uid:label})[0]])
    model=CandidateRelationReranker(cfg)
    out,loss=compute_batch_loss(model,batch,ListwiseRankingLoss(),torch.device('cpu'))
    assert torch.isfinite(out.s_C).all() and loss.num_molecular_spectra==1
    assert torch.allclose(out.s_C,out.s_C.new_tensor([.5,.4]),atol=1e-7)
    loss.loss.backward()
    assert model.candidate_head.mlp2[3].weight.grad.abs().sum()>0


def test_candidate_conditioning_can_distinguish_same_graph_different_class(snapshot):
    snapshot.materialized_candidates[1].chain_bindings={'R1':'16:0'}
    snapshot.materialized_candidates[1].csa_key=('PE','diacyl','+H')
    snapshot.candidate_inventory[1].csa_key=('PE','diacyl','+H')
    cfg=RerankConfig();cfg.candidate_vocabulary={'class':['PC','PE'],'subclass':['diacyl'],'adduct':['+H']}
    model=CandidateRelationReranker(cfg).eval()
    observed=[]
    handle=model.candidate_head.register_forward_pre_hook(lambda module,args,kwargs:observed.append(kwargs['h_cand_f'].detach()),with_kwargs=True)
    RerankInferenceEngine(model,cfg).rerank_snapshot(snapshot)
    handle.remove()
    assert not torch.allclose(observed[0][0],observed[0][1])


def test_evidence_ledger_detects_tampering(snapshot,tmp_path):
    from graph.rerank.provenance import file_sha256
    snapshot.spectrum.metadata['record_uid']='record'
    path=tmp_path/'record.evidence.json';snapshot.save_json(path)
    ds=EvidenceDataset([path],expected_evidence_hashes={'record':file_sha256(path)})
    path.write_text(path.read_text()+' ')
    with pytest.raises(ValueError,match='changed'):ds[0]


def test_missing_positive_signal_retains_baseline(snapshot):
    snapshot.spectrum.peaks[0].intensity=0
    cfg=RerankConfig();cfg.candidate_vocabulary={'class':['PC'],'subclass':['diacyl'],'adduct':['+H']}
    result=RerankInferenceEngine(CandidateRelationReranker(cfg),cfg).rerank_snapshot(snapshot)
    assert all(not c['neural_valid'] for c in result['reranked_candidates'])
    assert all(c['residual']==0 for c in result['reranked_candidates'])


def test_no_negative_candidates_do_not_count_as_supervised_updates():
    loss=ListwiseRankingLoss()(torch.tensor([.5,.4]),torch.zeros(2),[0,1])
    assert not loss.is_valid


def test_paired_bootstrap_rejects_duplicate_members():
    from graph.training.research import paired_bootstrap
    row={'record_uid':'a','leakage_group_id':'g','model':{'top1':1,'mrr':1},'baseline':{'top1':0,'mrr':.5}}
    with pytest.raises(ValueError,match='Duplicate'):paired_bootstrap([row,row],resamples=10)


@pytest.mark.parametrize('variant',['full','no_parent','no_chain','shuffled_parent'])
def test_relation_controls_stay_within_candidate(snapshot,variant):
    for candidate in snapshot.materialized_candidates:
        root=candidate.fragments[0]
        root.theoretical_mz=200.
        middle=replace(root,fragment_uid=root.fragment_uid+'middle',theoretical_mz=150.,
                       resolved_parent_fragment_uid=root.fragment_uid,parent_resolution_status='resolved')
        child=replace(root,fragment_uid=root.fragment_uid+'child',theoretical_mz=100.,
                      resolved_parent_fragment_uid=middle.fragment_uid,parent_resolution_status='resolved')
        candidate.fragments=[root,middle,child]
    cfg=RerankConfig();cfg.gnn.variant=variant
    batch=collate_evidence_batch([EvidenceDataset([snapshot])[0]])
    model=CandidateRelationReranker(cfg).eval()
    observed=[]
    hook=model.relation_gnn.register_forward_pre_hook(lambda m,a,k:observed.append(k),with_kwargs=True)
    RerankInferenceEngine(model,cfg).rerank_snapshot(snapshot)
    hook.remove()
    data=observed[0];groups=batch.graph_batch.node_graph_index
    assert torch.equal(groups[data['edge_src']],groups[data['edge_dst']])
    if variant=='no_parent':assert not torch.isin(data['edge_type'],torch.tensor([2,3])).any()
    if variant=='no_chain':assert not torch.isin(data['edge_type'],torch.tensor([4,5])).any()
    if variant=='shuffled_parent':
        original=batch.graph_batch.edge_dst[batch.graph_batch.edge_type==2]
        changed=data['edge_dst'][data['edge_type']==2]
        assert not torch.equal(original,changed)
        for g in range(2):
            assert sorted(changed[g*2:g*2+2].tolist())==sorted(original[g*2:g*2+2].tolist())


def test_matched_only_scope_removes_unobserved_fragment(snapshot):
    candidate=snapshot.materialized_candidates[0]
    candidate.fragments.append(replace(candidate.fragments[0],fragment_uid='unobserved',matched_peak_uid=None,signed_ppm=None))
    full=build_candidate_local_graph(candidate,snapshot,fragment_scope='all_generated')
    matched=build_candidate_local_graph(candidate,snapshot,fragment_scope='matched_only')
    assert full.num_fragments==2 and matched.num_fragments==1


def test_zero_residual_preserves_sub_float32_baseline_order(snapshot):
    snapshot.materialized_candidates[0].baseline_final_score=.500000001
    snapshot.materialized_candidates[1].baseline_final_score=.500000002
    for i,c in enumerate(snapshot.materialized_candidates):
        snapshot.candidate_inventory[i].baseline_final_score=c.baseline_final_score
    batch=collate_evidence_batch([EvidenceDataset([snapshot])[0]])
    assert batch.cand_baseline_scores.dtype==torch.float64
    result=RerankInferenceEngine(CandidateRelationReranker()).rerank_snapshot(snapshot)
    assert result['reranked_candidates'][0]['candidate_uid']=='cand1'
