"""Regressions for elemental provenance, member filters and intrinsic cations."""
from argparse import Namespace
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import sys
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.formula import Formula,parse_formula,ion_mz_from_neutral_mass
from LipidExplorer.model import AdductIon,ProductIon,LipidIonCondition,SubstituentTarget
from LipidExplorer.loader import load_database_condition
from LipidExplorer.ms2_match import (ExprContext,_theoretical_mz_from_product_ion,
    score_rule_by_ms2,ms2_evidence_scope,_precursor_source_atoms)
from LipidExplorer.batch_ms2 import _compile_plans,_BatchFallback
from LipidExplorer.precursor_candidate import _get_rule_prep,_candidate_from_selection,build_rule_mz_ranges
from LipidExplorer.prediction import identify_record
from LipidExplorer.predict_schema import Ms2Peak
from LipidExplorer.smiles_formula import smiles_to_formula

STAGED=ROOT/'LipidExplorer/docs/validation/library_repair_round2_20261001/libraryadd.repaired.xml'


def product(expression,charge=-1,**kwargs):
    return ProductIon(product_key='diagnostic',category='C0',level=2,charge=charge,expression=expression,**kwargs)


def rule(products):
    return LipidIonCondition('example','example','example',0,1,'example','example',base_structure='${R1}',
        substituent_targets=(SubstituentTarget('R1','example','l'),),product_ions=tuple(products))


@pytest.mark.parametrize('formula,source',[('C19 H29 O3',{'C':18,'O':5}),
    ('C10 H12 N2 O5 S1',{'C':25,'N':1,'O':5,'S':1}),
    ('C11 H18 N1 O9',{'C':26,'N':1,'O':6}),('C1 H1 D5',{'C':1,'D':4})])
def test_no_fixed_fragment_with_unavailable_source_atoms(formula,source):
    p=product('$FM{'+formula+'}')
    assert _theoretical_mz_from_product_ion(p,ExprContext(source_atoms=source))==[]
    assert _theoretical_mz_from_product_ion(p,ExprContext(source_atoms=dict(parse_formula(formula).atoms)))


@pytest.mark.parametrize('reverse',[False,True])
def test_theoretical_cache_tracks_full_precursor_composition(reverse):
    p=product('$FM{C19 H29 O3}');r=rule([p]);ad=AdductIon('-H','',-1,'H-1');cache={}
    cases=[('C'*17+'C(=O)O',False),('C'*19+'C(=O)O',False),('C'*18+'C(O)C(=O)O',True)]
    if reverse:cases.reverse()
    for smiles,expected in cases:
        s=score_rule_by_ms2(r,(),8.,0.,ad,candidate_smiles=smiles,theoretical_mz_cache=cache)
        assert bool(s.total_theoretical_ions)==expected


@pytest.mark.parametrize('reverse',[False,True])
def test_member_filter_is_not_reused_for_an_isomer(reverse):
    p=product('$FM{C7 H9 O3}',sub_key_filter='Resolvin_D2-d5@R1')
    r=rule([p]);ad=AdductIon('-H','',-1,'H-1');cache={}
    cases=[('Resolvin_D1-d5',False),('Resolvin_D2-d5',True)]
    if reverse:cases.reverse()
    for key,expected in cases:
        s=score_rule_by_ms2(r,(),8.,0.,ad,variables_sub_key={'R1':key},
            candidate_smiles='C'*17+'C(O)C(O)C(=O)O',theoretical_mz_cache=cache)
        assert bool(s.total_theoretical_ions)==expected


def candidate(smiles):
    return SimpleNamespace(smiles=smiles,variables_smiles={'R1':smiles},variables_formula={},
        variables_mass={'R1':smiles_to_formula(smiles).to_formula().exact_mass()},variables_sub_key={'R1':smiles})


def test_batch_checks_all_members_instead_of_reference_only():
    first=candidate('NCC(=O)NC(=O)N');second=candidate('NCCC')
    r=rule([product('$FM{N3 H5}',charge=1)])
    with pytest.raises(_BatchFallback,match='element applicability'):
        _compile_plans(r,AdductIon('+H','',1,'H1'),first,[first,second])


def test_valid_uniform_batch_plan_is_retained():
    first=candidate('CCCCCCCCCC(=O)O');second=candidate('CCCCCCCCCCCC(=O)O')
    r=rule([product('$FM{C3 H5 O2}')]);ad=AdductIon('-H','',-1,'H-1')
    plans,_=_compile_plans(r,ad,first,[first,second])
    assert len(plans)==1


@pytest.mark.parametrize('keys,masses,expected',[
    ([],[],'no_ms2_match'),(['M+H'],[501.],'precursor_only'),
    (['M+Na','M+H'],[522.,500.],'precursor_only'),
    (['M+H-H2O'],[500.],'precursor_only'),
    (['M+H-H2O'],[482.],'fragment_supported'),
    (['headgroup'],[198.],'fragment_supported')])
def test_precursor_only_is_not_ms2_confirmation(keys,masses,expected):
    matched=[SimpleNamespace(product_key=k,observed_mz=m) for k,m in zip(keys,masses)]
    assert ms2_evidence_scope(matched,500.,8.)==expected


@pytest.fixture(scope='module')
def db():
    return load_database_condition(str(STAGED))


def materialize(db,n,keys,adduct):
    r=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,r);ad=db.adduct_ions[adduct]
    selected={site:next(i for i,o in enumerate(prep.options[site]) if o.sub_key==key and not o.modification_keys)
        for site,key in keys.items()}
    return _candidate_from_selection(rule=r,prep=prep,selected=selected,adduct=ad,
        adduct_mass=parse_formula(ad.formula).exact_mass(),include_formula=True)


def test_mepc_actual_api_uses_bare_cation_without_a_diagnostic_gate(db):
    c=materialize(db,224,{'R1':'16:0','R2':'18:1'},'+M');assert c
    assert c.precursor_mz==pytest.approx(774.60073173,abs=2e-6)
    args=Namespace(class_key='MePC',n_workers=1,chain_mode='auto',include_labeled=False,
        precursor_wide_tol_ppm=10.,polarity=None,ignore_input_polarity=False,debug=False,
        max_per_class=30,max_per_class_subclass_adduct=2,evidence_file=None,evidence_dir=None)
    ranges=build_rule_mz_ranges(db)
    head=ion_mz_from_neutral_mass(parse_formula('C6 H17 N1 O4 P1').exact_mass(),1)
    payload=dict(precursor_mz=c.precursor_mz,polarity='positive',precursor_tol_ppm=8.,product_tol_ppm=8.,
        product_threshold=0.,top_n=10,ms2=[dict(mz=head,intensity=100.)])
    result=identify_record(payload,args,db,ranges)
    assert result['results'] and result['results'][0]['adduct']=='+M'
    assert result['results'][0]['details']['evidence_scope']=='fragment_supported'
    wrong=dict(payload,precursor_mz=c.precursor_mz+parse_formula('H1').exact_mass())
    assert not identify_record(wrong,args,db,ranges)['results']
    precursor_only=dict(payload,ms2=[dict(mz=c.precursor_mz,intensity=100.)])
    weak=identify_record(precursor_only,args,db,ranges)['results']
    assert weak and all(r['grade']=='D' and r['details']['evidence_scope']=='precursor_only' for r in weak)
    assert not db.lipid_ion_conditions[223].evidence_conditions


def test_all_three_tg_glycerol_fragments_retain_d5(db):
    c=materialize(db,33,{'R1':'16:0','R2':'18:0','R3':'18:1'},'+NH4');assert c
    r=db.lipid_ion_conditions[32];ad=db.adduct_ions['+NH4']
    p=next(p for p in r.product_ions if p.product_key=='NL[NH3]')
    ctx=ExprContext(adduct_ion=ad,variables_smiles=c.variables_smiles,source_atoms=_precursor_source_atoms(c.smiles,ad))
    assert _theoretical_mz_from_product_ion(p,ctx)==pytest.approx([c.precursor_mz-parse_formula('N1 H3').exact_mass()])
    for key in ('M-OH_lv3__variant_3','M-OH_lv3__variant_6'):
        p=next(p for p in r.product_ions if p.product_key==key)
        assert 'D)(D)' in p.expression and _theoretical_mz_from_product_ion(p,ctx)


def test_mepc_fatty_acid_losses_use_own_skeleton(db):
    c=materialize(db,224,{'R1':'16:0','R2':'18:1'},'+M');r=db.lipid_ion_conditions[223]
    ctx=ExprContext(adduct_ion=db.adduct_ions['+M'],variables_smiles=c.variables_smiles)
    for site in ('R1','R2'):
        p=next(p for p in r.product_ions if p.product_key=='M+-'+site+'OH')
        expected=c.precursor_mz-smiles_to_formula(c.variables_smiles[site]+'O' if site=='R1' else 'O'+c.variables_smiles[site]).to_formula().exact_mass()
        assert _theoretical_mz_from_product_ion(p,ctx)==pytest.approx([expected],abs=1e-7)


def test_sulfonolipid_and_oxidized_member_do_not_collide_with_seminolipid(db):
    assert [r.subclass_key for r in db.lipid_ion_conditions if r.class_key=='SL']==['Seminolipid']
    sulfur=[r for r in db.lipid_ion_conditions if r.class_key=='Sulfonolipid']
    assert {r.subclass_key for r in sulfur}=={'Sulfonolipid','Oxidized sulfonolipid'}
    assert {r.group for r in sulfur}=={'Sphingolipids'}
