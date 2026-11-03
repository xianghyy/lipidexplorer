"""Physical/evidence regressions for library completion and MS2 scoring."""
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import sys
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.model import AdductIon,ProductIon,LipidIonCondition
from LipidExplorer.formula import ion_mz_from_neutral_mass,parse_formula
from LipidExplorer.ms2_match import (score_rule_by_ms2,ms2_structural_resolution,
    _theoretical_mz_from_product_ion,ExprContext)
from LipidExplorer.predict_schema import Ms2Peak
from LipidExplorer.precursor_candidate import _get_rule_prep,_candidate_from_selection
from LipidExplorer import batch_ms2

F=ROOT/'LipidExplorer/docs/validation/library_completion_20261001'


def test_identical_peak_assignment_does_not_reuse_precursor_as_fragment():
    p=ProductIon('marker','C0',2,-1,'$FM{C3 H5 O2}')
    r=LipidIonCondition('example','example','example',0,0,'example','example',product_ions=(p,))
    ad=AdductIon('-H','',-1,'H-1')
    mz=ion_mz_from_neutral_mass(parse_formula('C3 H5 O2').exact_mass(),-1)
    peaks=(Ms2Peak(mz,100.),);cache={}
    for smiles,expected in [('CCC(=O)O',False),('CCCC(=O)O',True),('CCC(=O)O',False)]:
        s=score_rule_by_ms2(r,peaks,8.,0.,ad,candidate_smiles=smiles,aggregation_cache=cache)
        assert s.matched_ions==1
        assert (s.id_score>0)==expected


def test_batch_cache_distinguishes_precursor_and_fragment(monkeypatch):
    db=load_database_condition(str(F/'libraryadd.completed.xml'));r=db.lipid_ion_conditions[0]
    prep=_get_rule_prep(db,r);ad=db.adduct_ions['-H'];samples=[]
    for key in ['18:0','20:0']:
        selected={'R1':next(i for i,o in enumerate(prep.options['R1']) if o.sub_key==key and not o.modification_keys)}
        samples.append(_candidate_from_selection(rule=r,prep=prep,selected=selected,adduct=ad,
            adduct_mass=parse_formula(ad.formula).exact_mass(),include_formula=True))
    # This API also accepts materialized external candidates without a prep
    # object. Their proof bounds must use the actual supplied collection.
    fields=('smiles','precursor_mz','variables_smiles','variables_formula','variables_mass',
            'variables_sub_key','candidate_sum_c','candidate_sum_u','isotope_labels')
    samples=[SimpleNamespace(**{name:getattr(c,name,None) for name in fields}) for c in samples]
    p=ProductIon('marker','C0',2,-1,'$FM{C18 H35 O2}')
    r=replace(r,product_ions=(p,),substituent_targets=tuple(replace(t,modifications=()) for t in r.substituent_targets))
    peak=(Ms2Peak(samples[0].precursor_mz,100.),)
    monkeypatch.setattr(batch_ms2,'_MIN_CANDIDATE_TARGETS',1)
    candidates=[samples[i%2] for i in range(128)]
    result=batch_ms2.score_rule_candidates_by_ms2(r,candidates=candidates,ms2_peaks=peak,
        product_tol_ppm=8.,product_threshold=0.,adduct_ion=ad)
    assert result is not None
    assert all((s.id_score>0)==bool(i%2) for i,s in enumerate(result))


@pytest.mark.parametrize('adduct', ['-H','+HCOO','+CH3COO','-2H'])
def test_singly_charged_fatty_acid_does_not_inherit_precursor_adduct(adduct):
    # Hex2Cer acyl fragment: 16:0 carboxylate remains 255.232953 in all
    # supported anion paths; an intact anion adduct is a different species.
    db=load_database_condition(str(F/'libraryadd.completed.xml'));r=db.lipid_ion_conditions[77]
    p=next(p for p in r.product_ions if p.product_key=='R2-H')
    ctx=ExprContext(adduct_ion=db.adduct_ions[adduct],variables_smiles={'R2':'C(=O)'+'C'*15})
    assert _theoretical_mz_from_product_ion(p,ctx)==pytest.approx([255.2329538],abs=1e-6)


@pytest.mark.parametrize('rule_number',[291,308,313,332])
def test_charged_phosphocholine_mass(rule_number):
    db=load_database_condition(str(F/'libraryadd.completed.xml'));r=db.lipid_ion_conditions[rule_number-1]
    p=next(p for p in r.product_ions if p.product_key=='(P-Cho)+H')
    assert _theoretical_mz_from_product_ion(p,ExprContext(adduct_ion=db.adduct_ions['+H']))==pytest.approx([184.0733214],abs=1e-6)


def test_headgroup_does_not_claim_chain_resolution():
    db=load_database_condition(str(F/'libraryadd.completed.xml'));r=db.lipid_ion_conditions[84]
    p=next(p for p in r.product_ions if '(P-Cho)+H' in p.product_key)
    m=SimpleNamespace(product_key=p.product_key,observed_mz=184.0733214)
    d=ms2_structural_resolution(r,[m],760.585,8.)
    assert d['annotation_level']=='species' and not d['candidate_chains_fully_supported']
    assert not d['sn_positions_verified'] and d['isomer_resolution']=='not_established'


def test_completion_adds_no_required_evidence_or_adduct_gate():
    from lxml import etree as E
    before=E.parse(str(F/'libraryadd.before.xml')).findall('.//lipidIonCondition')
    after=E.parse(str(F/'libraryadd.completed.xml')).findall('.//lipidIonCondition')
    assert len(before)==len(after)==533
    for a,b in zip(before,after):
        assert E.tostring(a.find('adductIonCondition'))==E.tostring(b.find('adductIonCondition'))
        assert [E.tostring(n) for n in a.findall('evidenceCondition')]==[E.tostring(n) for n in b.findall('evidenceCondition')]


@pytest.mark.parametrize('rule_number',range(185,192))
def test_isolated_sodium_precursor_does_not_generate_extra_hydrogen(rule_number):
    sys.path.insert(0,str(ROOT/'scripts'))
    from audit_library_coverage import Observer,representative
    db=load_database_condition(str(F/'libraryadd.completed.xml'))
    rule=db.lipid_ion_conditions[rule_number-1]
    prep=_get_rule_prep(db,rule);selection=representative(rule,prep,0)
    # Both precursor forms remain legal. The protonated intact molecule is
    # supported only by the precursor form that contains that extra H atom.
    for key in ['+H','+Na']:
        ad=db.adduct_ions[key]
        candidate=_candidate_from_selection(rule=rule,prep=prep,selected=selection,adduct=ad,
            adduct_mass=parse_formula(ad.formula).exact_mass(),include_formula=True)
        assert candidate is not None
        observer=Observer()
        score_rule_by_ms2(rule,(),8.,0.,ad,variables_smiles=candidate.variables_smiles,
            variables=candidate.variables_formula,variables_mass=candidate.variables_mass,
            variables_sub_key=candidate.variables_sub_key,candidate_smiles=candidate.smiles,
            evidence_observer=observer)
        assert ('M+H' in {t['product_key'] for t in observer.targets})==(key=='+H')
