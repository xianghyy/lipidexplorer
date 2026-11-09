#!/usr/bin/env python3
"""Independent isotope/formula counterexamples; no production modifications."""
from __future__ import annotations
import hashlib
import json
import sys

from pathlib import Path
ROOT=Path('/data1/xiahy/software')
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from lxml import etree as E
from rdkit import Chem
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep
from deep_theoretical_ms2_20261003 import (LIB,A,OUT,read,sha,save,formula,mz,combine,materialize,score_case,unique_peaks)

def main():
    digest=sha(LIB);db=load_database_condition(str(LIB))
    neutral_head=formula('C15H21O2')
    # Independent H->D substitution, rather than reading the product expression.
    labelled=combine((neutral_head,1),('H4',-1),('D4',1))
    rows=[];dataset=[]
    def record(n,keys,label,ions,basis,other_db=None):
        c=materialize(db,n,'-H',keys);peaks=unique_peaks([(c.precursor_mz,20.)]+[(mz(formula(f),-1),i) for f,i in ions])
        result,targets,accept=score_case(db,n,'-H',c,peaks)
        row=dict(rule_number=n,member=keys,label=label,basis=basis,formula=c.formula,
            independent_ions=[dict(formula=formula(f),mz=mz(formula(f),-1)) for f,i in ions],
            production_gate_passed=accept,production_matched_keys=sorted({x.product_key for x in result.matched}),
            production_mz_targets=[dict(key=t['product_key'],mz=t['theoretical_mz']) for t in targets],
            artificial=True,experimental_formation_proven=False)
        if other_db:
            cand=materialize(other_db,n,'-H',keys);ss,tt,passed=score_case(other_db,n,'-H',cand,peaks)
            row.update(alternative_gate_passed=passed,alternative_matched_keys=sorted({x.product_key for x in ss.matched}))
        rows.append(row)
        r=db.lipid_ion_conditions[n-1]
        dataset.append(dict(id=label,source='Synthetic isotope-assignment counterexample',reference_name=label,
            reference_url='',expected_classes=[r.class_key],expected_subclasses=[r.subclass_key],expected_adduct='-H',
            expected_member=keys,audit_rule_number=n,synthetic=True,chemical_formation_proven=False,
            payload=dict(precursor_mz=c.precursor_mz,polarity='negative',precursor_tol_ppm=8.,product_tol_ppm=8.,
                product_threshold=0.,top_n=10,ms2=peaks)))
    name=_get_rule_prep(db,db.lipid_ion_conditions[496]).options['R1'][0].sub_key
    record(497,{'R1':name},'PGJD4_RETAIN_D4',[('C15H17D4O2',1000.)],
        'C15H21O2 with exactly four H replaced by D gives 237.179810, consistent with the current formula. Formation not established.')
    record(497,{'R1':name},'PGJD4_UNLABELLED_NOMINAL',[('C15H21O2',1000.)],
        '233.154704 is the unlabelled elemental counterpart, not the mass of a four-D-retaining ion.')
    # The actual member is d11 at carbons 16..20, not a d8 isotopologue.
    member=_get_rule_prep(db,db.lipid_ion_conditions[505]).options['R1'][0].sub_key
    c=materialize(db,506,'-H',{'R1':member});mol=Chem.MolFromSmiles(c.smiles)
    acid_c=[a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol()=='C' and
        sum(b.GetSymbol()=='O' for b in a.GetNeighbors())==2]
    assert len(acid_c)==1
    # Number the unique C1..C20 path from the carboxyl carbon. Ignore epoxide O.
    carbon_adj={a.GetIdx():[b.GetIdx() for b in a.GetNeighbors() if b.GetSymbol()=='C']
                for a in mol.GetAtoms() if a.GetSymbol()=='C'}
    path=[];prev=None;cur=acid_c[0]
    while True:
        path.append(cur);following=[i for i in carbon_adj[cur] if i!=prev]
        if not following:break
        assert len(following)==1,(cur,following)
        prev,cur=cur,following[0]
    assert len(path)==20
    labelled_positions={i+1:sum(b.GetSymbol()=='H' and b.GetIsotope()==2 for b in mol.GetAtomWithIdx(idx).GetNeighbors())
                        for i,idx in enumerate(path)}
    labelled_positions={i:n for i,n in labelled_positions.items() if n}
    assert labelled_positions=={16:2,17:2,18:2,19:2,20:3}
    base=formula('C14H19O2');secondary=combine((base,1),('CO2',-1))
    assert secondary==formula('C13H19')
    # A separate hypothetical XML changes only the disputed assignment in 506.
    tree=E.parse(str(LIB));r=tree.getroot().findall('lipidIonCondition')
    prod=next(p for p in r[505].findall('.//productIon') if p.get('productKey')=='diag_175_depetre14')
    old=prod.text;prod.text='$FM{C13 H19}'
    alt=OUT/'libraryadd.hypothesis_506.xml';tree.write(str(alt),encoding='utf-8',xml_declaration=True)
    alt_db=load_database_condition(str(alt))
    record(506,{'R1':member},'EETD11_219_AND_CO2_LOSS',[('C14H19O2',800.),('C13H19',1000.)],
        'The 219.139053 carboxyl-side formula loses CO2 to 175.149224; tail D16..20 is excluded in this pathway.',alt_db)
    record(506,{'R1':member},'EETD11_CURRENT_167_ONLY',[('C11H19O',1000.)],
        '167.144139 is a distinct formula. This counterexample does not by itself prove it cannot form.',alt_db)
    record(506,{'R1':member},'EETD11_175_ONLY',[('C13H19',1000.)],
        'Isolate the proposed 175.149224 path from the already accepted 219 ion.',alt_db)
    raw=read(ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json')
    measured=[]
    for sid in [647,1163]:
        s=next(s for s in raw if s['id']==sid)
        for fm in ['C14H19O2','C13H19']:
            target=mz(formula(fm),-1)
            for p in s['spectra']:
                if abs(p['mz']-target)/target*1e6<=8:
                    measured.append(dict(spectrum_id=sid,reference_member=s['lm_name'],isotope='unlabelled',
                        theoretical_formula=formula(fm),theoretical_mz=target,observed_mz=p['mz'],
                        ppm_error=(p['mz']-target)/target*1e6,original_real_peak=True,
                        limitation='Supports native fragment; transfer to d11 relies on independently mapped label positions.'))
    questionable=[]
    for sid in [855,1059,1264,964,757,1168]:
        s=next(s for s in raw if s['id']==sid)
        cand=materialize(db,506 if 'EpETrE' in s['lm_name'] else 497,'-H',
            {'R1':member if 'EpETrE' in s['lm_name'] else name})
        parentpeaks=[p for p in s['spectra'] if abs(p['mz']-cand.precursor_mz)/cand.precursor_mz*1e6<=8]
        questionable.append(dict(spectrum_id=sid,member=s['lm_name'],instrument=s['instrument'],
            metadata_precursor=float(s['mz']),theoretical_precursor=cand.precursor_mz,
            observed_precursor_peak_found_at_8ppm=bool(parentpeaks),
            integer_mass_fraction=sum(float(p['mz']).is_integer() for p in s['spectra'])/len(s['spectra']),
            trusted_for_exact_assignment=(sid==1168),
            explanation='Check numeric peak accuracy, not just declared instrument; some peak tables are coarse/nominal. Absence is not disproof of fragmentation.'))
    save('isotope_assignment_counterexamples',rows)
    save('isotope_assignment_analysis',dict(rule_497=dict(independent_labelled_formula=labelled,
        labelled_mz=mz(labelled,-1),unlabelled_mz=mz(neutral_head,-1),
        judgement='Current formula has the correct mass for D4 retention; key233 alone cannot justify a formula change.'),
        rule_506=dict(member=member,labelled_carbon_positions=labelled_positions,
            current_disputed_expression=old,independent_219_formula=base,
            independent_CO2_loss_formula=secondary,independent_175_mz=mz(secondary,-1),
            judgement='Evidence favours C13H19 at175.149224 over current C11H19O at167.144139 for the named175 route; no dependable same-d11 HR peak table closes all mechanism questions.',
            primary_urls=['https://cdn.caymanchem.com/cdn/insert/10006410.pdf',
                'https://pmc.ncbi.nlm.nih.gov/articles/PMC3348553/',
                'https://sciex.jp/content/dam/SCIEX/pdf/tech-notes/cn/RUO-MKT-02-10602-ZH-A.pdf'],
            caution='The cited article calls219->175 a water loss; arithmetic shows44Da CO2, not18Da H2O. Do not copy that text literally.'),
        original_unlabelled_exact_observations=measured,source_accuracy_checks=questionable,
        production_sha256=digest,hypothesis_506_sha256=sha(alt),production_unchanged=sha(LIB)==digest))
    (OUT/'isotope_dataset').mkdir(exist_ok=True)
    (OUT/'isotope_dataset/experimental_dataset.json').write_text(json.dumps(dataset,ensure_ascii=False,indent=2))
    assert sha(LIB)==digest
    print(json.dumps(dict(counterexamples=len(rows),measured_support=len(measured),
        label_positions=labelled_positions,production_unchanged=True),ensure_ascii=False))

if __name__=='__main__':main()
