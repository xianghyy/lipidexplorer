#!/usr/bin/env python3
"""Verify the missing IPFA1/4 and /5 structures without changing rule fragments."""
import argparse
import copy
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from lxml import etree as E
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _selection_composition_allowed
from whole_rule_audit_20261003 import materialize, formula, canonical
from deep_theoretical_ms2_20261003 import mz, score_case
from audit_library_coverage import write_csv

OUT=ROOT/'LipidExplorer/docs/validation/remote_data_20261003'
P=OUT/'coq_repair'
LIB=ROOT/'libraryadd.xml'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def prepare_verify():
    changes=read(P/'changes.json');before=P/'libraryadd.before.xml';fixed=P/'libraryadd.repaired.xml'
    assert sha(before)==changes['before_sha256'] and sha(fixed)==changes['staged_sha256']
    a=E.parse(str(before));b=E.parse(str(fixed));ra=a.findall('.//lipidIonCondition');rb=b.findall('.//lipidIonCondition')
    assert len(ra)==len(rb)==533
    assert all(E.tostring(x)==E.tostring(y) for x,y in zip(ra,rb))
    # Replacing the one changed group restores the entire canonical document.
    ga=a.find('.//substituentGroup[@sgKey="IPFA1"]');gb=b.find('.//substituentGroup[@sgKey="IPFA1"]')
    gb.getparent().replace(gb,copy.deepcopy(ga));assert E.tostring(a)==E.tostring(b)
    db=load_database_condition(str(fixed));old=load_database_condition(str(before))
    source=read(OUT/'dataset/experimental_dataset.json');real=[s for s in source if s['expected_classes']==['CoQ']]
    samples=list(real);rows=[]
    graphs={4:r'CC1=C(C(=O)C(=C(C1=O)OC)OC)C/C=C(\C)/CC/C=C(\C)/CC/C=C(\C)/CCC=C(C)C',
            5:r'CC1=C(C(=O)C(=C(C1=O)OC)OC)C/C=C(\C)/CC/C=C(\C)/CC/C=C(\C)/CC/C=C(\C)/CCC=C(C)C'}
    for n in range(4,11):
        neutral={'C':9+5*n,'H':10+8*n,'O':4}
        for ak in ['+H','+NH4']:
            c=materialize(db,193,ak,{'R1':str(n)});prep=_get_rule_prep(db,db.lipid_ion_conditions[192])
            index=next(i for i,o in enumerate(prep.options['R1']) if o.sub_key==str(n))
            assert _selection_composition_allowed(db.lipid_ion_conditions[192],prep,{'R1':index})
            assert formula(c.formula)==neutral
            assert formula(rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(c.smiles)))==neutral
            independent_ion=dict(neutral)
            for e,v in formula(db.adduct_ions[ak].formula).items():independent_ion[e]=independent_ion.get(e,0)+v
            assert abs(c.precursor_mz-mz(independent_ion,1))<1e-7
            if n in graphs:assert canonical(c.smiles)==canonical(graphs[n])
            # Independent elemental targets used to test routing; abundance
            # and physical fragmentation of Q5 are not experimentally proven.
            peaks=[dict(mz=mz(formula(f),1),intensity=i) for f,i in [('C10H13O4',1000.),('C13H15O4',300.),('C8H13',200.),('C11H17',100.)]]
            if ak=='+NH4':peaks.append(dict(mz=mz({**neutral,'H':neutral['H']+1},1),intensity=150.))
            sc,targets,gate=score_case(db,193,ak,c,peaks)
            assert gate and sc.matched_ions>=4
            same=None
            max_delta=None
            if n>=6:
                oc=materialize(old,193,ak,{'R1':str(n)});os,ot,og=score_case(old,193,ak,oc,peaks)
                # Atom summation can differ at 1e-13 Da after rebuilding the
                # options list; compare chemical targets at 1e-8 Da.
                assert len(ot)==len(targets) and len(os.matched)==len(sc.matched)
                max_delta=max(abs(x['theoretical_mz']-y['theoretical_mz']) for x,y in zip(ot,targets))
                same=oc.formula==c.formula and oc.smiles==c.smiles and max_delta<1e-8 and all(
                    {k:v for k,v in x.items() if k not in {'theoretical_mz','signed_ppm'}}==
                    {k:v for k,v in y.items() if k not in {'theoretical_mz','signed_ppm'}} for x,y in zip(ot,targets)) and all(
                    x.product_key==y.product_key and abs(x.theoretical_mz-y.theoretical_mz)<1e-8 for x,y in zip(os.matched,sc.matched))
                assert same
            rows.append(dict(member=n,adduct=ak,formula=c.formula,precursor_mz=c.precursor_mz,
                formula_passed=True,primary_graph_passed=n in graphs,matched_ions=sc.matched_ions,
                existing_members_unchanged=same,max_existing_target_mass_delta=max_delta,physical_Q5_validation=False))
            samples.append(dict(id=f'SYN_COQ_{n}_{"H" if ak=="+H" else "NH4"}',source='Synthetic independent CoQ homolog arithmetic',
                reference_name=f'CoQ{n}',reference_url='',expected_classes=['CoQ'],expected_subclasses=['Coenzyme Q'],expected_adduct=ak,
                expected_member={'R1':str(n)},audit_rule_number=193,synthetic=True,chemical_formation_proven=False,
                payload=dict(precursor_mz=c.precursor_mz,polarity='positive',precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=20,ms2=peaks)))
    for s in samples:s['payload']['top_n']=20
    (P/'dataset').mkdir(exist_ok=True);(P/'dataset/experimental_dataset.json').write_text(json.dumps(samples,ensure_ascii=False,indent=2))
    (P/'numeric_checks.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2));write_csv(P/'numeric_checks.csv',rows)
    print(json.dumps(dict(real_records=len(real),synthetic_records=14,checks=len(rows),failures=0,
        changed_rule_product_nodes=0,new_evidence_conditions=0,existing_6_to_10_target_checks=10),ensure_ascii=False,indent=2))

def close_and_deploy():
    changes=read(P/'changes.json');baseline=read(OUT/'identification_summary.json')
    assert baseline['library_sha256']==changes['before_sha256']
    assert baseline['records']==read(OUT/'preparation.json')['selected']
    assert all(v['errors']==0 for v in baseline['groups'].values())
    data=read(P/'dataset/experimental_dataset.json');proof=[]
    for s in data:
        d=read(P/'staged/predictions'/(s['id']+'.json'));assert d['library_sha256']==changes['staged_sha256']
        exact=[r for r in d['prediction']['results'] if r['class_key']=='CoQ' and r['adduct']==s['expected_adduct']
            and r.get('details',{}).get('rule_local_index')==192 and r['class_keyID']==f"CoQ({s['expected_member']['R1']})"] if s.get('expected_member') else [
                r for r in d['prediction']['results'] if r['class_key']=='CoQ' and r['adduct']==s['expected_adduct']]
        assert exact,(s['id'],'Exact CoQ candidate absent')
        proof.append(dict(id=s['id'],synthetic=s.get('synthetic',False),candidate=exact[0]['class_keyID'],rank=exact[0]['rank'],
            evidence_scope=exact[0]['details']['evidence_scope'],matched=exact[0]['matched_ions']))
    assert sha(LIB)==changes['before_sha256'],'Production changed; do not overwrite external edits'
    raw=(P/'libraryadd.repaired.xml').read_bytes();assert hashlib.sha256(raw).hexdigest()==changes['staged_sha256']
    # Existing backup is byte-identical to the production version being replaced.
    assert (P/'libraryadd.before.xml').read_bytes()==LIB.read_bytes()
    tmp=LIB.with_name('.libraryadd.coq_20261003.tmp');tmp.write_bytes(raw);tmp.chmod(LIB.stat().st_mode);tmp.replace(LIB)
    changes['deployed']=True;changes['production_sha256']=sha(LIB)
    (P/'changes.json').write_text(json.dumps(changes,ensure_ascii=False,indent=2))
    (P/'deployment_checks.json').write_text(json.dumps(proof,ensure_ascii=False,indent=2))
    print(json.dumps(dict(deployed=True,production_sha256=sha(LIB),passing_pipeline_records=len(proof)),ensure_ascii=False,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--prepare',action='store_true');ap.add_argument('--deploy',action='store_true');args=ap.parse_args()
    if args.prepare:prepare_verify()
    if args.deploy:close_and_deploy()
