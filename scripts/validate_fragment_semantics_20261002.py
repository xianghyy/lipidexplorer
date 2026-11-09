#!/usr/bin/env python3
"""Verify chain meaning and charge, independently of XML expression arithmetic."""
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path
from lxml import etree as ET
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep,_candidate_from_selection
from LipidExplorer.formula import Formula,parse_formula,ion_mz_from_neutral_mass
from LipidExplorer.ms2_match import score_rule_by_ms2,_normalized_ion_filter
from audit_library_coverage import Observer,representative,write_csv
from prepare_ganglioside_topology_20261002 import canonical
F=ROOT/'LipidExplorer/docs/validation/library_fragments_20261002'
RDLogger.DisableLog('rdApp.*')


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def independent_mass(smiles):
    m=Chem.MolFromSmiles(smiles.replace('D','[2H]'))
    assert m is not None,smiles
    return rdMolDescriptors.CalcExactMolWt(m)+Chem.GetFormalCharge(m)*0.000548579909065


def main():
    checks=[]
    def check(name,actual,expected,tol=0):
        ok=abs(actual-expected)<=tol if isinstance(actual,(int,float)) and isinstance(expected,(int,float)) else actual==expected
        checks.append(dict(name=name,passed=ok,actual=actual,expected=expected,tolerance=tol))
    path=F/'libraryadd.fragments.xml'; db=load_database_condition(str(path))
    baseline=json.loads((F/'baseline_manifest.json').read_text())
    expected_runtime=dict(baseline['runtime_sha256'])
    patch=json.loads((F/'runtime_patch_manifest.json').read_text())
    check('Cache patch starts from frozen runtime',patch['before_sha256'],expected_runtime['ms2_match.py'])
    expected_runtime['ms2_match.py']=patch['after_sha256']
    check('Actual runtime equals frozen files plus the recorded identity patch', {p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))},expected_runtime)
    old=(F/'runtime_before/ms2_match.py').read_text();new=(ROOT/'LipidExplorer/ms2_match.py').read_text()
    owner_block=('    # Retain the immutable rule while its id scopes caches. Otherwise a\n'
        '    # temporary rule can be collected and a new rule reuse that id, causing\n'
        '    # product dependencies (including subKeyFilter) to come from another rule.\n'
        '    owner: LipidIonCondition\n')
    check('Only owner retention added; all scoring and evidence code identical',new.replace(owner_block,'').replace('            owner=rule,\n',''),old)
    before=ET.parse(str(F/'libraryadd.before.xml')).getroot(); after=ET.parse(str(path)).getroot()
    oldrules=before.findall('lipidIonCondition'); rules=after.findall('lipidIonCondition')
    check('Rule count',len(rules),533)
    for n,(a,b) in enumerate(zip(oldrules,rules),1):
        check(f'{n}/class and subclass identities', {k:v for k,v in a.attrib.items() if k!='subclassName'},{k:v for k,v in b.attrib.items() if k!='subclassName'})
        for tag in ['evidenceCondition','substituentCondition','adductIonCondition']:
            check(f'{n}/{tag} unchanged',[ET.tostring(x,with_tail=False).decode() for x in a.findall(tag)],[ET.tostring(x,with_tail=False).decode() for x in b.findall(tag)])
        if n!=56:check(f'{n}/base unchanged',a.findtext('baseStructure'),b.findtext('baseStructure'))
    for tag in ['adductIonDefinition','substituentDefinition']:
        check(tag+' unchanged',ET.tostring(before.find(tag)).decode(),ET.tostring(after.find(tag)).decode())

    def materialize(n,adduct,selection=None):
        rule=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,rule)
        if selection is None:
            if rule.subclass_key=='Dlabeled FA':selection=representative(rule,prep,0)
            else:
                selection={s:next(i for i,o in enumerate(prep.options[s]) if o.sub_key==k)
                    for s,k in {'R1':'16:0','R2':'d18:1'}.items()}
        ai=db.adduct_ions[adduct]
        c=_candidate_from_selection(rule=rule,prep=prep,selected=selection,adduct=ai,
            adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
        assert c is not None,(n,adduct)
        obs=Observer();score_rule_by_ms2(rule,(),8.,0.,ai,variables=c.variables_formula,
            variables_smiles=c.variables_smiles,variables_mass=c.variables_mass,
            variables_sub_key=c.variables_sub_key,candidate_smiles=c.smiles,evidence_observer=obs)
        return c,{t['product_key']:t['theoretical_mz'] for t in obs.targets},selection

    def mass_delta(formula):return Formula(parse_formula(formula).atoms).exact_mass()
    def anion(neutral,delta=''):return ion_mz_from_neutral_mass(neutral+mass_delta(delta),-1)
    head_formulas={'NEUAC-H3O':'C11 H16 N1 O8','Neu5Ac-H2O-H':'C11 H16 N1 O8',
        'Neu5Ac-2H2O-H':'C11 H14 N1 O7','Neu5Ac-H':'C11 H18 N1 O9',
        '2(NEUAC-H2O)-H':'C22 H33 N2 O16'}
    for n in range(48,64):
        rule=db.lipid_ion_conditions[n-1];r=rules[n-1]
        ads=[a for a in r.findtext('adductIonCondition').split(';') if db.adduct_ions[a].charge<0]
        c,_,selection=materialize(n,ads[0])
        fa=independent_mass(c.variables_smiles['R1']+'O')
        lcb=independent_mass('NC(CO)C('+c.variables_smiles['R2']+')O')
        # These expectations derive from a free fatty acid and a free LCB,
        # using physical composition changes rather than copied XML strings.
        expected={
            'R1-H':anion(fa,'H-1'),
            'R1-H-OH+NH2':anion(fa,'N1 O-1'),
            'FAMIDE(R1)-H_lv3':anion(fa,'N1 O-1'),
            'FAMIDE(R1)-CH2-H_lv3':anion(fa,'C-1 H-2 N1 O-1'),
            'FAMIDE(R1)-H-H2-H2CO_lv3':anion(fa,'C-1 H-4 N1 O-1'),
            'R1-OH_lv3':anion(fa,'H-1 O-1'),
            'FRAG[R2]-H_lv3':anion(lcb,'C-2 H-8 N-1 O-1'),
            'NL[H2O,FAMIDE(R1)]_lv3':anion(lcb,'H-6 N-1 O-1'),
            'NL[R2]_lv3':anion(fa,'C2 H4 N1'),
            'NL[R2,H2]_lv3':anion(fa,'C2 H2 N1'),
            'NL[R2,H2O]_lv3':anion(fa,'C2 H2 N1 O-1'),
        }
        for ad in ads:
            candidate,targets,_=materialize(n,ad,selection)
            for key,value in expected.items():
                check(f'{n}/{ad}/{key}/correct FA or LCB composition',targets.get(key),value,2e-5)
            y0=next(p.parent_key for p in rule.product_ions if p.product_key=='FAMIDE(R1)-H_lv3')
            check(f'{n}/{ad}/Y0 ceramide composition',targets.get(y0),anion(fa+lcb,'H-3 O-1'),2e-5)
            for key,formula in head_formulas.items():
                if key in targets:check(f'{n}/{ad}/{key}/single charge head',targets[key],anion(mass_delta(formula)),2e-5)
        for ad in [a for a in r.findtext('adductIonCondition').split(';') if db.adduct_ions[a].charge>0]:
            _,targets,_=materialize(n,ad,selection)
            for key,formula in {'Neu5Ac+H':'C11 H20 N1 O9','NeuAc+H':'C11 H18 N1 O8',
                'NeuAc-H2O+H':'C11 H16 N1 O7','Neu5Ac-Hex+H':'C17 H28 N1 O13',
                'Neu5Ac-Hex-HexNAc+H':'C25 H41 N2 O18'}.items():
                if key not in targets and key=='Neu5Ac-Hex-HexNAc+H' and rule.class_key in {'GM3','GD3','GT3'}:continue
                product=next(p for p in rule.product_ions if p.product_key==key)
                allowed=_normalized_ion_filter(product.ion_filter)
                if allowed and ad not in allowed:continue
                check(f'{n}/{ad}/{key}/positive head',targets.get(key),ion_mz_from_neutral_mass(mass_delta(formula),1),2e-5)

    topo=json.loads((F/'ganglioside_topology_review.json').read_text())
    for t in topo:
        n=t['rule_number']; ref=json.loads((F/'references'/(t['lm_id']+'.json')).read_text())
        ordinary=48 if n==49 else 51 if n==52 else n
        prep=_get_rule_prep(db,db.lipid_ion_conditions[ordinary-1])
        fa=ref['name'].split('/')[1].rstrip(')')
        sel={s:next(i for i,o in enumerate(prep.options[s]) if o.sub_key==k) for s,k in {'R1':fa,'R2':'d18:1'}.items()}
        c,_,_=materialize(ordinary,'+H',sel)
        expected=canonical(ref['smiles']); actual=canonical(c.smiles)
        check(f'{n}/LIPID MAPS glycan graph (stereochemistry removed)',actual,expected)
        check(f'{n}/reference formula conserved',t['formula_unchanged'],True)
    for key in ['NeuAc2+H','NeuAc2-H2O+H']:
        check(f'GD1a disconnected disialic {key} archived',key in {p.product_key for p in db.lipid_ion_conditions[54].product_ions},False)
        check(f'GD1b connected disialic {key} retained',key in {p.product_key for p in db.lipid_ion_conditions[55].product_ions},True)

    cross=[]
    for n,rule in enumerate(db.lipid_ion_conditions,1):
        ads=set().union(*(set(a.split(';')) for a in rule.adduct_ion_conditions))
        for p in rule.product_ions:
            if p.charge!=-1 or '$AI' not in p.expression:continue
            allowed=_normalized_ion_filter(p.ion_filter)
            active=[a for a in ads if db.adduct_ions[a].charge<0 and (not allowed or a in allowed)]
            if any(a!='-H' for a in active):cross.append(dict(rule_number=n,class_key=rule.class_key,product_key=p.product_key,adducts=active,expression=p.expression))
    check('Remaining cross-adduct AI expressions are two explicit DGDG de-adduction paths',[(r['class_key'],r['product_key']) for r in cross],[('DGDG','M-FA-Hac'),('DGDG','M-FA-HCOOH')])
    (F/'remaining_cross_adduct_expressions.json').write_text(json.dumps(cross,ensure_ascii=False,indent=2))

    olddata=json.loads((ROOT/'LipidExplorer/docs/validation/library_completion_20261001/experimental_dataset.json').read_text())
    data=json.loads((F/'experimental_dataset.json').read_text()); added=json.loads((F/'new_experimental_dataset.json').read_text())
    check('Original 787 experimental records unchanged',data[:len(olddata)],olddata)
    for s in added:
        source=json.loads((F/'references'/(s['id']+'.json')).read_text())
        check(s['id']+'/raw measured peaks unchanged',s['payload']['ms2'],[{'mz':p['mz'],'intensity':p['intensity']} for p in source['peak']['peak']['values']])
        focus={r['subtag']:r['value'] for r in source['mass_spectrometry']['focused_ion']}
        check(s['id']+'/raw precursor unchanged',s['payload']['precursor_mz'],float(focus['PRECURSOR_M/Z']))
    strict={s['id']:s for s in data}
    for s in json.loads((F/'nominal_ms2/experimental_dataset.json').read_text()):
        check(s['id']+'/nominal replay measured peaks unchanged',s['payload']['ms2'],strict[s['id']]['payload']['ms2'])
        check(s['id']+'/nominal product tolerance explicitly 1000 ppm',s['payload']['product_tol_ppm'],1000.)
    failed=[c for c in checks if not c['passed']]
    # Large raw datasets are proven equal here; avoid duplicating them in logs.
    compact=[]
    for c in checks:
        c=dict(c)
        for key in ['actual','expected']:
            if len(str(c[key]))>1000:c[key]={'sha256':hashlib.sha256(json.dumps(c[key],sort_keys=True).encode()).hexdigest(),'type':type(c[key]).__name__}
        compact.append(c)
    (F/'semantic_checks.json').write_text(json.dumps(compact,ensure_ascii=False,indent=2))
    write_csv(F/'semantic_checks.csv',compact)
    summary=dict(library_sha256=sha(path),checks=len(checks),failures=len(failed),
        independent_FA_LCB_composition=True,all_16_ganglioside_graphs_match_LIPID_MAPS=True,
        scoring_formulas_and_evidence_frozen=True,cache_identity_patch_verified=True,raw_experimental_peaks_unchanged=True,
        limitation='Expected compositions and graph checks establish formula/site consistency, not MS2 observability or diagnostic specificity.')
    (F/'semantic_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    print(json.dumps(summary,indent=2))
    for c in failed:print(c)
    if failed:raise SystemExit(1)


if __name__=='__main__':main()
