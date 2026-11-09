#!/usr/bin/env python3
"""Repair measured member omissions; preserve spectra, gates and ranking.

The experimental suite is a regression dataset, not a pristine holdout.
Synthetic spectra test chemistry arithmetic and project routing, not abundance.
"""
from __future__ import annotations
import argparse
import collections
import copy
import hashlib
import html
import itertools
import json
import multiprocessing
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from lxml import etree as E
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _selection_composition_allowed, build_rule_mz_ranges, _candidate_from_selection
from LipidExplorer.formula import parse_formula, Formula, ion_mz_from_neutral_mass
from LipidExplorer.parallel_worker import process_single_rule_task
from LipidExplorer.cli import _parse_predict_input
from whole_rule_audit_20261003 import materialize, formula, canonical
from deep_theoretical_ms2_20261003 import score_case, combine, mz
from audit_library_coverage import write_csv, representative
from validate_library_repairs import rdkit_mass, expression_atoms
import validate_remote_lipid_data_20261003 as harness

P=ROOT/'LipidExplorer/docs/validation/remote_scope_repair_20261003'
PREV=ROOT/'LipidExplorer/docs/validation/remote_data_20261003'
LIB=ROOT/'libraryadd.xml'
BEFORE=P/'libraryadd.before.xml'
STAGE=P/'libraryadd.repaired.xml'
EXPECTED_BEFORE='65a986c5f5be22d68bfa535f83b6cd7e927a896e82032e5f9d76415b69c82f2f'
WORK_DB=None

def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,data):
    (P/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2))
    if isinstance(data,list):write_csv(P/(name+'.csv'),data)
def ether_key(chain,right):
    c,u=map(int,re.match(r'(\d+):(\d+)e$',chain).groups())
    return f'P-{c}:{u-1}' if right.endswith('=C') else f'O-{c}:{u}'

def source_ether_chain(smiles):
    """Extract the primary glycerol ether chain from the source molecular graph."""
    m=Chem.MolFromSmiles(smiles)
    hits=m.GetSubstructMatches(Chem.MolFromSmarts('[C;X4](-[O;X2]-[C])-[C;X4](-[O;X2])-[C;X4]-[O;X2]-[P]'))
    assert len(hits)==1,hits
    oxygen,anchor=hits[0][1:3];seen={anchor};stack=[anchor]
    while stack:
        a=stack.pop()
        for nb in m.GetAtomWithIdx(a).GetNeighbors():
            q=nb.GetIdx()
            if q!=oxygen and q not in seen:seen.add(q);stack.append(q)
    assert all(m.GetAtomWithIdx(q).GetSymbol()=='C' for q in seen)
    ends=[q for q in seen if sum(nb.GetIdx() in seen for nb in m.GetAtomWithIdx(q).GetNeighbors())==1 and q!=anchor]
    assert len(ends)==1
    order=[ends[0]]
    while order[-1]!=anchor:
        q=next(nb.GetIdx() for nb in m.GetAtomWithIdx(order[-1]).GetNeighbors() if nb.GetIdx() in seen and nb.GetIdx() not in order)
        order.append(q)
    def sequence(seq):
        return 'C'+''.join(('=' if m.GetBondBetweenAtoms(a,b).GetBondType()==Chem.BondType.DOUBLE else '')+'C' for a,b in zip(seq,seq[1:]))
    return sequence(order),sequence(list(reversed(order)))

DIAGNOSTICS=[
    ('5-HETE','C5H7O3','https://pmc.ncbi.nlm.nih.gov/articles/PMC2715274/'),
    ('12-HETE','C11H15O2','https://pmc.ncbi.nlm.nih.gov/articles/PMC2715274/'),
    ('15-HETE','C14H19O2','https://pmc.ncbi.nlm.nih.gov/articles/PMC2715274/'),
    ('9-HODE','C9H15O3','https://pmc.ncbi.nlm.nih.gov/articles/PMC2715274/'),
    ('13-HODE','C12H19O2','https://www.nature.com/articles/s41467-022-33225-9'),
]

def prepare():
    P.mkdir(parents=True,exist_ok=True)
    if not BEFORE.exists():
        assert sha(LIB)==EXPECTED_BEFORE
        BEFORE.write_bytes(LIB.read_bytes())
    assert sha(BEFORE)==EXPECTED_BEFORE
    tree=E.parse(str(BEFORE));root=tree.getroot();rules=root.findall('lipidIonCondition');assert len(rules)==533
    groups={g.get('sgKey'):g for g in root.findall('./substituentDefinition/substituentGroup')}
    raw=read(PREV/'corrected_reference_dataset.json');changes=[];member_checks=[]
    def add(group,key,right,left,expected_acid):
        existing=next((x for x in groups[group] if x.get('subKey')==key),None)
        if existing is not None:
            for text in [existing.findtext('rightStructure')+'O','O'+existing.findtext('leftStructure')]:
                assert formula(rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(text)))==expected_acid
            return
        for text in [right+'O','O'+left]:
            assert formula(rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(text)))==expected_acid,(group,key,text)
        x=E.SubElement(groups[group],'substituent',subKey=key)
        E.SubElement(x,'rightStructure').text=right;E.SubElement(x,'leftStructure').text=left
        x.tail='\n            '
        changes.append(dict(action='add_acyl_member',group=group,member=key,formula=expected_acid,
            double_bond_position_authenticated=False))
    # New generic C:U keys establish composition only.  The 16:4 representative
    # has methylene-interrupted double bonds; no diagnostic-position claim.
    additions=[('16:4','CCC=CCC=CCC=CCC=CCCC(=O)','C(=O)CCC=CCC=CCC=CCC=CCC'),
        ('25:0','C'*25+'(=O)','C(=O)'+'C'*24),
        ('25:1','CC='+'C'*23+'(=O)','C(=O)'+'C'*22+'=CC')]
    for group in ['FA1','FA2']:
        for key,right,left in additions:
            c,u=map(int,key.split(':'));add(group,key,right,left,dict(C=c,H=2*c-2*u,O=2))
    old18=next(x for x in groups['FA1'] if x.get('subKey')=='18:3')
    add('FA4','18:3',old18.findtext('rightStructure'),old18.findtext('leftStructure'),dict(C=18,H=30,O=2))
    eight=next(x for x in groups['OxFA'] if x.get('subKey')=='8-HETE')
    old_eight=dict(right=eight.findtext('rightStructure'),left=eight.findtext('leftStructure'))
    right8='CCCCCC=CCC=CC=CC(O)CC=CCCCC(=O)'
    left8='C(=O)CCCC=CCC(O)C=CC=CCC=CCCCCC'
    assert canonical(right8+'O')==canonical('O'+left8)
    for text in [right8+'O','O'+left8]:
        m=Chem.MolFromSmiles(text);assert formula(rdMolDescriptors.CalcMolFormula(m))==dict(C=20,H=32,O=3)
        carbonyl=m.GetSubstructMatches(Chem.MolFromSmarts('[C](=[O])-[O;H1]'))[0][0]
        oh=[a for a in m.GetAtoms() if a.GetSymbol()=='O' and a.GetTotalNumHs()==1
            and not any(nb.GetIdx()==carbonyl for nb in a.GetNeighbors())]
        assert len(oh)==1 and len(Chem.GetShortestPath(m,carbonyl,oh[0].GetNeighbors()[0].GetIdx()))==8
        double_positions=sorted(min(len(Chem.GetShortestPath(m,carbonyl,b.GetBeginAtomIdx())),
            len(Chem.GetShortestPath(m,carbonyl,b.GetEndAtomIdx()))) for b in m.GetBonds()
            if b.GetBondType()==Chem.BondType.DOUBLE and b.GetBeginAtom().GetSymbol()==b.GetEndAtom().GetSymbol()=='C')
        assert double_positions==[5,9,11,14],double_positions
    eight.find('rightStructure').text=right8;eight.find('leftStructure').text=left8
    changes.append(dict(action='correct_named_OxFA_structure',group='OxFA',member='8-HETE',before=old_eight,
        after=dict(right=right8,left=left8),formula_unchanged=True,hydroxy_carbon=8,double_bond_positions=[5,9,11,14],
        primary_urls=['https://www.ebi.ac.uk/chebi/CHEBI%3A34486','https://pubchem.ncbi.nlm.nih.gov/compound/8-HETE'],
        stereo_authenticated=False,measured_source_graphs=12))
    # The existing MGDG/DGDG C16 maximum of three excludes the measured 16:4.
    for n in [29,30]:
        lim=rules[n-1].find('.//doubleBond[@cIndex="16"]');assert lim.get('maxDb')=='3'
        lim.set('maxDb','4');changes.append(dict(action='correct_chain_unsaturation_limit',rule_number=n,carbon=16,before=3,after=4))
    variants=collections.defaultdict(set)
    for s in raw:
        if s['source'].startswith('RIKEN') and s['expected_chains'][0].endswith('e'):
            variants[s['expected_chains'][0]].add(source_ether_chain(s['source_smiles']))
    assert len(variants)==7 and all(len(v)==1 for v in variants.values())
    mixed=copy.deepcopy(groups['FA1']);mixed.set('sgKey','FA1_OxPL_acyl_ether');root.find('substituentDefinition').append(mixed)
    aliases={}
    for old,v in sorted(variants.items()):
        right,left=next(iter(v));key=ether_key(old,right);aliases[old]=key
        x=E.SubElement(mixed,'substituent',subKey=key)
        E.SubElement(x,'rightStructure').text=right;E.SubElement(x,'leftStructure').text=left;x.tail='\n            '
        changes.append(dict(action='add_ether_member',group=mixed.get('sgKey'),member=key,source_alias=old,
            right_structure=right,left_structure=left,source='Measured RIKEN source molecular graph',stereochemistry_authenticated=False))
    acyl_filter=';'.join(x.get('subKey')+'@R1' for x in groups['FA1'])
    for n in range(291,297):
        r=rules[n-1];r.find('.//substituentTarget[@siteKey="R1"]').set('baseKey',mixed.get('sgKey'))
        # Correct the glycerol attachment represented by the source: R1 at the
        # primary O, oxidized R2 at the secondary O. Formula targets are equal
        # for original members, and are independently checked below.
        for element in [r.find('baseStructure'),*r.findall('.//productIon')]:
            element.text=element.text.replace('${R1}OC(CO${R2})COP','${R1}OCC(O${R2})COP').replace('${R1}OC(CO)COP','${R1}OCC(O)COP').replace('OC(CO${R2})COP','OCC(O${R2})COP').replace('OC(CO)COP','OCC(O)COP')
        restricted=[]
        for pi in r.findall('.//productIon'):
            key=pi.get('productKey')
            if key=='R1-H' or '(R2)' in key and '${R1}' not in pi.text and key.startswith(('LPC','LPE','LPG')) or key.startswith('M-FA1-FA2'):
                pi.set('subKeyFilter',acyl_filter);restricted.append(key)
        changes.append(dict(action='extend_OxPL_R1_scope',rule_number=n,class_key=r.get('classKey'),
            ether_acyl_fragment_restrictions=restricted,new_candidate_gates=0,
            attachment_position_basis='Source glycerol connectivity, without stereochemistry assignment'))
    observations=[]
    def product(r,key,f,ak,member=None,url=None):
        p=E.SubElement(r.find('productIonCondition'),'productIon',productKey=key,category='C1' if member else 'C0',level='2',charge='-1',ionFilter=ak)
        p.text='$FM{'+' '.join(k+str(v) for k,v in formula(f).items())+'}';p.tail='\n            '
        if member:
            # Exact member applicability is not a new candidate gate, and does
            # not make this product unique among all possible structures.
            options=[x.get('subKey') for x in groups['OxFA'] if x.get('subKey').strip('_-')==member]
            assert options
            p.set('subKeyFilter',';'.join(x+'@R2' for x in options));p.set('parentKey','R2-H')
        changes.append(dict(action='add_product',rule_number=rules.index(r)+1,product_key=key,member=member,
            formula=formula(f),independent_mz=mz(formula(f),-1),primary_url=url,isomer_specificity_proven=False))
    # Apply positional products only to class/member paths with measured MS2
    # support at 8 ppm, in addition to the primary multistage/energy evidence.
    for member,f,url in DIAGNOSTICS:
        target=mz(formula(f),-1)
        for n in range(291,297):
            r=rules[n-1];ak='+HCOO;+CH3COO' if n==291 else '-H'
            refs=[s for s in raw if s['source'].startswith('RIKEN') and s['expected_classes']==[r.get('classKey')]
                and s['expected_chains'][1]==member and s['payload']['polarity']=='negative']
            hits=[]
            for s in refs:
                for p in s['payload']['ms2']:
                    if abs(p['mz']-target)/target*1e6<=8:
                        hits.append(dict(id=s['id'],name=s['reference_name'],observed_mz=p['mz'],intensity=p['intensity'],
                            signed_ppm=(p['mz']-target)/target*1e6));break
            if hits:
                product(r,'OxFA_diag_'+member.replace('-','_'),f,ak,member,url)
                observations.append(dict(rule_number=n,member=member,formula=formula(f),theoretical_mz=target,
                    measured_spectra=len(hits),observations=hits,primary_url=url,selectivity_authenticated=False))
    for key,f in [('PC_demethyl_head','C4H11NO4P'),('PC_glycerophosphate_head','C7H15NO5P')]:
        target=mz(formula(f),-1)
        hits=[dict(id=s['id'],mz=p['mz']) for s in raw if s['expected_classes']==['OxPC'] and s['payload']['polarity']=='negative'
            for p in s['payload']['ms2'] if abs(p['mz']-target)/target*1e6<=8]
        assert len(hits)>=2
        product(rules[290],key,f,'+HCOO;+CH3COO',url='https://www.nature.com/articles/s41467-022-33225-9')
        observations.append(dict(rule_number=291,product_key=key,formula=formula(f),theoretical_mz=target,
            measured_spectra=len({x['id'] for x in hits}),observations=hits,isomer_specific=False))
    # A distinct subtype is required for two ether bonds. Keep all original
    # rule indices stable by appending the new PC rule at the end.
    pc=E.SubElement(root,'lipidIonCondition',classKey='PC',tname='Glycerophosphocholines',group='Glycerophospholipids',site='0',**{'fa-chain':'2'},subclassKey='dialkyl',subclassName='1,2-dialkylglycerophosphocholines')
    E.SubElement(pc,'baseStructure',type='SMILES').text='${R1}OCC(O${R2})COP(=O)([O-])OCC[N+](C)(C)C'
    sc=E.SubElement(pc,'substituentCondition',minSumCNum='10',maxSumCNum='50',minSumUNum='0',maxSumUNum='16')
    E.SubElement(sc,'substituentTarget',siteKey='R1',baseKey='O-FA',direction='r')
    E.SubElement(sc,'substituentTarget',siteKey='R2',baseKey='O-FA',direction='l')
    E.SubElement(sc,'doubleBondCondition');E.SubElement(pc,'adductIonCondition').text='+H'
    prod=E.SubElement(pc,'productIonCondition')
    E.SubElement(prod,'productIon',productKey='M+H',category='C0',level='2',charge='1',ionFilter='+H').text=pc.findtext('baseStructure')+' + $AI'
    E.SubElement(prod,'productIon',productKey='(P-Cho)+H',category='C0',level='2',charge='1',ionFilter='+H').text='$FM{C5 H15 N1 O4 P1}'
    changes.append(dict(action='add_existing_class_subtype',rule_number=534,class_key='PC',subclass_key='dialkyl',adducts=['+H'],
        new_candidate_gates=0,chain_specific_fragments_authenticated=False,
        primary_urls=['https://www.sciencedirect.com/science/article/pii/S1387380624000484','https://pmc.ncbi.nlm.nih.gov/articles/20089/'],
        measured_reference_ids=['CCMSLIB00010082248','CCMSLIB00010082250']))
    tree.write(str(STAGE),encoding='UTF-8',xml_declaration=True,pretty_print=False)
    old=E.parse(str(BEFORE));now=E.parse(str(STAGE));nr=now.findall('.//lipidIonCondition')
    assert len(nr)==534
    assert [[E.tostring(x) for x in r.findall('evidenceCondition')] for r in old.findall('.//lipidIonCondition')]==[[E.tostring(x) for x in r.findall('evidenceCondition')] for r in nr[:533]]
    changed_groups=[k for k,g in groups.items() if E.tostring(g)!=E.tostring(old.find(f'.//substituentGroup[@sgKey="{k}"]'))]
    consumers=[dict(rule_number=i,class_key=r.get('classKey'),subclass_key=r.get('subclassKey')) for i,r in enumerate(nr,1)
        if i>533 or E.tostring(r)!=E.tostring(old.findall('.//lipidIonCondition')[i-1]) or any(t.get('baseKey') in changed_groups for t in r.findall('.//substituentTarget'))]
    dataset=[]
    for original in raw:
        s=copy.deepcopy(original)
        if s['source'].startswith('RIKEN') and s['expected_chains'][0].endswith('e'):
            s['source_ether_alias']=s['expected_chains'][0];s['expected_chains'][0]=aliases[s['source_ether_alias']]
        if s['reference_name']=='PC(O-16:0/O-16:0)':s['expected_subclasses']=['dialkyl']
        assert s['payload']==original['payload']
        dataset.append(s)
    (P/'dataset').mkdir(exist_ok=True);(P/'dataset/experimental_dataset.json').write_text(json.dumps(dataset,ensure_ascii=False,indent=2))
    save('changes',dict(before_sha256=sha(BEFORE),staged_sha256=sha(STAGE),deployed=False,
        original_rules=533,staged_rules=534,new_classes=0,new_evidence_conditions=0,changes=changes,
        changed_shared_groups=changed_groups,potentially_affected_rules=consumers,source_ether_aliases=aliases,
        limitations=['C:U members establish composition only, not double-bond positions.',
            'Named OxFA diagnostic products are not universally isomer-unique and depend on acquisition conditions.',
            'Dialkyl PC +H headgroup evidence cannot authenticate the two individual alkyl chains.']))
    save('new_product_measured_observations',observations)
    print(json.dumps(dict(staged_rules=534,changed_shared_groups=changed_groups,potentially_affected_rules=len(consumers),
        added_products=sum(x['action']=='add_product' for x in changes),ether_aliases=aliases),ensure_ascii=False,indent=2))

def verify():
    db=load_database_condition(str(STAGE));old=load_database_condition(str(BEFORE));data=read(P/'dataset/experimental_dataset.json')
    prior={r['id']:r['expected_named_context_available'] for r in read(PREV/'corrected_evaluation_rows.json')}
    cases=[];issues=[];synthetic=[];regression=[]
    for s in data:
        contexts,ci=harness.infer_contexts(s,db)
        if not prior[s['id']] and contexts:
            n,c=contexts[0]
            assert formula(c.formula)==s['expected_neutral_atoms']
            assert formula(rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(c.smiles)))==s['expected_neutral_atoms']
            graph=None
            if s.get('source_ether_alias'):
                actual_chain=next(x for x in db.substituent_groups['FA1_OxPL_acyl_ether'].substituents if x.sub_key==s['expected_chains'][0])
                assert source_ether_chain(s['source_smiles'])==(actual_chain.right_structure,actual_chain.left_structure)
                graph=canonical(c.smiles)==canonical(s['source_smiles'])
            cases.append(dict(id=s['id'],name=s['reference_name'],rule_number=n,member=dict(c.variables_sub_key),
                formula=c.formula,formula_passed=True,full_source_graph_equal=graph,ether_chain_graph_passed=bool(s.get('source_ether_alias')),
                precursor_ppm=(s['payload']['precursor_mz']-c.precursor_mz)/c.precursor_mz*1e6))
            assert abs(cases[-1]['precursor_ppm'])<=8
        if not contexts and s['source']=='PNNL commercial standard':issues.append(dict(id=s['id'],name=s['reference_name'],issues=ci))
    # Compare old vs new product targets for original diacyl OxPL members.
    # Backbone connectivity edits must preserve their existing target masses.
    for n in range(291,297):
        for ak in ';'.join(db.lipid_ion_conditions[n-1].adduct_ion_conditions).split(';'):
            c=materialize(db,n,ak,{'R1':'18:0','R2':'13-HODE'});oc=materialize(old,n,ak,{'R1':'18:0','R2':'13-HODE'})
            _,tt,_=score_case(db,n,ak,c,[]);_,ot,_=score_case(old,n,ak,oc,[])
            before={t['product_key']:t['theoretical_mz'] for t in ot};after={t['product_key']:t['theoretical_mz'] for t in tt}
            delta=max(abs(v-after[k]) for k,v in before.items());assert delta<1e-8
            regression.append(dict(rule_number=n,adduct=ak,original_targets=len(before),maximum_mass_delta=delta,passed=True))
    # New ether candidates must not generate the acyl-only R1-H targets.
    for n in range(291,297):
        for ak in ';'.join(db.lipid_ion_conditions[n-1].adduct_ion_conditions).split(';'):
            for alias in ['O-16:0','P-16:0','P-18:1']:
                c=materialize(db,n,ak,{'R1':alias,'R2':'13-HODE'});_,tt,_=score_case(db,n,ak,c,[])
                assert 'R1-H' not in {t['product_key'] for t in tt}
    # Independently calculate R2-H and member-specific low-mass fragments.
    # Wrong-member and positive-mode controls check the applicability filter.
    for member,f,url in DIAGNOSTICS:
        for n in range(291,297):
            rule=db.lipid_ion_conditions[n-1]
            key='OxFA_diag_'+member.replace('-','_')
            if not any(p.product_key==key for p in rule.product_ions):continue
            ak='+HCOO' if n==291 else '-H';c=materialize(db,n,ak,{'R1':'18:0','R2':member})
            free=formula(rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles('O'+c.variables_smiles['R2'])))
            r2=combine((free,1),('H',-1));diag=formula(f)
            assert all(diag.get(e,0)<=r2.get(e,0) for e in diag)
            peaks=[dict(mz=mz(r2,-1),intensity=100.),dict(mz=mz(diag,-1),intensity=80.)]
            score,tt,gate=score_case(db,n,ak,c,peaks)
            assert gate and key in {m.product_key for m in score.matched}
            other='13-HODE' if member!='13-HODE' else '9-HODE'
            wrong=materialize(db,n,ak,{'R1':'18:0','R2':other});_,wt,_=score_case(db,n,ak,wrong,[])
            assert key not in {t['product_key'] for t in wt}
            synthetic.append(dict(id=f'SYN_DIAG_{n}_{member}',source='Synthetic independent constituent formulas',reference_name=member,
                expected_classes=[rule.class_key],expected_subclasses=[rule.subclass_key],expected_chains=['18:0',member],expected_adduct=ak,
                audit_rule_number=n,expected_member=dict(c.variables_sub_key),synthetic=True,chemical_formation_proven=False,
                payload=dict(precursor_mz=c.precursor_mz,polarity='negative',precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=20,ms2=peaks)))
    save('new_member_structure_checks',cases);save('remaining_pnnl_metadata_conflicts',issues);save('existing_OxPL_target_mass_regression',regression)
    assert len(cases)==120,(len(cases),cases)
    assert len(issues)==2,issues
    assert sum(r['full_source_graph_equal'] is True for r in cases)==106
    # New ordinary-chain cases: constituent formulas come from C:U arithmetic
    # and source neutral formulas, not from evaluating XML products.
    by_id={s['id']:s for s in data}
    for row in cases:
        s=by_id[row['id']]
        if s.get('source_ether_alias'):continue
        n=row['rule_number'];ak=s['expected_adduct'];neutral=s['expected_neutral_atoms'];positive=s['payload']['polarity']=='positive'
        peaks=[]
        if not positive:
            for chain in s['expected_chains']:
                match=re.match(r'(\d+):(\d+)',chain)
                if not match:continue
                cnum,unum=map(int,match.groups())
                peaks.append(dict(mz=mz(dict(C=cnum,H=2*cnum-2*unum-1,O=2),-1),intensity=100.))
            if n==35:
                cnum,unum=map(int,s['expected_chains'][1].split(':'))
                acid=dict(C=cnum,H=2*cnum-2*unum,O=2)
                amide=combine((acid,1),('NH3',1),('H2O',-1),('H',-1))
                peaks.append(dict(mz=mz(amide,-1),intensity=80.))
                peaks.append(dict(mz=mz(combine((neutral,1),('H',-1),('H2O',-1)),-1),intensity=60.))
        elif n==534:
            peaks=[dict(mz=mz(dict(C=5,H=15,N=1,O=4,P=1),1),intensity=100.)]
        elif n==35:
            cnum,unum=map(int,re.match(r'd(\d+):(\d+)',s['expected_chains'][0]).groups())
            lcb=dict(C=cnum,H=2*cnum+3-2*unum,N=1,O=2)
            for water in [1,2]:peaks.append(dict(mz=mz(combine((lcb,1),('H',1),('H2O',-water)),1),intensity=100.))
        else:
            protonated=combine((neutral,1),('H',1))
            for chain in s['expected_chains']:
                cnum,unum=map(int,re.match(r'(\d+):(\d+)',chain).groups());acid=dict(C=cnum,H=2*cnum-2*unum,O=2)
                peaks.append(dict(mz=mz(combine((protonated,1),(acid,-1)),1),intensity=100.))
                peaks.append(dict(mz=mz(combine((protonated,1),(acid,-1),('H2O',1)),1),intensity=80.))
            if n in [29,30] and ak=='+NH4':
                acids=[]
                for chain in s['expected_chains']:
                    cnum,unum=map(int,chain.split(':'));acids.append(dict(C=cnum,H=2*cnum-2*unum,O=2))
                dag=combine(('C3H8O3',1),(acids[0],1),(acids[1],1),('H2O',-2))
                peaks.append(dict(mz=mz(combine((dag,1),('H',1)),1),intensity=100.))
                peaks.append(dict(mz=mz(combine((dag,1),('H',1),('H2O',-1)),1),intensity=80.))
            if n==250:peaks.append(dict(mz=mz(dict(C=7,H=14,N=1,O=2),1),intensity=50.))
        c=materialize(db,n,ak,row['member'])
        score,_,gate=score_case(db,n,ak,c,peaks)
        synthetic.append(dict(id='SYN_MEMBER_'+row['id'],source='Synthetic independent C:U/source constituent arithmetic',
            reference_name=s['reference_name'],expected_classes=s['expected_classes'],expected_subclasses=s['expected_subclasses'],
            expected_chains=s['expected_chains'],expected_adduct=ak,audit_rule_number=n,expected_member=row['member'],
            synthetic=True,chemical_formation_proven=False,known_member_matched_ions=score.matched_ions,known_member_gate_passed=gate,
            interpretation='Routing and formula test only. Headgroup/LCB evidence does not prove all named chains.',
            payload={**s['payload'],'ms2':peaks,'precursor_mz':c.precursor_mz}))
    (P/'synthetic_dataset').mkdir(exist_ok=True);(P/'synthetic_dataset/experimental_dataset.json').write_text(json.dumps(synthetic,ensure_ascii=False,indent=2))
    # Actual worker checks for all 120 recovered references precede display
    # truncation and preserve the exact source peaks and the normal tolerances.
    recovered={x['id']:x for x in cases};worker_rows=[]
    for s in data:
        if s['id'] not in recovered:continue
        row=recovered[s['id']];r=db.lipid_ion_conditions[row['rule_number']-1]
        inp=_parse_predict_input(s['payload'],args=SimpleNamespace())
        pairs=process_single_rule_task(db,r,s['expected_adduct'],inp,10.,5.,'auto',False)
        exact=next((p for p in pairs if dict(p[1].variables_sub_key)==row['member']),None)
        score,targets,gate=score_case(db,row['rule_number'],s['expected_adduct'],materialize(db,row['rule_number'],s['expected_adduct'],row['member']),s['payload']['ms2'])
        worker_rows.append(dict(id=s['id'],name=s['reference_name'],rule_number=row['rule_number'],
            exact_reference_accepted_before_display=exact is not None,matched_ions=score.matched_ions,existing_gate_passed=gate,
            new_matched_products=[dict(key=m.product_key,mz=m.observed_mz,ppm=m.ppm_error) for m in score.matched
                if m.product_key.startswith(('OxFA_diag','PC_demethyl','PC_glycerophosphate'))]))
    save('recovered_member_worker_checks',worker_rows)
    print(json.dumps(dict(recovered_representable=len(cases),ether_full_graph_equal=sum(r['full_source_graph_equal'] is True for r in cases),
        remaining_pnnl_conflicts=len(issues),worker_reference_accepted=sum(r['exact_reference_accepted_before_display'] for r in worker_rows),
        synthetic_fragment_cases=len(synthetic),old_target_mass_checks=len(regression)),ensure_ascii=False,indent=2))

def benchmark(library,tag,workers=8,synthetic=False):
    harness.OUT=P/tag;harness.OUT.mkdir(exist_ok=True);(harness.OUT/'current/predictions').mkdir(parents=True,exist_ok=True)
    data=read(P/('synthetic_dataset' if synthetic else 'dataset')/'experimental_dataset.json')
    harness.DB=load_database_condition(str(library));harness.RANGES=build_rule_mz_ranges(harness.DB)
    harness.ARGS=SimpleNamespace(class_key=None,n_workers=1,chain_mode='auto',include_labeled=True,precursor_wide_tol_ppm=10.,
        polarity=None,ignore_input_polarity=False,debug=False,max_per_class=30,max_per_class_subclass_adduct=2,
        evidence_file=None,evidence_dir=None,library=str(library.resolve()))
    hashes={p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}
    enginehash=hashlib.sha256(json.dumps(dict(runtime=hashes,settings=vars(harness.ARGS),harness_sha256=sha(Path(harness.__file__))),sort_keys=True).encode()).hexdigest()
    libhash=sha(library);start=time.monotonic();rows=[]
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('fork')) as pool:
        futures=[pool.submit(harness.run_one,(s,libhash,enginehash)) for s in data]
        for f in as_completed(futures):
            rows.append(f.result())
            if len(rows)%50==0:print(f'{tag}: {len(rows)}/{len(data)} ({time.monotonic()-start:.1f}s)',flush=True)
    assert sha(library)==libhash
    (P/tag/'summary.json').write_text(json.dumps(dict(library=str(library.resolve()),library_sha256=libhash,
        records=len(rows),errors=sum('error' in r for r in rows),seconds=time.monotonic()-start,runtime_sha256=hashes,
        parameters=vars(harness.ARGS),synthetic=synthetic,rows=sorted(rows,key=lambda r:r['id'])),ensure_ascii=False,indent=2))
    print(json.dumps(dict(tag=tag,records=len(rows),errors=sum('error' in r for r in rows),seconds=time.monotonic()-start),ensure_ascii=False))

def option_paths():
    """Independent chemical arithmetic for each new option in each consumer."""
    db=load_database_condition(str(STAGE));changes=read(P/'changes.json');rows=[];rejected=[]
    keys={'FA1':{'16:4'},'FA2':{'16:4','25:0','25:1'},'FA4':{'18:3'},'OxFA':{'8-HETE'},
        'FA1_OxPL_acyl_ether':{'16:4',*changes['source_ether_aliases'].values()}}
    for n,r in enumerate(db.lipid_ion_conditions,1):
        targets={t.site_key:t.base_key for t in r.substituent_targets}
        if not any(group in keys for group in targets.values()):continue
        prep=_get_rule_prep(db,r);base=representative(r,prep,0)
        if base is None:continue
        for site,group in targets.items():
            if group not in keys:continue
            for index,option in enumerate(prep.options.get(site,())):
                if option.sub_key not in keys[group]:continue
                selection={**base,site:index}
                if not _selection_composition_allowed(r,prep,selection):
                    rejected.append(dict(rule_number=n,site=site,member=option.sub_key,reason='Existing declared composition limits'))
                    continue
                for ak in ';'.join(r.adduct_ion_conditions).split(';'):
                    ai=db.adduct_ions[ak]
                    c=_candidate_from_selection(rule=r,prep=prep,selected=selection,adduct=ai,
                        adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
                    assert c is not None
                    mass,f,m=rdkit_mass(c.smiles);assert abs(c.neutral_mass-mass)<2e-5
                    score,tt,gate=score_case(db,n,ak,c,[]);checked=0
                    for t in tt:
                        pi=r.product_ions[t['pi_index']]
                        atoms=expression_atoms(pi.expression,c.variables_smiles,ai)
                        assert all(v>=0 for v in atoms.values()),(n,site,option.sub_key,pi.product_key,atoms)
                        independent=ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),pi.charge)
                        assert abs(independent-t['theoretical_mz'])<1e-5,(n,pi.product_key)
                        checked+=1
                    rows.append(dict(rule_number=n,class_key=r.class_key,subclass_key=r.subclass_key,site=site,member=option.sub_key,
                        adduct=ak,neutral_formula=c.formula,rdkit_formula=f,rdkit_mass_delta=c.neutral_mass-mass,
                        elemental_targets_verified=checked,passed=True))
    save('new_option_path_checks',rows);save('new_option_existing_limit_exclusions',rejected)
    summary=dict(library_sha256=sha(STAGE),paths=len(rows),rules=len({r['rule_number'] for r in rows}),
        elemental_targets=sum(r['elemental_targets_verified'] for r in rows),failures=0,
        method='Every new legal option in each existing consumer with a representative background combination. RDKit formula/mass and independent elemental reconstruction of actual project targets.',
        limitations='Not exhaustive combinations and not proof of physical fragment formation or specificity.')
    save('new_option_path_summary',summary);print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--prepare',action='store_true');ap.add_argument('--verify',action='store_true')
    ap.add_argument('--options',action='store_true')
    ap.add_argument('--benchmark',choices=['before','staged','synthetic']);ap.add_argument('--workers',type=int,default=8)
    args=ap.parse_args()
    if args.prepare:prepare()
    if args.verify:verify()
    if args.options:option_paths()
    if args.benchmark:benchmark(BEFORE if args.benchmark=='before' else STAGE,args.benchmark,args.workers,args.benchmark=='synthetic')
