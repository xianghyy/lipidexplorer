#!/usr/bin/env python3
"""Evidence-scoped XML corrections; real LipidExplorer paired MS2 validation.

Generated spectra test formula/applicability and retrieval. They do not prove
ion formation, abundance, unique isomer identity, or false discovery rates.
Published figure coordinates are separate from downloaded raw peak tables.
"""
from __future__ import annotations
import argparse
import collections
import copy
import hashlib
import html
import json
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
ROOT = Path('/data1/xiahy/software')
sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
from lxml import etree as E
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection
from LipidExplorer.formula import parse_formula
from audit_library_coverage import representative, tokens, write_csv
from deep_theoretical_ms2_20261003 import materialize, score_case, formula, combine, mz, unique_peaks
from validate_library_repairs import expression_atoms
import audit_and_test_all_rules_20261004 as pipeline

P = ROOT/'LipidExplorer/docs/validation/remaining_rules_deep_20261004'
BASE = P/'libraryadd.before.xml'
STAGE = P/'libraryadd.repaired.xml'
LIB = ROOT/'libraryadd.xml'
A = ROOT/'LipidExplorer/docs/validation/all_rules_20261004'
RAW = ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json'
MIP_URL = 'https://publications.mpi-cbg.de/Ejsing_2006_572.pdf'
HP_URL = 'https://pubmed.ncbi.nlm.nih.gov/24214070/'
HP_PROTOCOL = 'https://lipidmaps.org/resources/protocols/Eicosanoids_LCMSMS_Deems.pdf'
HP_2019 = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6630234/'
RENAMES = {490:('12,13-DiHOME', '12,13-DiHOME-d4'), 491:('9,10-DiHOME', '9,10-DiHOME-d4'),
    503:('12,13-EpOME', '12,13-EpOME-d4'), 504:('9,10-EpOME', '9,10-EpOME-d4'),
    513:('13-OxoODE', '13-OxoODE-d3'), 514:('9-OxoODE', '9-OxoODE-d3'), 517:('20:4','AA-d8_20:4')}
SCOPE_NAMES = {413:'10-series neuroprostanes and a dihomo-isofuran',
    418:'A1 and B1 phytoprostanes', 421:'Phytoprostanes and phytofurans',
    425:'F3 isoprostanes and F3 prostaglandins', 426:'17-series F2 dihomo-isoprostanes',
    443:'Mixed oxygenated fatty acids', 464:'6-keto prostaglandins and a keto-phytoprostane',
    475:'5- and 15-hydroperoxy eicosanoid fatty acids', 492:'PGF2 and PGD1, deuterium-labeled'}

def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name, obj):
    (P/(name+'.json')).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n')
    if isinstance(obj,list): write_csv(P/(name+'.csv'),obj)
def runtime(): return {p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}

def stage():
    assert sha(BASE) == read(P/'baseline.json')['sha256']
    assert LIB.read_bytes() == BASE.read_bytes(), 'Production changed since baseline'
    tree=E.parse(str(BASE)); rules=tree.findall('.//lipidIonCondition'); changes=[]
    def add(n,key,ak,z,expr,members=None,name='',basis='',urls=None):
        r=rules[n-1]; pc=r.find('productIonCondition')
        assert key not in {p.get('productKey') for p in pc}
        p=E.SubElement(pc,'productIon',productKey=key,category='C0',level='2',charge=str(z),ionFilter=ak)
        if members:p.set('subKeyFilter',';'.join(m+'@R1' for m in members))
        if name:p.set('name',name)
        p.text=expr
        changes.append(dict(rule_number=n,action='add_product',product_key=key,adduct=ak,charge=z,
            expression=expr,members=members,basis=basis,primary_urls=urls or [],physical_complete_proven=False))
    r=rules[300]; pc=r.find('productIonCondition')
    pc.append(E.Comment(' Ejsing 2006 Fig. 5: direct MS2 head groups; body reports Cer/CerP in ion-trap MS2. Fig. 5C caption says MS3, a documented ambiguity. No MS3-only LCB/FA ions added to -2H. '))
    add(301,'M-2H','-2H',-2,r.findtext('baseStructure')+' + $AI',
        name='Intact doubly deprotonated precursor',basis='Observed precursor in Fig. 5A; not structural-fragment evidence',urls=[MIP_URL])
    add(301,'IP-2H2O-H_from_2H','-2H',-1,'$FM{C6 H8 O7 P1}',
        name='Inositolphosphate minus two waters, single anion',basis='Direct MS2 Fig. 5A, m/z 223.00; elemental subtraction from IP anion',urls=[MIP_URL])
    add(301,'MIP2-head-I-2H','-2H',-2,'$FM{C12 H22 O17 P2}',
        name='Mannosyl-diinositolphosphate minus inositol residue, double anion',
        basis='Direct MS2 Fig. 5A, m/z 250.02; head minus C6H10O5, charge -2',urls=[MIP_URL])
    cer='OCC(C(O)${R1})N${R2}'
    for key,expr,name in [
        ('Cer-H_from_2H',cer+' + $FM{H-1}','Ceramide backbone, single anion'),
        ('CerP-H_from_2H',cer+' + $FM{P1 O3}','Ceramide phosphate backbone, single anion'),
        ('CerP-H2O-H_from_2H',cer+' + $FM{P1 O2 H-2}','Dehydrated ceramide phosphate backbone, single anion')]:
        add(301,key,'-2H',-1,expr,name=name,
            basis='2006 body explicitly reports ion-trap MS2 CerP/CerP-H2O/Cer backbone; Fig. 5C caption ambiguity retained. Constrains total backbone, not separate LCB/FA chains.',urls=[MIP_URL])
    r=rules[474];pc=r.find('productIonCondition')
    pc.append(E.Comment(' Regioisomer-specific negative CID products: 5-position ions are restricted to 5-HpETE / 5S-HpEPE. 15-HpETE nominal 113/219 follows the published keto-like intermediate; exact formulas are supported by 15-Oxo-ETE HR spectra. 15S-HpEPE 111/219/201 are present in LIPID MAPS raw peak tables. '))
    for key in ['diag_155_hp5','diag_129_hp5','diag_201_hp5']:
        p=next(p for p in pc if p.get('productKey')==key)
        p.set('subKeyFilter','5-HpETE@R1;5S-HpEPE@R1')
        changes.append(dict(rule_number=475,action='restrict_member_applicability',product_key=key,
            members=['5-HpETE','5S-HpEPE'],primary_urls=[HP_URL,HP_PROTOCOL,HP_2019],
            basis='Position-specific mechanism and HR standard spectra; no claim that an isolated low-mass ion uniquely determines the molecule'))
    recipes=[('diag_203_hp5ete','C15H23',['5-HpETE'],[HP_URL,HP_2019]),
        ('diag_113_hp15ete','C7H13O',['15-HpETE'],[HP_URL,HP_PROTOCOL,HP_2019]),
        ('diag_111_hp15epe','C7H11O',['15S-HpEPE'],[HP_2019]),
        ('diag_219_hp15','C14H19O2',['15-HpETE','15S-HpEPE'],[HP_URL,HP_2019]),
        ('diag_201_hp15epe','C14H17O',['15S-HpEPE'],[HP_2019])]
    for key,atoms,members,urls in recipes:
        add(475,key,'-H',-1,'$FM{'+' '.join(e+str(v) for e,v in formula(atoms).items())+'}',members,
            name='Member-scoped hydroperoxy fatty acid product',basis='Primary negative CID mechanism and/or measured HR peak tables; exact formula from independent atom mass and source pathway',urls=urls)
    gate=next(g for g in r.findall('evidenceCondition') if g.get('ionFilter')=='-H')
    old_gate=gate.get('requiredAny'); gate.set('requiredAny',';'.join(re.split('[;,]',old_gate)+[x[0] for x in recipes]))
    changes.append(dict(rule_number=475,action='extend_existing_requiredAny',before=old_gate,after=gate.get('requiredAny'),
        basis='Allow newly supported member-specific peaks to satisfy the already existing OxFA evidence condition. No condition added; no requiredAll and no ordinary-lipid gate introduced.'))
    r=rules[496]
    for p in r.findall('.//productIon'):
        if p.get('productKey')=='diag_233_dpgj':p.set('productKey','diag_237_dpgj')
    for g in r.findall('evidenceCondition'):
        for attr in ['requiredAny','requiredAll']:
            if g.get(attr):g.set(attr,g.get(attr).replace('diag_233_dpgj','diag_237_dpgj'))
    r.find('productIonCondition').append(E.Comment(' Legacy diag_233_dpgj renamed diag_237_dpgj: unchanged C15H17D4O2-, m/z 237.17981048. Renaming does not authenticate D retention or ion formation. '))
    changes.append(dict(rule_number=497,action='rename_product_key_only',before='diag_233_dpgj',after='diag_237_dpgj',
        formula='C15H17D4O2',unchanged_mz=mz(formula('C15H17D4O2'),-1),chemical_formation_proven=False))
    groups={g.get('sgKey'):g for g in tree.findall('.//substituentGroup')}
    for n,(old,new) in RENAMES.items():
        r=rules[n-1];group=r.find('substituentCondition/substituentTarget').get('baseKey')
        subs=[s for s in groups[group].findall('substituent') if s.get('subKey')==old];assert len(subs)==1
        refs=[i+1 for i,q in enumerate(rules) if any(t.get('baseKey')==group for t in q.findall('substituentCondition/substituentTarget'))]
        assert refs==[n],refs
        subs[0].set('subKey',new)
        # These seven dedicated single-member groups have no product member filters.
        assert not any(p.get('subKeyFilter') for p in r.findall('.//productIon'))
        changes.append(dict(rule_number=n,action='explicit_isotope_member_name',before=old,after=new,
            group=group,structures_unchanged=True,compatibility='Output member identifiers explicitly contain dN. AA-d8_20:4 preserves the terminal carbon:unsaturation token for the project parser. Previous identifier recorded in rename map.'))
    for n,name in SCOPE_NAMES.items():
        r=rules[n-1];old=r.get('subclassName');r.set('subclassName',name)
        changes.append(dict(rule_number=n,action='clarify_subclass_display_name',before=old,after=name,
            stable_subclass_key=r.get('subclassKey'),basis='Member names and structures already in XML; legacy internal key retained for compatibility, not chemical classification'))
    changed=sorted({x['rule_number'] for x in changes})
    for n in changed:E.indent(rules[n-1],space='    ',level=1);rules[n-1].tail='\n'
    tree.write(str(STAGE),encoding='utf-8',xml_declaration=True)
    before=load_database_condition(str(BASE));after=load_database_condition(str(STAGE))
    assert len(after.lipid_ion_conditions)==534
    assert before.adduct_ions==after.adduct_ions
    for n,(b,a) in enumerate(zip(before.lipid_ion_conditions,after.lipid_ion_conditions),1):
        assert len(b.evidence_conditions)==len(a.evidence_conditions),(n,'new evidence condition')
        assert b.base_structure==a.base_structure and b.adduct_ion_conditions==a.adduct_ion_conditions
        assert b.substituent_targets==a.substituent_targets
        if n not in changed:assert b==a,(n,'unintended rule mutation')
    save('changes',changes)
    save('stage_manifest',dict(before_sha256=sha(BASE),stage_sha256=sha(STAGE),changed_rule_numbers=changed,
        chemical_product_rules=[301,475],display_or_identifier_only_rules=[n for n in changed if n not in (301,475)],
        rules=534,products_before=sum(len(r.product_ions) for r in before.lipid_ion_conditions),
        products_after=sum(len(r.product_ions) for r in after.lipid_ion_conditions),
        ordinary_gate_additions=0,evidence_condition_count_unchanged=True,
        existing_gate_reference_updates=[475,497],runtime_before=runtime(),deployed=False,
        primary_sources=[MIP_URL,HP_URL,HP_PROTOCOL,HP_2019]))
    print('Staged',read(P/'stage_manifest.json')['changed_rule_numbers'],flush=True)

def adapted_keys(n,keys):
    if n in RENAMES:return {s:RENAMES[n][1] if v==RENAMES[n][0] else v for s,v in keys.items()}
    return keys

def prepare():
    old=load_database_condition(str(BASE));db=load_database_condition(str(STAGE))
    affected=set(read(P/'stage_manifest.json')['changed_rule_numbers'])
    rawdata=[s for s in read(A/'lipidmaps_dataset/experimental_dataset.json') if s['audit_rule_number'] in affected]
    seen={};duplicates=[];measured=[]
    for s in rawdata:
        q=copy.deepcopy(s); q['expected_member']=adapted_keys(q['audit_rule_number'],q['expected_member'])
        signature=(q['audit_rule_number'],tuple(sorted(q['expected_member'].items())),
            tuple((p['mz'],p['intensity']) for p in q['payload']['ms2']))
        if signature in seen:duplicates.append(dict(id=q['id'],same_peak_table_as=seen[signature]));continue
        seen[signature]=q['id'];measured.append(q)
    paired=[]
    for s in measured:
        n=s['audit_rule_number'];rows={}
        for tag,d,keys in [('before',old,s['expected_member']),('after',db,s['expected_member'])]:
            c=materialize(d,n,'-H',keys);ss,tt,gate=score_case(d,n,'-H',c,s['payload']['ms2'])
            rows[tag]=dict(matched_ions=ss.matched_ions,matched_keys=sorted({m.product_key for m in ss.matched}),
                existing_gate_passed=gate,matched=[dict(key=m.product_key,mz=m.theoretical_mz,observed=m.observed_mz) for m in ss.matched])
        paired.append(dict(id=s['id'],rule_number=n,member=s['expected_member'],reference_url=s['reference_url'],**rows))
    save('measured_duplicate_records',duplicates);save('measured_known_candidate_paired',paired)
    records=copy.deepcopy(measured);controls=[];target_rows=[];synthetic=[]
    def case(n,ak,keys,peaks,tag,source,**extra):
        c=materialize(db,n,ak,keys)
        return dict(id=tag,source=source,synthetic=True,audit_rule_number=n,expected_member=keys,
            expected_adduct=ak,reference_name=str(keys),chemical_formation_proven=False,
            abundance_is_arbitrary=True,**extra,payload=dict(precursor_mz=c.precursor_mz,
                polarity='negative' if db.adduct_ions[ak].charge<0 else 'positive',precursor_tol_ppm=8.,
                product_tol_ppm=8.,product_threshold=0.,top_n=30,ms2=peaks))
    for n in sorted(affected):
        r=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,r)
        if len(prep.needed)==1:
            s=prep.needed[0]; selections=[{s:o.sub_key} for o in prep.options[s]]
        else:
            selections=[{'R1':'t18:0','R2':'h26:0'},{'R1':'t20:0','R2':'h26:0'},
                {'R1':'d18:1','R2':'16:0'},{'R1':'d18:0','R2':'h16:0'},
                {'R1':'t18:1','R2':'h24:0'},{'R1':'d18:1','R2':'h24:0'}]
        for i,keys in enumerate(selections):
            for ak in sorted(set().union(*(tokens(a) for a in r.adduct_ion_conditions))):
                c=materialize(db,n,ak,keys);_,targets,_=score_case(db,n,ak,c,[])
                atoms=[]
                for t in targets:
                    pi=r.product_ions[t['pi_index']];a=expression_atoms(pi.expression,c.variables_smiles,db.adduct_ions[ak])
                    assert abs(mz(a,pi.charge)-t['theoretical_mz'])<1e-5
                    assert all(v>=0 for v in a.values())
                    target_rows.append(dict(rule_number=n,adduct=ak,member=keys,product_key=t['product_key'],
                        atoms=a,theoretical_mz=t['theoretical_mz'],passed=True))
                masses=[t['theoretical_mz'] for t in targets]
                variants=[('all',unique_peaks((m,1000.) for m in masses),True),
                    ('within_3ppm',unique_peaks((m*(1+(3 if j%2 else -3)*1e-6),1000.) for j,m in enumerate(masses)),True)]
                decoys=[]
                for m in masses:
                    shift=15.
                    while any(abs(m*(1+shift*1e-6)-v)/v*1e6<=8 for v in masses):shift+=10
                    decoys.append((m*(1+shift*1e-6),1000.))
                variants.append(('outside_all_windows',unique_peaks(decoys),False))
                for name,peaks,allmatch in variants:
                    ss,_,gate=score_case(db,n,ak,c,peaks)
                    actual={m.product_key for m in ss.matched};expected={t['product_key'] for t in targets}
                    passed=actual==expected if allmatch else not actual
                    controls.append(dict(rule_number=n,adduct=ak,member=keys,variant=name,passed=passed,
                        matched_keys=sorted(actual),existing_gate_passed=gate))
                    assert passed,(n,ak,keys,name)
                if i==0:
                    s=case(n,ak,keys,variants[0][1],f'GENERATED_R{n}_A{ak}',
                        'Rule-derived MS2 self-consistency; no physical validation')
                    records.append(s);synthetic.append(s)
    # Independent chemistry arithmetic for MIP2C: free LCB + free FA - H2O;
    # phosphate adds HPO3. No XML fragment expression is used to generate peaks.
    k={'R1':'t18:0','R2':'h26:0'}
    cer=combine(('C18H39NO3',1),('C26H52O3',1),('H2O',-1))
    cerp=combine((cer,1),('HPO3',1))
    independent=[('Cer-H_from_2H',combine((cer,1),('H',-1)),-1),
        ('CerP-H_from_2H',combine((cerp,1),('H',-1)),-1),
        ('CerP-H2O-H_from_2H',combine((cerp,1),('H3O',-1)),-1),
        ('IP-2H2O-H_from_2H',combine(('C6H13O9P',1),('H',-1),('H2O',-2)),-1),
        ('MIP2-head-I-2H',combine(('C18H34O22P2',1),('H',-2),('C6H10O5',-1)),-2)]
    before_after=[]
    for key,atoms,z in independent:
        peaks=[dict(mz=mz(atoms,z),intensity=1000.)]
        s=case(301,'-2H',k,peaks,'INDEPENDENT_MIP2C_'+key,
            'Independent free-monomer/known-headgroup formula synthetic',independent_atoms=atoms,
            expected_product=key,reference_url=MIP_URL)
        records.append(s);synthetic.append(s)
        for tag,d in [('before',old),('after',db)]:
            c=materialize(d,301,'-2H',k);ss,_,gate=score_case(d,301,'-2H',c,peaks)
            keys={m.product_key for m in ss.matched}
            before_after.append(dict(id=s['id'],library=tag,expected_product=key,matched_keys=sorted(keys),
                expected_product_matched=key in keys,independent_atoms=atoms,mz=mz(atoms,z)))
            if tag=='after':assert key in keys
    # Source nominal peaks/HR formula assignments, independently atom-summed.
    hp=[('5-HpETE','diag_203_hp5ete','C15H23'),('15-HpETE','diag_113_hp15ete','C7H13O'),
        ('15-HpETE','diag_219_hp15','C14H19O2'),('15S-HpEPE','diag_111_hp15epe','C7H11O'),
        ('15S-HpEPE','diag_219_hp15','C14H19O2'),('15S-HpEPE','diag_201_hp15epe','C14H17O')]
    for member,key,atoms in hp:
        peaks=[dict(mz=mz(formula(atoms),-1),intensity=1000.)];keys={'R1':member}
        s=case(475,'-H',keys,peaks,'INDEPENDENT_HP_'+member+'_'+key,
            'Primary-mechanism/HR-formula synthetic; no empirical intensity prediction',expected_product=key,
            independent_atoms=formula(atoms),reference_url=HP_URL if member!='15S-HpEPE' else HP_2019)
        records.append(s);synthetic.append(s)
        for tag,d in [('before',old),('after',db)]:
            c=materialize(d,475,'-H',keys);ss,_,gate=score_case(d,475,'-H',c,peaks)
            matched={m.product_key for m in ss.matched}
            before_after.append(dict(id=s['id'],library=tag,expected_product=key,matched_keys=sorted(matched),
                expected_product_matched=key in matched,existing_gate_passed=gate))
            if tag=='after':assert key in matched and gate
    # Every fixed diagnostic must be active exactly in its declared member set.
    scopes=[]
    for key in ['diag_155_hp5','diag_129_hp5','diag_201_hp5']+[x[1] for x in hp]:
        pi=next(p for p in db.lipid_ion_conditions[474].product_ions if p.product_key==key)
        allowed={v.rsplit('@',1)[0] for v in pi.sub_key_filter.split(';')}
        for member in ['5-HpETE','15-HpETE','5S-HpEPE','15S-HpEPE']:
            c=materialize(db,475,'-H',{'R1':member});_,tt,_=score_case(db,475,'-H',c,[])
            active=key in {t['product_key'] for t in tt}
            scopes.append(dict(rule_number=475,key=key,member=member,active=active,passed=active==(member in allowed)))
    # Label changes preserve formulas, isotopes, molecular graphs, and all masses.
    equivalence=[]
    for n,(oldkey,newkey) in RENAMES.items():
        bp=_get_rule_prep(old,old.lipid_ion_conditions[n-1]);ap=_get_rule_prep(db,db.lipid_ion_conditions[n-1])
        for site in bp.options:
            assert len(bp.options[site])==len(ap.options[site])
            for b,a in zip(bp.options[site],ap.options[site]):
                assert (b.mass,b.index_mass,b.smiles,b.residue_formula,b.carbon_count,b.double_bond_count,b.modification_keys,b.isotope_count)==(a.mass,a.index_mass,a.smiles,a.residue_formula,a.carbon_count,a.double_bond_count,a.modification_keys,a.isotope_count),(n,'Candidate-option composition metadata changed')
        for ak in sorted(set().union(*(tokens(a) for a in db.lipid_ion_conditions[n-1].adduct_ion_conditions))):
            b=materialize(old,n,ak,{'R1':oldkey});a=materialize(db,n,ak,{'R1':newkey})
            _,bt,_=score_case(old,n,ak,b,[]);_,at,_=score_case(db,n,ak,a,[])
            passed=(a.formula==b.formula and a.smiles==b.smiles and a.precursor_mz==b.precursor_mz
                and [(t['product_key'],t['theoretical_mz']) for t in bt]==[(t['product_key'],t['theoretical_mz']) for t in at])
            equivalence.append(dict(rule_number=n,adduct=ak,before_member=oldkey,after_member=newkey,
                formula=a.formula,precursor=a.precursor_mz,passed=passed));assert passed
    save('independent_fragment_before_after',before_after);save('member_scope_controls',scopes)
    save('isotope_label_equivalence',equivalence);save('affected_target_atom_checks',target_rows);save('affected_controls',controls)
    (P/'dataset').mkdir(exist_ok=True)
    (P/'dataset/experimental_dataset.json').write_text(json.dumps(records,ensure_ascii=False,indent=2)+'\n')
    save('preparation_summary',dict(stage_sha256=sha(STAGE),measured_unique_cases=len(measured),
        measured_unique_peak_tables=len({tuple((p['mz'],p['intensity']) for p in s['payload']['ms2']) for s in measured}),
        measured_rules=sorted({s['audit_rule_number'] for s in measured}),duplicates=len(duplicates),
        generated_pipeline_cases=len(synthetic),independent_fragment_cases=11,atom_checks=len(target_rows),
        context_controls=len(controls),scope_checks=len(scopes),isotope_equivalence_checks=len(equivalence),
        failures=sum(not x['passed'] for x in controls+scopes+equivalence),
        synthetic_limit='Self-consistency/independent formula tests, not real MS2 validation. No raw MIP2C or raw 15-HpETE table available.'))
    print('Prepared',read(P/'preparation_summary.json'),flush=True)

def init_worker(library,output):
    pipeline.P=Path(output);pipeline.init_worker(library)
def run_one(sample): return pipeline.run_one(sample)
def benchmark(library,tag,workers):
    out=P/tag;out.mkdir(exist_ok=True);rows=[];data=read(P/'dataset/experimental_dataset.json')
    if tag=='before':
        for s in data:
            n=s['audit_rule_number']
            if n in RENAMES:
                old,new=RENAMES[n]
                s['expected_member']={site:old if value==new else value for site,value in s['expected_member'].items()}
    with ProcessPoolExecutor(max_workers=workers,initializer=init_worker,initargs=(str(library),str(out))) as pool:
        jobs={pool.submit(run_one,s):s for s in data}
        for i,f in enumerate(as_completed(jobs),1):
            row=f.result();rows.append(row)
            if i%20==0:print(tag,i,'/',len(data),flush=True)
    rows.sort(key=lambda r:r['id']);save(tag+'_pipeline_rows',rows)
    summary=dict(library=str(library),library_sha256=sha(library),cases=len(rows),errors=[r for r in rows if 'error' in r],
        expected_rule_returned=sum(r.get('expected_rule_returned',False) for r in rows),
        expected_member_accepted=sum(r.get('expected_member_accepted_before_display',False) for r in rows),
        missing_rule=[r for r in rows if not r.get('expected_rule_returned')],
        missing_member=[r for r in rows if not r.get('expected_member_accepted_before_display')])
    save(tag+'_pipeline_summary',summary);print(tag,'complete',summary['cases'],'errors',len(summary['errors']),flush=True)

def review_fa_sources():
    """Fresh primary records; quality and isotope ambiguity precede interpretation."""
    directory=P/'references/massbank';manifest={x['id']:x for x in read(directory/'manifest.json')}
    db=load_database_condition(str(STAGE));rows=[];dataset=[];exploratory=[];duplicates=[];seen={}
    for path in sorted(directory.glob('*.txt')):
        text=path.read_text();ident=path.stem
        atoms=formula(re.search(r'^CH\$FORMULA: (\S+)',text,re.M)[1])
        precursor=float(re.search(r'PRECURSOR_M/Z (\S+)',text)[1])
        key='16:0' if atoms['C']==16 else '20:4';n=1 if atoms['C']==16 else 2
        peaks=[]
        for line in text.split('PK$PEAK: m/z int. rel.int.\n')[1].splitlines():
            fields=line.split()
            if len(fields)==3:
                try:peaks.append(dict(mz=float(fields[0]),intensity=float(fields[1])))
                except ValueError:pass
        assert len(peaks)==int(re.search(r'PK\$NUM_PEAK: (\d+)',text)[1]),ident
        c=materialize(db,n,'-H',{'R1':key});ss,_,gate=score_case(db,n,'-H',c,peaks)
        expected_parent=mz(combine((atoms,1),('H',-1)),-1)
        ordinary=mz(combine((atoms,1),('H3O',-1)),-1)
        radical=mz(combine((atoms,1),('H2O',-1)),-1)
        isotope=ordinary+1.00335483507
        hits=lambda m:[dict(**p,ppm=(p['mz']-m)/m*1e6) for p in peaks if abs(p['mz']-m)/m*1e6<=8]
        qualified=ident.startswith(('BS','IA')) and abs(precursor-expected_parent)/expected_parent*1e6<=8
        name=re.search(r'^CH\$NAME: (.+)$',text,re.M)[1]
        isotope_conflict=ident.startswith('IA') and '[d8]' in name
        status=('Qualified high-resolution source; carbon/unsaturation-level expectation only' if qualified else
            'Source name explicitly AA-[d8], but submitted formula and SMILES omit D; inspect in a separate D8-composition hypothesis set' if isotope_conflict else
            'Rounded low-resolution data cannot separate 13C dehydration peak from proposed radical' if ident.startswith('MT') else
            'Peak table has no expected molecular ion within 8ppm; source annotation alone does not authenticate spectral quality')
        row=dict(id=ident,rule_number=n,member=key,source_url=manifest[ident]['url'],source_sha256=sha(path),
            source_formula=atoms,precursor=precursor,precursor_ppm=(precursor-expected_parent)/expected_parent*1e6,
            parent_mz=expected_parent,parent_hits=hits(expected_parent),ordinary_dehydration_mz=ordinary,
            ordinary_dehydration_hits=hits(ordinary),extra_radical_mz=radical,extra_radical_hits=hits(radical),
            dehydration_13C_mz=isotope,dehydration_13C_hits=hits(isotope),matched_keys=[m.product_key for m in ss.matched],
            qualified=qualified,quality_status=status,absence_does_not_prove_impossible=True)
        rows.append(row)
        if isotope_conflict:
            k={'R1':RENAMES[517][1]};labeled=materialize(db,517,'-H',k)
            assert abs(precursor-labeled.precursor_mz)/labeled.precursor_mz*1e6<8
            ds,_,_=score_case(db,517,'-H',labeled,peaks)
            target=mz(formula('C15H18D7'),-1)
            row['isotope_hypothesis']=dict(formula=labeled.formula,precursor=labeled.precursor_mz,
                source_precursor_ppm=(precursor-labeled.precursor_mz)/labeled.precursor_mz*1e6,
                matched_keys=[m.product_key for m in ds.matched],uncovered_212_formula='C15H18D7',
                uncovered_212_mz=target,observations=hits(target),isotope_position_authenticated=False)
            exploratory.append(dict(id='EXPLORATORY_D8_'+ident,source='Measured AA-d8 MS2 with isotope metadata conflict',
                synthetic=False,reference_url=manifest[ident]['url'],reference_name=name,audit_rule_number=517,
                expected_member=k,expected_adduct='-H',independent_holdout=False,exploratory=True,
                imputed_composition='C20H24D8O2 from name and precursor; source formula/SMILES omit D',
                isotope_position_authenticated=False,not_used_for_fragment_changes=True,
                payload=dict(precursor_mz=precursor,polarity='negative',precursor_tol_ppm=8.,product_tol_ppm=8.,
                    product_threshold=0.,top_n=20,ms2=peaks)))
        if not qualified:continue
        signature=(precursor,tuple((p['mz'],p['intensity']) for p in peaks))
        if signature in seen:duplicates.append(dict(id=ident,same_peak_table_as=seen[signature]));continue
        seen[signature]=ident
        dataset.append(dict(id='FRESH_MASSBANK_'+ident,source='Fresh downloaded MassBank measured FA MS2',synthetic=False,
            reference_url=manifest[ident]['url'],reference_name=key,audit_rule_number=n,expected_member={'R1':key},
            expected_adduct='-H',independent_holdout=True,not_used_for_fragment_changes=True,
            structural_resolution='Carbon count and unsaturation only; no double-bond positional authentication',
            payload=dict(precursor_mz=precursor,polarity='negative',precursor_tol_ppm=8.,product_tol_ppm=8.,
                product_threshold=0.,top_n=20,ms2=peaks)))
    save('fa_fresh_data_review',rows);save('fa_duplicate_sources',duplicates);save('fa_fresh_dataset',dataset)
    save('fa_isotope_exploratory_dataset',exploratory)
    save('fa_source_summary',dict(downloaded=len(rows),qualified=sum(x['qualified'] for x in rows),
        unique_qualified_cases=len(dataset),excluded=sum(not x['qualified'] for x in rows),
        isotope_conflict_exploratory_cases=len(exploratory),
        radical_matching_records=sum(bool(x['extra_radical_hits']) for x in rows if x['qualified']),
        ordinary_dehydration_records=sum(bool(x['ordinary_dehydration_hits']) for x in rows if x['qualified']),
        caution='No radical match is not a proof of impossibility. Unqualified records are not positive/negative rule validation.'))
    print('Fresh FA',read(P/'fa_source_summary.json'),flush=True)

def benchmark_fa(library,tag,workers):
    out=P/('fa_'+tag);out.mkdir(exist_ok=True);rows=[]
    data=read(P/'fa_fresh_dataset.json')+read(P/'fa_isotope_exploratory_dataset.json')
    if tag=='before':
        for s in data:
            n=s['audit_rule_number']
            if n in RENAMES:
                old,new=RENAMES[n];s['expected_member']={k:old if v==new else v for k,v in s['expected_member'].items()}
    with ProcessPoolExecutor(max_workers=workers,initializer=init_worker,initargs=(str(library),str(out))) as pool:
        rows=[f.result() for f in as_completed([pool.submit(run_one,s) for s in data])]
    rows.sort(key=lambda r:r['id']);save('fa_'+tag+'_pipeline_rows',rows)
    save('fa_'+tag+'_pipeline_summary',dict(library_sha256=sha(library),cases=len(rows),
        errors=[r for r in rows if 'error' in r],expected_rule_returned=sum(r.get('expected_rule_returned',False) for r in rows),
        expected_member_accepted=sum(r.get('expected_member_accepted_before_display',False) for r in rows)))
    print('Fresh FA pipeline',tag,len(rows),flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--stage',action='store_true');a.add_argument('--prepare',action='store_true')
    a.add_argument('--benchmark',choices=['before','after','production']);a.add_argument('--workers',type=int,default=6)
    a.add_argument('--review-fa',action='store_true');a.add_argument('--fa-benchmark',choices=['before','after','production'])
    x=a.parse_args()
    if x.stage:stage()
    if x.prepare:prepare()
    if x.benchmark:benchmark({'before':BASE,'after':STAGE,'production':LIB}[x.benchmark],x.benchmark,x.workers)
    if x.review_fa:review_fa_sources()
    if x.fa_benchmark:benchmark_fa({'before':BASE,'after':STAGE,'production':LIB}[x.fa_benchmark],x.fa_benchmark,x.workers)
