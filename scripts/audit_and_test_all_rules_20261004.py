#!/usr/bin/env python3
"""Per-rule and per-product audit, actual-project synthetic and measured replay.

Rule-derived spectra certify computational consistency, not physical chemistry.
Measured duplicate peak tables are deduplicated. No ranking/runtime edits.
"""
import argparse
import collections
import copy
import hashlib
import html
import itertools
import json
import math
import multiprocessing
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
ROOT=Path('/data1/xiahy/software');sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from lxml import etree as E
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import (_get_rule_prep,_candidate_from_selection,
    _selection_composition_allowed,build_rule_mz_ranges)
from LipidExplorer.formula import parse_formula
from LipidExplorer.prediction import identify_record
from LipidExplorer.parallel_worker import process_single_rule_task
from LipidExplorer.cli import _parse_predict_input
from audit_library_coverage import representative,write_csv,tokens
from whole_rule_audit_20261003 import materialize,score,formula
from deep_theoretical_ms2_20261003 import score_case,unique_peaks,mz

LIB=ROOT/'libraryadd.xml';P=ROOT/'LipidExplorer/docs/validation/all_rules_20261004'
STAGE=P/'libraryadd.pc_diether_candidate.xml';BEFORE=P/'libraryadd.before.xml'
SRC=ROOT/'LipidExplorer/docs/validation/remote_data_20261003/sources'
DB=RANGES=LIBPATH=None

def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,value):
    (P/(name+'.json')).write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n')
    if isinstance(value,list):write_csv(P/(name+'.csv'),value)
def runtime():return {p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}

def stage_pc():
    P.mkdir(exist_ok=True)
    if BEFORE.exists():assert LIB.read_bytes()==BEFORE.read_bytes()
    else:BEFORE.write_bytes(LIB.read_bytes())
    tree=E.parse(str(BEFORE));rules=tree.findall('.//lipidIonCondition');r=rules[533]
    assert r.get('classKey')=='PC' and r.get('subclassKey')=='dialkyl'
    r.find('adductIonCondition').text='+H;+CH3COO'
    pc=r.find('productIonCondition')
    additions=[('C5H14N1O1','+H',1,'$FM{C5 H14 N1 O1}'),
        ('C2H6O4P1','+H',1,'$FM{C2 H6 O4 P1}'),
        ('M-CH3','+CH3COO',-1,r.findtext('baseStructure')+' + $FM{C-1 H-3}')]
    for key,ak,z,expr in additions:
        node=E.SubElement(pc,'productIon',productKey=key,category='C0',level='2',charge=str(z),ionFilter=ak)
        node.text=expr
    E.indent(r,space='    ',level=1);r.tail='\n'
    tree.write(str(STAGE),encoding='utf-8',xml_declaration=True)
    old=load_database_condition(str(BEFORE));new=load_database_condition(str(STAGE))
    assert len(new.lipid_ion_conditions)==534
    assert old.adduct_ions==new.adduct_ions and old.substituent_groups==new.substituent_groups
    assert old.lipid_ion_conditions[:533]==new.lipid_ion_conditions[:533]
    assert all(a.evidence_conditions==b.evidence_conditions for a,b in zip(old.lipid_ion_conditions,new.lipid_ion_conditions))
    save('changes',dict(before_sha256=sha(BEFORE),staged_sha256=sha(STAGE),changed_rules=[534],
        new_ordinary_gates=0,new_evidence_conditions=0,ranking_changed=False,runtime_sha256=runtime(),
        additions=[dict(product_key=k,adduct=a,charge=z,expression=e) for k,a,z,e in additions],
        sources=['https://documents.thermofisher.com/TFS-Assets/CMD/posters/PN-64140-Plasma-Lipid-Profiling-ASMS2014-PN64140-EN.pdf',
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC6433904/'],deployed=False))
    rows=read(SRC/'PNNL-LIPIDS-POSITIVE.json');standards=[];seen={};duplicates=[]
    for x in rows:
        if 'PC(O-16:0/O-16:0)' not in x['Compound_Name']:continue
        peaks=json.loads(x['peaks_json']);signature=hashlib.sha256(json.dumps(peaks,sort_keys=True).encode()).hexdigest()
        if signature in seen:
            duplicates.append(dict(id=x['spectrum_id'],same_peak_table_as=seen[signature]));continue
        seen[signature]=x['spectrum_id']
        standards.append(dict(id=x['spectrum_id'],source='PNNL commercial diether PC standard',
            reference_name='PC(O-16:0/O-16:0)',reference_url=x['url'],audit_rule_number=534,
            expected_member={'R1':'O-16:0','R2':'O-16:0'},expected_classes=['PC'],expected_subclasses=['dialkyl'],
            expected_adduct='+H',synthetic=False,independent_holdout=False,instrument=x['Instrument'],
            raw_peak_table_sha256=signature,payload=dict(precursor_mz=float(x['Precursor_MZ']),polarity='positive',
                precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=20,
                ms2=[dict(mz=m,intensity=i) for m,i in peaks])))
    save('pc_standard_duplicate_records',duplicates)
    save('pc_unique_standards',standards)
    observations=[]
    for s in standards:
        for key,text in [('C5H14N1O1','C5H14NO'),('C2H6O4P1','C2H6O4P')]:
            theoretical=mz(formula(text),1)
            hits=[dict(**p,ppm_error=(p['mz']-theoretical)/theoretical*1e6) for p in s['payload']['ms2']
                if abs(p['mz']-theoretical)/theoretical*1e6<=8]
            observations.append(dict(id=s['id'],instrument=s['instrument'],product_key=key,formula=text,
                theoretical_mz=theoretical,observations=hits,physical_isomer_specificity_proven=False))
    save('pc_new_measured_product_checks',observations)
    print('Staged PC products',len(new.lipid_ion_conditions[533].product_ions),
        'distinct measured peak tables',len(standards),'identical duplicate records',len(duplicates),flush=True)

def prepare():
    db=load_database_condition(str(STAGE));paths=read(P/'numeric/paths.json')
    assert read(P/'numeric/summary.json')['sha256']==sha(STAGE)
    samples=[];contexts=[];controls=[];products=[];ledgers=[]
    historical={r['rule_number']:r for r in read(ROOT/'LipidExplorer/docs/validation/library_whole_audit_20261003/all_533_rule_ledger.json')}
    for n,r in enumerate(db.lipid_ion_conditions,1):
        prep=_get_rule_prep(db,r);selections=[]
        for variant in [0,1]:
            selected=representative(r,prep,variant)
            if selected is not None and selected not in selections:selections.append(selected)
        if len(prep.needed)==1 and r.evidence_conditions:
            site=prep.needed[0]
            for index in range(len(prep.options[site])):
                selection={site:index}
                if _selection_composition_allowed(r,prep,selection) and selection not in selections:selections.append(selection)
        # Member-scoped products get a legal witnessing combination, even if
        # the ordinary representatives would never exercise that member.
        for pi in r.product_ions:
            for item in (pi.sub_key_filter or '').split(';'):
                pair=item.rsplit('@',1)
                if len(pair)!=2 or pair[1] not in prep.options or not selections:continue
                member,site=pair
                if any(prep.options[site][s[site]].sub_key==member for s in selections):continue
                for index,o in enumerate(prep.options[site]):
                    if o.sub_key!=member:continue
                    s={**selections[0],site:index}
                    if _selection_composition_allowed(r,prep,s):selections.append(s);break
        generated=collections.Counter();per_rule=[]
        adducts=sorted(set().union(*(tokens(s) for s in r.adduct_ion_conditions)))
        for ak in adducts:
            ai=db.adduct_ions[ak]
            for si,selection in enumerate(selections):
                c=_candidate_from_selection(rule=r,prep=prep,selected=selection,adduct=ai,
                    adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
                assert c is not None,(n,ak,selection)
                _,tt=score(db,n,ak,c,[]);generated.update({t['pi_index'] for t in tt})
                all_peaks=unique_peaks((t['theoretical_mz'],1000.) for t in tt)
                ss,_,gate=score_case(db,n,ak,c,all_peaks)
                all_pairs={(t['pi_index'],t['target_ordinal']) for t in tt}
                matched_pairs={(m.product_local_index,m.target_ordinal) for m in ss.matched}
                target_mzs=[t['theoretical_mz'] for t in tt]
                decoy=[]
                for p in all_peaks:
                    shift=12.
                    while any(abs(p['mz']*(1+shift*1e-6)-m)/m*1e6<=8 for m in target_mzs):shift+=8.
                    decoy.append(dict(mz=p['mz']*(1+shift*1e-6),intensity=p['intensity']))
                off,_,_=score_case(db,n,ak,c,decoy)
                jitter=[dict(mz=p['mz']*(1+3e-6),intensity=p['intensity']) for p in all_peaks]
                within,_,_=score_case(db,n,ak,c,jitter)
                base=dict(rule_number=n,adduct=ak,sample=si,member=dict(c.variables_sub_key))
                for variant,passed,expected,actual in [
                    ('all_targets',all_pairs==matched_pairs,len(all_pairs),len(matched_pairs)),
                    ('within_3ppm',all_pairs=={(m.product_local_index,m.target_ordinal) for m in within.matched},len(all_pairs),len(within.matched)),
                    ('outside_all_target_windows',not off.matched,0,len(off.matched))]:
                    controls.append(dict(**base,variant=variant,passed=passed,expected=expected,actual=actual))
                info=dict(**base,formula=c.formula,precursor_mz=c.precursor_mz,target_count=len(tt),
                    full_target_gate_passed=gate,generated_products=sorted({t['pi_index'] for t in tt}))
                contexts.append(info);per_rule.append((info,c,all_peaks))
        assert per_rule,(n,'No legal context')
        chosen,c,peaks=max(per_rule,key=lambda v:(v[0]['full_target_gate_passed'],v[0]['target_count'],-v[0]['sample']))
        samples.append(dict(id=f'WHOLE_R{n:03}',source='Synthetic rule self-consistency',
            reference_name=f'{r.class_key}/{r.subclass_key}',reference_url='',audit_rule_number=n,
            expected_member=dict(c.variables_sub_key),expected_classes=[r.class_key],expected_subclasses=[r.subclass_key],
            expected_adduct=chosen['adduct'],expected_known_gate=chosen['full_target_gate_passed'],synthetic=True,
            chemical_formation_proven=False,independent_formula_recipe=False,
            payload=dict(precursor_mz=c.precursor_mz,polarity='positive' if db.adduct_ions[chosen['adduct']].charge>0 else 'negative',
                precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=20,ms2=peaks)))
        product_rows=[]
        for index,pi in enumerate(r.product_ions):
            row=dict(rule_number=n,product_index=index,product_key=pi.product_key,expression=pi.expression,
                charge=pi.charge,level=pi.level,ion_filter=pi.ion_filter,sub_key_filter=pi.sub_key_filter,
                parent_key=pi.parent_key,numeric_witnesses=generated[index],numeric_witness_available=bool(generated[index]),
                individual_physical_validation_complete=False)
            product_rows.append(row);products.append(row)
        prior=historical.get(n,{})
        ledgers.append(dict(rule_number=n,class_key=r.class_key,subclass_key=r.subclass_key,
            declared_products=len(r.product_ions),contexts=len(per_rule),
            products_without_numeric_witness=[x['product_key'] for x in product_rows if not x['numeric_witness_available']],
            prior_review_findings=prior.get('findings',[]),prior_scientific_notes=prior.get('prior_scientific_notes',{}),
            historical_findings_must_be_reconciled_with_current_XML=True,
            chemical_complete_proven=False,experimental_coverage_complete=False))
        if n%50==0:print('Prepared rule',n,'/534; contexts',len(contexts),'controls',len(controls),flush=True)
    assert {r['rule_number'] for r in ledgers}==set(range(1,535))
    save('all_534_rule_ledger',ledgers);save('all_product_checks',products)
    save('all_context_checks',contexts);save('program_controls',controls)
    (P/'synthetic_dataset').mkdir(exist_ok=True)
    (P/'synthetic_dataset/experimental_dataset.json').write_text(json.dumps(samples,ensure_ascii=False,indent=2))
    # Published figure coordinates are explicitly distinguished from raw MS2.
    paper=dict(id='PUBLISHED_DIETHER_PC_ACETATE',source='Published MS2 figure coordinates; rounded, not raw spectrum',
        reference_name='PC(O-18:0/O-18:0)',reference_url='https://pmc.ncbi.nlm.nih.gov/articles/PMC6433904/',
        audit_rule_number=534,expected_member={'R1':'O-18:0','R2':'O-18:0'},expected_classes=['PC'],
        expected_subclasses=['dialkyl'],expected_adduct='+CH3COO',synthetic=True,
        chemical_formation_proven_for_reported_ion=True,arbitrary_intensity=True,
        payload=dict(precursor_mz=820.68,polarity='negative',precursor_tol_ppm=8.,product_tol_ppm=8.,
            product_threshold=0.,top_n=20,ms2=[dict(mz=746.64,intensity=1000.)]))
    measured=read(P/'pc_unique_standards.json')+[paper]
    # Independently component-derived positive headgroup controls.
    for name,text in [('CHOLINE','C5H14NO'),('ETHYL_PHOSPHATE','C2H6O4P')]:
        cand=materialize(db,534,'+H',{'R1':'O-16:0','R2':'O-16:0'})
        measured.append(dict(id='INDEPENDENT_PC_'+name,source='Independent headgroup formula synthetic',
            reference_name='PC(O-16:0/O-16:0)',reference_url='',audit_rule_number=534,
            expected_member={'R1':'O-16:0','R2':'O-16:0'},expected_classes=['PC'],expected_subclasses=['dialkyl'],
            expected_adduct='+H',synthetic=True,chemical_formation_proven=False,independent_formula_recipe=True,
            payload=dict(precursor_mz=cand.precursor_mz,polarity='positive',precursor_tol_ppm=8.,product_tol_ppm=8.,
                product_threshold=0.,top_n=20,ms2=[dict(mz=mz(formula(text),1),intensity=1000.)])))
    (P/'targeted_dataset').mkdir(exist_ok=True)
    (P/'targeted_dataset/experimental_dataset.json').write_text(json.dumps(measured,ensure_ascii=False,indent=2))
    save('preparation_summary',dict(library_sha256=sha(STAGE),rules=534,products=len(products),contexts=len(contexts),
        controls=len(controls),control_failures=sum(not x['passed'] for x in controls),
        products_without_witness=sum(not x['numeric_witness_available'] for x in products),
        synthetic_whole_pipeline_records=len(samples),measured_unique_diether_peak_tables=len(read(P/'pc_unique_standards.json')),
        limitation='Whole-library qualitative self-consistency, member-filter witnesses and bounded contexts; no exhaustive chain combinations or universal chemistry proof.'))
    print('Preparation complete',read(P/'preparation_summary.json'),flush=True)

def init_worker(library):
    global DB,RANGES,LIBPATH
    LIBPATH=library;DB=load_database_condition(library);RANGES=build_rule_mz_ranges(DB)

def run_one(s):
    started=time.monotonic();n=s['audit_rule_number'];ak=s['expected_adduct']
    args=SimpleNamespace(class_key=None,n_workers=1,chain_mode='auto',include_labeled=True,
        precursor_wide_tol_ppm=10.,polarity=None,ignore_input_polarity=False,debug=False,
        max_per_class=30,max_per_class_subclass_adduct=2,evidence_file=None,evidence_dir=None,library=LIBPATH)
    out=P/('whole_pipeline' if s['id'].startswith('WHOLE_') else 'targeted_pipeline');out.mkdir(exist_ok=True)
    dest=out/(s['id']+'.json');digest=sha(Path(LIBPATH))
    try:
        prediction=identify_record(s['payload'],args,DB,RANGES);result=prediction['results']
        positions=[i for i,r in enumerate(result,1) if r['details']['rule_local_index']==n-1 and r['adduct']==ak]
        inp=_parse_predict_input(s['payload'],args=args)
        pairs=process_single_rule_task(DB,DB.lipid_ion_conditions[n-1],ak,inp,10.,5.,'auto',False)
        exact=[x[1] for x in pairs if dict(x[1].variables_sub_key or {})==s['expected_member']]
        metrics=dict(id=s['id'],rule_number=n,source=s['source'],synthetic=s['synthetic'],
            expected_rule_returned=bool(positions),expected_rule_rank=min(positions) if positions else None,
            expected_member_accepted_before_display=bool(exact),
            known_member_matched_ions=max((x.matched_ions for x in exact),default=0),
            candidate_count=len(result),seconds=time.monotonic()-started)
        if 'expected_known_gate' in s:metrics['known_gate_consistent']=bool(exact)==s['expected_known_gate']
        data=dict(reference=s,prediction=prediction,metrics=metrics,library=LIBPATH,library_sha256=digest)
    except Exception as exc:
        metrics=dict(id=s['id'],rule_number=n,error=str(exc),seconds=time.monotonic()-started)
        data=dict(reference=s,metrics=metrics,library=LIBPATH,library_sha256=digest)
    dest.write_text(json.dumps(data,ensure_ascii=False,indent=2));return metrics

def benchmark(tag,workers):
    dataset=P/(tag+'_dataset/experimental_dataset.json');data=read(dataset);started=time.monotonic();rows=[]
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('fork'),
        initializer=init_worker,initargs=(str(STAGE),)) as pool:
        futures=[pool.submit(run_one,s) for s in data]
        for future in as_completed(futures):
            rows.append(future.result())
            if len(rows)%25==0:print(tag,'actual project',len(rows),'/',len(data),round(time.monotonic()-started,1),'s',flush=True)
    rows.sort(key=lambda x:x['id']);save(tag+'_pipeline_rows',rows)
    save(tag+'_pipeline_summary',dict(library_sha256=sha(STAGE),runtime_sha256=runtime(),records=len(rows),
        rules=len({x['rule_number'] for x in rows}),errors=sum('error' in x for x in rows),
        expected_rule_returned=sum(x.get('expected_rule_returned',False) for x in rows),
        expected_member_accepted_before_display=sum(x.get('expected_member_accepted_before_display',False) for x in rows),
        known_gate_disagreements=sum(x.get('known_gate_consistent') is False for x in rows),
        seconds=time.monotonic()-started,rows=rows))
    print('Completed',tag,len(rows),'errors',sum('error' in x for x in rows),flush=True)

def real_regression(workers):
    import validate_remote_lipid_data_20261003 as harness
    data_path=ROOT/'LipidExplorer/docs/validation/remote_scope_repair_20261003/dataset/experimental_dataset.json'
    out=P/'real_regression';(out/'dataset').mkdir(parents=True,exist_ok=True)
    (out/'dataset/experimental_dataset.json').write_bytes(data_path.read_bytes())
    harness.LIB=STAGE;harness.OUT=out
    harness.run(workers)

def reference_checks():
    import whole_rule_audit_20261003 as whole
    db=load_database_condition(str(STAGE));out=P/'references';out.mkdir(exist_ok=True)
    (out/'numeric_audit').mkdir(exist_ok=True)
    for name in ['paths.json','targets.json']:(out/'numeric_audit'/name).write_bytes((P/'numeric'/name).read_bytes())
    whole.OUT=out
    summary=whole.references(db,E.parse(str(STAGE)).findall('.//lipidIonCondition'))
    summary.update(library_sha256=sha(STAGE),reference_kind='Frozen independent monomer contracts, cached LIPID MAPS graphs and LipidCreator definitions',
        external_software_gap_is_not_confirmed_physical_fragment=True)
    save('independent_reference_summary',summary)
    rawpath=ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json'
    raw={s['id']:s for s in read(rawpath)}
    mappings=read(whole.F/'review_361_533/validate_final/real_spectrum_rule_checks.json')
    data=[];seen=set();current_checks=[]
    for ref in mappings:
        n=ref['rule_number'];s=raw[ref['spectrum_id']];keys=ref['current_selected_name']
        try:c=materialize(db,n,'-H',keys)
        except StopIteration:
            # A previously omitted isotope suffix may have been repaired.
            prep=_get_rule_prep(db,db.lipid_ion_conditions[n-1]);fixed={}
            for k,value in keys.items():
                matches=[o.sub_key for o in prep.options[k] if re.sub(r'[-_]d\d+$','',o.sub_key)==value]
                assert len(matches)==1,(n,keys,matches)
                fixed[k]=matches[0]
            keys=fixed;c=materialize(db,n,'-H',keys)
        peaks=[dict(mz=float(p['mz']),intensity=float(p['intensity'])) for p in s['spectra']]
        value,targets,gate=score_case(db,n,'-H',c,peaks)
        current_checks.append(dict(rule_number=n,spectrum_id=s['id'],member=keys,existing_gate_passed=gate,
            matched_ions=value.matched_ions,matched_keys=sorted({m.product_key for m in value.matched}),
            precursor_ppm=(float(s['mz'])-c.precursor_mz)/c.precursor_mz*1e6,reference_url=ref['source_url']))
        signature=(n,s['id'])
        if signature in seen:continue
        seen.add(signature)
        data.append(dict(id=f'LM_{s["id"]}_R{n}',source='LIPID MAPS measured standard MS2',
            reference_name=s.get('name',str(keys)),reference_url=ref['source_url'],audit_rule_number=n,
            expected_member=keys,expected_adduct='-H',expected_known_gate=gate,synthetic=False,
            independent_holdout=False,payload=dict(precursor_mz=float(s['mz']),polarity='negative',
                precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=20,ms2=peaks)))
    (P/'lipidmaps_dataset').mkdir(exist_ok=True)
    (P/'lipidmaps_dataset/experimental_dataset.json').write_text(json.dumps(data,ensure_ascii=False,indent=2))
    save('lipidmaps_known_scorer_checks',current_checks)
    save('lipidmaps_source_summary',dict(library_sha256=sha(STAGE),raw_source_sha256=sha(rawpath),
        mapping_sha256=sha(whole.F/'review_361_533/validate_final/real_spectrum_rule_checks.json'),
        mapped_contexts=len(current_checks),deduplicated_rule_spectrum_cases=len(data),
        measured_peak_tables=len({s['spectrum_id'] for s in current_checks}),
        measured_rules=len({s['rule_number'] for s in current_checks}),
        existing_gate_rejections=[x for x in current_checks if not x['existing_gate_passed']]))
    print('References',summary,'LIPID MAPS',len(data),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--stage',action='store_true');ap.add_argument('--prepare',action='store_true')
    ap.add_argument('--benchmark',choices=['synthetic','targeted','lipidmaps']);ap.add_argument('--workers',type=int,default=8)
    ap.add_argument('--real-regression',action='store_true');ap.add_argument('--references',action='store_true')
    args=ap.parse_args()
    if args.stage:stage_pc()
    if args.prepare:prepare()
    if args.references:reference_checks()
    if args.real_regression:real_regression(args.workers)
    if args.benchmark:benchmark(args.benchmark,args.workers)
