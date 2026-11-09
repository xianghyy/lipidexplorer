#!/usr/bin/env python3
"""Read-only whole-library review: current targets, frozen references, original MS2.

Software differences are candidates for review, not validated additions. Measured
unassigned peaks are observations; elemental formulas are explicitly inferences.
"""
from __future__ import annotations
import ast
import collections
import csv
import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path('/data1/xiahy/software')
F = ROOT/'LipidExplorer/docs/validation/library_full_recheck_20261002'
OUT = ROOT/'LipidExplorer/docs/validation/library_whole_audit_20261003'
sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
from lxml import etree as E
from rdkit import Chem, RDLogger
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection, _selection_composition_allowed
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass
from LipidExplorer.ms2_match import score_rule_by_ms2
from LipidExplorer.parallel_worker import _candidate_passes_evidence
from audit_library_coverage import Observer, write_csv, representative
from validate_library_repairs import expression_atoms
RDLogger.DisableLog('rdApp.*')
LIB = ROOT/'libraryadd.xml'
MASS = {'C':12., 'H':1.00782503223, 'D':2.01410177812, 'N':14.00307400443,
        'O':15.99491461957, 'P':30.97376199842, 'S':31.9720711744, 'Na':22.9897692820}
EL = .000548579909065

def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,rows):
    (OUT/(name+'.json')).write_text(json.dumps(rows,ensure_ascii=False,indent=2))
    if isinstance(rows,list): write_csv(OUT/(name+'.csv'),rows)

def imported(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);sys.modules[name]=module
    spec.loader.exec_module(module)
    return module

def formula(text):
    return {k:int(v or 1) for k,v in re.findall(r'([A-Z][a-z]?)(-?\d*)',text.replace(' ','')) if int(v or 1)}

def canonical(smiles,stereo=False,isotope=True):
    m=Chem.MolFromSmiles(smiles.replace('D','[2H]'))
    assert m is not None
    if not stereo:Chem.RemoveStereochemistry(m)
    if not isotope:
        for a in m.GetAtoms():a.SetIsotope(0)
        m=Chem.RemoveHs(m)
    return Chem.MolToSmiles(m)

def score(db,n,ak,c,peaks):
    obs=Observer()
    value=score_rule_by_ms2(db.lipid_ion_conditions[n-1],peaks,8.,0.,db.adduct_ions[ak],
        variables=c.variables_formula,variables_smiles=c.variables_smiles,
        variables_mass=c.variables_mass,variables_sub_key=c.variables_sub_key,
        candidate_smiles=c.smiles,isotope_labels=c.isotope_labels,evidence_observer=obs)
    return value,obs.targets

def materialize(db,n,ak,keys):
    r=db.lipid_ion_conditions[n-1];p=_get_rule_prep(db,r)
    selected={s:next(i for i,o in enumerate(p.options[s]) if o.sub_key==key) for s,key in keys.items()}
    a=db.adduct_ions[ak]
    c=_candidate_from_selection(rule=r,prep=p,selected=selected,adduct=a,
        adduct_mass=parse_formula(a.formula).exact_mass(),include_formula=True)
    assert c is not None,(n,ak,keys)
    return c

def formula_candidates(mz,parent,charge=-1):
    """All CHODNS subformulas within parent counts and 8ppm; no mechanism claim."""
    if set(parent)-{'C','H','D','O','N','S'}:return None
    hits=[];electron=-charge*EL
    for c in range(1,parent.get('C',0)+1):
        for o in range(parent.get('O',0)+1):
            for d in range(parent.get('D',0)+1):
                for n in range(parent.get('N',0)+1):
                    for s in range(parent.get('S',0)+1):
                        heavy=c*MASS['C']+o*MASS['O']+d*MASS['D']+n*MASS['N']+s*MASS['S']
                        h=round((mz*abs(charge)-electron-heavy)/MASS['H'])
                        if not 0<=h<=parent.get('H',0):continue
                        m=(heavy+h*MASS['H']+electron)/abs(charge)
                        if abs(m-mz)/mz*1e6<=8:
                            a={'C':c,**({'H':h} if h else {}),**({'D':d} if d else {}),
                               **({'O':o} if o else {}),**({'N':n} if n else {}),**({'S':s} if s else {})}
                            hits.append(dict(formula=a,theoretical_mz=m,ppm_error=(m-mz)/mz*1e6))
    return hits

def references(db,xr):
    paths=read(OUT/'numeric_audit/paths.json');targets=read(OUT/'numeric_audit/targets.json')
    lcf=list(csv.DictReader((F/'review_1_180/references/lipidcreator_ms2fragments.csv').open()))
    lch={r['Precursor']:r for r in csv.DictReader((F/'review_1_180/references/lipidcreator_headgroups.csv').open())}
    # Load only pure frozen contract functions. Importing that historical script
    # would overwrite its old evidence files and is deliberately avoided.
    src=F/'review_1_180/recheck.py';tree=ast.parse(src.read_text())
    ns=dict(re=re,collections=collections,ET=E,MASS=MASS,ELECTRON=EL,WATER={'H':2,'O':1},
            RULES=[{'xml':E.tostring(r,encoding='unicode')} for r in xr])
    defs=[x for x in tree.body if isinstance(x,ast.FunctionDef)]
    exec(compile(ast.Module(body=defs,type_ignores=[]),str(src),'exec'),ns)
    middle=imported('whole_audit_middle_contracts',F/'review_181_360/recheck.py')
    index=collections.defaultdict(list)
    for t in targets:index[t['rule_number'],t['adduct'],t['sample']].append(t)
    precursor=[];external=[];skipped=[]
    for p in paths:
        n=p['rule_number'];r=db.lipid_ion_conditions[n-1]
        expected=None
        try:
            if n<=180:expected=ns['neutral_recipe'](n,r.class_key,p['chains'])
            elif n<=360:
                groups={t.get('siteKey'):t.get('baseKey') for t in xr[n-1].findall('substituentCondition/substituentTarget')}
                value=middle.expect(n,p['chains'],groups)
                if value:expected=formula(value)
            if expected is not None:
                precursor.append(dict(rule_number=n,adduct=p['adduct'],sample=p['sample'],chains=p['chains'],
                    expected=expected,actual=formula(p['formula']),passed=expected==formula(p['formula']),
                    method='Frozen free-monomer condensation contract; current candidate is object under test'))
        except (ValueError,KeyError) as exc:skipped.append(dict(rule_number=n,adduct=p['adduct'],reason=str(exc)))
        cls=r.class_key
        if cls not in lch or p['adduct'] not in ('+H','-H'):continue
        canonical_chains=all(not k.startswith(('O-','P-')) and not k.endswith(('CHO','COOH')) for k in p['chains'].values())
        if not canonical_chains or 'D' in formula(p['formula']):continue
        hg={e:int(lch[cls][e]) for e in ('C','H','O','N','P','S')}
        sites=list(p['chains']);lcbs=[s for s in sites if re.match('[dmt]\\d',p['chains'][s])];fas=[s for s in sites if s not in lcbs]
        blocks={'HG':hg}
        if lcbs:blocks['LCB']=ns['add'](ns['lcb'](p['chains'][lcbs[0]],force_oxygen=1 if n in (68,69) else None),{'H':-1})
        try:
            for i,s in enumerate(fas,1):blocks['FA'+str(i)]=ns['add'](ns['acid'](p['chains'][s]),{'H':-1,'O':-1})
        except ValueError:continue
        if len(fas)==1:blocks['FA']=blocks['FA1']
        for f in lcf:
            z=int(f['charge'])
            if f['class']!=cls or not f['baseformula'] or z!=(1 if p['adduct']=='+H' else -1):continue
            needed=f['baseformula'].split(';')
            if any(b not in blocks for b in needed):continue
            a=ns['add'](*(blocks[b] for b in needed),{e:int(f[e]) for e in hg},{'H':z})
            if any(v<0 for v in a.values()):continue
            mz=ns['mass'](a,z)
            observed=[t for t in index[n,p['adduct'],p['sample']] if t['charge']==z and abs(t['product_mz']-mz)<1e-4]
            external.append(dict(rule_number=n,class_key=cls,adduct=p['adduct'],sample=p['sample'],
                chains=p['chains'],reference_name=f['name'],formula=a,theoretical_mz=mz,
                fragment_elements_within_parent=all(v<=formula(p['formula']).get(k,0)+(z if k=='H' else 0) for k,v in a.items()),
                present=bool(observed),matched_keys=[t['product_key'] for t in observed],
                evidence='External software recipe; physical fragmentation and specificity not established',
                source_url='https://github.com/lifs-tools/lipidcreator'))
    save('independent_precursors',precursor);save('independent_precursor_skips',skipped)
    save('external_software_comparison',external)
    missing={}
    for x in external:
        if x['present']:continue
        key=(x['rule_number'],x['adduct'],x['reference_name'],tuple(sorted(x['formula'].items())))
        missing.setdefault(key,x)
    save('external_software_gap_candidates',list(missing.values()))
    # Independently re-read each cached official graph. Reference database
    # conflicts are preserved as conflicts, never treated as mandatory fixes.
    ledger=read(F/'review_361_533/ledger.json');graphs=[]
    for entry in ledger:
        n=entry['rule_number'];prep=_get_rule_prep(db,db.lipid_ion_conditions[n-1])
        for g in entry.get('official_graph_comparisons',[]):
            keys={'R1':g['member']}
            try:c=materialize(db,n,'-H',keys)
            except (StopIteration,AssertionError):continue
            graphs.append(dict(rule_number=n,member=g['member'],lm_id=g['lm_id'],
                current_smiles=c.smiles,reference_smiles=g['official_smiles'],
                same_connectivity=canonical(c.smiles,isotope=False)==canonical(g['official_smiles'],isotope=False),
                same_isotopic_graph=canonical(c.smiles)==canonical(g['official_smiles']),
                stereo_string_equal=canonical(c.smiles,stereo=True)==canonical(g['official_smiles'],stereo=True),
                stereo_mismatch_is_not_proof_of_error=True,source_url=g['primary_url']))
    save('official_graph_checks',graphs)
    # Product labels may be legacy keys. A numeric mismatch is a confirmed
    # label discrepancy; it is not automatically a confirmed chemical error.
    nominal=[]
    for n,r in enumerate(db.lipid_ion_conditions,1):
        for p in r.product_ions:
            m=re.match(r'diag_(\d+)_',p.product_key)
            if not m or not re.fullmatch(r'\$FM\{[^}]+\}',p.expression):continue
            mz=ion_mz_from_neutral_mass(parse_formula(p.expression[4:-1]).exact_mass(),p.charge)
            if abs(mz-int(m[1]))>.55:
                nominal.append(dict(rule_number=n,subclass=r.subclass_key,key=p.product_key,
                    formula=p.expression,theoretical_mz=mz,nominal_label=int(m[1]),
                    interpretation='Legacy key/mass discrepancy; formula correctness needs same-standard exact MS2'))
    save('diagnostic_label_mass_discrepancies',nominal)
    return dict(precursor_cases=len(precursor),precursor_failures=sum(not x['passed'] for x in precursor),
                precursor_rules=len({x['rule_number'] for x in precursor}),software_cases=len(external),
                software_gap_candidates=len(missing),official_graph_checks=len(graphs),
                graph_conflicts=[dict(rule_number=x['rule_number'],member=x['member']) for x in graphs if not x['same_isotopic_graph']],
                diagnostic_label_discrepancies=len(nominal),contract_file_sha256=sha(src))

def real_ms2(db):
    rawpath=ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json'
    raw={s['id']:s for s in read(rawpath)}
    mappings=read(F/'review_361_533/validate_final/real_spectrum_rule_checks.json')
    rows=[];missing=[];all_unassigned=[];recurring=collections.defaultdict(list)
    for ref in mappings:
        n=ref['rule_number'];s=raw[ref['spectrum_id']];c=materialize(db,n,'-H',ref['current_selected_name'])
        peaks=[SimpleNamespace(mz=float(p['mz']),intensity=float(p['intensity'])) for p in s['spectra']]
        value,targets=score(db,n,'-H',c,peaks)
        inp=SimpleNamespace(ms2=peaks,product_tol_ppm=8.,product_threshold=0.)
        passed=_candidate_passes_evidence(db.lipid_ion_conditions[n-1],value,inp,db.adduct_ions['-H'],
            c.precursor_mz,variables=c.variables_formula,variables_smiles=c.variables_smiles,
            variables_mass=c.variables_mass,variables_sub_key=c.variables_sub_key)
        base=max(p.intensity for p in peaks);kept=[p for p in peaks if p.mz>=80 and p.intensity>=base*.01 and abs(p.mz-float(s['mz']))>.02]
        assigned=[];unassigned=[]
        for p in kept:
            keys=[t['product_key'] for t in targets if abs(t['theoretical_mz']-p.mz)/p.mz*1e6<=8]
            row=dict(mz=p.mz,intensity=p.intensity,relative_intensity=p.intensity/base,matched_keys=keys)
            (assigned if keys else unassigned).append(row)
        total=sum(p.intensity for p in kept)
        matched={m.product_key for m in value.matched}
        row=dict(rule_number=n,subclass=db.lipid_ion_conditions[n-1].subclass_key,spectrum_id=s['id'],
            member=c.variables_sub_key,formula=c.formula,precursor_ppm=(c.precursor_mz-float(s['mz']))/float(s['mz'])*1e6,
            existing_evidence_passed=passed,matched_keys=sorted(matched),
            coverage=sum(p['intensity'] for p in assigned)/total if total else None,
            unassigned_top10=sorted(unassigned,key=lambda p:p['intensity'],reverse=True)[:10],
            condition_support=[dict(required_any=q.required_any,matched_any=sorted(set(q.required_any)&matched))
                               for q in db.lipid_ion_conditions[n-1].evidence_conditions if not q.ion_filter or '-H' in q.ion_filter.split(';')],
            source_url=ref['source_url'],original_peaks=True,new_holdout=False,
            evaluation='Known named candidate via actual project scorer and actual evidence gate')
        rows.append(row)
        for p in row['unassigned_top10']:
            forms=formula_candidates(p['mz'],formula(c.formula))
            gap=dict(rule_number=n,spectrum_id=s['id'],member=c.variables_sub_key,**p,
                possible_elemental_formulas=forms,unique_elemental_formula=bool(forms is not None and len(forms)==1),
                source_url=ref['source_url'],formula_status='Elemental inference only; isotope retention and cleavage structure not proven')
            all_unassigned.append(gap)
            if gap['unique_elemental_formula'] and p['relative_intensity']>=.05:
                key=(n,tuple(sorted(c.variables_sub_key.items())),tuple(sorted(forms[0]['formula'].items())))
                recurring[key].append(gap)
        # Priority gaps with repeated observed exact peaks. Formula enumeration
        # allows ANY retained D count and reports ambiguity honestly.
        if n in [426,492,413,440,475]:
            for p in sorted(unassigned,key=lambda p:p['intensity'],reverse=True)[:8]:
                forms=formula_candidates(p['mz'],formula(c.formula))
                missing.append(dict(rule_number=n,spectrum_id=s['id'],member=c.variables_sub_key,
                    **p,possible_chod_formulas=forms,unique_chod_formula=bool(forms is not None and len(forms)==1),
                    observed_fact='Original measured peak is not covered by this rule at 8ppm',
                    formula_status='Constrained elemental inference; not measured structure or a proven diagnostic',
                    source_url=ref['source_url']))
    save('real_rule_checks',rows);save('priority_unassigned_peaks',missing)
    save('all_measured_unassigned_peak_candidates',all_unassigned)
    repeated=[]
    for (n,member,atoms),rr in recurring.items():
        ids=sorted({x['spectrum_id'] for x in rr})
        if len(ids)<2:continue
        repeated.append(dict(rule_number=n,member=dict(member),inferred_formula=dict(atoms),
            theoretical_mz=rr[0]['possible_elemental_formulas'][0]['theoretical_mz'],
            distinct_spectrum_ids=ids,observations=[dict(spectrum_id=x['spectrum_id'],mz=x['mz'],relative_intensity=x['relative_intensity']) for x in rr],
            evidence='Repeated exact measured peaks, absent at 8ppm; formula is a constrained inference, diagnostic specificity unproven',
            source_url=rr[0]['source_url']))
    repeated.sort(key=lambda x:(-len(x['distinct_spectrum_ids']),x['rule_number'],x['theoretical_mz']))
    save('repeated_measured_coverage_gaps',repeated)
    eligible=[x for x in rows if abs(x['precursor_ppm'])<=10]
    rejected=[x for x in eligible if not x['existing_evidence_passed']]
    return dict(source=str(rawpath),source_sha256=sha(rawpath),pairs=len(rows),
        distinct_spectra=len({x['spectrum_id'] for x in rows}),rules=len({x['rule_number'] for x in rows}),
        precursor_eligible=len(eligible),gate_rejected_pairs=len(rejected),
        rejected=[{k:x[k] for k in ['rule_number','spectrum_id','member','matched_keys']} for x in rejected],
        repeated_measured_gap_candidates=len(repeated),
        mean_intensity_coverage=sum(x['coverage'] for x in rows if x['coverage'] is not None)/sum(x['coverage'] is not None for x in rows),
        limits='Reused development standards, known candidates, negative mode only. Not new blind holdout or all 533-rule experimental validation.')

def gate_reachability(db):
    """Synthetic full-target positive controls, for each named gated member.

    This checks if a declared candidate can EVER satisfy existing gates in the
    runtime, even when every computable product is present. It does not prove
    that any such peak is physically observable or specific.
    """
    rows=[]
    for n,r in enumerate(db.lipid_ion_conditions,1):
        if not r.evidence_conditions:continue
        prep=_get_rule_prep(db,r)
        if len(prep.needed)==1:
            site=prep.needed[0]
            selections=[{site:i} for i in range(len(prep.options[site]))]
        else:
            selections=[]
            for variant in [0,1]:
                s=representative(r,prep,variant)
                if s is not None and s not in selections:selections.append(s)
        for selected in selections:
            if not _selection_composition_allowed(r,prep,selected):continue
            for ak in sorted(set(';'.join(r.adduct_ion_conditions).split(';'))):
                if not any(not e.ion_filter or ak in e.ion_filter.split(';') for e in r.evidence_conditions):continue
                ai=db.adduct_ions[ak]
                c=_candidate_from_selection(rule=r,prep=prep,selected=selected,adduct=ai,
                    adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
                assert c is not None
                _,targets=score(db,n,ak,c,[])
                mzs=sorted({t['theoretical_mz'] for t in targets})
                peaks=[SimpleNamespace(mz=m,intensity=100.) for m in mzs]
                value,_=score(db,n,ak,c,peaks)
                inp=SimpleNamespace(ms2=peaks,product_tol_ppm=8.,product_threshold=0.)
                passed=_candidate_passes_evidence(r,value,inp,ai,c.precursor_mz,
                    variables=c.variables_formula,variables_smiles=c.variables_smiles,
                    variables_mass=c.variables_mass,variables_sub_key=c.variables_sub_key)
                keys={t['product_key'] for t in targets}
                requirements=[dict(required_any=e.required_any,available_any=sorted(set(e.required_any)&keys),
                                   required_all=e.required_all,available_all=sorted(set(e.required_all)&keys))
                              for e in r.evidence_conditions if not e.ion_filter or ak in e.ion_filter.split(';')]
                rows.append(dict(rule_number=n,adduct=ak,member=c.variables_sub_key,formula=c.formula,
                    targets=len(targets),all_computable_targets_present=True,existing_gate_passed=passed,
                    requirements=requirements,synthetic=True,physical_validation=False))
    save('gate_reachability',rows)
    failed=[x for x in rows if not x['existing_gate_passed']]
    save('gate_unreachable_members',failed)
    return dict(contexts=len(rows),rules=len({x['rule_number'] for x in rows}),
        unreachable_contexts=len(failed),unreachable_rules=sorted({x['rule_number'] for x in failed}),
        limitation='All legal options for single-site gated rules; two legal representatives for multi-site rules. Artificial full-target spectra test wiring, not chemistry.')

def real_mono_head_gaps(db):
    """Compare fixed external head ions with original measured ordinary lyso MS2."""
    sources=[ROOT/'LipidExplorer/docs/validation/library_fragments_20261002/experimental_dataset.json',
             F/'holdout/experimental_dataset.json']
    samples={s['id']:s for p in sources for s in read(p)}
    gaps=read(OUT/'external_software_gap_candidates.json');by=collections.defaultdict(dict)
    for x in gaps:
        if x['rule_number'] not in [101,109,117,125,133] or x['formula'].get('C',0)>12:continue
        by[x['rule_number'],x['adduct']][tuple(sorted(x['formula'].items()))]=x
    examined=[];hits=[]
    cls_rule={'LPE':101,'LPS':109,'LPG':117,'LPA':125,'LPI':133}
    for s in samples.values():
        classes=s.get('expected_classes',[]);cls=next((c for c in classes if c in cls_rule),None)
        if cls is None:continue
        n=cls_rule[cls];ak=s.get('expected_adduct');gg=by.get((n,ak))
        if not gg:continue
        r=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,r);site=prep.needed[0];ai=db.adduct_ions[ak]
        correct=[]
        for i,o in enumerate(prep.options[site]):
            if o.isotope_count or o.modification_keys:continue
            selected={site:i}
            if not _selection_composition_allowed(r,prep,selected):continue
            c=_candidate_from_selection(rule=r,prep=prep,selected=selected,adduct=ai,
                adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
            if c is None:continue
            ppm=(c.precursor_mz-s['payload']['precursor_mz'])/s['payload']['precursor_mz']*1e6
            if abs(ppm)>10:continue
            if s.get('reference_formula') and formula(c.formula)!=formula(s['reference_formula']):continue
            correct.append((c,ppm))
        # Do not choose one same-mass isomer arbitrarily.
        if len(correct)!=1:continue
        c,ppm=correct[0];peaks=[SimpleNamespace(mz=p['mz'],intensity=p['intensity']) for p in s['payload']['ms2']]
        value,targets=score(db,n,ak,c,peaks);base=max(p.intensity for p in peaks)
        examined.append(dict(rule_number=n,spectrum_id=s['id'],member=c.variables_sub_key,adduct=ak,
            precursor_ppm=ppm,external_fixed_head_candidates=len(gg),source_url=s['reference_url']))
        for g in gg.values():
            mz=g['theoretical_mz']
            if any(abs(t['theoretical_mz']-mz)<1e-4 for t in targets):continue
            for p in peaks:
                if abs(p.mz-mz)/mz*1e6<=8 and p.intensity>=base*.01:
                    hits.append(dict(rule_number=n,class_key=cls,spectrum_id=s['id'],member=c.variables_sub_key,
                        adduct=ak,formula=g['formula'],reference_name=g['reference_name'],theoretical_mz=mz,
                        observed_mz=p.mz,ppm_error=(p.mz-mz)/mz*1e6,relative_intensity=p.intensity/base,
                        current_project_target_present=False,original_measured_peaks=True,
                        software_url=g['source_url'],source_url=s['reference_url'],
                        limitation='Same reference/adduct measured peak plus external software formula; chemical cleavage/selectivity still needs interpretation.'))
    save('ordinary_lyso_reference_cases',examined);save('ordinary_lyso_measured_head_gaps',hits)
    return dict(examined_records=len(examined),missing_head_peak_observations=len(hits),
        rules_with_measured_head_gap=sorted({x['rule_number'] for x in hits}),
        sources=[dict(path=str(p),sha256=sha(p)) for p in sources],new_experimental_records=False)

def main():
    OUT.mkdir(parents=True,exist_ok=True);digest=sha(LIB)
    db=load_database_condition(str(LIB));xr=E.parse(str(LIB)).getroot().findall('lipidIonCondition')
    a=references(db,xr);print('reference checks',json.dumps(a,ensure_ascii=False),flush=True)
    b=real_ms2(db);print('real checks',json.dumps(b,ensure_ascii=False),flush=True)
    g=gate_reachability(db);print('gate reachability',json.dumps(g,ensure_ascii=False),flush=True)
    m=real_mono_head_gaps(db);print('ordinary lyso references',json.dumps(m,ensure_ascii=False),flush=True)
    assert sha(LIB)==digest
    save('review_summary',dict(library_sha256=digest,rules=len(xr),references=a,real_ms2=b,
                              synthetic_gate_reachability=g,ordinary_lyso_real_ms2=m,production_modified=False))

if __name__=='__main__':main()
