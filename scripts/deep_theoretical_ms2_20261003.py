#!/usr/bin/env python3
"""Qualitative synthetic MS2 audit of the unchanged 533-rule production library.

Rule-generated spectra test self-consistency. External elemental recipes and
explicit component arithmetic supply independent target hypotheses. Neither
arbitrary intensities nor successful retrieval are experimental validation.
"""
from __future__ import annotations
import argparse
import collections
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path('/data1/xiahy/software')
sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
from lxml import etree as E
from LipidExplorer.loader import load_database_condition
from LipidExplorer.ms2_match import ms2_evidence_scope
from LipidExplorer.parallel_worker import _candidate_passes_evidence
from LipidExplorer.precursor_candidate import _get_rule_prep, _selection_composition_allowed
from audit_library_coverage import write_csv
from whole_rule_audit_20261003 import materialize, score, formula

A = ROOT/'LipidExplorer/docs/validation/library_whole_audit_20261003'
OUT = A/'theoretical_ms2_deep_20261003'
LIB = ROOT/'libraryadd.xml'
MASSES = {'C':12., 'H':1.00782503223, 'D':2.01410177812, 'N':14.00307400443,
          'O':15.99491461957, 'P':30.97376199842, 'S':31.9720711744,
          'Na':22.989769282, 'Cl':34.968852682, 'Li':7.0160034366,
          'K':38.9637064864, 'Br':78.9183376}
ELECTRON = .000548579909065

def read(path): return json.loads(path.read_text())
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def save(name, value):
    (OUT/(name+'.json')).write_text(json.dumps(value,ensure_ascii=False,indent=2))
    if isinstance(value,list): write_csv(OUT/(name+'.csv'),value)
def mass(atoms): return sum(MASSES[e]*n for e,n in atoms.items())
def mz(atoms,z): return (mass(atoms)-z*ELECTRON)/abs(z)
def combine(*parts):
    out=collections.Counter()
    for atoms,sign in parts:
        for e,n in (formula(atoms) if isinstance(atoms,str) else atoms).items(): out[e]+=n*sign
    assert all(n>=0 for n in out.values()),out
    return {e:n for e,n in out.items() if n}
def unique_peaks(pairs):
    result={}
    for m,i in pairs:
        key=round(float(m),9)
        result[key]=max(result.get(key,0.),float(i))
    return [dict(mz=m,intensity=i) for m,i in sorted(result.items())]
def ppm_near(m,targets,tol=8.):
    return any(abs(m-t)/t*1e6<=tol for t in targets)
def as_peaks(rows):return [SimpleNamespace(mz=p['mz'],intensity=p['intensity']) for p in rows]
def score_case(db,n,ak,c,peaks,threshold=0.):
    # score() uses the real scorer and isotope-aware candidate context.
    # For a threshold control pass the filtered spectrum: equivalently, the
    # actual gate sees the original peaks and the same absolute threshold.
    ss,tt=score(db,n,ak,c,as_peaks([p for p in peaks if p['intensity']>=threshold]))
    inp=SimpleNamespace(ms2=as_peaks(peaks),product_tol_ppm=8.,product_threshold=threshold)
    passed=_candidate_passes_evidence(db.lipid_ion_conditions[n-1],ss,inp,db.adduct_ions[ak],c.precursor_mz,
        variables=c.variables_formula,variables_smiles=c.variables_smiles,
        variables_mass=c.variables_mass,variables_sub_key=c.variables_sub_key)
    return ss,tt,passed

def prepare():
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'dataset').mkdir(exist_ok=True)
    db=load_database_condition(str(LIB));digest=sha(LIB)
    previous=read(A/'audit_summary.json');assert digest==previous['library_sha256']
    paths=read(A/'numeric_audit/paths.json')
    whole=[];checks=[];samples=[];target_contexts=[];contexts={};context_disagreements=[]

    def sample(n,ak,c,peaks,kind,tag,expectation,**extra):
        r=db.lipid_ion_conditions[n-1]
        s=dict(id=tag,source=kind,reference_name=f'{r.class_key}/{r.subclass_key} {c.variables_sub_key} {ak}',
            reference_url='',expected_classes=[r.class_key],expected_subclasses=[r.subclass_key],expected_adduct=ak,
            audit_rule_number=n,expected_member=dict(c.variables_sub_key),expected_formula=c.formula,
            synthetic=True,abundance_is_arbitrary=True,chemical_formation_proven=False,
            interpretation=expectation,**extra,
            payload=dict(precursor_mz=c.precursor_mz,polarity='positive' if db.adduct_ions[ak].charge>0 else 'negative',
                precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=10,ms2=peaks))
        samples.append(s);return s

    def examine(n,ak,c,context_tag,source):
        _,targets=score(db,n,ak,c,[])
        all_mzs=[t['theoretical_mz'] for t in targets]
        peaks=unique_peaks((m,100.) for m in all_mzs)
        ss,_,passed=score_case(db,n,ak,c,peaks)
        all_keys={t['product_key'] for t in targets};matched={x.product_key for x in ss.matched}
        r=db.lipid_ion_conditions[n-1]
        conditions=[e for e in r.evidence_conditions if not e.ion_filter or ak in re.split('[;,]',e.ion_filter)]
        required=set(k for e in conditions for k in e.required_any+e.required_all)
        base=dict(rule_number=n,class_key=r.class_key,subclass_key=r.subclass_key,adduct=ak,
            member=dict(c.variables_sub_key),formula=c.formula,context=context_tag,context_source=source)
        row=dict(**base,target_count=len(targets),matched_keys=sorted(matched),
            complete_gate_passed=passed,complete_evidence_scope=ms2_evidence_scope(ss.matched,c.precursor_mz,8.),
            required_keys=sorted(required),unavailable_required_keys=sorted(required-all_keys),
            all_qualitative_targets_present=True,synthetic=True,physical_validation=False)
        whole.append(row)
        variants=[('all_targets',peaks,True)]
        jitter=unique_peaks((p['mz']*(1.+(3. if i%2 else -3.)*1e-6),p['intensity']) for i,p in enumerate(peaks))
        variants.append(('within_3ppm',jitter,True))
        # Avoid accidental matches to neighbouring theoretical masses; these
        # decoys verify the configured 8 ppm matching window, not false FDR.
        decoy=[]
        for p in peaks:
            delta=12.
            while ppm_near(p['mz']*(1.+delta*1e-6),all_mzs):
                delta+=8.;assert delta<10000
            decoy.append((p['mz']*(1.+delta*1e-6),p['intensity']))
        variants.append(('outside_all_target_windows',unique_peaks(decoy),False))
        variants.append(('precursor_only',[dict(mz=c.precursor_mz,intensity=100.)],None))
        if required:
            required_mzs=[t['theoretical_mz'] for t in targets if t['product_key'] in required]
            remaining=[p for p in peaks if not ppm_near(p['mz'],required_mzs)]
            variants.append(('remove_all_required_peaks',remaining,None))
            weak=[dict(mz=p['mz'],intensity=25. if ppm_near(p['mz'],required_mzs) else 100.) for p in peaks]
            variants.append(('required_below_threshold',weak,None))
        for variant, pp, expect_match in variants:
            threshold=50. if variant=='required_below_threshold' else 0.
            result, _, accept=score_case(db,n,ak,c,pp,threshold)
            keys={x.product_key for x in result.matched}
            if expect_match is True:
                check=keys==all_keys
                expected=f'all {len(all_keys)} distinct computable keys matched'
            elif expect_match is False:
                check=not keys;expected='zero matching theoretical targets'
            elif required and variant in ['remove_all_required_peaks','required_below_threshold']:
                check=not accept;expected='existing required-ion condition rejects'
            else:
                check=ms2_evidence_scope(result.matched,c.precursor_mz,8.)!='fragment_supported'
                expected='known candidate has no structural-fragment evidence from its precursor peak alone'
            checks.append(dict(**base,variant=variant,threshold=threshold,passed=bool(check),expected=expected,
                matched_keys=sorted(keys),existing_gate_passed=accept,evidence_scope=ms2_evidence_scope(result.matched,c.precursor_mz,8.)))
        return c,targets,peaks,row

    for i,p in enumerate(paths,1):
        n,ak=p['rule_number'],p['adduct'];c=materialize(db,n,ak,p['chains'])
        if formula(c.formula)!=formula(p['formula']):
            context_disagreements.append(dict(rule_number=n,adduct=ak,member=p['chains'],
                prior_formula=p['formula'],fresh_formula=c.formula))
        value=examine(n,ak,c,f'R{n:03}_A{ak}_S{p["sample"]}','two bounded legal representatives per rule')
        contexts[n,ak,p['sample']]=value
        target_contexts.append(dict(rule_number=n,adduct=ak,sample=p['sample'],member=c.variables_sub_key,
            targets=[dict(product_key=t['product_key'],mz=t['theoretical_mz'],charge=t['charge'],
                          expression=t['expression']) for t in value[1]]))
        if i%200==0:print(f'Whole-library contexts: {i}/{len(paths)}',flush=True)
    # One self-consistency spectrum per rule goes through the complete project.
    for n in range(1,534):
        options=[(k,v) for k,v in contexts.items() if k[0]==n]
        k,v=max(options,key=lambda kv:(kv[1][3]['complete_gate_passed'],
            sum(not t.get('parent_key') for t in kv[1][1]),-kv[0][2]))
        ak=k[1];c,tt,peaks,row=v
        sample(n,ak,c,peaks,'Synthetic rule self-consistency',f'WHOLE_R{n:03}',
            'Qualitative union of current computable products, tests routing only.',
            known_candidate_gate_passed=row['complete_gate_passed'])
    save('whole_contexts',whole);save('program_controls',checks);save('target_contexts',target_contexts)
    save('prior_context_formula_disagreements',context_disagreements)

    # All named members, both polarities, in the mixed cysteinyl-leukotriene rule.
    r=db.lipid_ion_conditions[440];prep=_get_rule_prep(db,r)
    for i,o in enumerate(prep.options['R1']):
        if not _selection_composition_allowed(r,prep,{'R1':i}):continue
        for ak in ['-H','+H']:
            c=materialize(db,441,ak,{'R1':o.sub_key})
            c,tt,peaks,row=examine(441,ak,c,f'441_member_{i}_{ak}','every named rule441 member')
            sample(441,ak,c,peaks,'Synthetic member reachability',f'LT_MEMBER_{i}_{"NEG" if ak=="-H" else "POS"}',
                'All legal current products; impossible gate is a program contradiction.',
                known_candidate_gate_passed=row['complete_gate_passed'])

    # External software recipes: independent of current XML; named-neutral-loss
    # and nominal-mass sanity checks prevent blindly adopting external mistakes.
    external=read(A/'external_software_comparison.json');groups=collections.defaultdict(list);external_sanity=[]
    for x in external:
        n,ak,si=x['rule_number'],x['adduct'],x['sample']
        c=contexts[n,ak,si][0];z=db.adduct_ions[ak].charge
        theoretical=mz(x['formula'],z)
        assert abs(theoretical-x['theoretical_mz'])<1e-8
        names=re.findall(r',\s*(\d+)\)',x['reference_name'])
        is_loss=x['reference_name'].startswith('-')
        label_error=None
        single_named_loss=bool(re.fullmatch(r'-(?:HG)?\([^()]*,\s*\d+\)',x['reference_name']))
        if names and is_loss and single_named_loss:
            implied=float(names[-1]);loss=c.precursor_mz-theoretical
            if abs(loss-implied)>.55:
                label_error=dict(rule_number=n,adduct=ak,sample=si,reference_name=x['reference_name'],
                    fragment_formula=x['formula'],theoretical_mz=theoretical,actual_neutral_loss=loss,
                    nominal_loss=implied,source='Frozen official LipidCreator recipe',
                    judgement='Recipe/key arithmetic disagreement; not evidence that our library must add this formula')
                external_sanity.append(label_error)
        if not label_error and x['fragment_elements_within_parent']:
            groups[n,ak,si].append(x)
    independent_rows=[]
    for (n,ak,si),rows in sorted(groups.items()):
        c=contexts[n,ak,si][0];peaks=unique_peaks((mz(x['formula'],db.adduct_ions[ak].charge),100.) for x in rows)
        result,targets,accept=score_case(db,n,ak,c,peaks)
        for x in rows:
            m=mz(x['formula'],db.adduct_ions[ak].charge)
            independent_rows.append(dict(rule_number=n,adduct=ak,sample=si,member=c.variables_sub_key,
                reference_name=x['reference_name'],independent_formula=x['formula'],independent_mz=m,
                current_target_keys=[t['product_key'] for t in targets if abs(t['theoretical_mz']-m)<1e-4],
                experimental_formation_proven=False,recipe_source=x['source_url']))
        if si==1:
            sample(n,ak,c,peaks,'Synthetic external elemental recipe',f'EXTERNAL_R{n:03}_{"NEG" if ak=="-H" else "POS"}',
                'Independent software formula recipe, abundance and fragmentation remain predictions.',
                known_candidate_gate_passed=accept)
    save('external_recipe_sanity_conflicts',external_sanity);save('independent_recipe_checks',independent_rows)

    # Explicit chemical component contracts and measured-gap hypotheses.
    # Values below are not read back from production product expressions.
    specs=[
        (101,'-H',{'R1':'18:1'},'LPE_KETENE', [('C5H13NO6P',-1,1000.)],
         'Glycerol + H3PO4 + ethanolamine - 2 H2O - H; acid - H2O is neutral ketene.',
         'source-supported', ['https://pmc.ncbi.nlm.nih.gov/articles/PMC2723218/']),
        (441,'-H',{'R1':'LTD4'},'LTD_HEAD', [('C5H9N2O3S',-1,1000.),('C5H7N2O3',-1,750.)],
         'Cysteine + glycine - H2O - H; secondary loss H2S.', 'component + real exact peaks',
         ['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03020006']),
        (441,'-H',{'R1':'LTE4'},'LTE_HEAD', [('C3H6NO2S',-1,400.),('C20H29O2S',-1,1000.),('C15H23S',-1,700.)],
         'Deprotonated cysteine is independent; other two formulas are parent-bounded measured-peak inferences.',
         'component + constrained measured inference',
         ['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03020002']),
        (441,'+H',{'R1':'LTE4'},'LTE_POS', [('C20H31O3',1,700.),('C20H29O2',1,1000.),('C14H21',1,1000.)],
         'Protonated LTE4 minus neutral cysteine yields C20H31O3; secondary H2O loss yields C20H29O2.',
         'component + real exact peaks', ['https://pubmed.ncbi.nlm.nih.gov/2207389/']),
        (426,'-H',{'R1':'17-F2t-dihomo-IsoP'},'ISOP_GAPS',
         [('C20H33O4',-1,1000.),('C20H31O3',-1,800.),('C14H21O3',-1,700.)],
         'Repeated unassigned HR peaks; formulas are constrained inferences, not proven cleavage mechanisms.',
         'constrained measured inference',['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03110347']),
        (492,'-H',{'R1':'PGF2alpha-d4'},'PGFD_GAPS',
         [('C11H13D4O',-1,800.),('C9H11D4O3',-1,1000.),('C11H13D4O2',-1,700.)],
         'Four-D retention is a constrained HR-peak assignment, not yet a structure-specific proof.',
         'constrained measured inference',['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03010006'])]
    detailed=[]
    for n,ak,keys,label,ions,basis,status,urls in specs:
        c=materialize(db,n,ak,keys);z=db.adduct_ions[ak].charge
        parent=combine((formula(c.formula),1),(formula(db.adduct_ions[ak].formula),1))
        calculated=[]
        for text,charge,intensity in ions:
            atoms=formula(text)
            assert charge*z>0 and all(v<=parent.get(e,0) for e,v in atoms.items())
            calculated.append(dict(formula=atoms,charge=charge,mz=mz(atoms,charge),intensity=intensity))
        main_peaks=unique_peaks((x['mz'],x['intensity']) for x in calculated)
        for variant in ['only_independent_fragments','with_independent_water_loss','remove_independent_fragments']:
            pairs=[(x['mz'],x['intensity']) for x in calculated] if variant!='remove_independent_fragments' else []
            pairs.append((c.precursor_mz,30.))
            if variant=='with_independent_water_loss':
                pairs.append((mz(combine((parent,1),('H2O',-1)),z),200.))
            peaks=unique_peaks(pairs);ss,tt,accept=score_case(db,n,ak,c,peaks)
            row=dict(rule_number=n,adduct=ak,member=keys,variant=variant,formula=c.formula,
                independent_ions=calculated,basis=basis,evidence_status=status,source_urls=urls,
                existing_gate_passed=accept,evidence_scope=ms2_evidence_scope(ss.matched,c.precursor_mz,8.),
                matched_keys=sorted({x.product_key for x in ss.matched}),
                uncovered_independent_ions=[x for x in calculated if not ppm_near(x['mz'],[t['theoretical_mz'] for t in tt])],
                synthetic=True,experimental_formation_proven=False)
            detailed.append(row)
            sample(n,ak,c,peaks,'Synthetic independent targeted contract',f'{label}_{variant.upper()}',
                basis,known_candidate_gate_passed=accept,theoretical_evidence_status=status,independent_ions=calculated)
    save('independent_targeted_checks',detailed)

    # Exact reproduction of a TXB gate counterexample using independent losses.
    c=materialize(db,440,'-H',{'R1':'23-Dinor-TXB2'})
    parent=combine((formula(c.formula),1),('H',-1));ions=[('H4O2',400.),('C1H2O3',600.),('C1H4O4',1000.)]
    peaks=unique_peaks([(c.precursor_mz,50.)]+[(mz(combine((parent,1),(f,-1)),-1),i) for f,i in ions])
    ss,tt,accept=score_case(db,440,'-H',c,peaks)
    sample(440,'-H',c,peaks,'Synthetic independent targeted contract','TXB_DINOR_GATE_COUNTEREXAMPLE',
        'Independent two-water and water/CO2 losses: reproduction of observed rejected combination; not an isomer-specific signature.',
        known_candidate_gate_passed=accept)
    save('txb_independent_counterexample',dict(existing_gate_passed=accept,
        matched_keys=sorted({x.product_key for x in ss.matched}),peaks=peaks))

    # One lower/upper matching-window control for the newly supported LPE head.
    c=materialize(db,101,'-H',{'R1':'18:1'})
    for delta in [-3.,3.,12.]:
        sample(101,'-H',c,[dict(mz=mz(formula('C5H13NO6P'),-1)*(1+delta*1e-6),intensity=1000.)],
            'Synthetic mass-window control',f'LPE_HEAD_PPM_{str(delta).replace("-","NEG_").replace(".","_")}',
            '8 ppm window control for a proposed fragment; production currently has no such target.',product_shift_ppm=delta)

    # Missing structural support must be separated from permitted precursor candidates.
    for n in [1,35,72,101,117,125,133,217,300,301,332,440,441,532,533]:
        s=next(s for s in samples if s['id']==f'WHOLE_R{n:03}')
        c=materialize(db,n,s['expected_adduct'],s['expected_member'])
        sample(n,s['expected_adduct'],c,[dict(mz=c.precursor_mz,intensity=100.)],
            'Synthetic precursor-only control',f'PRECURSOR_ONLY_R{n:03}',
            'Absence of fragment evidence is not automatic rejection for ordinary ungated lipids.')

    # Rewrite after extra member controls; all 533 whole-library cases remain.
    save('whole_contexts',whole);save('program_controls',checks)
    assert len({s['id'] for s in samples})==len(samples)
    (OUT/'dataset/experimental_dataset.json').write_text(json.dumps(samples,ensure_ascii=False,indent=2))
    save('preparation_summary',dict(library_sha256=digest,rules=533,whole_contexts=len(whole),
        rule_adduct_paths=len({(x['rule_number'],x['adduct']) for x in whole}),
        program_controls=len(checks),program_control_failures=sum(not x['passed'] for x in checks),
        failure_types=dict(collections.Counter(x['variant'] for x in checks if not x['passed'])),
        full_target_gate_rejections=[x for x in whole if not x['complete_gate_passed']],
        independent_recipe_targets=len(independent_rows),external_recipe_label_conflicts=len(external_sanity),
        synthetic_pipeline_records=len(samples),pipeline_sources=dict(collections.Counter(s['source'] for s in samples)),
        production_unchanged=sha(LIB)==digest,
        limitation='Qualitative artificial spectra and bounded member contexts. No experimental intensity, mechanism, sensitivity or specificity certification.'))
    assert sha(LIB)==digest
    print(json.dumps(read(OUT/'preparation_summary.json'),ensure_ascii=False,indent=2)[:10000],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepare',action='store_true')
    args=p.parse_args()
    if args.prepare:prepare()
