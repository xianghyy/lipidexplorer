#!/usr/bin/env python3
"""Controlled synthetic probes of the project's actual matcher/API.

These inputs deliberately contain suspect theoretical peaks. They demonstrate
software behavior, not experimental fragment observations or identification
accuracy, and are never added to the 493 experimental reference spectra.
"""
from argparse import Namespace
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from audit_library_coverage import representative, Observer
from validate_library_repairs import expression_atoms
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection, build_rule_mz_ranges
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass
from LipidExplorer.ms2_match import score_rule_by_ms2
from LipidExplorer.predict_schema import Ms2Peak
from LipidExplorer.prediction import identify_record
from reaudit_library_existing_rules import independent_structure


def run(library,folder):
    sha=hashlib.sha256(library.read_bytes()).hexdigest()
    summary=json.loads((folder/'summary.json').read_text());assert sha==summary['library_sha256']
    db=load_database_condition(str(library));ranges=build_rule_mz_ranges(db)
    probes=[];seen=set()
    flags=json.loads((folder/'elemental_availability_flags.json').read_text())
    for f in flags:
        if f['kind']!='heavy_atom_excess':continue
        key=(f['rule_number'],f['product_index'],f['adduct'])
        if key in seen:continue
        seen.add(key)
        r=db.lipid_ion_conditions[f['rule_number']-1];prep=_get_rule_prep(db,r)
        selected=representative(r,prep,f['sample']-1);ai=db.adduct_ions[f['adduct']]
        c=_candidate_from_selection(rule=r,prep=prep,selected=selected,adduct=ai,
            adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
        score=score_rule_by_ms2(r,(Ms2Peak(mz=f['product_mz'],intensity=100.),),8.,0.,ai,
            variables=c.variables_formula,variables_smiles=c.variables_smiles,variables_mass=c.variables_mass,
            variables_sub_key=c.variables_sub_key,candidate_smiles=c.smiles)
        match=any(m.product_key==f['product_key'] for m in score.matched)
        probes.append(dict(rule_number=f['rule_number'],class_key=r.class_key,adduct=f['adduct'],chains=f['chains'],
            product_key=f['product_key'],input_mz=f['product_mz'],excess=f['excess'],
            suspect_fragment_matched=match,id_score=score.id_score,total_score=score.total_score))
        assert match,'Suspect target did not reproduce'
    conditional=[];conditional_members=0;conditional_targets=0
    for number in (439,441):
        rule=db.lipid_ion_conditions[number-1];prep=_get_rule_prep(db,rule)
        assert prep.needed==['R1'] or tuple(prep.needed)==('R1',)
        for index,option in enumerate(prep.options['R1']):
            conditional_members+=1
            for key in ('-H','+H'):
                ai=db.adduct_ions[key]
                c=_candidate_from_selection(rule=rule,prep=prep,selected={'R1':index},adduct=ai,
                    adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
                assert c is not None
                source=dict(independent_structure(c.smiles)[2])
                for element,count in parse_formula(ai.formula).atoms.items():source[element]=source.get(element,0)+count
                obs=Observer()
                score_rule_by_ms2(rule,(),8.,0.,ai,variables=c.variables_formula,variables_smiles=c.variables_smiles,
                    variables_mass=c.variables_mass,variables_sub_key=c.variables_sub_key,candidate_smiles=c.smiles,evidence_observer=obs)
                for target in obs.targets:
                    conditional_targets+=1
                    p=rule.product_ions[target['pi_index']]
                    atoms=expression_atoms(p.expression,c.variables_smiles,ai)
                    excess={e:count-source.get(e,0) for e,count in atoms.items() if count>source.get(e,0)}
                    if excess:conditional.append(dict(rule_number=number,member=option.sub_key,adduct=key,
                        product_key=p.product_key,source_atoms=source,product_atoms=atoms,excess=excess))
    (folder/'conditional_group_flags.json').write_text(json.dumps(conditional,ensure_ascii=False,indent=2),encoding='utf-8')
    (folder/'conditional_group_summary.json').write_text(json.dumps(dict(rules=[439,441],members=conditional_members,
        evaluated_targets=conditional_targets,flagged_targets=len(conditional)),ensure_ascii=False,indent=2),encoding='utf-8')
    rule=db.lipid_ion_conditions[223];prep=_get_rule_prep(db,rule)
    selected={site:next(i for i,o in enumerate(prep.options[site]) if o.sub_key==value and not o.modification_keys)
        for site,value in {'R1':'16:0','R2':'18:1'}.items()}
    ai=db.adduct_ions['+H']
    c=_candidate_from_selection(rule=rule,prep=prep,selected=selected,adduct=ai,
        adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
    neutral,charge,atoms,formula=independent_structure(c.smiles)
    bare=ion_mz_from_neutral_mass(neutral,charge)
    args=Namespace(class_key='MePC',n_workers=1,chain_mode='auto',include_labeled=False,
        precursor_wide_tol_ppm=10.,polarity=None,ignore_input_polarity=False,debug=False,
        max_per_class=30,max_per_class_subclass_adduct=2,evidence_file=None,evidence_dir=None)
    outputs=[]
    for name,mz in [('intrinsic_cation_mz',bare),('current_library_plus_H_mz',c.precursor_mz)]:
        payload=dict(precursor_mz=mz,polarity='positive',precursor_tol_ppm=8.,product_tol_ppm=8.,
            product_threshold=0.,top_n=10,ms2=[dict(mz=ion_mz_from_neutral_mass(Formula({'C':6,'H':17,'N':1,'O':4,'P':1}).exact_mass(),1),intensity=100.)])
        prediction=identify_record(payload,args,db,ranges)
        outputs.append(dict(case=name,payload=payload,result_count=len(prediction.get('results',[])),prediction=prediction))
    result=dict(library_sha256=sha,engine_sha256=summary['engine_sha256'],
        input_type='Controlled synthetic diagnostics, not experimental spectra',heavy_atom_probes=probes,
        mepc=dict(chains=c.variables_sub_key,independent_formula=formula,intrinsic_charge=charge,
            bare_ion_mz=bare,library_precursor_mz=c.precursor_mz,difference_da=c.precursor_mz-bare,
            isolation_class_constraint='MePC',cases=outputs))
    assert hashlib.sha256(library.read_bytes()).hexdigest()==sha
    (folder/'core_diagnostic_probes.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(dict(heavy_atom_probes=len(probes),all_suspect_peaks_matched=all(p['suspect_fragment_matched'] for p in probes),
        mepc_bare_ion_mz=bare,mepc_current_precursor_mz=c.precursor_mz,
        mepc_api_results=[dict(case=o['case'],results=o['result_count']) for o in outputs]),ensure_ascii=False,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,default=ROOT/'libraryadd.xml')
    p.add_argument('--output',type=Path,default=ROOT/'LipidExplorer/docs/validation/library_reaudit_20261001')
    a=p.parse_args();run(a.library,a.output)
