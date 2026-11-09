#!/usr/bin/env python3
"""Read-only checks for inert modification patterns and class-key collisions."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _pick_direction
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass
from audit_library_coverage import write_csv


def audit(library,output):
    db=load_database_condition(str(library))
    modifications=[]; filters=[]; labels=defaultdict(list); count=0
    for n,r in enumerate(db.lipid_ion_conditions,1):
        ident=dict(rule_number=n,class_key=r.class_key,subclass_key=r.subclass_key)
        sites={s.site_key:s for s in r.substituent_targets}
        labels[r.class_key].append(dict(**ident,group=r.group,tname=r.tname))
        for s in r.substituent_targets:
            for i,m in enumerate(s.modifications):
                count+=1;eligible=0;hits=[];error=None;literal_hits=[]
                try:
                    kf=re.compile(m.key_filter) if m.key_filter else None
                    pat=re.compile(m.target_structure)
                    # Compare only the common carbonyl-parenthesis typo. Do not
                    # escape all regex syntax or silently propose a new pattern.
                    escaped=re.compile(m.target_structure.replace('(=O)',r'\(=O\)'))
                    for sub in db.substituent_groups[s.base_key].substituents:
                        if kf and not kf.search(sub.sub_key):continue
                        eligible+=1;smi=_pick_direction(sub,s.direction)
                        if pat.search(smi):hits.append(sub.sub_key)
                        if escaped.search(smi):literal_hits.append(sub.sub_key)
                except re.error as exc:error=str(exc)
                if error or eligible and not hits:
                    modifications.append(dict(**ident,site=s.site_key,modification_index=i,mod_key=m.mod_key,
                        mod_type=m.mod_type,target=m.target_structure,key_filter=m.key_filter,eligible_members=eligible,
                        raw_pattern_matches=hits,carbonyl_parentheses_escaped_matches=literal_hits,error=error,
                        referenced_products=[p.product_key for p in r.product_ions if p.sub_mod_filter==m.mod_key+'@'+s.site_key]))
        for p in r.product_ions:
            if not p.sub_mod_filter:continue
            match=re.fullmatch(r'\s*([^@\s]+)@\s*(R\d+)\s*',p.sub_mod_filter)
            if not match or match[2] not in sites or not any(m.mod_key==match[1] and m.mod_type=='IGNORE' for m in sites[match[2]].modifications):
                filters.append(dict(**ident,product_key=p.product_key,sub_mod_filter=p.sub_mod_filter,
                    expression=p.expression,kind='undefined_ignore_modification'))
    collisions=[dict(class_key=key,groups=sorted({v['group'] for v in values}),rules=values)
        for key,values in labels.items() if len({v['group'] for v in values})>1]
    summary=dict(created_utc=datetime.now(timezone.utc).isoformat(),library_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
        modifications=count,no_raw_pattern_match=len(modifications),no_match_by_type=dict(Counter(x['mod_type'] for x in modifications)),
        undefined_submod_filters=len(filters),cross_category_class_keys=len(collisions),
        limitations='Pattern checks use raw directed substituents. IGNORE entries without product references are dormant metadata, not missed generated precursors.')
    output.mkdir(parents=True,exist_ok=True)
    for name,data in [('metadata_summary',summary),('modification_flags',modifications),('submod_filter_flags',filters),('cross_category_class_keys',collisions)]:
        (output/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
        if isinstance(data,list):write_csv(output/(name+'.csv'),data)
    print(json.dumps(summary,ensure_ascii=False,indent=2))


def check_named_losses(library,snapshot,output):
    assert json.loads((snapshot/'summary.json').read_text())['sha256']==hashlib.sha256(library.read_bytes()).hexdigest()
    pat=re.compile(r'^M([+-](?:NH4|Na|Li|K|HCOO|CH3COO|Cl|H))((?:-(?:[2-9])?(?:H2SO4|H3PO4|CH3COOH|CH3OH|H2CO|CH2O|H2O|CO2|NH3|HPO3|CO|H2))*)$')
    loss=re.compile(r'-([2-9]?)(H2SO4|H3PO4|CH3COOH|CH3OH|H2CO|CH2O|H2O|CO2|NH3|HPO3|CO|H2)')
    def mass(text):
        atoms=Counter()
        for element,count in re.findall(r'([A-Z][a-z]?)([0-9]*)',text):atoms[element]+=int(count or 1)
        return Formula(dict(atoms)).exact_mass()
    flags=[];checked=0; ammonia=[]
    for t in json.loads((snapshot/'targets.json').read_text()):
        if t['product_key']=='NL[NH3]':
            expected=t['precursor_mz']-mass('NH3')/abs(t['charge'])
            if abs(expected-t['product_mz'])>.002:ammonia.append({**t,'named_expected_mz':expected,'difference_da':t['product_mz']-expected})
        match=pat.fullmatch(t['product_key'].split('__variant_')[0])
        if not match:continue
        adduct=match[1]
        expected=parse_formula(t['formula']).exact_mass()+(-mass('H') if adduct=='-H' else mass(adduct[1:]))
        for count,formula in loss.findall(match[2]):expected-=int(count or 1)*mass(formula)
        mz=ion_mz_from_neutral_mass(expected,t['charge']);checked+=1
        if abs(mz-t['product_mz'])>.002:flags.append({**t,'named_expected_mz':mz,'difference_da':t['product_mz']-mz})
    summary=dict(checked_targets=checked,flagged_targets=len(flags),unique_definitions=len({(x['rule_number'],x['product_index']) for x in flags}),tolerance_da=.002,pattern=pat.pattern)
    (output/'named_molecular_loss_flags.json').write_text(json.dumps(flags,ensure_ascii=False,indent=2),encoding='utf-8')
    write_csv(output/'named_molecular_loss_flags.csv',flags)
    (output/'named_molecular_loss_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    (output/'ammonia_loss_flags.json').write_text(json.dumps(ammonia,ensure_ascii=False,indent=2),encoding='utf-8')
    write_csv(output/'ammonia_loss_flags.csv',ammonia)
    summary['ammonia_loss_mismatches']=len(ammonia)
    (output/'named_molecular_loss_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,default=ROOT/'libraryadd.xml')
    p.add_argument('--output',type=Path,default=ROOT/'LipidExplorer/docs/validation/library_reaudit_20261001')
    p.add_argument('--snapshot',type=Path,default=ROOT/'LipidExplorer/docs/validation/library_repair_20260930/audit_after')
    a=p.parse_args();audit(a.library,a.output);check_named_losses(a.library,a.snapshot,a.output)
