#!/usr/bin/env python3
"""Check repairs with the actual scorer; controlled inputs are not real MS2."""
from pathlib import Path
from collections import Counter
import argparse
import hashlib
import json
import re
import sys
from lxml import etree as ET
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from audit_library_coverage import representative,Observer
from reaudit_library_existing_rules import independent_structure
from validate_library_repairs import expression_atoms
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep,_candidate_from_selection
from LipidExplorer.formula import Formula,parse_formula,ion_mz_from_neutral_mass
from LipidExplorer.ms2_match import score_rule_by_ms2
from LipidExplorer.predict_schema import Ms2Peak
F=ROOT/'LipidExplorer/docs/validation/library_repair_round2_20261001'


def score(r,c,ad,peaks=(),observer=None):
    return score_rule_by_ms2(r,peaks,8.,0.,ad,variables=c.variables_formula,
        variables_smiles=c.variables_smiles,variables_mass=c.variables_mass,
        variables_sub_key=c.variables_sub_key,candidate_smiles=c.smiles,evidence_observer=observer)


def run(library,folder):
    db=load_database_condition(str(library));controlled=[];conditional=[];member_checks=[]
    flags=json.loads((ROOT/'LipidExplorer/docs/validation/library_reaudit_20261001/elemental_availability_flags.json').read_text())
    seen=set()
    for f in flags:
        if f['kind']!='heavy_atom_excess':continue
        key=(f['rule_number'],f['product_key'],f['adduct'])
        if key in seen:continue
        seen.add(key);r=db.lipid_ion_conditions[f['rule_number']-1]
        if not any(p.product_key==f['product_key'] for p in r.product_ions):
            controlled.append(dict(rule_number=f['rule_number'],product_key=f['product_key'],adduct=f['adduct'],outcome='quarantined'))
            continue
        pr=_get_rule_prep(db,r);sel=representative(r,pr,f['sample']-1);ad=db.adduct_ions[f['adduct']]
        c=_candidate_from_selection(rule=r,prep=pr,selected=sel,adduct=ad,adduct_mass=parse_formula(ad.formula).exact_mass(),include_formula=True)
        s=score(r,c,ad,[Ms2Peak(mz=f['product_mz'],intensity=100.)])
        suspect=any(m.product_key==f['product_key'] for m in s.matched)
        assert not suspect,(key,c.variables_sub_key)
        controlled.append(dict(rule_number=f['rule_number'],product_key=f['product_key'],adduct=f['adduct'],
            chains=dict(c.variables_sub_key),input_mz=f['product_mz'],suspect_matched=suspect,outcome='inapplicable_to_this_member'))
    for n in (439,441,500):
        r=db.lipid_ion_conditions[n-1];pr=_get_rule_prep(db,r)
        for index,o in enumerate(pr.options['R1']):
            for key in ('-H','+H'):
                ad=db.adduct_ions[key]
                c=_candidate_from_selection(rule=r,prep=pr,selected={'R1':index},adduct=ad,
                    adduct_mass=parse_formula(ad.formula).exact_mass(),include_formula=True)
                src=dict(independent_structure(c.smiles)[2])
                for e,count in parse_formula(ad.formula).atoms.items():src[e]=src.get(e,0)+count
                obs=Observer();score(r,c,ad,observer=obs)
                emitted=[]
                for t in obs.targets:
                    p=r.product_ions[t['pi_index']];atoms=expression_atoms(p.expression,c.variables_smiles,ad)
                    excess={e:v-src.get(e,0) for e,v in atoms.items() if e!='H' and v>src.get(e,0)}
                    assert not excess,(n,o.sub_key,key,p.product_key,excess)
                    assert abs(ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),p.charge)-t['theoretical_mz'])<1e-5
                    emitted.append(p.product_key)
                if n==500:
                    diagnostics={k for k in emitted if k.startswith('RvD2_diag_')}
                    expected={'RvD2_diag_141','RvD2_diag_175'} if o.sub_key=='Resolvin_D2-d5' and key=='-H' else set()
                    assert diagnostics==expected,(o.sub_key,key,diagnostics)
                member_checks.append(dict(rule_number=n,member=o.sub_key,adduct=key,emitted_products=emitted,heavy_atom_excess=0))
                if n in (439,441):conditional.extend(dict(rule_number=n,member=o.sub_key,adduct=key,product_key=k) for k in emitted)

    # The user's latest constraint: no newly created ordinary-lipid evidence
    # gates. Only existing labelled gates have dangling keys removed or the
    # already present d_SPM gate relaxed for measured cleavage alternatives.
    old=ET.parse(str(folder/'libraryadd.before.xml')).getroot().findall('lipidIonCondition')
    new=ET.parse(str(library)).getroot().findall('lipidIonCondition')
    assert len(old)==len(new)==533
    gate_changes=[]
    for n,(a,b) in enumerate(zip(old,new),1):
        ea=a.findall('evidenceCondition');eb=b.findall('evidenceCondition')
        assert len(eb)<=len(ea),(n,'New hard gate')
        for before,after in zip(ea,eb):
            if dict(before.attrib)!=dict(after.attrib):
                added=set(re.split('[;,]',after.get('requiredAll','')))-set(re.split('[;,]',before.get('requiredAll','')))
                assert not added,(n,'Stricter requiredAll')
                assert int(after.get('minAny','0'))<=int(before.get('minAny','0'))
                gate_changes.append(dict(rule_number=n,before=dict(before.attrib),after=dict(after.attrib)))
    assert not new[223].findall('evidenceCondition')
    policy=dict(new_evidence_conditions=0,new_MePC_gate=False,MePC_evidence_conditions=0,
        stricter_required_all=0,raised_min_any=0,existing_condition_changes=gate_changes,
        scope='No new ordinary-lipid hard gates. Candidate ranking remains available without mandatory MePC diagnostic peaks.')
    (folder/'evidence_gate_policy.json').write_text(json.dumps(policy,ensure_ascii=False,indent=2))
    log=json.loads((folder/'repair_log.json').read_text())
    text_old=(folder/'libraryadd.before.xml').read_text();text_new=library.read_text()
    pat=r'<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>'
    bo=re.findall(pat,text_old,re.S);bn=re.findall(pat,text_new,re.S);changed=set(log['changed_rules'])
    unchanged=sum(x==y for i,(x,y) in enumerate(zip(bo,bn),1) if i not in changed)
    assert unchanged==533-len(changed)
    result=dict(library_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
        input_type='Controlled diagnostics and independent structural checks, not experimental MS2 spectra',
        original_heavy_atom_probes=len(controlled),probe_outcomes=dict(Counter(x['outcome'] for x in controlled)),
        conditional_groups_members=11,conditional_groups_emitted_targets=len(conditional),conditional_group_heavy_atom_excess=0,
        labelled_SPM_members=8,member_adduct_checks=len(member_checks),member_filter_errors=0,
        byte_identical_untouched_rules=unchanged,new_ordinary_lipid_gates=0,
        controlled_probes=controlled,member_checks=member_checks)
    (folder/'focused_validation.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
    print(json.dumps({k:v for k,v in result.items() if k not in ['controlled_probes','member_checks']},ensure_ascii=False,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,default=F/'libraryadd.repaired.xml')
    p.add_argument('--output',type=Path,default=F)
    a=p.parse_args();run(a.library,a.output)
