#!/usr/bin/env python3
"""Evaluate a review-only 101/441 patch without changing production XML.

Exact elemental matching supports some assignments; it does not establish
stereochemistry or prove every proposed cleavage. The trial is not deployed.
"""
from __future__ import annotations
import collections
import json
import re
import sys
from pathlib import Path

ROOT=Path('/data1/xiahy/software')
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from lxml import etree as E
from LipidExplorer.loader import load_database_condition
from LipidExplorer.ms2_match import ms2_evidence_scope
from LipidExplorer.precursor_candidate import _get_rule_prep
from audit_library_coverage import write_csv
from deep_theoretical_ms2_20261003 import (OUT,A,LIB,read,sha,save,mz,formula,combine,unique_peaks,score_case,materialize)

def main():
    digest=sha(LIB);tree=E.parse(str(LIB));rules=tree.getroot().findall('lipidIonCondition')
    changes=[]
    def product(n,key,atoms,z,ak,members,basis,status):
        r=rules[n-1];p=E.SubElement(r.find('productIonCondition'),'productIon',
            productKey=key,category='C0',level='2',charge=str(z),ionFilter=ak)
        if members:p.set('subKeyFilter',';'.join(x+'@R1' for x in members))
        p.text='$FM{'+' '.join(e+str(v) for e,v in formula(atoms).items())+'}'
        changes.append(dict(rule_number=n,action='add_product',product_key=key,
            formula=formula(atoms),charge=z,adduct=ak,members=members,
            independent_mz=mz(formula(atoms),z),basis=basis,evidence_status=status,
            deployment='Review-only trial; production unchanged'))
    product(101,'M-R1-ketene-H','C5H13NO6P',-1,'-H',[],
        'Free glycerol + phosphoric acid + ethanolamine - 2 H2O - H, independently reproduced in MassBank spectrum.',
        'primary source pathway plus measured exact peak')
    ltd=['LTD4','1415-LTD4','11-trans-LTD4'];lte=['LTE4','11-trans-LTE4','1415-LTE4']
    product(441,'diag_177_ltd4_neg','C5H9N2O3S',-1,'-H',ltd,
        'Cysteine + glycine - H2O - H; deprotonated cysteinylglycine.',
        'independent component and repeated measured exact peaks')
    product(441,'diag_143_ltd4_neg','C5H7N2O3',-1,'-H',ltd,
        'Deprotonated cysteinylglycine minus H2S.',
        'component-derived loss and repeated measured exact peaks')
    product(441,'diag_120_lte4_neg','C3H6NO2S',-1,'-H',lte,
        'Deprotonated cysteine.', 'independent component and measured exact peak')
    product(441,'diag_333_lte4_neg','C20H29O2S',-1,'-H',lte,
        'Repeated HR peak; inferred sulfur-retaining lipid formula. Exact mechanism remains an inference.',
        'parent-bounded measured elemental inference')
    product(441,'diag_235_lte4_neg','C15H23S',-1,'-H',lte,
        'Repeated HR peak; inferred sulfur-retaining fragment. Exact connectivity remains an inference.',
        'parent-bounded measured elemental inference')
    product(441,'diag_319_ltd_lte_pos','C20H31O3',1,'+H',ltd+lte,
        'Protonated LTE4 minus neutral cysteine; protonated LTD4 minus neutral cysteinylglycine. Repeated positive HR peak.',
        'independent peptide subtraction and repeated measured exact peaks')
    # Adapt the existing mixed-member gates. The new targets' exact member
    # filters prevent cysteine/cysteinylglycine ions admitting LTC4 candidates.
    for e in rules[440].findall('evidenceCondition'):
        additions=['diag_177_ltd4_neg','diag_143_ltd4_neg','diag_120_lte4_neg','diag_333_lte4_neg','diag_235_lte4_neg'] if e.get('ionFilter')=='-H' else ['diag_319_ltd_lte_pos']
        old=e.get('requiredAny');keys=[k for k in re.split('[;,]',old) if k]+additions
        e.set('requiredAny',','.join(keys))
        changes.append(dict(rule_number=441,action='adapt_existing_condition',adduct=e.get('ionFilter'),
            old_required_any=old,new_required_any=e.get('requiredAny'),ordinary_gate_added=False))
    trial=OUT/'libraryadd.trial_101_441.xml'
    tree.write(str(trial),encoding='utf-8',xml_declaration=True)
    reread=E.parse(str(trial)).getroot().findall('lipidIonCondition')
    original=E.parse(str(LIB)).getroot().findall('lipidIonCondition')
    assert len(reread)==533
    assert [i+1 for i,(a,b) in enumerate(zip(original,reread)) if E.tostring(a)!=E.tostring(b)]==[101,441]
    assert E.tostring(tree.getroot().find('substituentDefinition'))==E.tostring(E.parse(str(LIB)).getroot().find('substituentDefinition'))
    assert not reread[100].findall('evidenceCondition')
    save('trial_changes',changes)
    baseline=load_database_condition(str(LIB));patched=load_database_condition(str(trial))
    records=read(OUT/'dataset/experimental_dataset.json')
    target_records=[x for x in records if x['audit_rule_number'] in [101,441]]
    scope_tests=[]
    # Wrong-member diagnostics are tested against each actual candidate, not
    # by changing the observed precursor to a different lipid.
    peptide_sets={'LTC':[('C10H14N3O6',-1),('C10H12N3O5',-1)],
                  'LTD':[('C5H9N2O3S',-1),('C5H7N2O3',-1)],
                  'LTE':[('C3H6NO2S',-1),('C20H29O2S',-1),('C15H23S',-1)]}
    prep=_get_rule_prep(patched,patched.lipid_ion_conditions[440])
    for i,o in enumerate(prep.options['R1']):
        own='LTC' if 'LTC' in o.sub_key else ('LTD' if 'LTD' in o.sub_key else 'LTE')
        c=materialize(patched,441,'-H',{'R1':o.sub_key})
        for source,ions in peptide_sets.items():
            peaks=unique_peaks([(c.precursor_mz,20.)]+[(mz(formula(text),z),1000.) for text,z in ions])
            result,tt,passed=score_case(patched,441,'-H',c,peaks)
            expected=source==own
            row=dict(rule_number=441,member=o.sub_key,source_fragment_family=source,
                expected_pass=expected,actual_pass=passed,check_passed=passed==expected,
                matched_keys=sorted({x.product_key for x in result.matched}),
                limitation='Constructed transplantation control; not population specificity or FDR.')
            scope_tests.append(row)
            target_records.append(dict(id=f'LT_SCOPE_{i}_{source}',source='Synthetic wrong-member control',
                reference_name=f'{o.sub_key} with {source} fragments',reference_url='',
                expected_classes=['OxFA'],expected_subclasses=['LTC4'],expected_adduct='-H',
                audit_rule_number=441,expected_member={'R1':o.sub_key},expected_formula=c.formula,
                synthetic=True,chemical_formation_proven=False,abundance_is_arbitrary=True,
                expected_existing_gate_pass=expected,
                payload=dict(precursor_mz=c.precursor_mz,polarity='negative',precursor_tol_ppm=8.,
                    product_tol_ppm=8.,product_threshold=0.,top_n=10,ms2=peaks)))
    save('trial_member_scope_controls',scope_tests)
    # Check every named member and adduct again using all computable trial ions.
    reachability=[]
    for i,o in enumerate(prep.options['R1']):
        for ak in ['-H','+H']:
            c=materialize(patched,441,ak,{'R1':o.sub_key})
            _,tt,_=score_case(patched,441,ak,c,[])
            peaks=unique_peaks((t['theoretical_mz'],100.) for t in tt)
            ss,_,passed=score_case(patched,441,ak,c,peaks)
            reachability.append(dict(member=o.sub_key,adduct=ak,gate_passed=passed,
                matched_keys=sorted({x.product_key for x in ss.matched}),synthetic=True))
    save('trial_full_member_reachability',reachability)
    (OUT/'targeted_dataset').mkdir(exist_ok=True)
    (OUT/'targeted_dataset/experimental_dataset.json').write_text(json.dumps(target_records,ensure_ascii=False,indent=2))

    # Independent spectra from the existing public cache include both polarities.
    raw=read(ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json')
    member_map={'LTC4':'LTC4','14,15-LTC4':'1415-LTC4','LTD4':'LTD4','14,15-LTD4':'1415-LTD4',
                '11-trans-LTD4':'11-trans-LTD4','LTE4':'LTE4','11-trans-LTE4':'11-trans-LTE4','14,15-LTE4':'1415-LTE4'}
    real=[];real_checks=[];excluded=[]
    for s in raw:
        member=member_map.get(s.get('lm_name'))
        if member is None:continue
        if 'Orbitrap' not in (s.get('instrument') or ''):continue
        ak={'[M-H]-':'-H','[M+H]+':'+H'}.get(s.get('adduct'))
        if not ak:continue
        c=materialize(baseline,441,ak,{'R1':member})
        ppm=(float(s['mz'])-c.precursor_mz)/c.precursor_mz*1e6
        if abs(ppm)>10:
            excluded.append(dict(spectrum_id=s['id'],member=member,adduct=ak,precursor_ppm=ppm,
                reason='Source metadata inconsistent with member/adduct, not a rule failure'))
            continue
        peaks=[dict(mz=float(p['mz']),intensity=float(p['intensity'])) for p in s['spectra']]
        checks={}
        for label,db in [('production',baseline),('trial',patched)]:
            cand=materialize(db,441,ak,{'R1':member});ss,tt,passed=score_case(db,441,ak,cand,peaks)
            base=max(p['intensity'] for p in peaks)
            new_products={p['product_key']:p for p in changes if p['action']=='add_product' and p['rule_number']==441}
            hits=[]
            for x in ss.matched:
                if x.product_key not in new_products:continue
                hits.append(dict(product_key=x.product_key,theoretical_mz=x.theoretical_mz,
                    observed_mz=x.observed_mz,intensity=x.intensity,relative_intensity=x.intensity/base,
                    ppm_error=(x.observed_mz-x.theoretical_mz)/x.theoretical_mz*1e6))
            checks[label]=dict(existing_gate_passed=passed,matched_keys=sorted({x.product_key for x in ss.matched}),
                new_product_observations=hits)
        real_checks.append(dict(spectrum_id=s['id'],member=member,adduct=ak,precursor_ppm=ppm,
            original_peaks=True,new_experiment=False,independent_holdout=False,
            raw_peaks_sha256=__import__('hashlib').sha256(json.dumps(peaks,sort_keys=True).encode()).hexdigest(),
            **checks))
        real.append(dict(id=f'LT_REAL_{s["id"]}',source='Original LIPID MAPS both-polarity leukotriene standard',
            reference_name=s['lm_name'],reference_url='https://www.lipidmaps.org/databases/standardspectraDB/components/'+s['lm_id'].lower(),
            expected_classes=['OxFA'],expected_subclasses=['LTC4'],expected_adduct=ak,
            expected_members=[member],audit_rule_number=441,expected_member={'R1':member},
            synthetic=False,new_experiment=False,independent_holdout=False,
            payload=dict(precursor_mz=float(s['mz']),polarity='positive' if ak=='+H' else 'negative',
                precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=10,ms2=peaks)))
    # Preserve the previous ordinary LPE standard plus unchanged TXB/HpETE controls.
    previous=read(A/'real_blind/dataset/experimental_dataset.json')
    for s in previous:
        if s['audit_rule_number'] in [101,440,478]:real.append(s)
    (OUT/'real_dataset').mkdir(exist_ok=True)
    (OUT/'real_dataset/experimental_dataset.json').write_text(json.dumps(real,ensure_ascii=False,indent=2))
    save('both_polarity_real_checks',real_checks);save('both_polarity_source_exclusions',excluded)

    # Compare every proposed artificial case with both libraries.
    comparisons=[]
    for s in target_records:
        n,ak=s['audit_rule_number'],s['expected_adduct'];values={}
        for label,db in [('production',baseline),('trial',patched)]:
            c=materialize(db,n,ak,s['expected_member'])
            ss,tt,accept=score_case(db,n,ak,c,s['payload']['ms2'])
            values[label]=dict(existing_gate_passed=accept,evidence_scope=ms2_evidence_scope(ss.matched,c.precursor_mz,8.),
                matched_keys=sorted({x.product_key for x in ss.matched}))
        comparisons.append(dict(id=s['id'],rule_number=n,adduct=ak,member=s['expected_member'],**values))
    save('targeted_trial_comparisons',comparisons)
    save('trial_summary',dict(production_sha256=digest,trial_sha256=sha(trial),trial_file=str(trial),
        changed_rules=[101,441],added_products=sum(x['action']=='add_product' for x in changes),
        new_ordinary_gates=0,project_runtime_changed=False,
        wrong_member_controls=len(scope_tests),wrong_member_control_failures=sum(not x['check_passed'] for x in scope_tests),
        trial_all_member_contexts=len(reachability),trial_unreachable_contexts=sum(not x['gate_passed'] for x in reachability),
        targeted_synthetic_records=len(target_records),original_real_records=len(real),
        leukotriene_real_records=len(real_checks),unique_leukotriene_peak_tables=len({x['raw_peaks_sha256'] for x in real_checks}),
        real_gate_rejected_before=sum(not x['production']['existing_gate_passed'] for x in real_checks),
        real_gate_rejected_trial=sum(not x['trial']['existing_gate_passed'] for x in real_checks),
        source_metadata_exclusions=excluded,
        limitation='Review-only patch. Fragment connectivity/isomer specificity and sulfur-containing peak assignments still have limits. Reused public data, not a newly collected holdout.'))
    assert sha(LIB)==digest
    print(json.dumps(read(OUT/'trial_summary.json'),ensure_ascii=False,indent=2))

if __name__=='__main__':main()
