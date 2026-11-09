#!/usr/bin/env python3
"""Apply independently reviewed proposals to a staged 533-rule library only."""
from pathlib import Path
from copy import deepcopy
from collections import Counter
import hashlib
import json
import re
import sys
from lxml import etree as E

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from audit_library_coverage import write_csv
F=ROOT/'LipidExplorer/docs/validation/library_full_recheck_20261002'


def build():
    tree=E.parse(str(F/'libraryadd.baseline.xml'))
    root=tree.getroot();rules=root.findall('lipidIonCondition');changes=[]
    assert len(rules)==533
    remappings={}

    def change(n,node,new,issue,source,attribute=None):
        old=node.get(attribute) if attribute else node.text
        if old==new:return
        changes.append(dict(rule_number=n,class_key=rules[n-1].get('classKey'),
            node=node.tag,product_key=node.get('productKey'),attribute=attribute,
            old=old,new=new,issue=issue,evidence=source))
        if attribute:node.set(attribute,new)
        else:node.text=new

    def product(n,key):
        found=rules[n-1].xpath('./productIonCondition/productIon[@productKey=$key]',key=key)
        assert len(found)==1,(n,key,len(found))
        return found[0]

    def add(n,key,expression,charge,ion_filter,category,level,evidence,sub_key_filter=None):
        assert not rules[n-1].xpath('./productIonCondition/productIon[@productKey=$key]',key=key),(n,key)
        node=E.SubElement(rules[n-1].find('productIonCondition'),'productIon',
            productKey=key,category=category,level=str(level),charge=str(charge),ionFilter=ion_filter)
        node.text=expression;node.tail='\n            '
        if sub_key_filter:node.set('subKeyFilter',sub_key_filter)
        changes.append(dict(rule_number=n,class_key=rules[n-1].get('classKey'),node='productIon',
            product_key=key,attribute=None,old=None,new=expression,issue='add_supported_product',evidence=evidence))

    p1=json.loads((F/'review_1_180/proposals.json').read_text())
    for proposal in p1:
        n=proposal['rule_number'];action=proposal['action']
        if action=='optional_display_name_cleanup':continue
        if action=='add_product':
            add(n,proposal['product_key'],proposal['expression'],proposal['charge'],proposal['ion_filter'],
                proposal['category'],proposal['level'],proposal)
        elif action=='metadata_name_only':
            # These already have accurate display names; the old keys remain
            # compatibility aliases. Do not count cosmetic edits as repairs.
            if n in {80,81}:continue
            assert rules[n-1].get('subclassName')==proposal['old_subclass_name']
            change(n,rules[n-1],proposal['new_subclass_name'],'name_does_not_describe_actual_template',proposal,'subclassName')
        elif action=='restrict_chemical_substituent_identity':
            original=root.find('./substituentDefinition/substituentGroup[@sgKey="dFA1"]')
            group=deepcopy(original)
            saturated=n==44
            group_key='dFA1_saturated_identity' if saturated else 'dFA1_unsaturated_identity'
            group.set('sgKey',group_key)
            for sub in list(group):
                u=int(re.search(r':(\d+)$',sub.get('subKey')).group(1))
                if (u==0)!=saturated:group.remove(sub)
            assert len(group)>0
            root.find('substituentDefinition').append(group)
            node=rules[n-1].find('./substituentCondition/substituentTarget[@siteKey="'+proposal['site']+'"]')
            assert node.get('baseKey')==proposal['old_base_key']
            change(n,node,group_key,'LCB_saturation_must_match_named_chemical_subclass',proposal,'baseKey')
        elif action in {'replace_product','replace_product_expression'}:
            node=product(n,proposal['product_key']);assert node.text==proposal['old_expression']
            change(n,node,proposal['new_expression'],'correct_existing_fragment_formula',proposal)
        elif action in {'set_condition_attribute','repair_chemical_member_range'}:
            node=rules[n-1].find('substituentCondition')
            attribute=proposal['attribute'].split('.')[-1]
            assert node.get(attribute)==str(proposal['old_value'])
            change(n,node,str(proposal['new_value']),'restore_known_member_of_existing_chemical_class',proposal,attribute)
        else:raise ValueError(action)

    p2=json.loads((F/'review_181_360/repair_proposals.json').read_text())
    for proposal in p2:
        n=proposal['number']
        for edit in proposal['nodes']:
            node=product(n,edit['productKey']) if edit['tag']=='productIon' else rules[n-1].find(edit['tag'])
            assert node.text==edit['old'],(n,edit['productKey'])
            change(n,node,edit['new'],proposal['issue_type'],proposal)
    addition_path=F/'review_181_360/additions.json'
    if addition_path.exists():
        for proposal in json.loads(addition_path.read_text()):
            n=proposal.get('rule_number',proposal.get('number'))
            attrs=proposal['attributes']
            add(n,attrs['productKey'],proposal['expression'],attrs['charge'],attrs['ionFilter'],
                attrs['category'],attrs['level'],proposal)

    p3=json.loads((F/'review_361_533/repair_proposals.json').read_text())
    extra_path=F/'review_361_533/fragment_formula_repair_proposals.json'
    if extra_path.exists():p3.extend(json.loads(extra_path.read_text()))
    for proposal in p3:
        n=proposal['rule_number']
        if 'product_key' in proposal:
            node=product(n,proposal['product_key']);assert node.text==proposal['old_expression']
            change(n,node,proposal['new_expression'],'observed_HR_product_disagrees_with_old_formula',proposal)
            if proposal.get('preserve_real_old_ion'):
                key={433:'diag_233_pge_o2',434:'diag_235_pgb_minor_235170',488:'diag_124_dihe14'}[n]
                add(n,key,proposal['old_expression'],-1,'-H',node.get('category'),node.get('level'),proposal,
                    'PGE3@R1' if n==433 else None)
            # Correct the nominal key, preserving all evidence references.
            if n==496:
                oldkey=node.get('productKey');newkey='diag_239_dpgb'
                change(n,node,newkey,'correct_nominal_product_name',proposal,'productKey')
                remappings[(n,oldkey)]=newkey
        elif 'substituent_group' in proposal:
            group=root.find('./substituentDefinition/substituentGroup[@sgKey="'+proposal['substituent_group']+'"]')
            member=group.find('./substituent[@subKey="'+proposal['sub_key']+'"]')
            for direction in proposal['directions']:
                node=member.find(direction);assert node.text==proposal['old_structure'],(n,direction)
                change(n,node,proposal['new_structure'],proposal.get('issue_type','correct_named_member_structure'),proposal)
        else:raise ValueError(proposal)

    identity_path=F/'review_361_533/identity_repair_proposals.json'
    if identity_path.exists():
        for proposal in json.loads(identity_path.read_text()):
            n=proposal['rule_number']
            group=root.find('./substituentDefinition/substituentGroup[@sgKey="'+proposal['substituent_group']+'"]')
            member=group.find('./substituent[@subKey="'+proposal['sub_key']+'"]')
            for direction in ('left','right'):
                node=member.find(direction+'Structure')
                assert node.text==proposal['old_'+direction],(n,direction)
                change(n,node,proposal['new_'+direction],'correct_named_functional_group_or_double_bond_position',proposal)

    additions_path=F/'review_361_533/fragment_addition_proposals.json'
    for proposal in json.loads(additions_path.read_text()):
        add(proposal['rule_number'],proposal['product_key'],proposal['new_expression'],
            proposal['charge'],proposal['ionFilter'],proposal['category'],proposal['level'],proposal,
            proposal.get('subKeyFilter'))

    for proposal in json.loads((F/'review_361_533/scope_repair_proposals.json').read_text()):
        n=proposal['rule_number'];node=product(n,proposal['product_key'])
        assert node.text==proposal['expression']
        assert node.get(proposal['attribute'])==proposal['old_value']
        change(n,node,proposal['new_value'],proposal['issue'],proposal,proposal['attribute'])

    tg=json.loads((F/'review_181_360/tgest518/repair_proposal.json').read_text())
    n=tg['number'];assert n==518
    new_group=E.fromstring(tg['new_group_xml'].encode())
    old_group=root.find('./substituentDefinition/substituentGroup[@sgKey="hydroxy FA"]')
    assert {s.get('subKey') for s in new_group}=={s.get('subKey') for s in old_group}
    assert root.find('./substituentDefinition/substituentGroup[@sgKey="TG_EST_HFA_acyl"]') is None
    root.find('substituentDefinition').append(new_group)
    old_target=rules[n-1].find('./substituentCondition/substituentTarget[@siteKey="R2"]')
    expected_target=E.fromstring(tg['old_R2_substituent_xml'].encode())
    def semantic_node(node):
        return (node.tag,dict(node.attrib),(node.text or '').strip(),[semantic_node(c) for c in node])
    assert semantic_node(old_target)==semantic_node(expected_target)
    new_target=E.fromstring(tg['new_R2_substituent_xml'].encode())
    changes.append(dict(rule_number=n,class_key='TG',node='substituentTarget',product_key=None,
        attribute='R2_definition',old=E.tostring(old_target,encoding='unicode'),
        new=E.tostring(new_target,encoding='unicode'),issue='restore_glycerol_and_estolide_ester_connectivity',evidence=tg))
    old_target.getparent().replace(old_target,new_target)
    target4=rules[n-1].find('./substituentCondition/substituentTarget[@siteKey="R4"]')
    assert target4.get('direction')==tg['R4_direction_old']
    change(n,target4,tg['R4_direction_new'],'restore_estolide_acyl_direction',tg,'direction')
    for edit in tg['nodes']:
        node=product(n,edit['productKey']) if edit['tag']=='productIon' else rules[n-1].find(edit['tag'])
        assert node.text==edit['old']
        change(n,node,edit['new'],'restore_glycerol_and_estolide_ester_connectivity',tg)
    for edit in tg.get('attributes',[]):
        node=product(n,edit['productKey'])
        attribute=edit.get('attribute',edit.get('name'))
        assert node.get(attribute)==edit['old']
        change(n,node,edit['new'],'native_adduct_product_supported_by_primary_MS2',tg,attribute)
    for addition in (tg.get('additions') or [tg['addition']]):
        attrs=addition['attributes']
        add(n,attrs['productKey'],addition['expression'],attrs['charge'],attrs['ionFilter'],
            attrs['category'],attrs['level'],addition)

    for (n,oldkey),newkey in remappings.items():
        for node in rules[n-1].iter():
            for attribute in ('requiredAll','requiredAny','parentKey'):
                if node.get(attribute):
                    new=re.sub(r'(?<![A-Za-z0-9_])'+re.escape(oldkey)+r'(?![A-Za-z0-9_])',newkey,node.get(attribute))
                    change(n,node,new,'preserve_existing_evidence_reference_semantics',dict(old_key=oldkey,new_key=newkey),attribute)

    for n,name in [(336,'Vitamin D3 (cholecalciferol) template'),
                   (533,'Lithocholic acid (LCA) template; legacy BA class')]:
        change(n,rules[n-1],name,'make_fixed_template_scope_explicit',
               dict(basis='Official parent graph identity; no class or chemical structure expansion'),'subclassName')
    old=E.parse(str(F/'libraryadd.baseline.xml')).getroot()
    assert E.tostring(old.find('adductIonDefinition'))==E.tostring(root.find('adductIonDefinition'))
    for n,(before,after) in enumerate(zip(old.findall('lipidIonCondition'),rules),1):
        assert before.get('classKey')==after.get('classKey')
        assert before.get('subclassKey')==after.get('subclassKey')
        assert [a.text for a in before.findall('adductIonCondition')]==[a.text for a in after.findall('adductIonCondition')]
        condition_before=dict(before.find('substituentCondition').attrib)
        condition_after=dict(after.find('substituentCondition').attrib)
        if n==67:
            assert condition_before['minSumUNum']=='1' and condition_after['minSumUNum']=='0'
            condition_before['minSumUNum']='0'
        assert condition_before==condition_after
        for a,b in zip(before.findall('evidenceCondition'),after.findall('evidenceCondition')):
            for attribute in a.attrib:
                normalized=a.get(attribute)
                for (rn,key),value in remappings.items():
                    if rn==n:normalized=normalized.replace(key,value)
                assert normalized==b.get(attribute),(n,attribute)
        assert len(before.findall('evidenceCondition'))==len(after.findall('evidenceCondition'))
    destination=F/'libraryadd.rechecked.xml'
    tree.write(str(destination),encoding='utf-8',xml_declaration=True)
    summary=dict(baseline_sha256=hashlib.sha256((F/'libraryadd.baseline.xml').read_bytes()).hexdigest(),
        final_sha256=hashlib.sha256(destination.read_bytes()).hexdigest(),rules=533,
        edited_rules=sorted({c['rule_number'] for c in changes}),edited_rule_count=len({c['rule_number'] for c in changes}),
        changed_nodes=len(changes),added_products=sum(c['issue']=='add_supported_product' for c in changes),
        fragment_definitions=sum(len(r.findall('./productIonCondition/productIon')) for r in rules),
        ordinary_evidence_gates_added=0,ranking_code_modified=False,
        class_keys_and_legacy_subclass_keys_preserved=True,addition_evidence_counts=dict(Counter(
          c['evidence'].get('evidence_type', 'same_standard_HR_MS2_formula_inference' if any(k in c['evidence'] for k in ['official_hr_spectra','matched_spectrum_ids','new_matched_spectrum_ids'])
            else 'primary_MSMS_nominal_plus_formula_inference') for c in changes if c['issue']=='add_supported_product')))
    (F/'changes.json').write_text(json.dumps(changes,ensure_ascii=False,indent=2));write_csv(F/'changes.csv',changes)
    (F/'build_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':build()
