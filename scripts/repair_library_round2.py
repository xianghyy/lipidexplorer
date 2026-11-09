#!/usr/bin/env python3
"""Stage the second audited repair, preserving every unchanged XML block."""
from pathlib import Path
import argparse
import hashlib
import json
import re
from lxml import etree as ET

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / 'LipidExplorer/docs/validation/library_repair_round2_20261001'
BASELINE = 'f28317c8f2350979067aaa437ebecab93d4f38f4e713d7d4a582ad487135cbd8'


def repair(source, output):
    raw = source.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == BASELINE, 'Input differs from audited baseline'
    text = raw.decode('utf-8')
    matches = list(re.finditer(r'<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>', text, re.S))
    rules = [ET.fromstring(m.group()) for m in matches]
    changes = []

    def set_value(n, node, field, value, reason):
        assert node is not None, (n, field)
        old = node.text if field == 'text' else node.get(field)
        if old == value:
            return
        changes.append(dict(rule_number=n or None, class_key=rules[n-1].get('classKey') if n else None,
            element=node.tag, product_key=node.get('productKey'), field=field,
            before=old, after=value, reason=reason))
        if field == 'text':
            node.text = value
        elif value is None:
            node.attrib.pop(field, None)
        else:
            node.set(field, value)

    def products(n):
        return rules[n-1].findall('./productIonCondition/productIon')

    def product(n, key):
        found = [p for p in products(n) if p.get('productKey') == key]
        assert len(found) == 1, (n, key)
        return found[0]

    def remove(n, key, reason):
        p = product(n, key)
        changes.append(dict(rule_number=n, class_key=rules[n-1].get('classKey'), element=p.tag,
            product_key=key, field='quarantine', before=ET.tostring(p, encoding='unicode', with_tail=False),
            after=None, reason=reason))
        p.getparent().remove(p)

    for n in (16, 34):
        set_value(n, product(n, 'R2-OH+NH4_lv3'), 'ionFilter', '+NH4',
            'Ammonium fragment requires nitrogen supplied by the ammonium precursor')
    for n in (199, 206, 207):
        remove(n, 'C3H1ON1', 'Unsupported copied nitrogen fragment in cholesterol; no standard establishes an ammonium mechanism')
    for key in ('Neu5Ac-H', 'Neu5Ac-H2O-H', 'Neu5Ac+H'):
        remove(244, key, 'Sialic-acid fragment cannot originate from glycodeoxycholic acid ester')

    # All three copied TG[D5] glycerol expressions must retain their five labels.
    for key in ('NL[NH3]', 'M-OH_lv3__variant_3', 'M-OH_lv3__variant_6'):
        p = product(33, key)
        assert 'OCC(CO' in p.text
        set_value(33, p, 'text', p.text.replace('OCC(CO', 'OC(D)(D)C(D)(C(D)(D)O'),
            'Retain the D5 glycerol skeleton; the named loss does not remove five deuteriums')

    m = rules[0].find(".//modification[@modKey='+COOCH3']/replaceStructure")
    assert m.text == 'COC(=O-)CC'
    set_value(1, m, 'text', 'COC(=O)CC', 'Repair invalid carbonyl SMILES syntax')
    for m in rules[1].findall('.//modification'):
        target = m.find('targetStructure')
        if target.text == '^CC=CCCCCCCC':
            set_value(2, target, 'text', target.text + r'(?!\(=O\))',
                'Do not consume the terminal carbonyl carbon in the 10:1/+8OH replacement')
        if m.get('keyFilter') == '[0-9]+:[2-9]$' and '(=O)$' in target.text:
            set_value(2, target, 'text', target.text.replace('(=O)', r'\(=O\)'),
                'Match literal SMILES carbonyl parentheses in six existing FIX modifications')

    # Existing permanent cation: +M means zero added atoms and final charge +1.
    n = 224
    base = rules[n-1].findtext('baseStructure')
    set_value(n, rules[n-1].find('adductIonCondition'), 'text', '+M',
        'Methylated PC is an intrinsic monocation, not neutral M plus H or a negative monoformate adduct')
    for p in products(n):
        if p.get('charge') == '1':
            set_value(n, p, 'ionFilter', '+M', 'Use the existing intrinsic cation path')
    p = product(n, 'M+H')
    set_value(n, p, 'productKey', 'M+', 'Name the bare permanent cation')
    set_value(n, p, 'text', base, 'No proton is added to the permanent cation')
    for site in ('R1', 'R2'):
        p = product(n, 'M+H-' + site + 'OH')
        set_value(n, p, 'productKey', 'M+-' + site + 'OH', 'Permanent cation losing neutral fatty acid')
        set_value(n, p, 'text', base.replace('${' + site + '}', '') + ' + $FM{H-2 O-1}',
            'Use the actual three-carbon lyso skeleton and subtract the free acid from the intrinsic cation')
        remove(n, site + '-H', 'Single formate neutralizes this monocation; it does not produce a negative precursor')
    # Repair this existing standard member using observed, literature-supported
    # cleavage ions. These are NOT universal ions for the other d_SPM members.
    n=500
    for key,formula in (('RvD2_diag_141','C7 H9 O3'),('RvD2_diag_175','C11 H11 O2')):
        p=ET.SubElement(rules[n-1].find('productIonCondition'),'productIon',
            productKey=key,category='C0',level='2',charge='-1',ionFilter='-H',
            subKeyFilter='Resolvin_D2-d5@R1')
        p.text='$FM{'+formula+'}';p.tail='\n        '
        changes.append(dict(rule_number=n,class_key='OxFA',element='productIon',product_key=key,field='add',
            before=None,after=ET.tostring(p,encoding='unicode',with_tail=False),
            reason='Existing Resolvin D2-d5 member: reference fragment in MSBNK-ISAS_Dortmund-IA000166/167/168; RvD2 ions 141/175 also supported by PMC11578181. Exact formula checked against measured HRMS and source atoms'))
    gate=rules[n-1].find("./evidenceCondition[@ionFilter='-H']")
    assert gate is not None
    set_value(n,gate,'requiredAny',gate.get('requiredAny')+';RvD2_diag_141;RvD2_diag_175',
        'Allow documented chain-cleavage evidence as an alternative to generic neutral losses, only for the matching member')

    for key in ('M-H-H2CO', 'M-H-H2-H2CO', 'M-H-H2O-H2CO'):
        remove(38, key, 'Expression omits R3 and has a copied extra carbon; quarantine pending a corresponding acylceramide spectrum')
    set_value(40, product(40, 'M-H'), 'parentKey', None, 'Remove precursor self-cycle')
    set_value(40, product(40, 'M-H'), 'level', '2', 'Intact precursor is a root rather than a child of itself')
    for n in (85, 88, 91, 94):
        bykey = {p.get('productKey'): p for p in products(n)}
        for key in ('LdMeGPE-H3O_lv3', 'dMeGPE-H3O_lv3'):
            if key in bykey:
                p = bykey[key]
                set_value(n, p, 'ionFilter', bykey[p.get('parentKey')].get('ionFilter'),
                    'Child must use an available parent adduct path')
                set_value(n, p, 'category', 'C2', 'Fixed headgroup contains no fatty-chain variable')
    for n, keys in ((88, ('NL[R1-H-H2O]_lv3', 'NL[R2-H-H2O]_lv3')),
                    (117, ('NL[R1-H+K-H2O]_lv3',)), (120, ('NL[R1-H+K-H2O]_lv3',))):
        for key in keys:
            set_value(n, product(n, key), 'ionFilter', '+K', 'Copied child filter conflicts with its potassium parent')
    for n in (86,88):
        for key in ('R2-OH_lv3','NL[R2]_lv3'):
            set_value(n,product(n,key),'ionFilter','+K',
                'Explicitly retain the inherited potassium-only applicability; do not activate an undeclared adduct')
    for n in (145, 151):
        remove(n, 'M-FA1+(I+OCH3)-H', 'Undefined IGNORE modification and a copied unphosphorylated inositol fragment')
    for n, r in enumerate(rules, 1):
        keys = {p.get('productKey') for p in products(n)}
        for e in r.findall('.//evidenceCondition'):
            if e.get('requiredAny'):
                before = [k.strip() for k in re.split('[;,]', e.get('requiredAny')) if k.strip()]
                after = [k for k in before if k in keys]
                if before != after:
                    assert after, (n, before)
                    set_value(n, e, 'requiredAny', ';'.join(after), 'Drop dangling evidence choices while preserving valid alternatives')
    for n in (528,529):
        set_value(n, rules[n-1], 'classKey', 'Sulfonolipid',
            'Separate existing normal and oxidized sulfonolipids from Seminolipid classKey SL')

    replacements = []
    changed_rules = {c['rule_number'] for c in changes if c['rule_number']}
    for n in changed_rules:
        m = matches[n-1]
        replacements.append((m.start(), m.end(), ET.tostring(rules[n-1], encoding='unicode', with_tail=False)))
    gmatch = re.search(r'<substituentGroup\b[^>]*sgKey="OxFA_d_SPM"[^>]*>.*?</substituentGroup>', text, re.S)
    assert gmatch
    group = ET.fromstring(gmatch.group())
    sub = group.find("./substituent[@subKey='Resolvin_D2-d5']")
    assert sub is not None
    for direction in ('leftStructure', 'rightStructure'):
        node = sub.find(direction)
        assert node.text.startswith('[CH](')
        set_value(500, node, 'text', 'C' + node.text[4:], 'Carbonyl carbon cannot have an additional explicit hydrogen')
    replacements.append((gmatch.start(), gmatch.end(), ET.tostring(group, encoding='unicode', with_tail=False)))
    amatch = re.search(r'<adductIonDefinition>.*?</adductIonDefinition>', text, re.S)
    assert amatch
    adducts = ET.fromstring(amatch.group())
    assert not adducts.findall("./adductIon[@ionKey='+M']")
    ion = ET.SubElement(adducts, 'adductIon', ionKey='+M', name='Intrinsic monocation (zero added atoms)', charge='1')
    ion.tail = '\n    '
    changes.append(dict(rule_number=None, element='adductIon', field='add', before=None,
        after='+M; formula empty; charge +1', reason='Zero-atom ion convention for the existing MePC rule'))
    replacements.append((amatch.start(), amatch.end(), ET.tostring(adducts, encoding='unicode', with_tail=False)))
    for start, end, value in sorted(replacements, reverse=True):
        text = text[:start] + value + text[end:]
    result = text.encode('utf-8')
    parsed = ET.fromstring(result)
    assert len(parsed.findall('lipidIonCondition')) == len(rules) == 533
    output.mkdir(parents=True, exist_ok=True)
    dest = output / 'libraryadd.repaired.xml'
    dest.write_bytes(result)
    log = dict(source=str(source.resolve()), source_sha256=BASELINE, destination_sha256=hashlib.sha256(result).hexdigest(),
        changed_rule_count=len({c['rule_number'] for c in changes if c['rule_number']}),
        changed_rules=sorted({c['rule_number'] for c in changes if c['rule_number']}), field_changes=len(changes),
        quarantined_product_count=sum(c['field']=='quarantine' for c in changes), changes=changes,
        conditional_rules=[439,441], conditional_method='Candidate-specific heavy-element conservation in the actual project scorer',
        class_key_migration={'rule_numbers':[528,529],'before':'SL','after':'Sulfonolipid','Seminolipid_remains':'SL'})
    (output / 'repair_log.json').write_text(json.dumps(log, ensure_ascii=False, indent=2))
    print(json.dumps({k:v for k,v in log.items() if k!='changes'}, ensure_ascii=False, indent=2))
    return dest


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=FOLDER/'libraryadd.before.xml')
    p.add_argument('--output', type=Path, default=FOLDER)
    a = p.parse_args()
    repair(a.source, a.output)
