#!/usr/bin/env python3
"""Stage reproducible repairs of existing rules; never add a lipid class.

The input must be the audited original. Only changed XML blocks are serialized.
The resulting library is installed separately, after validation.
"""
from __future__ import annotations
import argparse
import copy
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path
from lxml import etree as ET

ROOT = Path(__file__).resolve().parents[1]
ORIGINAL_SHA256 = '1d8b7826bdb2f64a68751963deba068e1bd5e7751809c1adc7261d0115f4bec2'


def repair(source: Path, destination: Path, log_path: Path):
    raw = source.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == ORIGINAL_SHA256, 'Input differs from the audited original'
    text = raw.decode('utf-8')
    blocks = list(re.finditer(r'<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>', text, re.S))
    rules = [ET.fromstring(m.group()) for m in blocks]
    tree = ET.fromstring(raw)
    groups = {g.get('sgKey'): g for g in tree.findall('./substituentDefinition/substituentGroup')}
    changes, exclusions = [], []

    def change(n, node, field, value, reason):
        old = node.text if field == 'text' else node.get(field)
        if old == value:
            return
        changes.append(dict(rule_number=n, class_key=rules[n-1].get('classKey') if n else None,
            product_key=node.get('productKey'), element=node.tag, field=field,
            before=old, after=value, reason=reason))
        if field == 'text':
            node.text = value
        else:
            node.set(field, value)

    def products(n):
        return rules[n-1].findall('./productIonCondition/productIon')

    def base(n):
        return rules[n-1].findtext('baseStructure')

    def expression(n, key, value, reason):
        found = [p for p in products(n) if p.get('productKey') == key]
        assert found, (n, key)
        for p in found:
            change(n, p, 'text', value, reason)

    def target(n, site, value, reason):
        node = rules[n-1].find(f"./substituentCondition/substituentTarget[@siteKey='{site}']")
        assert node is not None
        change(n, node, 'baseKey', value, reason)

    def remove(n, node, reason):
        changes.append(dict(rule_number=n, class_key=rules[n-1].get('classKey'),
            product_key=node.get('productKey'), element=node.tag, field='remove',
            before=ET.tostring(node, encoding='unicode', with_tail=False), after=None, reason=reason))
        node.getparent().remove(node)

    # Partial expressions and references to sites absent from the rule.
    expression(5, 'M+Na', base(5) + ' + $FM{Na1}', 'Complete the intact FAHFA sodium ion')
    expression(25, 'M-H', base(25) + ' + $FM{H-1}', 'Complete the deprotonated carboxylic TG')
    for n in (314, 317, 318, 340, 341, 300):
        expression(n, 'M+Na', base(n) + ' + $FM{Na1}', 'Use the actual full base, without undefined sites or an extra methylene')

    # Own adduct of the product, independent of an ammonium/formate precursor.
    for n in (5,):
        for p in products(n):
            if p.get('charge') == '-1' and '$AI' in (p.text or ''):
                change(n, p, 'text', p.text.replace('$AI', '$FM{H-1}'), 'Deprotonated fragment does not retain formate')
    for n in (199, 207):
        expression(n, 'M+H-H2O', base(n) + ' + $FM{H-1 O-1}', 'Protonated dehydrated cholesterol has the same formula for all precursor adducts')
    expression(221, 'M-CH3', base(221) + ' + $FM{C-1 H-3}', 'Demethylation removes CH3 from the neutral base exactly once')
    for key, delta in {
        'M+H-H2O': ' + $FM{H1} - $FM{H2 O1}',
        'M+H-HO-PO(OCH3)2': ' + $FM{H1} - $FM{C2 H7 O4 P1}',
        'M+H-H2O-HO-PO(OCH3)2': ' + $FM{H1} - $FM{H2 O1} - $FM{C2 H7 O4 P1}',
        'M+Na-NAO-PO(OCH3)2': ' + $FM{Na1} - $FM{C2 H6 Na1 O4 P1}',
        'M+Na-HO-PO(OCH3)2': ' + $FM{Na1} - $FM{C2 H7 O4 P1}',
        'M+Na-CH3OH': ' + $FM{Na1} - $FM{C1 H4 O1}',
    }.items():
        expression(222, key, base(222) + delta, 'Replace the copied neutral-base placeholder with its named ion/loss')
    expression(222, 'R1-OH', '${R1}O + $FM{H-1 O-1}', 'Acylium has fatty-acid formula minus OH')
    expression(222, 'R1+H', '${R1}O + $FM{H1}', 'Protonated fatty acid is independent of the precursor adduct')
    for n in (297, 311, 521, 522, 523):
        expression(n, 'M+H', base(n) + ' + $FM{H1}', 'Protonated product from protonated or ammoniated precursor')
    p = next(p for p in products(250) if p.get('productKey') == 'M+H')
    sodium = copy.deepcopy(p)
    sodium.set('productKey', 'M+Na'); sodium.set('ionFilter', '+Na')
    sodium.text = base(250) + ' + $FM{Na1}'
    p.addnext(sodium)
    changes.append(dict(rule_number=250, class_key='DGTS', product_key='M+Na', element='productIon',
        field='split', before='M+H on +H;+Na', after='M+H on +H; M+Na on +Na',
        reason='Separate existing H and Na targets without changing their masses'))
    change(250, p, 'ionFilter', '+H', 'Name and adduct must agree')
    change(250, p, 'text', base(250) + ' + $FM{H1}', 'Explicit protonated molecule')

    # Seminolipid was represented as an anion and then deprotonated a second time.
    n = 32
    neutral = base(n).replace('[O-]', 'O')
    change(n, rules[n-1].find('baseStructure'), 'text', neutral, 'Store a neutral sulfate ester before applying precursor adduct')
    expression(n, 'M-H', neutral + ' + $FM{H-1}', 'Deprotonate the neutral base once')
    expression(n, 'LSL(R1)-H2O-H', neutral.replace('${R2}', '') + ' + $FM{H-3 O-1}', 'Neutral lyso compound minus H and water')
    expression(n, 'R2-H', 'O${R2} + $FM{H-1}', 'Deprotonated esterified fatty acid requires both oxygens')
    expression(n, 'M+Na', neutral + ' + $FM{Na1}', 'Sodium ion of the neutral base')
    expression(n, 'M-H2SO4+H', neutral + ' + $FM{H1} - $FM{H2 O4 S1}', 'Named loss is sulfuric acid, not SO3')
    expression(n, 'M-H2SO4+NH4', neutral + ' + $FM{N1 H4} - $FM{H2 O4 S1}', 'Named sulfuric acid loss with ammonium retained')
    expression(312, 'M+H-H2SO4', base(312) + ' + $FM{H1} - $FM{H2 O4 S1}', 'Named loss is sulfuric acid, not SO3')

    # Helper groups repair the topology of already-present subclasses.
    helpers = []
    def helper(key, origin, transform):
        g = ET.Element('substituentGroup', sgKey=key, type=groups[origin].get('type'))
        for s in groups[origin]:
            t = copy.deepcopy(s)
            if transform(t):
                g.append(t)
            else:
                exclusions.append(dict(group=key, sub_key=s.get('subKey'), reason='Cannot represent this chain in this topology'))
        assert len(g)
        helpers.append(g)
        return g

    def beta(t):
        l, r = t.find('leftStructure'), t.find('rightStructure')
        if not (l.text.startswith('C(=O)C(O)C') and r.text.endswith('CC(O)C(=O)')):
            return False
        l.text = 'C(=O)CC(O)' + l.text[len('C(=O)C(O)C'):]
        r.text = r.text[:-len('CC(O)C(=O)')] + 'C(O)CC(=O)'
        return True

    def omega(t):
        t.find('leftStructure').text += 'O'
        t.find('rightStructure').text = 'O' + t.findtext('rightStructure')
        t.set('subKey', 'h' + t.get('subKey'))
        return True

    def beta_tail(t):
        l, r = t.find('leftStructure'), t.find('rightStructure')
        if not (l.text.startswith('C(=O)CC') and r.text.endswith('CCC(=O)')):
            return False
        # Carbonyl/alpha/beta carbons are explicit in the EBDS base. The subKey
        # deliberately records the full N-acyl chain, as dFA groups record the
        # full LCB even though part of the LCB also resides in the base.
        l.text = l.text[len('C(=O)CC'):]
        r.text = r.text[:-len('CCC(=O)')]
        t.set('subKey', 'h' + t.get('subKey'))
        return bool(l.text and r.text)

    helper('beta-h-FA', 'h-FA', beta)
    helper('omega-h-FA', 'FA2', omega)
    helper('beta-hFA-tail', 'FA2', beta_tail)
    helper('dFA_unsat', 'dFA1', lambda t: int(t.get('subKey').split(':')[1]) > 0)
    for n in (519, 520, 521, 522):
        target(n, 'R2', 'beta-h-FA', 'Move the hydroxy group from alpha to beta in the existing beta subclass')
    for n, site in ((73, 'R2'), (340, 'R1'), (341, 'R1')):
        target(n, site, 'dFA_sat', 'Dihydro subclasses require a saturated LCB; acyl unsaturation remains allowed')
    for n, site in ((72, 'R2'), (317, 'R1'), (520, 'R1'), (522, 'R1'), (526, 'R1'), (527, 'R1')):
        target(n, site, 'dFA_unsat', 'Distinguish the paired sphingosine and dihydrosphingosine subclasses by LCB unsaturation')

    # Esterify the N-acyl hydroxy group rather than an LCB/sugar hydroxy group.
    for n in (524, 525, 526, 527):
        old = base(n)
        if n == 524:
            new = '${R1}C(C(CO)NC(=O)CC(O${R3})${R2})O'
            free = '${R1}C(C(CO)NC(=O)CC(O)${R2})O'
            acid = 'OC(=O)CC(O)${R2}'
            target(n, 'R2', 'beta-hFA-tail', 'Place the EBDS ester on the beta hydroxy of the N-acyl chain')
        else:
            target(n, 'R2', 'omega-h-FA', 'Place the EOS ester on the omega hydroxy of the N-acyl chain')
            core = '${R1}C(C(CO)N${R2})O' if n != 527 else '${R1}C(C(COC1C(C(C(C(O1)CO)O)O)O)N${R2})O'
            new = core.replace('N${R2}', 'N${R2}${R3}')
            free, acid = core, 'O${R2}'
        change(n, rules[n-1].find('baseStructure'), 'text', new, 'Correct the attachment position and missing N-acyl hydroxy oxygen')
        for p in products(n):
            if old in (p.text or ''):
                change(n, p, 'text', p.text.replace(old, new), 'Keep molecular fragments consistent with the corrected base')
        expression(n, 'FA2-H', acid + ' + $FM{H-1}', 'Deprotonated hydroxy N-acyl fatty acid')
        expression(n, 'NL[FA3]', free + ' + $FM{H-1 O-1}', 'Loss of esterifying fatty acid leaves dehydrated hydroxyceramide; ketene loss has a different formula')

    # R1 is N-acyl and R2 is LCB in this set of legacy rules.
    role_rules = (48, 50, 51, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 72, 73, 312)
    for n in role_rules:
        rename = {}
        for p in products(n):
            key = p.get('productKey') or ''
            if not (key.startswith('SPH(R1)') or key.startswith('SPHP(R1)')):
                continue
            if key == 'SPH(R1)-OH-O':
                remove(n, p, 'Legacy product has the wrong chain and no unambiguous elemental-loss meaning; quarantine until a reference spectrum resolves it')
                continue
            phosphorylated = key.startswith('SPHP')
            core = 'NC(COP(=O)(O)O)C(O)${R2}' if phosphorylated else 'NC(CO)C(O)${R2}'
            charge = 'Na1' if '+Na' in key else 'N1 H4' if '+NH4' in key else 'H1'
            suffix = ' - $FM{C1 H4 O2}' if ' - $FM{C1 H4 O2}' in (p.text or '') else ' - $FM{H4 O2}' if ' - $FM{H4 O2}' in (p.text or '') else ' - $FM{H2 O1}' if ' - $FM{H2 O1}' in (p.text or '') else ''
            loss_key = '-H2O-CH2O' if 'C1 H4' in suffix else '-2H2O' if 'H4 O2' in suffix else '-H2O' if suffix else ''
            newkey = ('SPHP' if phosphorylated else 'SPH') + '(R2)+' + ('Na' if charge == 'Na1' else 'NH4' if charge == 'N1 H4' else 'H') + loss_key
            rename[key] = newkey
            change(n, p, 'productKey', newkey, 'The free LCB fragment must identify the actual LCB site')
            change(n, p, 'text', core + ' + $FM{' + charge + '}' + suffix, 'Build the free LCB directly, independent of the fatty-acyl chain and precursor adduct')
            if charge != 'H1':
                change(n, p, 'ionFilter', '+Na' if charge == 'Na1' else '+NH4', 'Restrict a metal/ammonium fragment to its own precursor adduct')
        for p in products(n):
            parent = p.get('parentKey')
            if parent == 'SPH(R1)-OH-O':
                remove(n, p, 'Quarantine descendant of an unresolved parent')
            elif parent in rename:
                change(n, p, 'parentKey', rename[parent], 'Preserve the repaired fragment relationship')
        if n == 64:
            p = next(p for p in products(n) if p.get('productKey') == 'AMIDE(R2)+H')
            change(n, p, 'productKey', 'AMIDE(R1)+H', 'Fatty amide belongs to the N-acyl site')
            change(n, p, 'text', '${R1}N + $FM{H1}', 'Protonated fatty amide retains the acyl carbonyl')

    # Explicitly named protonated/deprotonated free LCB products are independent
    # of precursor water loss or ammonium/formate/acetate retention.
    for n in (311, 317, 318, 339, 340, 341, 519, 520, 521, 522, 523):
        for p in products(n):
            if p.get('productKey', '').startswith(('SPH(', 'Sph(')) and '$AI' in (p.text or ''):
                change(n, p, 'text', p.text.replace('$AI', '$FM{H1}' if p.get('charge') == '1' else '$FM{H-1}'), 'Free LCB fragment carries its own H adduct')

    # The same adduct carry-through defect affects older free-LCB templates.
    # Correct their product adduct and collapse copied names that claim extra
    # losses although the actual expression applies the loss only once.
    for n in (35,36,38,39,40,41,76,78,79,80,81,315):
        renamed = {}
        for p in products(n):
            key, expr = p.get('productKey',''), p.text or ''
            if not key.startswith('SPH(') or '$AI' not in expr:
                continue
            adduct = 'Na1' if '+Na' in key else 'N1 H4' if '+NH4' in key else 'H1'
            change(n,p,'text',expr.replace('$AI','$FM{' + adduct + '}'), 'Free LCB does not inherit precursor dehydration or the wrong metal/ammonium')
            if adduct != 'H1':
                change(n,p,'ionFilter','+Na' if adduct=='Na1' else '+NH4','Use the named fragment adduct only on its matching precursor')
            if '+H-' in key and not p.get('parentKey'):
                loss = '-H2O-CH2O' if expr.endswith('- $FM{C1 H4 O2}') else '-2H2O' if expr.endswith('- $FM{H4 O2}') else '-H2O' if expr.endswith('- $FM{H2 O1}') else None
                if loss:
                    newkey=key.split(')')[0] + ')+H' + loss
                    renamed[key]=newkey
                    change(n,p,'productKey',newkey,'Name the actual single application of the fragment loss')
        for p in products(n):
            if p.get('parentKey') in renamed:
                change(n,p,'parentKey',renamed[p.get('parentKey')],'Preserve canonicalized parent relationship')
    for n in (18,19,22):
        for p in products(n):
            if p.get('productKey')=='NL[NH3]':
                change(n,p,'ionFilter','+NH4','A nitrogen-free glycerolipid can lose ammonia only from the ammonium adduct')
    for key, loss in {'SPH(dFA1)+Ion-H2O-CH2O':' - $FM{C1 H4 O2}',
        'SPH(dFA1)+Ion-2H2O':' - $FM{H4 O2}', 'SPH(dFA1)+Ion-H2O':' - $FM{H2 O1}',
        'SPH(dFA1)+Ion':''}.items():
        p=next(p for p in products(38) if p.get('productKey')==key)
        change(38,p,'text','${R1}C(C(CO)N)O + $FM{H1}'+loss,'Use the actual three-carbon LCB core; copied four-carbon skeleton adds CH2')
        change(38,p,'productKey','SPH(R1)+H'+key[len('SPH(dFA1)+Ion'):],'Identify the LCB site and its own proton adduct')
    for p in products(46):
        if 'Li1' in (p.text or '') or 'LI' in p.get('productKey',''):
            change(46,p,'ionFilter','+Li','A lithium-bearing product/loss requires lithium in the precursor; retain as an inactive reference without adding an adduct')

    # Correct one additional broken ring reference in an existing acylhexose.
    expression(311,'Hex(R3)+Na','OC1C(C(C(C(O1)CO${R3})O)O)O + $FM{Na1}',
        'Use the complete acylated hexose ring rather than an unclosed O1 fragment')
    target(69,'R1','dFA_sat','Deoxysphinganine has a saturated LCB')
    target(68,'R1','dFA_unsat','Deoxysphingosine has an unsaturated LCB')

    # Quarantine atom-impossible copied loss products. These sites have invariant
    # O/N counts across their entire substituent group. No replacement pathway
    # is invented: corrected/observable siblings remain in their rules.
    impossible = {
        40: ['SPH(R1)+H-H2O-CH2O','SPH(R1)+H-2H2O','NL[CH2O+H2O]_lv3','NL[2H2O]_lv3'],
        47: ['NL[CH2O+H2O]_lv3','NL[2H2O]_lv3','NL[H2O]_lv3'],
        68: ['NL[CH2O+H2O]','NL[2H2O]','M+H-2H2O','M+H-H2O-CH2O'],
        69: ['NL[CH2O+H2O]','NL[2H2O]','M+H-2H2O','M+H-H2O-CH2O'],
        78: ['SPH(R1)-OH-H2O-H2O-CH2O_lv3','SPH(R1)-OH-H2O-2H2O_lv3','SPH(R1)-OH-H2O-H2O_lv3','SPH(R1)-OH-H2O-CH2O_lv3','SPH(R1)-OH-2H2O_lv3'],
        79: ['SPH(R1)-OH-H2O-H2O-CH2O_lv3','SPH(R1)-OH-H2O-2H2O_lv3'],
        80: ['SPH(R1)-OH-H2O-H2O-CH2O_lv3','SPH(R1)-OH-H2O-2H2O_lv3','SPH(R1)-OH-H2O-H2O_lv3','SPH(R1)-OH-H2O-CH2O_lv3','SPH(R1)-OH-2H2O_lv3'],
        81: ['SPH(R1)-OH-H2O-H2O-CH2O_lv3','SPH(R1)-OH-H2O-2H2O_lv3'],
        164: ['R1-H-CO2'],165: ['R1-H-CO2'],168: ['R1-H-CO2'],171: ['R1-H-CO2'],
        517: ['M-H-3H2O','M-H-H2O-CO2','M-H-2H2O-CO2'],
        532: ['M+H-2H2O','M+H-3H2O'],
    }
    for n in (208,209,210,215,270,271,272,531):
        impossible[n]=['M+H-2H2O']
    # Every member of these monooxygenated oxylipin groups has only three
    # oxygens in its free acid. Two waters plus CO2 would require four.
    ox_rules = list(range(369,408))+list(range(443,459))+list(range(466,473))+list(range(480,487))+[497]+list(range(502,509))+list(range(513,517))
    for n in ox_rules:
        if n not in (443,467,470,472):
            impossible[n]=['M-H-2H2O-CO2']
    for n, keys in impossible.items():
        removed=set()
        for p in products(n):
            if p.get('productKey') in keys:
                removed.add(p.get('productKey'))
                remove(n,p,'Quarantine a copied loss requiring more oxygen than any permitted chain supplies')
        for p in products(n):
            if p.get('parentKey') in removed:
                remove(n,p,'Quarantine descendant of an atom-impossible parent')

    # Vitamin D template has one oxygen: losing two waters is impossible.
    for p in products(336):
        if p.get('productKey') == 'M+H-2H2O':
            remove(336, p, 'Negative oxygen atom count for a one-oxygen molecule')

    # Correct an existing nominal-250 ion using the public high-resolution MaR1
    # spectrum (LIPID MAPS id 623, m/z 250.1210). Unique CHO formula within 8 ppm
    # and within parent atom counts; the mechanism remains unassigned.
    expression(342, 'diag_250_mar', '$FM{C14 H18 O4}', 'High-resolution experimental m/z 250.1210; original formula gives 250.1574')

    # Remove identical duplicate definitions. For conflicting definitions give
    # earlier ones unique keys, retaining the original key on the last entry:
    # this preserves the engine\'s previous parentKey/evidence lookup choice.
    for n, rule in enumerate(rules, 1):
        by_key = defaultdict(list)
        for p in products(n):
            by_key[p.get('productKey')].append(p)
        used = set(by_key)
        for key, ps in by_key.items():
            seen, retained = set(), []
            for p in reversed(ps):
                signature = (tuple(sorted(p.attrib.items())), (p.text or '').strip())
                if signature in seen:
                    remove(n, p, 'Identical duplicate product definition; retain the last occurrence')
                else:
                    seen.add(signature); retained.append(p)
            retained.reverse()
            for i, p in enumerate(retained[:-1], 1):
                newkey = key + f'__variant_{i}'
                while newkey in used:
                    newkey += '_'
                used.add(newkey)
                change(n, p, 'productKey', newkey, 'Disambiguate conflicting duplicate keys while preserving last-definition parent/evidence lookup')

    replacements = []
    changed_numbers={c['rule_number'] for c in changes}
    for n,(match, rule) in enumerate(zip(blocks, rules),1):
        after = ET.tostring(rule, encoding='unicode', with_tail=False)
        # Serializing an untouched block must not create an incidental diff.
        if n in changed_numbers:
            replacements.append((match.start(), match.end(), after))
    for a, b, after in reversed(replacements):
        text = text[:a] + after + text[b:]

    # Rename only the labelled substituent keys, retaining their isotope SMILES.
    for group, old, new in (('OxFA_d_HETE_20', '20-HETE', '20-HETE-d6'), ('OxFA_d_OxoETE', '5-OxoETE', '5-OxoETE-d7')):
        pattern = r'(<substituentGroup\b[^>]*sgKey="' + re.escape(group) + r'"[^>]*>.*?<substituent\s+subKey=")' + re.escape(old) + r'(")'
        text, count = re.subn(pattern, lambda m: m.group(1) + new + m.group(2), text, count=1, flags=re.S)
        assert count == 1
        changes.append(dict(rule_number=0, class_key='OxFA', element='substituent', field='subKey',
            before=old, after=new, group=group, reason='Expose the actual isotope label; do not map it to an unlabelled standard'))
    helper_text = '\n'.join('        ' + ET.tostring(g, encoding='unicode', with_tail=False) for g in helpers) + '\n    '
    text = text.replace('</substituentDefinition>', helper_text + '</substituentDefinition>', 1)
    repaired = text.encode('utf-8')
    final = ET.fromstring(repaired)
    assert len(final.findall('lipidIonCondition')) == len(rules) == 533
    assert [(r.get('classKey'), r.get('subclassKey')) for r in final.findall('lipidIonCondition')] == [(r.get('classKey'), r.get('subclassKey')) for r in rules]
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(repaired)
    metadata = dict(original_sha256=ORIGINAL_SHA256, repaired_sha256=hashlib.sha256(repaired).hexdigest(),
        source=str(source.resolve()), destination=str(destination.resolve()), rule_count=533,
        changed_rule_count=len({c['rule_number'] for c in changes if c['rule_number']}),
        field_changes=len(changes), helper_groups=[dict(key=g.get('sgKey'), members=len(g)) for g in helpers],
        excluded_helper_members=exclusions, changes=changes,
        limitations='Topology/formula repairs are not validation of every observable fragmentation pathway. Existing adduct lists and lipid class identities are preserved.')
    log_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({k: v for k, v in metadata.items() if k not in ('changes', 'excluded_helper_members')}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=ROOT/'libraryadd.xml')
    p.add_argument('--output', type=Path, default=ROOT/'LipidExplorer/docs/validation/library_repair_20260930/libraryadd.repaired.xml')
    p.add_argument('--log', type=Path, default=ROOT/'LipidExplorer/docs/validation/library_repair_20260930/repair_log.json')
    a = p.parse_args()
    repair(a.source, a.output, a.log)
