#!/usr/bin/env python3
"""Repair fragment chemistry against a frozen XML; do not edit runtime/scoring."""
from __future__ import annotations
import copy
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from lxml import etree as ET

ROOT = Path(__file__).resolve().parents[1]
F = ROOT / 'LipidExplorer/docs/validation/library_fragments_20261002'
BASELINE = '000262153d19c18d187fb3f42702f8fc0cd40155059b2753b349ed2ba59472bc'
CER_SOURCE = 'https://doi.org/10.1186/s13321-017-0205-3'
GAN_SOURCE = 'https://doi.org/10.1007/s10719-015-9604-8'
PC_SOURCE = 'https://doi.org/10.1016/j.ijms.2006.04.001'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = F / 'libraryadd.before.xml'
    assert digest(source) == BASELINE
    raw = source.read_text()
    blocks = list(re.finditer(r'<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>', raw, re.S))
    rules = [ET.fromstring(m.group()) for m in blocks]
    changes = []

    def setv(n, p, field, value, reason, url, evidence):
        old = p.text if field in {'expression','baseStructure'} else p.get(field)
        if old == value:
            return
        changes.append(dict(rule_number=n, class_key=rules[n-1].get('classKey'),
            subclass_key=rules[n-1].get('subclassKey'), product_key=p.get('productKey'),
            field=field, before=old, after=value, reason=reason,
            source_url=url, evidence_type=evidence))
        if field in {'expression','baseStructure'}:
            p.text = value
        else:
            p.set(field, value)

    def ions(n):
        return rules[n-1].findall('./productIonCondition/productIon')

    def get(n, key):
        matches = [p for p in ions(n) if p.get('productKey') == key]
        assert len(matches) == 1, (n, key)
        return matches[0]

    def rename(n, key, new, reason, url):
        p = get(n, key)
        assert not any(q.get('productKey') == new for q in ions(n)), (n, new)
        # Current audited rules have no references to these names. Fail safely
        # if that assumption changes rather than silently breaking wiring.
        assert not any(q.get('parentKey') == key for q in ions(n)), (n, key)
        assert not any(key in ET.tostring(q).decode() for q in rules[n-1].findall('evidenceCondition'))
        setv(n, p, 'productKey', new, reason, url, 'formula/name consistency')

    def add(n, key, formula, charge, filters, name, reason, url, evidence):
        assert not any(p.get('productKey') == key for p in ions(n)), (n,key)
        r = rules[n-1]
        p = ET.SubElement(r.find('productIonCondition'), 'productIon',
            productKey=key, category='C0', level='2', charge=str(charge),
            ionFilter=filters, name=name)
        p.text = '$FM{' + formula + '}'
        p.tail = '\n        '
        changes.append(dict(rule_number=n, class_key=r.get('classKey'), subclass_key=r.get('subclassKey'),
            product_key=key, field='add', before=None, after=ET.tostring(p,encoding='unicode',with_tail=False),
            reason=reason, source_url=url, evidence_type=evidence))

    # Ceramide de-adducted acyl/core anions are singly charged. The existing
    # level-3 siblings already use -H explicitly; make direct and child paths
    # agree for acetate/formate as well as for the deprotonated precursor.
    for n, r in enumerate(rules, 1):
        if r.get('classKey') == 'Cer':
            for p in ions(n):
                if p.get('charge') == '-1' and '$AI' in (p.text or ''):
                    setv(n, p, 'expression', p.text.replace('$AI', '$FM{H-1}'),
                        'Single-charge ceramide fatty-amide/core anion does not retain precursor formate/acetate',
                        CER_SOURCE, 'experimental fragmentation assignments + conserved substructure')

    # These are explicitly named deprotonated isolated fatty-acid products.
    for n in (26, 78, 79, 80, 81):
        for p in ions(n):
            if p.get('charge') == '-1' and '$AI' in (p.text or '') and (
                'CO2' in p.get('productKey', '') or 'OH+NH2' in p.get('productKey', '')):
                setv(n, p, 'expression', p.text.replace('$AI', '$FM{H-1}'),
                    'Single-charge isolated acyl fragment uses -H independently of precursor adduct/charge',
                    CER_SOURCE, 'formula correction + conserved fatty-acid/amide substructure')
    rename(26, 'R1-H - CO2', 'R1-H-CO2', 'Normalize the named carbon-dioxide loss', CER_SOURCE)
    for n in (26,27,28):
        for p in ions(n):
            if p.get('charge') == '-1' and '$AI' in (p.text or ''):
                assert p.get('productKey').startswith('M-R1-')
                setv(n,p,'expression',p.text.replace('$AI','$FM{H-1}'),
                    'Named deprotonated deacyl-glycan/core fragment: preserve the existing -H formula under formate precursors',
                    None,'existing -H path conserved; formula/adduct consistency, no experimental mechanism claim')

    # Ganglioside terminal B/C ions and single-charge Y/core products cannot
    # inherit two, three or four precursor deprotonations. Retained-charge
    # neutral-loss paths would need distinct charge=-2/-3/-4 definitions.
    for n in range(48, 64):
        r = rules[n-1]
        assert r.get('classKey').startswith(('GM', 'GD', 'GT', 'GQ'))
        for p in ions(n):
            if p.get('charge') == '-1' and '$AI' in (p.text or ''):
                setv(n, p, 'expression', p.text.replace('$AI', '$FM{H-1}'),
                    'Explicit single-charge ganglioside B/Y/acyl anion: use one deprotonation after charge partition',
                    GAN_SOURCE, 'experimental single-charge B/C/Y assignments + charge/formula consistency')
        # These gangliosides have FA at R1 (right-oriented acyl SMILES) and
        # LCB tail at R2. Their negative Cer-template paths still carried the
        # opposite site convention. Correct structures, not merely labels.
        reason = 'Ganglioside R1 is the N-acyl chain and R2 is the LCB tail; correct copied Cer-template site/orientation'
        for key, expression, new_key in (
            ('R1-H-OH+NH2', '${R1}O + $FM{H-1} - $FM{H-1 N-1 O1}', None),
            ('R2-H', '${R1}O + $FM{H-1}', 'R1-H'),
            ('R1-OH_lv3', '${R1}O + $FM{H-1 O-1}', None),
            ('FAMIDE(R2)-H-H2-H2CO_lv3', '${R1}O + $FM{H2 N1} + $FM{H-1} - $FM{C1 H5 O1}', 'FAMIDE(R1)-H-H2-H2CO_lv3'),
            ('FAMIDE(R2)-CH2-H_lv3', '${R1}O + $FM{H2 N1} + $FM{H-1} - $FM{C1 H3 O1}', 'FAMIDE(R1)-CH2-H_lv3'),
            ('FAMIDE(R2)-H_lv3', '${R1}O + $FM{H2 N1} + $FM{H-1} - $FM{H1 O1}', 'FAMIDE(R1)-H_lv3'),
            ('FRAG[R1]-H_lv3', '${R2}O + $FM{C1 H2 O1} + $FM{H-3 O-1}', 'FRAG[R2]-H_lv3'),
            ('NL[R1,H2O]_lv3', '${R1}NC(CO)CO + $FM{H-1 O-1} - $FM{C1 H4 O1}', 'NL[R2,H2O]_lv3'),
            ('NL[R1,H2]_lv3', '${R1}NC(CO)CO + $FM{H-1} - $FM{C1 H4 O1}', 'NL[R2,H2]_lv3'),
            ('NL[R1]_lv3', '${R1}NC(CO)CO + $FM{H-1} - $FM{C1 H2 O1}', 'NL[R2]_lv3'),
            ('NL[H2O,FAMIDE(R2)]_lv3', 'NC(CO)C(${R2})O + $FM{H-3 O-1} + $FM{H-3 N-1}', 'NL[H2O,FAMIDE(R1)]_lv3'),
        ):
            setv(n, get(n,key), 'expression', expression, reason, CER_SOURCE,
                 'independently assembled Cer substructure/formula; transfer of existing negative Cer paths, not direct native ganglioside MS2 verification')
            if new_key:
                rename(n,key,new_key,reason,CER_SOURCE)
        # Rename from the higher water loss first to avoid an intermediate key
        # collision. Both old exact target masses are retained.
        rename(n, 'Neu5Ac-H2O-H', 'Neu5Ac-2H2O-H',
            'C11H14NO7- is Neu5Ac minus two waters and H, not one water', GAN_SOURCE)
        rename(n, 'Neu5Ac-H', 'Neu5Ac-H2O-H',
            'C11H16NO8- is dehydrated Neu5Ac (B1, 290.08814), not intact Neu5Ac', GAN_SOURCE)
        # Canonical free Neu5Ac is C11H19NO9. Keep the established 292/274
        # glycosidic oxonium paths separately from the protonated free-acid form.
        setv(n, get(n, 'Neu5Ac+H'), 'expression', '$FM{C11 H20 N1 O9}',
            'Protonated free Neu5Ac is C11H20NO9+ (310.11326); old 308 formula has two H too few',
            'https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-RIKEN_ReSpect-PS047401',
            'free-acid reference/formula support; not direct ganglioside MS2 verification')
        ads = r.findtext('adductIonCondition').split(';')
        for key, formula, name in (
            ('NeuAc+H', 'C11 H18 N1 O8', 'Neu5Ac+H-H2O (glycosidic B1 oxonium)'),
            ('NeuAc-H2O+H', 'C11 H16 N1 O7', 'Neu5Ac+H-2H2O')):
            if any(p.get('productKey') == key for p in ions(n)):
                setv(n, get(n, key), 'name', name,
                    'Clarify glycosidic residue versus free-acid nomenclature; retain 292/274 targets',
                    GAN_SOURCE, 'name clarification, exact mass unchanged')
            else:
                p = ET.SubElement(r.find('productIonCondition'), 'productIon',
                    productKey=key, category='C0', level='2', charge='1',
                    ionFilter=';'.join(a for a in ads if a.startswith('+')), name=name)
                p.text = '$FM{' + formula + '}'
                p.tail = '\n        '
                changes.append(dict(rule_number=n, class_key=r.get('classKey'),
                    subclass_key=r.get('subclassKey'), product_key=key, field='add', before=None,
                    after=ET.tostring(p, encoding='unicode', with_tail=False),
                    reason='Missing Neu5Ac 292/274 oxonium path in this existing ganglioside rule',
                    source_url='https://doi.org/10.1021/acs.analchem.4c00077',
                    evidence_type='primary glycosphingolipid oxonium assignments + shared Neu5Ac substructure'))
        negative = ';'.join(a for a in ads if a.startswith('-'))
        assert negative
        p = ET.SubElement(r.find('productIonCondition'), 'productIon',
            productKey='Neu5Ac-H', category='C0', level='2', charge='-1',
            ionFilter=negative, name='Neu5Ac C1 anion (308.09870)')
        p.text = '$FM{C11 H18 N1 O9}'
        p.tail = '\n        '
        changes.append(dict(rule_number=n, class_key=r.get('classKey'),
            subclass_key=r.get('subclassKey'), product_key='Neu5Ac-H', field='add',
            before=None, after=ET.tostring(p, encoding='unicode', with_tail=False),
            reason='Missing intact Neu5Ac C1 anion; separate from dehydrated 290 B1 ion',
            source_url=GAN_SOURCE, evidence_type='experimental C1/B1 MS2 assignments; shared Neu5Ac substructure'))

    # The GD1b base was an exact copy of GD1a, although their sialic-acid
    # connectivity differs. Pinned official structures confirm all other
    # ganglioside graphs. Preserve formula, chains and adducts while correcting
    # this one template and every expression containing the full old template.
    topology=json.loads((F/'ganglioside_topology_review.json').read_text())
    mismatches=[r for r in topology if not r['graph_matches_reference']]
    assert [r['rule_number'] for r in mismatches]==[56]
    reviewed=mismatches[0]
    assert reviewed['formula_unchanged']
    r=rules[55];old=r.findtext('baseStructure');new=reviewed['after']
    assert old==reviewed['before']
    reason='GD1b requires connected alpha2-8 disialic branch; old base was identical to GD1a. Official LIPID MAPS graph, unchanged formula'
    setv(56,r.find('baseStructure'),'baseStructure',new,reason,reviewed['source_url'],'official reference graph; stereochemistry omitted consistently with the library')
    for p in ions(56):
        if old in (p.text or ''):
            setv(56,p,'expression',p.text.replace(old,new),reason,reviewed['source_url'],'same formula and mass; corrected full-core glycan connectivity')

    # PC demethylated lyso ions: [M+A]- first loses CH3A. Under -CH3 this
    # already worked; under formate/acetate the old expressions added the whole
    # precursor adduct to the fragment. Carboxylated PC also has a real -H path,
    # which remains intact and gets separate demethylated siblings.
    for n in range(85, 91):
        for p in list(ions(n)):
            if p.get('charge') != '-1' or '$AI' not in (p.text or ''):
                continue
            if n != 90:
                setv(n, p, 'expression', p.text.replace('$AI', '$FM{C-1 H-3}'),
                    'Demethylated lyso-PC ion after methyl-adduct loss; precursor adduct is not retained',
                    PC_SOURCE, 'primary adduct mechanism + experimental MS2 demethylated lyso-PC assignments')
                setv(n, p, 'name', p.get('productKey') + ' from [M-CH3]-',
                    'Document the actual intermediate explicitly', PC_SOURCE, 'name clarification')
            else:
                sibling = copy.deepcopy(p)
                sibling.set('productKey', p.get('productKey') + '__demethylated')
                sibling.set('ionFilter', '+CH3COO;+HCOO;-CH3')
                sibling.set('name', p.get('productKey') + ' from [M-CH3]-')
                sibling.text = p.text.replace('$AI', '$FM{C-1 H-3}')
                p.set('ionFilter', '-H')
                changes.append(dict(rule_number=n, class_key='PC', subclass_key=rules[n-1].get('subclassKey'),
                    product_key=p.get('productKey'), field='ionFilter', before=None, after='-H',
                    reason='Retain carboxylated PC deprotonated lyso path; separate demethylated precursor paths',
                    source_url=PC_SOURCE, evidence_type='adduct/fragment chemistry'))
                p.getparent().append(sibling)
                changes.append(dict(rule_number=n, class_key='PC', subclass_key=rules[n-1].get('subclassKey'),
                    product_key=sibling.get('productKey'), field='add', before=None,
                    after=ET.tostring(sibling, encoding='unicode', with_tail=False),
                    reason='Separate demethylated lyso path for formate/acetate/-CH3; preserve -H path',
                    source_url=PC_SOURCE, evidence_type='conserved phosphocholine fragmentation'))
        if n == 90:
            for child in ions(n):
                parent = child.get('parentKey')
                if parent and any(q.get('productKey') == parent + '__demethylated' for q in ions(n)):
                    allowed = set((child.get('ionFilter') or '').split(';'))
                    if allowed and allowed <= {'+CH3COO', '+HCOO', '-CH3'}:
                        setv(n, child, 'parentKey', parent + '__demethylated',
                            'Wire the adduct-specific child to the corresponding demethylated lyso parent',
                            PC_SOURCE, 'parent/adduct consistency')

    # Negative deacylated SM retaining the headgroup also demethylates. The
    # other M-CH named losses require a separate mechanism review and are not
    # conflated with these empirically annotated Sph-C-H fragments.
    for n in (42, 43, 45, 46):
        p = get(n, 'M-FA__variant_1')
        assert '$AI' in p.text
        setv(n, p, 'expression', p.text.replace('$AI', '$FM{C-1 H-3}'),
            'Demethylated deacyl-SM anion (Sph-C-H), rather than acetate-retaining lyso-SM',
            CER_SOURCE, 'experimental SM d18:1/16:0 acetate MS2, Supplementary Fig S3')
    # The original M-CH expressions are correct specifically with formate:
    # AI(formate)-C6H13NO2 = -C5H12N. Write that net loss explicitly so the
    # existing ceramide-phosphate product also has the correct mass under
    # acetate/-CH3. The primary experimental description is MS3; retain the
    # library's existing levels and do not claim universal MS2 observability.
    for n in (42,43,44,45,46,74,75):
        for key,old,new in (
            ('M-CH',' + $AI - $FM{C6 H13 N1 O2}',' + $FM{C-5 H-12 N-1}'),
            ('M-CH-H2O',' + $AI - $FM{C6 H15 N1 O3}',' + $FM{C-5 H-14 N-1 O-1}')):
            p = get(n,key)
            assert old in p.text
            setv(n,p,'expression',p.text.replace(old,new),
                'Preserve formate-path ceramide-phosphate(-water) anion formula; remove precursor-adduct-dependent mass shift',
                'https://patents.google.com/patent/JP2006226730A/en',
                'primary SM MS3 assignments 616/598; existing-level formula correction, not direct MS2 validation')

    glycan_source = 'https://doi.org/10.1038/s41467-024-53032-8'
    for n in range(48,64):
        r = rules[n-1]
        positive = ';'.join(a for a in r.findtext('adductIonCondition').split(';') if a.startswith('+'))
        add(n, 'Neu5Ac-Hex+H', 'C17 H28 N1 O13', 1, positive,
            'Neu5Ac-Hex glycosidic B ion (454.15552)',
            'Missing connected Neu5Ac-Hex glycan product; observed 454.15/454.16 in native ganglioside MS2',
            glycan_source, 'experimental GT1/GQ1 glycan fragment + conserved connected substructure')
        if r.get('classKey') not in {'GM3','GD3','GT3'}:
            add(n, 'Neu5Ac-Hex-HexNAc+H', 'C25 H41 N2 O18', 1, positive,
                'Neu5Ac-Hex-HexNAc glycosidic B ion (657.23489)',
                'Missing connected three-sugar product; native ganglioside MS2 assigns m/z 657',
                glycan_source, 'experimental ganglioside glycan fragment + connected HexNAc-containing substructure')
    # Two sialic acids in GD1a are on separate branches. Their contiguous
    # disialic B ion is characteristic of GD1b and must not be copied to GD1a.
    archived = []
    for key in ('NeuAc2+H','NeuAc2-H2O+H'):
        p = get(55,key)
        assert not any(q.get('parentKey') == key for q in ions(55))
        before = ET.tostring(p,encoding='unicode',with_tail=False)
        archived.append(dict(rule_number=55, product_key=key, xml=before))
        changes.append(dict(rule_number=55,class_key='GD1a',subclass_key=rules[54].get('subclassKey'),
            product_key=key,field='archive',before=before,after=None,
            reason='GD1a has separated sialic-acid branches; published CID comparison observes the connected disialic ion only for GD1b',
            source_url=glycan_source,evidence_type='direct GD1a/GD1b experimental structural contrast'))
        p.getparent().remove(p)

    # Di/trihexosylceramides contain ordinary hexoses: the C1/C2 glycan
    # products are absent although these products exist in the monohex rules.
    # The 179 ion has a direct 8-ppm match in the new native LacCer MS2 data.
    for n in (78,79,80,81):
        negative = ';'.join(a for a in rules[n-1].findtext('adductIonCondition').split(';') if a.startswith('-') or a in {'+CH3COO','+HCOO'})
        add(n, 'Hexose-H', 'C6 H11 O6', -1, negative, 'Hexose C1 anion (179.05611)',
            'Missing isolated hexose anion in existing di/trihexosylceramides',
            'https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-Antwerp_Univ-METOX_N102126_9C9C',
            'native LacCer experimental MS2 179.0549927; conserved hexose substructure for other rules')
        add(n, 'Hex2-H', 'C12 H21 O11', -1, negative, 'Dihexose C2 anion (341.10894)',
            'Missing connected dihexose C2 anion; both rule structures have a contiguous Hex-Hex unit',
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC3617242/',
            'experimental released glycan C2 assignment; transferred to connected native GSL substructure, not direct native MS2 validation')
    for n in (80,81):
        setv(n,rules[n-1],'subclassName','Trihexosylceramides_Hex3Cer' if n==80 else 'Trihexosylceramides_Hex3Cer_t',
            'Base structure contains three hexoses and no sugar HexNAc; correct the display name while preserving subclass key',
            'https://apps.lifs-tools.org/goslin/documentation','structure/name consistency')

    # Preserve unchanged blocks byte-for-byte. No class, precursor, evidence
    # condition or chain/modification declarations are modified in this pass.
    touched = {x['rule_number'] for x in changes}
    output = raw
    for n, m in reversed(list(enumerate(blocks, 1))):
        if n in touched:
            new = ET.tostring(rules[n-1], encoding='unicode', with_tail=False)
            new = re.sub(r' xmlns:xsi="[^"]*"', '', new, count=1)
            output = output[:m.start()] + new + output[m.end():]
    path = F / 'libraryadd.fragments.xml'
    path.write_text(output)
    before = ET.fromstring(source.read_bytes()).findall('lipidIonCondition')
    after = ET.fromstring(path.read_bytes()).findall('lipidIonCondition')
    assert len(before) == len(after) == 533
    for b, a in zip(before, after):
        assert {k:v for k,v in b.attrib.items() if k != 'subclassName'} == {k:v for k,v in a.attrib.items() if k != 'subclassName'}
        for tag in ('evidenceCondition', 'adductIonCondition', 'substituentCondition'):
            assert [ET.tostring(x, with_tail=False) for x in b.findall(tag)] == [ET.tostring(x, with_tail=False) for x in a.findall(tag)], tag
        if a.get('classKey')!='GD1b':
            assert b.findtext('baseStructure')==a.findtext('baseStructure')
    baseline = json.loads((F / 'baseline_manifest.json').read_text())
    expected_runtime=dict(baseline['runtime_sha256'])
    runtime_patch=F/'runtime_patch_manifest.json'
    if runtime_patch.exists():
        patch=json.loads(runtime_patch.read_text())
        assert patch['before_sha256']==expected_runtime['ms2_match.py']
        expected_runtime['ms2_match.py']=patch['after_sha256']
    actual_runtime={p.name:digest(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}
    assert expected_runtime==actual_runtime
    summary = dict(source_sha256=BASELINE, staged_sha256=digest(path), modified_rules=len(touched),
        modifications=len(changes), added_fragments=sum(x['field']=='add' for x in changes),
        fields=dict(Counter(x['field'] for x in changes)), runtime_unchanged=baseline['runtime_sha256']==actual_runtime,
        scoring_formulas_unchanged=True,cache_identity_patch=runtime_patch.exists(),
        evidence_conditions_unchanged=True, precursor_adducts_unchanged=True,
        distinct_expression_definitions_modified=len({(x['rule_number'],x['product_key']) for x in changes if x['field']=='expression'}),
        base_templates_corrected=1,base_template_formula_preserved=True)
    (F/'repair_log.json').write_text(json.dumps(changes, ensure_ascii=False, indent=2))
    (F/'archived_fragments.json').write_text(json.dumps(archived,ensure_ascii=False,indent=2))
    (F/'repair_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
