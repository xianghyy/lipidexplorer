#!/usr/bin/env python3
"""Repair identity and acylium bookkeeping, with an explicit per-definition log."""
import hashlib
import json
import re
import sys
from copy import deepcopy
from pathlib import Path
from lxml import etree as E
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as R

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'scripts')]
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection
from LipidExplorer.formula import parse_formula
from audit_library_coverage import representative, tokens, write_csv

F = ROOT / 'LipidExplorer/docs/validation/library_path_closure_20261002'
BASE = '8dcb999a5667438aa35ebcd841e3cb5edc30a57eb641fb6b0110c4b0dfced1b9'
BR = 'https://pubchem.ncbi.nlm.nih.gov/compound/5281327'
ACYL = 'https://github.com/calico/CalicoLipidLibrary/tree/b91b2a57b82be347d421ae1756f67ba0df061fa1'
OLD_BR = '${R1}OCC1OC(OC2CCC3(C)C(CCC4C5CCC(C(C)=CC(C)C(C)C)C5(C)CCC34)C2)C(O)C(O)C1O'
NEW_BR = '${R1}OCC1OC(OC2CCC3(C)C4CCC5(C)C(CCC5C4CC=C3C2)C(C)C=CC(C)C(C)C)C(O)C(O)C1O'


def acid_from_acyl(s):
    """Draw the corresponding free acid by attaching OH to the acyl carbon."""
    m = Chem.MolFromSmiles(s.replace('D', '[2H]'))
    assert m is not None
    carbons = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 6
        and a.GetTotalNumHs() == 1 and any(b.GetBondType() == Chem.BondType.DOUBLE
            and b.GetOtherAtom(a).GetAtomicNum() == 8 for b in a.GetBonds())]
    assert len(carbons) == 1, s
    rw = Chem.RWMol(m)
    oi = rw.AddAtom(Chem.Atom(8))
    rw.AddBond(carbons[0], oi, Chem.BondType.SINGLE)
    acid = rw.GetMol()
    Chem.SanitizeMol(acid)
    return acid


def glycoside_aglycone(m):
    sugar = set()
    for ring in m.GetRingInfo().AtomRings():
        if len(ring)==6 and sum(m.GetAtomWithIdx(i).GetAtomicNum()==8 for i in ring)==1:
            sugar.update(ring)
    cuts=[]
    for atom in m.GetAtoms():
        if atom.GetAtomicNum()!=8 or atom.GetDegree()!=2 or atom.GetIdx() in sugar:
            continue
        ns=list(atom.GetNeighbors())
        ins=[x for x in ns if x.GetIdx() in sugar]
        outs=[x for x in ns if x.GetIdx() not in sugar and x.IsInRing()]
        if len(ins)==len(outs)==1:
            cuts.append((atom.GetIdx(),ins[0].GetIdx()))
    assert len(cuts)==1
    rw=Chem.RWMol(m)
    rw.RemoveBond(*cuts[0])
    cut=rw.GetMol()
    Chem.SanitizeMol(cut)
    return next(x for x in Chem.GetMolFrags(cut,asMols=True)
                if len(x.GetRingInfo().AtomRings())==4)


def main():
    backup = F / 'libraryadd.before.xml'
    assert hashlib.sha256(backup.read_bytes()).hexdigest() == BASE
    raw = backup.read_text()
    blocks = list(re.finditer(r'<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>', raw, re.S))
    rules = [E.fromstring(b.group()) for b in blocks]
    db = load_database_condition(str(backup))
    changes, excluded = [], []
    # Do not apply the same edit to ether/alkyl variables. Every edited bare
    # variable must have the acyl carbonyl with its standalone capping H.
    for n, rule in enumerate(rules, 1):
        products = rule.find('productIonCondition')
        bare = [p for p in products if p.get('charge') == '1'
                and re.fullmatch(r'\$\{R\d+\}', (p.text or '').strip())]
        if not bare:
            continue
        loaded = db.lipid_ion_conditions[n-1]
        prep = _get_rule_prep(db, loaded)
        choice = representative(loaded, prep, 0)
        ak = next(iter(sorted(tokens(rule.findtext('adductIonCondition')))))
        ai = db.adduct_ions[ak]
        c = _candidate_from_selection(rule=loaded, prep=prep, selected=choice, adduct=ai,
              adduct_mass=parse_formula(ai.formula).exact_mass(), include_formula=True)
        assert c is not None
        for p in bare:
            site = p.text[2:-1]
            try:
                acid = acid_from_acyl(c.variables_smiles[site])
            except AssertionError:
                excluded.append(dict(rule_number=n, product_key=p.get('productKey'), site=site,
                    reason='Not a standalone acyl aldehyde; no automatic acylium repair.'))
                continue
            old = p.text
            p.text = old + ' + $FM{H-1}'
            changes.append(dict(rule_number=n, class_key=rule.get('classKey'),
                product_key=p.get('productKey'), field='expression', before=old, after=p.text,
                source_url=ACYL, evidence='Existing +1 acyl fragment: a neutral standalone aldehyde has one more H than RCO+. Independent free-acid reconstruction gives acid + H - H2O.',
                limitation='Repairs elemental identity of an existing product; does not establish its experimental abundance for every class/adduct. Legacy product key retained.',
                representative_chain=c.variables_sub_key[site], independent_acid_formula=R.CalcMolFormula(acid),
                independent_acylium_mass=R.CalcExactMolWt(acid) + parse_formula('H1').exact_mass()
                    - parse_formula('H2 O1').exact_mass() - .000548579909065))

    rule = rules[337]
    assert rule.findtext('baseStructure') == OLD_BR
    # The frozen official brassicasterol record verifies the aglycone formula.
    pc = json.loads((F / 'references/brassicasterol_pubchem.json').read_text())['PropertyTable']['Properties'][0]
    assert pc['MolecularFormula'] == 'C28H46O'
    for e in [rule.find('baseStructure')] + list(rule.find('productIonCondition')):
        if OLD_BR in (e.text or ''):
            old = e.text
            e.text = old.replace(OLD_BR, NEW_BR)
            changes.append(dict(rule_number=338, class_key='ASG(Br)',
                product_key=e.get('productKey') or 'baseStructure', field='structure', before=old, after=e.text,
                source_url=BR, evidence='Brassicasterol is C28H46O with Delta5/22 double bonds. Independent aglycone + glucose + FA minus 2 H2O requires C50H86O7 for 16:0; old template gives C49H86O7. The old side chain omits a carbon and the ring double bond is missing.',
                limitation='Corrects precursor and all expressions embedding this scaffold; no stereochemical or sodium-MS2 validation is implied.'))

    def scaffold(n, before, after, url, reason, limitation):
        a = rules[n-1]
        assert a.findtext('baseStructure') == before
        for e in [a.find('baseStructure')] + list(a.find('productIonCondition')):
            if before in (e.text or ''):
                old = e.text
                e.text = old.replace(before, after)
                changes.append(dict(rule_number=n, class_key=a.get('classKey'),
                    product_key=e.get('productKey') or 'baseStructure', field='structure',
                    before=old, after=e.text, source_url=url, evidence=reason, limitation=limitation))

    # Compare the aglycone after cutting the glycosidic bond to a frozen
    # official free-sterol graph, not merely its elemental formula. Earlier
    # glycoside templates place the sterol oxygen on the wrong ring carbon;
    # zymosterol glycosides also have the wrong double-bond positions.
    parent_map={'Ch':(207,'Cholesterol'),'Zy':(208,'Zymosterol'),
        'St':(209,'Stigmasterol'),'Si':(210,'Sitosterol'),
        'Cm':(215,'Campesterol'),'Br':(271,None)}
    for n,a in enumerate(rules,1):
        cls=a.get('classKey','')
        if not cls.startswith(('SG(','ASG(')):
            continue
        tag=cls.split('(')[1].rstrip(')')
        pn, name=parent_map[tag]
        record=json.loads((F/'references'/('parent_'+name+'.json' if name else 'brassicasterol_pubchem.json')).read_text())['PropertyTable']['Properties'][0]
        official=Chem.MolFromSmiles(record['ConnectivitySMILES'])
        parent=Chem.MolFromSmiles(rules[pn-1].findtext('baseStructure'))
        canon=lambda m:Chem.MolToSmiles(m,isomericSmiles=False)
        assert canon(official)==canon(parent),(pn,name)
        old=a.findtext('baseStructure')
        ag=glycoside_aglycone(Chem.MolFromSmiles(old.replace('${R1}','CCCCCCCCCCCCCCCC(=O)')))
        if canon(ag)==canon(official):
            continue
        parent_smiles=rules[pn-1].findtext('baseStructure')
        assert parent_smiles.startswith('O')
        # Shift the parent's ring digits; glucose already uses ring 1.
        parent_smiles=re.sub(r'[1-4]',lambda m:str(int(m.group())+1),parent_smiles[1:])
        new=('${R1}O' if cls.startswith('ASG') else 'O')+'CC1OC(O'+parent_smiles+')C(O)C(O)C1O'
        scaffold(n,old,new,'https://pmc.ncbi.nlm.nih.gov/articles/PMC3612988/',
            'Primary SG/ASG chemistry attaches glucose at sterol C3-O. Independently cutting the old glycosidic bond yields an aglycone graph different from the official PubChem parent; rebuild using the independently verified parent graph and glucose. This includes double-bond placement for zymosterol.',
            'Connectivity repair; stereochemistry remains unspecified as in the existing library. Does not establish sodium fragments or experimental regioselectivity.')

    # dFA1 residues have n-3 carbons. Ceramide needs all three backbone
    # carbons C1/C2/C3 and the C3 hydroxyl, not the old two-carbon scaffold.
    for n in [233,301]:
        old = rules[n-1].findtext('baseStructure')
        assert 'OCC(${R1})N${R2}' in old
        new = old.replace('OCC(${R1})N${R2}', 'OCC(C(O)${R1})N${R2}')
        scaffold(n, old, new, 'https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',
            'Independent ceramide plus mannose/inositol/phosphate condensation: the old scaffold has only two LCB carbons despite an n-3 dFA1 residue; it is missing CH2O. Restore C3-OH and the labelled LCB carbon count.',
            'Does not experimentally establish doubly charged chain fragments. The separate chain-option repair below restores common yeast phytosphingoid/alpha-hydroxy coverage.')

    # Same classes, with existing d/t LCB and normal/alpha-hydroxy FA entries.
    # Preserve old options and chain limits. No ordinary-lipid evidence gates.
    sd = E.fromstring(re.search(r'<substituentDefinition\b[^>]*>.*?</substituentDefinition>',raw,re.S).group())
    groups = {g.get('sgKey'): g for g in sd}
    shared_repairs=[]
    for group,keys,broken,correct in [
            ('dFA1',['d22:2','d23:2','d24:2'],'rightStructure','leftStructure'),
            ('dFA_unsat',['d22:2','d23:2','d24:2'],'rightStructure','leftStructure'),
            ('m-FA',['m20:2','m21:2','m22:2'],'leftStructure','rightStructure')]:
        for key in keys:
            s=next(s for s in groups[group] if s.get('subKey')==key)
            old=s.findtext(broken); good=s.findtext(correct)
            assert re.fullmatch(r'[C=]+',good),good
            new=good[::-1]
            mol=Chem.MolFromSmiles(new)
            nc,nu=map(int,re.search(r'(\d+):(\d+)',key).groups())
            assert sum(a.GetAtomicNum()==6 for a in mol.GetAtoms())==nc-3
            assert sum(b.GetBondType()==Chem.BondType.DOUBLE for b in mol.GetBonds())==nu
            s.find(broken).text=new
            affected=[n for n,a in enumerate(rules,1) for st in a.findall('substituentCondition/substituentTarget')
                if st.get('baseKey')==group and st.get('direction')==('r' if broken=='rightStructure' else 'l')]
            row=dict(rule_number=None,class_key=None,product_key=group+'/'+key+'/'+broken,
                field='substituent_structure',before=old,after=new,affected_rule_numbers=affected,
                source_url='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',
                evidence='These sphingoid tail groups use n-3 carbons because the scaffold supplies C1/C2/C3. Independently count carbon atoms and C=C bonds from the labelled n:u; repair the invalid direction by reversing its valid linear counterpart.',
                limitation='Repairs chain length, unsaturation count and agreement of the two directions. Does not establish double-bond position or stereochemistry experimentally.')
            changes.append(row);shared_repairs.append(row)
    additions = [('IPC_LCB_dt','dFA',['dFA1','t-FA']),('IPC_FA_h','FA',['FA2','h-FA'])]
    for key, typ, originals in additions:
        g=E.SubElement(sd,'substituentGroup',sgKey=key,type=typ)
        seen=set()
        for original in originals:
            for s in groups[original]:
                assert s.get('subKey') not in seen
                seen.add(s.get('subKey'));g.append(deepcopy(s))
    for n in [83,233,301]:
        for st in rules[n-1].find('substituentCondition').findall('substituentTarget'):
            old=E.tostring(st,encoding='unicode',with_tail=False)
            st.set('baseKey','IPC_LCB_dt' if st.get('siteKey')=='R1' else 'IPC_FA_h')
            if st.get('siteKey')=='R1' and n in [233,301]:st.set('direction','l')
            changes.append(dict(rule_number=n,class_key=rules[n-1].get('classKey'),
                product_key=st.get('siteKey'),field='substituent_target',before=old,
                after=E.tostring(st,encoding='unicode',with_tail=False),
                source_url='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',
                evidence='Native yeast IPC/MIPC/MIP2C include phytosphingosine t18:0 and alpha-hydroxy h26:0. Union existing dFA1/t-FA and FA2/h-FA entries; preserve old options. MIPC/MIP2C tail is on the right of C3, so use leftStructure to place the Delta4 double bond/C4 OH correctly.',
                limitation='Existing classes and carbon/unsaturation limits retained. Covers d/t bases and normal/mono-alpha-hydroxy acyls, not every other hydroxylation type.'))

    # These existing named LCB ions also omitted two carbons and, in the
    # negative expression, omitted nitrogen altogether. Draw the free LCB.
    for n, site, key, delta in [(233,'R1','SPH(R1)+H','H1'),
            (233,'R1','SPH(R1)+H-H2O','H-1 O-1'), (233,'R1','SPH(R1)-H','H-1'),
            (301,'R1','SPH(R1)-H','H-1'), (307,'R2','SPH(R2)-H','H-1'),
            (301,'R1','SPH(R1)+H-H2O','H-1 O-1')]:
        p = next(p for p in rules[n-1].find('productIonCondition') if p.get('productKey')==key)
        old = p.text
        p.text = 'NC(CO)C(O)${' + site + '} + $FM{' + delta + '}'
        changes.append(dict(rule_number=n, class_key=rules[n-1].get('classKey'), product_key=key,
            field='expression', before=old, after=p.text,
            source_url='https://www.lipidmaps.org/databases/lmsd/LMSP01010001',
            evidence='Named sphingoid-base product reconstructed from the actual n-3 LCB residue plus NC(CO)C(O). Old negative expression contained no N and had n-2 carbons; old MIPC positive expressions were two H light.',
            limitation='Formula/label repair to an existing path; experimental presence/abundance still requires class and adduct specific data.'))

    p=next(p for p in rules[232].find('productIonCondition') if p.get('productKey')=='MIPC-head-H')
    old=p.text;p.text='$FM{C12 H22 O14 P1}'
    changes.append(dict(rule_number=233,class_key='MIPC',product_key=p.get('productKey'),
        field='head_formula',before=old,after=p.text,
        source_url='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',
        evidence='Mannosyl-inositol phosphate is C12H23O14P neutral, so its deprotonated head is C12H22O14P-, m/z 421.075266. Original Orbitrap MS2 observed 421.0741; the old expression was one H heavy.',
        limitation='Single head ion establishes class/head evidence, not chain identity.'))
    for key,loss in [('CerP-H','H1'),('CerP-H2O-H','H3 O1')]:
        ps=rules[232].find('productIonCondition')
        p=E.SubElement(ps,'productIon',productKey=key,category='C2',level='2',charge='-1',ionFilter='-H')
        p.text='NC(COP(O)(O)=O)C(O)${R1} + ${R2} + $FM{H-2} - $FM{'+loss+'}'
        changes.append(dict(rule_number=233,class_key='MIPC',product_key=key,field='add',before=None,
            after=E.tostring(p,encoding='unicode',with_tail=False),
            source_url='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',
            evidence='Native MIPC t18:0/h26:0 directly yields CerP- and dehydrated CerP- in QqTOF MS2 and Orbitrap MS2: 790.6294/772.6194 in Fig 4B. Free LCB phosphate plus acyl aldehyde minus H2 forms neutral CerP, then subtract H or H3O.',
            limitation='Direct MS2 support; both chains retained, so C2 provides chain sum only. MS3-only LCB/FA ions are not added.'))
    for key,fm in [('MIP-H2O-H','C12 H20 O13 P1'),('IP-H','C6 H12 O9 P1'),
                   ('IP-H2O-H','C6 H10 O8 P1'),('IP-2H2O-H','C6 H8 O7 P1')]:
        ps=rules[232].find('productIonCondition')
        p=E.SubElement(ps,'productIon',productKey=key,category='C0',level='2',charge='-1',ionFilter='-H')
        p.text='$FM{'+fm+'}'
        changes.append(dict(rule_number=233,class_key='MIPC',product_key=key,field='add',before=None,
            after=E.tostring(p,encoding='unicode',with_tail=False),
            source_url='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',
            evidence='Original native MIPC direct QqTOF MS2 Fig4A shows MIP-H2O, IP, IP-H2O and IP-2H2O; Fig4B reports 403.0643 for dehydrated MIP. Formula derived from independently condensed neutral head, then deprotonation/dehydration.',
            limitation='Head evidence only; no independent chain, sn, double-bond or hydroxyl-location assignment.'))
    ps=rules[82].find('productIonCondition')
    p=E.SubElement(ps,'productIon',productKey='M-H-Inositol-H2O',category='C2',level='2',charge='-1',ionFilter='-H')
    p.text=rules[82].findtext('baseStructure')+' + $AI - $FM{C6 H12 O6}'
    changes.append(dict(rule_number=83,class_key='IPC',product_key=p.get('productKey'),field='add',before=None,
        after=E.tostring(p,encoding='unicode',with_tail=False),
        source_url='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',
        evidence='Native IPC t18:0/h26:0 directly yields dehydrated CerP in QqTOF and Orbitrap MS2 (Fig2), observed 772.6205. Independent IPC minus inositol C6H12O6 gives the deprotonated dehydrated CerP.',
        limitation='Both chains retained, chain sum only. Does not import MS3 chain-specific products.'))

    # The +O classes are composition models, with no oxidation-location
    # evidence. Use a terminal hydroxy representative of the existing LCB
    # tail rather than adding an extra backbone carbon. The terminal OH is
    # never claimed as an experimentally assigned site in this validation.
    for n in [332,333,334]:
        old = rules[n-1].findtext('baseStructure')
        assert 'C(O)C(O)${R2}' in old
        new = old.replace('C(O)C(O)${R2}', 'C(O)${R2}O')
        scaffold(n, old, new, 'https://www.lipidmaps.org/databases/lmsd/LMSP03010101',
            'One additional oxygen does not add carbon or H2. With 16:0/d18:1, SM+O must be C39H79N2O7P (also the formula of the official oxygenated SM example); the old template gives C40H81N2O7P. Independent parent composition plus O is used for SM/CerPE/IPC.',
            'Only mono-oxygenated composition with H unchanged is modeled. Terminal LCB OH is a representative bookkeeping structure, not an assigned oxidation position/type. Does not validate keto, hydroperoxide, chain-truncation, or oxidation-localizing fragments.')

    # Explicit same-adduct experimental text in Li 2017 supports Na NL103.
    # Its elemental assignment is reconstructed as NMe3 + CO2; no Na peak
    # list or intensities are available. This is qualitative evidence only.
    rule = rules[297]
    ps = rule.find('productIonCondition')
    key = 'NL[103]_Na'
    assert not any(p.get('productKey') == key for p in ps)
    p = E.SubElement(ps, 'productIon', productKey=key, category='C2', level='2', charge='1', ionFilter='+Na')
    p.text = rule.findtext('baseStructure') + ' + $FM{Na1} - $FM{C4 H9 N1 O2}'
    p.tail = '\n        '
    changes.append(dict(rule_number=298, class_key='DGTA', product_key=key, field='add',
        before=None, after=E.tostring(p, encoding='unicode', with_tail=False),
        source_url='https://doi.org/10.1002/rcm.7818',
        evidence='Original Results explicitly report [M+Na-103]+ for DGTA; Supplementary Fig S1(b) identifies native Na DGTA 16:0/18:1. Elemental loss NMe3+CO2=C4H9NO2 independently reconstructed; existing Li expression agrees.',
        limitation='Qualitative same-adduct experimental evidence, inferred elemental composition. No Na numerical MS2 validation; retains chain sum and does not independently resolve the two chains. Not transferred to LDGTA.'))
    modified = sorted({r['rule_number'] for r in changes if r['rule_number'] is not None})
    for n in reversed(modified):
        b = blocks[n-1]
        raw = raw[:b.start()] + E.tostring(rules[n-1], encoding='unicode') + raw[b.end():]
    b=re.search(r'<substituentDefinition\b[^>]*>.*?</substituentDefinition>',raw,re.S)
    raw=raw[:b.start()]+E.tostring(sd,encoding='unicode')+raw[b.end():]
    out = F / 'libraryadd.closure.xml'
    out.write_text(raw)
    assert len(E.parse(str(out)).getroot().findall('lipidIonCondition')) == 533
    (F / 'changes.json').write_text(json.dumps(changes, ensure_ascii=False, indent=2))
    write_csv(F / 'changes.csv', changes)
    (F / 'excluded_bare_variables.json').write_text(json.dumps(excluded, indent=2))
    summary = dict(before_sha256=BASE, after_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),
        modified_rules=modified, modified_rule_count=len(modified),
        shared_substituent_structure_repairs=len(shared_repairs),
        shared_definition_affected_rules=sorted({n for r in shared_repairs for n in r['affected_rule_numbers']}),
        all_affected_rule_count=len(set(modified)|{n for r in shared_repairs for n in r['affected_rule_numbers']}),
        acylium_expression_repairs=sum(r['field']=='expression' and 'independent_acylium_mass' in r for r in changes),
        lcb_expression_repairs=sum(r['field']=='expression' and 'independent_acylium_mass' not in r for r in changes),
        head_formula_repairs=sum(r['field']=='head_formula' for r in changes),
        substituent_target_repairs=sum(r['field']=='substituent_target' for r in changes),
        new_substituent_groups={k:len(next(g for g in sd if g.get('sgKey')==k)) for k,_,_ in additions},
        structure_repairs=sum(r['field']=='structure' for r in changes),
        added_fragments=sum(r['field']=='add' for r in changes), excluded_bare_variables=excluded)
    (F / 'build_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
