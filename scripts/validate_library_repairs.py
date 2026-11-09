#!/usr/bin/env python3
"""Independent structure/formula checks and engine-target regression evidence."""
from __future__ import annotations
import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path
from lxml import etree as ET
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from audit_library_coverage import representative, Observer
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection, build_rule_mz_ranges
from LipidExplorer.formula import parse_formula, Formula, ion_mz_from_neutral_mass
from LipidExplorer.smiles_formula import smiles_to_formula
from LipidExplorer.ms2_match import score_rule_by_ms2

RDLogger.DisableLog('rdApp.*')


def bind(text, variables):
    return re.sub(r'\$\{(R\d+)\}', lambda m: variables[m.group(1)], text)


def rdkit_mass(smiles):
    mol = Chem.MolFromSmiles(smiles.replace('D', '[2H]'))
    if mol is None:
        raise ValueError('RDKit rejected SMILES')
    # RDKit includes the intrinsic ion's electron mass; engine neutral_mass is
    # the sum of atom masses before applying an explicit adduct/charge.
    mass = rdMolDescriptors.CalcExactMolWt(mol) + Chem.GetFormalCharge(mol)*0.000548579909065
    return mass, rdMolDescriptors.CalcMolFormula(mol, separateIsotopes=True), mol


def expression_atoms(expression, variables, adduct):
    """Simple additive expressions only; reject unsupported syntax explicitly."""
    parts = re.split(r'\s+([+-])\s+', bind(expression.strip(), variables))
    atoms = Counter(); sign = 1
    for part in parts:
        if part in ('+', '-'):
            sign = 1 if part == '+' else -1
            continue
        part = part.strip()
        if part == '$AI':
            f = parse_formula(adduct.formula)
        elif re.fullmatch(r'\$FM\{[^}]+\}', part):
            f = parse_formula(part[4:-1])
        elif '$' not in part and part:
            f = smiles_to_formula(part)
        else:
            raise ValueError('Unsupported expression term')
        for el, n in f.atoms.items():
            atoms[el] += sign*n
    return dict(atoms)


def validate(library, output, repair_log=None):
    db = load_database_condition(str(library)); build_rule_mz_ranges(db)
    root = ET.parse(str(library)).getroot()
    groups = {g.get('sgKey'): g for g in root.findall('./substituentDefinition/substituentGroup')}
    checks, structures, negative, unsupported = [], [], [], []

    def check(name, actual, expected, tol=0):
        passed = abs(actual-expected) <= tol if isinstance(actual, (float, int)) and isinstance(expected, (float, int)) else actual == expected
        checks.append(dict(name=name, passed=passed, actual=actual, expected=expected, tolerance=tol))

    # All helper members, both directions, checked as independently assembled
    # hydroxy fatty acids. No library expression determines the expected formula.
    for key in ('beta-h-FA', 'omega-h-FA', 'beta-hFA-tail'):
        g = groups[key]
        for member in g:
            subkey = member.get('subKey'); c, u = map(int, re.search(r'(\d+):(\d+)', subkey).groups())
            for direction in ('left', 'right'):
                s = member.findtext(direction+'Structure')
                if key == 'beta-hFA-tail':
                    s = 'OC(=O)CC(O)' + s if direction == 'left' else s + 'C(O)CC(=O)O'
                else:
                    s = 'O' + s if direction == 'left' else s + 'O'
                expected = Formula({'C':c, 'H':2*c-2*u, 'O':3}).exact_mass()
                try:
                    mass, formula, mol = rdkit_mass(s)
                    check(f'{key}/{subkey}/{direction}/formula', mass, expected, 2e-5)
                    # Distance is counted in C-C bonds from acyl carbonyl C:
                    # alpha=1, beta=2, omega=(C count - 1).
                    carbonyl = mol.GetSubstructMatches(Chem.MolFromSmarts('[C](=[O])-[O;H1]'))[0][0]
                    oh = [a for a in mol.GetAtoms() if a.GetSymbol() == 'O' and a.GetTotalNumHs() == 1
                          and not any(b.GetIdx() == carbonyl for b in a.GetNeighbors())]
                    positions = [len(Chem.GetShortestPath(mol, carbonyl, o.GetNeighbors()[0].GetIdx()))-1 for o in oh]
                    check(f'{key}/{subkey}/{direction}/hydroxy-position', positions, [c-1 if key == 'omega-h-FA' else 2])
                except Exception as exc:
                    checks.append(dict(name=f'{key}/{subkey}/{direction}/parse', passed=False, error=str(exc)))

    def candidate(n, chain_keys, adduct_key='+H'):
        rule = db.lipid_ion_conditions[n-1]; prep = _get_rule_prep(db, rule)
        selection = {site:next(i for i,o in enumerate(prep.options[site]) if o.sub_key == key) for site,key in chain_keys.items()}
        ai = db.adduct_ions[adduct_key]
        result = _candidate_from_selection(rule=rule, prep=prep, selected=selection, adduct=ai,
            adduct_mass=parse_formula(ai.formula).exact_mass(), include_formula=True)
        assert result is not None
        obs = Observer()
        score_rule_by_ms2(rule, (), 8., 0., ai, variables=result.variables_formula,
            variables_smiles=result.variables_smiles, variables_mass=result.variables_mass,
            variables_sub_key=result.variables_sub_key, candidate_smiles=result.smiles, evidence_observer=obs)
        return result, obs.targets

    eos, ions = candidate(526, {'R1':'d18:1','R2':'h30:0','R3':'18:2'})
    check('EOS d18:1/h30:0/18:2 independent formula', rdkit_mass(eos.smiles)[1], 'C66H125NO5')
    check('EOS known neutral mass LIPID MAPS LMSP02040001', rdkit_mass(eos.smiles)[0], 1011.95577613103, 2e-5)
    intact = next(t['theoretical_mz'] for t in ions if t['product_key']=='M+H')
    lost = next(t['theoretical_mz'] for t in ions if t['product_key']=='NL[FA3]')
    check('EOS NL[FA3] loses free linoleic acid, not ketene', intact-lost, Formula({'C':18,'H':32,'O':2}).exact_mass(), 2e-5)
    for n in (519,520,521,522,524,525,526,527):
        rule = db.lipid_ion_conditions[n-1]; prep = _get_rule_prep(db, rule)
        selected = representative(rule, prep, 0); assert selected is not None
        ai = db.adduct_ions['+H']; c = _candidate_from_selection(rule=rule,prep=prep,selected=selected,
            adduct=ai,adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
        mass, formula, mol = rdkit_mass(c.smiles)
        check(f'Rule {n} corrected base engine vs RDKit mass', c.neutral_mass, mass, 2e-5)

    for n, site in ((73,'R2'),(340,'R1'),(341,'R1')):
        prep = _get_rule_prep(db, db.lipid_ion_conditions[n-1])
        check(f'Rule {n} LCB is saturated for every option', sorted({o.double_bond_count for o in prep.options[site]}), [0])
    for n, site in ((72,'R2'),(317,'R1'),(520,'R1'),(522,'R1'),(526,'R1'),(527,'R1')):
        prep = _get_rule_prep(db, db.lipid_ion_conditions[n-1])
        check(f'Rule {n} excludes saturated LCB', all(o.double_bond_count > 0 for o in prep.options[site]), True)

    # Unequal LCB/acyl chains make an accidental site swap detectable.
    for n in (48,50,51,53,54,55,56,57,58,59,60,61,62,63,64,72,312):
        keys = {'R1':'16:0','R2':'d18:1'}
        if n == 312: keys['R3'] = '18:2'
        c, ions = candidate(n, keys)
        target = next(t['theoretical_mz'] for t in ions if t['product_key']=='SPH(R2)+H-2H2O')
        check(f'Rule {n} free d18:1 LCB twice dehydrated', target,
            ion_mz_from_neutral_mass(Formula({'C':18,'H':34,'N':1}).exact_mass(),1), 2e-5)
    for n in (199,207):
        values = []
        for adduct in ('+H','+NH4','+H-H2O'):
            c, ions = candidate(n, {}, adduct)
            values.append(next(t['theoretical_mz'] for t in ions if t['product_key']=='M+H-H2O'))
        check(f'Rule {n} dehydrated FC mass independent of precursor adduct', max(values)-min(values),0.,1e-8)
    c, ions = candidate(207, {})
    check('FC known dehydrated ion m/z', next(t['theoretical_mz'] for t in ions if t['product_key']=='M+H-H2O'), 369.351577744, 2e-5)
    check('Vitamin D impossible two-water product removed', 'M+H-2H2O' in [p.product_key for p in db.lipid_ion_conditions[335].product_ions], False)

    certificates=[]
    if repair_log:
        # Certify each quarantined oxygen-impossible expression over the full
        # independent site-option superset, rather than just two samples. O atom
        # counts are additive under concatenation; bond attachment changes H.
        for change in json.loads(repair_log.read_text())['changes']:
            if change['field']!='remove' or not ('more oxygen' in change['reason'] or 'Negative oxygen' in change['reason']):continue
            p=ET.fromstring(change['before']);n=change['rule_number']
            rule=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,rule)
            variables={k:prep.options[k][0].smiles for k in prep.needed}
            filters=set(re.split('[;,]',p.get('ionFilter','')))-{''}
            for ak in sorted(set(';'.join(rule.adduct_ion_conditions).split(';'))):
                ai=db.adduct_ions[ak]
                if int(p.get('charge'))*ai.charge<0 or filters and ak not in filters:continue
                ref=expression_atoms(p.text,variables,ai).get('O',0);maximum=ref;counts={}
                for site in set(re.findall(r'\$\{(R\d+)\}',p.text)):
                    values=[expression_atoms(p.text,{**variables,site:o.smiles},ai).get('O',0) for o in prep.options[site]]
                    maximum+=max(values)-ref;counts[site]=len(values)
                certificates.append(dict(rule_number=n,product_key=p.get('productKey'),adduct=ak,
                    maximum_possible_oxygen=maximum,chain_options_checked=counts,passed=maximum<0))
                check(f'Quarantined {n}/{p.get("productKey")}/{ak} is impossible for every option',maximum<0,True)

    # Full-library sample checks. Negative-atom results count only when our
    # elemental expression reconstruction matches the actual engine target.
    evaluated = verified_atoms = 0
    for n, rule in enumerate(db.lipid_ion_conditions,1):
        prep = _get_rule_prep(db,rule)
        selections = []
        for variant in (0,1):
            sel = representative(rule,prep,variant)
            if sel is not None and sel not in selections: selections.append(sel)
        for sample,sel in enumerate(selections):
            for adduct in sorted(set(';'.join(rule.adduct_ion_conditions).split(';'))):
                if adduct not in db.adduct_ions:continue
                ai = db.adduct_ions[adduct]
                c = _candidate_from_selection(rule=rule,prep=prep,selected=sel,adduct=ai,
                    adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
                if c is None:continue
                if adduct == sorted(set(';'.join(rule.adduct_ion_conditions).split(';')))[0]:
                    try:
                        mass,formula,_ = rdkit_mass(c.smiles)
                        structures.append(dict(rule_number=n,sample=sample,engine_formula=c.formula,
                            rdkit_formula=formula,mass_difference=c.neutral_mass-mass,passed=abs(c.neutral_mass-mass)<2e-5))
                    except Exception as e:
                        structures.append(dict(rule_number=n,sample=sample,passed=False,error=str(e)))
                obs=Observer()
                score_rule_by_ms2(rule,(),8.,0.,ai,variables=c.variables_formula,
                    variables_smiles=c.variables_smiles,variables_mass=c.variables_mass,
                    variables_sub_key=c.variables_sub_key,candidate_smiles=c.smiles,evidence_observer=obs)
                for t in obs.targets:
                    evaluated += 1
                    p=rule.product_ions[t['pi_index']]
                    try:
                        atoms=expression_atoms(p.expression,c.variables_smiles,ai)
                        mass=ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),p.charge)
                        if abs(mass-t['theoretical_mz'])>1e-5:raise ValueError('Expression reconstruction differs from engine')
                        verified_atoms += 1
                        if any(v<0 for v in atoms.values()):
                            negative.append(dict(rule_number=n,product_key=p.product_key,adduct=adduct,sample=sample,atoms=atoms,expression=p.expression))
                    except Exception as e:
                        unsupported.append(dict(rule_number=n,product_key=p.product_key,adduct=adduct,sample=sample,reason=str(e)))
        if n%100==0: print(f'independent validation {n}/533',flush=True)
    output.mkdir(parents=True,exist_ok=True)
    result=dict(library=str(library),focused_checks=len(checks),focused_failures=sum(not c['passed'] for c in checks),
        representative_structures=len(structures),rdkit_structure_failures=sum(not c['passed'] for c in structures),
        evaluated_targets=evaluated,elemental_targets_checked=verified_atoms,negative_element_targets=len(negative),
        unsupported_elemental_targets=len(unsupported),
        limitations='Up to two legal structures per rule, not exhaustive chain enumeration. Mass/atom conservation establishes necessary conditions only, not observed fragmentation or selectivity.')
    result['quarantine_certificates']=len(certificates)
    result['quarantine_certificate_failures']=sum(not c['passed'] for c in certificates)
    for name,data in [('validation_summary',result),('focused_checks',checks),('rdkit_structures',structures),('negative_elements',negative),('elemental_unsupported',unsupported),('quarantine_certificates',certificates)]:
        (output/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2))
    if result['focused_failures']: raise SystemExit('Focused repair checks failed')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--repair-log',type=Path)
    a=p.parse_args();validate(a.library,a.output,a.repair_log)
