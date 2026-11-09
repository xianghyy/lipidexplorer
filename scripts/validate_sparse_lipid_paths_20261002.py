#!/usr/bin/env python3
"""Check evidence-scoped fragments using the actual project target emitter."""
import hashlib
import json
from pathlib import Path
import sys
from lxml import etree as ET
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts'))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection
from LipidExplorer.ms2_match import score_rule_by_ms2
from LipidExplorer.formula import parse_formula
from audit_library_coverage import Observer, representative, write_csv

F = ROOT / 'LipidExplorer/docs/validation/library_sparse_paths_20261002'
ELECTRON = 0.000548579909065


def main():
    library = F / 'libraryadd.sparse_paths.xml'
    db = load_database_condition(str(library))
    checks = []

    def check(name, actual, expected, tolerance=0):
        ok = abs(actual-expected) <= tolerance if isinstance(expected, (int, float)) else actual == expected
        checks.append(dict(name=name, actual=actual, expected=expected, tolerance=tolerance, passed=ok))

    def targets(n, adduct, keys=None):
        rule = db.lipid_ion_conditions[n-1]
        prep = _get_rule_prep(db, rule)
        selected = (representative(rule, prep, 0) if keys is None else
                    {site: next(i for i, opt in enumerate(prep.options[site]) if opt.sub_key == key)
                     for site, key in keys.items()})
        ai = db.adduct_ions[adduct]
        candidate = _candidate_from_selection(rule=rule, prep=prep, selected=selected,
            adduct=ai, adduct_mass=parse_formula(ai.formula).exact_mass(), include_formula=True)
        assert candidate is not None
        obs = Observer()
        score_rule_by_ms2(rule, (), 8., 0., ai, variables=candidate.variables_formula,
            variables_smiles=candidate.variables_smiles, variables_mass=candidate.variables_mass,
            variables_sub_key=candidate.variables_sub_key,
            candidate_smiles=candidate.smiles, evidence_observer=obs)
        return candidate, {t['product_key']: t['theoretical_mz'] for t in obs.targets}

    # All precursor, chain, evidence and other non-product XML content identical.
    old = ET.parse(str(F / 'libraryadd.before.xml')).getroot()
    new = ET.parse(str(library)).getroot()
    for r in list(old.findall('lipidIonCondition')) + list(new.findall('lipidIonCondition')):
        r.remove(r.find('productIonCondition'))
    check('All non-product XML unchanged', ET.tostring(new), ET.tostring(old))

    c, t = targets(250, '+Na', {'R1': '16:0', 'R2': '16:0'})
    # Formula of intact dipalmitoyl DGTS independently from standard identity.
    expected = parse_formula('C37 H68 O7 Na1').exact_mass() - ELECTRON
    check('DGTS Na neutral loss formula', t['NL[C5H13N]_Na'], expected, 1e-8)
    check('DGTS neutral loss composition', c.precursor_mz - t['NL[C5H13N]_Na'],
          parse_formula('C5 H13 N1').exact_mass(), 1e-8)
    measured = 647.4874
    check('DGTS printed product within 8 ppm', abs((measured-expected)/expected*1e6) < 8, True)
    wrong = c.precursor_mz - parse_formula('C4 H9 N1 O1').exact_mass()
    check('MS-DIAL C4H9NO loss fails printed experimental 8 ppm', abs((measured-wrong)/wrong*1e6) > 8, True)

    # Drawn dehydrated protonated DAG: RDKit formula of independently built DAG.
    for key, smiles, label in [('16:0', 'CCCCCCCCCCCCCCCC(=O)OCC(CO)OC(=O)CCCCCCCCCCCCCCC', 551.5),
                              ('18:1', 'CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(CO)OC(=O)CCCCCCC/C=C\\CCCCCCCC', 603.5)]:
        _, t = targets(300, '+H', {'R1': key, 'R2': key})
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None
        formula = rdMolDescriptors.CalcMolFormula(mol)
        expected = rdMolDescriptors.CalcExactMolWt(mol) - parse_formula('H1 O1').exact_mass() - ELECTRON
        check(f'CDP-DG {key}/{key} independently drawn DAG product ({formula})',
              t['DAG-H2O+H_from_CDP'], expected, 1e-7)
        check(f'CDP-DG {key}/{key} matches one-decimal figure label', round(expected, 1), label)
        _, sodium = targets(300, '+Na', {'R1': key, 'R2': key})
        check(f'CDP-DG {key}/{key} new proton product does not leak into Na',
              'DAG-H2O+H_from_CDP' in sodium, False)

    _, t = targets(301, '-2H')
    for key, formula, charge, label in [
        ('MIP2-head-2H', 'C18 H32 O22 P2', -2, 331.04),
        ('MIP2-head-H2O-2H', 'C18 H30 O21 P2', -2, 322.04),
        ('MIP2-head-P-H', 'C18 H32 O19 P1', -1, 583.13),
        ('MIP-H_from_2H', 'C12 H22 O14 P1', -1, 421.08),
        ('MIP-H2O-H_from_2H', 'C12 H20 O13 P1', -1, 403.06)]:
        expected = (parse_formula(formula).exact_mass() - charge*ELECTRON)/abs(charge)
        check('MIP2C correct product charge: ' + key, t[key], expected, 1e-8)
        check('MIP2C mass rounds to literature head: ' + key, round(expected, 2), label)

    table = json.loads((F / 'references/cholestanol_table_s2.json').read_text())
    _, t = targets(531, '+H-H2O')
    products = [r for r in table if r['formula'] != 'C27H47']
    check('Cholestanol published product count', len(products), 50)
    for row in products:
        formula = row['formula']
        key = formula if formula in {'C5H7', 'C6H9', 'C7H11', 'C8H13'} else formula + '_dehydrated'
        expected = parse_formula(formula).exact_mass() - ELECTRON
        check('Cholestanol product: ' + key, t[key], expected, 1e-8)
    _, sodium = targets(531, '+Na')
    check('Cholestanol HCD products do not leak into Na',
          any(k in sodium for k in t if k.endswith('_dehydrated')), False)
    # Binary XML strings above are large; retain hashes as evidence.
    for c in checks:
        if isinstance(c['actual'], bytes):
            c['actual'] = hashlib.sha256(c['actual']).hexdigest()
            c['expected'] = hashlib.sha256(c['expected']).hexdigest()
    (F / 'semantic_checks.json').write_text(json.dumps(checks, ensure_ascii=False, indent=2))
    write_csv(F / 'semantic_checks.csv', checks)
    result = dict(library_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
        checks=len(checks), failures=sum(not c['passed'] for c in checks))
    (F / 'semantic_summary.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))
    assert result['failures'] == 0


if __name__ == '__main__':
    main()
