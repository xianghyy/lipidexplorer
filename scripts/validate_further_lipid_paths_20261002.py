#!/usr/bin/env python3
"""Independent formulas, measured masses, ion routing, and published MS2 data."""
import hashlib
import json
import sys
from pathlib import Path
from lxml import etree as E
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as R

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'scripts')]
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection
from LipidExplorer.ms2_match import score_rule_by_ms2
from LipidExplorer.formula import parse_formula
from audit_library_coverage import Observer, write_csv

F = ROOT / 'LipidExplorer/docs/validation/library_further_paths_20261002'
ELECTRON = 0.000548579909065


def targets(db, n, adduct, keys):
    rule = db.lipid_ion_conditions[n-1]
    prep = _get_rule_prep(db, rule)
    selection = {site:next(i for i,o in enumerate(prep.options[site]) if o.sub_key==key)
                 for site,key in keys.items()}
    ai = db.adduct_ions[adduct]
    c = _candidate_from_selection(rule=rule, prep=prep, selected=selection, adduct=ai,
        adduct_mass=parse_formula(ai.formula).exact_mass(), include_formula=True)
    assert c is not None
    o = Observer()
    score_rule_by_ms2(rule, (), 8., 0., ai, variables=c.variables_formula,
        variables_smiles=c.variables_smiles, variables_mass=c.variables_mass,
        variables_sub_key=c.variables_sub_key, candidate_smiles=c.smiles, evidence_observer=o)
    return c, {t['product_key']:t['theoretical_mz'] for t in o.targets}


def main():
    db = load_database_condition(str(F / 'libraryadd.further_paths.xml'))
    checks = []
    def check(name, actual, expected, tol=0.):
        ok = abs(actual-expected)<=tol if isinstance(expected, (int,float)) else actual==expected
        checks.append(dict(name=name,actual=actual,expected=expected,tolerance=tol,passed=ok))

    old = E.parse(str(F/'libraryadd.before.xml')).getroot()
    new = E.parse(str(F/'libraryadd.further_paths.xml')).getroot()
    for root in [old,new]:
        for r in root.findall('lipidIonCondition'):r.remove(r.find('productIonCondition'))
    check('All non-product XML unchanged', hashlib.sha256(E.tostring(new)).hexdigest(),
          hashlib.sha256(E.tostring(old)).hexdigest())

    fa = Chem.MolFromSmiles('CCCCCCCCCCCCCCCC(=O)O')
    hfa = Chem.MolFromSmiles('CCCCCCCCCC(O)CCCCCCCC(=O)O')
    check('Independent palmitic acid formula', R.CalcMolFormula(fa), 'C16H32O2')
    check('Independent hydroxystearic acid formula', R.CalcMolFormula(hfa), 'C18H36O3')
    mfa, mhfa = R.CalcExactMolWt(fa), R.CalcExactMolWt(hfa)
    water = parse_formula('H2 O1').exact_mass()
    h = parse_formula('H1').exact_mass()
    na = parse_formula('Na1').exact_mass()
    keys = {'R1':'16:0','R2':'18:0'}
    fa_cases = [('-H','NL[R1COOH]-H',mhfa-water-h+ELECTRON,281.2482),
        ('+NH4','R1-CO',mfa-water+h-ELECTRON,None),
        ('+NH4','FA(R1)+H_from_NH4',mfa+h-ELECTRON,257.2476),
        ('+NH4','HFA(R2)-H2O+H_from_NH4',mhfa-water+h-ELECTRON,283.2630),
        ('+Na','FA(R1)+Na',mfa+na-ELECTRON,None),
        ('+Na','HFA(R2)-H2O+Na',mhfa-water+na-ELECTRON,None)]
    mass_checks = []
    for adduct,key,expected,measured in fa_cases:
        _,t = targets(db,5,adduct,keys)
        check('FAHFA independently reconstructed '+key,t[key],expected,1e-7)
        if measured is not None:
            ppm = (measured-expected)/expected*1e6
            check('FAHFA printed measured '+key+' within 8 ppm',abs(ppm)<=8,True)
            mass_checks.append(dict(rule=5,key=key,adduct=adduct,measured_mz=measured,
                theoretical_mz=expected,ppm=ppm,evidence='Printed measured mass; intensities not supplied; not a raw-spectrum benchmark'))
    for adduct in ['+H','-H','+NH4','+Na','+HCOO']:
        _,t=targets(db,5,adduct,keys)
        check('FAHFA Na fragments routed only to +Na: '+adduct,
              {'FA(R1)+Na','HFA(R2)-H2O+Na'}.issubset(t),adduct=='+Na')
        check('FAHFA NH4 fragments routed only to +NH4: '+adduct,
              {'FA(R1)+H_from_NH4','HFA(R2)-H2O+H_from_NH4'}.issubset(t),adduct=='+NH4')

    # Published Table 1: literal measured m/z, relative intensity and formula.
    # Kept at the source's precision, without inventing unreported peak values.
    table = [
        (304.0344,1.37,'C9 H11 O7 N3 P1'),(384.0007,14.06,'C9 H12 O10 N3 P2'),
        (453.1817,.22,'C19 H35 O8 P2'),(471.1924,.14,'C19 H37 O9 P2'),
        (479.1974,.17,'C21 H37 O8 P2'),(497.2080,.5,'C21 H39 O9 P2'),
        (696.2674,2.58,'C28 H48 O13 N3 P2'),(722.2833,5.72,'C30 H50 O13 N3 P2'),
        (735.4372,100.,'C37 H69 O10 P2'),(740.2934,.3,'C30 H52 O14 N3 P2'),
        (867.4799,.96,'C42 H77 O14 P2'),(935.5172,5.21,'C45 H81 O14 N2 P2'),
        (978.5229,3.,'C46 H82 O15 N3 P2')]
    _,t = targets(db,300,'-H',{'R1':'18:1','R2':'16:0'})
    source_rows=[]
    for mz,intensity,formula in table:
        expected=parse_formula(formula).exact_mass()+ELECTRON
        matched=[k for k,v in t.items() if abs(v-expected)<=1e-7]
        check('CDP source formula has actual-project target: '+formula,bool(matched),True)
        check('CDP measured mass within 8 ppm: '+formula,abs((mz-expected)/expected*1e6)<=8,True)
        source_rows.append(dict(measured_mz=mz,relative_intensity=intensity,formula=formula,
            theoretical_mz=expected,ppm=(mz-expected)/expected*1e6,matched_keys=matched))
    # Swapping acyl sites must preserve the target mass multiset; does not claim sn.
    _,u=targets(db,300,'-H',{'R1':'16:0','R2':'18:1'})
    check('CDP site swap preserves mass targets',sorted(round(v,7) for v in t.values()),
          sorted(round(v,7) for v in u.values()))
    for adduct in ['-H','+H','+Na']:
        _,a=targets(db,300,adduct,{'R1':'18:1','R2':'16:0'})
        check('CDP new positive heads routed only to +H: '+adduct,
              {'CDP+H','CMP-H2O+H','Cytidine-2H2O+H'}.issubset(a),adduct=='+H')
        check('CDP new negative paths routed only to -H: '+adduct,
              'NL[Cytidine]-H' in a,adduct=='-H')

    # Independent CDP, CMP and cytidine molecular structures, followed by their
    # proton and water adjustments, rather than copying XML elemental strings.
    structures=[('CDP+H','OP(=O)(O)OP(=O)(O)OCC1OC(C(O)C1O)N2C=CC(=NC2=O)N',0),
        ('CMP-H2O+H','OP(=O)(O)OCC1OC(C(O)C1O)N2C=CC(=NC2=O)N',1),
        ('Cytidine-2H2O+H','OCC1OC(C(O)C1O)N2C=CC(=NC2=O)N',2)]
    _,a=targets(db,300,'+H',{'R1':'18:1','R2':'16:0'})
    for key,s,w in structures:
        m=Chem.MolFromSmiles(s);assert m is not None
        # RDKit and the project use slightly different tabulated P atomic
        # masses (sub-microdalton per P). This is under 0.003 ppm here.
        check('CDP positive head independently drawn: '+key,a[key],R.CalcExactMolWt(m)-w*water+h-ELECTRON,1e-6)
    _,a=targets(db,300,'+Na',{'R1':'18:1','R2':'16:0'})
    cmp=Chem.MolFromSmiles(structures[1][1])
    check('CMP+Na corrected formula from independently drawn neutral CMP',a['CMP+Na'],
          R.CalcExactMolWt(cmp)+na-ELECTRON,1e-6)

    c,t=targets(db,73,'-H',{'R1':'16:0','R2':'d18:0'})
    lcbp=Chem.MolFromSmiles('CCCCCCCCCCCCCCCC(O)C(N)COP(=O)(O)O')
    check('Independent sphinganine phosphate neutral formula',R.CalcMolFormula(lcbp),'C18H40NO5P')
    key='LCB-phosphate-H_from_NL-acyl-ketene'
    check('Dihydro-CerP ketene loss matches independently drawn free LCB phosphate',
          t[key],R.CalcExactMolWt(lcbp)-h+ELECTRON,1e-6)
    check('Dihydro-CerP neutral loss is palmitic ketene',c.precursor_mz-t[key],mfa-water,1e-7)
    for row in json.loads((F/'raw_cerp/candidate_checks.json').read_text()):
        if row['key']=='NL_Ketene':
            check('Dihydro-CerP raw measured ketene-loss product within 8 ppm '+str(row['replicate']),
                  abs((row['nearest_mz']-t[key])/t[key]*1e6)<=8,True)
    _,positive=targets(db,73,'+H',{'R1':'16:0','R2':'d18:0'})
    check('Dihydro-CerP negative product does not leak into +H',key in positive,False)

    pub=F/'published_cdp';pub.mkdir(exist_ok=True)
    data=[dict(id='CDP_Wang2020_Table1',source='Published experimental MS2 table',
        reference_name='CDP-DG 18:1/16:0',reference_url='https://doi.org/10.1016/j.biochi.2020.07.002',
        expected_classes=['CDP-DG'],expected_subclasses=['diacyl'],expected_adduct='-H',
        instrument='LTQ Orbitrap Velos',collision_energy='Relative CID 30-40%',
        truth='Published structure interpretation backed by HR MS2 and higher stages; table also used to develop this patch, not an independent holdout.',
        payload=dict(precursor_mz=978.5229,polarity='negative',precursor_tol_ppm=8.,
                     product_tol_ppm=8.,product_threshold=0.,top_n=10,
                     ms2=[dict(mz=mz,intensity=i) for mz,i,_ in table]))]
    (pub/'experimental_dataset.json').write_text(json.dumps(data,indent=2))
    (F/'references/cdp2020_table1.json').write_text(json.dumps(source_rows,indent=2))
    write_csv(F/'references/cdp2020_table1.csv',source_rows)
    write_csv(F/'fahfa_measured_mass_checks.csv',mass_checks)
    write_csv(F/'semantic_checks.csv',checks)
    (F/'semantic_checks.json').write_text(json.dumps(checks,indent=2))
    summary=dict(checks=len(checks),failures=sum(not r['passed'] for r in checks),
                 library_sha256=hashlib.sha256((F/'libraryadd.further_paths.xml').read_bytes()).hexdigest())
    (F/'semantic_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
    if summary['failures']:
        print(json.dumps([c for c in checks if not c['passed']],indent=2))
    assert not summary['failures']


if __name__=='__main__':main()
