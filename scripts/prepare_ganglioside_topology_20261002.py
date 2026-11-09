#!/usr/bin/env python3
"""Compare native ganglioside glycan graphs with pinned LIPID MAPS records.

Remove stereochemistry on both sides because this library uses structural
templates without sugar stereochemistry. No experimental peaks are generated.
"""
from pathlib import Path
import json
import sys
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection
from LipidExplorer.formula import parse_formula
F=ROOT/'LipidExplorer/docs/validation/library_fragments_20261002'


def canonical(smiles):
    m=Chem.MolFromSmiles(smiles)
    assert m is not None
    m=Chem.RemoveHs(m)
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m),rdMolDescriptors.CalcMolFormula(m)


def template(smiles):
    mol=Chem.RemoveHs(Chem.MolFromSmiles(smiles))
    Chem.RemoveStereochemistry(mol)
    query=Chem.MolFromSmarts('[NX3H1]-[CX4H1](-[CH2]-[O])-[CX4H1](-[O;H1])-[CX3H1]=[CX3H1]')
    hits=mol.GetSubstructMatches(query)
    assert len(hits)==1, hits
    n,c2,c1,o1,c3,o3,c4,c5=hits[0]
    fa=[a.GetIdx() for a in mol.GetAtomWithIdx(n).GetNeighbors()
        if a.GetIdx()!=c2 and a.GetSymbol()=='C' and any(
            b.GetBondType()==Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol()=='O'
            for b in a.GetBonds())]
    assert len(fa)==1
    bond_fa=mol.GetBondBetweenAtoms(n,fa[0]).GetIdx()
    bond_lcb=mol.GetBondBetweenAtoms(c3,c4).GetIdx()
    cut=Chem.FragmentOnBonds(mol,[bond_fa,bond_lcb],addDummies=True,dummyLabels=[(1,1),(2,2)])
    parts=Chem.GetMolFrags(cut,asMols=True,sanitizeFrags=True)
    core=[p for p in parts if sorted(a.GetIsotope() for a in p.GetAtoms() if a.GetAtomicNum()==0)==[1,2]]
    assert len(core)==1
    core=core[0]
    start=next(a.GetIdx() for a in core.GetAtoms() if a.GetAtomicNum()==0 and a.GetIsotope()==1)
    result=Chem.MolToSmiles(core,rootedAtAtom=start,canonical=True)
    assert result.startswith('[1*]')
    return result.replace('[1*]','${R1}').replace('[2*]','${R2}')


def main():
    db=load_database_condition(str(F/'libraryadd.before.xml'))
    refs={r['class_key']:r for r in json.loads((F/'references/ganglioside_structure_manifest.json').read_text())}
    rows=[]
    for n in range(48,64):
        rule=db.lipid_ion_conditions[n-1]; prep=_get_rule_prep(db,rule)
        ref=refs[rule.class_key]; d=json.loads((F/'references'/(ref['lm_id']+'.json')).read_text())
        fa=d['name'].split('/')[1].rstrip(')')
        # Ordinary representatives compare connectivity. Labelled counterparts
        # share exactly the same glycan templates and are checked separately by
        # the all-member audit after repairs.
        if rule.subclass_key=='Dlabeled FA':
            counterpart=48 if rule.class_key=='GM3' else 51
            prep=_get_rule_prep(db,db.lipid_ion_conditions[counterpart-1])
        selection={s:next(i for i,o in enumerate(prep.options[s]) if o.sub_key==k)
            for s,k in {'R1':fa,'R2':'d18:1'}.items()}
        ai=db.adduct_ions['+H']
        c=_candidate_from_selection(rule=rule,prep=prep,selected=selection,adduct=ai,
            adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
        assert c is not None
        old,of=canonical(c.smiles); expected,ef=canonical(d['smiles'])
        new=template(d['smiles'])
        materialized=new
        for s,v in c.variables_smiles.items():materialized=materialized.replace('${'+s+'}',v)
        rebuilt,rf=canonical(materialized)
        assert rebuilt==expected, (n,rf,ef)
        rows.append(dict(rule_number=n,class_key=rule.class_key,lm_id=ref['lm_id'],source_url=ref['url'],
            systematic_name=d['sys_name'],old_formula=of,reference_formula=ef,
            formula_unchanged=of==ef,graph_matches_reference=old==expected,
            before=rule.base_structure,after=new,reference_graph=expected))
    (F/'ganglioside_topology_review.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2))
    print(json.dumps([{k:v for k,v in r.items() if k not in ['before','after','reference_graph','systematic_name','source_url']} for r in rows],indent=2))


if __name__=='__main__':main()
