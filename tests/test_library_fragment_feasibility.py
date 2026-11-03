"""Prevent impossible targets while retaining valid ions of mixed oxylipins."""
from dataclasses import replace
from pathlib import Path
import sys

import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.formula import parse_formula,ion_mz_from_neutral_mass
from LipidExplorer.loader import load_database_condition
from LipidExplorer.model import AdductIon,ProductIon,SubstituentTarget,Modification
from LipidExplorer.ms2_match import ExprContext,_theoretical_mz_from_product_ion


def product(expression):
    return ProductIon(product_key='test',category='C0',level=2,charge=-1,expression=expression)


def test_negative_oxygen_does_not_escape_via_formula_fallback():
    # A mono-hydroxy C18 acid has O3; losing 2 waters + CO2 requires O4.
    p=product('$FM{C18 H32 O3} + $AI - $FM{C1 H4 O4}')
    ctx=ExprContext(adduct_ion=AdductIon('-H','H-1',-1,'H-1'))
    assert _theoretical_mz_from_product_ion(p,ctx)==[]


@pytest.mark.parametrize('reverse',[False,True])
def test_affine_mass_cache_does_not_transfer_oxygen_applicability(reverse):
    p=product('O${R1} + $AI - $FM{C1 H4 O4}')
    # Oxo acid O3 -> impossible; hydroxy oxo acid O4 -> valid C17H29-.
    cases=[('C(=O)CCCCCCCC(=O)CCCCCCCCC',False),
           ('C(=O)CCCCCCCC(O)C(=O)CCCCCCCC',True)]
    if reverse:cases.reverse()
    for smiles,allowed in cases:
        ctx=ExprContext(adduct_ion=AdductIon('-H','H-1',-1,'H-1'),variables_smiles={'R1':smiles},
            expression_cache_scope=314159)
        ions=_theoretical_mz_from_product_ion(p,ctx)
        assert bool(ions)==allowed
        if allowed:
            assert ions==pytest.approx([ion_mz_from_neutral_mass(parse_formula('C17 H29').exact_mass(),-1)])


def test_atom_check_handles_embedded_smiles_charges():
    p=replace(product('OCC[N+](C)(C)C + $FM{H-1}'),charge=1)
    assert _theoretical_mz_from_product_ion(p,ExprContext())


def test_adduct_applicability_is_checked_per_precursor():
    p=replace(product('$FM{C18 H38 O2} + $AI - $FM{N1 H3}'),charge=1)
    for adduct,expected in [(AdductIon('+H','H',1,'H1'),False),
                            (AdductIon('+NH4','ammonium',1,'N1 H4'),True)]:
        assert bool(_theoretical_mz_from_product_ion(p,ExprContext(adduct_ion=adduct)))==expected


def test_valid_ignore_modification_survives_impossible_unmodified_target():
    mod=Modification(mod_key='+OH',mod_type='IGNORE',key_filter=None,
        target_structure=r'C\(=O\)CCCC',replace_structure='C(=O)CCC(O)C')
    site=SubstituentTarget(site_key='R1',base_key='FA',direction='l',modifications=(mod,))
    p=replace(product('O${R1} + $AI - $FM{H6 O3}'),sub_mod_filter='+OH@R1')
    ctx=ExprContext(adduct_ion=AdductIon('-H','H-1',-1,'H-1'),
        variables_smiles={'R1':'C(=O)CCCC'},variables={'R1':'C5 H10 O1'},
        variables_sub_key={'R1':'5:0'},substituent_targets_by_site={'R1':site})
    assert _theoretical_mz_from_product_ion(p,ctx)==pytest.approx([
        ion_mz_from_neutral_mass(parse_formula('C5 H3').exact_mass(),-1)])


def test_parent_neutral_loss_keeps_existing_semantics():
    p=replace(product('NL[$FM{H2 O1}]'),parent_key='parent')
    ctx=ExprContext(parent_mass_by_key={'parent':300.})
    assert _theoretical_mz_from_product_ion(p,ctx)==pytest.approx([
        ion_mz_from_neutral_mass(300.-parse_formula('H2 O1').exact_mass(),-1)])


def test_mixed_groups_retain_their_valid_existing_loss_products():
    db=load_database_condition(str(ROOT/'libraryadd.xml'))
    # The library repair must retain these products: part of each group has O4+
    # and another part has O3. Independent expected values come from the named
    # chemical structures, rather than a sample chosen by the audit.
    cases=[(443,'Rosilic_acid',False),(443,'717-DiHDPA',True),
           (467,'12-OxoETE',False),(467,'12-oxo-13-hydroxy-9Z-oleic_acid',True),
           (470,'9-OxoODE',False),(470,'9-keto-9-L1-PhytoP',True),
           (472,'10-keto_stearic_acid',False),(472,'9-hydroxy-10-oxo-12Z-octadecenoic_acid',True)]
    for n,key,allowed in cases:
        rule=db.lipid_ion_conditions[n-1]
        pi=next(p for p in rule.product_ions if p.product_key=='M-H-2H2O-CO2')
        group=db.substituent_groups[rule.substituent_targets[0].base_key]
        sub=next(s for s in group.substituents if s.sub_key==key)
        ctx=ExprContext(adduct_ion=db.adduct_ions['-H'],variables_smiles={'R1':sub.left_structure},expression_cache_scope=n)
        assert bool(_theoretical_mz_from_product_ion(pi,ctx))==allowed,(n,key)
