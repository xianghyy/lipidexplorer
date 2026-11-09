#!/usr/bin/env python3
"""Read-only follow-up audit: elemental provenance, charge and evidence wiring.

Reuses the previous emitted-target snapshot only when both library and engine
hashes agree. Independently validates each legal one-site substitution with
RDKit. This is not an exhaustive Cartesian-product or experimental validation.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
import json
import re
import sys
from pathlib import Path
from datetime import datetime, timezone
import xml.etree.ElementTree as ET

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from audit_library_coverage import representative, write_csv, tokens
from validate_library_repairs import expression_atoms
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import (
    _get_rule_prep, _candidate_from_selection, _selection_composition_allowed,
)
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass
from LipidExplorer.ms2_match import _normalized_ion_filter
from LipidExplorer.smiles_formula import smiles_to_formula

RDLogger.DisableLog('rdApp.*')
ELECTRON_MASS = 0.000548579909065


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=100000)
def independent_structure(smiles):
    mol = Chem.MolFromSmiles(smiles.replace('D', '[2H]'))
    if mol is None:
        raise ValueError('RDKit rejected complete structure')
    charge = Chem.GetFormalCharge(mol)
    atoms = Counter()
    for a in mol.GetAtoms():
        el = 'D' if a.GetSymbol() == 'H' and a.GetIsotope() == 2 else a.GetSymbol()
        atoms[el] += 1
        if a.GetSymbol() != 'H':
            atoms['H'] += a.GetTotalNumHs()
    mass = rdMolDescriptors.CalcExactMolWt(mol) + charge * ELECTRON_MASS
    return mass, charge, dict(atoms), rdMolDescriptors.CalcMolFormula(mol, separateIsotopes=True)


def audit(library, snapshot, output):
    hashes = {'library_sha256': digest(library), 'engine_sha256': digest(ROOT / 'LipidExplorer/ms2_match.py')}
    old = json.loads((snapshot / 'summary.json').read_text())
    assert old['sha256'] == hashes['library_sha256'], 'Snapshot library differs'
    assert old['engine_sha256'] == hashes['engine_sha256'], 'Snapshot engine differs'
    db = load_database_condition(str(library))
    xmlrules = ET.parse(library).getroot().findall('lipidIonCondition')
    xml_lines = [i for i, line in enumerate(library.read_text().splitlines(), 1) if '<lipidIonCondition ' in line]
    static, inactive, charge_flags, element_flags, unsupported, structure_flags = [], [], [], [], [], []
    structures_checked = selections_skipped = 0
    examples = {}

    def identity(n):
        r = db.lipid_ion_conditions[n-1]
        return dict(rule_number=n, xml_line=xml_lines[n-1], class_key=r.class_key, subclass_key=r.subclass_key)

    for n, rule in enumerate(db.lipid_ion_conditions, 1):
        ads = set().union(*(tokens(v) for v in rule.adduct_ion_conditions))
        bykey = {p.product_key: p for p in rule.product_ions}
        for p in rule.product_ions:
            seen, key = set(), p.product_key
            while key in bykey and bykey[key].parent_key:
                if key in seen:
                    static.append(dict(**identity(n), kind='parent_cycle', product_key=p.product_key, cycle=sorted(seen)))
                    break
                seen.add(key); key = bykey[key].parent_key
            parent = bykey.get(p.parent_key)
            pf = _normalized_ion_filter(p.ion_filter)
            parentf = _normalized_ion_filter(parent.ion_filter) if parent else set()
            active = {a for a in ads if db.adduct_ions[a].charge*p.charge >= 0 and (not pf or a in pf) and (not parentf or a in parentf)}
            if not active:
                reason = 'product_filter_not_declared' if pf and not pf & ads else 'parent_filter_conflict'
                inactive.append(dict(**identity(n), product_key=p.product_key, reason=reason,
                    product_filter=p.ion_filter, parent_key=p.parent_key,
                    parent_filter=parent.ion_filter if parent else None, declared_adducts=sorted(ads)))
            if pf and parentf and not pf & parentf:
                static.append(dict(**identity(n), kind='disjoint_child_parent_filters', product_key=p.product_key,
                    product_filter=p.ion_filter, parent_key=p.parent_key, parent_filter=parent.ion_filter))
            if p.charge == 0:
                static.append(dict(**identity(n), kind='zero_product_charge', product_key=p.product_key))
            for a in pf - db.adduct_ions.keys():
                static.append(dict(**identity(n), kind='unknown_product_filter', product_key=p.product_key, token=a))
        for index, e in enumerate(rule.evidence_conditions):
            missing = (set(e.required_all) | set(e.required_any)) - bykey.keys()
            if missing:
                static.append(dict(**identity(n), kind='dangling_evidence_reference', evidence_index=index,
                    ion_filter=e.ion_filter, missing_keys=sorted(missing)))
            for a in ads:
                ef = _normalized_ion_filter(e.ion_filter)
                if ef and a not in ef:
                    continue
                available = {p.product_key for p in rule.product_ions if db.adduct_ions[a].charge*p.charge >= 0
                    and (not _normalized_ion_filter(p.ion_filter) or a in _normalized_ion_filter(p.ion_filter))}
                minimum = max(e.min_any, 1) if e.required_any else 0
                if not set(e.required_all) <= available or len(set(e.required_any) & available) < minimum:
                    static.append(dict(**identity(n), kind='statically_unsatisfiable_evidence', evidence_index=index,
                        adduct=a, minimum=minimum, available_required_keys=sorted(set(e.required_any)&available)))
        prep = _get_rule_prep(db, rule)
        base = representative(rule, prep, 0)
        if base is None:
            static.append(dict(**identity(n), kind='no_legal_reference_structure'))
            continue
        # Each permitted site option is installed into one legal reference context.
        selections = [({}, None, None)] if not prep.needed else [
            ({**base, site: index}, site, option.sub_key)
            for site in prep.needed for index, option in enumerate(prep.options[site])]
        for selected, site, subkey in selections:
            if not _selection_composition_allowed(rule, prep, selected):
                selections_skipped += 1
                continue
            ai = db.adduct_ions[sorted(ads)[0]]
            c = _candidate_from_selection(rule=rule, prep=prep, selected=selected, adduct=ai,
                adduct_mass=parse_formula(ai.formula).exact_mass(), include_formula=False)
            structures_checked += 1
            if c is None:
                structure_flags.append(dict(**identity(n), kind='candidate_not_materialized', site=site, subkey=subkey))
                continue
            try:
                mass, intrinsic_charge, atoms, formula = independent_structure(c.smiles)
                engine_atoms = smiles_to_formula(c.smiles).atoms
                if abs(mass-c.neutral_mass) > 2e-5 or any(engine_atoms.get(e,0) != atoms.get(e,0) for e in set(engine_atoms)|set(atoms)):
                    structure_flags.append(dict(**identity(n), kind='independent_formula_mismatch', site=site, subkey=subkey,
                        chains=c.variables_sub_key, engine_mass=c.neutral_mass, rdkit_mass=mass,
                        engine_atoms=engine_atoms, independent_atoms=atoms, smiles=c.smiles))
                if intrinsic_charge and n not in examples:
                    examples[n] = c
                    for a in sorted(ads):
                        adduct = db.adduct_ions[a]
                        # A zero-atom intrinsic ion specifies the final charge;
                        # it does not add a second charge to the charged base.
                        added_charge=adduct.charge if parse_formula(adduct.formula).atoms else 0
                        if intrinsic_charge+added_charge==adduct.charge:
                            continue
                        charge_flags.append(dict(**identity(n), adduct=a, chains=c.variables_sub_key, formula=formula,
                            intrinsic_charge=intrinsic_charge, adduct_charge=adduct.charge,
                            combined_charge=intrinsic_charge+added_charge, used_charge=adduct.charge,
                            used_precursor_mz=ion_mz_from_neutral_mass(c.neutral_mass+parse_formula(adduct.formula).exact_mass(),adduct.charge),
                            bare_ion_mz=ion_mz_from_neutral_mass(mass,intrinsic_charge)))
            except Exception as exc:
                structure_flags.append(dict(**identity(n), kind='independent_structure_rejected', site=site, subkey=subkey,
                    chains=c.variables_sub_key, error=str(exc), smiles=c.smiles))
        if n % 100 == 0:
            print(f'structures {n}/{len(db.lipid_ion_conditions)}: {structures_checked} checked, {len(structure_flags)} flags', flush=True)

    # Atom availability is a separate question from nonnegative product counts.
    # All source atoms include the selected precursor adduct. Hydrogen-only
    # excesses are reported separately, because exchange/transfer needs review.
    candidates = {}
    targets = json.loads((snapshot / 'targets.json').read_text())
    for t in targets:
        n, sample, a = t['rule_number'], t['sample'], t['adduct']
        k = (n, sample, a)
        if k not in candidates:
            rule = db.lipid_ion_conditions[n-1]; prep = _get_rule_prep(db,rule)
            selected = representative(rule,prep,sample-1)
            ai = db.adduct_ions[a]
            c = _candidate_from_selection(rule=rule,prep=prep,selected=selected,adduct=ai,
                adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
            assert c is not None and dict(c.variables_sub_key) == t['chains']
            source = dict(smiles_to_formula(c.smiles).atoms)
            for e,v in parse_formula(ai.formula).atoms.items():source[e]=source.get(e,0)+v
            candidates[k]=(c,source)
        c, source = candidates[k]
        try:
            atoms = expression_atoms(t['expression'],c.variables_smiles,db.adduct_ions[a])
            assert abs(ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),t['charge'])-t['product_mz'])<1e-5
            excess = {e:v-source.get(e,0) for e,v in atoms.items() if v > source.get(e,0)}
            if excess:
                element_flags.append(dict(**identity(n),adduct=a,sample=sample,chains=t['chains'],
                    product_key=t['product_key'],product_index=t['product_index'],product_mz=t['product_mz'],
                    precursor_mz=t['precursor_mz'],expression=t['expression'],source_atoms=source,product_atoms=atoms,
                    excess=excess,kind='hydrogen_excess' if set(excess) <= {'H'} else 'heavy_atom_excess'))
        except Exception as exc:
            unsupported.append(dict(**identity(n),adduct=a,sample=sample,product_key=t['product_key'],error=str(exc)))

    original_issues=json.loads((snapshot/'issues.json').read_text())
    coverage={}
    for kind in ('molecular_ions_only','fixed_fragments_only_multichain'):
        rows=[x for x in original_issues if x['kind']==kind]
        coverage[kind]=dict(sample_flags=len(rows),distinct_paths=len({(x['rule_number'],x['adduct']) for x in rows}),
            distinct_rules=len({x['rule_number'] for x in rows}))
    summary=dict(created_utc=datetime.now(timezone.utc).isoformat(),library=str(library),**hashes,
        rules=len(db.lipid_ion_conditions),fragments=sum(len(r.product_ions) for r in db.lipid_ion_conditions),
        snapshot=str(snapshot),snapshot_target_count=len(targets),atom_reconstruction_failures=len(unsupported),
        static_flag_counts=dict(Counter(x['kind'] for x in static)),inactive_reason_counts=dict(Counter(x['reason'] for x in inactive)),
        intrinsic_charge_paths=len(charge_flags),intrinsic_charge_rules=len({x['rule_number'] for x in charge_flags}),
        structure_option_checks=structures_checked,structure_option_skips_outside_sum_limits=selections_skipped,
        distinct_complete_structures=independent_structure.cache_info().currsize,
        structure_flag_counts=dict(Counter(x['kind'] for x in structure_flags)),
        elemental_flag_counts=dict(Counter(x['kind'] for x in element_flags)),coverage=coverage,
        limitations=['Not an exhaustive Cartesian enumeration.',
            'No new experimental spectra; snapshot hashes must match current library and engine.',
            'Elemental availability is a necessary condition, not a fragment mechanism or selectivity proof.',
            'Hydrogen exchange and IGNORE modification products require separate interpretation.'])
    output.mkdir(parents=True,exist_ok=True)
    for name,data in [('summary',summary),('static_flags',static),('inactive_products',inactive),('intrinsic_charge_flags',charge_flags),
        ('elemental_availability_flags',element_flags),('atom_reconstruction_failures',unsupported),('structure_flags',structure_flags)]:
        (output/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
        if isinstance(data,list):write_csv(output/(name+'.csv'),data)
    assert digest(library)==hashes['library_sha256'], 'Library changed during audit'
    assert digest(ROOT/'LipidExplorer/ms2_match.py')==hashes['engine_sha256'], 'Engine changed during audit'
    print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,default=ROOT/'libraryadd.xml')
    p.add_argument('--snapshot',type=Path,default=ROOT/'LipidExplorer/docs/validation/library_repair_20260930/audit_after')
    p.add_argument('--output',type=Path,default=ROOT/'LipidExplorer/docs/validation/library_reaudit_20261001')
    a=p.parse_args();audit(a.library,a.snapshot,a.output)
