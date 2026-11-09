#!/usr/bin/env python3
"""Read-only rule-library audit. Writes evidence files, never modifies the XML.

All declared rule/adduct pairs are checked. Numeric checks use two legal,
deterministic representative chain selections per rule (one for fixed rules),
not exhaustive molecular enumeration. Coverage flags are review candidates,
not claims that every proposed fragmentation pathway is chemically observable.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import (
    _get_rule_prep, _candidate_from_selection, _selection_composition_allowed,
    build_rule_mz_ranges,
)
from LipidExplorer.formula import parse_formula, ion_mz_from_neutral_mass
from LipidExplorer.ms2_match import (score_rule_by_ms2, _normalized_ion_filter,
    ExprContext, _try_eval_expression_to_mass, _direct_expression_is_impossible, _precursor_source_atoms,
    is_intact_ion_key)


def tokens(value):
    return {s.strip() for s in re.split('[;,]', value or '') if s.strip()}


def refs(expression):
    return set(re.findall(r'\$\{(R\d+)\}', expression or ''))


def representative(rule, prep, variant):
    """Find a legal combination, preferring common unequal chain lengths."""
    if not prep.needed:
        return {}
    if any(not prep.options.get(s) for s in prep.needed):
        return None
    ranked = {}
    for i, site in enumerate(prep.needed):
        carbon = (16 + 2 * (i % 3)) if variant == 0 else (20 + 2 * (i % 2))
        unsat = (i + variant) % 3
        ranked[site] = sorted(range(len(prep.options[site])), key=lambda j: (
            bool(prep.options[site][j].modification_keys),
            abs((prep.options[site][j].carbon_count or carbon) - carbon)
            + 2 * abs((prep.options[site][j].double_bond_count or 0) - unsat),
            prep.options[site][j].sub_key, j,
        ))
    remaining_c, remaining_u = {}, {}
    for i in range(len(prep.needed) + 1):
        groups = [prep.options[s] for s in prep.needed[i:]]
        if all(all(o.carbon_count is not None and o.double_bond_count is not None for o in g) for g in groups):
            remaining_c[i] = (sum(min(o.carbon_count for o in g) for g in groups),
                              sum(max(o.carbon_count for o in g) for g in groups))
            remaining_u[i] = (sum(min(o.double_bond_count for o in g) for g in groups),
                              sum(max(o.double_bond_count for o in g) for g in groups))
    visited = set()
    count = 0

    def walk(i, selected, c, u, known):
        nonlocal count
        count += 1
        if count > 100000:
            return None
        if i == len(prep.needed):
            return dict(selected) if _selection_composition_allowed(rule, prep, selected) else None
        state = (i, c, u, known)
        if state in visited:
            return None
        visited.add(state)
        if known and i in remaining_c:
            for total, bounds, lo, hi in ((c, remaining_c[i], rule.min_sum_c, rule.max_sum_c),
                                           (u, remaining_u[i], rule.min_sum_u, rule.max_sum_u)):
                if lo is not None and total + bounds[1] < lo:
                    return None
                if hi is not None and total + bounds[0] > hi:
                    return None
        site = prep.needed[i]
        for idx in ranked[site]:
            option = prep.options[site][idx]
            selected[site] = idx
            found = walk(i + 1, selected, c + (option.carbon_count or 0),
                         u + (option.double_bond_count or 0),
                         known and option.carbon_count is not None and option.double_bond_count is not None)
            if found is not None:
                return found
        selected.pop(site, None)
        return None
    return walk(0, {}, 0, 0, True)


class Observer:
    def __init__(self):
        self.targets = []

    def on_target(self, **row):
        self.targets.append(row)


def write_csv(path, rows):
    if not rows:
        path.write_text('', encoding='utf-8')
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for row in rows:
            w.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list, tuple)) else v
                        for k, v in row.items()})


def audit(library, output):
    source = library.read_text(encoding='utf-8')
    lines = [i for i, text in enumerate(source.splitlines(), 1) if '<lipidIonCondition ' in text]
    db = load_database_condition(str(library))
    ranges = build_rule_mz_ranges(db)
    issues, paths, inventories, targets_out = [], [], [], []

    for number, rule in enumerate(db.lipid_ion_conditions, 1):
        identity = dict(rule_number=number, xml_line=lines[number - 1],
                        class_key=rule.class_key, subclass_key=rule.subclass_key)
        def flag(kind, detail, **extra):
            issues.append(dict(**identity, kind=kind, detail=detail, **extra))
        adducts = sorted(set().union(*(tokens(v) for v in rule.adduct_ion_conditions)))
        products = rule.product_ions
        by_key = {p.product_key: p for p in products}
        sites = {t.site_key for t in rule.substituent_targets}
        inventories.append(dict(**identity, group=rule.group, fa_chain=rule.fa_chain,
                                sites=sorted(sites), adducts=adducts, product_count=len(products),
                                evidence_conditions=len(rule.evidence_conditions)))
        if refs(rule.base_structure) != sites:
            flag('base_target_sites_differ', repr(sorted(refs(rule.base_structure) ^ sites)))
        for t in rule.substituent_targets:
            if t.base_key not in db.substituent_groups:
                flag('undefined_substituent_group', t.base_key, site=t.site_key)
        for key, count in Counter(p.product_key for p in products).items():
            if count > 1:
                versions = {(p.expression, p.charge, p.category, p.parent_key, p.ion_filter)
                            for p in products if p.product_key == key}
                flag('duplicate_product_key', f'{count} entries; {len(versions)} distinct definitions', product_key=key)
        active_any = set()
        for pi_idx, p in enumerate(products):
            if refs(p.expression) - sites:
                flag('undefined_fragment_site', repr(sorted(refs(p.expression) - sites)), product_key=p.product_key, expression=p.expression)
            if p.parent_key and p.parent_key not in by_key:
                flag('missing_parent', p.parent_key, product_key=p.product_key, expression=p.expression)
            if not p.expression.strip() or re.search(r'[+\-]\s*$', p.expression):
                flag('incomplete_expression', p.expression, product_key=p.product_key)
        prep = _get_rule_prep(db, rule)
        selections = []
        for variant in (0, 1):
            selected = representative(rule, prep, variant)
            if selected is not None and selected not in selections:
                selections.append(selected)
        if not selections:
            flag('no_representative_found', 'No legal sample found within bounded search; not proof of an empty class')
        for adduct in adducts:
            ai = db.adduct_ions.get(adduct)
            if ai is None:
                flag('undefined_adduct', adduct)
                continue
            active = []
            for pi_idx, p in enumerate(products):
                if p.charge * ai.charge < 0:
                    continue
                allowed = _normalized_ion_filter(p.ion_filter)
                if allowed and adduct not in allowed:
                    continue
                parent = by_key.get(p.parent_key)
                if parent and parent.ion_filter:
                    parent_tokens = {t if t.startswith(('+', '-')) else '+' + t for t in tokens(parent.ion_filter)}
                    if parent_tokens and adduct not in parent_tokens:
                        continue
                active.append(pi_idx)
                active_any.add(pi_idx)
            if not active:
                flag('no_static_products', adduct, adduct=adduct)
            for sample, selected in enumerate(selections, 1):
                candidate = _candidate_from_selection(rule=rule, prep=prep, selected=selected,
                    adduct=ai, adduct_mass=parse_formula(ai.formula).exact_mass(), include_formula=True)
                if candidate is None:
                    flag('candidate_materialization_failed', repr(selected), adduct=adduct, sample=sample)
                    continue
                observer = Observer()
                try:
                    score_rule_by_ms2(rule, (), 8.0, 0.0, ai,
                        variables=candidate.variables_formula,
                        variables_smiles=candidate.variables_smiles,
                        variables_mass=candidate.variables_mass,
                        variables_sub_key=candidate.variables_sub_key,
                        candidate_smiles=candidate.smiles, evidence_observer=observer)
                except Exception as exc:
                    flag('numeric_evaluation_exception', str(exc), adduct=adduct, sample=sample)
                    continue
                generated = {t['pi_index'] for t in observer.targets}
                for pi_idx in set(active) - generated:
                    p = products[pi_idx]
                    if p.sub_key_filter:
                        choices=[s.strip().rsplit('@',1) for s in p.sub_key_filter.split(';') if s.strip()]
                        if not any(len(choice)==2 and candidate.variables_sub_key.get(choice[1])==choice[0] for choice in choices):
                            continue  # Deliberately inapplicable to this member.
                    ctx = ExprContext(adduct_ion=ai,variables=candidate.variables_formula,
                        variables_smiles=candidate.variables_smiles,variables_mass=candidate.variables_mass,
                        source_atoms=_precursor_source_atoms(candidate.smiles,ai))
                    mass = _try_eval_expression_to_mass(p.expression,ctx)
                    inapplicable = mass is not None and _direct_expression_is_impossible(p.expression,ctx,mass)
                    flag('atom_inapplicable_product' if inapplicable else 'active_expression_no_target',
                         'Skipped for this structure: negative or unavailable heavy atoms; valid members remain eligible' if inapplicable else p.expression,
                         expression=p.expression, adduct=adduct, sample=sample,
                         product_key=p.product_key, product_index=pi_idx)
                molecular_mzs = [ion_mz_from_neutral_mass(candidate.neutral_mass + parse_formula(a.formula).exact_mass(), a.charge)
                                 for a in db.adduct_ions.values() if a.charge * ai.charge > 0
                                 and (is_intact_ion_key('M'+a.ion_key) or a.ion_key=='+M')]
                molecular_mzs.append(candidate.precursor_mz)
                useful = []
                for t in observer.targets:
                    mz = t['theoretical_mz']; p = products[t['pi_index']]
                    named = db.adduct_ions.get(p.product_key[1:]) if p.product_key.startswith('M') else None
                    if named is not None:
                        expected = ion_mz_from_neutral_mass(candidate.neutral_mass + parse_formula(named.formula).exact_mass(), named.charge)
                        if abs(mz - expected) > 0.002:
                            flag('molecular_ion_label_mass_mismatch',
                                 f'label implies {expected:.8f}, expression gives {mz:.8f}; delta {mz-expected:+.8f} Da',
                                 adduct=adduct, sample=sample, product_key=p.product_key, expression=p.expression)
                    if not math.isfinite(mz) or mz <= 0:
                        flag('nonpositive_or_nonfinite_mz', str(mz), adduct=adduct, sample=sample, product_key=p.product_key)
                    if mz * abs(p.charge or 1) > candidate.precursor_mz * abs(ai.charge) + 0.01:
                        flag('product_ion_mass_above_precursor', f'{mz:.8f} product m/z vs {candidate.precursor_mz:.8f} precursor; charges {p.charge}/{ai.charge}',
                             adduct=adduct, sample=sample, product_key=p.product_key)
                    molecular = any(abs(mz - m) < 1e-5 for m in molecular_mzs)
                    if not molecular and mz > 0:
                        useful.append(t)
                    targets_out.append(dict(**identity, adduct=adduct, sample=sample,
                        chains=dict(candidate.variables_sub_key), precursor_mz=candidate.precursor_mz,
                        formula=candidate.formula, product_index=t['pi_index'], product_key=p.product_key,
                        product_mz=mz, charge=p.charge, category=p.category, expression=p.expression,
                        is_intact_molecular_ion=molecular, refs=sorted(refs(p.expression))))
                path = dict(**identity, adduct=adduct, sample=sample, chains=dict(candidate.variables_sub_key),
                    precursor_mz=candidate.precursor_mz, formula=candidate.formula,
                    static_product_count=len(active), evaluated_target_count=len(observer.targets),
                    unique_mz_count=len({round(t['theoretical_mz'], 7) for t in observer.targets}),
                    non_molecular_target_count=len(useful),
                    direct_single_site_coverage=sorted({s for t in useful for s in refs(products[t['pi_index']].expression)
                                                       if len(refs(products[t['pi_index']].expression)) == 1}),
                    product_keys=[t['product_key'] for t in observer.targets])
                paths.append(path)
                if not observer.targets:
                    flag('no_evaluated_targets', 'All active expressions failed for this legal sample', adduct=adduct, sample=sample)
                elif not useful:
                    flag('molecular_ions_only', 'Only intact/adduct-switched/de-adducted molecular ions', adduct=adduct, sample=sample)
                if len(sites) > 1 and useful and not any(refs(products[t['pi_index']].expression) for t in useful):
                    flag('fixed_fragments_only_multichain', 'No non-molecular fragment depends on any chain', adduct=adduct, sample=sample)
        for pi_idx in set(range(len(products))) - active_any:
            p = products[pi_idx]
            flag('unreachable_product', 'No declared adduct survives product polarity/filter and immediate parent filter',
                 product_key=p.product_key, product_index=pi_idx, ion_filter=p.ion_filter, expression=p.expression)
        if number % 100 == 0:
            print(f'audited {number}/{len(db.lipid_ion_conditions)} rules', flush=True)

    metadata = dict(library=str(library.resolve()), sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
        engine_sha256=hashlib.sha256((ROOT/'LipidExplorer/ms2_match.py').read_bytes()).hexdigest(),
        utc_time=datetime.now(timezone.utc).isoformat(), rule_count=len(inventories),
        rule_adduct_pairs=len(ranges), adduct_definitions=len(db.adduct_ions),
        fragment_definitions=sum(len(r.product_ions) for r in db.lipid_ion_conditions),
        evaluated_rule_adduct_samples=len(paths), numeric_targets=len(targets_out),
        limitations='Up to two legal representative structures per rule. Structural/numeric checks do not establish chemical validity, sensitivity or specificity. Duplicate flags are not independent defects.',
        issue_counts=dict(Counter(row['kind'] for row in issues)))
    output.mkdir(parents=True, exist_ok=True)
    for name, data in [('summary', metadata), ('issues', issues), ('paths', paths), ('inventory', inventories), ('targets', targets_out)]:
        (output / f'{name}.json').write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')
        if isinstance(data, list):
            write_csv(output / f'{name}.csv', data)
    print(json.dumps(metadata, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', type=Path, default=ROOT / 'libraryadd.xml')
    parser.add_argument('--output', type=Path, default=ROOT / 'LipidExplorer/docs/validation/library_20260930')
    args = parser.parse_args()
    audit(args.library, args.output)
