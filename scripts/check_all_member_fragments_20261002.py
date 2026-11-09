#!/usr/bin/env python3
"""Exercise every legal single-site substitution through the real MS2 engine.

Two bounded reference contexts are used; this is not a Cartesian enumeration
and does not establish chemical identity or experimental fragmentation.
"""
from pathlib import Path
from collections import Counter
import argparse
import hashlib
import json
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
from audit_library_coverage import representative, Observer, tokens, write_csv
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _candidate_from_selection, _selection_composition_allowed
from LipidExplorer.ms2_match import score_rule_by_ms2
from LipidExplorer.formula import parse_formula


def run(library, output, start_rule=1, end_rule=533):
    output.mkdir(parents=True, exist_ok=True)
    library_hash=hashlib.sha256(library.read_bytes()).hexdigest()
    db = load_database_condition(str(library))
    rows, flags, seen_flags = [], [], set()
    totals = Counter()

    def flag(kind, n, adduct, key, **detail):
        signature = (kind, n, adduct, key)
        if signature in seen_flags: return
        seen_flags.add(signature)
        flags.append(dict(kind=kind, rule_number=n, adduct=adduct, product_key=key, **detail))

    for n, rule in enumerate(db.lipid_ion_conditions, 1):
        if not start_rule <= n <= end_rule:continue
        prep = _get_rule_prep(db, rule)
        contexts = [representative(rule, prep, i) for i in (0, 1)]
        contexts = [c for i,c in enumerate(contexts) if c is not None and c not in contexts[:i]]
        selections, skipped = {}, set()
        for base in contexts:
            selections[tuple(sorted(base.items()))] = (base, None)
            for site in prep.needed:
                for index in range(len(prep.options[site])):
                    selected = {**base, site:index}
                    if not _selection_composition_allowed(rule, prep, selected):
                        skipped.add((site,index)); continue
                    selections[tuple(sorted(selected.items()))] = (selected, site)
        stats = Counter(legal_contexts=len(selections), option_contexts_outside_sum_limits=len(skipped))
        for adduct_key in sorted(set().union(*(tokens(v) for v in rule.adduct_ion_conditions))):
            adduct = db.adduct_ions[adduct_key]
            loss_ref_values = {}
            for selected, changed_site in selections.values():
                candidate = _candidate_from_selection(rule=rule, prep=prep, selected=selected,
                    adduct=adduct, adduct_mass=parse_formula(adduct.formula).exact_mass(), include_formula=True)
                if candidate is None:
                    flag('candidate_not_materialized',n,adduct_key,'',selection=selected);continue
                observer = Observer()
                try:
                    score_rule_by_ms2(rule, (), 8., 0., adduct,
                        variables=candidate.variables_formula, variables_smiles=candidate.variables_smiles,
                        variables_mass=candidate.variables_mass, variables_sub_key=candidate.variables_sub_key,
                        candidate_smiles=candidate.smiles, evidence_observer=observer)
                except Exception as exc:
                    flag('runtime_exception',n,adduct_key,'',error=str(exc));continue
                stats['rule_adduct_contexts'] += 1
                stats['emitted_targets'] += len(observer.targets)
                for target in observer.targets:
                    product=rule.product_ions[target['pi_index']]
                    mz=target['theoretical_mz'];charge=product.charge
                    if mz*abs(charge)>candidate.precursor_mz*abs(adduct.charge)+.01:
                        flag('product_mass_above_source',n,adduct_key,product.product_key,
                             mz=mz,precursor_mz=candidate.precursor_mz,chains=candidate.variables_sub_key)
                    if abs(charge)>abs(adduct.charge):
                        flag('charge_increase_requires_evidence',n,adduct_key,product.product_key,
                             product_charge=charge,source_charge=adduct.charge)
                    lost = re.search(r'NL\[(R\d+)(?:OH)?\]',product.product_key)
                    if not lost or lost[1] not in selected: continue
                    site=lost[1]
                    context=(target['pi_index'],tuple((s,i) for s,i in sorted(selected.items()) if s!=site))
                    prior=loss_ref_values.get(context)
                    if prior and abs(prior[0]-mz)>1e-5:
                        flag('loss_label_retains_variable',n,adduct_key,product.product_key,
                            labelled_lost_site=site,first_mz=prior[0],second_mz=mz,
                            first_chains=prior[1],second_chains=candidate.variables_sub_key,
                            expression=product.expression,
                            interpretation='Review candidate: output changes with a substituent named as lost; labels can have legacy semantics')
                    else: loss_ref_values[context]=(mz,dict(candidate.variables_sub_key))
        totals.update(stats)
        rows.append(dict(rule_number=n,class_key=rule.class_key,subclass_key=rule.subclass_key,
                         **stats,flag_count=sum(f['rule_number']==n for f in flags)))
        if n%25==0:print(f'{n}/533 contexts={totals["rule_adduct_contexts"]} targets={totals["emitted_targets"]} flags={len(flags)}',flush=True)
    assert hashlib.sha256(library.read_bytes()).hexdigest()==library_hash,'Library changed during validation'
    summary=dict(library=str(library),library_sha256=library_hash,
        engine_sha256=hashlib.sha256((ROOT/'LipidExplorer/ms2_match.py').read_bytes()).hexdigest(),
        rules=len(rows),reviewed_rule_range=[start_rule,end_rule],counts=dict(totals),flag_counts=dict(Counter(f['kind'] for f in flags)),
        limitation='Every legal one-site option in up to two chosen contexts; options outside both contexts are recorded as untested, not impossible. No complete Cartesian or experimental validation. Charge increase and label sensitivity are review flags, not automatic defects.')
    for name,data in [('summary',summary),('rules',rows),('flags',flags)]:
        (output/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2))
        if isinstance(data,list):write_csv(output/(name+'.csv'),data)
    print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--start-rule',type=int,default=1)
    parser.add_argument('--end-rule',type=int,default=533)
    args=parser.parse_args();run(args.library,args.output,args.start_rule,args.end_rule)
