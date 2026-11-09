#!/usr/bin/env python3
"""Audit benchmark changes and experimental support without mixing simulations."""
import json
import sys
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from audit_library_coverage import write_csv
F=ROOT/'LipidExplorer/docs/validation/library_path_closure_20261002'
B=ROOT/'LipidExplorer/docs/validation/library_further_paths_20261002/regression_final'

def load(p):return json.loads(p.read_text())

def main():
    before={r['id']:r for r in load(B/'benchmark_rows.json')}
    after={r['id']:r for r in load(F/'regression_final/benchmark_rows.json')}
    assert before.keys()==after.keys() and len(after)==860
    changes=load(F/'changes.json')
    edited={(r['rule_number']-1,r['product_key']) for r in changes if 'independent_acylium_mass' in r}
    rows=[];all_hits=[];ranks=[];false_class_hits=[];annotation_levels=Counter();top1_levels=Counter()
    for sid,a in sorted(after.items()):
        b=before[sid]
        br=load(B/'predictions'/(sid+'.json'))
        ar=load(F/'regression_final/predictions'/(sid+'.json'))
        assert ar['dataset_sha256']==br['dataset_sha256']
        assert ar['engine_sha256']==br['engine_sha256']
        top=ar.get('prediction',{}).get('results',[])[:1]
        level=top[0].get('details',{}).get('annotation_level') if top else 'no_candidate'
        annotation_levels[level]+=1
        if a.get('class_rank')==1:top1_levels[level]+=1
        row=dict(id=sid,reference_name=a['name'],reference_class=a['expected_classes'][0],
            before_class=b.get('top_class'),after_class=a.get('top_class'),
            before_identity=b.get('top_identity'),after_identity=a.get('top_identity'),
            before_class_rank=b.get('class_rank'),after_class_rank=a.get('class_rank'),
            before_adduct=b.get('top_adduct'),after_adduct=a.get('top_adduct'),
            before_score=b.get('top_score'),after_score=a.get('top_score'))
        changed=any(row['before_'+x]!=row['after_'+x] for x in ['class','identity','adduct','class_rank'])
        score_changed=abs((row['before_score'] or 0)-(row['after_score'] or 0))>1e-10
        row.update(top_identity_or_rank_changed=changed,top_score_changed=score_changed)
        if changed or score_changed:rows.append(row)
        if b.get('class_rank')!=a.get('class_rank'):ranks.append(row)
        for candidate in ar['prediction'].get('results',[]):
            details=candidate.get('details',{});index=details.get('rule_local_index')
            for hit in details.get('matched',[]):
                if (index,hit['product_key']) not in edited:continue
                r=dict(id=sid,reference_name=a['name'],reference_class=row['reference_class'],
                    candidate_rank=candidate['rank'],candidate_class=candidate['class_key'],
                    candidate_name=candidate['name'],rule_number=index+1,
                    product_key=hit['product_key'],observed_mz=hit['observed_mz'],
                    theoretical_mz=hit['theoretical_mz'],ppm=hit['ppm_error'],
                    candidate_class_matches_reference=candidate['class_key'] in a['expected_classes'])
                all_hits.append(r)
                if not r['candidate_class_matches_reference']:false_class_hits.append(r)
    write_csv(F/'real_860_changes.csv',rows)
    write_csv(F/'real_860_rank_changes.csv',ranks)
    write_csv(F/'real_acylium_matches.csv',all_hits)
    write_csv(F/'real_acylium_cross_class_matches.csv',false_class_hits)
    summary=dict(real_spectra=860,paired_same_engine_and_dataset=True,
        before_metrics=load(B/'benchmark_summary.json')['groups']['all'],
        after_metrics=load(F/'regression_final/benchmark_summary.json')['groups']['all'],
        changed_top_identity_adduct_or_rank=sum(r['top_identity_or_rank_changed'] for r in rows),
        changed_top_score=sum(r['top_score_changed'] for r in rows),
        expected_class_top1_gained=sum(b.get('class_rank')!=1 and after[k].get('class_rank')==1 for k,b in before.items()),
        expected_class_top1_lost=sum(b.get('class_rank')==1 and after[k].get('class_rank')!=1 for k,b in before.items()),
        corrected_acylium_matches=len(all_hits),spectra_with_corrected_acylium=len({r['id'] for r in all_hits}),
        corrected_acylium_reference_class_matches=len(all_hits)-len(false_class_hits),
        corrected_acylium_cross_class_matches=len(false_class_hits),
        corrected_acylium_reference_class_spectra=len({r['id'] for r in all_hits if r['candidate_class_matches_reference']}),
        top_candidate_annotation_levels=dict(annotation_levels),
        class_top1_annotation_levels=dict(top1_levels),
        reference_classes_with_corrected_acylium=dict(Counter(r['reference_class'] for r in all_hits if r['candidate_class_matches_reference'])),
        limitations='Candidate/ion matches are not independent samples. An acylium peak is shared by many lipids; cross-class matches are counted explicitly. Reference-class agreement does not establish correct chains, adduct, sn positions, or population-level accuracy. Scores unchanged in code; rule corrections can change ranking.')
    # Verify interpretation of every synthetic challenge, separately from
    # the experimental class-retrieval metrics.
    synth=[]
    for p in sorted((F/'synthetic/after/predictions').glob('*.json')):
        j=load(p);ref=j['reference'];results=j.get('prediction',{}).get('results',[])
        own=[r for r in results if r.get('details',{}).get('rule_local_index')==ref['reference_rule']-1 and r['adduct']==ref['expected_adduct']]
        diag=ref['independent_diagnostic_mz']
        observed_diagnostic_hits=[];unsupported=[]
        for r in own:
            for hit in r['details'].get('matched',[]):
                if abs(hit['observed_mz']-ref['payload']['precursor_mz'])<=ref['payload']['precursor_mz']*8e-6:continue
                observed_diagnostic_hits.append(hit['product_key'])
            level=r['details'].get('annotation_level')
            if not diag or ref['challenge']=='precursor_only':
                if level!='precursor_candidate':unsupported.append(level)
        synth.append(dict(id=ref['id'],rule_number=ref['reference_rule'],adduct=ref['expected_adduct'],
            challenge=ref['challenge'],independent_diagnostic_count=len(diag),
            expected_rule_in_top10=bool(own),nonprecursor_product_hits=sorted(set(observed_diagnostic_hits)),
            annotations=sorted({r['details'].get('annotation_level') for r in own}),
            unsupported_precursor_only_annotation=unsupported,experimental=False))
    write_csv(F/'synthetic_pipeline_checks.csv',synth)
    summary['synthetic_pipeline']=dict(records=len(synth),experimental=False,
        precursor_only_overannotations=sum(bool(r['unsupported_precursor_only_annotation']) for r in synth),
        clean_or_jitter_diagnostic_cases=sum(r['challenge'] in ['clean','jitter_1ppm'] and r['independent_diagnostic_count']>0 for r in synth),
        clean_or_jitter_reference_rule_found=sum(r['challenge'] in ['clean','jitter_1ppm'] and r['independent_diagnostic_count']>0 and r['expected_rule_in_top10'] for r in synth),
        shifted_diagnostic_cases=sum(r['challenge']=='shift_20ppm' and r['independent_diagnostic_count']>0 for r in synth),
        shifted_cases_with_nonprecursor_hits=[r['id'] for r in synth if r['challenge']=='shift_20ppm' and r['nonprecursor_product_hits']])
    (F/'regression_comparison.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
