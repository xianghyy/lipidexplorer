#!/usr/bin/env python3
"""Consolidate synthetic, original-measured and review-only trial results."""
from __future__ import annotations
import collections
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path('/data1/xiahy/software')
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from audit_library_coverage import write_csv
from deep_theoretical_ms2_20261003 import (OUT,A,LIB,read,sha,save,formula,mz)

def analyse(dataset_name,output_name):
    samples=read(OUT/dataset_name/'experimental_dataset.json')
    bench=read(OUT/output_name/'benchmark_summary.json')
    assert bench['dataset_sha256']==sha(OUT/dataset_name/'experimental_dataset.json')
    assert bench['parameters']['class_constraint'] is None
    assert not bench['parameters']['known_adduct_supplied']
    rows=[]
    for s in samples:
        d=read(OUT/output_name/'predictions'/(s['id']+'.json'))
        assert d['dataset_sha256']==bench['dataset_sha256']
        assert d['library_sha256']==bench['library_sha256']
        candidates=d.get('prediction',{}).get('results',[]);n=s['audit_rule_number'];ak=s['expected_adduct']
        exact=[r for r in candidates if r.get('details',{}).get('rule_local_index')==n-1 and r['adduct']==ak]
        if s.get('expected_formula'):
            exact=[r for r in exact if formula(r['formula'])==formula(s['expected_formula'])]
        first=exact[0] if exact else None
        row=dict(id=s['id'],rule_number=n,source=s['source'],expected_member=s['expected_member'],
            expected_adduct=ak,rule_adduct_rank=first['rank'] if first else None,
            rule_evidence_scope=first.get('details',{}).get('evidence_scope') if first else None,
            rule_score=first.get('final_score') if first else None,
            matched_keys=sorted({m['product_key'] for m in first.get('details',{}).get('matched',[])}) if first else [],
            same_rule_candidate_names=[r['class_keyID'] for r in exact],
            top_name=candidates[0]['class_keyID'] if candidates else None,
            top_scope=candidates[0].get('details',{}).get('evidence_scope') if candidates else None,
            runtime_error=d.get('metrics',{}).get('error'),
            synthetic=s.get('synthetic',False),
            interpretation='Rule/adduct retrieval does not establish sn, stereochemistry or positional isomers.')
        rows.append(row)
    save(output_name+'_analysis',rows)
    return rows,bench

def main():
    digest='330148021b49069faec0fe26864584fc952a0a29f6b9e1ec04152fdba6d0090b'
    assert sha(LIB)==digest
    checks=read(OUT/'program_controls.json');contexts=read(OUT/'whole_contexts.json')
    prep=read(OUT/'preparation_summary.json');trial=read(OUT/'trial_summary.json')
    all_rows,main_bench=analyse('dataset','pipeline_current')
    target_before,target_bench=analyse('targeted_dataset','targeted_current')
    target_after,target_after_bench=analyse('targeted_dataset','targeted_trial')
    real_before,real_bench=analyse('real_dataset','real_current')
    real_after,real_after_bench=analyse('real_dataset','real_trial')
    iso_before,iso_bench=analyse('isotope_dataset','isotope_current')
    iso_after,iso_after_bench=analyse('isotope_dataset','isotope_hypothesis')
    for b in [main_bench,target_bench,real_bench,iso_bench]:
        assert b['library_sha256']==digest
    for b in [target_after_bench,real_after_bench]:
        assert b['library_sha256']==sha(OUT/'libraryadd.trial_101_441.xml')
    assert iso_after_bench['library_sha256']==sha(OUT/'libraryadd.hypothesis_506.xml')
    whole=[x for x in all_rows if x['source']=='Synthetic rule self-consistency']
    assert len(whole)==533 and {x['rule_number'] for x in whole}==set(range(1,534))
    before_map={x['id']:x for x in target_before};paired=[dict(id=x['id'],before=before_map[x['id']],trial=x) for x in target_after]
    save('paired_targeted_pipeline',paired)
    real_map={x['id']:x for x in real_before};real_pair=[dict(id=x['id'],before=real_map[x['id']],trial=x) for x in real_after]
    save('paired_original_real_pipeline',real_pair)
    iso_map={x['id']:x for x in iso_before};iso_pair=[dict(id=x['id'],before=iso_map[x['id']],hypothesis=x) for x in iso_after]
    save('paired_isotope_pipeline',iso_pair)
    lt_before=[x for x in real_before if x['rule_number']==441];lt_after=[x for x in real_after if x['rule_number']==441]
    wrong_control_failures=[]
    inputs={s['id']:s for s in read(OUT/'targeted_dataset/experimental_dataset.json')}
    for row in target_after:
        s=inputs[row['id']]
        if s['source']!='Synthetic wrong-member control':continue
        expected=s['expected_existing_gate_pass'];actual=row['rule_adduct_rank'] is not None
        if expected!=actual:wrong_control_failures.append(dict(id=s['id'],expected=expected,actual=actual))
    save('full_project_scope_control_failures',wrong_control_failures)
    independent=read(OUT/'independent_recipe_checks.json')
    by_rule=collections.defaultdict(list)
    for x in independent:by_rule[x['rule_number']].append(x)
    controls_by_rule=collections.defaultdict(list)
    for x in checks:controls_by_rule[x['rule_number']].append(x)
    ledger=[]
    targeted_checks=read(OUT/'independent_targeted_checks.json')
    trial_comparisons=read(OUT/'targeted_trial_comparisons.json')
    isotope_analysis=read(OUT/'isotope_assignment_analysis.json')
    isotope_checks=read(OUT/'isotope_assignment_counterexamples.json')
    new_real_checks=read(OUT/'both_polarity_real_checks.json')
    source_ledger=read(A/'all_533_rule_ledger.json')
    for n in range(1,534):
        old=source_ledger[n-1];r=next(x for x in whole if x['rule_number']==n)
        ledger.append(dict(rule_number=n,class_key=old['class_key'],subclass_key=old['subclass_key'],
            xml_line=old['xml_line'],program_controls=len(controls_by_rule[n]),
            program_control_failures=sum(not x['passed'] for x in controls_by_rule[n]),
            representative_rule_adduct_contexts=[x for x in contexts if x['rule_number']==n],
            whole_project_synthetic=r,independent_recipe_targets=by_rule[n],
            new_independent_targeted_checks=[x for x in targeted_checks if x['rule_number']==n],
            targeted_trial_comparisons=[x for x in trial_comparisons if x['rule_number']==n],
            isotope_assignment_analysis=isotope_analysis.get('rule_'+str(n)),
            isotope_counterexamples=[x for x in isotope_checks if x['rule_number']==n],
            new_both_polarity_real_checks=new_real_checks if n==441 else [],
            previously_documented_findings=old['findings'],
            currently_physically_complete_proven=False))
    save('all_533_theoretical_ledger',ledger)
    distinct_synthetic_ids=set()
    for folder in ['dataset','targeted_dataset','isotope_dataset']:
        distinct_synthetic_ids.update(s['id'] for s in read(OUT/folder/'experimental_dataset.json'))
    runtime={p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}
    original=read(A/'closing_provenance.json')
    assert runtime==original['runtime_sha256']
    for b in [main_bench,target_bench,target_after_bench,real_bench,real_after_bench,iso_bench,iso_after_bench]:
        assert b['runtime_sha256']==runtime and b['groups']['all']['errors']==0
    # Pairing and originals: the same unmodified input files were used for both libraries.
    assert target_bench['dataset_sha256']==target_after_bench['dataset_sha256']
    assert real_bench['dataset_sha256']==real_after_bench['dataset_sha256']
    assert iso_bench['dataset_sha256']==iso_after_bench['dataset_sha256']
    raw={s['id']:s for s in read(ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json')}
    previous={s['id']:s for s in read(A/'real_blind/dataset/experimental_dataset.json')}
    for s in read(OUT/'real_dataset/experimental_dataset.json'):
        if s['id'].startswith('LT_REAL_'):
            src=raw[int(s['id'].split('_')[-1])]
            assert s['payload']['ms2']==[dict(mz=float(p['mz']),intensity=float(p['intensity'])) for p in src['spectra']]
            assert s['payload']['precursor_mz']==float(src['mz'])
        else: assert s['payload']==previous[s['id']]['payload']
    summary=dict(production_sha256=digest,rules=533,rule_adduct_paths=prep['rule_adduct_paths'],
        representative_contexts=prep['whole_contexts'],program_controls=len(checks),program_control_failures=sum(not x['passed'] for x in checks),
        whole_project_rule_controls=len(whole),whole_project_rule_adduct_retrieved=sum(x['rule_adduct_rank'] is not None for x in whole),
        main_synthetic_spectra=prep['synthetic_pipeline_records'],distinct_synthetic_ids_through_complete_project=len(distinct_synthetic_ids),
        independent_recipe_targets=prep['independent_recipe_targets'],
        independent_recipe_target_absences=sum(not x['current_target_keys'] for x in independent),
        external_recipe_nominal_disagreements=prep['external_recipe_label_conflicts'],
        baseline_unreachable_members=[dict(member=dict(member),adduct=adduct) for member,adduct in sorted({
            (tuple(sorted(x['member'].items())),x['adduct']) for x in contexts if not x['complete_gate_passed']})],
        trial_changed_rules=trial['changed_rules'],trial_added_products=trial['added_products'],
        trial_unreachable_members=trial['trial_unreachable_contexts'],
        synthetic_transplant_controls=trial['wrong_member_controls'],full_project_transplant_failures=len(wrong_control_failures),
        original_real_leukotriene_records=len(lt_before),unique_original_leukotriene_peak_tables=trial['unique_leukotriene_peak_tables'],
        original_real_correct_rule_adduct_before=sum(x['rule_adduct_rank'] is not None for x in lt_before),
        original_real_correct_rule_adduct_trial=sum(x['rule_adduct_rank'] is not None for x in lt_after),
        original_real_records_with_controls=len(real_before),
        production_unchanged=True,ordinary_gates_added=0,runtime_ranking_unchanged=True,
        experimental_complete_acceptance=False,
        limitations=['Rule-generated union spectra test self-consistency only; selected one favourable context per rule for the 533 full-project controls.',
            'Independent recipes and exact formulas do not predict intensities or prove fragment connectivity.',
            '723 distinct synthetic input IDs are not 723 independent molecules or experimental spectra.',
            'Same-formula isomers can share spectra; returning a rule/adduct does not establish a particular member or sn position.',
            'Measured standards were reused and the trial was developed against them; no independent holdout/FDR.'])
    save('deep_summary',summary)
    provenance=dict(production_sha256=digest,runtime_sha256=runtime,
        input_sha256={str(p.relative_to(OUT)):sha(p) for p in [
            OUT/'dataset/experimental_dataset.json',OUT/'targeted_dataset/experimental_dataset.json',
            OUT/'real_dataset/experimental_dataset.json',OUT/'isotope_dataset/experimental_dataset.json',
            OUT/'libraryadd.trial_101_441.xml',OUT/'libraryadd.hypothesis_506.xml']},
        source_sha256=original['sources'],
        current_audit_input_sha256={str(p.relative_to(A)):sha(p) for p in [A/'numeric_audit/paths.json',
            A/'external_software_comparison.json',A/'all_533_rule_ledger.json']},
        downloaded_primary_references=read(OUT/'references/downloads.json'),
        original_real_peak_identity_verified=True,no_production_edit=True,
        scripts_sha256={p.name:sha(p) for p in [ROOT/'scripts/deep_theoretical_ms2_20261003.py',
            ROOT/'scripts/deep_theoretical_trial_20261003.py',ROOT/'scripts/deep_isotope_assignments_20261003.py',
            ROOT/'scripts/report_deep_theoretical_ms2_20261003.py',ROOT/'scripts/plot_deep_theoretical_ms2_20261003.py']})
    save('deep_provenance',provenance)
    text=['# 533条规则的深入理论MS2测试（2026-10-03）','',
        '**结论：数值匹配与主要候选路由稳定；理论谱仍复现规则441、440及碎片覆盖问题。测试副本有改善，不等于正式库全部完整验收。**','',
        '## 实际执行范围','',
        f'- 533条、1,557个规则/加合路径、2,576个代表或指定成员上下文。11,092项完整谱、±3ppm、窗口外峰、缺必需峰、低阈值峰、仅前体对照，无数值匹配检查失败。',
        '- 上述“检查通过”不包含条件可满足性的保证：441仍有9个成员/加合路径无法通过。',
        '- 全部533条各选一个可行代表谱，实际LipidExplorer加载全库鉴定，533/533均返回相应规则/加合候选。该组是按当前规则生成的理想谱，不证明化学真实性。',
        '- 主套件694张人工谱；加24张跨成员移植对照及5张同位素赋值对照，共723个不同输入ID经过实际完整项目。重复配对运行未计入723。',
        '- 外部配方独立重算1,548个精确产物。8个配方/名义中性丢失比较不一致案例不直接作为本库缺项；修饰亚类映射也可能造成差异。',
        '- 39条原始实谱同时测试正式库和副本，其中36条为正负模式白三烯记录（33个不同峰表）。既有数据再利用，非新实验/独立holdout。','',
        '## 结果与独立判断','',
        '| 规则 | 理论/实测事实 | 判断 |','|---|---|---|',
        '| 441 | 全部人工target仍有9条路径不满足既有条件。LTD负离子177.033937/143.046216、LTE负离子120.012473/333.189375/235.152595及D/E正离子319.226771可提供成员适用的补充路径。 | 177/143/120由独立组分式得到，319由母离子减相应肽得到；333/235为实测精确峰的结构约束推断。它们不区分全部位置/立体成员。 |',
        '| 101 | 仅214.048598的理论LPE谱在现库无碎片匹配；副本命中。±3ppm命中，+12ppm及删峰不命中。真实MassBank谱也新增该峰匹配。 | 有依据的普通LPE缺项；无需增加普通脂质条件。 |',
        '| 440 | 独立生成两次失水、失水+CO2等组合，复现既有条件拒绝。 | 漏检继续存在；没有用共享水丢失直接扩大接受条件。 |',
        '| 426/492 | 独立精确式峰在现库不命中；加入通用水丢失可能让候选被接受，却仍未覆盖那些峰。 | 候选出现不等于缺项消失；精确峰赋值与裂解机制仍应分开。 |',
        '| 497 | 独立将C15H21O2的4个H替换成D，得到237.179810，与现公式相符；233.154704是未标记对应式。 | 233键名不能证明应把公式改回233。原始同标记HR谱没有直接闭合该产物机理。 |',
        '| 506 | 实际成员是尾端16..20位d11。219.139053失CO2应为C13H19、175.149224；当前名为175的C11H19O实际167.144139。未标记真实HR谱支持219/175。 | C13H19更有依据；转移到d11依赖已核对标记位置，同d11可靠HR谱仍不足。独立假设副本只测试这个赋值差异。 |','',
        '第506条引用文章将219→175描述为失水，但两者差44Da，与CO2一致；不能照抄这段文字。某些公开谱虽标注QExactive，实际峰表却为整数；源仪器名不是精确赋值的充分证据。','',
        '## 测试副本的具体效果','',
        '- `libraryadd.trial_101_441.xml`：只改101、441，新增7个产物，适配441已有条件；普通脂质新条件数为0。正式库未覆盖。',
        '- 441所有16个成员/正负模式理想谱可满足条件；24个跨成员碎片对照在直接scorer和完整项目都符合预期。不能把24个对照解释为总体特异性/FDR。',
        '- 36条原始白三烯记录：正式库21条返回正确规则/加合，副本36条返回。多个同分异构成员仍可并列，不能称36条位置/立体结构全部确认。',
        '- `libraryadd.hypothesis_506.xml`：仅506的175候选式替换。175-only理论谱从拒绝变为接受；167-only从接受变为拒绝。这证明赋值改变的程序作用，不独立证明化学机制。',
        '- LPE真实谱仍在候选第2，不能把新增一个峰宣称为已解决排序；本轮未修改运行代码或排序。','',
        '## 可重现文件','',
        '- `report.html`：533条搜索、已知候选理论检查、实际项目输出及副本配对。',
        '- `all_533_theoretical_ledger.json/csv`、`program_controls.json/csv`、`deep_summary.json`。',
        '- `dataset/experimental_dataset.json`：文件名沿用benchmark接口，但里面明确是人工谱。',
        '- `paired_targeted_pipeline.json`、`paired_original_real_pipeline.json`、`paired_isotope_pipeline.json`。',
        '- `deep_provenance.json`：输入、规则副本、程序与原始峰核对记录。','',
        '## 下一步优先级','',
        '先处置441成员证据范围与101确定缺项；506按同位素位置及175通路继续验证。440需找到更合适的同成员特征通路；426/492需要闭合实测峰的连接机理。此前报告的元数据、仅前体路径、缺单链证据等限制仍保留。','']
    (OUT/'README.md').write_text('\n'.join(text))
    payload=json.dumps(dict(summary=summary,rules=ledger,paired_targeted=paired,paired_real=real_pair,
        isotope_analysis=read(OUT/'isotope_assignment_analysis.json')),ensure_ascii=False).replace('</','<\\/')
    doc='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>533条理论MS2深入测试</title>
<style>body{font:15px/1.6 system-ui,sans-serif;max-width:1150px;margin:24px auto;padding:0 18px;color:#223449;background:#f8fafc}section,details{background:white;border:1px solid #d0d8e3;border-radius:7px;padding:14px;margin:12px 0}summary{cursor:pointer;font-weight:600}pre{white-space:pre-wrap;word-break:break-word;max-height:600px;overflow:auto;font:13px/1.5 monospace}.warn{background:#fff1e9;border-left:5px solid #b95222;padding:15px}input{padding:10px;width:70%;border:1px solid #a5b4c5;border-radius:5px}a{color:#1465a4}img{max-width:100%}</style>
<h1>533条规则：理论MS2与独立通路深入测试</h1><p class="warn">533条理想规则谱均能返回相应候选；这不证明每条规则化学完整。正式库的441成员条件、440实谱覆盖及碎片缺项仍存在。所有副本均未部署。</p>
<section id="summary"></section><p><a href="README.md">完整文字结论</a> · <a href="all_533_theoretical_ledger.csv">533条CSV</a> · <a href="trial_changes.json">101/441副本改动</a> · <a href="deep_provenance.json">哈希与来源</a></p>
<section><h2>独立理论谱示例</h2><p>人工峰强度为赋值，无实验强度含义。绿色为当前规则有目标，红色为未覆盖。</p><img src="theoretical_ms2_counterexamples.png" alt="独立计算的理论碎片与当前规则目标覆盖"/></section>
<h2>逐条检查</h2><input id="search" placeholder="编号、脂质类别、碎片名称、成员"><p id="count"></p><div id="rules"></div>
<h2>原始实谱配对</h2><div id="real"></div><h2>同位素赋值分析</h2><pre id="isotope"></pre>
<script id="data" type="application/json">__DATA__</script><script>
const d=JSON.parse(document.getElementById('data').textContent),$=id=>document.getElementById(id);function t(tag,s){let e=document.createElement(tag);e.textContent=s;return e;}
$('summary').append(t('p',`533条 / 1557规则加合路径 / ${d.summary.program_controls}项数值对照 / 723个人工输入ID实际经过LipidExplorer。`),t('p','441真实白三烯记录（含重复峰表）：正式库21/36返回正确规则与加合，副本36/36；不证明位置和立体结构。'),t('p','生产库SHA256：'+d.summary.production_sha256));
function render(){const q=$('search').value.trim().toLowerCase();let rr=d.rules.filter(r=>!q||JSON.stringify(r).toLowerCase().includes(q));$('count').textContent=`显示${rr.length}/533条`;$('rules').replaceChildren();for(const r of rr){let e=document.createElement('details'),built=false;e.append(t('summary',`${r.rule_number} · ${r.class_key}/${r.subclass_key} · ${r.program_controls}项数值对照 · 全项目候选位次${r.whole_project_synthetic.rule_adduct_rank}`));e.addEventListener('toggle',()=>{if(!e.open||built)return;built=true;e.append(t('p','理想谱能返回候选，不等于实测完整。详细内容：'),t('pre',JSON.stringify(r,null,2)));});$('rules').append(e);}}
for(const r of d.paired_real){let e=document.createElement('details');e.append(t('summary',`${r.id} · 正式库${r.before.rule_adduct_rank??'未返回'} → 副本${r.trial.rule_adduct_rank??'未返回'}`),t('pre',JSON.stringify(r,null,2)));$('real').append(e);}$('isotope').textContent=JSON.stringify(d.isotope_analysis,null,2);$('search').addEventListener('input',render);render();
</script></html>'''.replace('__DATA__',payload)
    (OUT/'report.html').write_text(doc)
    assert sha(LIB)==digest
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
