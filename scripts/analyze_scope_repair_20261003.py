#!/usr/bin/env python3
"""Evaluate frozen predictions and deploy a verified chemical rule repair."""
import argparse
import collections
import copy
import hashlib
import html
import itertools
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from lxml import etree as E
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import build_rule_mz_ranges
from LipidExplorer.prediction import identify_record
from LipidExplorer.parallel_worker import process_single_rule_task
from LipidExplorer.cli import _parse_predict_input
from deep_theoretical_ms2_20261003 import score_case
from whole_rule_audit_20261003 import materialize,canonical
from audit_library_coverage import write_csv
import repair_remote_scope_20261003 as repair
import validate_remote_lipid_data_20261003 as harness

P=repair.P;PREV=repair.PREV;LIB=repair.LIB;STAGE=repair.STAGE
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,data):
    (P/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2))
    if isinstance(data,list):write_csv(P/(name+'.csv'),data)

def evaluate():
    summary=read(P/'staged/summary.json');changes=read(P/'changes.json')
    assert summary['records']==1837 and summary['errors']==0 and summary['library_sha256']==sha(STAGE)==changes['staged_sha256']
    runtime={p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}
    assert runtime==summary['runtime_sha256']==read(PREV/'identification_summary.json')['runtime_sha256']
    post={r['id'] for r in read(PREV/'postdeploy_replay_rows.json')}
    prior={r['id']:r for r in read(PREV/'corrected_evaluation_rows.json')}
    data=read(P/'dataset/experimental_dataset.json');db=load_database_condition(str(STAGE));rows=[]
    unordered={'PC','PE','PS','PG','PI','PA','DG','TG','CL','MGDG','DGDG','SQDG','DGTS','LBPA'}
    for s in data:
        contexts,issues=harness.infer_contexts(s,db);expected=set()
        for n,c in contexts:
            keys=sorted(c.variables_sub_key,key=lambda x:int(x[1:]) if x.startswith('R') and x[1:].isdigit() else -1)
            members=tuple(c.variables_sub_key[k] for k in keys)
            combos=set(itertools.permutations(members)) if s['expected_classes'][0] in unordered else {members}
            # Some OxFA keys have cosmetic prefixes. Accept them only if both
            # their normalized names and non-stereochemical acid graphs agree.
            if s['expected_classes'][0].startswith('Ox'):
                options=db.substituent_groups['OxFA'].substituents
                wanted=members[1].strip('_-');graph=canonical('O'+c.variables_smiles['R2'])
                combos={(members[0],o.sub_key) for o in options if o.sub_key.strip('_-')==wanted
                    and canonical('O'+o.left_structure)==graph}
            expected.update((n-1,f"{s['expected_classes'][0]}({'_'.join(m)})") for m in combos)
        def metrics(out):
            result=out['prediction']['results']
            def cls(r):return r['class_key'] in s['expected_classes']
            def csa(r):return cls(r) and r['adduct']==s['expected_adduct'] and r['subclass_key'] in s['expected_subclasses']
            def molecule(r):return csa(r) and (r['details']['rule_local_index'],r['class_keyID']) in expected
            def rank(test):return next((i for i,r in enumerate(result,1) if test(r)),None)
            return dict(class_rank=rank(cls),csa_rank=rank(csa),member_rank=rank(molecule),
                csa_fragment_supported=any(csa(r) and r['details']['evidence_scope']=='fragment_supported' for r in result),
                member_fragment_supported=any(molecule(r) and r['details']['evidence_scope']=='fragment_supported' for r in result),
                csa_before_display=any(c in s['expected_classes'] and sc in s['expected_subclasses'] and ak==s['expected_adduct']
                    for c,sc,ak,_ in out['csa_inventory']),
                top_identity=result[0]['class_keyID'] if result else None,actual_library_sha256=out['library_sha256'])
        oldpath=(PREV/'postdeploy/current/predictions' if s['id'] in post else PREV/'current/predictions')/(s['id']+'.json')
        old=read(oldpath);new=read(P/'staged/current/predictions'/(s['id']+'.json'))
        assert old['reference']['payload']==new['reference']['payload']==s['payload']
        assert new['library_sha256']==sha(STAGE)
        before=metrics(old);after=metrics(new)
        rows.append(dict(id=s['id'],name=s['reference_name'],source=s['source'],expected_class=s['expected_classes'][0],
            source_ether_alias=s.get('source_ether_alias'),expected_chains=s['expected_chains'],
            named_context_before=prior[s['id']]['expected_named_context_available'],named_context_after=bool(contexts),
            before=before,after=after,context_issues=issues,
            csa_removed=before['csa_rank'] is not None and after['csa_rank'] is None,
            member_removed=before['member_rank'] is not None and after['member_rank'] is None))
    save('paired_evaluation_rows',rows)
    groups={}
    for src in sorted({s['source'] for s in data}):
        part=[r for r in rows if r['source']==src]
        def counts(version):return dict(class_top20=sum(r[version]['class_rank'] is not None for r in part),
            csa_top20=sum(r[version]['csa_rank'] is not None for r in part),
            csa_before_display=sum(r[version]['csa_before_display'] for r in part),
            csa_fragment_supported=sum(r[version]['csa_fragment_supported'] for r in part),
            member_top20=sum(r[version]['member_rank'] is not None for r in part),
            member_fragment_supported=sum(r[version]['member_fragment_supported'] for r in part))
        groups[src]=dict(records=len(part),representable_before=sum(r['named_context_before'] for r in part),
            representable_after=sum(r['named_context_after'] for r in part),before=counts('before'),after=counts('after'))
    losses=[r for r in rows if r['csa_removed'] or r['member_removed']]
    save('display_regression_cases',losses)
    save('paired_evaluation_summary',dict(staged_sha256=sha(STAGE),main_real_records=len(rows),rules=534,
        groups=groups,csa_display_losses=sum(r['csa_removed'] for r in rows),member_display_losses=sum(r['member_removed'] for r in rows),
        runtime_sha256=runtime,inputs_unchanged=True,
        baseline_provenance='Frozen prior full run plus its 13 deployed CoQ replays. Original library hashes are preserved per prediction; prior CoQ impact proof identifies equivalence outside the new Q4/Q5 mass windows. All final staged spectra were executed anew.',
        metrics_definition='Returned Top20 class/subclass/adduct and named composition/member comparisons. Ordinary glycerolipid chain order is not an sn assertion; named OxFA aliases require name and non-stereochemical graph equality.',
        limitations=['Historical reference regression dataset, not a pristine holdout.','Labels for biological libraries and LipidSearch are annotations.',
            'Fragment-supported candidates are not equivalent to authenticated isomers or measured FDR.',
            'The prior and final staged runs use the same real project runtime, normal 10 ppm precursor and 8 ppm product settings, and unchanged diversity limits.']))
    print(json.dumps(dict(groups=groups,display_losses=len(losses)),ensure_ascii=False,indent=2))

def deploy():
    changes=read(P/'changes.json');paired=read(P/'paired_evaluation_summary.json');whole=read(P/'whole_library_numeric/validation_summary.json')
    options=read(P/'new_option_path_summary.json');synth=read(P/'synthetic/summary.json')
    assert paired['main_real_records']==1837 and paired['staged_sha256']==sha(STAGE)==changes['staged_sha256']
    assert whole['focused_failures']==whole['rdkit_structure_failures']==whole['negative_element_targets']==whole['unsupported_elemental_targets']==0
    assert options['failures']==0 and options['library_sha256']==sha(STAGE)
    assert synth['records']==26 and synth['errors']==0 and synth['library_sha256']==sha(STAGE)
    # Deployment is blocked by an actual new loss of the known candidate from
    # pre-display search; a display cap loss is inspected separately.
    diagnosed=read(P/'display_regression_diagnoses.json')
    assert not any(r['expected_member_accepted_before'] and not r['expected_member_accepted_after'] for r in diagnosed)
    assert sha(LIB)==changes['before_sha256'],'Do not overwrite external production edits'
    assert LIB.read_bytes()==repair.BEFORE.read_bytes()
    tmp=LIB.with_name('.libraryadd.scope_repair_20261003.tmp');tmp.write_bytes(STAGE.read_bytes());tmp.chmod(LIB.stat().st_mode);tmp.replace(LIB)
    changes.update(deployed=True,production_sha256=sha(LIB));save('changes',changes)
    print('Deployed',sha(LIB))

def diagnose_regressions():
    losses=read(P/'display_regression_cases.json');data={s['id']:s for s in read(P/'dataset/experimental_dataset.json')}
    diagnoses=[]
    for item in losses:
        s=data[item['id']];detail={}
        for version,library in [('before',repair.BEFORE),('after',STAGE)]:
            db=load_database_condition(str(library));contexts,issues=harness.infer_contexts(s,db)
            accepted=[];score_rows=[]
            inp=_parse_predict_input(s['payload'],args=SimpleNamespace())
            for n,c in contexts:
                r=db.lipid_ion_conditions[n-1]
                pairs=process_single_rule_task(db,r,s['expected_adduct'],inp,10.,5.,'auto',False)
                exact=next((p for p in pairs if dict(p[1].variables_sub_key)==dict(c.variables_sub_key)),None)
                score,targets,gate=score_case(db,n,s['expected_adduct'],c,s['payload']['ms2'])
                accepted.append(exact is not None)
                score_rows.append(dict(rule_number=n,member=dict(c.variables_sub_key),accepted=exact is not None,
                    matched_ions=score.matched_ions,existing_gate_passed=gate))
            detail[version]=dict(named_contexts=len(contexts),issues=issues,expected_member_accepted=any(accepted),contexts=score_rows)
        diagnoses.append(dict(id=s['id'],name=s['reference_name'],source=s['source'],
            csa_display_lost=item['csa_removed'],member_display_lost=item['member_removed'],
            expected_member_accepted_before=detail['before']['expected_member_accepted'],
            expected_member_accepted_after=detail['after']['expected_member_accepted'],diagnosis=detail,
            interpretation='Compare known-reference acceptance before output truncation. A returned isobar with the same class is not proof that the known member was accepted.'))
    save('display_regression_diagnoses',diagnoses)
    print('Display regression diagnoses',len(diagnoses),'known-reference search losses',sum(r['expected_member_accepted_before'] and not r['expected_member_accepted_after'] for r in diagnoses))

def compare_replay_prediction(expected, actual):
    """Compare candidate order/identity and evidence, allowing roundoff only.

    Equal-mass product matches can be ordered differently between processes.
    Only that nested list is sorted; the returned candidate order is retained.
    Numeric differences must be below 1e-9 in the field's native units.
    """
    expected=copy.deepcopy(expected);actual=copy.deepcopy(actual)
    raw_equal=expected==actual
    for prediction in [expected,actual]:
        for candidate in prediction['results']:
            candidate['details']['matched'].sort(key=lambda m:(
                m['product_local_index'],m['target_ordinal'],m['peak_index'],m['product_key']))
    numeric_deltas=[]
    def check(a,b,path='prediction'):
        if isinstance(a,dict) and isinstance(b,dict):
            assert a.keys()==b.keys(),(path,'Different fields')
            for key in a:check(a[key],b[key],path+'.'+key)
        elif isinstance(a,(list,tuple)) and isinstance(b,(list,tuple)):
            assert len(a)==len(b),(path,'Different counts',len(a),len(b))
            for i,(x,y) in enumerate(zip(a,b)):check(x,y,path+f'[{i}]')
        elif isinstance(a,float) and isinstance(b,float):
            assert math.isfinite(a) and math.isfinite(b),(path,'Nonfinite value')
            delta=abs(a-b)
            assert delta<=1e-9,(path,'More than floating-point roundoff',a,b)
            if delta:numeric_deltas.append(dict(path=path,absolute_delta=delta))
        else:
            assert type(a)==type(b) and a==b,(path,'Different identity or value',a,b)
    check(expected,actual)
    return dict(equivalent_to_staged=True,strict_json_equal=raw_equal,
        candidate_order_preserved=True,matched_product_identities_preserved=True,
        numeric_roundoff_differences=len(numeric_deltas),
        maximum_absolute_numeric_delta=max((d['absolute_delta'] for d in numeric_deltas),default=0.),
        numeric_deltas=numeric_deltas)

def replay():
    changes=read(P/'changes.json');assert changes['deployed'] and sha(LIB)==changes['staged_sha256']
    data=read(P/'dataset/experimental_dataset.json');structures=read(P/'new_member_structure_checks.json')
    selected=[]
    for cls in ['CL','Cer','MGDG','DGDG','DGTS','PC','OxPC','OxPE','OxPI']:
        r=next(x for x in structures if next(s for s in data if s['id']==x['id'])['expected_classes']==[cls])
        selected.append(next(s for s in data if s['id']==r['id']))
    # Replay measured diagnostic channels after loading the production path.
    for o in read(P/'new_product_measured_observations.json'):
        sid=o['observations'][0]['id'];selected.append(next(s for s in data if s['id']==sid))
    selected=list({s['id']:s for s in selected}.values());out=P/'production_replay';out.mkdir(exist_ok=True)
    db=load_database_condition(str(LIB));ranges=build_rule_mz_ranges(db)
    args=SimpleNamespace(class_key=None,n_workers=1,chain_mode='auto',include_labeled=True,precursor_wide_tol_ppm=10.,polarity=None,
        ignore_input_polarity=False,debug=False,max_per_class=30,max_per_class_subclass_adduct=2,evidence_file=None,evidence_dir=None,library=str(LIB))
    rows=[]
    for s in selected:
        prediction=identify_record(s['payload'],args,db,ranges)
        stage=read(P/'staged/current/predictions'/(s['id']+'.json'))['prediction']
        comparison=compare_replay_prediction(stage,prediction)
        (out/(s['id']+'.json')).write_text(json.dumps(dict(id=s['id'],production_library=str(LIB),library_sha256=sha(LIB),prediction=prediction),ensure_ascii=False,indent=2))
        rows.append(dict(id=s['id'],source=s['source'],name=s['reference_name'],**comparison))
        print('Production replay verified',len(rows),'/',len(selected),s['id'],flush=True)
    save('production_replay_summary',dict(library=str(LIB),library_sha256=sha(LIB),records=len(rows),errors=0,rows=rows,
        complete_main_suite_run_on_identical_staged_bytes=True,actual_project='LipidExplorer.prediction.identify_record',
        comparison_method='Exact candidate order, identities, discrete values and product-match identities; nested matched-ion lists compared by product identity, target ordinal and peak index; absolute float tolerance 1e-9 in native field units.'))
    print('Production actual-project replay',len(rows),'cases, all equivalent to staged')

def report():
    s=read(P/'paired_evaluation_summary.json');changes=read(P/'changes.json');whole=read(P/'whole_library_numeric/validation_summary.json')
    cases=read(P/'new_member_structure_checks.json');workers=read(P/'recovered_member_worker_checks.json')
    replay=read(P/'production_replay_summary.json');options=read(P/'new_option_path_summary.json')
    observations=read(P/'new_product_measured_observations.json');reg=read(P/'display_regression_diagnoses.json')
    esc=lambda x:html.escape(str(x))
    table='<table><tr><th>来源</th><th>谱数</th><th>参考成员可构建：前→后</th><th>对应成员Top20且有碎片支持：前→后</th></tr>'
    for source,g in s['groups'].items():
        table+='<tr>'+''.join('<td>'+esc(x)+'</td>' for x in [source,g['records'],f"{g['representable_before']} → {g['representable_after']}",
            f"{g['before']['member_fragment_supported']} → {g['after']['member_fragment_supported']}"])+'</tr>'
    table+='</table>'
    change_table='<table><tr><th>动作</th><th>规则/目录</th><th>成员/碎片</th></tr>'
    for c in changes['changes']:
        change_table+='<tr>'+''.join('<td>'+esc(x)+'</td>' for x in [c['action'],c.get('rule_number',c.get('group','')),c.get('member',c.get('product_key',c.get('subclass_key','')))])+'</tr>'
    change_table+='</table>'
    findings=dict(deployed=changes['deployed'],production_sha256=changes['production_sha256'],rules_before=533,rules_after=534,
        confirmed_coverage_repairs=len(cases),ether_source_full_graph_matches=sum(r['full_source_graph_equal'] is True for r in cases),
        new_products=14,new_ordinary_gates=0,existing_evidence_conditions_preserved=True,actual_main_MS2=1837,
        main_errors=0,synthetic_cases=26,production_replayed_records=replay['records'],
        recovered_known_references_accepted_at_8ppm=sum(r['exact_reference_accepted_before_display'] for r in workers),
        source_metadata_conflicts_remaining=read(P/'remaining_pnnl_metadata_conflicts.json'),
        all_isomers_authenticated=False,whole_library_completeness_proven=False,
        limitations=['MS2 acquisition mass accuracy still causes failures at the unchanged 8 ppm product window.',
            'Only five named HETE/HODE groups gained position-related product templates with measured support in this run; other positional isomers remain unresolved.',
            'Diether PC protonated headgroup evidence supports class/composition and does not authenticate both individual ether chains.',
            'Generic C:U chains, OxFA graph comparisons without stereochemistry and theoretical spectra do not establish sn, E/Z, R/S, abundance or FDR.',
            'The project name field can show partial summed composition for named OxFA keys; evaluation uses complete class_keyID members. Runtime changes are outside this XML repair.'])
    save('scientific_findings',findings)
    content=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>脂质规则库覆盖与碎片修复</title>
<style>body{{font:16px/1.6 system-ui,sans-serif;margin:35px;max-width:1300px;color:#203040}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{border:1px solid #ccd5dd;padding:9px;text-align:left;vertical-align:top}}th{{background:#edf3f8}}.notice{{padding:15px;background:#fff3df;border-left:5px solid #b97400}}code{{overflow-wrap:anywhere}}</style>
<h1>规则库覆盖与碎片修复：533 → 534</h1><p>2026-10-03；生产文件<code>{esc(LIB)}</code>；SHA256 <code>{changes['production_sha256']}</code>。</p>
<p class="notice">已修复本轮确认的120条参考谱结构/链成员覆盖缺口、8-HETE命名结构错误，并补入14个有依据的碎片通道。该结论不能扩展为全部脂质、全部异构体、全部测量条件都已验证。</p>
<h2>实际鉴定测试</h2><p>1837条真实谱完整调用LipidExplorer.prediction.identify_record，加载最终测试副本，运行错误0；部署生产文件与该副本字节相同，再从生产绝对路径重跑{replay['records']}条代表谱，候选顺序、身份、碎片匹配身份及计数一致，数值差异均不超过原生单位1e-9。同质量碎片列表按产品身份比较，允许浮点运算造成的末位差异。<a href="production_replay_summary.json">生产回放逐谱比较</a>。原始峰、母离子和极性保持不变；未输入参考类别、加合物或链组合。参数：母离子检索10 ppm，评分sigma 5 ppm，碎片8 ppm，阈值0，Top20，类别/子类/加合组合显示上限2。</p>{table}
<p>上述成员指标比较普通甘油脂质无序链组成和完整OxFA成员键，不认证sn、双键或立体结构。GNPS生物谱及LipidSearch参考属于软件注释；服务器已有历史评估，因此本轮是回归证据。<a href="paired_evaluation_summary.json">前后统计及限制</a>，<a href="paired_evaluation_rows.csv">1837条逐谱结果</a>。</p>
<h2>具体修复</h2><ul><li>FA1补16:4；FA2补16:4、25:0、25:1；FA4补18:3。MGDG/DGDG的C16双键上限从3纠正为4。</li>
<li>OxPL的R1目录加入7个由RIKEN原始结构确认的醚型成员，使用规范O-/P-命名；原始e标记保存在评估记录中。修正R1/R2甘油连接位置；原有酰基成员的原有碎片质量保持一致。仅酰基适用的R1-H及相应模板不会用于醚成员。</li>
<li>修正OxFA/8-HETE的羟基位置为第8碳，双键位置为5、9、11、14；分子式不变。386条来源氧化脂肪酸子结构全部与修复成员一致（忽略立体结构）。</li>
<li>补5-HETE、12-HETE、15-HETE、9-HODE、13-HODE在有实测支持的OxPL通路上的12个成员限定碎片，以及OxPC的168.0431/224.0695头基相关通道。片段限定是适用范围；本轮未新增evidenceCondition，原条件保持原样。</li>
<li>追加第534条PC/dialkyl的+H通路，使用双醚骨架、母离子及磷酸胆碱头基。该通路用于已有PC类别的缺失子型，不声称头基峰能确认两条具体醚链。原533条规则编号保持不变。</li></ul>
<h2>化学与理论检查</h2><p>120条原来不可构建的参考分子现在均能构建，分子式与来源一致；106条醚型OxPL的完整结构与来源一致。120个已知参考成员中84个在正常8 ppm条件下进入截断前评分结果；可构建性不等同于实测MS2通过。<a href="new_member_structure_checks.json">结构检查</a>，<a href="recovered_member_worker_checks.json">真实参考成员评分</a>。</p>
<p>全534条规则的823个代表结构通过独立RDKit核查；33674个实际碎片目标重建无负原子数、无未支持表达式。新增成员另覆盖181条可适用规则、{options['paths']}条参数路径、21806个碎片目标，失败0。26条独立组分算术理论谱实际调用鉴定项目；理论强度任意，成功检索不证明真实生成概率。<a href="whole_library_numeric/validation_summary.json">全库数值检查</a>，<a href="new_option_path_summary.json">新增成员逐路径检查</a>，<a href="synthetic/summary.json">理论谱项目结果</a>。</p>
<h2>回归与尚未解决的问题</h2><p>Top20类别/子类/加合显示丢失{s['csa_display_losses']}条，具体成员显示丢失{s['member_display_losses']}条。所有这些记录均检查已知成员在输出截断之前的项目评分和候选保留情况；没有修改排序。<a href="display_regression_cases.json">显示变化</a>，<a href="display_regression_diagnoses.json">逐条诊断</a>。</p>
<p>仍有两条LacCer名称与源分子式相差H2，未据此改变正确化学式。部分实测峰超过8 ppm；未放宽生产窗口。新增的五组位置相关通道并不覆盖所有氧化异构体，也不保证片段绝对唯一。双醚PC和只出现通用头基的谱，不能确认所有具体链。完整测试不等同于独立准确率、FDR或全部脂质覆盖。<a href="scientific_findings.json">结论及剩余限制</a>。</p>
<h2>修改、备份与来源</h2>{change_table}<p><a href="changes.json">完整修改日志</a>，<a href="libraryadd.before.xml">生产修改前备份</a>，<a href="new_product_measured_observations.json">新增通道原始实测峰</a>，<a href="final_source_OxFA_graph_comparison.json">386条氧化链结构对照</a>。</p>
<p>依据：<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5665662/">RIKEN原始实测库研究</a>；<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC2715274/">酯化HETE/HODE片段研究</a>；<a href="https://www.nature.com/articles/s41467-022-33225-9">复杂氧化脂质高能HCD研究</a>；<a href="https://www.ebi.ac.uk/chebi/CHEBI%3A34486">8-HETE结构定义</a>；<a href="https://www.sciencedirect.com/science/article/pii/S1387380624000484">双醚磷脂原始研究</a>。这些研究支持适用机制和结构；未把不同仪器/碰撞条件视为等价。</p></html>'''
    (P/'report.html').write_text(content)
    print('Report',P/'report.html')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--evaluate',action='store_true');ap.add_argument('--deploy',action='store_true')
    ap.add_argument('--diagnose',action='store_true')
    ap.add_argument('--replay',action='store_true');ap.add_argument('--report',action='store_true');args=ap.parse_args()
    if args.evaluate:evaluate()
    if args.diagnose:diagnose_regressions()
    if args.deploy:deploy()
    if args.replay:replay()
    if args.report:report()
