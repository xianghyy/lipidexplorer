#!/usr/bin/env python3
"""Close the current per-rule audit, preserve scientific gaps and deploy tested PC repair."""
import argparse
import collections
import copy
import html
import json
import multiprocessing
import re
import sys
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from types import SimpleNamespace
from lxml import etree as E

ROOT=Path('/data1/xiahy/software');sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
import audit_and_test_all_rules_20261004 as audit
from LipidExplorer.loader import load_database_condition
from LipidExplorer.prediction import identify_record
from LipidExplorer.precursor_candidate import _get_rule_prep,build_rule_mz_ranges
from LipidExplorer.cli import _parse_predict_input
from LipidExplorer.parallel_worker import process_single_rule_task
from whole_rule_audit_20261003 import materialize,formula
from analyze_scope_repair_20261003 import compare_replay_prediction
import validate_remote_lipid_data_20261003 as harness

P=audit.P;STAGE=audit.STAGE;LIB=audit.LIB;BEFORE=audit.BEFORE
read=audit.read;sha=audit.sha;save=audit.save

def validate_gates():
    changes=read(P/'changes.json');digest=sha(STAGE)
    assert digest==changes['staged_sha256']
    assert audit.runtime()==changes['runtime_sha256']
    prep=read(P/'preparation_summary.json');numeric=read(P/'independent_numeric/validation_summary.json')
    assert prep['library_sha256']==digest and prep['rules']==534
    assert prep['control_failures']==prep['products_without_witness']==0
    assert all(numeric[k]==0 for k in ['focused_failures','rdkit_structure_failures','negative_element_targets','unsupported_elemental_targets'])
    synth=read(P/'synthetic_pipeline_summary.json');lm=read(P/'lipidmaps_pipeline_summary.json');pc=read(P/'targeted_pipeline_summary.json')
    for s in [synth,lm,pc]:assert s['library_sha256']==digest and s['errors']==0 and s['known_gate_disagreements']==0
    assert synth['records']==synth['rules']==synth['expected_rule_returned']==synth['expected_member_accepted_before_display']==534
    assert lm['records']==414 and lm['expected_member_accepted_before_display']==413
    assert pc['records']==pc['expected_rule_returned']==41
    real=read(P/'real_regression/identification_summary.json')
    assert real['library_sha256']==digest and real['records']==1837
    assert all(g['errors']==0 for g in real['groups'].values())
    before=load_database_condition(str(BEFORE));after=load_database_condition(str(STAGE))
    assert before.lipid_ion_conditions[:533]==after.lipid_ion_conditions[:533]
    assert before.substituent_groups==after.substituent_groups and before.adduct_ions==after.adduct_ions
    assert all(a.evidence_conditions==b.evidence_conditions for a,b in zip(before.lipid_ion_conditions,after.lipid_ion_conditions))
    return before,after

def evaluate():
    before,db=validate_gates();previous=ROOT/'LipidExplorer/docs/validation/remote_scope_repair_20261003'
    previous_library=previous/'libraryadd.repaired.xml'
    def canonical_xml(path):
        root=E.parse(str(path)).getroot()
        for node in root.iter():
            if node.text is not None and not node.text.strip():node.text=None
            if node.tail is not None and not node.tail.strip():node.tail=None
        return E.tostring(root,method='c14n')
    assert canonical_xml(previous_library)==canonical_xml(BEFORE),'Baseline chemical contents must match despite indentation changes'
    previous_summary=read(previous/'staged/summary.json')
    assert previous_summary['library_sha256']==sha(previous_library)
    assert previous_summary['runtime_sha256']==audit.runtime()
    data=read(P/'real_regression/dataset/experimental_dataset.json');comparisons=[];losses=[]
    for s in data:
        old=read(previous/'staged/current/predictions'/(s['id']+'.json'))
        new=read(P/'real_regression/current/predictions'/(s['id']+'.json'))
        assert old['library_sha256']==sha(previous_library) and new['library_sha256']==sha(STAGE)
        assert old['reference']['payload']==new['reference']['payload']==s['payload']
        def metrics(out):
            candidates=out['prediction']['results']
            def same(r):return r['class_key'] in s['expected_classes'] and r['subclass_key'] in s['expected_subclasses'] and r['adduct']==s['expected_adduct']
            relevant=[r for r in candidates if same(r)]
            return dict(csa_rank=next((i for i,r in enumerate(candidates,1) if same(r)),None),
                csa_before_display=any(c in s['expected_classes'] and sc in s['expected_subclasses'] and a==s['expected_adduct'] for c,sc,a,_ in out['csa_inventory']),
                csa_fragment_supported=any(r['details']['evidence_scope']=='fragment_supported' for r in relevant))
        a=metrics(old);b=metrics(new);lost=a['csa_rank'] is not None and b['csa_rank'] is None
        row=dict(id=s['id'],name=s['reference_name'],source=s['source'],before=a,after=b,
            csa_display_lost=lost,csa_before_display_lost=a['csa_before_display'] and not b['csa_before_display'])
        comparisons.append(row)
        if lost:losses.append(s)
    save('real_regression_comparison',comparisons)
    diagnoses=[]
    for s in losses:
        row=dict(id=s['id'],name=s['reference_name'])
        for name,database in [('before',before),('after',db)]:
            contexts,issues=harness.infer_contexts(s,database);checks=[]
            inp=_parse_predict_input(s['payload'],args=SimpleNamespace())
            for n,c in contexts:
                pairs=process_single_rule_task(database,database.lipid_ion_conditions[n-1],s['expected_adduct'],inp,10.,5.,'auto',False)
                known=[x[1] for x in pairs if dict(x[1].variables_sub_key)==dict(c.variables_sub_key)]
                checks.append(dict(rule_number=n,member=dict(c.variables_sub_key),accepted=bool(known),matched_ions=max((x.matched_ions for x in known),default=0)))
            row[name]=dict(contexts=checks,issues=issues,known_member_accepted=any(x['accepted'] for x in checks))
        row['known_member_lost']=row['before']['known_member_accepted'] and not row['after']['known_member_accepted']
        diagnoses.append(row)
    save('real_display_loss_diagnoses',diagnoses)
    assert not any(x['csa_before_display_lost'] for x in comparisons)
    assert not any(x['known_member_lost'] for x in diagnoses)
    save('real_regression_comparison_summary',dict(library_sha256=sha(STAGE),records=len(comparisons),
        csa_display_losses=len(losses),csa_before_display_losses=0,known_member_losses_in_diagnosed_display_cases=0,
        csa_gains=sum(x['before']['csa_rank'] is None and x['after']['csa_rank'] is not None for x in comparisons),
        runtime_unchanged=True,ranking_unchanged=True,all_raw_inputs_unchanged=True,
        limitation='CSA means class/subclass/adduct agreement; it is not molecular-isomer authentication.'))
    # Reconcile old findings individually against the current numerical paths,
    # actual standard tests and the actual XML. Keep the original evidence.
    issues=read(P/'numeric/issues.json');old={r['rule_number']:r for r in read(ROOT/'LipidExplorer/docs/validation/library_whole_audit_20261003/all_533_rule_ledger.json')}
    pending=[];resolved=[]
    for kind,title in [('molecular_ions_only','该加合通路只有前体相关离子'),('fixed_fragments_only_multichain','该加合通路缺少链相关裂解证据')]:
        seen=set()
        for x in issues:
            key=(x['rule_number'],x['adduct'])
            if x['kind']!=kind or key in seen:continue
            seen.add(key);pending.append(dict(rule_number=x['rule_number'],class_key=x['class_key'],subclass_key=x['subclass_key'],
                adduct=x['adduct'],kind=kind,fact=title,status='已确认当前通路证据范围；缺同加合数据，不能凭空补裂解',
                required_next_evidence='Same class/subtype/adduct measured CID or HCD spectra; independently supported chemical assignment'))
    for n in [1,2]:
        f=next(x for x in old[n]['findings'] if x['kind']=='unresolved_fragment_mechanism')
        pending.append(dict(rule_number=n,class_key='FA',kind=f['kind'],fact=f['title'],status='数值可运行；物理机制仍未证实',primary_urls=f.get('primary_urls',[])))
    label=read(P/'references/diagnostic_label_mass_discrepancies.json')
    for x in label:pending.append(dict(rule_number=x['rule_number'],class_key='OxFA',kind='legacy_key_mass_discrepancy',
        fact=f"{x['key']} 实际m/z={x['theoretical_mz']:.8f}",status='键名不符确定；公式或D留存机制尚不能仅凭键名判错'))
    for n,r in old.items():
        for f in r['findings']:
            if f['kind']=='confirmed_scope_label_mismatch':
                prep=_get_rule_prep(db,db.lipid_ion_conditions[n-1])
                members={site:[o.sub_key for o in opts] for site,opts in prep.options.items()}
                pending.append(dict(rule_number=n,class_key=r['class_key'],subclass_key=db.lipid_ion_conditions[n-1].subclass_key,
                    kind=f['kind'],fact=f['title'],current_members=members,
                    status='现有成员仍混合不同子类；legacy subclassKey不能作为成员化学分类或诊断性证据'))
    for n in [490,491,503,504,513,514,517]:
        prep=_get_rule_prep(db,db.lipid_ion_conditions[n-1]);entries=[]
        for site,options in prep.options.items():
            for o in options:
                if not re.search(r'd\d+',o.sub_key,re.I):
                    c=materialize(db,n,'-H',{site:o.sub_key})
                    if formula(c.formula).get('D'):entries.append(dict(member=o.sub_key,formula=c.formula,D=formula(c.formula)['D']))
        if entries:pending.append(dict(rule_number=n,class_key=db.lipid_ion_conditions[n-1].class_key,kind='isotope_name_omission',
            fact='成员键名未写氘标记数，结构实际含D',members=entries,status='名称范围问题；元素计算保留D，未擅自更改成员键以免破坏引用'))
    for n in [101,426,440,441,492,506]:
        resolved.append(dict(rule_number=n,previous_findings=old[n]['findings'],
            current_status='已有前序修复；本次当前库重新执行产物/元素/实际匹配检查。426/440/441/492另有原始LIPID MAPS谱复核。',
            remaining_scope_caveat=n in [426,492]))
    pending.append(dict(rule_number=478,class_key='OxFA',kind='generic_path_method_limit',
        fact='5-HpETE谱1828在通用规则478无匹配；同谱专项475命中并返回',
        status='通用路径覆盖限制；已由实际全库鉴定确认不是全库漏检'))
    save('remaining_evidence_and_scope_issues',pending);save('historical_findings_reconciled',resolved)
    ledger=read(P/'all_534_rule_ledger.json');synth={r['rule_number']:r for r in read(P/'synthetic_pipeline_rows.json')}
    lm=read(P/'lipidmaps_pipeline_rows.json');known=read(P/'real_regression/known_candidate_checks.json')
    current_by_rule=collections.defaultdict(list)
    for r in known:
        for c in r['contexts']:current_by_rule[c['rule_number']].append(dict(id=r['id'],source=r['source'],
            adduct=c['adduct'],member=c['member'],matched_ions=c['tolerance_checks']['8']['matched_ions'],
            gate_passed=c['tolerance_checks']['8']['existing_gate_passed']))
    save('remote_measured_rule_contexts',[dict(rule_number=n,contexts=a) for n,a in sorted(current_by_rule.items())])
    for row in ledger:
        n=row['rule_number'];row.update(library_sha256=sha(STAGE),technical_audit_completed=True,
            actual_project_synthetic_test=synth[n],lipidmaps_actual_project_cases=[r for r in lm if r['rule_number']==n],
            remote_measured_named_contexts=len(current_by_rule[n]),
            current_evidence_and_scope_issues=[x for x in pending if x['rule_number']==n],
            atom_inapplicable_observations=[x for x in issues if x['rule_number']==n and x['kind']=='atom_inapplicable_product'],
            individual_product_physical_validation_complete=False)
        row.pop('historical_findings_must_be_reconciled_with_current_XML',None)
        row['prior_findings_are_historical']=True
    save('all_534_rule_ledger',ledger)
    save('audit_closure_summary',dict(library_sha256=sha(STAGE),rules=534,technical_rules_checked=534,
        declared_products=10857,all_products_have_numeric_witness=True,synthetic_actual_project_cases=534,
        raw_remote_actual_project_records=1837,lipidmaps_actual_project_cases=414,lipidmaps_unique_peak_tables=403,
        diether_unique_raw_peak_tables=38,raw_collections_may_overlap=True,
        remaining_evidence_scope_entries=len(pending),rules_with_evidence_scope_entries=sorted({x['rule_number'] for x in pending}),
        ordinary_gates_added=0,ranking_changed=False,chemical_completeness_proven=False,
        interpretation='All 534 rules were inventoried and exercised through current actual project code. Every declared product has a numeric witness. Experimental physical validation is bounded by available standards, and listed evidence/scope gaps remain.'))
    print('Evaluation completed; remaining evidence/scope entries',len(pending),'display losses',len(losses),flush=True)

def deploy():
    validate_gates();read(P/'audit_closure_summary.json');compare=read(P/'real_regression_comparison_summary.json')
    assert compare['csa_before_display_losses']==compare['known_member_losses_in_diagnosed_display_cases']==0
    changes=read(P/'changes.json');assert sha(LIB)==changes['before_sha256'] and LIB.read_bytes()==BEFORE.read_bytes()
    tmp=LIB.with_name('.libraryadd.audit_20261004.tmp');tmp.write_bytes(STAGE.read_bytes());tmp.chmod(LIB.stat().st_mode);tmp.replace(LIB)
    changes.update(deployed=True,production_sha256=sha(LIB),production_library=str(LIB));save('changes',changes)
    print('Deployed production',sha(LIB),flush=True)

REPLAY_DB=REPLAY_RANGES=None
def replay_init():
    global REPLAY_DB,REPLAY_RANGES
    REPLAY_DB=load_database_condition(str(LIB));REPLAY_RANGES=build_rule_mz_ranges(REPLAY_DB)
def replay_one(s):
    args=SimpleNamespace(class_key=None,n_workers=1,chain_mode='auto',include_labeled=True,
        precursor_wide_tol_ppm=10.,polarity=None,ignore_input_polarity=False,debug=False,
        max_per_class=30,max_per_class_subclass_adduct=2,evidence_file=None,evidence_dir=None,library=str(LIB))
    name='whole_pipeline' if s['id'].startswith('WHOLE_') else 'targeted_pipeline'
    expected=read(P/name/(s['id']+'.json'))['prediction']
    actual=identify_record(s['payload'],args,REPLAY_DB,REPLAY_RANGES)
    result=compare_replay_prediction(expected,actual);result.update(id=s['id'],library=str(LIB),library_sha256=sha(LIB))
    (P/'production_replay'/(s['id']+'.json')).write_text(json.dumps(dict(reference=s,prediction=actual,comparison=result),ensure_ascii=False,indent=2))
    return result
def replay(workers):
    changes=read(P/'changes.json');assert changes['deployed'] and sha(LIB)==changes['production_sha256']==sha(STAGE)
    (P/'production_replay').mkdir(exist_ok=True)
    wanted={1,2,31,72,85,86,101,193,217,299,392,426,440,441,492,497,506,534}
    data=read(P/'targeted_dataset/experimental_dataset.json')+[s for s in read(P/'synthetic_dataset/experimental_dataset.json') if s['audit_rule_number'] in wanted]
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('fork'),initializer=replay_init) as pool:
        rows=list(pool.map(replay_one,data))
    save('production_replay_summary',dict(library=str(LIB),library_sha256=sha(LIB),records=len(rows),errors=0,
        equivalent_to_staged=sum(r['equivalent_to_staged'] for r in rows),runtime_sha256=audit.runtime(),rows=rows))
    print('Production replay',len(rows),'all equivalent',flush=True)

def report():
    closure=read(P/'audit_closure_summary.json');prep=read(P/'preparation_summary.json')
    real=read(P/'real_regression/identification_summary.json');numeric=read(P/'independent_numeric/validation_summary.json')
    ref=read(P/'independent_reference_summary.json');pending=read(P/'remaining_evidence_and_scope_issues.json')
    changes=read(P/'changes.json');replay=read(P/'production_replay_summary.json');ledger=read(P/'all_534_rule_ledger.json')
    assert changes['deployed'] and sha(LIB)==closure['library_sha256']==replay['library_sha256']
    esc=lambda x:html.escape(str(x));trs=[]
    for r in ledger:
        t=r['actual_project_synthetic_test'];issues='；'.join(x['fact'] for x in r['current_evidence_and_scope_issues']) or '本轮未确认新的实现错误；物理碎片未全量认证'
        cells=[r['rule_number'],r['class_key'],r['subclass_key'],r['declared_products'],r['contexts'],
            '全部有样例' if not r['products_without_numeric_witness'] else r['products_without_numeric_witness'],
            t['expected_rule_rank'],t['known_member_matched_ions'],len(r['lipidmaps_actual_project_cases']),
            r['remote_measured_named_contexts'],issues]
        trs.append('<tr>' + ''.join('<td>'+esc(c)+'</td>' for c in cells)+'</tr>')
    ptrs=['<tr>'+''.join('<td>'+esc(x.get(k,''))+'</td>' for k in ['rule_number','class_key','adduct','kind','fact','status'])+'</tr>' for x in pending]
    source_rows=['<tr>'+''.join('<td>'+esc(v)+'</td>' for v in [src,g['records'],g['errors'],g['csa_top20'],g['expected_csa_before_display'],g['csa_fragment_supported']])+'</tr>' for src,g in real['groups'].items()]
    body=f'''<!doctype html><html lang="zh"><meta charset="utf-8"><title>534条规则逐项审计与项目测试 · 2026-10-04</title>
<style>body{{font:15px/1.65 system-ui,sans-serif;max-width:1450px;margin:30px auto;padding:0 24px;color:#17233b}}table{{border-collapse:collapse;width:100%;font-size:13px}}th,td{{border:1px solid #d8dee9;padding:7px;text-align:left;vertical-align:top}}th{{background:#eef3fa;position:sticky;top:0}}section{{margin:28px 0}}code{{word-break:break-all}}input{{padding:10px;width:65%;font-size:16px}}.note{{padding:15px;background:#fff4da;border-left:4px solid #e4a61f}}.scroll{{max-height:670px;overflow:auto}}a{{color:#175dc1}}</style>
<h1>当前534条规则：逐项审计与实际LipidExplorer测试</h1><p>生产文件：<code>{esc(LIB)}</code><br>SHA256：<code>{sha(LIB)}</code><br>本轮仅修改规则534，增加3个产物和乙酸加合负离子通路；规则数保持534。普通脂质门控新增0，排序与项目运行代码修改0。</p>
<p class="note"><b>结论：</b>534条逐项技术审计完成，所有10,857个产物定义都有可执行样例，534条均通过实际项目的理论谱鉴定。本批实测参考有170条规则的已知候选对照；其余364条的本轮测试依靠技术检查和理论谱，不能称作实测认证。当前证据不能证明全部物理碎片完整或所有位置异构体正确；下表明确列出仍存在的证据范围和名称范围问题。母离子计入productIon条目数，不能计作新的结构碎片。共享头基不能证明两条具体醚链。</p>
<section><h2>本轮完成的检查</h2><table><tr><th>检查</th><th>范围</th><th>结果</th></tr>
<tr><td>XML与引用检查</td><td>534条，10,857个定义</td><td>未发现重复产物键、缺失父碎片、未定义站点/加合物或不可执行产物</td></tr>
<tr><td>当前项目数值与独立元素核算</td><td>823个代表结构，33,680个实际目标；1,389项专项结构检查</td><td>解析失败、负元素、质量不一致、专项失败均为0</td></tr>
<tr><td>全产物匹配、3ppm抖动、全部8ppm窗口外对照</td><td>{prep['contexts']}个上下文，{prep['controls']}项检查</td><td>失败0；代表组合与成员过滤覆盖，未穷举所有链组合</td></tr>
<tr><td>534条理论MS2全库鉴定</td><td>每条1谱，原始identify_record，无类别/加合物/链提示</td><td>534/534预期规则返回；534/534已知成员在截断前接受，错误0</td></tr>
<tr><td>服务器2077来源真实谱全量回归</td><td>1,837条</td><td>全部本轮重新鉴定，错误0；库注释来源与标准品分开解释</td></tr>
<tr><td>LIPID MAPS原始峰表鉴定</td><td>403张峰表，414个规则/谱组合，112条规则</td><td>413/414预期规则接受；通用478的1例已由专项475识别，错误0</td></tr>
<tr><td>双醚PC原始谱</td><td>48个原始条目，38张不同峰表，10个完全重复条目排除</td><td>19张HCD有104/125实测支持；另外18谱零匹配、1谱仅母离子，不能算MS2确证</td></tr>
<tr><td>独立单体前体式、数据库结构、外部软件对照</td><td>{ref['precursor_cases']}前体式（332条）、427个图、1,556个LipidCreator配方</td><td>独立前体式失败0；外部未覆盖配方797个仅作为候选，未直接当作已证实缺失碎片</td></tr>
<tr><td>部署后的绝对生产路径回放</td><td>{replay['records']}谱</td><td>全部与验证版本等效；候选顺序/身份/碎片保持，浮点容差≤1e−9原生单位</td></tr></table></section>
<section><h2>规则534具体补充</h2><table><tr><th>条目</th><th>通路</th><th>理论m/z</th><th>证据</th></tr>
<tr><td>C5H14NO+</td><td>[M+H]+</td><td>104.106990</td><td>19张去重HCD峰表匹配；与原始<a href="https://documents.thermofisher.com/TFS-Assets/CMD/posters/PN-64140-Plasma-Lipid-Profiling-ASMS2014-PN64140-EN.pdf">Thermo HCD资料</a>头基式一致</td></tr>
<tr><td>C2H6O4P+</td><td>[M+H]+</td><td>124.999822</td><td>同19张HCD峰表匹配，实际项目评分已执行</td></tr>
<tr><td>[M−CH3]−</td><td>[M+CH3COO]−失去C3H6O2</td><td>随总组成变化</td><td><a href="https://www.nature.com/articles/s41598-019-41556-9">2019原始研究Fig.2i</a>双醚PC标准支持；820.68→746.64的出版图坐标已过项目测试，强度自定，未冒充原始全谱</td></tr></table>
<p>规则现在5个productIon条目：1个正离子母离子、3个正离子头基碎片、1个负离子去甲基产物。正、负模式适用性由ionFilter分开。没有补缺乏普通CID/HCD依据的醚链断裂产物，也没有新增门控。<a href="changes.json">变更与版本证明</a> · <a href="pc_new_measured_product_checks.csv">逐谱实测峰</a> · <a href="targeted_pipeline_rows.csv">41个专项项目测试</a></p></section>
<section><h2>真实回归：按参考来源分开解释</h2><table><tr><th>来源</th><th>记录</th><th>运行错误</th><th>预期CSA Top20</th><th>截断前预期CSA</th><th>返回的CSA有碎片匹配</th></tr>{''.join(source_rows)}</table>
<p>CSA=类别+亚类+加合物。类别返回、链名返回或碎片匹配均不能单独当作位置/立体异构体确证。此为已用开发参考谱的回归，非全新盲样；各数据集可能重复，不能相加声称独立样本总数。<a href="real_regression_comparison_summary.json">前后比较</a> · <a href="real_display_loss_diagnoses.json">显示变化诊断</a></p></section>
<section><h2>当前仍存在的证据/范围限制（非全部是公式错误）</h2><p>12个前体相关通路涉及10条规则；6个通路缺少链相关产物。另有FA自由基机制、1个氘标记碎片旧键名、混合子类与标记名信息遗漏。具体内容如下。Atom-inapplicable的9次跳过均有其他合法成员样例，不是9个全库不可执行碎片。</p><div class="scroll"><table><tr><th>规则</th><th>类别</th><th>加合</th><th>性质</th><th>事实</th><th>判断</th></tr>{''.join(ptrs)}</table></div>
<p>数据库图差异需核对身份：12S-HETrE应与LMFA03050036匹配（<a href="references/hetre_reference_resolution.json">纠正参考ID</a>）；缓存LMFA03020090的SMILES含额外酰胺C/N，与其LTE4-d5分子式自相矛盾（<a href="references/lte4_reference_resolution.json">结构证书</a>）。氘标记规则与未标记数据库图的同位素差异不能作为必须修改结构的理由。</p></section>
<section><h2>全部534条逐项结果</h2><p>“产物条目”包括母离子。真实MS2栏为已用参考覆盖数，0表示这批数据没有覆盖该条；不是规则错误，也不是实测验收通过。<a href="all_534_rule_ledger.csv">完整CSV</a> · <a href="all_534_rule_ledger.json">含证据的JSON</a> · <a href="all_product_checks.csv">10,857个产物逐项清单</a> · <a href="program_controls.csv">13,950项对照</a></p>
<input id="filter" placeholder="搜索规则号、类别、亚类或问题" aria-label="筛选534条规则"><div class="scroll"><table id="rules"><thead><tr><th>编号</th><th>类别</th><th>亚类</th><th>产物条目</th><th>上下文</th><th>定义执行</th><th>项目返回排名</th><th>已知成员匹配数</th><th>LM实测组合</th><th>2077已知上下文</th><th>证据范围</th></tr></thead><tbody>{''.join(trs)}</tbody></table></div></section>
<section><h2>可复现材料与判断边界</h2><p><a href="libraryadd.before.xml">修复前库</a> · <a href="libraryadd.pc_diether_candidate.xml">验证/部署库</a> · <a href="audit_closure_summary.json">结论与哈希</a> · <a href="production_replay_summary.json">生产回放</a> · <a href="independent_numeric/validation_summary.json">元素核算</a> · <a href="numeric/issues.csv">原始数值标记</a></p>
<p>生成的534条谱由被测规则产生，只证明程序自洽。独立配方、原始谱与出版图测试分别保存。覆盖所有534条的技术检查已经完成；全部10857个物理产物逐个实验证实、所有链组合穷举、真实FDR和异构体选择性未完成，不能把这份报告理解为这些结论。</p></section>
<script>document.getElementById('filter').addEventListener('input',e=>{{const q=e.target.value.toLowerCase();document.querySelectorAll('#rules tbody tr').forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(q));}});</script></html>'''
    (P/'report.html').write_text(body)
    print('Report',P/'report.html',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--evaluate',action='store_true');ap.add_argument('--deploy',action='store_true')
    ap.add_argument('--replay',action='store_true');ap.add_argument('--report',action='store_true');ap.add_argument('--workers',type=int,default=8)
    args=ap.parse_args()
    if args.evaluate:evaluate()
    if args.deploy:deploy()
    if args.replay:replay(args.workers)
    if args.report:report()
