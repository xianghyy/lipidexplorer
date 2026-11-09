#!/usr/bin/env python3
"""Close current-library experimental validation and preserve its limitations."""
import argparse
import collections
import copy
import hashlib
import html
import itertools
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
import validate_remote_lipid_data_20261003 as harness
from LipidExplorer.loader import load_database_condition
from LipidExplorer.cli import _parse_predict_input
from LipidExplorer.parallel_worker import process_single_rule_task
from LipidExplorer.precursor_candidate import build_rule_mz_ranges
from whole_rule_audit_20261003 import materialize, formula
from deep_theoretical_ms2_20261003 import score_case
from audit_library_coverage import write_csv

P=ROOT/'LipidExplorer/docs/validation/remote_data_20261003'
LIB=ROOT/'libraryadd.xml'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,data):
    (P/(name+'.json')).write_text(json.dumps(data,ensure_ascii=False,indent=2))
    if isinstance(data,list):write_csv(P/(name+'.csv'),data)

def production_replay():
    changes=read(P/'coq_repair/changes.json');assert changes['deployed'] and sha(LIB)==changes['production_sha256']
    data=read(P/'dataset/experimental_dataset.json');db=load_database_condition(str(LIB));windows=[]
    for n in [4,5]:
        for a in ['+H','+NH4']:windows.append(dict(member=n,adduct=a,mz=materialize(db,193,a,{'R1':str(n)}).precursor_mz))
    affected=[s for s in data if s['payload']['polarity']=='positive' and any(abs(s['payload']['precursor_mz']-w['mz'])/w['mz']*1e6<=10. for w in windows)]
    selected={s['id']:s for s in affected}
    selected.update({s['id']:s for s in data if s['expected_classes']==['CoQ']})
    harness.OUT=P/'postdeploy';(harness.OUT/'current/predictions').mkdir(parents=True,exist_ok=True)
    harness.DB=db;harness.RANGES=build_rule_mz_ranges(db)
    harness.ARGS=SimpleNamespace(class_key=None,n_workers=1,chain_mode='auto',include_labeled=True,precursor_wide_tol_ppm=10.,
        polarity=None,ignore_input_polarity=False,debug=False,max_per_class=30,max_per_class_subclass_adduct=2,
        evidence_file=None,evidence_dir=None,library=str(LIB))
    enginehash=hashlib.sha256(json.dumps(dict(runtime={p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))},
        parameters=vars(harness.ARGS),harness_sha256=sha(Path(harness.__file__))),sort_keys=True).encode()).hexdigest()
    rows=[harness.run_one((s,sha(LIB),enginehash)) for s in selected.values()]
    assert not any('error' in r for r in rows)
    assert all(r['csa_rank'] is not None for r in rows if r['expected_classes']==['CoQ'])
    save('postdeploy_replay_rows',rows)
    save('postdeploy_replay_summary',dict(library=str(LIB),library_sha256=sha(LIB),actual_project='LipidExplorer.prediction.identify_record',
        new_precursor_windows=windows,affected_main_records=[s['id'] for s in affected],replayed_main_records=len(rows),
        errors=0,parameters=vars(harness.ARGS),
        equivalence_proof='All 533 rule XML nodes are identical. IPFA1 is referenced only by rule 193. Existing Q6..Q10 structures and targets are chemically/numerically unchanged (1e-8 Da tolerance). New candidates are confined to Q4/Q5 +H/+NH4 precursor windows. All main spectra in those windows, plus all existing CoQ references, were rerun through the deployed absolute library path.',
        full_main_suite_rerun_after_patch=False))

def oxpl_diagnostic():
    """Check known OxPL members before display; not a blind accuracy test."""
    db=load_database_condition(str(LIB))
    data={r['id']:r for r in read(P/'corrected_reference_dataset.json')}
    checks=[r for r in read(P/'known_candidate_checks.json')
        if r['source']=='RIKEN measured oxidized phospholipid library' and r['contexts']]
    rows=[]
    for i,k in enumerate(checks,1):
        s=data[k['id']];c=k['contexts'][0]
        inp=_parse_predict_input(s['payload'],args=SimpleNamespace())
        pairs=process_single_rule_task(db,db.lipid_ion_conditions[c['rule_number']-1],
            s['expected_adduct'],inp,10.,5.,'auto',False)
        ref=next((pair for pair in pairs if dict(pair[1].variables_sub_key)==c['member']),None)
        def signature(pair):
            return tuple(sorted((m.product_key,round(m.theoretical_mz,6),m.observed_mz) for m in pair[1].matched))
        equivalents=[dict(pair[1].variables_sub_key) for pair in pairs
            if ref is not None and signature(pair)==signature(ref)]
        displayed=read(P/'current/predictions'/(s['id']+'.json'))['prediction']['results']
        rows.append(dict(id=s['id'],name=s['reference_name'],rule_number=c['rule_number'],member=c['member'],
            accepted_candidates_before_display=len(pairs),reference_member_accepted=ref is not None,
            reference_matched_ions=int(ref[1].matched_ions) if ref is not None else None,
            identical_fragment_evidence_members=equivalents,
            displayed_same_rule_members=[r['class_keyID'] for r in displayed
                if r['details']['rule_local_index']==c['rule_number']-1 and r['adduct']==s['expected_adduct']]))
        if i%50==0:print(f'OxPL known-member diagnostic {i}/{len(checks)}',flush=True)
    save('oxpl_named_member_diagnostic',rows)
    save('oxpl_named_member_diagnostic_summary',dict(library_sha256=sha(LIB),records=len(rows),
        reference_members_accepted_before_display=sum(r['reference_member_accepted'] for r in rows),
        accepted_references_with_indistinguishable_alternatives=sum(len(r['identical_fragment_evidence_members'])>1 for r in rows),
        method='Actual project single-rule worker, after blind testing, using the known reference rule/adduct only for diagnosis. Same 10 ppm precursor window and 8 ppm fragment window; production and display settings unchanged.',
        interpretation='An accepted member sharing the complete matched-product/peak layout with other members lacks discriminating evidence in this spectrum. Named isomer Top20 counts cannot measure class-rule completeness. Diagnostic alternatives are not authenticated identities.'))

def evaluate():
    db=load_database_condition(str(LIB));baseline=read(P/'identification_summary.json');data=read(P/'dataset/experimental_dataset.json')
    changes=[];corrected=[];metrics=[];post={r['id'] for r in read(P/'postdeploy_replay_rows.json')};issues=[]
    for original in data:
        s=copy.deepcopy(original)
        if s['source']!='RIKEN measured oxidized phospholipid library':
            cls,sub,chains,_=harness.identity(s['reference_name']);sub=sub or s['expected_subclasses']
            s.update(expected_classes=[cls],expected_subclasses=sub,expected_chains=chains)
        assert s['payload']==original['payload'],'Reference-label correction must never alter identification input'
        changed={k:dict(before=original.get(k),after=s.get(k)) for k in ['expected_classes','expected_subclasses','expected_chains'] if original.get(k)!=s.get(k)}
        if changed:changes.append(dict(id=s['id'],source=s['source'],changes=changed))
        corrected.append(s)
        path=(P/'postdeploy/current/predictions' if s['id'] in post else P/'current/predictions')/(s['id']+'.json')
        out=read(path);results=out['prediction']['results'];inventory=out['csa_inventory']
        contexts,ci=harness.infer_contexts(s,db)
        expected=[]
        for n,c in contexts:
            keys=sorted(c.variables_sub_key,key=lambda k:int(k[1:]) if k.startswith('R') and k[1:].isdigit() else -1)
            members=tuple(c.variables_sub_key[k] for k in keys)
            # Glycerolipid reference chain order is not an authenticated sn
            # assignment. Preserve the distinct roles in OxPL, sphingolipids,
            # wax esters and other classes rather than permuting them.
            unordered_classes={'PC','PE','PS','PG','PI','PA','DG','TG','CL',
                'MGDG','DGDG','SQDG','DGTS','LBPA'}
            alternatives=itertools.permutations(members) if s['expected_classes'][0] in unordered_classes else [members]
            for member_tuple in dict.fromkeys(alternatives):
                expected.append((n,f"{s['expected_classes'][0]}({'_'.join(member_tuple)})"))
        def rank(test):return next((i for i,r in enumerate(results,1) if test(r)),None)
        def cl(r):return r['class_key'] in s['expected_classes']
        def csa(r):return cl(r) and r['adduct']==s['expected_adduct'] and r['subclass_key'] in s['expected_subclasses']
        def molecule(r):return csa(r) and any(r.get('details',{}).get('rule_local_index')==n-1 and r.get('class_keyID')==key for n,key in expected)
        csarank=rank(csa);molrank=rank(molecule)
        row=dict(id=s['id'],source=s['source'],name=s['reference_name'],expected_class=s['expected_classes'][0],
            expected_adduct=s['expected_adduct'],expected_subclasses=s['expected_subclasses'],class_rank=rank(cl),csa_rank=csarank,
            exact_declared_member_rank=molrank,expected_named_context_available=bool(contexts),
            expected_csa_before_display=any(c in s['expected_classes'] and sc in s['expected_subclasses'] and a==s['expected_adduct'] for c,sc,a,_ in inventory),
            csa_fragment_supported=any(csa(r) and r['details']['evidence_scope']=='fragment_supported' for r in results),
            expected_member_fragment_supported=any(molecule(r) and r['details']['evidence_scope']=='fragment_supported' for r in results),
            actual_prediction_library_sha256=out['library_sha256'],postdeploy_replayed=s['id'] in post,
            class_level_result_covers_named_molecule=bool(contexts and molrank))
        metrics.append(row)
        if not contexts or molrank is None:
            issues.append(dict(id=s['id'],source=s['source'],name=s['reference_name'],expected_class=s['expected_classes'][0],
                expected_adduct=s['expected_adduct'],named_context_available=bool(contexts),context_issues=ci,
                expected_member_ids=[key for n,key in expected],expected_csa_before_display=row['expected_csa_before_display'],
                csa_rank=csarank,exact_member_rank=molrank,
                issue_kind='Reference molecule not representable or metadata inconsistent' if not contexts else 'Named reference not in returned Top-20; source mass accuracy, gates and display caps require separate interpretation'))
    groups={}
    for src in sorted({s['source'] for s in corrected}):
        rows=[r for r in metrics if r['source']==src]
        groups[src]=dict(records=len(rows),errors=0,class_top20=sum(r['class_rank'] is not None for r in rows),
            csa_top20=sum(r['csa_rank'] is not None for r in rows),expected_csa_before_display=sum(r['expected_csa_before_display'] for r in rows),
            csa_with_ms2_fragments=sum(r['csa_fragment_supported'] for r in rows),
            reference_members_representable=sum(r['expected_named_context_available'] for r in rows),
            named_member_top20=sum(r['exact_declared_member_rank'] is not None for r in rows),
            named_member_with_ms2=sum(r['expected_member_fragment_supported'] for r in rows))
    save('corrected_reference_dataset',corrected);save('reference_label_corrections',changes)
    save('corrected_evaluation_rows',metrics);save('remaining_reference_issues',issues)
    save('corrected_evaluation_summary',dict(production_library=str(LIB),production_sha256=sha(LIB),main_records=len(metrics),
        groups=groups,reference_labels_corrected=len(changes),original_inputs_unchanged=True,
        original_full_run_library_sha256=baseline['library_sha256'],postdeploy=read(P/'postdeploy_replay_summary.json'),
        facts=['The actual project received precursor m/z, raw MS2, polarity and numerical parameters only; no reference class, adduct or chain was supplied.',
            'After the run, the shorthand parser was corrected to stop before IUPAC suffix parentheses, and aldehyde/carboxyl labels were mapped to their existing subclasses. Derived metrics were recomputed from frozen predictions; spectra were not changed.',
            'Member comparison uses complete rule-variable keys, preserving underscores within named OxFA members. Ordinary glycerolipids are compared by unordered declared chain composition, without validating sn positions. OxPL, sphingolipid and wax-ester member roles retain their order.',
            'Main suite executed on the pre-CoQ library. The deployed patch was checked on all affected precursor windows and all CoQ references. Mathematically unaffected predictions retain their original library hash.'],
        limitations=['Not an independent holdout: previous server evaluations existed.',
            'Returned class or candidate alone is not MS2 structural confirmation. Precursor-only candidates are excluded from fragment-supported counts.',
            'Named member matching concerns declared chain/member keys; it does not establish sn position, stereochemistry, double-bond location, contributor authenticity or FDR.',
            'Biological library and LipidSearch labels are annotations rather than authenticated standards.']))
    print(json.dumps(groups,ensure_ascii=False,indent=2))

def report():
    s=read(P/'corrected_evaluation_summary.json');issues=read(P/'remaining_reference_issues.json');k=read(P/'known_candidate_checks.json')
    ri=[r for r in k if r['source']=='RIKEN measured oxidized phospholipid library'];contexts=[c for r in ri for c in r['contexts']]
    lpe=read(P/'lpe_independent_paired_fragment_checks.json');coq=read(P/'coq_repair/changes.json')
    oxpl_diagnosis=read(P/'oxpl_named_member_diagnostic_summary.json')
    sensitivity=dict(known_named_oxpl_contexts=len(contexts),gate_pass_8ppm=sum(c['tolerance_checks']['8']['existing_gate_passed'] for c in contexts),
        gate_pass_20ppm=sum(c['tolerance_checks']['20']['existing_gate_passed'] for c in contexts),
        recovered_gate_at_20ppm=sum(not c['tolerance_checks']['8']['existing_gate_passed'] and c['tolerance_checks']['20']['existing_gate_passed'] for c in contexts),
        interpretation='Known-reference scorer sensitivity only; 20 ppm was not applied to the main all-class identification run and is not an FDR/accuracy claim.')
    pn=[r for r in issues if r['source']=='PNNL commercial standard' and not r['named_context_available']]
    aux=read(P/'targeted_oxfa/exploratory_pgfd4/measured_fragment_checks.json')
    aux_counts={key:sum(any(m['key']==key for m in r['matches']) for r in aux)
        for key in ['diag_169_dpgf','diag_175_dpgf','diag_185_dpgf']}
    scientific=dict(whole_library_can_be_accepted_as_complete=False,production_sha256=sha(LIB),rules=533,
        confirmed_repaired=dict(rule_number=193,missing_scope=['CoQ4','CoQ5'],products_changed=0,gates_added=0,
            real_CoQ4_retrieval_before=0,real_CoQ4_retrieval_after=2,real_CoQ4_records=2,
            Q5_evidence='Primary chemical graph/formula and synthetic MS2 routing; no authenticated Q5 experimental MS2 in this run'),
        independent_lpe_regression=dict(records=len(lpe),new_214_matches=sum(bool(r['current']['214_matches']) for r in lpe),
            improved_coverage=sum(r['improved'] for r in lpe),coverage_regressions=sum(r['current']['coverage']<r['before']['coverage']-1e-12 for r in lpe)),
        oxpl_ether_member_scope_missing=sum(not r['contexts'] for r in ri),
        oxpl_named_member_diagnostic=oxpl_diagnosis,
        pnnl_unrepresentable_or_inconsistent=len(pn),pnnl_member_issues=pn,oxpl_mass_tolerance_sensitivity=sensitivity,
        exploratory_pgfd4=dict(records=len(aux),matched_new_products=aux_counts,isotope_position_authenticated=False,
            interpretation='Measured compatibility with the D4 fragmentation hypothesis; source formula/graph omit D. No positional/stereochemical authentication.'),
        next_priorities=['Existing OxPL structural models lack ether/plasmalogen R1 alternatives.',
            'All 175 accepted named OxPL references in the 8 ppm diagnostic share their matched-product/peak evidence with alternatives. Confirm discriminating fragments before asserting a named isomer identity.',
            'Diether PC is absent from the mono-ether/acyl model. Named CL18:3, Cer25:0/25:1 and algal16:4 combinations are absent from their substituent catalogs.',
            'Two LacCer references have shorthand and elemental formula differing by H2; resolve source identity rather than changing chemistry to fit labels.',
            'Determine acquisition-appropriate fragment tolerance from reference measurements. Unmatched peaks are not automatically missing diagnostic ions.'])
    save('scientific_findings',scientific)
    label={'PNNL commercial standard':'PNNL 商业标准谱','RIKEN measured oxidized phospholipid library':'RIKEN 实测氧化磷脂',
        'GNPS biological library annotation':'GNPS 生物谱注释','LipidSearch grade A sample annotation':'LipidSearch A级样本注释'}
    esc=lambda x:html.escape(str(x))
    table='<table><thead><tr><th>数据来源</th><th>谱数</th><th>参考成员可构建</th><th>参考类别/子类/加合候选进入检索</th><th>Top20中有MS2碎片支持</th><th>对应成员Top20</th></tr></thead><tbody>'
    for src,g in s['groups'].items():
        table+='<tr>'+''.join('<td>'+esc(v)+'</td>' for v in [label[src],g['records'],g['reference_members_representable'],g['expected_csa_before_display'],g['csa_with_ms2_fragments'],g['named_member_top20']])+'</tr>'
    table+='</tbody></table>'
    issue_table='<table><thead><tr><th>来源</th><th>参考名称</th><th>加合</th><th>可构建</th><th>具体问题</th><th>实际预测记录</th></tr></thead><tbody>'
    refs={r['id']:r for r in read(P/'corrected_evaluation_rows.json')}
    for r in issues:
        path=('postdeploy/current/predictions/' if refs[r['id']]['postdeploy_replayed'] else 'current/predictions/')+r['id']+'.json'
        explanation=json.dumps(r['context_issues'],ensure_ascii=False) if r['context_issues'] else r['issue_kind']
        issue_table+='<tr>'+''.join('<td>'+esc(v)+'</td>' for v in [label[r['source']],r['name'],r['expected_adduct'],r['named_context_available'],explanation])+f'<td><a href="{esc(path)}">{esc(r["id"])}</a></td></tr>'
    issue_table+='</tbody></table>'
    content=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>2077真实MS2验证</title>
<style>body{{font:16px/1.6 system-ui,sans-serif;margin:35px;max-width:1500px;color:#203040}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{border:1px solid #ccd5dd;padding:9px;text-align:left;vertical-align:top}}th{{background:#edf3f8}}.notice{{padding:15px;background:#fff3df;border-left:5px solid #b97400}}code{{overflow-wrap:anywhere}}input{{padding:10px;width:65%;margin:15px 0}}h2{{margin-top:30px}}</style>
<h1>2077服务器真实MS2验证：533规则库</h1><p>2026-10-03；实际项目：LipidExplorer.prediction.identify_record；规则库显式路径：<code>{esc(LIB)}</code>。</p>
<p class="notice"><strong>结论：可以继续使用和完善；不能按“533条全部科学完整、无遗漏”验收。</strong>新数据证实LPE修复有效，并发现CoQ结构枚举缺口、醚键氧化磷脂和若干链成员覆盖不足。类别候选成功不代表对应分子已得到MS2确认。</p>
<h2>数据与实际测试</h2><p>主测试1837条真实谱、38类脂质，运行错误0；参考类别、加合物、链组合均未输入鉴定程序。质量窗：母离子实际检索10 ppm、评分sigma 5 ppm、碎片8 ppm、强度阈值0、返回Top20。谱按参考身份和仪器预先确定抽样，没有根据鉴定结果挑选。服务器已有旧评估，因此本轮属于新增回归证据。</p>
{table}<p>“参考成员可构建”只说明现有结构成员能表示参考标签。最后一列按实际规则及完整成员键比较；普通甘油脂质按无序链组成比较，OxPL、鞘脂与蜡酯保留成员角色。此指标不验证sn、双键位置、立体异构或FDR。生物谱和LipidSearch标签只作软件注释对照。<a href="corrected_evaluation_summary.json">完整参数与限制</a>。</p>
<h2>已完成修复与实验支持</h2><ul><li>第193条CoQ规则原已声明异戊二烯数4–10，IPFA1却仅有6–10。已补4、5结构；533个规则节点、所有碎片和门控均保持字节相同。CoQ4两条商业标准原先无候选，修复后均返回对应候选。<a href="coq_repair/changes.json">修改及备份</a>，<a href="coq_repair/deployment_checks.json">12条真实谱+14条理论谱项目验证</a>。CoQ5本轮仅有结构/分子式与理论MS2支持。</li>
<li>LPE第101条新增214.0485977 ketene-loss碎片：36条PNNL标准中18条在8 ppm内实测命中；这18条覆盖提高、0条下降。<a href="lpe_independent_paired_fragment_checks.json">逐谱前后对照</a>。</li></ul>
<h2>确认仍需完善的范围</h2><ul><li>106条带e的OxPC/OxPE/OxPI参考分子无法由现有酰基结构成员构建。当前模型不能作为这些醚键/缩醛磷脂的分子确认依据。</li>
<li>两条商业双醚PC(O-16:0/O-16:0)参考谱超出现有单醚/酰基PC模型；CL 18:3、Cer 25:0/25:1及部分16:4链组合也未收录。<a href="scientific_findings.json">逐项证据</a>。</li>
<li>两条LacCer参考的名称与分子式相差H2，身份有冲突；不应修改正确化学式来迎合标签。</li></ul>
<h2>质量误差与缺碎片必须区分</h2><p>280个能构建的RIKEN参考分子，使用实际项目评分与原有条件：8 ppm通过175个，20 ppm通过261个，其中86个由扩大窗口恢复。此为指定参考分子的敏感性分析，主测试和生产默认仍为8 ppm。不能把这些未匹配全部解释成缺少碎片，也不能把20 ppm敏感性结果当作全库准确率。<a href="known_candidate_checks.json">逐条质量窗、强度覆盖与未解释峰</a>。</p>
<h2>氧化磷脂具体异构体的判别限制</h2><p>对上述280个参考成员，另用实际项目的单规则worker核对输出截断之前的候选：175个参考成员通过当前8 ppm条件；这175个均有其他成员匹配完全相同的product/峰布局。完整盲测返回的具体参考成员为0，不能将这个数等同于类别规则全部失效，也不能将类别命中当作异构体确认。以PS(18:1/16,17-EpDPE)为例，参考候选已进入评分，但其serine-loss与R2-H证据和多个HDoHE候选相同；本批实测匹配证据无法区分。需要查证能区分目标结构的碎片，并在对应测量条件下验证，才能补足这种判别能力。当前没有更改排序或门控。<a href="oxpl_named_member_diagnostic_summary.json">诊断方法与统计</a>，<a href="oxpl_named_member_diagnostic.json">逐谱候选与同证据成员</a>。</p>
<h2>补充OxFA测试与来源限制</h2><p>从27.6GB MoNA实验库中筛选125条高分辨MS2候选，经结构和身份核查得到1条可直接对照的LTB5谱；其余含大量非目标化合物、酯化OxPL或身份不完整记录。该LTB5参考与下述6条PGF2α-d4探索性谱均已实际调用部署后的生产库，返回对应候选、运行错误0。</p><p>6条PGF2α-d4实验谱的名称及母离子支持D4，但原始结构/分子式省略D；其169通道实测{aux_counts['diag_169_dpgf']}/6，175通道{aux_counts['diag_175_dpgf']}/6，185通道{aux_counts['diag_185_dpgf']}/6。这是D4碎片假设的实测相容证据，不能证明D的位置或立体异构，也不能要求每个碰撞能都出现185。<a href="targeted_oxfa/preparation.json">筛选结果</a>，<a href="targeted_oxfa/exploratory_pgfd4/experimental_dataset.json">原始矛盾与假设</a>，<a href="targeted_oxfa/exploratory_pgfd4/measured_fragment_checks.json">逐条实测碎片</a>。</p>
<h2>版本、复现与证据</h2><p>1837条完整主测试对应修CoQ前的库；补CoQ后，对全部新增母离子窗口内的主测试数据及全部CoQ参考重新调用生产库。窗口外候选无变化的证据、实际重跑记录及两个版本hash均保留；没有把旧结果伪装成重新执行。<a href="postdeploy_replay_summary.json">部署后重跑与影响范围</a>。</p>
<p>当前生产SHA256：<code>{sha(LIB)}</code>。<a href="source_manifest.json">源文件hash</a>；<a href="reference_label_corrections.json">参考名称解析修正</a>；<a href="corrected_evaluation_rows.csv">逐谱结果CSV</a>；<a href="scientific_findings.json">结论JSON</a>。测试输入峰保持原样，参考标签解析修正只用于下游评估。</p>
<p>资料：<a href="https://massive.ucsd.edu/ProteoSAFe/libraries.jsp">GNPS原始库说明</a>，<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5665662/">RIKEN实测OxPL原始论文</a>，<a href="https://pubchem.ncbi.nlm.nih.gov/compound/CoQ4">CoQ4结构</a>，<a href="https://pubchem.ncbi.nlm.nih.gov/compound/Ubiquinone-5">CoQ5结构</a>。</p>
<h2>逐谱待核查项目</h2><input id="q" placeholder="筛选脂质、谱号或问题" oninput="document.querySelectorAll('#issues tbody tr').forEach(r=>r.hidden=!r.innerText.toLowerCase().includes(this.value.toLowerCase()))"><div id="issues">{issue_table}</div></html>'''
    (P/'report.html').write_text(content)
    print(json.dumps(dict(report=str(P/'report.html'),scientific_complete=False,main_groups=s['groups']),ensure_ascii=False,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--production-replay',action='store_true');ap.add_argument('--evaluate',action='store_true');ap.add_argument('--report',action='store_true');ap.add_argument('--oxpl-diagnostic',action='store_true');args=ap.parse_args()
    if args.production_replay:production_replay()
    if args.oxpl_diagnostic:oxpl_diagnostic()
    if args.evaluate:evaluate()
    if args.report:report()
