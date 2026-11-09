#!/usr/bin/env python3
"""Reconcile each previously open item, release tested XML, render evidence."""
import argparse
import collections
import copy
import datetime
import html
import json
import math
from pathlib import Path
from lxml import etree as E
from review_remaining_rules_20261004 import (P,BASE,STAGE,LIB,A,ROOT,RENAMES,SCOPE_NAMES,
    MIP_URL,HP_URL,HP_PROTOCOL,HP_2019,read,save,sha,runtime)

CALICO='https://github.com/calico/CalicoLipidLibrary'
CER_P='https://pmc.ncbi.nlm.nih.gov/articles/PMC2817594/'
PH='https://pmc.ncbi.nlm.nih.gov/articles/PMC9890958/'
MIXED_REVIEW={
    413:'6张原有实测谱中，两种NeuroP和同组IsoF均观察到153/179中的离子；不能因名字混合就删除共享产物。固定离子的单峰专属性未证明。',
    418:'实测谱只覆盖B1；A1固定产物的适用性仍缺同条件实测依据。未以B1谱中有/无峰外推A1。',
    421:'固定167/195在一个PhytoF成员实测谱中出现；不足以证明所有PhytoP/PhytoF成员均产生这些离子。环裂解中性丢失已有成员限定。',
    425:'有多个IsoP及PGF3实测成员；小离子的出现不证明异构体专属性，另外两个成员仍缺本地对应实测谱。',
    426:'三个成员均为dihomo-IsoP；准确显示名称已更正，旧IsoF内部key仅保留兼容用途。237/221及限定环裂解有既有实测支持。',
    443:'68个成员跨羟基/环氧/过氧/环状氧化脂肪酸；显示名称已反映混合范围。通用水/CO2丢失不能承担位点或立体结构鉴定。',
    464:'不同6-keto-PG及keto-PhytoP都有原有实测谱；245两种准确质量必须区分。部分固定产物跨成员适用性仍未全证实。',
    475:'已修复：5位155/129/201限定5-HpETE及5S-HpEPE；补5-HpETE 203及15位113/111/219/201。15-HpETE准确式由公开keto-like机制及15-Oxo-ETE HR谱推断，缺本地同物质原始谱。',
    492:'PGF2-d4实测支持169/175/185及197；PGD1-d4同组但缺合格同位素实测。已限定的PGF产物仍限定；没有仅凭无数据限制其余共享离子。'}

def verify_production():
    """Verify the absolute production path and every replayed prediction."""
    manifest=read(P/'stage_manifest.json')
    assert manifest['deployed'] and sha(LIB)==sha(STAGE)==manifest['production_sha256']
    differences=[]
    def compare(a,b,path):
        if isinstance(a,float) and isinstance(b,float):
            assert math.isfinite(a) and math.isfinite(b),(path,a,b)
            if a!=b:
                delta=abs(a-b)
                assert delta<=1e-9,(path,a,b)
                differences.append(dict(path=path,absolute_difference=delta))
        elif isinstance(a,dict):
            assert isinstance(b,dict) and a.keys()==b.keys(),path
            for k in a:compare(a[k],b[k],path+'.'+k)
        elif isinstance(a,list):
            assert isinstance(b,list) and len(a)==len(b),path
            for i,(x,y) in enumerate(zip(a,b)):compare(x,y,path+f'[{i}]')
        else:
            assert type(a)==type(b) and a==b,(path,a,b)
    checked=[]
    for prefix in ('','fa_'):
        before=read(P/(prefix+'after_pipeline_rows.json'))
        production=read(P/(prefix+'production_pipeline_rows.json'))
        old={r['id']:r for r in before}
        assert len(old)==len(production) and set(old)=={r['id'] for r in production}
        for row in production:
            assert 'error' not in row and row['expected_rule_returned'] and row['expected_member_accepted_before_display']
            a={k:v for k,v in old[row['id']].items() if k!='seconds'}
            b={k:v for k,v in row.items() if k!='seconds'}
            assert a==b,row['id']
            name=row['id']+'.json'
            staged=read(P/(prefix+'after')/'targeted_pipeline'/name)
            released=read(P/(prefix+'production')/'targeted_pipeline'/name)
            assert released['library']==str(LIB) and released['library_sha256']==sha(LIB)
            compare(staged['prediction'],released['prediction'],row['id'])
            checked.append(dict(id=row['id'],synthetic=row['synthetic'],
                exploratory=row['id'].startswith('EXPLORATORY_'),prediction_equivalent=True,
                rule_returned=True,member_accepted=True))
    assert len(checked)==123
    certificate=dict(production_library=str(LIB),sha256=sha(LIB),cases=len(checked),
        qualified_measured_cases=sum(not r['synthetic'] and not r['exploratory'] for r in checked),
        generated_cases=sum(r['synthetic'] for r in checked),
        exploratory_cases=sum(r['exploratory'] for r in checked),
        all_expected_rules_returned=True,all_expected_members_accepted_before_display=True,
        runtime_unchanged=runtime()==manifest['runtime_before'],
        metrics_exactly_equal_excluding_duration=True,full_prediction_equivalent=True,
        floating_comparison_absolute_tolerance=1e-9,
        unequal_numeric_fields=len(differences),
        maximum_numeric_difference=max((d['absolute_difference'] for d in differences),default=0),
        verified_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        limits='Raw-spectrum retrieval and bounded formula tests do not establish universal fragmentation, isomer selectivity, sensitivity or FDR.',
        records=checked)
    assert certificate['runtime_unchanged']
    save('production_release_verification',certificate)
    print('Production replay verified',len(checked),'cases',flush=True)
    return certificate

def closure():
    manifest=read(P/'stage_manifest.json');prep=read(P/'preparation_summary.json')
    assert prep['stage_sha256']==sha(STAGE)
    assert read(P/'after_pipeline_summary.json')['library_sha256']==sha(STAGE)
    assert read(P/'before_pipeline_summary.json')['library_sha256']==sha(BASE)
    assert read(P/'fa_after_pipeline_summary.json')['library_sha256']==sha(STAGE)
    assert read(P/'numeric/summary.json')['sha256']==sha(STAGE)
    before=read(P/'before_pipeline_rows.json');after=read(P/'after_pipeline_rows.json');prior={r['id']:r for r in before}
    paired=[]
    for r in after:
        b=prior[r['id']]
        paired.append(dict(id=r['id'],rule_number=r['rule_number'],synthetic=r['synthetic'],
            before_rule=b.get('expected_rule_returned'),after_rule=r.get('expected_rule_returned'),
            before_member=b.get('expected_member_accepted_before_display'),after_member=r.get('expected_member_accepted_before_display'),
            before_matched=b.get('known_member_matched_ions'),after_matched=r.get('known_member_matched_ions'),
            before_rank=b.get('expected_rule_rank'),after_rank=r.get('expected_rule_rank')))
    save('paired_project_comparison',paired)
    losses=[r for r in paired if r['before_rule'] and not r['after_rule'] or r['before_member'] and not r['after_member']]
    summary=dict(stage_sha256=sha(STAGE),rules=534,products=manifest['products_after'],
        chemical_product_rules=[301,475],changed_rules=manifest['changed_rule_numbers'],
        reused_measured_cases=prep['measured_unique_cases'],generated_cases=prep['generated_pipeline_cases'],
        before_returned=sum(r['before_rule'] for r in paired),after_returned=sum(r['after_rule'] for r in paired),
        pipeline_errors=sum('error' in r for r in before+after),paired_losses=losses,
        independent_atom_summary=read(P/'independent_validation/validation_summary.json'),
        control_summary=prep,fresh_fa_summary=read(P/'fa_source_summary.json'),
        chemical_complete_proven=False,all_adducts_experimentally_validated=False,
        ranking_code_changed=False,ordinary_gate_added=False,existing_gate_475_alternatives_extended=True,
        isotope_identifiers_changed={str(n):list(v) for n,v in RENAMES.items()},runtime_unchanged=runtime()==manifest['runtime_before'])
    assert not losses and summary['pipeline_errors']==0 and summary['after_returned']==len(after)
    v=summary['independent_atom_summary']
    assert not any(v[k] for k in ['focused_failures','rdkit_structure_failures','negative_element_targets','unsupported_elemental_targets'])
    assert prep['failures']==0 and summary['runtime_unchanged']
    fa_before=read(P/'fa_before_pipeline_rows.json');fa_after=read(P/'fa_after_pipeline_rows.json')
    assert len(fa_before)==len(fa_after)==12
    fb={x['id']:x for x in fa_before};fa_losses=[]
    for row in fa_after:
        assert 'error' not in row
        if fb[row['id']].get('expected_rule_returned') and not row.get('expected_rule_returned'):fa_losses.append(row['id'])
    assert not fa_losses
    summary['fresh_fa_project_cases']=len(fa_after);summary['fresh_fa_project_returned']=sum(x['expected_rule_returned'] for x in fa_after)
    summary['fresh_fa_project_losses']=fa_losses
    if (P/'production_pipeline_rows.json').exists() and (P/'fa_production_pipeline_rows.json').exists():
        release=verify_production()
        summary['production_release_verification']={k:v for k,v in release.items() if k!='records'}
    save('closure_summary',summary)
    # Preserve the original 38 entries; do not replace unknown chemistry with
    # a "closed" flag merely because a name or numeric computation was fixed.
    original=read(A/'remaining_evidence_and_scope_issues.json');ledger=[]
    pathnotes={
        32:'原始seminolipid文献必须区分硫酸化seminolipid与非硫酸化GalEAG。已找到的GalEAG钠加合谱不能用来补本条。',
        299:'缓存MS-DIAL LDGTA生成器声明[M+H]+；它不是本条[M+Na]+的实测证据。',
        307:'Calico钠加合预测可作为候选；已找到的N-glycolyl-GM3文献含全甲基化/不同复合钠加合离子，不能移植到未衍生化[M+Na]+。',
        312:'暂未获取本类别未衍生化[M+Na]+的合格原始MS2；保持证据范围标记。',
        336:'维生素D的APCI/质子化/衍生化谱不能直接证明本模板钠加合CID碎片。',
        338:'植物固醇糖苷文献须核对衍生化及本库含Br模板；对应钠加合碎片暂无合格直接证据。',
        528:'暂无同一结构范围、同一钠加合的原始CID/HCD谱，不能将负离子磺酸头基照搬到正离子。',
        531:'胆固醇、胆甾烷醇、衍生化固醇的前体/加合物不能混用；仍缺本条[M+Na]+直接碎片依据。',
        532:'公开DHE方法能支持脱水前体检测，但当前找到的资料不足以认证该加合状态下每个低质量产物。',
        533:'该固定结构模板实际对应LCA，不代表所有游离胆汁酸。乙酸/甲酸加合向[M-H]-解离可用于前体层级；仅此不能视为骨架诊断。',
        72:'原始C1P负离子方法常用[M-H]-→78.9磷酸相关离子，支持现有类别头基路线。缺链离子不自动构成化学错误；正离子链离子不能直接复制到负离子。',
        217:'DAP为邻苯二甲酸二酯；找到的负离子121/147/165机制研究主要是单酯代谢物，不能证明二酯通路。',
        300:'Calico对CDP-DG钠加合有DAG/酰基产物预测；没有相应原始同加合MS2前，仅列待证候选。',
        301:'已补两个缺失头基、Cer/CerP/CerP-H2O整体骨架产物和二价前体。原始正文明确描述离子阱MS2骨架产物，图注MS3矛盾公开保留；LCB/FA的MS3产物没有添加到二价MS2。本修复不认证每条链。',
        332:'现有氧化SM质子化头基为类别证据；缺同结构/同加合实测链谱，尚不能认证链位置或氧化位点。',
        534:'PC双醚的184/104/125为类别头基证据；这些头基不区分两条醚链。与酯型PC的酰基断裂机制不同。'}
    for issue in original:
        row=copy.deepcopy(issue);n=row['rule_number'];kind=row['kind'];row['reviewed_this_round']=True
        if kind in ['molecular_ions_only','fixed_fragments_only_multichain']:
            row['current_review']=pathnotes[n];row['disposition']='证据范围保留；未确认全部链级化学' if n!=301 else '骨架产物缺口已修；独立链仍未认证'
            if n==301:row['primary_urls']=[MIP_URL]
            elif n==72:row['primary_urls']=[CER_P]
            elif n==217:row['primary_urls']=[PH]
            elif n in [300,307]:row['primary_urls']=[CALICO]
        elif kind=='unresolved_fragment_mechanism':
            row['current_review']='额外R1-H2O从[M-H]-起实际是17.0027Da的OH净丢失，区别于常规18.0106Da脱水。6张新取得合格FA负离子谱没有支持该额外峰；无峰不证明机制绝对不可能。低分辨率同位素峰不用于证明该通路。'
            row['disposition']='仍待自由基机制/同条件实测支持；本轮未改质量式'
            row['primary_urls']=['https://raw.githubusercontent.com/MassBank/MassBank-data/dev/BS/MSBNK-BS-BS001075.txt']
        elif kind=='legacy_key_mass_discrepancy':
            row['current_review']='233键改为237并同步已有引用；C15H17D4O2和准确m/z均不变。D留存物理机制仍未认证。'
            row['disposition']='质量标签已修；化学D留存仍待证'
        elif kind=='confirmed_scope_label_mismatch':
            row['current_review']=MIXED_REVIEW[n];row['display_name']=SCOPE_NAMES[n]
            row['disposition']='显示范围已澄清；内部旧key兼容保留' if n!=475 else '显示范围和位置碎片已修；15-HpETE原始谱缺口保留'
        elif kind=='isotope_name_omission':
            row['current_review']='专用单成员组补齐-dN标识；结构、质量、D计数、产物和条件不变；14条加合场景逐一等价验证通过。输出成员名称改变，旧新对应保留在changes及manifest。'
            row['disposition']='同位素名称已修；非物理机制认证';row['new_member_name']=RENAMES[n][1]
        else:
            row['current_review']='通用478仍非该谱的适用鉴定途径；专项475对同谱持续返回，无全库漏检证据。'
            row['disposition']='已明确通用模板适用边界'
        row['chemical_complete_proven']=False;ledger.append(row)
    save('reviewed_38_issue_ledger',ledger)
    save('new_evidence_candidates',[dict(rule_number=517,kind='isotope_fragment_candidate_not_deployed',
        fact='AA-[d8]实测谱有未覆盖212.240附近离子，C15H18D7准确式相符；源名称/前体支持D8，但源SMILES与分子式省略D。',
        disposition='仅探索性D8假设测试；缺同位素位点认证，未加入生产碎片规则',source='fa_fresh_data_review.json')])
    print('Closure: paired losses',len(losses),'rules',summary['rules'],'products',summary['products'],flush=True)
    return summary

def deploy():
    summary=closure();manifest=read(P/'stage_manifest.json')
    assert LIB.read_bytes()==BASE.read_bytes()
    LIB.write_bytes(STAGE.read_bytes());assert sha(LIB)==summary['stage_sha256']
    manifest.update(deployed=True,production_sha256=sha(LIB),deployment_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save('stage_manifest',manifest);print('Production updated',sha(LIB),flush=True)

def report():
    summary=read(P/'closure_summary.json');manifest=read(P/'stage_manifest.json');ledger=read(P/'reviewed_38_issue_ledger.json')
    def esc(x):return html.escape(str(x))
    def table(headers,rows):return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+esc(v)+'</th>' for v in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+esc(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table></div>'
    changes=read(P/'changes.json');observations=read(P/'new_product_raw_observations.json');pairs=read(P/'paired_project_comparison.json')
    target_rows=read(P/'affected_target_atom_checks.json');mip=[x for x in target_rows if x['rule_number']==301 and x['adduct']=='-2H' and x['member']=={'R1':'t18:0','R2':'h26:0'}]
    fa=read(P/'fa_fresh_data_review.json');prep=read(P/'preparation_summary.json')
    row_html=''.join('<tr><td>'+esc(x['rule_number'])+'</td><td>'+esc(x.get('class_key',''))+' / '+esc(x.get('adduct',x.get('subclass_key','')))+
        '</td><td>'+esc(x['fact'])+'</td><td>'+esc(x['disposition'])+'</td><td>'+esc(x['current_review'])+'</td></tr>' for x in ledger)
    covered=collections.defaultdict(set);matches=collections.defaultdict(collections.Counter)
    for x in read(P/'measured_known_candidate_paired.json'):
        member=x['member']['R1'];covered[x['rule_number']].add(member)
        matches[x['rule_number'],member].update(k for k in x['after']['matched_keys'] if k.startswith('diag'))
    inventory={x['rule_number']:x for x in read(P/'remaining_rules_inventory.json')};matrix=[]
    for n in SCOPE_NAMES:
        for m in inventory[n]['members']['R1']:
            matrix.append([n,m['key'],'有原始峰表' if m['key'] in covered[n] else '本轮集无对应原始峰表',dict(matches[n,m['key']])])
    paper_note='MIP2C原文正文明确称离子阱MS2产生CerP/CerP-H2O/Cer；Fig.5C图注写MS3，不能擅自改成无矛盾的原始MS2。此次骨架添加据正文，5A头基据明确MS2图；独立单链MS3产物未移植。本轮未取得MIP2C原始数值峰表。'
    page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>剩余规则深入核查与修复 · 2026-10-04</title><style>body{font:16px/1.6 system-ui;margin:0;background:#f4f6f8;color:#182634}main{max-width:1220px;margin:auto;padding:30px}section{background:white;padding:24px;border-radius:10px;margin:18px 0}h1,h2{line-height:1.25}table{border-collapse:collapse;width:100%;font-size:14px}td,th{border:1px solid #dce2e7;padding:8px;vertical-align:top;text-align:left}th{background:#eaf0f5}.scroll{overflow:auto}code{overflow-wrap:anywhere}input{padding:10px;width:90%;font-size:16px}a{color:#145e99}.note{background:#fff0ce;border-left:4px solid #ac7723;padding:15px}small{color:#546777}</style><main>'''
    page+='<h1>继续核查：缺失碎片、成员范围、实测与理论验证</h1><p>2026-10-04 · 生产规则仍为534条 · 产物定义10,868条 · 化学产物修改为第301、475条，另有名称/显示范围修正。</p>'
    page+='<section><h2>当前结论</h2><p>修复有依据的具体缺口后，通过本轮技术验证。不能据此宣称534条全部化学完整、所有加合物和异构体均已实测验收。</p><p>完整LipidExplorer调用load_database_condition、identify_record，候选生成和打分面对全库，输入没有类别/成员/加合物提示。修改前后的63张既有实测峰表无预期规则/成员丢失。48个生成MS2只用于程序、独立质量式及适用性测试。</p><p>本轮下载14个MassBank记录：6个常规FA高分辨率记录合格；6个AA-d8记录的源分子式/SMILES漏写D，单列探索性假设；1个为低分辨率，1个峰表不足以认证来源。不同碰撞能记录不是独立生物样本。</p></section>'
    page+='<section><h2>第475条：5位与15位碎片分开适用</h2><p>现有155/129/201只允许5-HpETE与5S-HpEPE。补充203→5-HpETE，113→15-HpETE，111和201→15S-HpEPE，219→两个15位成员。已有OxFA requiredAny加入对应新键；条件数量不增加、无requiredAll新增、无普通脂质新增门控。</p>'
    page+=table(['实测谱ID','成员','新增产物','理论m/z','实测m/z','ppm','相对强度'],[[x['spectrum_id'],x['member']['R1'],x['product_key'],f"{x['expected_mz']:.8f}",f"{x['observed_mz']:.8f}",f"{x['ppm']:.3f}",f"{x['relative_intensity']:.3f}"] for x in observations])
    page+='<p>15-HpETE的113/219不是本轮同物质原始谱验证：名义113/219见原始研究，精确式经论文描述的keto-like中间体和15-Oxo-ETE高分辨率峰推断。15S-HpEPE的111/219/201有三张既有同物质实测峰表支持。小产物存在不等于单峰专属性。</p><a href="measured_ms2_before_after.svg"><img src="measured_ms2_before_after.png" style="max-width:100%" alt="相同实测MS2峰表修改前后匹配变化"></a><p><a href="'+HP_URL+'">原始氢过氧化物CID研究</a> · <a href="'+HP_PROTOCOL+'">LIPID MAPS方法表</a> · <a href="'+HP_2019+'">2019实验方法及结构分析</a></p></section>'
    page+='<section><h2>第301条：二价MIP2C通路</h2><p>'+paper_note+'</p>'
    page+=table(['t18:0/h26:0产物','电荷对应理论m/z'],[[x['product_key'],f"{x['theoretical_mz']:.8f}"] for x in mip])
    page+='<p>新增3个骨架产物限制整体ceramide组成，不能分别确定两条链。采用游离LCB+游离脂肪酸−H2O的独立元素计算生成MS2，通过真实项目验证；不把生成谱当作实测谱。</p><p><a href="'+MIP_URL+'">Ejsing 2006原文 Fig.5及正文</a> · <a href="references/figure5-14.png">本地谱图与反应图</a></p></section>'
    page+='<section><h2>完整项目对照</h2>'+table(['证据','修改前','修改后'],[
        ['63张既有实测谱：预期规则返回',sum(x['before_rule'] for x in pairs if not x['synthetic']),sum(x['after_rule'] for x in pairs if not x['synthetic'])],
        ['48个生成MS2：预期规则返回',sum(x['before_rule'] for x in pairs if x['synthetic']),sum(x['after_rule'] for x in pairs if x['synthetic'])],
        ['程序异常',0,summary['pipeline_errors']],['预期规则/成员丢失',0,len(summary['paired_losses'])],
        ['全库独立元素重算通过','基线已验证',summary['independent_atom_summary']['elemental_targets_checked']],
        ['受影响场景质量/窗口控制','不作为实测',prep['context_controls']],
        ['成员适用性控制','不作为实测',prep['scope_checks']],['D成员名改动的公式/结构/质量等价','不作为实测',prep['isotope_equivalence_checks']]])
    if summary.get('production_release_verification'):
        release=summary['production_release_verification']
        page+='<p>正式路径<code>'+esc(release['production_library'])+'</code>已回放'+str(release['cases'])+'个案例：'+str(release['qualified_measured_cases'])+'个合格实测记录、'+str(release['generated_cases'])+'个生成MS2、'+str(release['exploratory_cases'])+'个同位素元数据冲突的探索性记录。预期规则与成员全部返回；候选身份、名次、匹配数等指标与候选版一致。完整prediction逐字段核对，仅容许1e−9以内浮点舍入，最大差值'+f"{release['maximum_numeric_difference']:.3g}"+'。<a href="production_release_verification.json">正式库回放证书</a></p>'
    page+='<p>3张15S-HpEPE实际鉴定：4→7、5→8、4→7个匹配产物；预期规则名次12→2。未改排序代码，变化来自碎片证据。生成谱中的稀疏诊断案例从缺失恢复，不能据此推算灵敏度或FDR。</p><p><a href="paired_project_comparison.csv">逐案例对照CSV</a> · <a href="changes.json">完整修改清单</a> · <a href="closure_summary.json">技术验证汇总</a></p></section>'
    page+='<section><h2>新下载FA数据与仍未证实的机制</h2><p>第1、2条额外R1-H2O实际相对[M-H]-少OH，而常规脱水少H2O，两者相差一个H。6张合格FA谱未提供该额外通路证据；无峰不证明化学绝对不可能。没有用AA-d8的错误原生分子式否定该库的D8结构，也没有将低分辨率237/238峰分配为自由基证据。</p>'
    page+=table(['MassBank记录','当前资格','普通脱水匹配','额外OH净丢失匹配','来源情况'],[[x['id'],x['qualified'],len(x['ordinary_dehydration_hits']),len(x['extra_radical_hits']),x['quality_status']] for x in fa])
    page+='<p>新增待证候选：AA-d8谱的212.240离子与C15H18D7相符，但来源未认证D位点；已运行探索性假设测试，未追加生产碎片。</p><p><a href="fa_fresh_data_review.json">逐来源质量审查及峰值</a> · <a href="references/massbank/manifest.json">下载来源及SHA256</a></p></section>'
    page+='<section><h2>38个旧事项逐项复核</h2><p>“显示名已澄清”不等于全部碎片化学已证明。12个只有前体相关离子的加合通路仍缺同条件诊断碎片依据；不跨加合物或衍生化方法照搬。CerP负离子磷酸头基已符合原始方法，不把缺链片自动视为错误。</p><input id="query" placeholder="筛选规则号、脂质类别或问题"><div class="scroll"><table id="issues"><thead><tr><th>规则</th><th>类别/通路</th><th>原事实</th><th>本轮处理</th><th>证据与边界</th></tr></thead><tbody>'+row_html+'</tbody></table></div></section>'
    page+='<section><h2>混合成员逐个的实测覆盖</h2><p>没有对应峰表的成员不由其他成员“代验证”。观察到固定小离子也不直接认证位置或立体结构。</p>'+table(['规则','成员','本轮实测覆盖','固定产物命中次数'],matrix)+'</section>'
    page+='<section><h2>备份、标识变化与复现</h2><p>7个专用D成员名注明dN，输出成员标识因此改变；旧/新对应在修改清单。AA-d8_20:4保留末尾20:4供现有项目解析；候选碳数、双键数、占位式和同位素数均逐项等价。9个混合范围显示名准确化，内部subclassKey保留兼容。第497条233键改237，准确质量不变，D留存化学仍待证。</p><p>生产SHA256：<code>'+esc(manifest.get('production_sha256','尚未写入生产'))+'</code></p><p><a href="libraryadd.before.xml">修改前备份</a> · <a href="libraryadd.repaired.xml">验证后的完整展开XML</a> · <a href="stage_manifest.json">版本清单</a></p><p>脚本：scripts/review_remaining_rules_20261004.py、scripts/finish_remaining_rules_20261004.py。LipidExplorer运行时代码SHA256全部保持一致。</p></section><script>document.getElementById("query").oninput=function(){let q=this.value.toLowerCase();document.querySelectorAll("#issues tbody tr").forEach(r=>r.style.display=r.textContent.toLowerCase().includes(q)?"":"none")}</script></main></html>'
    (P/'report.html').write_text(page,encoding='utf-8');print('Report',P/'report.html',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--deploy',action='store_true');ap.add_argument('--report',action='store_true');x=ap.parse_args()
    if x.deploy:deploy()
    else:closure()
    if x.report:report()
