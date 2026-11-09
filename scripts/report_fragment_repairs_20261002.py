#!/usr/bin/env python3
"""Build traceable fragment evidence tables and a Chinese handoff report."""
import csv
import hashlib
import html
import json
import math
import sys
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
from lxml import etree as ET

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from audit_library_coverage import write_csv
F=ROOT/'LipidExplorer/docs/validation/library_fragments_20261002'


def read(name):return json.loads((F/name).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def identity(r):
    return (r['class_key'],r['subclass_key'],r['class_keyID'],r['adduct'],r.get('details',{}).get('rule_local_index'))


def analyze(folder,dataset_name):
    data=read(dataset_name);before=F/(folder+'_before');after=F/(folder+'_after')
    # A semantic edit can rename original keys; additions with the same old
    # spelling are kept separate from the renamed original definition.
    changes=read('repair_log.json'); root=ET.parse(str(F/'libraryadd.before.xml')).getroot()
    maps={n:{p.get('productKey'):p.get('productKey') for p in r.findall('./productIonCondition/productIon')}
        for n,r in enumerate(root.findall('lipidIonCondition'),1)}
    modified=set();added={(c['rule_number'],c['product_key']) for c in changes if c['field']=='add'}
    for c in changes:
        if c['field']=='expression':modified.add((c['rule_number'],c['product_key']))
        if c['field']=='productKey':
            n=c['rule_number']
            maps[n]={k:c['after'] if v==c['before'] else v for k,v in maps[n].items()}
            modified={(rn,c['after'] if rn==n and key==c['before'] else key) for rn,key in modified}
    rows=[];transitions=[];new_peaks=set();lost_peaks=set();candidate_change=0
    summaries=[read(folder+'_'+side+'/benchmark_summary.json') for side in ['before','after']]
    assert summaries[0]['dataset_sha256']==summaries[1]['dataset_sha256']==sha(F/dataset_name)
    assert summaries[1]['library_sha256']==sha(F/'libraryadd.fragments.xml')
    assert summaries[0]['engine_sha256']==summaries[1]['engine_sha256']
    for s in data:
        a=json.loads((before/'predictions'/(s['id']+'.json')).read_text())
        b=json.loads((after/'predictions'/(s['id']+'.json')).read_text())
        for result,summary in [(a,summaries[0]),(b,summaries[1])]:
            assert result['library_sha256']==summary['library_sha256']
            assert result['dataset_sha256']==summary['dataset_sha256']
            assert result['engine_sha256']==summary['engine_sha256']
        ca={identity(r):r for r in a['prediction'].get('results',[])}
        cb={identity(r):r for r in b['prediction'].get('results',[])}
        correct=lambda r:r['class_key'] in s['expected_classes'] and (s['expected_adduct'] is None or r['adduct']==s['expected_adduct'])
        old_peaks={m['peak_index'] for r in ca.values() if correct(r) for m in r.get('details',{}).get('matched',[])}
        after_peaks={m['peak_index'] for r in cb.values() if correct(r) for m in r.get('details',{}).get('matched',[])}
        new_peaks.update((s['id'],p) for p in after_peaks-old_peaks)
        lost_peaks.update((s['id'],p) for p in old_peaks-after_peaks)
        if list(ca)!=list(cb):candidate_change+=1
        ma=a['metrics'];mb=b['metrics']
        if any(ma.get(k)!=mb.get(k) for k in ['class_rank','subclass_rank','class_adduct_rank']):
            transitions.append(dict(id=s['id'],reference_name=s['reference_name'],expected_adduct=s['expected_adduct'],
                before_class_rank=ma.get('class_rank'),after_class_rank=mb.get('class_rank'),
                before_class_adduct_rank=ma.get('class_adduct_rank'),after_class_adduct_rank=mb.get('class_adduct_rank'),
                before_top_identity=ma.get('top_identity'),after_top_identity=mb.get('top_identity'),
                before_top_adduct=ma.get('top_adduct'),after_top_adduct=mb.get('top_adduct')))
        for key,r in cb.items():
            if not correct(r):continue
            n=r['details']['rule_local_index']+1
            for m in r.get('details',{}).get('matched',[]):
                definition=(n,m['product_key'])
                if definition not in added and definition not in modified:continue
                known=None
                if s['reference_name']=='N-oleoyl-D-erythro-sphingosine':known='Cer(d18:1_18:1)'
                if 'lactosyl' in s['reference_name'].lower() and 'd18:1/8:0' in s['reference_name']:known='Hex2Cer(d18:1_8:0)'
                rows.append(dict(dataset=folder,id=s['id'],reference_name=s['reference_name'],reference_url=s['reference_url'],
                    rule_number=n,class_key=r['class_key'],subclass_key=r['subclass_key'],adduct=r['adduct'],
                    candidate_identity=r['class_keyID'],reference_chain_identity=known,
                    chain_identity_checked=(known==r['class_keyID']) if known else None,
                    definition_type='added' if definition in added else 'corrected_expression',
                    **m,new_observed_peak_in_class_adduct_top10=(s['id'],m['peak_index']) in new_peaks,
                    limitation='Class/adduct candidate match is not unique chain or isomer confirmation; duplicate candidate assignments are not independent observations.'))
    write_csv(F/(folder+'_changed_fragment_matches.csv'),rows)
    (F/(folder+'_changed_fragment_matches.json')).write_text(json.dumps(rows,ensure_ascii=False,indent=2))
    write_csv(F/(folder+'_reference_transitions.csv'),transitions)
    (F/(folder+'_reference_transitions.json')).write_text(json.dumps(transitions,ensure_ascii=False,indent=2))
    return dict(records=len(data),source_name_groups=len({(s['source'],s['reference_name']) for s in data}),
        class_labels=len({c for s in data for c in s['expected_classes']}),
        before=summaries[0]['groups']['all'],after=summaries[1]['groups']['all'],
        settings=summaries[1]['parameters'],
        changed_fragment_candidate_assignments=len(rows),
        distinct_corrected_definitions_with_matches=len({(r['rule_number'],r['product_key']) for r in rows if r['definition_type']=='corrected_expression'}),
        distinct_added_definitions_with_matches=len({(r['rule_number'],r['product_key']) for r in rows if r['definition_type']=='added'}),
        spectra_with_changed_fragment_matches=len({r['id'] for r in rows}),
        unique_changed_fragment_measured_peaks=len({(r['id'],r['peak_index']) for r in rows}),
        class_adduct_top10_new_measured_peaks=len(new_peaks),class_adduct_top10_lost_measured_peaks=len(lost_peaks),
        candidate_list_changes=candidate_change,reference_metric_transitions=transitions)


def parity():
    if not (F/'benchmark_production/benchmark_summary.json').exists():return None
    a=read('benchmark_after/benchmark_summary.json');b=read('benchmark_production/benchmark_summary.json')
    assert a['library_sha256']==b['library_sha256']==sha(ROOT/'libraryadd.xml')
    assert a['dataset_sha256']==b['dataset_sha256'] and a['engine_sha256']==b['engine_sha256']
    strict_different=[];matched_display_order=[];numeric_roundoff=[];semantic_different=[]
    max_deltas=defaultdict(float)
    def normalized(value):
        if isinstance(value,dict):
            return {k:(sorted((normalized(x) for x in v),key=lambda x:(x.get('product_local_index',-1),x.get('target_ordinal',-1),x.get('peak_index',-1),x.get('product_key',''))) if k=='matched' and isinstance(v,list) else normalized(v)) for k,v in value.items()}
        if isinstance(value,list):return [normalized(x) for x in value]
        return value
    def equivalent(x,y,key=''):
        if x==y:return True
        if isinstance(x,dict) and isinstance(y,dict):
            return x.keys()==y.keys() and all(equivalent(x[k],y[k],k) for k in x)
        if isinstance(x,list) and isinstance(y,list):
            return len(x)==len(y) and all(equivalent(u,v,key) for u,v in zip(x,y))
        # The independent runs differ only at floating point addition precision
        # in reported target masses/ppm. Preserve exact candidate order, scores,
        # observed peaks and product assignments; bound these two fields only.
        tolerances={'theoretical_mz':1e-9,'ppm_error':1e-7}
        if key in tolerances and isinstance(x,(int,float)) and isinstance(y,(int,float)):
            max_deltas[key]=max(max_deltas[key],abs(x-y))
            return math.isfinite(x) and math.isfinite(y) and abs(x-y)<=tolerances[key]
        return False
    for s in read('experimental_dataset.json'):
        x=read('benchmark_after/predictions/'+s['id']+'.json')['prediction']
        y=read('benchmark_production/predictions/'+s['id']+'.json')['prediction']
        if x!=y:
            strict_different.append(s['id'])
            nx,ny=normalized(x),normalized(y)
            if nx==ny:matched_display_order.append(s['id'])
            elif equivalent(nx,ny):numeric_roundoff.append(s['id'])
            else:semantic_different.append(s['id'])
    result=dict(records=a['groups']['all']['records'],strict_json_differences=strict_different,
        matched_array_display_order_only=matched_display_order,numeric_roundoff_with_optional_display_order=numeric_roundoff,
        max_absolute_numeric_deltas=dict(max_deltas),numeric_tolerances={'theoretical_mz_Da':1e-9,'ppm_error':1e-7},
        semantic_differences=semantic_different,
        ordered_candidates_scores_and_peak_assignments_identical=not semantic_different,
        library_sha256=a['library_sha256'],engine_sha256=a['engine_sha256'])
    (F/'production_parity.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
    assert not semantic_different,result
    return result


def main():
    summary=read('repair_summary.json');summary['runtime_unchanged']=False
    audit=read('audit_after/summary.json');independent=read('independent_audit/summary.json');sem=read('semantic_summary.json')
    assert audit['sha256']==independent['library_sha256']==sem['library_sha256']==summary['staged_sha256']
    assert sem['failures']==0
    measured=analyze('benchmark','experimental_dataset.json')
    nominal=analyze('nominal','nominal_ms2/experimental_dataset.json')
    assert nominal['settings']['product_ppm']==1000.
    assert '47 passed' in (F/'tests.log').read_text()
    adduct_worse=sum(r['before_class_adduct_rank']==1 and r['after_class_adduct_rank']!=1 for r in measured['reference_metric_transitions'])
    adduct_better=sum(r['before_class_adduct_rank']!=1 and r['after_class_adduct_rank']==1 for r in measured['reference_metric_transitions'])
    matches=read('benchmark_changed_fragment_matches.json')
    changes=read('repair_log.json'); added=[]
    for c in changes:
        if c['field']!='add':continue
        hit=[r for r in matches if r['rule_number']==c['rule_number'] and r['product_key']==c['product_key']]
        added.append(dict(rule_number=c['rule_number'],class_key=c['class_key'],subclass_key=c['subclass_key'],product_key=c['product_key'],
            source_url=c['source_url'],evidence_type=c['evidence_type'],
            real_8ppm_MS2_records=len({r['id'] for r in hit}),
            reference_records=sorted({r['id'] for r in hit}),
            observed_mz=sorted({r['observed_mz'] for r in hit}),
            ppm_errors=sorted({r['ppm_error'] for r in hit}),
            native_library_MS2_verified=bool(hit),
            note='文献/结构迁移依据与本次真实 MS2 数值匹配分开记录；未命中不等于不存在。'))
    write_csv(F/'added_fragment_evidence.csv',added)
    (F/'added_fragment_evidence.json').write_text(json.dumps(added,ensure_ascii=False,indent=2))
    write_csv(F/'all_changes.csv',changes)
    remaining=defaultdict(list)
    for row in read('audit_after/issues.json'):
        if row['kind'] in {'molecular_ions_only','fixed_fragments_only_multichain'}:
            k=(row['kind'],row['rule_number'],row['class_key'],row['subclass_key'],row['adduct'])
            remaining[k].append(row['sample'])
    gaps=[dict(kind=k[0],rule_number=k[1],class_key=k[2],subclass_key=k[3],adduct=k[4],samples=v) for k,v in remaining.items()]
    write_csv(F/'remaining_fragment_coverage.csv',gaps)
    modified_rules=sorted({c['rule_number'] for c in changes})
    inventory={r['rule_number']:r for r in read('audit_after/inventory.json')}
    rule_rows=[dict(rule_number=n,class_key=inventory[n]['class_key'],subclass_key=inventory[n]['subclass_key'],
        fields=dict(Counter(c['field'] for c in changes if c['rule_number']==n)),
        source_urls=sorted({c['source_url'] for c in changes if c['rule_number']==n and c['source_url']})) for n in modified_rules]
    write_csv(F/'modified_rules.csv',rule_rows)
    examples=[r for r in matches if r['chain_identity_checked'] is True and (r['product_key']=='FAMIDE(R2)-H__variant_1' or r['product_key']=='Hexose-H')]
    # A fixed glycan head is a class/substructure observation even if the exact
    # reference-chain candidate did not survive the global Top10 limit.
    if not any(r['product_key']=='Hexose-H' for r in examples):
        examples+=([r for r in matches if r['product_key']=='Hexose-H'][:1])
    examples=[r for i,r in enumerate(examples) if (r['id'],r['product_key']) not in {(v['id'],v['product_key']) for v in examples[:i]}]
    write_csv(F/'experimental_examples.csv',examples)
    result=dict(created_utc=datetime.now(timezone.utc).isoformat(),repair=summary,audit=audit,independent_audit=independent,
        semantics=sem,experimental=measured,nominal_exploratory=nominal,production_parity=parity(),
        runtime_patch=read('runtime_patch_manifest.json'),
        tests_log='tests.log',remaining_fragment_paths=gaps,
        limitations=['This is a selected reference regression set, not an independent accuracy/FDR study.',
            'No authentic native ganglioside numeric MS2 records were available in this replay; published spectra/structures support transfers, not per-rule empirical validation.',
            'Only one of 66 new fragment definitions has native numerical MS2 matches in this dataset; this is evidence coverage, not proof the remaining definitions are absent.',
            '37 low-precision Chubu Univ spectra are retained unchanged in the 8-ppm regression and separately inspected at 1000 ppm; the wider inspection is not high-resolution or specificity validation.',
            '16 molecular-only and seven fixed-only multichain rule/adduct paths remain; no speculative universal fragments or new evidence gates were introduced.',
            'Several existing SM products have primary MS3 support, not direct MS2 validation; their existing levels are preserved.',
            'Subclass keys, including historical Hex3Cer naming, are preserved for compatibility; display names were corrected.'])
    (F/'report_summary.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
    sources=[]
    for p in sorted((F/'references').iterdir()):
        if p.is_file():sources.append(dict(file=p.name,sha256=sha(p),bytes=p.stat().st_size))
    (F/'source_files_manifest.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2))
    esc=html.escape
    def table(headers,rows):
        return '<table><thead><tr>'+''.join('<th>'+esc(str(h))+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'
    group_rows=[['Cer、MGMG/DGMG/SQMG','纠正负离子碎片继承甲酸/乙酸加合物的质量偏移；单电荷片段采用正确的脱加合公式'],
        ['PC、SM、LSM','纠正去甲基/去胆碱碎片组成；PC 羧基规则分开保留去质子和去甲基路径，并修复父子引用'],
        ['GM/GD/GT/GQ','修正负离子 FA/LCB 链位点及单电荷头基；补齐 308、292/274、454、657 等缺失定义'],
        ['GD1a/GD1b','归档 GD1a 两个不符合分支结构的双唾液酸碎片；纠正 GD1b 结构模板，分子式不变'],
        ['Hex2Cer/Hex3Cer','补入 179.0561、341.1089 糖头；纠正脂肪酸片段脱加合公式和 Hex3Cer 显示名称']]
    evidence_rows=[[r['id'],r['reference_name'],r['product_key'],f"{r['theoretical_mz']:.7f}",f"{r['observed_mz']:.7f}",f"{r['ppm_error']:+.3f}",'核对具体链组成' if r['chain_identity_checked'] is True else '糖头/类别证据'] for r in examples[:8]]
    installation=read('installation_manifest.json') if (F/'installation_manifest.json').exists() else None
    state='已安装并完成正式库回放' if result['production_parity'] and installation else '修复稿验证中，尚未完成正式库回放'
    body=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>脂质规则库修复与碎片核对 2026-10-02</title>
<style>body{{font-family:system-ui,sans-serif;max-width:1120px;margin:36px auto;padding:0 22px;line-height:1.7;color:#152430}}h1,h2{{line-height:1.3}}table{{border-collapse:collapse;width:100%;font-size:14px;margin:18px 0}}td,th{{border:1px solid #d8e0e7;padding:8px;text-align:left;vertical-align:top}}th{{background:#edf4f8}}code{{overflow-wrap:anywhere}}a{{color:#065f94}}.note{{background:#fff6df;padding:16px;border-left:4px solid #dfaa34}}.good{{background:#e8f4ed;padding:16px}}small{{color:#546777}}</style>
<h1>脂质规则库：规则修复与碎片核对</h1><p>2026-10-02 · {state}</p>
<p class="good">533 条规则，10,626 个碎片定义。本轮修改 44 条规则，修正 {summary['distinct_expression_definitions_modified']} 个原有碎片表达式，新增 66 个定义，归档 2 个错误定义。评分公式、前体加合形式和现有证据门控均保持不变。另修复一处规则对象缓存身份问题。</p>
<h2>修改内容</h2>{table(['类别','修复'],group_rows)}
<p>PC 去甲基碎片依据<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7345884/">标准品负离子 MS2</a>及<a href="https://doi.org/10.1016/j.ijms.2006.04.001">加合物解离机制</a>。Cer 碎片依据<a href="https://doi.org/10.1186/s13321-017-0205-3">实验与计算谱对照研究</a>；没有将计算谱标为实测谱。</p>
<p>神经节苷脂依据<a href="https://doi.org/10.1007/s10719-015-9604-8">原始负离子 MS2 研究</a>、<a href="https://www.nature.com/articles/s41467-024-53032-8">原始 GD1a/GD1b 与 GT1/GQ1 MS2 研究</a>、<a href="https://www.lipidmaps.org/tools/ms/glycosylcer_gen.html">LIPID MAPS 糖链定义</a>和下载保存的官方结构记录。341.1089 的<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3617242/">实验依据来自释放糖链</a>，向原生 GSL 迁移尚需对应 MS2 谱验证。</p>
<h2>使用实际 LipidExplorer 项目测试</h2>
<p>调用 <code>LipidExplorer.prediction.identify_record</code>，全类别搜索，不提供已知类别或加合物约束。860 条真实数字 MS2：467 条 LIPID MAPS、393 条 MassBank；{measured['source_name_groups']} 个来源/名称组合，{measured['class_labels']} 个类别标签。原始前体、峰 m/z 和强度均未改写。重复碰撞能量谱不是独立分子。</p>
{table(['检查','结果'],[['前体/碎片容差','8 ppm / 8 ppm'],['运行异常',measured['after']['errors']],['参考类别 Top10 命中',str(measured['before']['class_top10'])+' → '+str(measured['after']['class_top10'])],['参考类别首位命中',str(measured['before']['class_top1'])+' → '+str(measured['after']['class_top1'])],['类别及加合形式首位命中',str(measured['before']['class_adduct_top1'])+' → '+str(measured['after']['class_adduct_top1'])]])}
<p>这些数字仅用于修复回归，不能作为总体鉴定准确率。未开展排序优化。类别及加合形式首位结果有 {adduct_worse} 条变差、{adduct_better} 条改善，具体见 <a href="benchmark_reference_transitions.csv">回归差异表</a>。两条变差谱均是同一羧基 PC 标准品的重复采集：参考 -H 候选仍在 Top10，未新增门控或回退正确的碎片公式。</p>
<h2>实测碎片例子</h2>{table(['谱编号','标准品','碎片','理论 m/z','实测 m/z','ppm','证据范围'],evidence_rows)}
<p>本轮 {measured['distinct_corrected_definitions_with_matches']} 个修正定义、{measured['distinct_added_definitions_with_matches']} 个新增定义在正确类别/加合物的候选中有数字 MS2 匹配。不同候选对同一实测峰的重复赋值不构成独立证据；部分修正片段与旧有正确的子路径共用同一峰。</p>
<h2>全库检查</h2>
{table(['检查','结果'],[['规则/加合形式组合',audit['rule_adduct_pairs']],['合法代表样本/生成碎片目标',str(audit['evaluated_rule_adduct_samples'])+' / '+str(audit['numeric_targets'])],['单个位点替换结构检查',independent['structure_option_checks']],['不同完整结构',independent['distinct_complete_structures']],['独立组成、链位点、原始数据和结构语义检查',sem['checks']],['结构、元素、电荷、表达式与父子引用硬错误','0'],['已有回归测试','47 passed']])}
<p>GD1b 模板已与官方结构匹配；16 条神经节苷脂骨架在去除立体标记后均与 LIPID MAPS 对应结构一致。结构检查采用合法代表及单个位点替换，未枚举所有链组合。</p>
<h2>仍需对应实验数据的范围</h2><div class="note"><p>不能把“无已知硬错误”说成“533 条规则的全部碎片都已经实测验证”。本次回放没有可用的原生神经节苷脂数字 MS2；66 个新增定义中，目前只有 Hex2Cer 的 179.0561 在这套数据里有数字实测匹配，其余保留文献或结构迁移证据等级。</p>
<p>另有 16 个规则/加合形式路径仅产生分子离子，7 个多链路径只有固定头基，详见下表。缺少对应实验谱时，没有为它们猜测通用碎片，也没有新增门控。</p>
<p>37 条 Chubu Univ 谱的产物 m/z 精度不足：原始峰仍保留在 8 ppm 配对回归中，另以 1000 ppm 做探索检查。探索检查不能作为高分辨率碎片验证或特异性证明。部分 SM 原有碎片只有<a href="https://patents.google.com/patent/JP2006226730A/en">原始 MS3 描述</a>支持，本轮保留原有 level，未宣称全部 MS2 可见。</p></div>
{table(['缺口类型','规则','类别','子类','加合形式'],[[r['kind'],r['rule_number'],r['class_key'],r['subclass_key'],r['adduct']] for r in gaps])}
<h2>复核文件</h2><ul><li><a href="all_changes.csv">逐项变更 CSV</a> · <a href="repair_log.json">含来源和证据等级的完整日志</a> · <a href="modified_rules.csv">44 条规则索引</a></li>
<li><a href="added_fragment_evidence.csv">66 个新增碎片的证据与实测覆盖</a> · <a href="benchmark_changed_fragment_matches.csv">8 ppm 实测匹配明细</a> · <a href="nominal_changed_fragment_matches.csv">1000 ppm 探索匹配，独立标记</a></li>
<li><a href="semantic_summary.json">语义验证</a> · <a href="independent_audit/summary.json">独立全库审计</a> · <a href="runtime_patch.diff">缓存身份修复 diff</a> · <a href="tests.log">测试日志</a></li>
<li><a href="libraryadd.before.xml">原规则库备份</a> · <a href="installation_manifest.json">安装记录</a> · <a href="production_parity.json">正式库与修复稿回放一致性</a> · <a href="report_summary.json">完整汇总 JSON</a> · <a href="reproduce.sh">复现命令</a></li></ul>
<p><small>正式规则库 SHA256：<code>{summary['staged_sha256']}</code>。数据、项目代码、来源文件均记录校验值，可按命令复现。</small></p></html>'''
    (F/'report.html').write_text(body)
    print(json.dumps(dict(repair=summary,experimental=measured,nominal=nominal,production_parity=result['production_parity']),ensure_ascii=False,indent=2))


if __name__=='__main__':main()
