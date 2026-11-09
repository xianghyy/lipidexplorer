#!/usr/bin/env python3
"""Build the reviewable Chinese repair report from frozen project API results."""
from pathlib import Path
from collections import Counter,defaultdict
import csv
import hashlib
import html
import json
import math
import re
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from audit_library_coverage import write_csv
F=ROOT/'LipidExplorer/docs/validation/library_repair_round2_20261001'


def read(name):return json.loads((F/name).read_text())
def esc(value):return html.escape(str(value))


def main():
    log=read('repair_log.json');before=read('benchmark_before/benchmark_summary.json');after=read('benchmark_after/benchmark_summary.json')
    audit=read('independent_audit/summary.json');meta=read('independent_audit/metadata_summary.json');focus=read('focused_validation.json')
    library_hash=hashlib.sha256((F/'libraryadd.repaired.xml').read_bytes()).hexdigest()
    assert library_hash==log['destination_sha256']==after['library_sha256']==audit['library_sha256']==meta['library_sha256']==focus['library_sha256']
    assert before['dataset_sha256']==after['dataset_sha256']
    assert after['groups']['all']['errors']==0
    assert not audit['structure_flag_counts'] and not audit['static_flag_counts']
    assert audit['elemental_flag_counts'].get('heavy_atom_excess',0)==0
    assert meta['undefined_submod_filters']==meta['cross_category_class_keys']==0
    test_log=(F/'tests.log').read_text();assert re.search(r'28 passed',test_log) and 'failed' not in test_log
    dataset=read('experimental_dataset.json');b={r['id']:r for r in read('benchmark_before/benchmark_rows.json')};a={r['id']:r for r in read('benchmark_after/benchmark_rows.json')}
    paired=[];scopes=Counter();grade_counts=Counter();per_class={};per_cohort={};member_results=[]
    for sample in dataset:
        sid=sample['id'];br=b[sid];ar=a[sid]
        result=read('benchmark_after/predictions/'+sid+'.json')
        assert result['library_sha256']==library_hash and result['engine_sha256']==after['engine_sha256']
        top=result['prediction']['results'][0] if result['prediction']['results'] else {}
        scope=top.get('details',{}).get('evidence_scope','no_candidate');scopes[scope]+=1;grade_counts[top.get('grade','no_candidate')]+=1
        row=dict(id=sid,cohort=sample['cohort'],name=sample['reference_name'],expected_class=sample['expected_classes'][0],
            before_top_class=br['top_class'],after_top_class=ar['top_class'],before_identity=br.get('top_identity'),after_identity=ar.get('top_identity'),
            before_class_rank=br['class_rank'],after_class_rank=ar['class_rank'],before_subclass_rank=br['subclass_rank'],after_subclass_rank=ar['subclass_rank'],
            before_adduct_rank=br['class_adduct_rank'],after_adduct_rank=ar['class_adduct_rank'],
            after_grade=top.get('grade'),after_evidence_scope=scope,after_expected_member_rank=ar.get('member_rank'),
            class_top1_change=int(ar['class_rank']==1)-int(br['class_rank']==1),
            source_url=sample['reference_url'])
        paired.append(row)
        if sample.get('expected_members')==['Resolvin_D2-d5']:
            member_results.append({**row,'matched_products':[m['product_key'] for m in top.get('details',{}).get('matched',[])]})
    write_csv(F/'paired_identification.csv',paired)
    regressions=[r for r in paired if r['before_class_rank'] is not None and
        (r['after_class_rank'] is None or r['after_class_rank']>r['before_class_rank'])]
    write_csv(F/'ranking_regressions.csv',regressions)
    for field,dest in [('expected_class',per_class),('cohort',per_cohort)]:
        for key in sorted({r[field] for r in paired}):
            rows=[r for r in paired if r[field]==key]
            dest[key]=dict(records=len(rows),before_class_top1=sum(r['before_class_rank']==1 for r in rows),
                after_class_top1=sum(r['after_class_rank']==1 for r in rows),
                before_class_top10=sum(r['before_class_rank'] is not None for r in rows),
                after_class_top10=sum(r['after_class_rank'] is not None for r in rows))
    summary=dict(library_sha256=library_hash,dataset_sha256=after['dataset_sha256'],before=before['groups']['all'],after=after['groups']['all'],
        classes=per_class,cohorts=per_cohort,top_candidate_evidence_scopes=dict(scopes),top_candidate_grades=dict(grade_counts),
        ranking_regressions=regressions,Resolvin_D2_d5=member_results,tests_passed=28,
        affected_XML_rules=log['changed_rule_count'],conditional_rules=log['conditional_rules'],quarantined_fragments=log['quarantined_product_count'],
        new_lipid_chemical_categories=0,new_ordinary_lipid_gates=0,
        limitations=['The same measured peaks and identification parameters are used in both runs.',
            'Before/after changes include both the XML and the actual project matcher; this is a complete-system regression comparison.',
            'IA000166/167/168 were inspected to repair RvD2-d5 fragments; those three are development data, not an independent validation set.',
            'Other RvD2-d5 instrument/CE spectra cross-check applicability; these reference measurements are not biological replicates.',
            'Class ranking agreement is not exact chains, double-bond position, stereochemistry, sensitivity or FDR validation.',
            'No matching experimental MePC, TG[D5], DG[D5], FC[D7], CE[D7], GDCAE or exact Acylceramide MS2 was acquired in this round.',
            'The labelled TG and MePC repairs additionally have controlled API/independent mass checks, which are not counted as experimental spectra.'])
    production_message=''
    if (F/'benchmark_production/benchmark_summary.json').exists():
        prod=read('benchmark_production/benchmark_summary.json')
        assert prod['library_sha256']==library_hash and prod['dataset_sha256']==after['dataset_sha256']
        assert prod['engine_sha256']==after['engine_sha256'] and prod['groups']==after['groups']
        assert Path(prod['library']).resolve()==ROOT/'libraryadd.xml'
        exact=0;differences=[];list_order_differences=[]
        for sample in dataset:
            sid=sample['id']
            x=read('benchmark_after/predictions/'+sid+'.json')['prediction']
            y=read('benchmark_production/predictions/'+sid+'.json')['prediction']
            if x==y:exact+=1
            rx=x['results'];ry=y['results'];same=len(rx)==len(ry)
            for u,v in zip(rx,ry):
                same=same and all(u.get(k)==v.get(k) for k in ['rank','class_key','subclass_key','class_keyID','adduct','grade','matched_ions','total_theoretical_ions'])
                same=same and math.isclose(u['final_score'],v['final_score'],rel_tol=1e-9,abs_tol=1e-12)
                ux=[(m['product_key'],m['peak_index']) for m in u['details']['matched']]
                vy=[(m['product_key'],m['peak_index']) for m in v['details']['matched']]
                same=same and Counter(ux)==Counter(vy)
                if ux!=vy and Counter(ux)==Counter(vy) and sid not in list_order_differences:
                    list_order_differences.append(sid)
            if not same:differences.append(sid)
        assert not differences,differences
        replay=dict(actual_library=prod['library'],records=len(dataset),ranking_or_peak_assignment_differences=differences,
            exact_prediction_JSON_matches=exact,identification_entry='LipidExplorer.prediction.identify_record',
            equivalent_fragment_alias_list_order_differences=list_order_differences,
            float_score_comparison=dict(relative_tolerance=1e-9,absolute_tolerance=1e-12),
            sha256=library_hash,runtime_sha256=prod['runtime_sha256'])
        summary['production_replay']=replay
        (F/'production_parity.json').write_text(json.dumps(replay,ensure_ascii=False,indent=2))
        production_message=f'<p>已从正式路径 <code>/data1/xiahy/software/libraryadd.xml</code> 重新加载并完整重跑全部 558 张实验 MS2，与修复版结果相比，候选排名和峰归属差异为 0。{len(list_order_differences)} 张谱的等价碎片别名列表显示顺序有变化，归属集合和评分一致。详见 <a href="production_parity.json">正式库复跑核对</a>和 <a href="installation_manifest.json">安装与备份记录</a>。</p>'
    (F/'comparison_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    quarantine=[r for r in log['changes'] if r['field']=='quarantine']
    write_csv(F/'quarantined_fragments.csv',quarantine)
    grouped=defaultdict(list)
    for r in log['changes']:grouped[r.get('rule_number')].append(r)
    write_csv(F/'changed_rule_inventory.csv',[dict(rule_number=n,class_key=rows[0].get('class_key'),
        changes=len(rows),products=sorted({r['product_key'] for r in rows if r.get('product_key')})) for n,rows in grouped.items() if n])

    # Standalone scientific figure from the measured MassBank peak list.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sid='MSBNK-ISAS_Dortmund-IA000166'
    record=read('benchmark_after/predictions/'+sid+'.json');ref=record['reference'];prediction=record['prediction']['results'][0]
    peaks=ref['payload']['ms2'];maximum=max(p['intensity'] for p in peaks)
    fig,ax=plt.subplots(figsize=(10,3.5))
    ax.vlines([p['mz'] for p in peaks],0,[100*p['intensity']/maximum for p in peaks],color='#697585',lw=1.3)
    for m in prediction['details']['matched']:
        if m['product_key'].startswith('RvD2_diag_'):
            ax.vlines(m['observed_mz'],0,100*m['intensity']/maximum,color='#047857',lw=2)
            ax.annotate(f"{m['observed_mz']:.4f}\n{m['product_key']}",(m['observed_mz'],100*m['intensity']/maximum),
                xytext=(0,8),textcoords='offset points',fontsize=8,ha='center',color='#047857')
    ax.set(xlabel='Observed m/z',ylabel='Relative intensity (%)',xlim=(45,400),ylim=(0,120),
        title='Measured Resolvin D2-d5 MS2 — MassBank IA000166 (HCD 20 NCE)')
    ax.spines[['right','top']].set_visible(False);fig.tight_layout()
    fig.savefig(F/'Resolvin_D2_d5_MS2.png',dpi=180);fig.savefig(F/'Resolvin_D2_d5_MS2.svg');plt.close(fig)

    def table(headers,rows):
        return '<table><thead><tr>'+''.join('<th>'+esc(h)+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join(
            '<tr>'+''.join('<td>'+esc(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'
    btotal=summary['before'];atotal=summary['after'];total=atotal['records']
    metrics=table(['指标','修复前','修复后'],[
        ['真实 MS2 谱图数',total,total],['运行错误',btotal['errors'],atotal['errors']],
        ['类别 Top1',f"{btotal['class_top1']}/{total} ({btotal['class_top1']/total:.2%})",f"{atotal['class_top1']}/{total} ({atotal['class_top1']/total:.2%})"],
        ['类别 Top10',btotal['class_top10'],atotal['class_top10']],['亚类 Top1',btotal['subclass_top1'],atotal['subclass_top1']],
        ['类别与加合物同时 Top1',btotal['class_adduct_top1'],atotal['class_adduct_top1']]])
    class_table=table(['参考类别','谱图数','前 Top1','后 Top1'],[[k,v['records'],v['before_class_top1'],v['after_class_top1']] for k,v in per_class.items()])
    regression_table=table(['谱图 ID','参考类别','前类别名次','后类别名次','修复后首选'],[[r['id'],r['expected_class'],r['before_class_rank'],r['after_class_rank'],r['after_identity']] for r in regressions])
    repairs=[
        ['DG / DG[D5]','16、34','含铵碎片限于 +NH4；已有规则按相应加合物计算。'],
        ['FC / FC[D7] / CE[D7]','199、206、207','隔离无证据的含氮复制碎片 C3H1ON1。'],
        ['GDCAE','244','隔离三个错误的 Neu5Ac 唾液酸碎片。'],
        ['TXB / LTC4 组','439、441','由实际候选结构及加合物检查重元素来源，保留适用成员的合法碎片。'],
        ['TG[D5]','33','氨损失和两条三级甘油片段保留 D5；原有偏差 5.0313837 Da。'],
        ['FA','1、2','修复 COC(=O-)、短链羰基过价及六个 FIX 修饰的羰基括号正则。'],
        ['Resolvin D2-d5','500，OxFA_d_SPM 组','修复过价 [CH]；已有成员补全 141.0557 / 175.0765 断裂离子，仅作用于该成员，放宽已有标记 SPM 证据选择。'],
        ['MePC','224','用 +M 零加合质量的固有 +1 离子；两条脂肪酸损失使用自身三碳骨架；无新诊断离子硬门控。'],
        ['Acylceramide','38','隔离三条缺 R3 且含额外碳的 M 损失表达式，等待对应标准谱澄清。'],
        ['PC / LPC / LPG / Cer / LPIP2/3','40、85、86、88、91、94、117、120、145、151','去自循环；修正父子加合物适用性；固定头基不计链证据；清理两条不存在的修饰引用。'],
        ['标记 OxFA','19 条','去除 requiredAny 中已不存在的键，不增加 requiredAll 或 minAny。'],
        ['Seminolipid / Sulfonolipid','32、528、529','Seminolipid 仍用 SL；普通与氧化 Sulfonolipid 改用 Sulfonolipid，避免跨类别混合。']]
    checks=table(['检查','结果'],[
        ['单个位点结构检查',f"{audit['structure_option_checks']:,} 次；RDKit / 公式不一致 0"],
        ['代表碎片质量与元素检查',f"{audit['snapshot_target_count']:,} 个；重元素超母离子 0；无法独立重构 0"],
        ['父子自循环 / 互斥过滤 / 悬空证据引用','0'],['与名称不符的完整分子损失','0'],['氨损失质量不一致','0'],
        ['失效 FIX 修饰 / 未定义 subModFilter / 跨类别 classKey 冲突','0'],['旧可疑重元素峰受控复测','15 项均不再匹配原无效碎片'],
        ['全部 11 个 TXB / LTC4 成员',f"{focus['conditional_groups_emitted_targets']} 个有效目标；超来源重元素 0"],
        ['标记 SPM 成员适用性','8 个成员；38 个成员/极性组合；专属离子串用 0'],['回归测试','28 项通过'],
        ['未改变规则文本',f"{focus['byte_identical_untouched_rules']} 条逐字节相同"]])
    remaining=table(['剩余项','具体范围'],[
        ['MS2 覆盖不足','14 条规则 / 19 条加合路径仅有完整分子离子；15 条多链规则 / 19 条路径仅有固定碎片。'],
        ['同类异构体 / MePC 与普通 PC 竞争','不使用新硬门控；旧 493 张中 1 张 PC 类别 Top1 回退，新增 65 张改善 6 张，净提升 5 张。部分低分候选仍需要后续评分与独立样本验证。'],
        ['未取得对应实验标准谱','MePC、TG[D5]、DG[D5]、FC[D7]、CE[D7]、GDCAE、精确 Acylceramide；已完成必要的结构、质量或隔离处理，但不宣称实验验证。'],
        ['无 MS2 结构确认证据的首选候选',f"仅母离子匹配 {scopes.get('precursor_only',0)} 张；无 MS2 峰匹配 {scopes.get('no_ms2_match',0)} 张；均标为 Grade D，保留候选且不改变排序。"],
        ['元数据休眠项','423 个未声明加合路径的碎片定义；56 个无产物引用的 IGNORE 空匹配模式，保留备查。'],
        ['氢转移项','14 个仅 H 超来源的示例，属于 Na → H 加合物交换表达式；独立列出，未据此推断机制。']])
    rvd2_table=table(['实验谱 ID','原首选','新首选','对应成员名次'],[[r['id'],r['before_identity'],r['after_identity'],r['after_expected_member_rank']] for r in member_results])
    report=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>脂质规则库第二轮修复与真实 MS2 测试</title>
    <style>body{{font:16px/1.65 system-ui,sans-serif;color:#192a36;max-width:1180px;margin:32px auto;padding:0 24px}}h1{{font-size:28px}}h2{{margin-top:34px;font-size:22px}}table{{border-collapse:collapse;width:100%;margin:14px 0;font-size:14px}}th,td{{padding:9px 12px;border:1px solid #dce3e9;text-align:left;vertical-align:top}}th{{background:#edf4f8}}code{{overflow-wrap:anywhere}}a{{color:#12629a}}.note{{background:#f6f8fa;padding:14px 18px;border-left:4px solid #426b89}}img{{max-width:100%}}details{{margin:18px 0}}small{{color:#4c5b67}}</style>
    <h1>libraryadd.xml 第二轮修复与真实 MS2 测试</h1><p>2026-10-01 · LipidExplorer 项目实际鉴定入口 <code>LipidExplorer.prediction.identify_record</code></p>
    <div class="note">本轮修复 {log['changed_rule_count']} 条 XML 规则，另对两组混合成员增加候选元素有效性检查。规则仍为 533 条；隔离 13 个无效或待澄清碎片，补全已有 Resolvin D2-d5 成员的 2 个实验支持碎片。未扩充脂质化学类别，未新增普通脂质硬证据门控。</div>
    <h2>1. 项目鉴定测试</h2><p>558 张真实 MS2：493 张旧回归谱 + 65 张本轮相应谱，来自 LIPID MAPS 和 MassBank。全类别搜索；不输入参考类别或真实加合物；母离子及产物窗口均 8 ppm、强度阈值 0、Top10、允许标记候选；外部 4 进程，每个鉴定调用 1 worker。两轮原始峰表完全相同。</p>
    {metrics}{class_table}{production_message}<p>旧 493 张类别 Top1：472 → 471；新 65 张：38 → 44。该比较同时包含规则库和项目匹配程序修复，不是仅 XML 更换的单变量实验。参考类别排名一致不代表链、双键位置、立体构型或 FDR 已验证。</p>
    <h2>2. 实际修复内容</h2>{table(['规则类别','规则号','修复'],repairs)}
    <h2>3. 真实 Resolvin D2-d5 例子</h2><p>6 张 MassBank 谱由无候选变为对应成员 Top1；另一个 LIPID MAPS 标准由 Resolvin D3-d5 首选改为 Resolvin D2-d5。IA000166/167/168 用于检查和补全碎片，不能当作独立测试准确率。IA000358/359/360 及 LM_1278 用于其它仪器或采集条件的交叉核查；不同碰撞能不是独立生物样本。</p>
    <img src="Resolvin_D2_d5_MS2.png" alt="MassBank 实测 Resolvin D2-d5 MS2，标出两个合法且对应成员限定的片段"><p><small>原始峰表不变。MassBank 记录名明确为 d5，但来源分子式与 SMILES 错写未标记 RvD2；只调和参考组成 C22H27D5O5，未改测得的母离子或碎片值。6 条调和记录见 source_metadata_reconciliations.json。</small></p>{rvd2_table}
    <h2>4. 结构、表达式和受控检查</h2>{checks}<p>这里的受控峰与独立化学结构检查不计入 558 张实验谱。新增 subKeyFilter 由本项目 loader/model/scorer 共同支持；批量匹配需证明全部候选的元素有效性，无法证明时回退到逐候选匹配，避免把专属碎片串用给其它成员。</p>
    <h2>5. 排序回退与尚待解决的问题</h2>{regression_table}{remaining}
    <h2>6. 文件、备份与复现</h2><p>正式库路径：<code>/data1/xiahy/software/libraryadd.xml</code>。备份为本目录 <a href="libraryadd.before.xml">libraryadd.before.xml</a>；相关项目代码备份及其哈希见 <a href="baseline_manifest.json">baseline_manifest.json</a>。Sulfonolipid 的旧 SL 名称迁移涉及规则 528/529，历史结果或外部类别映射需按该说明解释。</p>
    <ul><li><a href="repair_log.json">逐字段修复日志</a> · <a href="changed_rule_inventory.csv">改变的规则清单</a> · <a href="quarantined_fragments.csv">隔离片段原定义</a></li>
    <li><a href="paired_identification.csv">558 张修复前后逐谱结果</a> · <a href="ranking_regressions.csv">全部排名回退</a> · <a href="comparison_summary.json">结果与限制 JSON</a></li>
    <li><a href="experimental_dataset.json">冻结实验输入</a> · <a href="experimental_excluded.json">未纳入来源及原因</a> · <a href="source_metadata_reconciliations.json">来源同位素元数据调和</a></li>
    <li><a href="evidence_gate_policy.json">无新增普通脂质门控检查</a> · <a href="focused_validation.json">受控与成员检查</a> · <a href="tests.log">28 项测试输出</a></li>
    <li><a href="independent_audit/summary.json">独立结构/元素审计</a> · <a href="audit_after/summary.json">项目生成碎片审计</a> · <a href="Resolvin_D2_d5_MS2.svg">可导出 SVG 谱图</a></li></ul>
    <details><summary>复现命令</summary><pre>cd /data1/xiahy/software
PY=/data1/xiahy/anaconda3/envs/software/bin/python
$PY scripts/repair_library_round2.py
$PY scripts/validate_round2_repairs.py
$PY -m pytest -q tests/test_library_fragment_feasibility.py tests/test_library_round2_repairs.py
$PY scripts/benchmark_library_repairs.py --library LipidExplorer/docs/validation/library_repair_round2_20261001/libraryadd.repaired.xml --dataset-folder LipidExplorer/docs/validation/library_repair_round2_20261001 --output /tmp/library_round2_reproduction --workers 4 --include-labeled</pre><p>修复前全系统基线使用当时的项目代码备份；只把原 XML 放到新匹配程序中运行，不能复现本报告的原全系统基线。</p></details>
    <p><small>最终库 SHA256：<code>{library_hash}</code><br>冻结实验输入 SHA256：<code>{after['dataset_sha256']}</code></small></p>
    <h2>7. 主要实验与文献来源</h2><ul><li><a href="https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-ISAS_Dortmund-IA000166">MassBank Resolvin D2-d5，IA000166</a>；记录 CC BY-SA，其原始 JSON、作者与许可均保留在 references。</li>
    <li><a href="https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa04030020">LIPID MAPS Resolvin D2-d5 标准谱</a>；本地保留标准谱数据库导出和来源记录。</li>
    <li><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11578181/">RvD2 / 17R-RvD2 的实测碎片文献（2024）</a>：支持 141 与 175 断裂离子；本轮不区分其立体异构体。</li>
    <li><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4766988/">磷脂甲基化与 MS/MS 文献（2016）</a>：用于 MePC 电荷和头基解释，不计为新增真实数值谱。</li></ul></html>'''
    (F/'REPORT.html').write_text(report,encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ['before','after','cohorts','top_candidate_evidence_scopes','tests_passed','affected_XML_rules']},ensure_ascii=False,indent=2))


if __name__=='__main__':main()
