#!/usr/bin/env python3
"""Produce a per-rule ledger, evidence limits, and a Chinese acceptance report."""
import hashlib
import html
import json
import sys
from collections import Counter,defaultdict
from pathlib import Path
from lxml import etree as E

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from audit_library_coverage import tokens,write_csv
F=ROOT/'LipidExplorer/docs/validation/library_path_closure_20261002'
F2=ROOT/'LipidExplorer/docs/validation/library_further_paths_20261002'

def load(p):return json.loads(p.read_text())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

UPDATES={
 5:('上一轮修复保留；Na 定性、数值谱缺口仍在','已补 FAHFA Na/NH4 并修正两处氢数；当前 860 谱不包含 FAHFA。不能把 NH4 或负离子验证计为 Na 验证。','原始 Na-HCD 数值谱尚未取得；本轮未增加推测产物。'),
 32:('Na 同条件数值谱未取得','原生 Seminolipid 负离子资料不能迁到 Na；脱硫酸 GalEAG 的 Na739→483 也不是该前体。','保留现有 Na 路径；只有前体证据，不能完成结构确认。'),
 72:('不饱和 CerP 负离子分链仍未验证','磷酸头有实验依据。上一轮原始谱来自二氢 CerP，不能当成该不饱和规则的真实分链验证。','保留 79/97 头；理论 ketene/acid 损失暂未加入。'),
 73:('二氢 CerP 原始 MS2 验证保留','两次技术重复来自同一个 d18:0/16:0 标准品在基质中；ketene 损失实测质量误差约 +0.982/−0.864 ppm。','只验证该标准和两个扫描；不证明所有 CerP 结构或总体选择性。'),
 217:('DAP 原生 −H 数值证据不足','公开资料常为邻苯二甲酸单酯代谢物或正离子二酯。它们不能直接验证 DAP−H；共同头离子也不唯一。','该路径的离子化与类别选择性仍需同前体实测谱。'),
 250:('上一轮 DGTS Na 产物保留','原生 Na 文献证据支持既有补充。新 DGTA 的 NL103 未迁给 DGTS；860 谱中没有直接 DGTS 参考。','不要把软件预测或同分异构体谱计为独立验证。'),
 298:('补 Na NL103；实验为定性证据','原文报告原生 DGTA Na 的 NL103。补 C4H9NO2 损失；精确组成是化学推断，Na 数值峰表和强度未取得。','双链都保留的 C2 产物只能支持总组成；未迁到 LDGTA。'),
 299:('LDGTA Na 缺数值证据','没有找到可用的同前体原生 CID/HCD MS2 数值谱；DGTA 和 EAD 的信息未直接迁移。','保留前体路径，模拟通过不等于实验有效。'),
 300:('上一轮 CDP-DG 修复保留；Na 未闭环','CDP-DG 的原文负离子峰表支持 18:1/16:0；不能验证 Na 路径。CMP+Na 的既有公式修复仍通过。','尚需原生 Na 数值 MS2；未凭其他加合新增产物。'),
 301:('修前体 CH2O、LCB 公式及链覆盖','恢复缺失 C3-OH 碳，改正 LCB 产物和 R1 朝向，补现有规则中的 d/t 与普通/α羟基酰链选项。t18:0/h26:0 的 −2H 前体符合文献质量。','−2H 头基支持类别和总组成；未把 MS3 单链产物当作 MS2 加入。'),
 307:('修正原有 LCB−H；Na 实验仍缺','原有负 LCB 产物缺氮且碳数错误，已改正。原生 NeuGc、NeuAc、甲基化样本及双 Na 前体有区别。','不把 NeuAc292 或衍生化谱复制到原生 NGcGM3+Na。'),
 312:('ASHexCer Na 仍缺数值谱','结构与元素组成检查通过；NMR/FAB 或不同 O-酰化位点的资料不足以确定本规则 Na-MS2 产物。','保留候选层次；未加入未经验证的位点特异离子。'),
 332:('修正 +O 模板多一个碳的问题','第 332–334 条改成母体加一个 O，碳数和 H 数不增加。单 O 模型仍不能定位氧化位点。','末端 OH 只是组成代表结构，不是实验定位；不覆盖全部氧化类型。'),
 336:('Vitamin D3 Na 有条件的碎裂限制','独立 PubChem 图与现有模板相同，C27H44O 正确。2021 原生 Na 在 10eV 下几乎不碎裂，支持该条件下保留前体。','不能外推到全部能量，也不能覆盖全部维生素 D 衍生物。'),
 338:('修正 ASG(Br) 身份和前体','Brassicasterol 应为 C28H46O，旧模板漏一个侧链碳和环双键。16:0 ASG 由 C49H86O7 改为 C50H86O7。','Na-MS2 仍未取得；其他 ASG 的碎片不能直接替代验证。'),
 528:('Sulfonolipid Na 仍缺同结构实测谱','capnine 类与无 N 的 IOR-1 磺脂不同。IOR-1 的 Na 中性丢失不用于该 N-酰化 capnine 模型；m 链双方向错误另行修复。','现有式与真实离子可观测性分别记录；不把异类谱当作验证。'),
 531:('Dihydrocholesterol Na 仍为前体路径','上一轮脱水质子化胆甾烷醇图谱验证不属于 Na。本轮不把该批峰迁到 Na。','Na 模型的实验鉴定能力尚未证明。'),
 532:('找到缺失名义碎片，但精确式未确定','2012 原始补充方法报告 DHE APCI 377.301→157.200、CE36、Q3单位分辨率。这确认约 157 的产物路径。','不能唯一推出高分辨率式或把157.200当8ppm峰；候选 C12H13+ 未直接写入规则。'),
 533:('BA 泛名实际只描述 LCA；三加合受限','当前模板是 C24H40O3 的 lithocholic acid。Na、formate、acetate 路径无同前体数值闭环；去加合的 M−H 不提供羟基位置。','不是全胆汁酸覆盖；860 谱中的 LCA−H 不计为这三个 BA 路径验证。')}

def main():
    stage=F/'libraryadd.closure.xml';sh=digest(stage)
    build=load(F/'build_summary.json');sem=load(F/'semantic_summary.json')
    audit=load(F/'audit_final/summary.json');reaudit=load(F/'reaudit_final/summary.json')
    regression=load(F/'regression_comparison.json');meta=load(F/'metadata_final/metadata_summary.json')
    assert sh==build['after_sha256']==audit['sha256']==reaudit['library_sha256']==meta['library_sha256']
    assert sem['failed']==0
    refs=load(ROOT/'LipidExplorer/docs/validation/library_fragments_20261002/experimental_dataset.json')
    oldreview=load(F2/'review_19_further.json');review=[]
    for old in oldreview:
        n=old['rule_number'];status,fact,limit=UPDATES[n]
        row=dict(rule_number=n,class_key=old['class_key'],adduct_paths=old['original_sparse_adducts'],
            current_status=status,fact_and_completed_work=fact,evidence_limit=limit,
            earlier_source_urls=old['source_urls'],all_adducts_experimentally_validated=False)
        if n==532:row['primary_source_url']='https://ars.els-cdn.com/content/image/1-s2.0-S002222752034517X-mmc1.pdf'
        if n in [301,73]:row['primary_source_url']='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf' if n==301 else 'https://www.ebi.ac.uk/metabolights/MTBLS1376'
        if n==336:row['primary_source_url']='https://doi.org/10.1016/j.foodchem.2021.129588'
        if n==298:row['primary_source_url']='https://doi.org/10.1002/rcm.7818'
        review.append(row)
    assert len(review)==19
    write_csv(F/'review_19_closed.csv',review)
    (F/'review_19_closed.json').write_text(json.dumps(review,ensure_ascii=False,indent=2))
    x=E.parse(str(stage)).getroot();rules=x.findall('lipidIonCondition')
    changed=defaultdict(list)
    for r in load(F/'changes.json'):
        if r['rule_number']:changed[r['rule_number']].append(r)
    issues=load(F/'audit_final/issues.json');byrule=defaultdict(list)
    for r in issues:byrule[r['rule_number']].append(r)
    shared=set(build['shared_definition_affected_rules'])
    evidence=Counter((r['expected_classes'][0],(r.get('expected_subclasses') or [''])[0],r['expected_adduct']) for r in refs)
    rule_rows=[]
    for n,a in enumerate(rules,1):
        # Same class/subclass/adduct labels do not prove every rule or fragment
        # was exercised. These counts are an explicit coverage hint only.
        label_refs=sum(count for (cl,sub,ak),count in evidence.items() if cl==a.get('classKey') and sub==a.get('subclassKey') and ak in tokens(a.findtext('adductIonCondition')))
        rule_rows.append(dict(rule_number=n,class_key=a.get('classKey'),subclass_key=a.get('subclassKey'),
            adducts=sorted(tokens(a.findtext('adductIonCondition'))),fragment_definitions=len(a.find('productIonCondition')),
            changed_definition_count=len(changed[n]),shared_substituent_repair_affects_rule=n in shared,
            current_library_sha256=sh,static_numeric_and_single_site_checks='通过；非全组合或实验验证',
            representative_coverage_flags=sorted({r['kind'] for r in byrule[n]}),
            matching_label_reference_count_in_860=label_refs,
            matching_labels_are_not_exact_rule_experimental_validation=True,
            experimental_all_fragments_validated=False))
    write_csv(F/'rule_533_ledger.csv',rule_rows)
    # Preserve failed download records and flag invalid cache bodies explicitly.
    manifest=[]
    for r in load(F/'source_manifest.json')+load(F/'source_manifest2.json')+load(F/'parent_sources.json'):
        r=dict(r);name=r.get('name') or r.get('filename') or r.get('file')
        p=F/'references'/name if name else None
        if p and not p.exists() and (F/'references'/('parent_'+name+'.json')).exists():
            p=F/'references'/('parent_'+name+'.json');r['cached_filename']=p.name
        if p and p.exists():
            b=p.read_bytes();r['current_file_sha256']=hashlib.sha256(b).hexdigest()
            if name.endswith('.bioc.xml'):
                try:r['usable']=bool(E.fromstring(b).xpath('//passage/text/text()'))
                except E.XMLSyntaxError:r['usable']=False
            elif name.endswith('.html') and b'preparing to download' in b.lower():r['usable']=False
        manifest.append(r)
    manifest.append(dict(name='vitamin_d3_pubchem.json',url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/cholecalciferol/property/MolecularFormula,CanonicalSMILES/JSON',usable=True,current_file_sha256=digest(F/'references/vitamin_d3_pubchem.json')))
    manifest.append(dict(name='Ejsing2006.pdf',local_file=str(ROOT/'LipidExplorer/docs/validation/library_sparse_paths_20261002/references/Ejsing2006.pdf'),url='https://publications.mpi-cbg.de/Ejsing_2006_572.pdf',usable=True,current_file_sha256=digest(ROOT/'LipidExplorer/docs/validation/library_sparse_paths_20261002/references/Ejsing2006.pdf')))
    (F/'source_manifest_reviewed.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
    a=regression['after_metrics'];b=regression['before_metrics']
    summary=dict(library_sha256=sh,rules=533,fragment_definitions=audit['fragment_definitions'],
        direct_modified_rules=build['modified_rule_count'],affected_rules_including_shared_definitions=build['all_affected_rule_count'],
        checked_previous_rules=19,checked_sparse_adduct_paths=18,
        semantic=sem,real_860=regression,remaining_coverage=reaudit['coverage'],
        evidence_gates_changed=False,ordinary_lipid_gates_added=False,runtime_and_ranking_changed=False,
        acceptance='本轮有证据支持的修复及程序回归通过；未达到533条全部碎片、全部加合、全部结构的实验验收。',
        unresolved_evidence='原生同加合数值MS2缺口、DHE约157产物精确式、+O氧化位置/类型、BA模板泛名范围。',
        simulations_are_experimental=False)
    (F/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    esc=lambda v:html.escape(str(v))
    rows=''.join('<tr>'+''.join('<td>'+esc(v)+'</td>' for v in [r['rule_number'],r['class_key'],r['current_status'],r['fact_and_completed_work'],r['evidence_limit']])+'</tr>' for r in review)
    report=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>533条脂质规则审计与修复</title>
<style>body{{font:16px/1.65 system-ui,sans-serif;max-width:1280px;margin:32px auto;padding:0 24px;color:#17233b}}h1,h2{{line-height:1.3}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{border:1px solid #ccd5e2;padding:9px;vertical-align:top}}th{{background:#eef3f9}}code{{word-break:break-all}}.note{{background:#fff3d5;padding:16px}}a{{color:#175fb4}}</style>
<h1>libraryadd.xml：533 条规则逐条计算审计、身份修复与 MS2 测试</h1>
<p>2026-10-02。正式库 SHA256：<code>{sh}</code>。修复前 SHA256：<code>{build['before_sha256']}</code>。</p>
<p class="note"><b>结论：</b>本轮有证据支持的修复与程序回归完成。不能据此宣称 533 条全部实验验收：真实谱覆盖 37 类，罕见加合仍有数据缺口。生成谱只能测试程序和公式，不能证明物理碎片存在。</p>
<h2>1. 修改内容</h2><ul>
<li>直接修改 <b>{build['modified_rule_count']} 条</b>规则；连同共享链定义，共涉及 <b>{build['all_affected_rule_count']} 条</b>。仍为 533 条、{audit['fragment_definitions']} 个产物定义、1557 个规则/加合组合。</li>
<li>55 个既有酰鎓离子公式去掉多余 H；6 个 LCB 离子重建骨架与氮；MIPC 去质子化头基修正 1 H。</li>
<li>ASG(Br) 修正侧链碳与环双键；10 个其他 SG/ASG 模板修正甾醇连接图，包括 Zymosterol 双键位置。62 个结构节点替换涵盖基底和嵌入产物，不能算成 62 个独立规则。</li>
<li>MIPC/MIP2C 补回缺失 CH2O，修正 R1 朝向。现有 IPC/MIPC/MIP2C 可生成 d/t 长链碱和普通/α羟基酰链；只新增两组既有链条目的并集，没有新增类别。</li>
<li>修正 9 个共享链方向定义：dFA1/dFA_unsat 的 d22:2–d24:2 右向多 2 C；m-FA 三个左向条目碳数/双键数不符。通过标签独立计数发现，旧数值可计算检查没有发现这些身份错误。</li>
<li>第 332–334 条 +O 模型删除多余 CH2，保持母体+O。末端 OH 是组成代表，不是实验定位。</li>
<li>新增 {build['added_fragments']} 个 MS2 产物：DGTA Na NL103；MIPC−H 的两种 CerP 产物及四种遗漏头基；IPC−H 的脱水 CerP。IPC/MIPC 来自原始直接 MS2；MS3 单链产物未加入。</li>
</ul><p>普通脂质门控、既有证据门控、前体加合列表、碳数/双键数范围和鉴定引擎/排序代码均未改动。详见 <a href="changes.csv">每个定义的修改与依据</a>、<a href="rule_533_ledger.csv">533条逐条台账</a>。</p>
<h2>2. 真正使用 LipidExplorer 的测试</h2>
<p>调用实际 <code>LipidExplorer.prediction.identify_record</code>，加载全部 533 条规则，无参考类别或加合限制。输入 payload 容差 8 ppm；引擎实际候选搜索窗 10 ppm、产物 8 ppm。二者不能混称“前体严格8ppm”。文献 MIPC 另见下述容差。</p>
<table><tr><th>数据</th><th>结果</th><th>证据范围</th></tr>
<tr><td>860 张数值真实谱：467 LIPID MAPS +393 MassBank、37 类</td><td>类别 Top1 {b['class_top1']}→{a['class_top1']}；Top10 {b['class_top10']}→{a['class_top10']}；错误 {a['errors']}</td><td>修复回归集；多能量/同物质谱不独立，不是总体准确率/FDR。</td></tr>
<tr><td>原始公开 DH-CerP mzML：两个技术重复</td><td>用最终规则库重跑，见 <a href="raw_cerp/after/benchmark_rows.csv">结果</a></td><td>相同标准品在基质；支持 d18:0/16:0，不能外推不饱和 CerP。</td></tr>
<tr><td>原始 CDP-DG 论文数值峰表</td><td>最终库重跑，见 <a href="published_cdp/after/benchmark_rows.csv">结果</a></td><td>印刷 MS2、开发数据，非原始扫描或独立留出；负离子不是 Na 验证。</td></tr>
<tr><td>MIPC 原论文 Fig4A/B</td><td>见 <a href="published_mipc/after/benchmark_rows.csv">盲检索</a>、<a href="published_mipc_target_checks.csv">正确组成直接匹配</a></td><td>图中实测标注质量保留，强度由图估读；真实图谱重建，不是原始峰表。A 产物25ppm；B前体偏差约−12.7ppm，用20ppm候选搜索。默认10ppm排除正确组成，且可能返回错误同类组成。</td></tr>
<tr><td>72 条生成谱挑战</td><td>见 <a href="synthetic_pipeline_checks.csv">实际引擎结果与注释等级</a></td><td>独立组件公式生成；含部分只有前体的路径，重复空诊断挑战不能视为额外实验。类别检索不是物理证明。</td></tr>
</table>
<p>类别 Top1 是粗层级检索统计，包含只有前体证据的候选，不能叫 MS2 完整鉴定准确率。Top1 注释等级：{esc(regression['top_candidate_annotation_levels'])}。5 张谱的首候选链标签变了，类别与得分未变；其中若干候选得分为0，原本和修复后均不应计为可靠分链。</p>
<p>860 谱中，修复酰鎓离子在参考类别一致的候选中有 {regression['corrected_acylium_reference_class_matches']} 次匹配，涉及 {regression['corrected_acylium_reference_class_spectra']} 张谱；另有 {regression['corrected_acylium_cross_class_matches']} 次跨类别候选匹配。酰鎓不唯一，不能只展示正例。详见 <a href="real_acylium_matches.csv">所有匹配</a>、<a href="real_860_changes.csv">860谱修复前后变化</a>。</p>
<h2>3. 全库计算检查与局限</h2><ul>
<li>{sem['checks']} 项独立检查，失败 0；包含 2950 个常规链双方向分子式、943 个合法酵母链选项、110 个酰鎓质量案例及正反匹配。</li>
<li>533 条规则、2560 个合法代表、{audit['numeric_targets']} 个目标数值；{reaudit['structure_option_checks']} 个合法单位置结构检查、{reaudit['distinct_complete_structures']} 个不同完整结构，静态/电荷/元素硬错误 0。不是全部笛卡尔组合，也不是全部化学身份或实验检查。</li>
<li>47 项已有项目测试通过，但它们使用此前冻结库；本轮当前库由独立检查、全库计算审计和实际引擎回归验证。</li>
<li>仍有 7 个部分结构不适用的 OxFA 产物实例，由原有元素可行性检查跳过；混合成员中的其他分子可适用。56 个无产物引用的 IGNORE 元数据保留。没有因此新增普通脂质门控。</li>
<li>剩余前体型覆盖标记：{reaudit['coverage']['molecular_ions_only']['distinct_paths']} 条加合路径；只有固定碎片的多链标记：{reaudit['coverage']['fixed_fragments_only_multichain']['distinct_paths']} 条路径。这些是能力边界，不能一概当作硬错。</li>
</ul>
<h2>4. 原来19条规则：每条结论</h2><p>每条已复核与处理。下表“未取得”表示当前没有足够可用证据，并不证明碎片不存在；没有用模拟数据填成实验通过。</p>
<table><tr><th>编号</th><th>类别</th><th>当前状态</th><th>事实与已处理工作</th><th>仍有限制</th></tr>{rows}</table>
<h2>5. 事实、推断与验收判断</h2><p><b>事实：</b>已发现并修正上列身份/分子式错误，最终库通过列出的检查。<b>推断：</b>DGTA NL103 的精确组成、+O 的代表位置、没有同条件谱的碎片候选仍有不同证据强度。<b>判断：</b>可接受本轮有证据支持的修复，不能签“533条全部完整且实验有效”。若强行补所有推测峰并用同一规则生成谱，会出现循环验证和同分异构体误报。</p>
<p>DHE缺口已记录于 <a href="evidence_candidates.json">候选证据表</a>。其原始方法为 <a href="https://ars.els-cdn.com/content/image/1-s2.0-S002222752034517X-mmc1.pdf">McDonald2012补充材料 Appendix III</a>；MIPC为 <a href="https://publications.mpi-cbg.de/Ejsing_2006_572.pdf">Ejsing2006原始论文</a>；DGTA为 <a href="https://doi.org/10.1002/rcm.7818">Li2017</a>（另核对了更正，涉及物种写法，不改碎片结论）；D3为 <a href="https://doi.org/10.1016/j.foodchem.2021.129588">2021原生加合比较</a>。</p>
<p>复现：<a href="reproduce.sh">reproduce.sh</a>。回滚：<a href="libraryadd.before.xml">修复前原文件</a>。正式安装记录：<a href="installation_manifest.json">installation_manifest.json</a>。</p></html>'''
    (F/'report.html').write_text(report)
    print(json.dumps(dict(rules=len(rule_rows),previous_rules_reviewed=len(review),sha256=sh),indent=2))

if __name__=='__main__':main()
