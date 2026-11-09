#!/usr/bin/env python3
"""Build a Chinese report from the read-only follow-up audit artifacts."""
from collections import Counter
from datetime import datetime, timezone
import hashlib
from html import escape
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'LipidExplorer/docs/validation/library_reaudit_20261001'


def read(name):return json.loads((OUT/(name+'.json')).read_text())


def main():
    summary=read('summary');metadata=read('metadata_summary');loss=read('named_molecular_loss_summary');probes=read('core_diagnostic_probes')
    findings=[
        dict(id='A01',priority='P1',rules=[16,34],title='DG 的含铵碎片用于无氮来源母离子',
            detail='DG、DG[D5] 的 R2-OH+NH4_lv3 在 +H 和 +Na 路径仍生成；母离子及其加合项没有 N，产物却包含 N1。需核实父子路径并限制含铵碎片的适用条件。',evidence='elemental_availability_flags.json'),
        dict(id='A02',priority='P1',rules=[199,206,207],title='胆固醇规则的含氮固定碎片缺少来源',
            detail='FC、FC[D7]、CE[D7] 的 C3H1ON1 无条件参与正模式计算；+H 和 +H-H2O 等路径没有氮来源。NH4 路径是否真实生成该离子仍需参考谱，不能靠元素数量推断机制。',evidence='elemental_availability_flags.json'),
        dict(id='A03',priority='P1',rules=[244],title='GDCAE 混入唾液酸诊断碎片',
            detail='Glycodeoxycholic acid esters 规则含 Neu5Ac-H、Neu5Ac-H2O-H、Neu5Ac+H；来源结构仅 O6，相应产物要求 O8、O7、O9。属于不能用于当前结构的定义。',evidence='elemental_availability_flags.json'),
        dict(id='A04',priority='P1',rules=[439,441],title='氧化脂肪酸诊断离子未按具体成员限制',
            detail='TXB_11_dehydro 的 11-dehydro-23-dinor-TXB2 是 C18，diag_305/287 却要求 C19；LTC4 组也含 LTD4/LTE4，部分 N3/N2 诊断离子不适用于这些含氮更少的成员。已补查两组全部11个成员、178个生成目标，发现17个元素来源不符实例；需要按成员限制。',evidence='conditional_group_flags.json'),
        dict(id='A05',priority='P1',rules=[33],title='TG[D5] 的氨损失使用未标记骨架',
            detail='NL[NH3] 公式使用 OCC(CO) 而非 D5 骨架；相对“当前母离子减 NH3”的质量低 5.0313837 Da。该名称没有说明额外同位素损失。',evidence='ammonia_loss_flags.json'),
        dict(id='A06',priority='P1',rules=[1,2,500],title='少数结构变体存在语法或价态错误',
            detail='50,771 次合法单个位点替换检查发现 25 个被 RDKit 拒绝的组合：FA +COOCH3 的 23 个 COC(=O-) 结构、10:1/+8OH 的一个过价羰基结构、Resolvin_D2-d5 的一个过价 [CH](…)(=O)O。当前轻量解析器仍能构造候选。',evidence='structure_flags.json'),
        dict(id='A07',priority='P1',rules=[2],title='六个实际 FIX 修饰正则完全匹配不到',
            detail='多不饱和 FA 的 +3OH 至 +8OH 尾端替换写为 …C(=O)$，括号按正则分组解释，未匹配字面 SMILES。现有 92 个满足 keyFilter 的成员中原式零匹配，转义羰基括号后有 85–92 个匹配；并未实际应用修改。另有 56 个 IGNORE 空模式无产物引用，属于休眠元数据。',evidence='modification_flags.json'),
        dict(id='A08',priority='P1',rules=[224],title='MePC 固有正电荷与母离子约定冲突',
            detail='MePC 结构总形式电荷 +1，当前仍按 +H 单电荷或 +HCOO 负电荷处理。16:0/18:1 的独立裸阳离子 m/z 为 774.60073173，库 +H 值 775.60855715，相差 1.00782542 Da。受控 MePC 类别限定 API 核验中，前者无候选、后者两候选。应按永久阳离子重新确认离子定义，并用相应标准谱验证。',evidence='core_diagnostic_probes.json'),
        dict(id='A09',priority='P2',rules=[38],title='Acylceramide 的三个 M 损失名称与实际表达式不一致',
            detail='M-H-H2CO、M-H-H2-H2CO、M-H-H2O-H2CO 公式未使用酯化链 R3，还沿用了多一个碳的 CC 骨架。两个样本与名称指定的完整 M 损失相差约 276–280 Da。需先确认意图是完整分子损失还是去酰化产物，再修正名称和表达式。',evidence='named_molecular_loss_flags.json'),
        dict(id='A10',priority='P2',rules=[40,85,88,91,94,117,120,145,151],title='父子关系、证据条件与修饰引用仍有清理项',
            detail='第40条 M-H 指向自身，形成一个自循环，14 个产品依赖路径到达该节点；10 条子/父 ionFilter 互斥。另有19个标记 OxFA requiredAny 仍引用上一轮移除的 M-H-2H2O-CO2；当前其它选项仍可满足门槛。LPIP2/LPIP3 两个 subModFilter 引用了不存在的 IGNORE 修饰，基础产物却仍可生成。',evidence='static_flags.json'),
        dict(id='A11',priority='P2',rules=[32,528],title='SL 类别键跨两个化学类别共用',
            detail='第32条 Seminolipid 属于 Glycerolipids；第528条 Sulfonolipid 属于 Sphingolipids；两者均用 classKey=SL。按 class_key 汇总或评价会混合两类，应在映射和报告中明确区分，改键前检查接口与历史数据。',evidence='cross_category_class_keys.json'),
    ]
    (OUT/'findings.json').write_text(json.dumps(findings,ensure_ascii=False,indent=2),encoding='utf-8')
    sources=[
        dict(title='LSI：分子种脂质鉴定需要的链相关碎片',url='https://lipidomicstandards.org/lipid-molecular-species-fragments/',supports='链组成注释需对应链相关离子；仅固定头基不足以验证多链组成。'),
        dict(title='iTrEnDi 研究：甲基化 PC 以 [PCTr]+ 表示',url='https://pubmed.ncbi.nlm.nih.gov/33300778/',supports='支持甲基化 PC 作为固有阳离子的解释；本文未在本轮作为实验测试数据输入。'),
    ]
    (OUT/'sources.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2),encoding='utf-8')
    def table(rows,fields):
        heads=''.join('<th>'+escape(k)+'</th>' for k in fields)
        body=''
        for row in rows:
            cells=''.join('<td>'+escape(json.dumps(row.get(k),ensure_ascii=False) if isinstance(row.get(k),(dict,list)) else str(row.get(k,'')))+'</td>' for k in fields)
            body+='<tr class="searchable">'+cells+'</tr>\n'
        return '<div class="scroll"><table><thead><tr>'+heads+'</tr></thead><tbody>'+body+'</tbody></table></div>'
    evidence=[]
    for filename,title,fields in [
        ('elemental_availability_flags','元素来源', ['rule_number','class_key','adduct','chains','product_key','excess','kind']),
        ('structure_flags','独立解析失败', ['rule_number','class_key','subkey','chains','smiles','error']),
        ('modification_flags','修饰匹配', ['rule_number','class_key','site','mod_key','mod_type','target','eligible_members','referenced_products']),
        ('static_flags','引用与条件', ['rule_number','class_key','kind','product_key','missing_keys','product_filter','parent_filter']),
    ]:
        evidence.append('<details><summary>'+title+'：'+str(len(read(filename)))+'条记录</summary>'+table(read(filename),fields)+'<p><a href="'+filename+'.csv">下载 CSV</a></p></details>')
    sourcehtml=''.join('<li><a href="'+escape(s['url'])+'">'+escape(s['title'])+'</a>：'+escape(s['supports'])+'</li>' for s in sources)
    h='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>规则库二次审计 · 2026-10-01</title>
<style>body{font:16px/1.65 system-ui,sans-serif;max-width:1220px;margin:36px auto;padding:0 24px;color:#172b3a;background:#fafbfc}h1,h2{line-height:1.3}section,details{background:white;border:1px solid #dde3e8;border-radius:10px;padding:22px;margin:20px 0}.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:14px}th,td{border:1px solid #ddd;padding:9px;text-align:left;vertical-align:top}th{background:#eef3f7}code,pre{background:#f0f4f7;white-space:pre-wrap;overflow-wrap:anywhere}input{width:95%;padding:12px;font:inherit}a{color:#006ca6}.notice{border-left:5px solid #be5b27;padding:12px 18px;background:#fff4e9}</style>
<h1>libraryadd.xml 二次审计</h1><p>2026-10-01 · 生产库 SHA256：<code>HASH</code></p>
<p class="notice"><b>结论：仍有确定性错误，建议先修复再进入下一步批量验证。</b>本轮只审计和保存证据，生产 XML 与匹配引擎保持审计开始时的哈希。</p>
<section><h2>范围与证据强度</h2><ul>
<li>533条规则、10,943条碎片定义；新增50,771次合法单个位点结构替换检查，得到48,041个可解析的不同完整结构，另有25个解析失败的组合。6,803次替换因总碳数/不饱和度限制而跳过。这不是所有位点组合的笛卡尔积。</li>
<li>对上一轮32,937个实际生成的目标补做母离子元素来源检查；复用快照前核对当前库和引擎哈希，所有目标的分子式重建质量均与引擎一致。</li>
<li>23条重元素超出母离子来源的样本告警，涉及11条碎片定义、8条规则；这是实例数，不是23个独立错误。15个不同规则/离子/加合组合用项目匹配器受控复现，全部命中可疑峰。</li>
<li>受控复现使用故意构造的峰，验证软件行为；不是实测标准谱，也不计入此前493张真实谱图。本轮未新增实验谱或重新运行493张回归。</li>
<li>另有16条仅H超量告警：其中TG[D5]另有质量差证据；钠加合转质子化等其它路径先保留为待审，不凭这一项判错。</li></ul></section>
<section><h2>需要处理的问题</h2><input id="q" placeholder="筛选规则编号、类别、问题或公式" oninput="filterRows()">FINDINGS</section>
<section><h2>碎片覆盖不足与休眠定义</h2><ul>
<li>14条规则的19个加合路径只有完整分子离子：FAHFA(+Na)、DGTS/DGTA/LDGTA(+Na)、部分SL、NGcGM3、ASHexCer、ASM、Vitamin D、ASG(Br)、部分甾醇与BA等。不能将这些路径当作充分MS/MS结构证据。</li>
<li>15条多链规则的19个路径仅有固定头基碎片：SHexCer(-H)、CerP(-H)、CDP-DG、OxPC(+H)、EtherOxPC(+H)、部分HexCer(+Na)等；需要限制结果注释层级，链组成尚缺对应碎片验证。</li>
<li>429条静态不可达定义中，421条因产物加合条件未声明，8条因父条件不兼容。大部分涉及Li/K等休眠路径，不应把429全部视为需要激活的规则。</li>
<li>56条无匹配的IGNORE修饰没有产物引用，是休眠元数据；与6条实际FIX修饰失效分开处理。</li></ul></section>
<section><h2>对上一轮结果的解释</h2><p>493张实验参考谱仅覆盖OxFA(452)、Cer(18)、PC(12)、FC(10)、LPC(1)。95.7%指这个选定测试集的类别首选正确率，不能证明533条规则完整或所有内部亚类和链组成正确。新发现的边界变体、来源元素以及电荷问题超出了此前两代表结构和负原子数检查范围。19条失效证据引用是上一轮移除不可能碎片后未同步清理的元数据，目前其它requiredAny选项仍可满足条件。</p></section>
<section><h2>下一步顺序</h2><ol><li>修复确定性的来源元素、D5氨损失、非法结构和六个正则错误，并清理证据/父子引用。</li><li>单独确认MePC永久电荷及离子定义；Cer第38条三个碎片先确定真实损失含义。</li><li>保持前后对照，补充DG、GDCAE、MePC、相关氧化脂肪酸标准谱验证；覆盖不足的路径按证据层级输出。</li><li>随后开展实际样本和完整流程测试。</li></ol></section>
<section><h2>原始证据</h2>EVIDENCE<p><a href="core_diagnostic_probes.json">项目匹配器/API受控复现</a> · <a href="conditional_group_flags.json">TXB/LTC组全部成员核验</a> · <a href="ammonia_loss_flags.csv">D5氨损失</a> · <a href="named_molecular_loss_flags.csv">命名损失与质量差</a> · <a href="intrinsic_charge_flags.csv">固有电荷</a> · <a href="inactive_products.csv">休眠产物</a> · <a href="summary.json">审计统计</a></p></section>
<section><h2>参考资料</h2><ul>SOURCES</ul><p>规则问题由本地XML、独立结构解析与项目核心函数复现得出；上述参考资料支持注释层级和MePC电荷解释。</p></section>
<section><h2>复现命令</h2><pre>/data1/xiahy/anaconda3/envs/software/bin/python /data1/xiahy/software/scripts/reaudit_library_existing_rules.py
/data1/xiahy/anaconda3/envs/software/bin/python /data1/xiahy/software/scripts/audit_library_rule_metadata.py
/data1/xiahy/anaconda3/envs/software/bin/python /data1/xiahy/software/scripts/reproduce_library_audit_findings.py
/data1/xiahy/anaconda3/envs/software/bin/python /data1/xiahy/software/scripts/build_library_reaudit_report.py</pre></section>
<script>function filterRows(){let q=document.getElementById('q').value.toLowerCase();document.querySelectorAll('.searchable').forEach(r=>r.style.display=r.textContent.toLowerCase().includes(q)?'':'none')}</script></html>'''
    h=h.replace('HASH',summary['library_sha256']).replace('FINDINGS',table(findings,['id','priority','rules','title','detail'])).replace('EVIDENCE','\n'.join(evidence)).replace('SOURCES',sourcehtml)
    (OUT/'REPORT.html').write_text(h,encoding='utf-8')
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),audit_date_local='2026-10-01',production_library=str(ROOT/'libraryadd.xml'),
        summary=summary,metadata_summary=metadata,named_loss_summary=loss,
        core_probe_summary=dict(heavy_atom_probes=len(probes['heavy_atom_probes']),all_suspect_fragments_matched=True,
            mepc=[dict(case=c['case'],result_count=c['result_count']) for c in probes['mepc']['cases']]),
        conditional_group_summary=read('conditional_group_summary'),
        runtime_hashes={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in
            [ROOT/'LipidExplorer'/name for name in ('loader.py','precursor_candidate.py','ms2_match.py','smiles_formula.py','formula.py','prediction.py','parallel_worker.py','cli.py')]},
        audit_script_hashes={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in
            [ROOT/'scripts'/name for name in ('reaudit_library_existing_rules.py','audit_library_rule_metadata.py','reproduce_library_audit_findings.py','build_library_reaudit_report.py')]},
        sources=sources,production_unchanged=hashlib.sha256((ROOT/'libraryadd.xml').read_bytes()).hexdigest()==summary['library_sha256'],
        files=[dict(name=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in sorted(OUT.iterdir()) if f.is_file() and f.name!='manifest.json'])
    assert manifest['production_unchanged']
    assert hashlib.sha256((ROOT/'LipidExplorer/ms2_match.py').read_bytes()).hexdigest()==summary['engine_sha256']
    (OUT/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    print(f'{len(findings)} findings saved to {OUT}/REPORT.html')


if __name__=='__main__':main()
