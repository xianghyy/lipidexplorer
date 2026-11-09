#!/usr/bin/env python3
"""Bind the complete audit report to frozen project tests and data."""
from pathlib import Path
from collections import Counter
import hashlib
import html
import json
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'LipidExplorer/docs/validation/library_full_recheck_20261002'
OLD=ROOT/'LipidExplorer/docs/validation/library_path_closure_20261002/regression_final'

def read(path):
    return json.loads(Path(path).read_text())

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def comparison(before,after,label):
    a=read(before/'benchmark_summary.json');b=read(after/'benchmark_summary.json')
    assert a['dataset_sha256']==b['dataset_sha256']
    assert a['runtime_sha256']==b['runtime_sha256']
    assert a['parameters']==b['parameters']
    x=a['groups']['all'];y=b['groups']['all']
    assert x['records']==y['records'] and y['errors']==0
    original={p.stem:read(p) for p in (before/'predictions').glob('*.json')}
    paired=[]
    for p in (after/'predictions').glob('*.json'):
        new=read(p);old=original[p.stem]
        u=old['metrics'];v=new['metrics']
        paired.append(dict(id=p.stem,name=v.get('name'),expected_classes=v.get('expected_classes'),
            before_class_rank=u.get('class_rank'),after_class_rank=v.get('class_rank'),
            before_subclass_rank=u.get('subclass_rank'),after_subclass_rank=v.get('subclass_rank'),
            before_top_class=u.get('top_class'),after_top_class=v.get('top_class')))
    summary=dict(label=label,records=y['records'],before=x,after=y,dataset_sha256=b['dataset_sha256'],
        library_before_sha256=a['library_sha256'],library_after_sha256=b['library_sha256'],
        gained_class_top1=sum(p['before_class_rank']!=1 and p['after_class_rank']==1 for p in paired),
        lost_class_top1=sum(p['before_class_rank']==1 and p['after_class_rank']!=1 for p in paired),
        gained_class_top10=sum(p['before_class_rank'] is None and p['after_class_rank'] is not None for p in paired),
        lost_class_top10=sum(p['before_class_rank'] is not None and p['after_class_rank'] is None for p in paired))
    return summary,paired

def main():
    build=read(F/'build_summary.json');finalhash=build['final_sha256']
    assert digest(F/'libraryadd.rechecked.xml')==finalhash
    assert digest(ROOT/'libraryadd.xml')==finalhash,'Validated library has not been installed'
    baseline=read(F/'runtime_baseline_hashes.json')
    runtime={n:digest(ROOT/'LipidExplorer'/n) for n in baseline}
    assert runtime==baseline,'Runtime changed'
    rootqa=read(F/'root_validation/final/semantic_summary.json')
    one=read(F/'review_1_180/validate_final/summary.json')
    middle=read(F/'validate_181_final.json')
    later=read(F/'review_361_533/validate_final/summary.json')
    synthetic=read(F/'root_validation/pipeline_analysis/synthetic_pipeline_summary.json')
    tg=read(F/'review_181_360/tgest518/validate_final/summary.json')
    members=read(F/'all_members_after/summary.json')
    for summary in [rootqa,one,middle,later,members,tg]:
        assert summary['library_sha256']==finalhash
    assert rootqa['failed']==0
    assert one['fragment_failures']==one['identity_and_range_failures']==0
    assert not middle['failed']
    assert later['proposed_formula_presence_pass']==later['proposed_products']
    assert later['project_target_observed_matches']==later['real_proposal_peak_matches']
    assert later['decreased_coverage_rows']==0
    assert synthetic['failed']==0 and synthetic['records']==39
    assert synthetic['library_hashes']==[finalhash]
    assert not tg.get('failures') and tg.get('failed',0)==0
    assert set(members['flag_counts']) <= {'charge_increase_requires_evidence'}
    ledger=read(F/'final_rule_ledger.json')
    assert len(ledger)==533
    assert read(F/'final_rule_ledger_summary.json')['library_sha256']==finalhash
    comparisons=[];pairs={}
    for before,after,label,key in [(OLD,F/'regression_after','既有真实谱回归','regression'),
                                  (F/'holdout/before',F/'holdout/after','新增真实谱对照','holdout')]:
        comp,paired=comparison(before,after,label)
        assert comp['library_after_sha256']==finalhash
        comparisons.append(comp);pairs[key]=paired
    (F/'paired_real_results.json').write_text(json.dumps(pairs,ensure_ascii=False,indent=2))
    figure=read(F/'review_181_360/tgest518/figure_final/summary.json')
    assert figure['library_sha256']==finalhash
    replay=read(F/'production_replay/verification.json')
    assert replay['library_sha256']==finalhash and replay['failed']==0
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),build=build,runtime_sha256=runtime,
        comparisons=comparisons,root_checks=rootqa,first_segment_checks=one,
        middle_segment_checks=dict(checks=len(middle['checks']),failed=len(middle['failed'])),
        final_segment_checks=later,tgest518_checks=tg,paper_figure_reconstruction=figure,member_checks=members,synthetic_pipeline=synthetic,
        installation=read(F/'installation.json'),production_replay=replay,
        production_library_sha256=digest(ROOT/'libraryadd.xml'),
        acceptance=dict(engineering_checks_passed=True,experimentally_complete_533_rules=False,
            ordinary_MS2_gates_added=0,ranking_changed=False,
            conclusion='可作为修订后的研究用规则库继续项目验证；不能宣布533规则的全部碎片、加合物、链成员和异构体已经实验验收。'))
    tracked=[F/'libraryadd.baseline.xml',F/'libraryadd.rechecked.xml',F/'changes.json',F/'final_rule_ledger.json',
        F/'holdout/experimental_dataset.json',ROOT/'LipidExplorer/docs/validation/library_fragments_20261002/experimental_dataset.json',
        F/'root_validation/final/synthetic/experimental_dataset.json',
        F/'review_181_360/tgest518/experimental_dataset.json',
        F/'review_181_360/tgest518/PMC10046810.fullText.xml',
        F/'review_181_360/tgest518/Fig2.jpg',F/'review_181_360/tgest518/Fig5.jpg',
        F/'all_members_after/reuse_semantic_proof.json']
    tracked+=list(F.glob('review_*/**/*proposal*.json'))
    tracked+=list((F/'holdout/references').glob('*.json'))
    manifest['evidence_sha256']={str(p.relative_to(ROOT)):digest(p) for p in sorted(set(tracked))}
    (F/'acceptance_summary.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
    esc=lambda s:html.escape(str(s))
    compare_rows=''.join('<tr><td>'+esc(c['label'])+'</td><td>'+str(c['records'])+'</td>'+''.join(
        '<td>'+str(c['before'][k])+' → '+str(c['after'][k])+'</td>' for k in ['class_top1','class_top10','subclass_top1'])+'</tr>' for c in comparisons)
    evidence=json.dumps(ledger,ensure_ascii=False).replace('</','<\\/')
    body='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>533条脂质规则逐条复核</title>
<style>body{font:16px/1.65 system-ui,sans-serif;color:#172a39;background:#f5f7fa;max-width:1320px;margin:auto;padding:28px}h1,h2{line-height:1.3}section{background:white;padding:22px;margin:20px 0;border-radius:9px}table{border-collapse:collapse;width:100%}td,th{border-bottom:1px solid #dbe1e6;text-align:left;padding:9px;vertical-align:top}input,select{padding:10px;font-size:16px;margin:5px;max-width:90%}.note{border-left:4px solid #ad6015;padding:12px;background:#fff4e7}code{word-break:break-all}summary{cursor:pointer}a{color:#156a99}pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:13px}.small{font-size:14px;color:#485761}</style>
<h1>533条脂质规则逐条复核与修复</h1><p>2026-10-02 · 规则库、项目引擎和前后测试数据均以SHA256绑定。</p>
<section><h2>结论</h2><p class="note">之前“没有问题、已经完整”的判断过强，本轮找到的结构和碎片问题已反驳该判断。修订版通过本轮工程检查，可继续研究使用与项目验证；仍不能宣布533条规则的全部碎片和加合路径已完成实验验收。</p>
<p>逐条复核533条规则、200个类别键。修改 EDITED 条，其中名称澄清也计入修改；修改 NODES 个节点，新增 PRODUCTS 个产品定义，当前共有 DEFINITIONS 个产品定义。没有新增普通脂质MS2门控，没有修改排序或鉴定项目运行代码。</p><p>修订库SHA256：<code>HASH</code></p></section>
<section><h2>这次修复了什么</h2><table><tr><th>规则</th><th>确认的事实与处理</th><th>推断和限制</th></tr>
<tr><td>30/31 DGDG、SQDG</td><td>4个脂肪酸负离子表达式多2H，偏差2.015650 Da；按游离酸去质子修复。</td><td>独立组分及项目数值测试；现有真实谱集不含这两类。</td></tr>
<tr><td>262–266 HBMP/PIM；335；337</td><td>甘油骨架多CH2；SHexCer+O多CH2；视黄醇片段少C2H2，分别修复相应结构和内嵌碎片。</td><td>+O模型不能定位氧化位点。</td></tr>
<tr><td>15条胆汁酸；377/385/397/469</td><td>按一手分子图修正OH和显式双键位置/几何。</td><td>结构模板正确不等于普通MS2能区分这些异构体或绝对构型。</td></tr>
<tr><td>35/44/67；512</td><td>校正长链碱基饱和身份，恢复原有t18:0成员；6-keto-PGF1α-d4原结构没有D，按生产商3,3,4,4-D4结构修正。</td><td>化学身份约束不是要求观测峰的候选门控。</td></tr>
<tr><td>518 TG-EST</td><td>原图不具备正确的3个甘油酯键和1个estolide酯键；保留原91个R2 n:u，修正连接与方向；按原生NH4/Na研究补7个碎片并扩展2个已有Na过滤条件。</td><td>ω-HFA仅作组成代表图，不宣称MS2定位分支、sn或立体构型。FA/HFA+Na含分支条件性证据，无必需峰要求；论文打印两位m/z不是8ppm高分辨原始峰。</td></tr>
<tr><td>PIP/PIP2/PIP3、LPA、烯醚LPC/LPE、生育酚</td><td>按原始研究补头基、脱水和同加合碎片；PIP3补R1羧酸根。</td><td>标签转移、名义质量加式推断分别标记，不冒充对应HR实谱。</td></tr>
<tr><td>OxFA与标记脂质</td><td>补准实测主碎片精确式并补漏峰；433、434、488原式也有真实峰，另行保留。</td><td>原始精确峰是事实，受限元素式是推断；不据此声称碎片连接、位置特异或其他标记成员已验证。</td></tr>
</table><p><a href="changes.csv">逐节点修改CSV</a> · <a href="changes.json">完整修改与证据JSON</a></p></section>
<section><h2>实际LipidExplorer调用规则库的测试</h2><p>真实谱前后均通过项目 <code>identify_record</code>，盲搜全533规则，没有提供已知类别或加合物。产品容差8ppm；实际前体搜索门限10ppm。谱峰原值保留，排序代码相同。</p><table><tr><th>数据</th><th>谱记录</th><th>类别Top1</th><th>类别Top10</th><th>亚类Top1*</th></tr>COMPARISONS</table><p class="small">* 新增集的亚类标注不完整，不能用该列除以总数得亚类准确率。真实集含多碰撞能、重复标准品谱，941条记录不等于941次独立实验。正确类别也不能证明正确链、位置或立体构型；本轮不估计FDR。</p>
<p>403张既有真实LIPID MAPS谱与规则进行418次同加合对照，观测到的218个新式峰均被项目目标命中；平均峰强度覆盖 COVERAGE_BEFORE → COVERAGE_AFTER，逐对照没有下降。这是开发数据检验，不是新增独立实验集。</p>
<p>ROOTCHECKS项独立组分/产品检查、48个碎片正负控制与8个身份检查、131个中段独立检查；39条明确标记为非实验的合成谱通过实际项目鉴定检查。TG-EST另有连接和损失守恒检查。全成员运行检查291795个规则/加合物/成员上下文、4421398个目标。最后仅修改518产物时，逐条XML、全局定义和代码全等证明支持复用532条结果，518单独重测；复用来源逐行记录。</p>
<p>还有6条来自原始论文Fig2/5的MS2图谱重建：保留论文打印m/z，强度为近似读取，独立列为图谱重建，不计入941条原始数值谱或39条合成谱。低质量端若因两位小数超过默认8ppm，保留未命中结果；另行20ppm敏感性检查不能替代默认结果。</p>
<p>TG-EST图谱：NH4的类别/亚类/加合排名1/2/1，Na为1/1/1；六谱都未建立完整四链、sn或分支位置鉴别，部分首候选链拆分与标准不同。45个打印峰中14个未匹配，包含7个低质量端舍入超8ppm、3个599.50、1个alpha491和3个Na完整前体，均保留原值。<a href="review_181_360/tgest518/figure_final/summary.json">图谱结果</a></p>
<p class="note">需要保留的负面结果：MassBank亚类Top1为114→110。4条Cer原Top1实际都是错误链组合，例如参考d18:1/16:0原先返回d16:0/18:1，却被错误归入acylsphingosines。修正35的饱和身份后，错误链组合仍高分但被正确归类为acylsphinganines；参考链目前位于第2/4/2/2。该结果不能说亚类识别已经可靠，本轮依照任务范围未修改排序。<a href="ceramide_subclass_regression_details.json">逐项证据</a></p>
<p><a href="acceptance_summary.json">完整测试和哈希汇总</a> · <a href="paired_real_results.json">真实谱逐项前后结果</a> · <a href="root_validation/pipeline_analysis/synthetic_pipeline_checks.csv">合成正负控制结果</a></p></section>
<section><h2>实际库替换与回放</h2><p>修订版已写入 /data1/xiahy/software/libraryadd.xml。项目从该实际路径重新加载533条，并另行回放32条复用的真实数值谱，检验输出与修订版一致；这32条是部署一致性检查，不是额外独立谱。<a href="installation.json">替换记录</a> · <a href="production_replay/verification.json">实际路径回放核验</a> · <a href="libraryadd.production_before.xml">修复前备份</a></p></section>
<section><h2>剩余明确的证据缺口</h2><ul><li>497、506的名义诊断键与精确式关系仍缺少可裁决的HR证据；DHE的157碎片也不能凭低分辨MRM指定精确式。</li><li>TG-EST原文599.50/ C37H68O4Na+与直接丢失两分子游离FA所应有的C37H66O4Na+不相同，不能伪称“两酸丢失”并泛化模板；保留观测与机理/文字歧义，未加入该预测通道。</li><li>CL单负前体声明的部分双负产物列为20个待取证提示，不自动当错误删除；未宣称已经实测验证。</li><li>941条原始数值谱覆盖38个主要类别键；库有200个类别键，罕见类别、其他Na等加合物、不同氘标位、全部链成员和碰撞能没有逐项实验覆盖。</li><li>数值运行覆盖是每个合法单站点选项在最多两个上下文中的检查，不是所有链的笛卡尔组合或物理裂解证明。</li><li>LIPID MAPS和相关软件也可能有命名/结构错误；391、501的个别外部图有冲突，已用独立生产商证据裁决，没有照搬。</li></ul><p>推荐验收口径：本轮规则修订与可追溯检查通过；完整实验覆盖和异构体鉴别仍需专门的数据验证。把“已检查”“可计算”“有部分实谱支持”“全部实验验证”作为不同状态。</p></section>
<section><h2>533条逐条台账</h2><p>展开每条查看基线事实、最终修改、推断、剩余缺口及一手资料。<a href="final_rule_ledger.csv">下载CSV</a> · <a href="final_rule_ledger.json">下载完整JSON</a></p><input id="q" placeholder="搜索编号、类别、碎片、证据…"><select id="filter"><option value="all">所有533条</option><option value="edited">本轮修改</option><option value="kept">本轮保留</option></select><span id="count"></span><div id="rows"></div></section>
<section><h2>一手资料示例</h2><p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC10046810/">合成TG-estolide的原始MS研究</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC2858244/">生育酚MS2研究</a> · <a href="https://cdn.caymanchem.com/cdn/insert/10006830.pdf">6-keto-PGF1α-d4生产商结构</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC6013042/">LPA碎片研究</a> · <a href="https://www.lipidmaps.org/databases/standardspectraDB/download/json">LIPID MAPS原始数值谱</a></p></section>
<script id="data" type="application/json">LEDGER</script><script>
const data=JSON.parse(document.getElementById('data').textContent);
const q=document.getElementById('q'),f=document.getElementById('filter'),rows=document.getElementById('rows');
function render(){rows.replaceChildren();let n=0;for(const r of data){const text=JSON.stringify(r);const edits=r.changes||r.final_changes||[];const edited=edits.length>0||r.edited===true||r.edited_this_round===true;if(q.value&&!text.toLowerCase().includes(q.value.toLowerCase()))continue;if(f.value==='edited'&&!edited||f.value==='kept'&&edited)continue;n++;const d=document.createElement('details'),s=document.createElement('summary');s.textContent=`${r.rule_number||r.number} · ${r.class_key} · ${r.subclass_key} · ${edited?'本轮修改':'保留并列证据限制'}`;d.append(s);const p=document.createElement('pre');p.textContent=JSON.stringify(r,null,2);d.append(p);rows.append(d)}document.getElementById('count').textContent=`显示 ${n} 条`};q.addEventListener('input',render);f.addEventListener('change',render);render();
</script></html>'''
    values={'EDITED':build['edited_rule_count'],'NODES':build['changed_nodes'],'PRODUCTS':build['added_products'],
        'DEFINITIONS':build['fragment_definitions'],'HASH':finalhash,'COMPARISONS':compare_rows,
        'COVERAGE_BEFORE':f"{later['mean_old_intensity_coverage']:.2%}",
        'COVERAGE_AFTER':f"{later['mean_current_intensity_coverage']:.2%}",
        'ROOTCHECKS':rootqa['checks'],'LEDGER':evidence}
    for k,v in values.items():body=body.replace(k,str(v))
    (F/'report.html').write_text(body)
    print(json.dumps(dict(report=str(F/'report.html'),comparisons=comparisons,engineering_checks_passed=True),ensure_ascii=False,indent=2))

if __name__=='__main__':main()
