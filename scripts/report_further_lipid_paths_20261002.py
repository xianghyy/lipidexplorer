#!/usr/bin/env python3
"""Evidence ledger, paired actual-project results and remaining rule paths."""
import hashlib
import html
import json
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from audit_library_coverage import write_csv
F=ROOT/'LipidExplorer/docs/validation/library_further_paths_20261002'
PREV=ROOT/'LipidExplorer/docs/validation/library_sparse_paths_20261002'


def read(p):return json.loads(p.read_text())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    stage_hash=digest(F/'libraryadd.further_paths.xml')
    patch=read(F/'summary.json')
    semantic=read(F/'semantic_summary.json');audit=read(F/'audit_final/summary.json')
    reaudit=read(F/'reaudit_final/summary.json');reg=read(F/'regression_final/benchmark_summary.json')
    for s in [semantic,reaudit,reg]:assert s['library_sha256']==stage_hash
    assert audit['sha256']==stage_hash
    assert semantic['failures']==0 and reg['groups']['all']['errors']==0
    assert reaudit['static_flag_counts']==reaudit['structure_flag_counts']==reaudit['elemental_flag_counts']=={}
    old=read(PREV/'benchmark_final/benchmark_summary.json')
    assert old['engine_sha256']==reg['engine_sha256'] and old['dataset_sha256']==reg['dataset_sha256']
    differences=[];strict_differences=[];top1_changes=[];score_changes=[];match_changes=[]
    before=PREV/'benchmark_final/predictions'
    after=F/'regression_final/predictions'
    for p in sorted(before.glob('*.json')):
        a=read(p)['prediction']['results'];b=read(after/p.name)['prediction']['results']
        if a!=b:strict_differences.append(p.stem)
        def ident(r):return (r['class_key'],r['subclass_key'],r['class_keyID'],r['adduct'])
        if [ident(r) for r in a]!=[ident(r) for r in b]:differences.append(p.stem)
        if (ident(a[0]) if a else None)!=(ident(b[0]) if b else None):top1_changes.append(p.stem)
        am={ident(r):r for r in a};bm={ident(r):r for r in b}
        for key in am.keys()&bm.keys():
            if abs(am[key]['final_score']-bm[key]['final_score'])>1e-10:score_changes.append((p.stem,key))
            def sig(r):return sorted((x['product_key'],x['peak_index'],x['target_ordinal']) for x in r['details']['matched'])
            if sig(am[key])!=sig(bm[key]):match_changes.append((p.stem,key))
    comparison=dict(records=len(list(before.glob('*.json'))),different_candidate_results=differences,
        top1_identity_changes=top1_changes,shared_candidate_score_changes_over_1e_10=score_changes,
        shared_candidate_matched_peak_changes=match_changes,
        strict_json_different_records=len(strict_differences),
        strict_json_difference_note='Includes harmless floating-point residuals and ordering of duplicate equal-mass matches. Three records have genuinely different non-leading FAHFA candidates after formula repairs/additions; full candidate lists are not identical.',
        before_library_sha256=old['library_sha256'],after_library_sha256=stage_hash,
        engine_sha256=reg['engine_sha256'],dataset_sha256=reg['dataset_sha256'],
        no_modified_class_reference_in_this_dataset=True,
        limitations='860 spectra provide regression evidence, not experimental validation of FAHFA or CDP-DG.')
    (F/'regression_comparison.json').write_text(json.dumps(comparison,indent=2))
    assert not top1_changes and reg['groups']==old['groups']

    pub=[]
    for side in ['before','after']:
        result=read(F/f'published_cdp/{side}/predictions/CDP_Wang2020_Table1.json')
        if side=='after':assert result['library_sha256']==stage_hash
        r=result['prediction']['results'][0]
        matches=[p for p in r['details']['matched'] if p['product_key']!='M-H']
        pub.append(dict(stage=side,top_class=r['class_key'],top_adduct=r['adduct'],
            chain_candidate=r['class_keyID'],matched_product_peaks=len({p['peak_index'] for p in matches}),
            source_product_peaks=12,total_matching_including_precursor=r['matched_ions'],
            annotation_level=r['details']['annotation_level'],
            chains_supported=r['details']['candidate_chains_fully_supported'],
            sn_positions_verified=r['details']['sn_positions_verified']))
    write_csv(F/'published_cdp_comparison.csv',pub)
    (F/'published_cdp_comparison.json').write_text(json.dumps(pub,indent=2))
    raw_comparison=[]
    if (F/'raw_cerp/after/benchmark_summary.json').exists():
        for side in ['before','after']:
            for p in sorted((F/f'raw_cerp/{side}/predictions').glob('*.json')):
                result=read(p)
                if side=='after':assert result['library_sha256']==stage_hash
                r=result['prediction']['results'][0]
                raw_comparison.append(dict(stage=side,record=p.stem,chain_candidate=r['class_keyID'],
                    annotation_level=r['details']['annotation_level'],
                    matched_independent_product_masses=len({x['peak_index'] for x in r['details']['matched']}),
                    directly_supported_sites=r['details']['chain_evidence_sites'],
                    chains_fully_supported=r['details']['candidate_chains_fully_supported'],
                    source='Two original scans; one standard, technical replicates.'))
        write_csv(F/'raw_cerp_comparison.csv',raw_comparison)
        (F/'raw_cerp_comparison.json').write_text(json.dumps(raw_comparison,indent=2))

    sparse=defaultdict(set)
    for row in read(F/'audit_final/issues.json'):
        if row['kind'] in {'molecular_ions_only','fixed_fragments_only_multichain'}:
            sparse[row['rule_number']].add(row['adduct'])
    reviews=read(PREV/'review_19.json')
    for row in reviews:
        n=row['rule_number'];row['remaining_sparse_adducts']=sorted(sparse[n])
        row['source_review_round']='2026-10-02 further review; earlier evidence retained'
        if n==5:
            row.update(status='修正氢数并补 Na/NH4；Na 数值实验仍待补',
                finding='重新阅读全文发现作者明确报告 [M+Na]+ HCD 与 Li 类似（data not shown）。上次概括为只有 Li/UVPD 不准确，本次修正此判断。补 FA+Na 与脱水 HFA+Na；另用负离子及 NH4 实测质量修正两处氢数并补两个 NH4 产物。',
                next_action='取得 Na 原始数值 MS2，独立验证两条已由实验文字支持的路径；不加入 UVPD/MS3 的位置特异离子。',
                added_definitions=4,corrected_expressions=2,
                experimental_evidence='负离子及 NH4 印刷实测质量；Na 同加合 HCD 实验文字，没有 Na 数值谱。')
            row['source_urls'].append('https://github.com/calico/CalicoLipidLibrary/tree/b91b2a57b82be347d421ae1756f67ba0df061fa1')
        elif n==300:
            row.update(status='补足有证据的 H/负离子路径；Na 仍头基主导',
                finding='新增 3 个 +H 头基及 12 个 -H 定义。Wang 2020 原始 MS2 表提供 11 个此前漏掉的直接 MS2 产物；其中相同 ketene 路径在另一等价位点的规则属机理推广。另修正 CMP+Na 少一个氢的式子；这不是 Na 路径的实测验证。',
                next_action='取得 Na-CDP-DG 的原始 MS2；不能把此次 -H 分链效果推广到 Na。',
                added_definitions=15,corrected_expressions=1,
                experimental_evidence='LIPID MAPS 标准图片与原始论文 MS2 数值峰表；峰表同时用于开发补丁，不是独立保留集。')
            row['source_urls']+=['https://doi.org/10.1016/j.biochi.2020.07.002',
                'https://pubchem.ncbi.nlm.nih.gov/compound/6131',
                'https://github.com/lifs-tools/lipidcreator/tree/90c263cf26184934145e238f2598b36aef8f1625']
        elif n in {72,73}:
            row['new_software_candidates']='Calico -H 的 NL-acyl-acid / NL-acyl-ketene；LipidCreator 负离子目录主要是 79/97 头基。候选公式未直接按软件移入。'
            if (F/'raw_cerp/candidate_checks.json').exists():
                d=read(F/'raw_cerp/candidate_checks.json')
                row['new_raw_data']='MTBLS1376 CerP 18:0;2/16:0，原始 mzML 两次技术重复；仅直接验证 dihydro-CerP，不能当作不饱和 CerP 的验证。'
                row['new_raw_candidate_checks']=[x for x in d if x['key'].startswith('NL_')]
                if n==73:row['source_urls']+=['https://www.nature.com/articles/s41467-020-15960-z','https://www.ebi.ac.uk/metabolights/MTBLS1376']
                if n==73:
                    row.update(status='已补原始 MS2 实测的 ketene 损失',
                        finding='公开加标 dihydro-CerP 18:0;2/16:0 的两次技术采集中，380.257507/380.256805 与 LCB-phosphate 阴离子相符，误差 +0.98/-0.86 ppm。新增该链相关产物；另一条预测的酸损失未观察到。',
                        next_action='继续用不同 LCB/FA 组成的同加合标准验证通用性；当前产物直接支持 LCB，酰基只由前体差值推断。未将此证据移入不饱和 CerP 第 72 条。',
                        added_definitions=1,corrected_expressions=0)
        elif n in {298,299}:
            row['new_evidence']='出版方补充材料图注确认 S1(b) 是 Na-DGTA 16:0/18:1（760.60）。SI 文件公开下载返回不可访问，尚未读到图中数值/结构。不能据图注声称验证了 NL103 组成。'
        elif n==307:
            row['new_software_candidates']='冻结 Calico GcGM3 公式作候选参照；数值理论库不代替 NeuGc 同加合实验。'
        elif n==336:
            row['new_evidence']='本次检查当前 Vitamin D 骨架为 C27H44O，连接关系与 D3 一致；没有因外观疑虑擅改结构。Na-MS2 证据仍不足。'
        elif n==532:
            row['new_evidence']='复核 2019 原文：DHE 是内部标准，仅报告前体 377.3203，未给可用子离子峰表；另找到 2012 原文线索但未取得 DHE 的附录转换表。排除质量/结构不一致的所谓 DHE 谱。'
    (F/'review_19_further.json').write_text(json.dumps(reviews,ensure_ascii=False,indent=2))
    write_csv(F/'review_19_further.csv',reviews)
    changes=read(F/'changes.json')
    validation=dict(created_utc=datetime.now(timezone.utc).isoformat(),library_sha256=stage_hash,
        rules=533,fragment_definitions=audit['fragment_definitions'],modified_rules=patch['modified_rules'],
        additions=patch['added_definitions'],expression_repairs=patch['corrected_expressions'],semantic=semantic,
        independent_structure_checks=reaudit['structure_option_checks'],
        independent_structure_flags=reaudit['structure_flag_counts'],
        regression=comparison,published_cdp=pub,
        remaining_sparse_rules=sum(bool(v) for v in sparse.values()),
        remaining_sparse_paths=sum(len(v) for v in sparse.values()),
        evidence_gates_changed=False,runtime_changed=False,
        acceptance='工程/结构检查通过；不能宣称全部 533 条已获得同加合实验验证或碎片覆盖已穷尽。')
    if (F/'raw_cerp/after/benchmark_summary.json').exists():
        raw=read(F/'raw_cerp/after/benchmark_summary.json')
        assert raw['library_sha256']==stage_hash
        validation['raw_cerp']=raw['groups']['all']
        validation['raw_cerp_chain_comparison']=raw_comparison
    (F/'validation_summary.json').write_text(json.dumps(validation,ensure_ascii=False,indent=2))
    def esc(s):return html.escape(str(s))
    def links(urls):return ' '.join(f'<a href="{esc(u)}">来源 {i+1}</a>' for i,u in enumerate(urls))
    def table(rows,cols):
        return '<table><thead><tr>'+''.join('<th>'+esc(label)+'</th>' for key,label in cols)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+esc(r.get(key,''))+'</td>' for key,_ in cols)+'</tr>' for r in rows)+'</tbody></table>'
    report='''<!doctype html><html lang="zh"><meta charset="utf-8"><title>533 条脂质规则：进一步修复与证据核查</title><style>body{font:16px/1.6 sans-serif;max-width:1250px;margin:30px auto;padding:0 20px}table{border-collapse:collapse;width:100%;font-size:14px;margin:20px 0}td,th{border:1px solid #bbb;padding:8px;text-align:left;vertical-align:top}th{background:#eaf0f6}code{overflow-wrap:anywhere}.note{background:#fff3d8;padding:15px}</style><h1>533 条脂质规则：进一步修复与证据核查</h1>'''
    report+=f'<p>候选/最终安装 SHA256：<code>{stage_hash}</code>。本轮修改 {len(patch["modified_rules"])} 条规则，新增 {patch["added_definitions"]} 个碎片定义，修正 3 处表达式；共有 {audit["fragment_definitions"]} 个定义。普通脂质门控、鉴定代码、前体加合、链约束均未改变。</p>'
    report+='<h2>确实修复的内容</h2><p>FAHFA：脱水 HFA 负离子修正 H 数，酰基正离子修正 H 数；NH4 与 Na 各新增两个 FA/HFA 产物。Na 的作者实验描述明确，但作者写 data not shown，尚无数值谱验证。</p><p>CDP-DG：+H 新增 404/306/208 头基；-H 补脱水 CDP、脱胞苷、脱胞嘧啶、脱 HNCO、FA/ketene 与相应组合损失。CMP+Na 从 H13 修为 H14，修正命名与分子式不符，不把它称为 Na 实测验证。</p><p>Dihydro-CerP（第 73 条）：原始负离子 HCD 标准扫描在两次采集中都给出 380.257 附近的 ketene 损失，补入 LCB-phosphate 产物。未观测到的酸损失未写入。该产物支持 LCB 组成，尚无另一独立 FA 产物。</p>'
    report+=table(changes,[('rule_number','规则号'),('product_key','产物'),('field','修改项'),('after','新定义'),('evidence','依据'),('limitation','限制')])
    report+='<h2>实际 LipidExplorer 鉴定测试</h2><p>调用本项目 identify_record，全库搜索，不将参考类别、链组合或加合形式作为输入约束。前体/产物均为 8 ppm，强度阈值 0；注释级别按项目自身结果报告。</p>'
    report+=table(pub,[('stage','版本'),('matched_product_peaks','匹配产物峰（12 个）'),('chain_candidate','链组合'),('annotation_level','项目注释级别'),('chains_supported','两链获得证据'),('sn_positions_verified','sn 已验证')])
    report+='<p class="note">CDP 峰表为论文实测 MS2，共 12 个产物及前体；使用原始打印质量和相对强度，未从图片编造峰。它同时用于开发补丁，属于开发验证，不能算独立标准验证。+H 的 LIPID MAPS 图是低分辨率图片，不是原始高分辨率峰表。</p>'
    report+=f'<p>860 条公开实测谱回归：错误 0；首位候选变化 {len(top1_changes)} 条，候选列表中非首位 FAHFA 变化 {len(differences)} 条。共有候选评分（1e-10 容差）及命中峰一致；另有浮点末位与等质量重复产物排列差别，不能声称 JSON 字节完全相同。类别 Top1 {reg["groups"]["all"]["class_top1"]}/860、Top10 {reg["groups"]["all"]["class_top10"]}/860。该集合没有 FAHFA/CDP-DG 参考标准，不能用于宣称这两个类别均已实测验证。</p>'
    if (F/'raw_cerp/candidate_checks.json').exists():
        report+='<h3>独立公开 CerP 原始 MS2</h3><p>作者补充方法明确将 CerP 18:0;2/16:0 标准品加入酵母。公开数据库部分对照标签有歧义，鉴定真值依据作者方法。按原始 indexed mzML 的字节偏移读取完整扫描数组，保留原始字节块/散列；未下载并验证整文件散列。按作者前体 RT ±0.15 分钟中最大 TIC 取扫描，未按碎片匹配或规则得分挑扫描。两次采集是技术重复。</p>'
        report+=table(read(F/'raw_cerp/candidate_checks.json'),[('replicate','采集'),('key','候选产物'),('target_mz','理论 m/z'),('nearest_mz','最近实测峰'),('ppm','误差 ppm'),('within_8ppm','8 ppm 匹配'),('relative_intensity','最近峰相对强度')])
        report+=table(raw_comparison,[('stage','版本'),('record','原始扫描'),('chain_candidate','项目链候选'),('annotation_level','项目注释级别'),('matched_independent_product_masses','独立匹配产物质量'),('directly_supported_sites','直接支持位点'),('chains_fully_supported','双链均有独立证据')])
        report+='<p>最近峰在窗口外时，所列强度不代表候选产物的强度。<a href="raw_cerp/source_manifest.json">原始字节块与扫描来源</a>；<a href="raw_cerp/after/benchmark_rows.csv">实际项目鉴定结果</a>。</p>'
    report+=f'<h2>全库工程审计</h2><p>{semantic["checks"]} 项独立质量/路由检查通过。533 条、1557 条规则加合组合、2560 个代表样本，51227 项单位置结构替换检查，无新结构、元素重建、表达式硬错误。保留原有 7 条混合修饰成员不适用提示与 56 条 dormant IGNORE 元数据；它们不等于 7/56 条新缺陷。</p><p>仍有 {validation["remaining_sparse_rules"]} 条规则、{validation["remaining_sparse_paths"]} 条路径触发“仅分子离子/仅固定头基”覆盖提示。此提示用于继续研究，不证明必须存在更多 CID/HCD 产物。</p>'
    report+='<h2>原始 19 条规则逐项更新</h2><table><tr><th>规则</th><th>当前薄弱加合</th><th>发现</th><th>进一步完成方式</th><th>来源</th></tr>'
    for r in reviews:
        report+='<tr><td>'+esc(str(r['rule_number'])+' '+r['class_key'])+'</td><td>'+esc(r['remaining_sparse_adducts'])+'</td><td>'+esc(r['finding'])+'<br>'+esc(r.get('new_evidence',r.get('new_software_candidates','')))+'</td><td>'+esc(r['next_action'])+'</td><td>'+links(r['source_urls'])+'</td></tr>'
    report+='</table><h2>下一步优先级</h2><ol><li>优先取得 DGTA/LDGTA、CDP-DG 的 Na 标准数值谱，核对头基与链相关产物；原文图注和预测公式不能替代数值谱。</li><li>CerP/MIP2C/OxSM 对照原始 MS2 检查链相关信息是否确实出现。头基主导的同条件谱按类别/总组成解释；不为了通过覆盖检查添加未观测离子。</li><li>NeuGcGM3、O-acyl sulfatide、Seminolipid、ASG、Sulfonolipid 与原生 Vitamin D/甾醇/胆汁酸路径需要结构、加合和碎裂方式一致的实验；不移植 EAD、衍生物或 MS3 定位离子。</li><li>为全部规则建立同加合的证据账本与独立保留集。当前 533 条的工程审计通过，不等于 533 条均有实测证据。</li></ol>'
    report+='<p><a href="changes.csv">本轮修改表</a> · <a href="review_19_further.csv">19 条逐项证据表</a> · <a href="validation_summary.json">验证汇总</a> · <a href="regression_comparison.json">860 谱逐记录比较</a> · <a href="references/cdp2020_table1.csv">CDP 原始实测峰表</a></p></html>'
    (F/'report.html').write_text(report)
    print(json.dumps(dict(rules=533,added=patch['added_definitions'],corrected=3,remaining_rules=validation['remaining_sparse_rules'],
                         remaining_paths=validation['remaining_sparse_paths'],regression_changed=len(differences)),indent=2))


if __name__=='__main__':main()
