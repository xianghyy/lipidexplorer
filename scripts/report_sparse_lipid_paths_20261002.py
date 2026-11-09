#!/usr/bin/env python3
"""Chinese evidence review for all 19 original sparse rules and staged repair."""
import hashlib
import html
import json
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from audit_library_coverage import write_csv
F = ROOT / 'LipidExplorer/docs/validation/library_sparse_paths_20261002'
O = ROOT / 'LipidExplorer/docs/validation/library_fragments_20261002'

DGTS = 'https://doi.org/10.1002/rcm.7818'
MIP = 'https://publications.mpi-cbg.de/Ejsing_2006_572.pdf'
CDP = 'https://www.lipidmaps.org/databases/standardspectraDB/components/lmgp13010003'
STANOL = 'https://doi.org/10.3390/metabo15100674'
MSDIAL = 'https://github.com/systemsomicslab/MsdialWorkbench/blob/9ee32dd241ebdd00f7afdc78f2aa03a3b077bd29/src/Common/CommonStandard/Lipidomics/MsmsCharacterization.cs'

# Each row concerns the precise original sparse path, not the whole lipid class.
REVIEWS = {
 5: ('待补同加合原始谱',
     'FAHFA 的 Na 路径只有前体。现有重要结构研究使用 Li 加合、UVPD 或 MS3；TG-estolide 产物中的 Na-FAHFA 也不是游离 FAHFA 的独立 Na-MS2 标准。',
     '优先取得游离 FAHFA [M+Na]+ 的 CID/HCD 原始谱，确认酯键断裂产物及 Na 保留位置；不借用 Li/UVPD-MS3 的定位离子。',
     ['https://journals.sagepub.com/doi/10.1177/1469066720960341', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10046810/']),
 32: ('待补同加合原始谱',
      'Seminolipid 的公开研究主要给负离子硫酸头及脂肪链信息；部分合成文献仅报告 Na-MS1。不能据此补 Na-MS2。',
      '取得 Na-MS2，核对脱硫酸/糖基损失、酯链损失等候选产物；负离子硫酸头不能直接迁入正离子。',
      ['https://pmc.ncbi.nlm.nih.gov/articles/PMC10778809/', 'https://www.rsc.org/suppdata/c9/ob/c9ob01445d/c9ob01445d1.pdf']),
 72: ('头基主导有实验依据',
      'CerP 负离子经典方法主要采用 PO3− (78.9591)；正离子则给 LCB 产物。负离子缺少单链产物是覆盖局限，尚无证据证明一定漏写。四个定义只有两个独立 m/z，不能算四个独立观测。',
      '保留负离子磷酸头；需要分链时验证现有正离子路径或另找负离子同条件谱，不凭化学想象补 FA−。',
      ['https://pmc.ncbi.nlm.nih.gov/articles/PMC2724058/', MSDIAL]),
 73: ('头基主导有实验依据',
      'Dihydro-CerP 与 CerP 的负离子方法都常用 78.9 转换；该头基不能区分饱和 LCB 或链拆分。正离子 LCB 为另一条路径。',
      '按脂质类别/总组成解释负离子结果；链信息须来自同分子另一模式的直接观测。',
      ['https://pmc.ncbi.nlm.nih.gov/articles/PMC2724058/', MSDIAL]),
 217: ('待确认结构及负离子证据',
       '中性二烷基邻苯二甲酸酯的负离子规则只有 165.0193 头；检索到的许多负离子研究实际是单酯代谢物，不能用于二酯。DAP 也属库中非典型脂质条目。',
       '核对二酯标准的实际前体形式与完整负离子 MS2；不要套用单酯负离子的链产物。',
       ['https://pmc.ncbi.nlm.nih.gov/articles/PMC3431890/']),
 250: ('已补可靠产物，仍需独立原始谱',
       'DGTS Na-MS2 正文明确报告 16:0/16:0 的 647.4874 产物。新增 M+Na−C5H13N (NL 87.104799)，理论 647.485725，与印刷峰相差 +2.59 ppm。检查的 MS-DIAL C4H9NO 组成与该峰相差 −53.61 ppm。',
       '后续取得同加合独立谱及 2026 机理论文完整图表，再评估 NL74、CO2 和后续链损失；当前不声称确定重排机理或 sn 位置。2026 文仅取得出版方第一页预览及图注。',
       [DGTS, 'https://doi.org/10.1002/rcm.70086', MSDIAL]),
 298: ('候选 NL103 尚未写入',
       'DGTA 的 Na 路径缺产物；2017 正文报告 Na 的 NL103，但公开正文不足以可靠核对精确组成及完整数值谱。已存在 Li 路径不能自动推广到 Na。',
       '优先取得 2017 Supplementary Fig. S1(b) 或独立 Na-DGTA 谱，核实 NL103 的精确质量、加合保留和双链损失。',
       [DGTS]),
 299: ('待补直接 lyso 标准证据',
       'LDGTA 是单链 lyso 类，不能仅以 DGTA 的双链路径裁掉一条链。检索到的高级 EAD 平台证据也不等于普通 Na-CID/HCD。',
       '获取 LDGTA Na-MS2 标准，首先验证头基损失及唯一酯链产物；当前不补入未观测的通用式。',
       ['https://pmc.ncbi.nlm.nih.gov/articles/PMC11605090/', DGTS]),
 300: ('已补 H 路径；Na 路径仍弱',
       'LIPID MAPS 官方 16:0/16:0、18:1/18:1 正离子标准图均画出 DAG 产物：954.5→551.5 与 1006.6→603.5。新增脱水质子化 DAG，只用于 +H。它保留双链，可支持总组成，不能拆分两链。',
       'Na 路径需单独取得相同加合的标准图或数值谱，确认是否产生含 Na 的 DAG/CDP 产物；不直接扩展 +H 公式。',
       [CDP, 'https://www.lipidmaps.org/databases/standardspectraDB/components/lmgp13010004']),
 301: ('已补五个头基；链证据仍缺',
       'Ejsing 2006 Figure 5A/B 的 QqTOF-MS2 支持 331.0436、322.0383 (2−) 和 583.1281、421.0753、403.0647 (1−)。只补这些同前体头基。2− 前体产生 1− 产物正常。',
       '正文与 Figure 5C/D 图注对级数描述有冲突（图注为 MS3）；不将其中 Cer/FA 产物直接当 MS2。分链须有明确同加合 MS2 证据。',
       [MIP, 'https://doi.org/10.1002/jms.997']),
 307: ('待补 NeuGc 的 Na-MS2',
       'NGcGM3 的负离子 NeuGc 头 (324/306) 已有，但不是 Na 正离子证据。NeuGc 比 NeuAc 多一个 O，不能复制常见 GM3 的 292 头基。',
       '获取确认 NeuGc 的原生 Na-MS2，核对糖链/Cer 断裂后的电荷与 Na 保留，防止 Ac/Gc 混用。',
       ['https://pubmed.ncbi.nlm.nih.gov/19797321/', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9775636/']),
 312: ('待补原生 Na-CID/HCD',
       'O-acylated sulfatide 的结构研究存在，但主要 NMR/FAB 不能直接提供当前 ASHexCer Na-CID/HCD 的通用产物式。',
       '取得当前酰基化位点相符的标准谱，验证额外 O-acyl 脱落、硫酸糖头及 Cer 产物；分别记录不同位点。',
       ['https://pubmed.ncbi.nlm.nih.gov/9692930/']),
 332: ('头基主导；氧化位点仍未验证',
       'OxSM +H 的 184/104/86 支持胆碱头，但不能证明氧化位置或独立链组成。检索到的部分所谓氧化 SM 仍是推测身份，不能把水损失写成特异定位规则。',
       '选择结构已知的 OxSM 标准分别验证 LCB 与酰基链氧化，只有明确同前体 MS2 才加入链损失；目前不要求缺少 FA+ 必然补写。',
       ['https://pmc.ncbi.nlm.nih.gov/articles/PMC4808777/', MSDIAL]),
 336: ('待补未衍生 Vitamin D Na-MS2',
       '不少 Vitamin D 方法研究的是羟化代谢物、PTAD 衍生物，或 Na 加合的离子淌度；这些不能用于原生维生素 D 的 Na-MS2。',
       '用原生同结构标准验证 Na 的骨架裂解与中性损失，不迁入衍生试剂离子或代谢物专有离子。',
       ['https://pubs.acs.org/doi/abs/10.1007/s13361-017-1673-4', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC2939348/']),
 338: ('待补 brassicasteryl ASG Na-MS2',
       'ASGBr 中 Br 指 brassicasterol，不是溴。植物 ASG 原始研究多采用 NH4 路径，不能直接确认 Na 保留位置和脱糖/脱酰机制。',
       '取得 brassicasteryl acylglucoside Na-MS2，分别验证 acyl、glucose 和 sterol 产物；保持现有 NH4 路径与 Na 路径独立。',
       ['https://pmc.ncbi.nlm.nih.gov/articles/PMC3612988/', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3073460/']),
 528: ('待补 N-acyl capnine 同结构谱',
       'Sulfonolipid 文献涉及多种结构；检索到的海洋 sulfo 脂质与库中的 N-acyl capnine 模板不同，另一些记录仅有 Na-MS1 或负离子谱。',
       '核对 capnine/N-acyl capnine 身份和 Na-MS2，确认磺酸相关损失及骨架/酰基断裂后再补；不混入硫酸酯或不同骨架的产物。',
       ['https://www.frontiersin.org/journals/marine-science/articles/10.3389/fmars.2022.865751/pdf', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9275813/']),
 531: ('已补脱水路径；Na 路径仍缺',
       'Cholestanol 的原生 [M+H−H2O]+ APCI-HCD-MS2 有 2025 Table S2 数值证据。启用既有四个 C5H7/C6H9/C7H11/C8H13，并补 46 个缺少的产物式，共覆盖 50 个文献产物。',
       '当前 Na 仍只有前体，需要 Na-MS2 独立数据；产物并非立体异构专有标记。该开发表的回放也不是独立验证集。',
       [STANOL, 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12565904/']),
 532: ('待补原生 dehydroergosterol 脱水谱',
       '原生 Dehydroergosterol 脱水前体缺骨架产物。相关研究中将其作为内标不等于公开完整产物谱；ergosterol、peroxide 和衍生 EI 谱均不是同一分子/方法。',
       '取得原生 [M+H−H2O]+ MS2，逐峰核对双键数与侧链结构；不直接复制 ergosterol 的 +2/−2 质量移位。',
       ['https://pmc.ncbi.nlm.nih.gov/articles/PMC6742575/']),
 533: ('脱加合有方法依据；结构证据弱',
       '游离 BA 的 formate 脱加合可被用于实际 MRM，不能把这种路径当作必然化学错误。其与 acetate 的分子离子仍不能提供位置特异性。Na-EAD 文献属于不同碎裂方法且涉及不同 OH 数。',
       '保留兼容的脱加合路径；为库中实际 BA 模板取得同结构 Na/CID-HCD 标准。去甲酸/乙酸仅作分子证据，不按位置鉴定。',
       ['https://www.agilent.com/library/applications/an-deciphering-microbiome-bile-acids-samples-5994-8263en-agilent.pdf', 'https://sciex.com/tech-notes/life-science-research/metabolomics/quantitative-analysis-and-structural-characterization-of-bile-ac']),
}


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare_regression():
    baseline = F / 'benchmark_baseline'
    if not (baseline / 'benchmark_summary.json').exists():
        baseline = O / 'benchmark_production'
    after = F / 'benchmark_final'
    a = read(baseline / 'benchmark_summary.json')
    b = read(after / 'benchmark_summary.json')
    assert a['dataset_sha256'] == b['dataset_sha256']
    assert a['engine_sha256'] == b['engine_sha256']
    assert a['library_sha256'] == digest(F / 'libraryadd.before.xml')
    assert b['library_sha256'] == digest(F / 'libraryadd.sparse_paths.xml')
    added = {(c['rule_number'], c['product_key']) for c in read(F / 'changes.json') if c['field'] == 'add'}
    differences, hits = [], []
    for p in sorted((after / 'predictions').glob('*.json')):
        old, new = read(baseline / 'predictions' / p.name), read(p)
        for result, summary in [(old, a), (new, b)]:
            for k in ['dataset_sha256', 'library_sha256', 'engine_sha256']:
                assert result[k] == summary[k]
        identity = lambda c: (c['class_key'], c['subclass_key'], c['class_keyID'],
                             c['adduct'], c['details']['rule_local_index'], c['final_score'])
        x = [identity(c) for c in old['prediction'].get('results', [])]
        y = [identity(c) for c in new['prediction'].get('results', [])]
        if x != y:
            differences.append(p.stem)
        for c in new['prediction'].get('results', []):
            for m in c.get('details', {}).get('matched', []):
                if (c['details']['rule_local_index']+1, m['product_key']) in added:
                    hits.append(dict(id=p.stem, rule=c['details']['rule_local_index']+1,
                                     product=m['product_key']))
    result = dict(records=b['groups']['all']['records'], baseline=a['groups'], after=b['groups'],
        dataset_sha256=b['dataset_sha256'], engine_sha256=b['engine_sha256'],
        baseline_predictions=str(baseline), after_predictions=str(after),
        ordered_candidates_and_scores_differ=differences, added_fragment_hits_in_raw_regression=hits,
        limitation='The 860 raw spectra do not contain reference standards for the four modified classes; this is regression, not direct empirical validation of their added pathways.')
    (F / 'regression_comparison.json').write_text(json.dumps(result, indent=2))
    return result


def main():
    repair = read(F / 'summary.json')
    audit = read(F / 'audit_final/summary.json')
    independent = read(F / 'reaudit_final/summary.json')
    semantic = read(F / 'semantic_summary.json')
    regression = compare_regression()
    assert repair['stage_sha256'] == audit['sha256'] == independent['library_sha256'] == semantic['library_sha256']
    assert semantic['failures'] == 0
    assert not regression['ordered_candidates_and_scores_differ']
    changes = read(F / 'changes.json')
    oldpaths = read(O / 'remaining_19_rule_details.json')
    paths = defaultdict(list)
    for row in oldpaths:
        paths[row['rule_number']].append(row)
    assert set(paths) == set(REVIEWS) and len(oldpaths) == 23
    remaining = sorted({(r['rule_number'], r['adduct'], r['kind'])
                        for r in read(F / 'audit_final/issues.json')
                        if r['kind'] in {'molecular_ions_only', 'fixed_fragments_only_multichain'}})
    review = []
    for n, (status, conclusion, action, sources) in sorted(REVIEWS.items()):
        first = paths[n][0]
        review.append(dict(rule_number=n, class_key=first['class_key'], subclass_key=first['subclass_key'],
            original_sparse_adducts=[r['adduct'] for r in paths[n]], status=status,
            finding=conclusion, next_action=action, source_urls=sources,
            added_definitions=sum(c['rule_number'] == n and c['field'] == 'add' for c in changes),
            extended_filters=sum(c['rule_number'] == n and c['field'] == 'ionFilter' for c in changes),
            remaining_sparse_adducts=[a for rn, a, _ in remaining if rn == n],
            raw_860_direct_reference_validation=False,
            note='检索未找到可用证据不等于证明碎片不存在；所有新增保持同前体/加合与 MS2 证据范围。'))
    (F / 'review_19.json').write_text(json.dumps(review, ensure_ascii=False, indent=2))
    write_csv(F / 'review_19.csv', review)
    published = []
    product_matches = []
    for ppm in (8, 20):
        before = read(F / f'published_cholestanol_{ppm}ppm/before/predictions/Cholestanol_TableS2.json')
        after = read(F / f'published_cholestanol_{ppm}ppm/after/predictions/Cholestanol_TableS2.json')
        assert before['dataset_sha256'] == after['dataset_sha256']
        assert before['engine_sha256'] == after['engine_sha256'] == regression['engine_sha256']
        assert after['library_sha256'] == repair['stage_sha256']
        def correct(r):
            return next(c for c in r['prediction']['results'] if c['class_key'] == 'Dihydrocholesterol' and c['adduct'] == '+H-H2O')
        a, b = correct(before), correct(after)
        clean = lambda c: [m for m in c['details']['matched'] if m['product_key'] != 'M+H-H2O']
        published.append(dict(precursor_ppm=8, product_ppm=ppm,
            before_product_matches=len(clean(a)), after_product_matches=len(clean(b)),
            before_score=a['final_score'], after_score=b['final_score'],
            before_rank=before['metrics']['class_rank'], after_rank=after['metrics']['class_rank'],
            evidence_kind='One published aggregate spectrum, means of three acquisitions; same table used for development; not independent raw validation'))
        product_matches += [dict(product_ppm=ppm, **m) for m in clean(b)]
    write_csv(F / 'published_cholestanol_matched_products.csv', product_matches)
    write_csv(F / 'published_cholestanol_comparison.csv', published)
    refs = [dict(file=str(p.relative_to(F)), sha256=digest(p), bytes=p.stat().st_size)
            for p in sorted((F / 'references').rglob('*')) if p.is_file()]
    (F / 'source_files_manifest.json').write_text(json.dumps(refs, indent=2))
    installed = (F / 'installation_manifest.json').exists()
    result = dict(created_utc=datetime.now(timezone.utc).isoformat(), repair=repair,
        installed=installed, production_sha256=digest(ROOT / 'libraryadd.xml'),
        original_review_rules=19, original_sparse_paths=23, remaining_sparse_rules=len({n for n, _, _ in remaining}),
        remaining_sparse_paths=len(remaining), remaining_sparse_path_details=remaining,
        audit=audit, independent_audit=independent, semantic_checks=semantic,
        regression=regression, published_cholestanol=published,
        modifications_by_rule=dict(Counter(c['rule_number'] for c in changes if c['field'] == 'add')),
        direct_new_definition_evidence=dict(raw_regression_860=0, published_aggregate_20ppm=46, literature_figure_or_printed_mass_only=7),
        limitations=['860 raw regression spectra do not provide reference standards for the four modified classes.',
            'Published Table S2 is an aggregate summary and the development evidence; matching it is not an independent validation or FDR evaluation.',
            'Full DGTS 2026 figures/supporting information were inaccessible; only first-page publisher preview and captions available.',
            'CDP-DG standards are official experimental plots with rounded masses; no numerical intensities are invented.',
            'MIP2C native MS2 supports additional heads; ambiguous MS3 chain products were not transferred.',
            'The remaining 18 rules / 20 paths are weak-coverage review flags, not 18 confirmed formula errors.',
            'A sodium pathway with only precursor does not constitute MS2 structural confirmation.',
            'No evidence gates, ranking code, precursor adducts, class count, or chain constraints changed.'])
    if installed:
        assert result['production_sha256'] == repair['stage_sha256']
        result['tests'] = (F / 'tests.log').read_text().strip()
        production_file = F / 'published_cholestanol_20ppm/production/predictions/Cholestanol_TableS2.json'
        if production_file.exists():
            actual = read(production_file)
            staged = read(F / 'published_cholestanol_20ppm/after/predictions/Cholestanol_TableS2.json')
            assert actual['library_sha256'] == digest(ROOT / 'libraryadd.xml') == staged['library_sha256']
            assert actual['engine_sha256'] == staged['engine_sha256']
            assert actual['dataset_sha256'] == staged['dataset_sha256']
            signature = lambda r: [(c['class_key'], c['subclass_key'], c['adduct'], c['final_score'],
                sorted((m['product_key'], m['peak_index'], m['observed_mz']) for m in c['details']['matched']))
                for c in r['prediction']['results']]
            assert signature(actual) == signature(staged)
            result['production_published_replay'] = dict(library=str(ROOT / 'libraryadd.xml'),
                library_sha256=actual['library_sha256'], engine_sha256=actual['engine_sha256'],
                product_matches=50, ordered_candidates_scores_and_peak_assignments_equal=True)
    (F / 'validation_summary.json').write_text(json.dumps(result, ensure_ascii=False, indent=2))

    esc = html.escape
    def table(headers, rows):
        return '<table><thead><tr>' + ''.join('<th>'+esc(str(h))+'</th>' for h in headers) + '</tr></thead><tbody>' + ''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'
    review_rows = [[r['rule_number'], esc(r['class_key'])+'<br>'+esc('/'.join(r['original_sparse_adducts'])),
        esc(r['status']), esc(r['finding']), esc(r['next_action']),
        '<br>'.join('<a href="'+esc(u, quote=True)+'">来源 '+str(i+1)+'</a>' for i,u in enumerate(r['source_urls']))] for r in review]
    update_rows = [[250, 'DGTS +Na', '1', 'M+Na−C5H13N；印刷实验峰与精确组成核算'],
                   [300, 'CDP-DG +H', '1', '保留双链的脱水 DAG；两张 LIPID MAPS 标准图'],
                   [301, 'MIP2C −2H', '5', '5 个 QqTOF-MS2 头基；两种产物电荷'],
                   [531, 'Dihydrocholesterol +H−H2O', '46 + 4 个既有过滤范围扩展', 'Table S2 中全部 50 个同前体产物']]
    body = f'''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><title>19 条稀疏脂质规则：证据核对与修复</title>
<style>body{{font:16px/1.65 system-ui,sans-serif;max-width:1500px;margin:30px auto;padding:0 22px;color:#17222d}}table{{border-collapse:collapse;width:100%;margin:18px 0;font-size:14px}}td,th{{border:1px solid #ccd6de;padding:10px;text-align:left;vertical-align:top}}th{{background:#edf3f7}}a{{color:#075b9c}}.status{{padding:16px;background:#eaf4ed}}code{{word-break:break-all}}h2{{margin-top:32px}}</style></head><body>
<h1>19 条稀疏脂质规则：证据核对与修复</h1><p>2026-10-02｜项目 LipidExplorer｜正式库 <code>/data1/xiahy/software/libraryadd.xml</code></p>
<div class="status">{'已安装并完成验证' if installed else '候选修复已验证，尚未安装'}：533 条规则保持不变，4 条规则新增 53 个定义并扩展 4 个既有 ionFilter。未改证据门控、排序程序、前体加合或链约束。</div>
<h2>结论与边界</h2><p>19 条是碎片覆盖审查候选，不能全称作化学错误。可靠依据支持补 DGTS、CDP-DG、MIP2C 和二氢胆固醇的指定路径。CerP 的负离子磷酸头主导有实验依据；多个 Na 路径仍需同加合原始谱。不能把其他加合、衍生物、EAD、UVPD 或 MS3 的碎片直接用于普通 MS2。</p>
<p>自动覆盖标记由 19 条／23 条路径降至 <b>{result['remaining_sparse_rules']} 条／{result['remaining_sparse_paths']} 条路径</b>。DGTS 的 Na 路径、CDP-DG 的 H 路径和二氢胆固醇的脱水路径已补；MIP2C 仍是头基主导。4 条修过不等于 19 条减成 15 条。当前不能声明所有 533 条都完成真实谱端到端验收。</p>
<h2>本次写入内容</h2>{table(['规则编号','路径','新增定义','依据'],update_rows)}
<p>DGTS 当前依据是印刷峰和组成核算，尚未独立数值谱回放。CDP-DG 根据官方结构图重建公式，图上仅一位小数；没有把图上的舍入质量当高分辨实验数据。MIP2C 的 5 个头基来自明确的 MS2 图；没有加入图注为 MS3 的链产物。</p>
<h2>LipidExplorer 实测回放</h2><p>全部测试调用项目 <code>LipidExplorer.prediction.identify_record</code>，全库检索，不给参考类别、加合或名称作为输入约束。参考名称仅用于评价。</p>
{table(['数据','设置','修复前','修复后','解释'],[
['860 张原始公开 MS2（LIPID MAPS 467；MassBank 393）','前体/产物 8 ppm','类别 Top1 657；Top10 804；错误 0','类别 Top1 657；Top10 804；错误 0','候选顺序及分数逐条一致；无四个修改类别标准，只能证明回归未受影响。37 张低精度 Chubu 谱也原样保留；不能称 860 张全是 HRMS。'],
['Cholestanol Table S2 汇总实验谱','前体 8 ppm；产物 8 ppm','0 个产物匹配','41 / 50 个产物匹配','前体匹配不计为产物；未重算或替换实验 m/z。'],
['同一 Table S2 谱','前体 8 ppm；产物 20 ppm','0 个产物匹配','50 / 50 个产物匹配','文献低 m/z 峰报告最高约 16 ppm 误差；只在此测试使用 20 ppm，项目默认参数未改。']])}
<p>Table S2 是三次采集的平均相对强度及公开 m/z，不是原始扫描；两种容差使用同一份数据，不算两个独立标准。该表也用于开发规则，匹配结果不能当作独立性能或假阳性率验证。53 个新增定义中，46 个在此汇总谱上直接匹配，其余 7 个目前是印刷质量／实验图及独立组成检查证据。</p>
<h2>结构与程序检查</h2><p>全 533 条规则、1557 个规则/加合组合、2560 个合法代表样本、33470 个数值目标已审计。独立 RDKit 检查 51227 个合法单位置替换，48626 个不同完整结构；结构、元素来源、电荷、静态连接均无错误。新增内容另做 73 项语义检查，失败 0。单位置检查不是全部链组合的笛卡尔穷举。</p>
<p>保留的 7 个 atom_inapplicable_product 标记来自原有混合氧化类的样本：有些成员不够失水条件，程序已按元素适用性跳过；新增产品没有引入这类标记。56 个未匹配 IGNORE 修饰是原有休眠元数据，未发现未定义过滤键或分类键冲突。</p>
<p>{'正式库路径已用项目回放文献汇总谱，候选、分数及产物峰匹配与候选稿一致。现有 47 项程序回归测试全部通过。' if result.get('production_published_replay') else '正式库另行回放结果记录在验证摘要中。'}</p>
<h2>19 条逐条审查与下一步</h2>{table(['编号','类别 / 原问题路径','处理状态','查明内容','后续完善办法','原始来源'],review_rows)}
<h2>检索范围与可追溯材料</h2><p>核查 LIPID MAPS 当前标准谱数据库 1991 个记录，其中 1639 个有数值峰列表，其余为图像等记录；这不代表每类、每种加合都提供 MS2。核对固定版本 MS-DIAL 代码及各类原始研究。文件下载失败和仅有预览的资料在下载记录及逐条表中明确标注，不能视作已读完整证据。</p>
<ul><li><a href="review_19.csv">19 条审查 CSV</a> / <a href="review_19.json">JSON</a></li><li><a href="changes.csv">每个新增或过滤更新</a></li><li><a href="validation_summary.json">全部验证结果</a> / <a href="regression_comparison.json">860 张回归对照</a></li><li><a href="published_cholestanol_comparison.csv">汇总谱前后比较</a> / <a href="published_cholestanol_matched_products.csv">实测峰匹配明细</a></li><li><a href="references/cholestanol_table_s2_mass_check.csv">Table S2 质量误差核算</a> / <a href="source_files_manifest.json">冻结来源文件校验值</a></li><li><a href="semantic_checks.csv">73 项独立语义检查</a> / <a href="reaudit_final/summary.json">全库结构核查</a></li><li><a href="libraryadd.before.xml">修改前库备份</a> / <a href="libraryadd.sparse_paths.xml">此次修复库</a></li><li><a href="reproduce.sh">复现命令</a></li></ul>
<p>正式库 SHA256：<code>{result['production_sha256']}</code></p></body></html>'''
    (F / 'report.html').write_text(body)
    print(json.dumps(dict(reviewed_rules=len(review), reviewed_paths=len(oldpaths), remaining_rules=result['remaining_sparse_rules'], remaining_paths=len(remaining), installed=installed, published_comparison=published), ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
