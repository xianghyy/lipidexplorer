#!/usr/bin/env python3
"""Build a reproducible report from the final, actual-project MS2 replay.

Candidate hits describe observed support, never independent validation of
the enumerated chains, subclass, sn position or fragmentation mechanism.
"""
from __future__ import annotations

import csv
import difflib
import hashlib
import html
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
F = ROOT / 'LipidExplorer/docs/validation/library_completion_20261001'


def read(name):
    return json.loads((F / name).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(name, value):
    (F / (name + '.json')).write_text(json.dumps(value, ensure_ascii=False, indent=2))
    if isinstance(value, list) and value:
        fields = list(dict.fromkeys(k for row in value for k in row))
        with (F / (name + '.csv')).open('w', newline='', encoding='utf-8-sig') as out:
            writer = csv.DictWriter(out, fieldnames=fields)
            writer.writeheader()
            for row in value:
                writer.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, (list, dict)) else v
                                 for k, v in row.items()})


def close(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if isinstance(a, (float, int)) and isinstance(b, (float, int)):
        return abs(a - b) <= max(1e-9, abs(a) * 1e-12)
    return a == b


def canonical_prediction(value):
    value = json.loads(json.dumps(value))
    for candidate in value['results']:
        # Equimass aliases can exchange their display order after tiny
        # floating-point differences. Keep candidate order and every target
        # assignment; normalize only the order of the matched-ion multiset.
        candidate['details']['matched'].sort(key=lambda m: (
            m.get('product_local_index') if m.get('product_local_index') is not None else -1,
            m.get('target_ordinal') if m.get('target_ordinal') is not None else -1,
            m.get('peak_index') if m.get('peak_index') is not None else -1,
            m['product_key']))
    return value


def target_parity():
    def key(row):
        return (row['rule_number'], row['adduct'], row['sample'], row['product_key'], row['charge'])
    old = {key(r): r for r in read('audit_before_cleanup/targets.json')}
    new = {key(r): r for r in read('audit_after/targets.json')}
    removed = sorted(old.keys() - new.keys())
    added = sorted(new.keys() - old.keys())
    changed = sorted(k for k in old.keys() & new.keys()
                     if abs(old[k]['product_mz'] - new[k]['product_mz']) > 1e-6)
    assert len(removed) == 14 and all(k[0] in range(185, 192) and k[1] == '+Na'
                                    and k[3] == 'M+H' for k in removed)
    expected_added = {(273, a, 1, 'M+H-4H2O', 1) for a in ['+H','+NH4']}
    for path in read('audit_after/paths.json'):
        if path['class_key'] in {'PG','LPG'} and path['adduct'] == '-H':
            expected_added.update((path['rule_number'], '-H', path['sample'], key, -1)
                                  for key in ['GP-H','H2PO4'])
    assert set(added) == expected_added
    assert not changed
    save('inactive_cleanup_target_parity', dict(
        before_targets=len(old), after_targets=len(new),
        removed_target_keys=removed, changed_target_keys=changed, added_target_keys=added,
        archived_definitions=423, archive_removed_eligible_target_keys=[],
        removed_target_reason='Seven unsupported Na-to-H intact-ion hypotheses, two representatives each; separate from dormant-template archival.',
        scope='Two legal representatives per rule and every declared adduct; archived definitions independently proven inapplicable by static adduct/polarity/parent constraints.',
        tolerance_da=1e-6))


def table(rows, columns, searchable=False):
    esc = lambda v: html.escape(str(v))
    result = '<table' + (' class="filterable"' if searchable else '') + '><thead><tr>'
    result += ''.join('<th>' + esc(title) + '</th>' for key, title in columns) + '</tr></thead><tbody>'
    for row in rows:
        result += '<tr>'
        for key, _ in columns:
            value = row.get(key, '')
            if isinstance(value, (list, dict)):
                value = json.dumps(value, ensure_ascii=False)
            cell = esc(value)
            if isinstance(value, str) and value.startswith('https://'):
                cell = '<a href="' + esc(value) + '">' + esc(value) + '</a>'
            result += '<td>' + cell + '</td>'
        result += '</tr>'
    return result + '</tbody></table>'


def main():
    data = read('experimental_dataset.json')
    references = {r['id']: r for r in data}
    before = {r['id']: r for r in read('benchmark_before/benchmark_rows.json')}
    after = {r['id']: r for r in read('benchmark_production/benchmark_rows.json')}
    stage_summary = read('benchmark_after/benchmark_summary.json')
    production = read('benchmark_production/benchmark_summary.json')
    independent = read('independent_audit/summary.json')
    inventory = read('audit_after/inventory.json')
    repair = read('repair_log.json')
    installation = read('installation_manifest.json')
    final_hash = sha(ROOT / 'libraryadd.xml')
    assert final_hash == repair['output_sha256'] == production['library_sha256'] == independent['library_sha256']
    runtime = {p.name: sha(p) for p in sorted((ROOT / 'LipidExplorer').glob('*.py'))}
    assert runtime == production['runtime_sha256'] == stage_summary['runtime_sha256']
    assert production['groups'] == stage_summary['groups']
    assert production['groups']['all']['errors'] == 0
    assert len(data) == len(before) == len(after) == 787
    assert not independent['elemental_flag_counts'] and not independent['static_flag_counts']
    assert not independent['structure_flag_counts'] and independent['atom_reconstruction_failures'] == 0
    assert '47 passed' in (F / 'tests.log').read_text()
    predictions = {}
    parity_differences = []
    presentation_order_differences = []
    for sid in sorted(references):
        p = read('benchmark_production/predictions/' + sid + '.json')
        staged = read('benchmark_after/predictions/' + sid + '.json')
        assert p['reference']['payload'] == staged['reference']['payload'] == references[sid]['payload']
        if not close(p['prediction'], staged['prediction']):
            presentation_order_differences.append(sid)
        if not close(canonical_prediction(p['prediction']), canonical_prediction(staged['prediction'])):
            parity_differences.append(sid)
        predictions[sid] = p['prediction']
    save('production_parity', dict(records=787, prediction_differences=parity_differences,
        raw_matched_display_order_differences=presentation_order_differences,
        comparison='Candidate order, identities, scores and all peak/target assignments preserved; only matched-ion list presentation order normalized.',
        absolute_tolerance=1e-9, relative_tolerance=1e-12,
        library_sha256=final_hash, runtime_sha256=runtime,
        actual_entrypoint='LipidExplorer.prediction.identify_record'))
    assert not parity_differences, parity_differences
    target_parity()

    def metric(ids):
        ids = list(ids)
        part = dict(records=len(ids), subclass_labeled_records=sum(bool(references[s]['expected_subclasses']) for s in ids))
        for when, rows in [('before', before), ('after', after)]:
            for field, label in [('class_rank', 'class'), ('class_adduct_rank', 'class_adduct'), ('subclass_rank', 'historical_subclass_mapping')]:
                part[when + '_' + label + '_top1'] = sum(rows[s].get(field) == 1 for s in ids)
                part[when + '_' + label + '_top10'] = sum(rows[s].get(field) is not None for s in ids)
        return part

    class_rows = [dict(class_key=k, **metric(s['id'] for s in data if s['expected_classes'][0] == k))
                  for k in sorted({s['expected_classes'][0] for s in data})]
    cohorts = [dict(cohort=k, **metric(s['id'] for s in data if s['cohort'] == k))
               for k in sorted({s['cohort'] for s in data})]
    transitions = []
    changes = []
    for field in ['class_rank', 'class_adduct_rank', 'subclass_rank']:
        gains = [s for s in after if before[s].get(field) != 1 and after[s].get(field) == 1]
        losses = [s for s in after if before[s].get(field) == 1 and after[s].get(field) != 1]
        transitions.append(dict(metric=field, top1_gains=len(gains), top1_losses=len(losses), gain_ids=gains, loss_ids=losses))
        for sid in gains + losses:
            changes.append(dict(id=sid, metric=field, change='gain' if sid in gains else 'loss',
                reference_name=references[sid]['reference_name'], reference_url=references[sid]['reference_url'],
                expected_classes=references[sid]['expected_classes'], expected_subclasses=references[sid]['expected_subclasses'],
                before_rank=before[sid].get(field), after_rank=after[sid].get(field),
                before_top_subclass=before[sid].get('top_subclass'), after_top_subclass=after[sid].get('top_subclass')))
    save('class_comparison', class_rows)
    save('cohort_comparison', cohorts)
    save('top1_transitions', transitions)
    save('top1_changed_records', changes)

    issues = read('audit_after/issues.json')
    weak = sorted({(r['rule_number'], r['class_key'], r['subclass_key'], r['adduct'], r['kind'])
                   for r in issues if r['kind'] in {'molecular_ions_only', 'fixed_fragments_only_multichain'}})
    weak_rows = [dict(rule_number=n, class_key=c, subclass_key=s, adduct=a, issue=k,
        status='仅完整分子离子；结构碎片计分为零，候选保留' if k == 'molecular_ions_only'
               else '有固定碎片；不能由此确认全部脂肪链',
        evidence_needed='对应类别、结构和加合形式的实验 MS2；不转移未验证的其他加合形式链碎片')
        for n, c, s, a, k in weak]
    save('remaining_evidence_limits', weak_rows)

    per_rule_matches = defaultdict(set)
    per_rule_fragments = defaultdict(set)
    per_rule_subclass = defaultdict(set)
    added_matches = defaultdict(set)
    new_keys = {(c['rule_number'], c['product_key']) for c in repair['changes'] if c['field'] == 'add'}
    for sid, output in predictions.items():
        ref = references[sid]
        for candidate in output['results']:
            details = candidate['details']
            index = details.get('rule_local_index')
            if index is None or candidate['class_key'] not in ref['expected_classes']:
                continue
            if ref['expected_adduct'] is None or candidate['adduct'] != ref['expected_adduct']:
                continue
            n = index + 1
            per_rule_matches[n].add(sid)
            if details['evidence_scope'] == 'fragment_supported':
                per_rule_fragments[n].add(sid)
            if candidate['subclass_key'] in ref['expected_subclasses']:
                per_rule_subclass[n].add(sid)
            for match in details.get('matched', []):
                pair = (n, match['product_key'])
                if pair in new_keys:
                    added_matches[pair].add(sid)
    weak_by_rule = defaultdict(list)
    for row in weak_rows:
        weak_by_rule[row['rule_number']].append(row['adduct'] + ':' + row['issue'])
    all_rules = []
    for row in inventory:
        n = row['rule_number']
        available = [s for s in data if row['class_key'] in s['expected_classes'] and s['expected_adduct'] in row['adducts']]
        all_rules.append(dict(**row, modified_in_this_round=n in repair['rules'],
            source_class_adduct_records=len(available),
            same_class_adduct_candidate_top10_records=len(per_rule_matches[n]),
            same_class_adduct_fragment_candidate_top10_records=len(per_rule_fragments[n]),
            historical_subclass_mapping_top10_records=len(per_rule_subclass[n]),
            matched_reference_ids=sorted(per_rule_matches[n]), weak_paths=weak_by_rule[n],
            experimental_status='同类同加合候选有碎片命中，具体子类和链结构需另证' if per_rule_fragments[n]
                else '同类同加合候选仅分子离子命中' if per_rule_matches[n]
                else '本实谱集合未覆盖该规则的同类同加合碎片命中'))
    save('all_rule_evidence', all_rules)
    additions = []
    for change in repair['changes']:
        if change['field'] != 'add':
            continue
        element = ET.fromstring(change['after'])
        matches = sorted(added_matches[(change['rule_number'], change['product_key'])])
        additions.append(dict(rule_number=change['rule_number'], class_key=change['class_key'],
            product_key=change['product_key'], expression=element.text,
            charge=element.get('charge'), ion_filter=element.get('ionFilter'), source=change['source'],
            reason=change['reason'], same_class_adduct_numeric_match_records=len(matches),
            matched_reference_ids=matches,
            evidence_status='本集合有对应数字 MS2 命中；相应参考谱参与修复，非独立盲测' if matches
                else '文献或软件公式支持；本集合尚无对应类别/加合形式实谱直接命中'))
    save('added_fragment_evidence', additions)
    save('fragment_changes', repair['changes'])

    software = read('references/software_source_fetch.json')
    for filename, url in [
        ('lipidmatch.txt', 'https://raw.githubusercontent.com/GarrettLab-UF/LipidMatch/master/LipidMatch.r'),
        ('lipyd_fragment.txt', 'https://raw.githubusercontent.com/saezlab/lipyd/master/src/lipyd/fragment.py'),
        ('lipyd_ms2.txt', 'https://raw.githubusercontent.com/saezlab/lipyd/master/src/lipyd/ms2.py')]:
        software.append(dict(url=url, status=200, sha256=sha(F / 'references' / filename)))
    save('source_manifest', dict(recorded_utc=datetime.now(timezone.utc).isoformat(),
        software=software, source_commit_verified=False,
        provenance='Upstream source content frozen with SHA256; GitHub commit lookup was unavailable. Do not claim a pinned upstream commit.',
        spectrum_sources=['https://www.lipidmaps.org/databases/standardspectraDB/download/json',
                          'https://massbank.eu/MassBank-api/records/'],
        reference_dataset_sha256=sha(F / 'experimental_dataset.json'),
        research_urls=sorted({c['source'] for c in repair['changes'] if c.get('source', '').startswith('https://')})))
    patch = ''
    for name in installation['changed_runtime']:
        patch += ''.join(difflib.unified_diff((F / 'baseline_engine' / name).read_text().splitlines(True),
                       (ROOT / 'LipidExplorer' / name).read_text().splitlines(True),
                       fromfile='baseline/' + name, tofile='LipidExplorer/' + name))
    (F / 'runtime_changes.patch').write_text(patch)

    summary = dict(completed_utc=datetime.now(timezone.utc).isoformat(),
        production_library=str(ROOT / 'libraryadd.xml'), library_sha256=final_hash,
        actual_entrypoint='LipidExplorer.prediction.identify_record',
        rules=533, changed_rules=len(repair['rules']), fragment_definitions=sum(r['product_count'] for r in inventory),
        new_fragment_definitions=len(additions), archived_inactive_definitions=423,
        corrected_fragment_expressions=39, corrected_product_keys=20,
        corrected_molecular_adduct_applicability=7,
        new_diagnostic_gates=0, precursor_adduct_declarations_changed=0,
        tests_passed=47, experimental_spectra=787, newly_added_spectra=229,
        primary_reference_classes=len(class_rows), sources=dict(Counter(s['source'] for s in data)),
        source_identity_name_groups=len({(s['source'], s['reference_name']) for s in data}),
        overall=metric(references), top1_transitions=transitions,
        molecular_only_adduct_paths=sum(r['issue'] == 'molecular_ions_only' for r in weak_rows),
        fixed_only_multichain_adduct_paths=sum(r['issue'] == 'fixed_fragments_only_multichain' for r in weak_rows),
        new_fragments_with_same_class_adduct_numeric_hits=sum(bool(r['matched_reference_ids']) for r in additions),
        rules_with_same_class_adduct_fragment_hits=sum(bool(r['same_class_adduct_fragment_candidate_top10_records']) for r in all_rules),
        scientific_limits=[
            'Paired selected regression set, partly used during development; not independent accuracy or FDR.',
            '34 primary class labels, not experimental validation of all 533 rules or all new fragments.',
            'Multiple spectra can represent the same compound at different collision energies/instruments.',
            'Historical subclass labels include approximate mappings; their counts are not isomer accuracy.',
            'All structural checks are necessary conditions; no exhaustive Cartesian enumeration or mechanism/selectivity proof.',
            '16 molecular-only paths and 7 fixed-only multichain paths remain evidence limits; candidates are retained.',
            'No retention-time, ion-mobility, decoy/FDR, sn-position or stereochemical validation.'])
    save('completion_summary', summary)
    installation.update(production_validation='complete', production_replayed_spectra=787,
        production_errors=0, production_stage_prediction_differences=0,
        matched_ion_display_order_differences=len(presentation_order_differences),
        completed_utc=summary['completed_utc'], report=str(F / 'report.html'))
    (F / 'installation_manifest.json').write_text(json.dumps(installation, ensure_ascii=False, indent=2))

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    fig, ax = plt.subplots(figsize=(11, 12))
    plotted = sorted(class_rows, key=lambda r: (-r['records'], r['class_key']))
    y = np.arange(len(plotted))
    ax.barh(y - .18, [100 * r['before_class_top1'] / r['records'] for r in plotted], .34, label='Before', color='#9ba9b7')
    ax.barh(y + .18, [100 * r['after_class_top1'] / r['records'] for r in plotted], .34, label='After', color='#167477')
    ax.set_yticks(y, [r['class_key'] + ' (n=' + str(r['records']) + ')' for r in plotted])
    ax.invert_yaxis(); ax.set_xlim(0, 105)
    ax.set_xlabel('Class Top-1 hit rate in the selected regression set (%)')
    ax.set_title('Actual LipidExplorer identification: paired measured MS2 spectra')
    ax.legend(loc='lower right'); ax.grid(axis='x', alpha=.18); ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(F / 'class_top1_comparison.svg')
    fig.savefig(F / 'class_top1_comparison.png', dpi=180)
    plt.close(fig)

    overall = summary['overall']
    metrics = [dict(metric=title, before=overall['before_' + key], after=overall['after_' + key], denominator=den)
               for title, key, den in [('类别 Top-1', 'class_top1', 787), ('类别 Top-10', 'class_top10', 787),
                                     ('类别与加合形式 Top-1', 'class_adduct_top1', 787),
                                     ('历史子类映射 Top-1（含近似标签）', 'historical_subclass_mapping_top1', 558),
                                     ('历史子类映射 Top-10（含近似标签）', 'historical_subclass_mapping_top10', 558)]]
    sections = [f'<h1>libraryadd.xml 全库修复与 MS2 验证</h1><p>正式库：<code>{ROOT / "libraryadd.xml"}</code><br>完成时间（UTC）：{summary["completed_utc"]}<br>SHA256：<code>{final_hash}</code></p>',
        f'<h2>已经完成的修改</h2><p>检查全部 533 条规则；修改 {len(repair["rules"])} 条规则，补入 {len(additions)} 条碎片定义，修正 39 处表达式、20 处碎片名称和 7 处分子离子加合适用范围。423 条不会被现有规则启用的模板保留到归档。当前库含 {summary["fragment_definitions"]:,} 条碎片定义。</p>',
        '<p>所有规则的 evidenceCondition 与前体 adductIonCondition 均与修改前相同。没有增加普通脂质诊断峰门控，没有通过限定真实类别或真实加合形式提高测试结果。</p>',
        '<ol><li>OxPC、EtherOxPC、ASM、SMoxid 的正离子磷酸胆碱头基修正为 C5H15NO4P+，m/z 184.073321；与中性 183.066 损失区分。</li><li>WE、糖脂、糖鞘脂、MLCL/DLCL 等的单电荷脂肪酸阴离子不再继承甲酸、乙酸或多电荷前体的加合公式；神经节苷脂的 R1/R2 碎片名称对应真实酰基位置。</li><li>补入 PG/LPG 的磷酸与甘油磷酸共享头基；DGTS/DGTA/LDGTS/LDGTA 的质子化头基；ASM/SMoxid 的钠加合头基路径；羟基 HexCer 的钠加合糖苷损失；SHexCer 的神经酰胺阴离子；NAGlySer/NAOrn 的酯脂肪酸损失；LipidA 的二价酯脂肪酸损失；CA 的第四次失水。来源和实际命中逐条列出。</li><li>LPEth/PEth/CPA 的完整 M+H 不再在缺少额外氢来源的 M+Na 分支生成；原有 +H 离子及所有前体加合候选保留。</li><li>真实项目的标量、批量缓存以及 DG/TG 评分分支统一排除完整分子离子的碎片贡献；原始峰与候选保留。评分等级和输出说明区分完整分子、头基、脂肪链证据，增加规则/碎片/原始峰索引。现有候选名称继续返回，但不据此宣称已确认脂肪链、sn 位点或异构体。</li></ol>',
        '<h2>正式 LipidExplorer 实谱验证</h2><p>调用本项目 <code>LipidExplorer.prediction.identify_record</code>，正式路径 XML，787 张真实数字 MS2（LIPID MAPS 467，MassBank 320），34 个主要类别标签；本次新下载并纳入 229 张。预设真实类别和加合形式均未输入鉴定器；前体/碎片 8 ppm，原始实测峰未修改，包含标记脂质，Top-N=10。</p>',
        table(metrics, [('metric', '指标'), ('before', '修复前命中'), ('after', '修复后命中'), ('denominator', '评估谱数')]),
        '<p>' + '；'.join(t['metric'] + ' Top-1 新增 ' + str(t['top1_gains']) + '，下降 ' + str(t['top1_losses']) for t in transitions) + '。历史子类下降记录详见完整变化清单；未按结果调整标签或添加门控。LM_580 与 LM_626 的历史子类标签含近似映射，移除前体贡献后，共享碎片候选排序改变。</p>',
        '<p>这是开发中使用过的参考谱回归集合，OxFA 占 474/787；结果衡量此次修复的前后变化，不代表实际复杂样本的总体准确率或 FDR。提升来自规则与项目评分共同修复。子类表的 558 条历史标签不是严格异构体真值。多个谱可以来自同一化合物的不同碰撞能量。</p>',
        '<p>普通脂质的首位排序仍有不足：' + '，'.join(r['class_key'] + ' ' + str(r['after_class_top1']) + '/' + str(r['records']) for r in class_rows if r['class_key'] in {'PI','PS','PG','PA'}) + '。本测试未输入前体电荷、保留时间或真实加合形式；不同电荷与结构候选共享脂肪酸、磷酸头基时，匹配到这些碎片不能确保类别首位排序正确。新增 PG 共享头基补齐了真实峰解释，类别 Top-1 指标在此集合保持不变。</p>',
        '<img class="chart" src="class_top1_comparison.svg" alt="每类脂质修复前后 Top1 对照">',
        '<details><summary>分数据批次结果</summary>' + table(cohorts, [('cohort', '数据批次'), ('records', '谱数'), ('before_class_top1', '前 Top-1'), ('after_class_top1', '后 Top-1'), ('before_class_top10', '前 Top-10'), ('after_class_top10', '后 Top-10')]) + '</details>',
        f'<h2>全库检查与证据边界</h2><p>1,557 个规则/加合形式组合，2,560 个合法代表，{independent["snapshot_target_count"]:,} 个理论靶峰；51,227 次合法单位置完整结构检查，48,522 个不同完整结构。没有发现 RDKit 结构拒绝、质量/元素重建失败、实际输出靶峰的元素超量、悬空引用、循环父子关系、不可满足门控、错误内禀电荷或不会触发的活动碎片。不是全部脂肪链组合的笛卡尔穷举。</p>',
        '<p>仍有 16 个加合路径只有完整分子离子，7 个多链路径只有固定碎片。这些属于结构证据不足，不能靠猜测碎片补齐。所有候选仍可返回，输出证据级别说明真实支持范围。56 个无产物引用的 IGNORE 修改项是静默元数据；保留以避免更改命名与兼容性。</p>',
        table(weak_rows, [('rule_number', '规则号'), ('class_key', '类别'), ('subclass_key', '子类'), ('adduct', '加合'), ('status', '目前能支持的结论')]),
        '<p>CerP 负离子主要提供磷酸头基证据，不能统一推出两条脂肪链。对稀有钠加合、氧化或酰化亚类，没有把其他加合形式的碎片或 MS3/UVPD 产物无条件复制为普通 MS2 规则。</p>',
        f'<h2>{len(additions)} 条新碎片：来源与实谱覆盖</h2><p>' + str(summary['new_fragments_with_same_class_adduct_numeric_hits']) + '/' + str(len(additions)) + ' 条新定义在本集合有同类、同加合候选的数字 MS2 直接命中。其余采用文献/开发者公式或守恒头基迁移支持，仍缺对应标准谱直接验证；不能写成全部新增碎片已实测验证。软件公式向保守头基或糖苷损失的迁移也不验证具体氧化位置、脂肪链或糖立体构型。</p>',
        table(additions, [('rule_number', '规则号'), ('class_key', '类别'), ('product_key', '碎片'), ('ion_filter', '加合'), ('charge', '电荷'), ('same_class_adduct_numeric_match_records', '对应实谱命中'), ('source', '公式/文献来源'), ('evidence_status', '证据状态')]),
        '<h2>533 条规则证据台账</h2><p>“同类同加合候选命中”表示该规则候选出现在对应参考谱 Top-10，并有匹配；不是该具体亚类、位置异构体或枚举脂肪链被独立确认。完整台账含原始参考谱 ID。</p><input id="filter" placeholder="搜索类别、子类或规则号" aria-label="筛选规则台账">',
        table(all_rules, [('rule_number', '规则号'), ('class_key', '类别'), ('subclass_key', '子类'), ('adducts', '加合形式'), ('product_count', '碎片数'), ('modified_in_this_round', '本轮修改'), ('source_class_adduct_records', '同类加合参考谱'), ('same_class_adduct_fragment_candidate_top10_records', '有碎片候选谱'), ('experimental_status', '实验证据状态')], True),
        '<h2>来源与可复查文件</h2><p>核对 <a href="https://github.com/systemsomicslab/MsdialWorkbench">MS-DIAL 开发者碎片生成源码</a>、<a href="https://github.com/GarrettLab-UF/LipidMatch">LipidMatch 开发者源码</a>、<a href="https://saezlab.github.io/lipyd/docs/_build/html/source/lipyd.html">lipyd 文档与源码</a>及 <a href="https://www.lipidmaps.org/resources/downloads/2007_methods_chapters.pdf">LIPID MAPS 实验方法</a>。结构报告层级参照 <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7707175/">LIPID MAPS MS 结构简写规范</a>。源码副本和 SHA256 已保存；没有声称验证了上游 Git 提交。</p>',
        '<ul>' + ''.join('<li><a href="' + name + '">' + label + '</a></li>' for name, label in [
            ('completion_summary.json', '结果汇总'), ('installation_manifest.json', '正式安装与备份清单'),
            ('repair_log.json', str(len(repair['changes'])) + ' 项修改及逐项依据'), ('added_fragment_evidence.csv', '新增碎片覆盖表'),
            ('all_rule_evidence.csv', '全 533 条规则证据台账'), ('remaining_evidence_limits.csv', '23 个证据有限的加合路径'),
            ('top1_changed_records.csv', '所有 Top-1 提升/下降记录'), ('benchmark_production/benchmark_summary.json', '正式项目完整实谱结果'),
            ('production_parity.json', '正式路径与修复稿结果一致性'), ('source_manifest.json', '原始来源与校验信息'),
            ('independent_audit/summary.json', '独立结构、元素和引用检查'), ('tests.log', '47 项回归检查'),
            ('runtime_changes.patch', '项目代码变更'), ('libraryadd.before.xml', '原始 XML 备份'),
            ('inactive_adduct_templates.xml', '423 条不活动模板归档'), ('reproduce.txt', '复现与回退方法')]) + '</ul>']
    document = '<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>脂质规则库修复报告</title><style>body{font:16px/1.7 system-ui,sans-serif;max-width:1280px;margin:32px auto;padding:0 20px;color:#24323d}h1,h2{color:#12676b}h2{margin-top:36px}table{border-collapse:collapse;width:100%;font-size:13px;display:block;overflow:auto;max-height:740px}th,td{border:1px solid #d6e0e5;padding:7px;vertical-align:top}th{background:#eef5f5;position:sticky;top:0}tbody tr:nth-child(even){background:#f8fafb}code{font-size:13px;overflow-wrap:anywhere}a{color:#116c9b;overflow-wrap:anywhere}.chart{max-width:760px;width:100%}input{padding:10px;margin:10px 0;width:320px;max-width:90%}summary{cursor:pointer;color:#12676b}</style><body>'
    document += ''.join(sections)
    document += '<script>document.getElementById("filter").addEventListener("input",function(){const q=this.value.toLowerCase();document.querySelectorAll(".filterable tbody tr").forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(q))});</script></body></html>'
    (F / 'report.html').write_text(document, encoding='utf-8')
    (F / 'reproduce.txt').write_text(
        '正式库与本报告对应的 SHA256：' + final_hash + '\n\n'
        '工作目录：/data1/xiahy/software\nPython：/data1/xiahy/anaconda3/envs/software/bin/python\n\n'
        '实谱鉴定复现（输出到新目录，不修改规则库）：\n'
        'python scripts/benchmark_library_repairs.py --dataset-folder LipidExplorer/docs/validation/library_completion_20261001 --include-labeled --library /data1/xiahy/software/libraryadd.xml --output /tmp/lipid_completion_replay --workers 4\n\n'
        '检查：\npython -m pytest tests/test_library_completion.py tests/test_library_round2_repairs.py tests/test_library_fragment_feasibility.py -q\n\n'
        '回退需同时恢复 XML 和五个项目模块。原始文件全部保存在本目录的 libraryadd.before.xml 与 baseline_engine/；五个变化模块及前后哈希列于 installation_manifest.json。先停止/重启加载旧库的鉴定进程，再恢复对应文件。不要只回退一份 XML 后混用新旧代码。\n'
        '已运行的长期进程需要重新加载规则库和项目模块才能使用新版本；命令行的新进程直接加载正式路径。\n', encoding='utf-8')
    print(json.dumps({k: v for k, v in summary.items() if k not in {'top1_transitions', 'scientific_limits'}}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
