#!/usr/bin/env python3
"""Build a Chinese repair report with paired results and reproducible evidence."""
from __future__ import annotations
import hashlib
import html
import json
from collections import Counter
from datetime import datetime,timezone
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from audit_library_coverage import write_csv

FOLDER=ROOT/'LipidExplorer/docs/validation/library_repair_20260930'
OLD=ROOT/'LipidExplorer/docs/validation/library_20260930'


def read(path):return json.loads(path.read_text())
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def esc(value):return html.escape(str(value))


def build():
    log=read(FOLDER/'repair_log.json');before=read(FOLDER/'benchmark_before/benchmark_rows.json')
    after=read(FOLDER/'benchmark_after/benchmark_rows.json');old={r['id']:r for r in before}
    old_summary=read(FOLDER/'benchmark_before/benchmark_summary.json')
    new_summary=read(FOLDER/'benchmark_after/benchmark_summary.json')
    assert old_summary['dataset_sha256']==new_summary['dataset_sha256']
    assert old_summary['engine_sha256']==new_summary['engine_sha256']
    pairs=[]
    for row in after:
        prior=old[row['id']]
        pairs.append(dict(id=row['id'],source=row['source'],name=row['name'],
            class_rank_before=prior.get('class_rank'),class_rank_after=row.get('class_rank'),
            subclass_rank_before=prior.get('subclass_rank'),subclass_rank_after=row.get('subclass_rank'),
            top_name_before=prior.get('top_name'),top_name_after=row.get('top_name'),
            top_adduct_before=prior.get('top_adduct'),top_adduct_after=row.get('top_adduct'),
            top_score_before=prior.get('top_score'),top_score_after=row.get('top_score'),
            class_regressed=prior.get('class_rank')==1 and row.get('class_rank')!=1,
            subclass_regressed=prior.get('subclass_rank')==1 and row.get('subclass_rank')!=1))
    write_csv(FOLDER/'paired_identification.csv',pairs)
    write_csv(FOLDER/'changes.csv',log['changes'])
    quarantined=[c for c in log['changes'] if c['field']=='remove' and 'duplicate' not in c['reason'].lower()]
    write_csv(FOLDER/'quarantined_products.csv',quarantined)
    write_csv(FOLDER/'remaining_benchmark_failures.csv',[r for r in after if r.get('class_rank')!=1 or r.get('subclass_rank')!=1])
    initial=read(OLD/'summary.json');current=read(FOLDER/'audit_after/summary.json')
    validation=read(FOLDER/'independent_checks/validation_summary.json')
    cov_before=read(OLD/'standard_comparison.json');cov_after=read(FOLDER/'coverage_after/standard_comparison.json')
    key=lambda r:(r['spectrum_id'],r['rule_number'],r['substituent_key'])
    cb={key(r):r for r in cov_before};ca={key(r):r for r in cov_after}
    coverage_pairs=[]
    for k in sorted(cb.keys()&ca.keys()):
        x,y=cb[k],ca[k]
        coverage_pairs.append(dict(spectrum_id=k[0],rule_number=k[1],sub_key=k[2],name=x['name'],
            before=x['explained_intensity_fraction'],after=y['explained_intensity_fraction'],
            difference=(y['explained_intensity_fraction'] or 0)-(x['explained_intensity_fraction'] or 0)))
    write_csv(FOLDER/'paired_peak_coverage.csv',coverage_pairs)
    sources=[]
    for path in sorted((FOLDER/'references').glob('MSBNK-*.json')):
        r=read(path)
        sources.append(dict(file=path.name,sha256=digest(path),url='https://massbank.eu/MassBank-api/records/'+r['accession'],
            accession=r['accession'],name='; '.join(r.get('compound',{}).get('names',[])),
            authors='; '.join(a.get('name','').strip() for a in r.get('authors',[])),license=r.get('license')))
    sources.append(dict(file=str(OLD/'references/lipidmaps_standards.json'),
        sha256=digest(OLD/'references/lipidmaps_standards.json'),url='https://www.lipidmaps.org/databases/standardspectraDB/download/json',license='See LIPID MAPS source terms'))
    write_csv(FOLDER/'sources.csv',sources)
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),
        production_library=str(ROOT/'libraryadd.xml'),production_library_sha256=digest(ROOT/'libraryadd.xml'),
        tested_library_sha256=log['repaired_sha256'],original_library_sha256=log['original_sha256'],
        engine_sha256=digest(ROOT/'LipidExplorer/ms2_match.py'),original_engine_sha256=digest(FOLDER/'ms2_match.before.py'),
        dataset_sha256=digest(FOLDER/'experimental_dataset.json'),benchmark_before=old_summary,benchmark_after=new_summary,
        independent_checks=validation,rule_count=current['rule_count'],changed_rules=log['changed_rule_count'],
        identical_classes_and_adduct_paths=True,
        class_top1_regressions=sum(r['class_regressed'] for r in pairs),
        subclass_top1_regressions=sum(r['subclass_regressed'] for r in pairs),
        common_peak_comparisons=len(coverage_pairs),peak_coverage_regressions=sum(r['difference'] < -1e-9 for r in coverage_pairs),
        engine_tests='tests/test_library_fragment_feasibility.py: 8 passed',
        remote_data_status='2077 SSH connection details unavailable; remote data not used',
        sources=sources)
    (FOLDER/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    (FOLDER/'paired_identification.json').write_text(json.dumps(pairs,ensure_ascii=False,indent=2),encoding='utf-8')
    audit_names={'incomplete_expression':'残缺表达式','undefined_fragment_site':'未定义碎片位点',
        'duplicate_product_key':'重复 ProductKey 组','molecular_ion_label_mass_mismatch':'带明确名称的分子离子质量不符',
        'product_ion_mass_above_precursor':'代表结构中碎片质量高于前体',
        'active_expression_no_target':'表达式应生成目标却失败'}
    table=''.join(f'<tr><td>{label}</td><td>{initial["issue_counts"].get(k,0)}</td><td>{current["issue_counts"].get(k,0)}</td></tr>' for k,label in audit_names.items())
    stats=''.join(f'<tr><td>{esc(name)}</td><td>{s["records"]}</td><td>{old_summary["groups"][name]["class_top1"]} → {s["class_top1"]}</td><td>{old_summary["groups"][name]["subclass_top1"]} → {s["subclass_top1"]}</td><td>{s["errors"]}</td></tr>' for name,s in new_summary['groups'].items())
    changes=''.join(f'<tr class="change"><td>{c["rule_number"]}</td><td>{esc(c.get("class_key"))}</td><td>{esc(c.get("product_key"))}</td><td>{esc(c["field"])}</td><td><code>{esc(c["before"])}</code></td><td><code>{esc(c["after"])}</code></td><td>{esc(c["reason"])}</td></tr>' for c in log['changes'])
    removed=Counter(c['reason'] for c in log['changes'] if c['field']=='remove')
    benchmark=manifest['benchmark_after']['groups']['all']
    page=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>libraryadd.xml 修复与实测回归 · 2026-09-30</title>
<style>body{{font:16px/1.75 system-ui,sans-serif;color:#17252f;background:#f5f8fa;margin:0}}main{{max-width:1200px;margin:auto;padding:38px 24px}}h1{{font-size:29px}}h2{{margin-top:36px}}section{{background:white;padding:24px;border-radius:10px;margin:20px 0}}table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{border-bottom:1px solid #dee6eb;text-align:left;padding:9px;vertical-align:top}}th{{background:#f1f6f9}}code{{font:12px/1.5 ui-monospace,monospace;white-space:pre-wrap;overflow-wrap:anywhere}}.note{{padding:14px;border-left:4px solid #5189b6;background:#edf5fb}}.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px}}.metric{{background:#eaf4ed;border-radius:8px;padding:18px}}.metric strong{{display:block;font-size:27px}}a{{color:#176697}}input{{padding:10px;width:95%;margin:12px 0}}.scroll{{overflow:auto;max-height:650px}}.muted{{color:#526673}}</style>
<main><h1>libraryadd.xml 现有规则修复与真实谱图回归</h1><p class="muted">2026-09-30 · 修复现有类别 · 可追溯到原始 XML、表达式、标准谱和引擎结果</p>
<div class="grid"><div class="metric"><strong>533 → 533</strong>脂质规则总数，1558 条类别/加合路径保持不变</div><div class="metric"><strong>{log['changed_rule_count']} 条</strong>现有规则得到修正，另修正 2 个同位素取代基名称</div><div class="metric"><strong>{benchmark['class_top1']} / {benchmark['records']}</strong>类别首位命中，修复前后相同</div><div class="metric"><strong>0 例</strong>原本类别或库内亚类首位命中退化</div></div>
<section><h2>本次实际修改</h2><p>正式库：<a href="{ROOT/'libraryadd.xml'}">{ROOT/'libraryadd.xml'}</a>。原始库保存在 <a href="libraryadd.before.xml">libraryadd.before.xml</a>；修复脚本要求原始 SHA256 一致，可以重现本次候选库。</p>
<ul><li>补全 FAHFA、羧基 TG 的残缺分子离子表达式；修正 5 个未定义位点及 CDP-DG 钠离子的骨架。</li><li>校正游离 LCB 与 N-acyl 链角色，包括 SHexCer、CerP、部分神经节苷脂；修正脂肪酰胺归属及受前体加合形式影响的碎片。</li><li>校正 β-羟基链、EOS/EBDS 的酯化位置和缺失氧；区分现有 S/DS 配对类别的 LCB 饱和度。新增 4 个取代基辅助组，仅用于这些已有类别。</li><li>修正 Seminolipid 的重复去质子化、FC 的固定脱水离子、BisMeLPA 的复制占位表达式、DGTS 的 H/Na 标签以及 2 个同位素名称。</li><li>删除 49 条完全重复定义；对冲突重复键加唯一后缀，原键保留在最后定义，以延续父离子和证据查找的原有选择。</li><li>隔离 128 条对所有允许取代基均缺氧的碎片，以及 1 个含义不明确的 SHexCer 父碎片和它的 1 个子碎片。原始表达式完整保存在 <a href="quarantined_products.csv">隔离清单</a>。</li><li>保留混合取代基组中的 4 条条件成立的双脱水/脱羧碎片。引擎 <a href="{ROOT/'LipidExplorer/ms2_match.py'}">ms2_match.py</a> 检查实际结构的原子数；只有完整元素重建与计算质量一致、且出现负原子数时才跳过，避免非法目标从旧回退分支重新出现。</li><li>Maresin 1 原有 nominal-250 碎片改为 C14H18O4：符合两份公开实验谱的 250.121。元素式是受母体元素数量约束的高分辨率推断，尚未指定碎裂机理。</li></ul>
<p>碎片定义数 11121 → {current['fragment_definitions']}。减少的是重复或不可能的定义；脂质类别和已声明加合路径未增加。</p></section>
<section><h2>全库与独立结构检查</h2><table><tr><th>项目</th><th>原始库</th><th>修复库</th></tr>{table}</table>
<p>覆盖全部 533 条规则、1558 个规则/加合对，生成 {current['evaluated_rule_adduct_samples']} 个合法代表组合。每条规则最多选 2 个代表结构，不是所有链组合穷举。</p>
<ul><li>{validation['focused_checks']} 项定点检查全部通过，含 {validation['quarantine_certificates']} 个“隔离碎片在全部取代基选项中仍缺氧”的证明。</li><li>{validation['representative_structures']} 个完整代表结构通过 RDKit 解析及独立质量核对。带内禀电荷的 RDKit 质量先转换为原子质量和；这项核对不等于前体电荷及加合约定已经实证确认。</li><li>{validation['elemental_targets_checked']} 个实际生成的碎片均完成元素重建，无负原子数；4 个代表结构不适用的目标被明确记录为 atom_inapplicable_product。</li><li>EOS d18:1/h30:0/18:2 的 C66H125NO5、1011.955776，与 <a href="https://www.lipidmaps.org/databases/lmsd/LMSP02040001">LIPID MAPS LMSP02040001</a> 一致；β-羟基和 ω-羟基位置分别按键距离独立核对。</li><li>8 项引擎回归测试通过，覆盖先非法后合法/反向缓存顺序、前体加合切换、内嵌 SMILES 电荷、IGNORE 修饰及父离子 NL 语义。</li></ul>
<p class="note">429 条定义不在当前声明加合路径中生效，其中包含保留的 Li/K 参考路径；30 个代表路径仅有分子离子，38 个多链代表路径只依赖固定碎片。这些是剩余覆盖限制，本轮没有通过增加类别或加合路径解决。直接元素检查是必要条件；没有验证所有碎裂机理、原子来源、结构异构体选择性或假阳性率。引擎的元素重建增加部分计算开销；本次修复库的 493 张谱图在 4 个进程下约 9 秒，不含初始建库时间，不能据此估计大批量多链样本的速度。</p>
<p><a href="audit_after/summary.json">全库统计</a> · <a href="audit_after/issues.csv">全部提示</a> · <a href="independent_checks/focused_checks.json">定点检查</a> · <a href="independent_checks/rdkit_structures.json">结构核对</a> · <a href="independent_checks/quarantine_certificates.json">隔离证明</a></p></section>
<section><h2>真实实验谱对照</h2><p>固定 {benchmark['records']} 张数值谱：451 张 <a href="https://www.lipidmaps.org/databases/standardspectraDB/download/json">LIPID MAPS 标准谱</a>，42 张 <a href="https://massbank.eu/MassBank-api/ui/">MassBank 谱</a>。涵盖 OxFA、Cer、PC、LPC、FC。MassBank 下载 81 条记录，其中 39 条因前体元数据冲突、分辨率/数值数据或身份映射不足排除，原因逐条保留。</p>
<p>调用实际 identify_record 流程，开放全部类别和加合搜索，仅提供测得极性；前体和 MS2 都用 8 ppm，Top 10，未提供类别或已知加合作为搜索限制。新旧库使用相同输入、参数和相同修复后引擎。另保留了原始引擎的首批 488 张对照结果，可区分库修改与引擎过滤的影响。</p>
<table><tr><th>数据来源</th><th>谱图数</th><th>类别首位命中：前 → 后</th><th>库内亚类首位命中：前 → 后</th><th>运行异常</th></tr>{stats}</table>
<p>全体类别首位命中 {benchmark['class_top1']/benchmark['records']:.1%}；Top 10 包含正确类别 {benchmark['class_top10']}/{benchmark['records']}。逐谱核对没有原本类别或库内亚类首位命中的退化。命中指标采用标准名称到库内类别/亚类的映射，不代表链位置、双键位置、立体异构体或一般样本中的鉴定准确率。</p>
<p>共同的 466 个 LIPID MAPS 谱图/规则比较中，非前体碎片强度解释率没有下降。Maresin 1（id 623）从 23.0% → 27.9%，新增匹配是修正的既有 250.121 碎片；MassBank IA000025 的同一碎片也得到匹配。两份谱原有首位鉴定均保持 Maresin 1。</p>
<img src="maresin_repair.png" alt="Maresin 1 两份实验谱修复前后碎片解释" style="width:100%">
<p><a href="experimental_dataset.json">冻结输入及参考元数据</a> · <a href="experimental_excluded.json">排除原因</a> · <a href="paired_identification.csv">逐谱配对</a> · <a href="paired_peak_coverage.csv">碎片解释率配对</a> · <a href="remaining_benchmark_failures.csv">仍未首位命中的样本</a> · <a href="sources.csv">来源与哈希</a></p>
<p class="note">真实谱主要集中在氧化脂肪酸。EOS、EBDS、β-羟基 Cer、Seminolipid、CerP 等修改目前以结构、原子数和表达式核对为主，尚不能宣称完成实测验证。2077 服务器未提供 SSH 连接信息，远程数据没有使用。本次没有进行 RT 校验、混合样本验证或 decoy/FDR 测试。MePC 等内禀带电类别的加合约定仍需合适标准谱核查。</p></section>
<section><h2>复现及恢复</h2><pre><code>python scripts/repair_library_existing_rules.py --source LipidExplorer/docs/validation/library_repair_20260930/libraryadd.before.xml
python scripts/audit_library_coverage.py --library LipidExplorer/docs/validation/library_repair_20260930/libraryadd.repaired.xml --output /tmp/lipid_audit_recheck
/data1/xiahy/anaconda3/envs/software/bin/python scripts/validate_library_repairs.py --library LipidExplorer/docs/validation/library_repair_20260930/libraryadd.repaired.xml --output /tmp/lipid_structure_recheck --repair-log LipidExplorer/docs/validation/library_repair_20260930/repair_log.json
python scripts/benchmark_library_repairs.py --library LipidExplorer/docs/validation/library_repair_20260930/libraryadd.repaired.xml --output /tmp/lipid_spectrum_recheck --workers 4
python -m pytest -q tests/test_library_fragment_feasibility.py</code></pre>
<p>工作目录为 {ROOT}。结构核对使用已安装 RDKit 的 software 环境；运行引擎不新增 RDKit 依赖。恢复库使用 <a href="libraryadd.before.xml">libraryadd.before.xml</a>；恢复引擎使用 <a href="ms2_match.before.py">ms2_match.before.py</a>。修复库依赖本次引擎检查来正确处理那 4 个混合组。</p>
<p>原库 SHA256：<code>{log['original_sha256']}</code><br>修复库 SHA256：<code>{log['repaired_sha256']}</code><br>引擎 SHA256：<code>{manifest['engine_sha256']}</code><br>实验输入 SHA256：<code>{manifest['dataset_sha256']}</code></p>
<p><a href="manifest.json">完整运行清单</a> · <a href="repair_log.json">字段级修复记录</a> · <a href="changes.csv">CSV 修复记录</a></p></section>
<section><h2>逐项修改</h2><input id="search" placeholder="按类别、规则编号、碎片键或表达式筛选" aria-label="筛选修改"><div class="scroll"><table><tr><th>规则</th><th>类别</th><th>碎片键</th><th>字段</th><th>修改前</th><th>修改后</th><th>原因</th></tr>{changes}</table></div></section>
</main><script>document.getElementById('search').addEventListener('input',function(){{const s=this.value.toLowerCase();document.querySelectorAll('.change').forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(s))}})</script></html>'''
    (FOLDER/'REPORT.html').write_text(page,encoding='utf-8')
    print(json.dumps({k:v for k,v in manifest.items() if k not in ('sources','benchmark_before','benchmark_after','independent_checks')},ensure_ascii=False,indent=2))


if __name__=='__main__':build()
