#!/usr/bin/env python3
"""Consolidate the read-only 533-rule audit; do not certify physical completeness."""
import collections
import hashlib
import html
import json
import sys
from pathlib import Path
from datetime import datetime,timezone
from lxml import etree as E

ROOT=Path('/data1/xiahy/software')
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from whole_rule_audit_20261003 import materialize,formula,canonical
from audit_library_coverage import write_csv
from LipidExplorer.loader import load_database_condition

F=ROOT/'LipidExplorer/docs/validation/library_full_recheck_20261002'
A=ROOT/'LipidExplorer/docs/validation/library_whole_audit_20261003'
LIB=ROOT/'libraryadd.xml'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,v):
    (A/(name+'.json')).write_text(json.dumps(v,ensure_ascii=False,indent=2))
    if isinstance(v,list):write_csv(A/(name+'.csv'),v)

def main():
    digest=sha(LIB);db=load_database_condition(str(LIB));xr=E.parse(str(LIB)).getroot().findall('lipidIonCondition')
    current=read(A/'numeric_audit/inventory.json');old=read(F/'final_rule_ledger.json')
    paths=read(A/'numeric_audit/paths.json');numeric=read(A/'numeric_audit/issues.json')
    real=read(A/'real_rule_checks.json');gates=read(A/'gate_reachability.json')
    repeated=read(A/'repeated_measured_coverage_gaps.json');software=read(A/'external_software_gap_candidates.json')
    precursors=read(A/'independent_precursors.json');graphs=read(A/'official_graph_checks.json')
    ordinary=read(A/'ordinary_lyso_measured_head_gaps.json');labels=read(A/'diagnostic_label_mass_discrepancies.json')
    sources=[];findings=[]
    def add(fid,nn,kind,title,facts,judgement,next_step,files=None,urls=None,**extra):
        findings.append(dict(id=fid,rules=nn,kind=kind,title=title,facts=facts,
            judgement=judgement,recommended_action=next_step,evidence_files=files or [],primary_urls=urls or [],**extra))
    add('gate_441',[441],'confirmed_wiring_error','LTC4 规则中 LTD4/LTE4 成员的既有证据条件不可满足',
        ['本条成员含 LTC4(N3)、LTD4(N2)、LTE4(N1)及各自异构体。',
         '负离子 requiredAny 仅接受含N3的272/254离子；LTD4/LTE4的重元素不足，真实scorer不会生成这些target。',
         'LTE4正离子requiredAny接受N3的308或N2的179；N1的LTE4同样不可满足。',
         '全部可计算target均放入人工谱后，本条仍有6个负离子和3个正离子成员路径被实际evidence函数拒绝。',
         '10张LTD4/LTE4原始负离子标准谱被拒；盲测全部533规则，10张均未返回OxFA类别。'],
        '确定的规则成员/证据条件不一致。正确的LTC4氮数碎片修复仍应保留；此前修复未同步完成混合成员的证据适配。',
        '按已收录成员补齐LTD4/LTE4的同加合特征通路并修正已有条件的适用范围；不得以错误N1/N2的“谷胱甘肽272”伪碎片恢复通过。',
        ['gate_unreachable_members.json','real_rule_checks.json','real_blind/results/benchmark_rows.json'],
        ['https://www.lipidmaps.org/databases/lmsd/LMFA03020002','https://www.lipidmaps.org/databases/lmsd/LMFA03020006'])
    add('gate_440',[440],'confirmed_observed_rejection','TXB 对 2,3-Dinor-TXB2 的真实谱漏检',
        ['官方标准谱411前体误差约0.11ppm，命中M-H、M-H-2H2O、M-H-H2O-CO2、M-H-2H2O-CO2。',
         '既有条件仅接受M-H-H2O、M-H-CO2、diag_169_txb，故未通过。',
         '当前库和修复前库的盲测均未返回正确TXB成员；当前只返回零分的FA前体候选。'],
        '确定的当前方法/成员覆盖缺口；不等于只需放行任意一个共享中性丢失。',
        '补成员适用的同加合裂解证据，再修正既有条件的备选路径；用相邻TXB类和干扰谱复核特异性。',
        ['real_rule_checks.json','real_blind/results/predictions/WHOLE_LM_411_R440.json'],
        ['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03030003'])
    add('fragment_101',[101],'supported_missing_fragment','普通 LPE(-H) 缺少去酰烯酮通路的214.0486头部离子',
        ['规则101的当前target不含C5H13NO6P−，其独立理论m/z=214.04859772。',
         'MassBank原始LPE(18:1)谱METOX_N106126_9CB7有214.04870605峰，误差0.506ppm，相对基峰1.906%。',
         '冻结的官方LipidCreator也列出该头部式；游离甘油/磷酸/乙醇胺缩合后去质子能独立得到该式。',
         '真实全项目盲测仍将LPE放在候选第2位；缺该峰并不使这条规则完全失效。'],
        '有真实精确峰、独立元素账及文献通路支持的普通脂质碎片缺项。',
        '在当前monoacyl LPE的-H路径补214.0486去酰烯酮产物，保留已有196.0380酸丢失路径；无需增加普通脂质门控。',
        ['ordinary_lyso_measured_head_gaps.json','real_blind/results/predictions/MSBNK-Antwerp_Univ-METOX_N106126_9CB7.json'],
        ['https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-Antwerp_Univ-METOX_N106126_9CB7',
         'https://pmc.ncbi.nlm.nih.gov/articles/PMC2723218/','https://raw.githubusercontent.com/lifs-tools/lipidcreator/90c263cf/LipidCreator/data/ms2fragments.csv'])
    for n,name,masses in [(426,'17-F2t-dihomo-IsoP',[337.23843312,319.22786844,237.14961812]),
                          (492,'PGF2alpha-d4',[169.15359573,175.12777491,185.14851035])]:
        rr=[r for r in read(A/'priority_unassigned_peaks.json') if r['rule_number']==n and r['unique_chod_formula']
            and any(abs(r['possible_chod_formulas'][0]['theoretical_mz']-m)<1e-5 for m in masses)]
        ids=sorted({r['spectrum_id'] for r in rr})
        add(f'coverage_{n}',[n],'measured_fragment_coverage_gap',f'{name} 有重复实测而未覆盖的精确峰',
            [f'原始谱{ids}出现未命中的峰；代表理论m/z={masses}。',
             '当前真实scorer在8ppm下未给这些峰生成任何本条target。',
             '可在前体CHOD元素范围内推出唯一式，但未直接证明裂解连接或异构体特异性。'],
            '实测峰的覆盖缺口确定；精确元素式属于约束推断，不能把全部这些峰称为已验证诊断离子。',
            '优先核对这几条有重复数据的通路；为验证过的成员单独限定适用范围，并测试近邻异构体。',
            ['priority_unassigned_peaks.json','repeated_measured_coverage_gaps.json'],
            ['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03110347' if n==426 else
             'https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03010006'],observations=rr)
    scope={
        413:('NeuroP_10 收入 IsoF','17RS-10-epi-SC-D15-11-dihomo-IsoF 是具有含氧五元环的IsoF成员，非10-NeuroP；其元素式和已修153不因此自动错误。'),
        418:('PhytoP_B1 同时收入 A1','16-A1-PhytoP 与16-B1-PhytoP连接异构，不能将B1 key理解为所有成员的分类。'),
        421:('PhytoP 组混有 PhytoF','该组成员包括PhytoF；共享氧化脂肪酸通路不等于PhytoP类别证据。'),
        425:('IsoP_F3 组混有 PGF3alpha','酶促PGF3alpha与F3异前列腺素不应仅凭该亚类key等同。'),
        426:('IsoF_17_dihomo 实为 IsoP 成员','3个成员都命名为17-F2t-dihomo-IsoP及其异构体；分子图为碳五元环，非IsoF的含氧五元环。'),
        443:('hydroxy 组范围混杂','该组还含环氧、过氧及其他氧化物，不能把其亚类key作为额外羟基证据。'),
        464:('keto_PG_6 组混有 PhytoP','16-keto-16-B1-PhytoP不能由此归为6-keto-PGF成员。'),
        475:('Hp_5 同时收入15位成员','15-HpETE、15S-HpEPE均在该组；其结构位置与名称一致，但亚类key不能代表5位。'),
        492:('d_PG_F 同时收入PGD1-d4','PGD1-d4与PGF2alpha-d4元素式相同，环上羟基/羰基及双键不同；PGF诊断通路的跨成员范围未完整验证。'),
    }
    scope_details=[]
    for n,(title,fact) in scope.items():
        r=xr[n-1];bk=r.find('substituentCondition/substituentTarget').get('baseKey')
        sg=next(g for g in E.parse(str(LIB)).getroot().findall('substituentDefinition/substituentGroup') if g.get('sgKey')==bk)
        members=[dict(name=s.get('subKey'),smiles=s.findtext('leftStructure')) for s in sg.findall('substituent')]
        scope_details.append(dict(rule_number=n,subclass_key=r.get('subclassKey'),fact=fact,members=members))
        urls=old[n-1]['primary_urls']
        add(f'scope_{n}',[n],'confirmed_scope_label_mismatch',title,[fact,f'当前规则的实际成员数={len(members)}。'],
            '成员与分组标签的范围不一致；不直接推导为前体质量错误。若把legacy key作为化学定论，则会误报类别或位置。',
            '保留旧key兼容时，应修显示名/成员分类和固定碎片的成员适用范围；成员名应优先于混合分组名。',
            ['scope_member_inventory.json'],urls[:5])
    save('scope_member_inventory',scope_details)
    # Explicitly labelled named compounds missing isotope suffix in their name.
    isotope=[]
    for n in [490,491,503,504,513,514,517]:
        r=db.lipid_ion_conditions[n-1];prep=__import__('LipidExplorer.precursor_candidate',fromlist=['_get_rule_prep'])._get_rule_prep(db,r)
        for option in prep.options['R1']:
            c=materialize(db,n,'-H',{'R1':option.sub_key});d=formula(c.formula).get('D',0)
            if d and not re_label(option.sub_key):
                isotope.append(dict(rule_number=n,member=option.sub_key,D_count=d,formula=c.formula,
                    isotope_labels=dict(c.isotope_labels),mass_calculation_correct=True,
                    risk='Member name alone omits label; actual formula and API isotope fields do preserve D.'))
    save('isotope_member_name_omissions',isotope)
    add('isotope_names',[490,491,503,504,513,514,517],'confirmed_metadata_omission','7条氘标记规则的成员名未写dN',
        [f'当前实读：{[(x["rule_number"],x["member"],x["D_count"]) for x in isotope]}',
         '真实候选formula和API isotope_count/isotope_sites保留了标记，未发现因此算错前体质量。'],
        '成员名和导出文本易混淆内标/天然脂质；属于元数据问题，不能报成7条质量计算错误。',
        '成员显示名补dN并同步依赖此名的过滤条件及映射；保留兼容或建立别名。',['isotope_member_name_omissions.json'])
    for row in labels:
        n=row['rule_number']
        add(f'label_{n}',[n],'unresolved_fragment_assignment',f'{row["key"]} 与实际精确质量不符',
            [f'键中nominal={row["nominal_label"]}；实际表达式{row["formula"]}给出{row["theoretical_mz"]:.8f}。',
             '当前没有与该精确标记成员/加合物一致的可靠HR峰表来闭合该离子的标记留存和连接机理。'],
            '键名与m/z矛盾确定；究竟应改名、改式、移除或限制，该化学判断尚未证实。',
            '补同标记标准HR MS2；有原始峰前不要按整数键名反推公式或对所有碎片统一加dN。',
            ['diagnostic_label_mass_discrepancies.json'],old[n-1]['primary_urls'][:3])
    add('radical_FA',[1,2],'unresolved_fragment_mechanism','FA额外负离子R1-H2O缺自由基通路依据',
        ['两条表达式都是游离酸减H2O后形成负离子，较去质子酸再失水(R1-H3O)多一个H。',
         '两个不同质量都可由当前scorer计算；这证明公式含义不同，不证明额外自由基通路真实形成。'],
        '未获足够实验依据，暂列机理证据缺口；不能凭H数奇偶武断删掉。',
        '在同来源/同方法FA标准谱核对；缺证据时应明确该路径的预测性质。')
    weak=[x for x in numeric if x['kind']=='molecular_ions_only'];seen=set()
    for x in weak:
        tag=(x['rule_number'],x['adduct'])
        if tag in seen:continue
        seen.add(tag);n,ak=tag
        add(f'weak_{n}_{ak}',[n],'confirmed_precursor_only_path',f'{x["class_key"]}/{ak} 仅有前体相关离子目标',
            ['当前代表结构下，实际项目仅生成该加合前体或切换/脱加合离子，不包含额外结构裂解碎片。'],
            '该路径可用于前体候选，尚不具备本库定义的MS2结构确证；不等于该加合物物理上不碎裂。',
            '优先寻找完全一致类别/加合物的CID/HCD数据；不要把其他加合或EAD/EI产物直接迁移。',
            ['numeric_audit/paths.json'],old[n-1]['primary_urls'][:3],adduct=ak)
    fixed=[x for x in numeric if x['kind']=='fixed_fragments_only_multichain'];seen=set()
    for x in fixed:
        tag=(x['rule_number'],x['adduct'])
        if tag in seen:continue
        seen.add(tag);n,ak=tag
        add(f'fixed_{n}_{ak}',[n],'confirmed_chain_evidence_gap',f'{x["class_key"]}/{ak} 缺当前单链证据目标',
            ['本条多链脂质的非分子target均不依赖链；可能识别类别/总组成，不能因此声称所有链已确认。'],
            '证据粒度不足，不自动等于头部碎片不正确。'+('CerP负离子本来常以磷酸根为主，不能硬搬正离子LCB通路。' if n==72 else ''),
            '有同加合单链证据时再補；结果应按能支持的粒度解释。',['numeric_audit/paths.json'],old[n-1]['primary_urls'][:3],adduct=ak)
    add('gate_478',[478],'observed_method_limit','generic hydroperoxy未覆盖一张5-HpETE谱，但专项规则已识别',
        ['谱1828在478下无任何匹配，既有条件未通过。',
         '同一原始谱在475下命中3个专项离子，全项目将5-HpETE排在第1。'],
        '不能把generic规则没通过说成全库漏检。该例支持保留/完善成员特征通路。',
        '补通路时联合审查generic与专用规则的覆盖关系；无需通过放宽门控制造重复候选。',
        ['real_rule_checks.json','real_blind/results/predictions/WHOLE_LM_1828_R478.json'])
    save('findings',findings)
    # Full current per-rule ledger, with prior scientific notes explicitly tagged.
    rows=[]
    for n,r in enumerate(xr,1):
        related=[f for f in findings if n in f['rules']]
        row=dict(rule_number=n,xml_line=current[n-1]['xml_line'],class_key=r.get('classKey'),
            subclass_key=r.get('subclassKey'),subclass_name=r.get('subclassName'),library_sha256=digest,
            current_inventory=current[n-1],base_structure=r.findtext('baseStructure'),
            substituent_targets=[dict(t.attrib) for t in r.findall('substituentCondition/substituentTarget')],
            products=[dict(p.attrib,expression=(p.text or '').strip()) for p in r.findall('.//productIon')],
            evidence_conditions=[dict(t.attrib) for t in r.findall('evidenceCondition')],
            numeric_paths=[p for p in paths if p['rule_number']==n],
            independent_precursor_checks=[p for p in precursors if p['rule_number']==n],
            official_graph_comparisons=[p for p in graphs if p['rule_number']==n],
            real_standard_cases=[p for p in real if p['rule_number']==n],
            ordinary_real_head_gaps=[p for p in ordinary if p['rule_number']==n],
            existing_gate_reachability=[p for p in gates if p['rule_number']==n],
            findings=related,repeated_measured_coverage_gap_candidates=[p for p in repeated if p['rule_number']==n],
            external_software_gap_candidates=[p for p in software if p['rule_number']==n],
            prior_scientific_notes=dict(facts=old[n-1]['facts'],inferences=old[n-1]['inferences'],
                uncertainties=old[n-1]['uncertainties'],source_urls=old[n-1]['primary_urls'],
                origin='Previous 20261002 review, retained as context; not new experimental evidence'),
            review_status='confirmed_wiring_error' if n==441 else ('specific_issues_or_limits_found' if related else 'no_new_confirmed_error_in_checks'),
            physically_complete_proven=False,experimentally_accepted=False,
            limit='Fresh static/numeric/member checks plus available source comparisons; no exhaustive Cartesian or all-method experimental proof.')
        rows.append(row)
    assert len(rows)==533 and [r['rule_number'] for r in rows]==list(range(1,534))
    save('all_533_rule_ledger',rows)
    after=read(A/'real_blind/results/benchmark_rows.json');before={x['id']:x for x in read(A/'real_blind/baseline/benchmark_rows.json')}
    blind=[]
    dataset=read(A/'real_blind/dataset/experimental_dataset.json');data_by={x['id']:x for x in dataset}
    for x in after:
        pred=read(A/'real_blind/results/predictions'/f'{x["id"]}.json')
        expected=data_by[x['id']];n=expected['audit_rule_number'];member=expected['expected_member']['R1']
        candidates=pred['prediction'].get('results',[])
        exact=[p for p in candidates if p.get('details',{}).get('rule_local_index')==n-1 and member in p.get('class_keyID','')]
        blind.append(dict(id=x['id'],audit_rule_number=n,expected_member=member,
            class_rank=x['class_rank'],before_class_rank=before[x['id']]['class_rank'],
            subclass_rank=x['subclass_rank'],before_subclass_rank=before[x['id']]['subclass_rank'],
            exact_rule_member_rank=min((p['rank'] for p in exact),default=None),
            top_class=x['top_class'],top_score=x['top_score'],
            top_evidence_scope=candidates[0].get('details',{}).get('evidence_scope') if candidates else None,
            original_real_peaks=True,new_holdout=False))
    save('real_blind_findings',blind)
    summary=dict(created_utc=datetime.now(timezone.utc).isoformat(),library_sha256=digest,rules=533,
        product_definitions=sum(len(r.findall('.//productIon')) for r in xr),
        numeric_audit=read(A/'numeric_audit/summary.json'),structure_audit=read(A/'structure_audit/summary.json'),
        reference_and_ms2_checks=read(A/'review_summary.json'),
        findings=len(findings),findings_by_type=dict(collections.Counter(f['kind'] for f in findings)),
        explicit_finding_rules=sorted({n for f in findings for n in f['rules']}),
        blind_original_records=len(blind),LTD_LTE_blind_failed=10,LTC_controls_passed=2,
        science_complete_or_whole_experimental_acceptance=False,production_modified=False,
        warnings=['Software recipe differences and unexplained peaks are review candidates, not confirmed diagnostics.',
                  'Label name omissions do not imply incorrect D mass: runtime isotope fields retain the label.',
                  'Static checks cover all 533 rules; measured standards here cover 112 named rules plus 9 ordinary lyso records.',
                  'Original real standards are reused development data, not newly acquired holdout experiments.'])
    save('audit_summary',summary)
    # Source provenance: current hashes and exact reused data inputs.
    provenance=dict(library_sha256=digest,production_library_unchanged=sha(LIB)==digest,
        runtime_sha256={p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))},
        sources=[dict(path=str(p),sha256=sha(p)) for p in [
            ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json',
            F/'review_1_180/references/lipidcreator_ms2fragments.csv',
            F/'review_1_180/references/lipidcreator_headgroups.csv',
            A/'real_blind/dataset/experimental_dataset.json']],
        actual_engine_settings=read(A/'real_blind/results/benchmark_summary.json')['parameters'])
    prior=read(F/'acceptance_summary.json')['runtime_sha256']
    assert provenance['runtime_sha256']==prior,'Runtime unexpectedly changed'
    assert read(A/'real_blind/results/benchmark_summary.json')['dataset_sha256']==read(A/'real_blind/baseline/benchmark_summary.json')['dataset_sha256']
    # Prove every blind spectrum is unaltered original data.
    lm={s['id']:s for s in read(ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json')}
    ordinary_raw={s['id']:s for s in read(F/'holdout/experimental_dataset.json')}
    for s in dataset:
        if s['id'].startswith('WHOLE_LM_'):
            ident=int(s['id'].split('_')[2]);raw=lm[ident]
            expected=[dict(mz=float(p['mz']),intensity=float(p['intensity'])) for p in raw['spectra']]
            assert s['payload']['ms2']==expected and s['payload']['precursor_mz']==float(raw['mz'])
        else:assert s['payload']==ordinary_raw[s['id']]['payload']
    provenance['blind_original_peak_identity_verified']=True
    provenance['no_ranking_runtime_or_ordinary_gate_change']=True
    save('closing_provenance',provenance)
    md=['# 533条脂质规则库再审计（2026-10-03）','',
        '**结论：当前库可以运行，但仍有确定的成员证据条件错误、真实谱漏检及碎片覆盖缺项，不能按“533条全部完整、无问题”验收。**','',
        f'当前文件 `{LIB}`，SHA256 `{digest}`。本轮只审计，生产XML及16个运行模块字节未变。','',
        '## 本轮实际执行','',
        '- 全533条、10,769产品定义、1,557规则/加合路径重新扫描；2,560代表上下文生成33,613数值target。',
        '- 51,753个合法单取代基上下文重新用RDKit核对结构/原子式；无新增解析、元素账、名称化中性丢失或引用异常。非全部链的笛卡尔枚举。',
        '- 332条规则的2,036个独立组分式核对通过；427个缓存官方分子图重比。9个参考不一致保留为来源/标记差异，不能盲从数据库。',
        '- 184条有既有条件的规则，970上下文放入全部target人工谱；仅441的9条成员/加合路径永远不通过。这是程序条件测试，非实验谱。',
        '- 403张原始LIPIDMAPS谱形成418次已知成员比较，覆盖112条规则；另核对9张普通lyso谱。12次既有条件拒绝含441的10次、440的1次及478的1次。',
        '- 15张原始谱重新通过实际LipidExplorer全533库鉴定，不给已知class/adduct。441的10张LTD/LTE及440的1张仍漏；LTC两张成功；478失败谱由475正确候选补上；LPE出现在第2。',
        '- 修复前库同谱配对：10张LTD/LTE及TXB旧库同样漏；2张LTC从旧库未检出变成当前Top1。修氮式有效，但成员证据覆盖尚未补齐。','',
        '真实谱均为已有公开数据再利用，不能叫新holdout。所谓检查通过不等于每个碎片能实际形成，也不证明位置、立体、全部碰撞能或加合物。','',
        '## 具体问题与处置依据','',
        '| 编号 | 规则 | 判断 | 事实及建议 |','|---|---|---|---|']
    for f in findings:
        md.append(f'| {f["id"]} | {",".join(map(str,f["rules"]))} | {f["kind"]} | {f["title"]}。{f["judgement"]} |')
    md+=['','## 优先处理','',
        '1. 修441的已收录成员/已有条件不一致，并闭合LTD4、LTE4的同加合特征通路。',
        '2. 复核440的dinor成员路径；不要只凭共享水丢失扩大接受条件。',
        '3. 补101的普通LPE去酰烯酮214.0486；再核对426、492的重复HR缺峰与成员范围。',
        '4. 修混合分组显示和dN成员名称；497、506精确式待实证，不凭整数键名猜。',
        '5. 12个仅前体路径和5个无单链目标路径按其证据粒度使用，取得同加合数据后再补。','',
        '对未解释峰还整理了558个重复测得的元素式候选（83条规则），以及798个外部软件配方差异（包含不同代表链）。这些不是558/798条已确定缺失的诊断碎片：杂质、同位素、共分离、不同裂解方法、参考软件适用范围都需要排除。','',
        '## 全量记录与重现','',
        '- `report.html`：可搜索533条、每条现XML、当前加合target、问题、实谱及来源。',
        '- `all_533_rule_ledger.json/csv`：每条独立记录。',
        '- `findings.json/csv`、`audit_summary.json`：明确问题与范围。',
        '- `scripts/whole_rule_audit_20261003.py`：当前候选、外部参考、真实scorer、已有条件、人工可达性检查。',
        '- `closing_provenance.json`：正式库、运行文件、原始谱及前后配对哈希。','']
    (A/'README.md').write_text('\n'.join(md))
    payload=json.dumps(dict(summary=summary,findings=findings,rules=rows),ensure_ascii=False).replace('</','<\\/')
    doc='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>533条规则库再审计</title>
<style>body{font:15px/1.55 system-ui,sans-serif;margin:24px auto;max-width:1250px;padding:0 18px;color:#203044;background:#f8fafc}h1{font-size:28px}.warn{border-left:5px solid #c74736;background:#fff1ee;padding:14px}input,select{padding:10px;border:1px solid #aab8c7;border-radius:6px}input{width:55%}section,details{background:white;border:1px solid #d6dee7;border-radius:7px;padding:13px;margin:10px 0}summary{cursor:pointer;font-weight:600}pre{white-space:pre-wrap;word-break:break-word;font:13px/1.55 ui-monospace,monospace;max-height:620px;overflow:auto}table{border-collapse:collapse;width:100%}th,td{text-align:left;vertical-align:top;border-bottom:1px solid #ddd;padding:8px}td:first-child{white-space:nowrap}.tag{font-size:12px;color:#883522}a{color:#145ea4}.small{font-size:13px;color:#596676}</style>
<h1>533条脂质规则库再审计</h1><div class="warn"><b>可运行，仍未达到“533条全部完整、无问题”的验收结论。</b><br>确定问题与实测覆盖缺口分开记录。原始标准谱为已有数据再利用；人工target谱仅验证程序条件。</div>
<section id="overview"></section><p><a href="README.md">文字结论</a> · <a href="findings.csv">问题CSV</a> · <a href="all_533_rule_ledger.csv">533条CSV</a> · <a href="closing_provenance.json">来源与哈希</a></p>
<h2>具体问题</h2><div id="findings"></div><h2>逐条记录</h2><input id="q" placeholder="规则编号、类别、碎片名、成员名"><select id="mode"><option value="all">全部533条</option><option value="issues">有明确问题或限制</option><option value="real">有本轮真实谱记录</option></select><p id="count" class="small"></p><div id="rules"></div>
<script id="data" type="application/json">__DATA__</script><script>
const d=JSON.parse(document.getElementById('data').textContent);const $=id=>document.getElementById(id);const text=(tag,value)=>{let e=document.createElement(tag);e.textContent=value;return e;};
$('overview').append(text('p',`当前SHA256: ${d.summary.library_sha256}`),text('p','本轮：533条 / 10,769产品；51,753合法结构上下文；403张真实LIPIDMAPS谱、418个成员比较；15张实际全库盲测。仅441发现9个永久不满足既有条件的成员/加合路径。生产规则库和运行代码均未修改。'));
for(const f of d.findings){let e=document.createElement('details');e.append(text('summary',`${f.rules.join(',')} · ${f.title} [${f.kind}]`));e.append(text('p','判断：'+f.judgement));for(const s of f.facts)e.append(text('p','事实：'+s));e.append(text('p','建议：'+f.recommended_action));for(const url of f.primary_urls){let a=document.createElement('a');a.href=url;a.textContent=url;e.append(a,document.createElement('br'));}for(const file of f.evidence_files){let a=document.createElement('a');a.href=file;a.textContent=file;e.append(a,document.createElement('br'));}$('findings').append(e);}
const search=d.rules.map(r=>JSON.stringify(r).toLowerCase());function render(){const q=$('q').value.trim().toLowerCase();const mode=$('mode').value;const ids=d.rules.map((r,i)=>[r,i]).filter(([r,i])=>(!q||search[i].includes(q))&&(mode!=='issues'||r.findings.length)&&(mode!=='real'||r.real_standard_cases.length||r.ordinary_real_head_gaps.length));$('count').textContent=`显示 ${ids.length} / 533 条；“本次未发现新确定错误”不等于实验完整验收。`;$('rules').replaceChildren();for(const [r] of ids){let e=document.createElement('details');e.append(text('summary',`${r.rule_number} · ${r.class_key}/${r.subclass_key} · ${r.current_inventory.product_count}产品 · ${r.findings.length}项问题/限制`));let built=false;e.addEventListener('toggle',()=>{if(!e.open||built)return;built=true;e.append(text('p',`当前 XML 第${r.xml_line}行；状态：${r.review_status}`));e.append(text('p','本轮事实、规则产品与来源：'));e.append(text('pre',JSON.stringify(r,null,2)));});$('rules').append(e);}}$('q').addEventListener('input',render);$('mode').addEventListener('change',render);render();
</script></html>'''.replace('__DATA__',payload)
    (A/'report.html').write_text(doc)
    assert sha(LIB)==digest
    print(json.dumps(dict(rules=len(rows),findings=len(findings),finding_rules=len(summary['explicit_finding_rules']),
        types=summary['findings_by_type'],report=str(A/'report.html'),production_unchanged=True),ensure_ascii=False,indent=2))

def re_label(name):
    import re
    return bool(re.search(r'(?:-|_)d\d+|D\d+',name,re.I))

if __name__=='__main__':main()
