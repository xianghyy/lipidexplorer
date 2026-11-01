"""Save a scoped scientific review and render numbers from immutable evidence."""
from __future__ import annotations
from .store import identifier, now, encode, atomic_json
from .semantics import validate_review, compare
import json

REPORT_VERSION='1.1'
PROFILE_REPORT_VERSION='2.0'
FOCUS_ROLES={'headgroup':'class','chains':'chain_composition','sn_position':'sn_position',
    'double_bond_position':'double_bond_position','double_bond_geometry':'double_bond_geometry'}
FOCUS_LABELS={'matched_fragments':'匹配证据','headgroup':'头基与类别','chains':'链组成','sn_position':'sn 位点',
    'sum_composition':'总组成','double_bond_position':'双键位置','double_bond_geometry':'双键构型',
    'candidate_comparison':'候选区别','mixed_spectrum':'混合谱检查','experimental_context':'实验适用性'}
FOCUS_TAGS={'headgroup':{'headgroup_related','headgroup_loss','phosphocholine_related','phosphate_related','glycan_related'},
    'chains':{'chain_related','chain_ion','chain_loss','fatty_acid_amide','monoacylglycerol','diacylglycerol','sphingoid_base'}}

ROLE_LABELS={'class':'类别','sum_composition':'总组成','chain_composition':'链组成',
    'sn_position':'sn 位点','double_bond_position':'双键位置','double_bond_geometry':'双键构型'}
TAG_LABELS={'headgroup_related':'头基相关','phosphocholine_related':'磷酸胆碱相关','chain_related':'链相关',
    'chain_ion':'链离子','chain_loss':'链丢失','neutral_loss':'中性丢失','precursor_related':'前体相关',
    'precursor_derivative':'前体衍生','fatty_acid_amide':'脂肪酰胺','ketene_loss':'ketene 型丢失',
    'monoacylglycerol':'单酰基甘油','diacylglycerol':'二酰基甘油','lysophospholipid':'溶血磷脂',
    'sphingoid_base':'长链碱基','sphingoid_dehydration':'长链碱基失水','glycan_related':'糖基相关',
    'glycan_loss':'糖基丢失','phosphate_related':'磷酸相关','sulfate_related':'硫酸相关',
    'adduct_related':'加合物相关','adduct_loss_related':'脱加合物相关','dehydration':'失水',
    'fixed_formula':'固定分子式','headgroup_loss':'头基丢失','rule_multistep':'规则多步碎裂',
    'isotope_label':'同位素标记','sterol_rule_context':'sterol 规则背景','prenol_rule_context':'prenol 规则背景',
    'derivatization_rule_context':'衍生化规则背景'}

def safe_text(value):
    return str(value).replace('\\','\\\\').replace('|','\\|').replace('<','&lt;').replace('>','&gt;').replace('\n',' ')

def question_focus(question):
    """Route familiar question terms; this heuristic grants no scientific support."""
    text=question.lower()
    keywords={'headgroup':('头基','类别','headgroup','class'),
        'sum_composition':('总组成','总碳','sum composition'),
        'chains':('链','chain','r1','r2'), 'sn_position':('sn','位点'),
        'double_bond_position':('双键位置','双键定位','double bond position'),
        'double_bond_geometry':('构型','顺反','geometry','cis','trans'),
        'candidate_comparison':('比较','区别','区分','为什么是','为何','compare','difference'),
        'mixed_spectrum':('混合谱','共洗脱','干扰','共同隔离','mixed','chimeric','coelut'),
        'experimental_context':('衍生化','甲基化','加合物','实验条件','derivat','adduct')}
    return [focus for focus,terms in keywords.items() if any(term in text for term in terms)] or ['matched_fragments']

def checked_support(package,candidates,assessments):
    """Recheck saved role references against identities, library and applicability."""
    claims=[]
    for c in candidates:
        for role,refs in assessments.get(c['candidate_id'],{}).get('reviewed_support',{}).items():
            if role not in ROLE_LABELS: continue
            for start in range(0,len(refs),100):
                claims.append({'candidate_id':c['candidate_id'],'role':role,'match_ids':refs[start:start+100]})
    result={c['candidate_id']:{} for c in candidates}
    for claim in validate_review(package,claims)['claims']:
        if claim['accepted']: result[claim['candidate_id']].setdefault(claim['role'],[]).extend(claim['match_ids'])
    return result

def focused_answers(package,candidates,focus,supports,comparison):
    matches={m['match_id']:m for m in package['matches']}
    annotations={a['annotation_id']:a for a in package['fragment_annotations']}
    answers=[]
    for topic in focus:
        if topic=='candidate_comparison':
            if not comparison:
                answers.append({'focus':topic,'text':'当前仅选择一个或没有候选，不能给出候选之间的区别。','candidate_id':None,'match_ids':[]})
            else:
                for c in comparison['candidates']:
                    answers.append({'focus':topic,'candidate_id':c['candidate_id'],
                        'text':f"在本次所选候选中，独有匹配观测峰 {c['unique_peak_count']} 个，部分共享峰 {c['partially_shared_peak_count']} 个。独有仅描述这次比较，不等于化学特异性或排除所有其他候选。",
                        'match_ids':[m['match_id'] for m in c['exclusive_matches'][:8]],
                        'counts':{'exclusive':c['unique_peak_count'],'partially_shared':c['partially_shared_peak_count']}})
            continue
        for c in candidates:
            cmatches=[m for m in package['matches'] if m['candidate_id']==c['candidate_id']]
            tagged=[m for m in cmatches if set(annotations.get(m.get('annotation_id'),{}).get('proposed_tags',[])) & FOCUS_TAGS.get(topic,set())]
            role=FOCUS_ROLES.get(topic)
            refs=supports[c['candidate_id']].get(role,[]) if role else []
            observed={m['peak_id'] for m in cmatches if m.get('peak_id')}
            tagged_peaks={m['peak_id'] for m in tagged if m.get('peak_id')}
            supported_peaks={matches[ref]['peak_id'] for ref in refs if matches[ref].get('peak_id')}
            if topic=='matched_fragments':
                text=f"保存了 {len(cmatches)} 条理论匹配关系，对应 {len(observed)} 个去重观测峰。同峰的不同规则别名不算多份独立证据。"
            else:
                text=(f"匹配到 {len(tagged_peaks)} 个带{FOCUS_LABELS[topic]}相关提议标签的去重观测峰。" if topic in FOCUS_TAGS else '')
                text+=f"具有适用的已审核{ROLE_LABELS[role]}局部角色的观测峰：{len(supported_peaks)} 个。"
                text+=('这些局部角色尚不能证明具体结构值、完整证据组合或唯一结构。' if refs else f"当前保存证据尚不能确认{ROLE_LABELS[role]}；缺少审核支持不等于该结构不存在。")
                if topic=='sn_position': text+='R1/R2 是计算变量，不能据名称指定 sn 位点。'
            answers.append({'focus':topic,'candidate_id':c['candidate_id'],'text':text,
                'match_ids':list(dict.fromkeys(refs or [m['match_id'] for m in tagged or cmatches]))[:8],
                'counts':{'matched_relations':len(cmatches),'observed_peaks':len(observed),
                    'proposed_tag_peaks':len(tagged_peaks),'reviewed_role_peaks':len(supported_peaks)},
                'validation_scope':'local_reviewed_role'})
    return answers

def render_review(service, request):
    from .contracts import ReviewRequest
    requested=ReviewRequest.model_validate(request)
    if callable(getattr(service,'get_evidence_profile',None)):
        return render_evidence_review(service,requested)
    package=service.package(requested.result_id, requested.project_id)
    f=next((f for f in package['features'] if f['feature_id']==requested.feature_id),None)
    if f is None: raise ValueError('review feature does not belong to result')
    sid=requested.spectrum_id or f.get('primary_spectrum_id')
    if sid and sid not in f['spectrum_ids']: raise ValueError('review spectrum belongs to another feature')
    spectrum=next((s for s in package['spectra'] if s['spectrum_id']==sid),{})
    ids=requested.candidate_ids or spectrum.get('candidate_ids',[])[:2]
    by_id={c['candidate_id']:c for c in package['candidates']}
    if any(cid not in by_id for cid in ids): raise ValueError('unknown review candidate')
    candidates=[by_id[cid] for cid in ids]
    if any(c['spectrum_id']!=sid for c in candidates): raise ValueError('review candidates must belong to the selected spectrum')
    selected={c['candidate_id'] for c in candidates}
    if any(c.get('candidate_id') not in selected for c in requested.claims): raise ValueError('claim is outside the review selection')
    audit=validate_review(package,requested.claims)
    comparison=compare(package,ids) if len(ids)>1 else None
    annotations={a['annotation_id']:a for a in package['fragment_annotations']}
    assessments={a['candidate_id']:a for a in package['assessments']}
    matches={m['match_id']:m for m in package['matches']}
    supports=checked_support(package,candidates,assessments)
    focus=requested.focus or question_focus(requested.question)
    answers=focused_answers(package,candidates,focus,supports,comparison)
    lines=['## 脂质候选证据复核','',safe_text(requested.question),'']
    lines.extend(['### 针对问题的回答',''])
    for answer in answers:
        candidate=by_id.get(answer.get('candidate_id'),{})
        prefix=safe_text(candidate['name'])+'：' if candidate else ''
        lines.extend([f"**{FOCUS_LABELS[answer['focus']]}** · {prefix}{answer['text']}",''])
    if not candidates: lines.extend(['所选对象没有候选，当前不能给出候选层面的结构复核。',''])
    provided=spectrum.get('input_provided',{})
    lines.extend([f"前体 m/z：{f['precursor_mz']:.6f}。极性：{'已提供' if provided.get('polarity') else '未提供'}；加合物：{'已提供' if provided.get('adduct') else '未提供'}。",''])
    if candidates:
        lines.extend(['| 候选 | 引擎分数 | 去重匹配观测峰 |','| --- | ---: | ---: |'])
        for c in candidates:
            a=assessments[c['candidate_id']]
            lines.append(f"| {safe_text(c['name'])} {safe_text(c.get('adduct') or '')} | {c['score']:.5f} | {a['unique_observed_peak_count']} |")
        lines.extend(['','这些名称保留引擎候选的结构枚举；分数用于排序。',''])
        for c in candidates:
            a=assessments[c['candidate_id']]
            lines.append('### '+safe_text(c['name']))
            lines.append('')
            # Multiple aliases of one observation are counted once within each group.
            groups=[]
            for tag,refs in a['fragment_groups'].items():
                peaks={matches[r].get('peak_id') for r in refs if matches[r].get('peak_id')}
                if peaks: groups.append(f"{TAG_LABELS.get(tag,tag)} {len(peaks)} 个观测峰")
            lines.append('匹配类型：'+'；'.join(groups) if groups else '当前记录没有可分类的碎片语义。')
            lines.append('')
            selected_matches=[m for m in package['matches'] if m['candidate_id']==c['candidate_id']]
            observed={}
            preferred_tags=set().union(*(FOCUS_TAGS.get(topic,set()) for topic in focus))
            for m in sorted(selected_matches,key=lambda value:(not bool(set(annotations.get(value.get('annotation_id'),{}).get('proposed_tags',[])) & preferred_tags),-value.get('intensity',0))):
                observed.setdefault(m.get('peak_id') or m['match_id'],[]).append(m)
            if observed:
                lines.extend(['| 观测 m/z | 规则碎片匹配 | 类型标签 |','| ---: | --- | --- |'])
                for aliases in list(observed.values())[:8]:
                    tags={tag for m in aliases for tag in annotations.get(m.get('annotation_id'),{}).get('proposed_tags',[])}
                    keys=sorted({m.get('product_key','') for m in aliases})
                    labels='; '.join(key[:200] for key in keys[:4])+(f'；另有 {len(keys)-4} 个规则别名' if len(keys)>4 else '')
                    lines.append(f"| {aliases[0]['observed_mz']:.5f} | {safe_text(labels)} | {safe_text('、'.join(TAG_LABELS.get(t,t) for t in sorted(tags)))} |")
                lines.extend(['','类型标签描述规则表达式；当前展示至多 8 个观测峰，每峰至多 4 个规则别名、每个至多 200 字符，完整匹配保存在结果中。',''])
            supported=[ROLE_LABELS[r] for r in ROLE_LABELS if supports[c['candidate_id']].get(r)]
            unconfirmed=[ROLE_LABELS[r] for r in ROLE_LABELS if not supports[c['candidate_id']].get(r)]
            if supported: lines.extend(['已审核的局部证据支持：'+'、'.join(supported)+'。',''])
            if unconfirmed: lines.extend(['尚未确认：'+'、'.join(unconfirmed)+'。',''])
        if comparison:
            lines.extend(['### 候选比较','',f"这些候选共有 {len(comparison['shared_peak_ids'])} 个匹配观测峰。",''])
            for c in comparison['candidates']:
                distinct=c['exclusive_matches']
                example='；'.join(f"m/z {m['observed_mz']:.5f} → {safe_text(m.get('product_key',''))}" for m in distinct[:6])
                lines.extend([f"{safe_text(c['name'])} 独有匹配观测峰：{c['unique_peak_count']} 个；部分共享峰：{c['partially_shared_peak_count']} 个。"+(f' 例如 {example}。' if example else ''),''])
            lines.extend(['区别匹配描述当前谱图上的匹配关系；其结构意义取决于审核角色和方法适用性。',''])
    else: lines.extend(['当前对象没有可复核的候选。无候选与无 MS2 分别保留在结果状态中。',''])
    rejected=sum(not c['accepted'] for c in audit['claims'])
    if rejected: lines.extend([f'{rejected} 条请求的结构结论未通过当前证据检查，未写入支持结论。',''])
    quant=[q for q in package['quantification'] if q['feature_id']==f['feature_id']]
    if quant:
        from collections import Counter
        states=Counter(q['status'] for q in quant)
        lines.extend(['### 样本定量来源','',f"检测 {states['detected']}；补峰 {states['gap_filled']}；缺失 {states['missing']}。鉴定使用所选代表谱，不能视为每个样本分别获得 MS2 证据。",''])
    if requested.query_ids:
        lines.extend(['### 项目查询',''])
    query_summaries=[]
    if requested.query_ids:
        for query_id in requested.query_ids:
            with service.store.connection() as db: saved=db.execute('SELECT request FROM queries WHERE id=?',(query_id,)).fetchone()
            query=json.loads(saved[0]);query.update(limit=1,offset=0)
            result=service.query_results(query)
            query_summaries.append({'query_id':query_id,'verification_query_id':result['query_id'],'total':result['total'],
                'scope':{k:query.get(k) for k in ('project_id','result_id','job_id','candidate_scope','evidence_scope')}})
            lines.extend([f"查询 {query_id}：符合条件的特征 {result['total']} 个。",''])
        lines.extend(['计数在保存本次复核时按原条件重新查询；统计范围保留在报告记录中。',''])
    artifacts=[]
    if requested.artifact_ids:
        lines.extend(['### 图件与导出',''])
        for aid in requested.artifact_ids:
            with service.store.connection() as db: artifact=db.execute('SELECT media_type,data FROM artifacts WHERE id=?',(aid,)).fetchone()
            metadata=json.loads(artifact['data'])
            artifacts.append({'asset_id':aid,'media_type':artifact['media_type'],'metadata':metadata})
            lines.extend([f"[查看图件或导出文件](/lipidexplorer/assets/{aid})",''])
    review_id=identifier('review'); markdown='\n'.join(lines)
    report={'review_id':review_id,'created_at':now(),'result_id':requested.result_id,'project_id':requested.project_id,
        'feature_id':f['feature_id'],'spectrum_id':sid,'candidate_ids':ids,'question':requested.question,
        'query_ids':requested.query_ids,'artifact_ids':requested.artifact_ids,'claim_checks':audit,'comparison':comparison,
        'focus':focus,'focus_source':'explicit' if requested.focus else 'question_keywords',
        'focus_answers':answers,'queries':query_summaries,'artifacts':artifacts,
        'markdown':markdown,'assessment_version':audit['version'],'report_version':REPORT_VERSION,'library':package['library'],
        'scope':{'project_id':requested.project_id,'result_id':requested.result_id,'feature_id':f['feature_id'],
            'spectrum_id':sid,'collision_energy':spectrum.get('collision_energy'),'candidate_ids':ids,
            'library_sha256':package.get('library',{}).get('sha256')},
        'model_metadata':requested.model_metadata,'source':'program_rendered_evidence'}
    path=service.store.root/'reviews'/(review_id+'.json');atomic_json(path,report)
    with service.store.connection() as db:
        db.execute('INSERT INTO reviews VALUES(?,?,?,?,?,?)',(review_id,requested.project_id,requested.result_id,f['feature_id'],str(path),now()))
        aid=identifier('asset');db.execute('INSERT INTO artifacts VALUES(?,?,?,?,?)',(aid,None,str(path),'application/json',encode({'review_id':review_id,'project_id':requested.project_id})))
    return {'review_id':review_id,'markdown':markdown,'asset_id':aid,'claim_checks':audit,'assessment_version':audit['version'],'report_version':REPORT_VERSION}


SUPPORT_LABELS={'supported':'当前规则证据支持','partial':'当前仅有部分支持','partially_supported':'当前仅有部分支持',
    'inferred':'由记录的组成关系推导','unresolved':'尚不能确认','unsupported':'尚不能确认',
    'not_applicable':'实验条件不适用','unknown':'适用信息不足','hypothesis':'候选解释，尚未确认',
    'conditional':'依赖尚未核实的实验条件','ambiguous':'当前证据无法区分',
    'rule_consistent':'匹配与候选规则一致，类别选择性尚未建立','precursor_consistent':'前体质量与候选总组成相符'}
ORIGIN_LABELS={'direct':'直接匹配','direct_observation':'直接匹配','inferred':'组成推导','derived':'组成推导',
    'precursor_transition_inference':'由前体到产物的质量关系推导','composition_balance_inference':'由总组成和另一条链推导',
    'shared_observation_and_composition_inference':'共享观测结合组成关系推导','candidate_enumeration_only':'仅候选枚举，未获具体链证据'}
FRAGMENT_LABELS={**TAG_LABELS,'headgroup_ion':'头基离子','neutral_loss':'中性损失','chain_loss':'链丢失',
    'chain_ion':'链离子','backbone':'骨架相关','sphingoid_base':'长链碱基','unknown':'规则含义待解释'}


def display_value(value):
    if value is None or value=='' or value==[]: return '未确定'
    if isinstance(value,dict) and 'carbon' in value and 'double_bonds' in value:
        return f"{value['carbon']}:{value['double_bonds']}"
    if isinstance(value,list) and all(isinstance(item,str) for item in value): return ' / '.join(value)
    return value if isinstance(value,str) else json.dumps(value,ensure_ascii=False,separators=(',',':'))


def number(value,decimals=5):
    from math import isfinite
    return f'{value:.{decimals}f}' if isinstance(value,(int,float)) and not isinstance(value,bool) and isfinite(value) else '未记录'


def scientific_sentence(candidate,role):
    support=candidate.get('structure_support',{}).get(role,{})
    status=support.get('status','unresolved')
    label=SUPPORT_LABELS.get(status,'程序未作该层级确认')
    value=display_value(support.get('value'))
    if status in ('unresolved','unsupported'):
        text=f"当前保存证据尚不能确认{ROLE_LABELS[role]}。"
    else: text=f"{ROLE_LABELS[role]}：{label}；记录值为 {value}。"
    if role=='sn_position': text+='R1/R2 是计算变量，表示规则计算位置；不能据变量名指定 sn 位点。'
    reason=support.get('reason') or support.get('explanation')
    if isinstance(reason,str) and reason: text+=' '+reason
    return text


def ion_form_explanations(candidates):
    """Group program-provided ion meanings without promoting them to input facts."""
    groups={}
    for candidate in candidates:
        ion=candidate.get('ion_form') or {}
        display=ion.get('display');meaning=ion.get('meaning')
        if not display or not isinstance(meaning,str) or not meaning: continue
        raw=ion.get('candidate_value') or candidate.get('adduct')
        key=(raw,display,meaning)
        entry=groups.setdefault(key,{'candidate_value':raw,'display':display,'meaning':meaning,
            'candidate_ids':[],'candidate_names':[]})
        entry['candidate_ids'].append(candidate['candidate_id'])
        entry['candidate_names'].append(candidate['name'])
    for entry in groups.values():
        notation=(f"{entry['candidate_value']} 表示 {entry['display']}" if entry['candidate_value']!=entry['display']
            else str(entry['display']))
        charge='，即内禀单正电分子离子' if entry['candidate_value']=='+M' and entry['display']=='[M]+' else ''
        entry['text']=notation+charge+'：'+entry['meaning']+'。'
    return list(groups.values())


def acquisition_sentences(mixed,spectrum):
    """Render verified raw metadata and the processed CE as separate records."""
    from math import isfinite
    def finite(value):
        return isinstance(value,(int,float)) and not isinstance(value,bool) and isfinite(value)
    context=mixed.get('acquisition_context') or {}
    sentences=[]
    if context.get('status')=='available' and context.get('source_sha256_verified') is True:
        energies=[]
        for record in context.get('collision_energy_records',[]):
            if not finite(record.get('value')): continue
            name=record.get('name') or {'MS:1000045':'碰撞能量','MS:1000138':'归一化碰撞能量'}.get(record.get('accession'),'能量参数')
            unit=record.get('unit')
            unit_label='eV（UO:0000266）' if unit=='UO:0000266' else str(unit or '单位未记录')
            energies.append(f"{name} {number(record['value'],3)} {unit_label}")
        sentences.append('已校验原始 mzML 的能量记录：'+'；'.join(energies)+'。' if energies
            else '已核实原始 mzML；所选谱没有可用的采集能量值。')
        window=context.get('isolation_window') or {}
        target,lower,upper=(window.get(key) for key in ('target_mz','lower_offset','upper_offset'))
        if all(finite(value) for value in (target,lower,upper)) and target>0 and lower>=0 and upper>=0 and lower+upper>0:
            sentences.append(f"原始隔离窗口 m/z {number(target-lower)}–{number(target+upper)}"
                f"（目标 {number(target)}；下偏移 {number(lower)}；上偏移 {number(upper)}）。")
        else: sentences.append('原始 mzML 未提供完整的隔离窗口边界。')
    else: sentences.append('原始 mzML 的采集能量与隔离窗口尚未核实。')
    processed=context.get('processed_collision_energy')
    if not finite(processed): processed=spectrum.get('collision_energy')
    if finite(processed):
        sentences.append(f"已处理谱记录的 CE：{number(processed,3)}（单位未记录）。该处理值与原始采集能量分别保留。")
    return sentences


def render_evidence_review(service,requested):
    """Render a v2 report from full program evidence, never model prose facts."""
    from .claim_validation import validate_structure_claims
    package=service.feature_package(requested.result_id,requested.feature_id,requested.project_id)
    feature=next((f for f in package['features'] if f['feature_id']==requested.feature_id),None)
    if feature is None: raise ValueError('review feature does not belong to result')
    sid=requested.spectrum_id or feature.get('primary_spectrum_id')
    spectrum=next((s for s in package['spectra'] if s['spectrum_id']==sid),None)
    if spectrum is None and sid is None and not feature.get('spectrum_ids'):
        spectrum={'spectrum_id':None,'feature_id':feature['feature_id'],'candidate_ids':[],'input_provided':{}}
    if spectrum is None or spectrum.get('feature_id')!=feature['feature_id']: raise ValueError('review spectrum belongs to another feature')
    ids=requested.candidate_ids or spectrum.get('candidate_ids',[])[:2]
    selected=set(ids)
    by_id={c['candidate_id']:c for c in package['candidates']}
    if any(cid not in by_id or by_id[cid]['spectrum_id']!=sid for cid in ids): raise ValueError('review candidates must belong to the selected spectrum')
    if any(claim.get('candidate_id') not in selected for claim in requested.claims+requested.structure_claims): raise ValueError('claim is outside the review selection')
    context=requested.experimental_context.model_dump() if requested.experimental_context else None
    params={'project_id':requested.project_id,'result_id':requested.result_id,'feature_id':requested.feature_id,
        'spectrum_id':sid,'candidate_ids':ids}
    if context is not None: params['experimental_context']=context
    profile=service.get_evidence_profile(**params) if ids else {'version':'1.0','scope':{
        'project_id':requested.project_id,'result_id':requested.result_id,'feature_id':requested.feature_id,
        'spectrum_id':sid,'library_sha256':package.get('library',{}).get('sha256')},'candidates':[],'evidence_rows':[]}
    scope=profile.get('scope',{})
    for key,value in (("project_id",requested.project_id),("result_id",requested.result_id),("feature_id",requested.feature_id),("spectrum_id",sid)):
        if scope.get(key)!=value: raise ValueError('evidence profile does not belong to review selection')
    candidates=profile.get('candidates',[])
    from ..methods.glycerophospholipids.pc.diacyl_ms2.review import evaluate_pc_review
    pc_baseline = evaluate_pc_review(profile) if not candidates or any(c.get('class_key') == 'PC' for c in candidates) else None
    from ..methods.glycerophospholipids.pe.diacyl_ms2.review import evaluate_pe_review
    pe_baseline = evaluate_pe_review(profile) if any(c.get('class_key') == 'PE' for c in candidates) else None
    from ..methods.glycerophospholipids.ps.diacyl_ms2.review import evaluate_ps_review
    ps_baseline = evaluate_ps_review(profile) if any(c.get('class_key') == 'PS' for c in candidates) else None
    from ..methods.glycerophospholipids.pi.diacyl_ms2.review import evaluate_pi_review
    pi_baseline = evaluate_pi_review(profile) if any(c.get('class_key') == 'PI' for c in candidates) else None
    from ..methods.glycerophospholipids.pg.diacyl_ms2.review import evaluate_pg_review
    pg_baseline = evaluate_pg_review(profile) if any(c.get('class_key') == 'PG' for c in candidates) else None
    from ..methods.glycerophospholipids.pa.diacyl_ms2.review import evaluate_pa_review
    pa_baseline = evaluate_pa_review(profile) if any(c.get('class_key') == 'PA' for c in candidates) else None
    from ..methods.glycerolipids.tg.triacyl_ms2.review import evaluate_tg_review
    tg_baseline = evaluate_tg_review(profile) if any(c.get('class_key') == 'TG' for c in candidates) else None
    from ..methods.glycerolipids.dg.diacyl_ms2.review import evaluate_dg_review
    dg_baseline = evaluate_dg_review(profile) if any(c.get('class_key') == 'DG' for c in candidates) else None
    from ..methods.glycerolipids.mg.monoacyl_ms2.review import evaluate_mg_review
    mg_baseline = evaluate_mg_review(profile) if any(c.get('class_key') == 'MG' for c in candidates) else None
    from ..methods.glycerolipids.mgdg.diacyl_ms2.review import evaluate_mgdg_review
    mgdg_baseline = evaluate_mgdg_review(profile) if any(c.get('class_key') == 'MGDG' for c in candidates) else None
    from ..methods.glycerolipids.mgdg.ether_ms2.review import evaluate_mgdg_ether_review
    mgdg_ether_baseline = evaluate_mgdg_ether_review(profile) if any(
        c.get('class_key') == 'MGDG' and (c.get('subclass_key') in ('EtherMGDG', 'alkyl-acyl', 'alkenyl-acyl', 'ether')
                                            or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or '')
                                            or 'ether' in str(c.get('name') or '').lower())
        for c in candidates
    ) or any(c.get('class_key') == 'MGDG' for c in candidates) else None
    from ..methods.glycerolipids.dgdg.diacyl_ms2.review import evaluate_dgdg_review
    dgdg_baseline = evaluate_dgdg_review(profile) if any(c.get('class_key') == 'DGDG' for c in candidates) else None
    from ..methods.glycerolipids.dgdg.ether_ms2.review import evaluate_dgdg_ether_review
    dgdg_ether_baseline = evaluate_dgdg_ether_review(profile) if any(
        c.get('class_key') == 'DGDG' and (c.get('subclass_key') in ('EtherDGDG', 'alkyl-acyl', 'alkenyl-acyl', 'ether')
                                           or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or '')
                                           or 'ether' in str(c.get('name') or '').lower())
        for c in candidates
    ) or any(c.get('class_key') == 'DGDG' for c in candidates) else None
    from ..methods.glycerolipids.sqdg.diacyl_ms2.review import evaluate_sqdg_review
    sqdg_baseline = evaluate_sqdg_review(profile) if any(c.get('class_key') == 'SQDG' for c in candidates) else None
    from ..methods.glycerolipids.sl.alkyl_acyl_ms2.review import evaluate_sl_review
    sl_baseline = evaluate_sl_review(profile) if any(c.get('class_key') == 'SL' for c in candidates) else None
    from ..methods.glycerolipids.mgmg.monoacyl_ms2.review import evaluate_mgmg_review
    mgmg_baseline = evaluate_mgmg_review(profile) if any(c.get('class_key') == 'MGMG' for c in candidates) else None
    from ..methods.glycerolipids.dgmg.monoacyl_ms2.review import evaluate_dgmg_review
    dgmg_baseline = evaluate_dgmg_review(profile) if any(c.get('class_key') == 'DGMG' for c in candidates) else None
    from ..methods.glycerolipids.sqmg.monoacyl_ms2.review import evaluate_sqmg_review
    sqmg_baseline = evaluate_sqmg_review(profile) if any(c.get('class_key') == 'SQMG' for c in candidates) else None
    from ..methods.glycerolipids.dg.alkyl_acyl_ms2.review import evaluate_dg_alkyl_acyl_review
    dg_alkyl_acyl_baseline = evaluate_dg_alkyl_acyl_review(profile) if any(
        c.get('class_key') == 'DG' and (c.get('subclass_key') in ('alkyl-acyl', '1-alkyl,2-acylglycerols', 'EtherDG', 'DG(O-)', 'plasmanyl')
                                        or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.dg.alkenyl_acyl_ms2.review import evaluate_dg_alkenyl_acyl_review
    dg_alkenyl_acyl_baseline = evaluate_dg_alkenyl_acyl_review(profile) if any(
        c.get('class_key') == 'DG' and (c.get('subclass_key') in ('alkenyl-acyl', 'alkenylacylglycerols', 'PlasmenylDG', 'DG(P-)', 'plasmenyl')
                                        or 'P-' in str(c.get('name') or '') or 'P-' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.dg.ether_ms2.review import evaluate_dg_ether_review
    dg_ether_baseline = evaluate_dg_ether_review(profile) if any(
        c.get('class_key') == 'DG' and (c.get('subclass_key') in ('EtherDG', 'alkyl-acyl', 'ether', 'plasmanyl', 'DG(O-)')
                                        or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or '')
                                        or 'ether' in str(c.get('name') or '').lower())
        for c in candidates
    ) else None
    from ..methods.glycerolipids.tg.alkyl_acyl_ms2.review import evaluate_tg_alkyl_acyl_review
    tg_alkyl_acyl_baseline = evaluate_tg_alkyl_acyl_review(profile) if any(
        c.get('class_key') == 'TG' and (c.get('subclass_key') in ('alkyl-acyl', 'Alkyldiacylglycerols', 'EtherTG', 'TG(O-)', 'plasmanyl')
                                        or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.tg.alkenyl_acyl_ms2.review import evaluate_tg_alkenyl_acyl_review
    tg_alkenyl_acyl_baseline = evaluate_tg_alkenyl_acyl_review(profile) if any(
        c.get('class_key') == 'TG' and (c.get('subclass_key') in ('alkenyl-acyl', 'alkenyldiacylglycerols', 'PlasmenylTG', 'TG(P-)', 'plasmenyl')
                                        or 'P-' in str(c.get('name') or '') or 'P-' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.tg.ether_ms2.review import evaluate_tg_ether_review
    tg_ether_baseline = evaluate_tg_ether_review(profile) if any(
        c.get('class_key') == 'TG' and (c.get('subclass_key') in ('EtherTG', 'alkyl-acyl', 'ether', 'plasmanyl', 'TG(O-)', 'Ether alkyldiacylglycerols')
                                        or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or '')
                                        or 'ether' in str(c.get('name') or '').lower())
        for c in candidates
    ) else None
    from ..methods.glycerolipids.tg.aldehyde_ms2.review import evaluate_tg_aldehyde_review
    tg_aldehyde_baseline = evaluate_tg_aldehyde_review(profile) if any(
        c.get('class_key') == 'TG' and (c.get('subclass_key') in ('aldehyde', 'TG(CHO)', 'TG_aldehyde', 'aldehyde-diacyl')
                                        or 'CHO' in str(c.get('name') or '') or 'CHO' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.tg.carboxylic_ms2.review import evaluate_tg_carboxylic_review
    tg_carboxylic_baseline = evaluate_tg_carboxylic_review(profile) if any(
        c.get('class_key') == 'TG' and (c.get('subclass_key') in ('carboxylic', 'TG(COOH)', 'TG_carboxylic', 'carboxylic-Triradylglycerols')
                                        or 'COOH' in str(c.get('name') or '') or 'COOH' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.oxtg.oxidized_ms2.review import evaluate_oxtg_oxidized_review
    oxtg_oxidized_baseline = evaluate_oxtg_oxidized_review(profile) if any(
        c.get('class_key') in ('OxTG', 'TG') and (c.get('subclass_key') in ('oxidized', 'Oxidized triradylglycerols', 'OxTG')
                                                 or 'OxTG' in str(c.get('name') or '') or 'OxTG' in str(c.get('class_keyID') or '')
                                                 or '+O' in str(c.get('name') or '') or ';O' in str(c.get('name') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.tg.estolide_ms2.review import evaluate_tg_estolide_review
    tg_estolide_baseline = evaluate_tg_estolide_review(profile) if any(
        c.get('class_key') == 'TG' and (c.get('subclass_key') in ('TG-EST', 'estolide', 'Triacylglycerol estolides', 'TG_EST', 'TG-estolide')
                                        or 'TG-EST' in str(c.get('name') or '') or 'TG-EST' in str(c.get('class_keyID') or '')
                                        or 'estolide' in str(c.get('name') or '').lower() or 'estolide' in str(c.get('subclass_key') or '').lower())
        for c in candidates
    ) else None
    from ..methods.glycerolipids.dgts.diacyl_ms2.review import evaluate_dgts_diacyl_review
    dgts_baseline = evaluate_dgts_diacyl_review(profile) if any(
        c.get('class_key') in ('DGTS', 'DGTA', 'DGTSA')
        or 'DGTS' in str(c.get('name') or '') or 'DGTA' in str(c.get('name') or '') or 'DGTSA' in str(c.get('name') or '')
        for c in candidates
    ) or any(abs(p[0] - 144.1019) <= 0.035 or abs(p[0] - 236.1493) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerolipids.ldgts.monoacyl_ms2.review import evaluate_ldgts_monoacyl_review
    ldgts_baseline = evaluate_ldgts_monoacyl_review(profile) if any(
        c.get('class_key') == 'LDGTS'
        or ('DGTS' in str(c.get('class_key') or '') and ('mono' in str(c.get('subclass_key') or '').lower() or 'lyso' in str(c.get('subclass_key') or '').lower()))
        or 'LDGTS' in str(c.get('name') or '') or 'LDGTS' in str(c.get('class_keyID') or '')
        for c in candidates
    ) or any(c.get('class_key') == 'LDGTS' for c in candidates) else None
    from ..methods.glycerolipids.dgcc.diacyl_ms2.review import evaluate_dgcc_diacyl_review
    dgcc_baseline = evaluate_dgcc_diacyl_review(profile) if any(
        c.get('class_key') == 'DGCC'
        or 'DGCC' in str(c.get('name') or '') or 'DGCC' in str(c.get('class_keyID') or '')
        for c in candidates
    ) or any(c.get('class_key') == 'DGCC' for c in candidates) else None
    from ..methods.glycerolipids.ldgcc.monoacyl_ms2.review import evaluate_ldgcc_monoacyl_review
    ldgcc_baseline = evaluate_ldgcc_monoacyl_review(profile) if any(
        c.get('class_key') == 'LDGCC'
        or ('DGCC' in str(c.get('class_key') or '') and ('mono' in str(c.get('subclass_key') or '').lower() or 'lyso' in str(c.get('subclass_key') or '').lower()))
        or 'LDGCC' in str(c.get('name') or '') or 'LDGCC' in str(c.get('class_keyID') or '')
        for c in candidates
    ) or any(c.get('class_key') == 'LDGCC' for c in candidates) else None
    from ..methods.glycerolipids.dgta.diacyl_ms2.review import evaluate_dgta_diacyl_review
    dgta_baseline = evaluate_dgta_diacyl_review(profile) if any(
        c.get('class_key') in ('DGTA', 'DGTS', 'DGTSA')
        or 'DGTA' in str(c.get('name') or '') or 'DGTS' in str(c.get('name') or '') or 'DGTSA' in str(c.get('name') or '')
        for c in candidates
    ) or any(abs(p[0] - 144.1019) <= 0.035 or abs(p[0] - 236.1493) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerolipids.ldgta.monoacyl_ms2.review import evaluate_ldgta_monoacyl_review
    ldgta_baseline = evaluate_ldgta_monoacyl_review(profile) if any(
        c.get('class_key') == 'LDGTA'
        or ('DGTA' in str(c.get('class_key') or '') and ('mono' in str(c.get('subclass_key') or '').lower() or 'lyso' in str(c.get('subclass_key') or '').lower()))
        or 'LDGTA' in str(c.get('name') or '') or 'LDGTA' in str(c.get('class_keyID') or '')
        for c in candidates
    ) or any(c.get('class_key') == 'LDGTA' for c in candidates) else None
    from ..methods.glycerolipids.dg_d5.diacyl_ms2.review import evaluate_dg_d5_diacyl_review
    dg_d5_baseline = evaluate_dg_d5_diacyl_review(profile) if any(
        c.get('class_key') == 'DG[D5]' or 'DG[D5]' in str(c.get('name') or '') or 'd5-DG' in str(c.get('name') or '')
        or c.get('subclass_key') == 'D5labeledDG'
        for c in candidates
    ) else None
    from ..methods.glycerolipids.tg_d5.triacyl_ms2.review import evaluate_tg_d5_triacyl_review
    tg_d5_baseline = evaluate_tg_d5_triacyl_review(profile) if any(
        c.get('class_key') == 'TG[D5]' or 'TG[D5]' in str(c.get('name') or '') or 'd5-TG' in str(c.get('name') or '')
        or c.get('subclass_key') == 'D5labeledTG'
        for c in candidates
    ) else None
    from ..methods.glycerolipids.dgga.diacyl_ms2.review import evaluate_dgga_diacyl_review
    dgga_baseline = evaluate_dgga_diacyl_review(profile) if any(
        c.get('class_key') == 'DGGA' or 'DGGA' in str(c.get('name') or '')
        or c.get('subclass_key') == 'diacylglyceryl glucuronide'
        for c in candidates
    ) or any(abs(p[0] - 193.0354) <= 0.040 or abs(p[0] - 175.0248) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerolipids.adgga.triacyl_ms2.review import evaluate_adgga_triacyl_review
    adgga_baseline = evaluate_adgga_triacyl_review(profile) if any(
        c.get('class_key') == 'ADGGA' or 'ADGGA' in str(c.get('name') or '')
        for c in candidates
    ) else None
    from ..methods.glycerolipids.smgdg.diacyl_ms2.review import evaluate_smgdg_diacyl_review
    smgdg_baseline = evaluate_smgdg_diacyl_review(profile) if any(
        c.get('class_key') == 'SMGDG' or 'SMGDG' in str(c.get('name') or '')
        or c.get('subclass_key') == 'SMGDG'
        for c in candidates
    ) or any(abs(p[0] - 241.0018) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerolipids.smgdg.ether_ms2.review import evaluate_smgdg_ether_review
    smgdg_ether_baseline = evaluate_smgdg_ether_review(profile) if any(
        c.get('class_key') == 'SMGDG' and (c.get('subclass_key') in ('EtherSMGDG', 'alkyl-acyl', 'alkenyl-acyl', 'ether')
                                            or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or '')
                                            or 'ether' in str(c.get('name') or '').lower())
        for c in candidates
    ) or any(abs(p[0] - 241.0018) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerolipids.mg.monoalkyl_ms2.review import evaluate_mg_monoalkyl_review
    mg_monoalkyl_baseline = evaluate_mg_monoalkyl_review(profile) if any(
        c.get('class_key') == 'MG' and (c.get('subclass_key') in ('monoalkyl', 'Monoalkylglycerols', 'EtherMG', 'MG(O-)', 'plasmanyl')
                                        or 'O-' in str(c.get('name') or '') or 'O-' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.mg.monoalkenyl_ms2.review import evaluate_mg_monoalkenyl_review
    mg_monoalkenyl_baseline = evaluate_mg_monoalkenyl_review(profile) if any(
        c.get('class_key') == 'MG' and (c.get('subclass_key') in ('monoalkenyl', 'Mono-(1Z-alkenyl)-glycerols', 'PlasmenylMG', 'MG(P-)', 'plasmenyl')
                                        or 'P-' in str(c.get('name') or '') or 'P-' in str(c.get('class_keyID') or ''))
        for c in candidates
    ) else None
    from ..methods.glycerolipids.mg.dlabeled_ms2.review import evaluate_mg_dlabeled_review
    mg_dlabeled_baseline = evaluate_mg_dlabeled_review(profile) if any(
        c.get('class_key') == 'MG' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA')
                                        or 'd7' in str(c.get('name') or '').lower() or 'dlabeled' in str(c.get('name') or '').lower()
                                        or 'd7' in str(c.get('class_keyID') or '').lower())
        for c in candidates
    ) or any(abs(p[0] - 272.2971) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerolipids.dg.dlabeled_ms2.review import evaluate_dg_dlabeled_review
    dg_dlabeled_baseline = evaluate_dg_dlabeled_review(profile) if any(
        c.get('class_key') == 'DG' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA')
                                        or 'd7' in str(c.get('name') or '').lower() or 'dlabeled' in str(c.get('name') or '').lower()
                                        or 'd7' in str(c.get('class_keyID') or '').lower())
        for c in candidates
    ) or any(abs(p[0] - 272.2971) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerolipids.tg.dlabeled_ms2.review import evaluate_tg_dlabeled_review
    tg_dlabeled_baseline = evaluate_tg_dlabeled_review(profile) if any(
        c.get('class_key') == 'TG' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA')
                                        or 'd7' in str(c.get('name') or '').lower() or 'dlabeled' in str(c.get('name') or '').lower()
                                        or 'd7' in str(c.get('class_keyID') or '').lower())
        for c in candidates
    ) or any(abs(p[0] - 272.2971) <= 0.040 for p in (profile.get('spectrum', {}).get('peaks', []) or profile.get('spectrum', {}).get('ms2_peaks', []))) else None
    from ..methods.glycerophospholipids.ps.ether_ms2.review import evaluate_ps_ether_review
    ps_ether_baseline = evaluate_ps_ether_review(profile) if any(c.get('class_key') == 'PS' and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl', 'EtherPS') for c in candidates) else None
    from ..methods.glycerophospholipids.pg.ether_ms2.review import evaluate_pg_ether_review
    pg_ether_baseline = evaluate_pg_ether_review(profile) if any(c.get('class_key') == 'PG' and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl', 'EtherPG') for c in candidates) else None
    from ..methods.glycerophospholipids.pi.ether_ms2.review import evaluate_pi_ether_review
    pi_ether_baseline = evaluate_pi_ether_review(profile) if any(c.get('class_key') == 'PI' and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl', 'EtherPI') for c in candidates) else None
    from ..methods.glycerophospholipids.pa.ether_ms2.review import evaluate_pa_ether_review
    pa_ether_baseline = evaluate_pa_ether_review(profile) if any(c.get('class_key') == 'PA' and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl', 'EtherPA') for c in candidates) else None
    from ..methods.glycerophospholipids.pip.ether_ms2.review import evaluate_pip_ether_review
    pip_ether_baseline = evaluate_pip_ether_review(profile) if any(c.get('class_key') in ('PIP', 'PIP2', 'PIP3') and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl', 'EtherPIP', 'EtherPIP2', 'EtherPIP3') for c in candidates) else None
    from ..methods.glycerophospholipids.pip.diacyl_ms2.review import evaluate_pip_diacyl_review
    pip_diacyl_baseline = evaluate_pip_diacyl_review(profile) if any(c.get('class_key') in ('PIP', 'PIP2', 'PIP3') and c.get('subclass_key') in ('diacyl', None, '') for c in candidates) else None
    from ..methods.glycerophospholipids.pme_peth.ether_ms2.review import evaluate_pme_peth_ether_review
    pme_peth_ether_baseline = evaluate_pme_peth_ether_review(profile) if any(c.get('class_key') in ('PMe', 'PEth') and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl', 'EtherPMe', 'EtherPEth') for c in candidates) else None
    from ..methods.glycerophospholipids.pme_peth.diacyl_ms2.review import evaluate_pme_peth_diacyl_review
    pme_peth_diacyl_baseline = evaluate_pme_peth_diacyl_review(profile) if any(c.get('class_key') in ('PMe', 'PEth') and c.get('subclass_key') in ('diacyl', None, '') for c in candidates) else None
    from ..methods.glycerophospholipids.cpa_lbpa_hbmp.complex_ms2.review import evaluate_cpa_lbpa_hbmp_review
    cpa_lbpa_hbmp_baseline = evaluate_cpa_lbpa_hbmp_review(profile) if any(c.get('class_key') in ('CPA', 'LBPA', 'HBMP') for c in candidates) else None
    from ..methods.glycerophospholipids.pim.acyl_ms2.review import evaluate_pim_acyl_review
    pim_acyl_baseline = evaluate_pim_acyl_review(profile) if any(c.get('class_key') in ('Ac2PIM1', 'Ac2PIM2', 'Ac3PIM2', 'Ac4PIM2') for c in candidates) else None
    from ..methods.glycerophospholipids.gpnae_cdpdg.complex_ms2.review import evaluate_gpnae_cdpdg_review
    gpnae_cdpdg_baseline = evaluate_gpnae_cdpdg_review(profile) if any(c.get('class_key') in ('GPNAE', 'CDP-DG') for c in candidates) else None
    from ..methods.glycerophospholipids.pe.ether_ms2.review import evaluate_pe_ether_review
    pe_ether_baseline = evaluate_pe_ether_review(profile) if any(c.get('class_key') == 'PE' and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl') for c in candidates) else None
    from ..methods.glycerophospholipids.pc.ether_ms2.review import evaluate_pc_ether_review
    pc_ether_baseline = evaluate_pc_ether_review(profile) if any(c.get('class_key') == 'PC' and c.get('subclass_key') in ('alkyl-acyl', 'alkenyl-acyl', 'dialkyl') for c in candidates) else None
    from ..methods.glycerophospholipids.lyso.monoacyl_ms2.review import evaluate_lyso_review
    lyso_baseline = evaluate_lyso_review(profile) if any(c.get('class_key') in ('LPC', 'LPE', 'LPS', 'LPG', 'LPA', 'LPI') for c in candidates) else None
    from ..methods.sphingolipids.cer.ceramide_ms2.review import evaluate_cer_review
    cer_baseline = evaluate_cer_review(profile) if any(c.get('class_key') == 'Cer' for c in candidates) else None
    from ..methods.fatty_acyls.fa.free_acid_ms2.review import evaluate_fa_review
    fa_baseline = evaluate_fa_review(profile) if any(c.get('class_key') == 'FA' for c in candidates) else None
    from ..methods.fatty_acyls.car.carnitine_ms2.review import evaluate_car_review
    car_baseline = evaluate_car_review(profile) if any(c.get('class_key') in ('CAR', 'CAR[D9]') for c in candidates) else None
    from ..methods.fatty_acyls.we.wax_ester_ms2.review import evaluate_we_review
    we_baseline = evaluate_we_review(profile) if any(c.get('class_key') == 'WE' for c in candidates) else None
    from ..methods.fatty_acyls.fahfa.hydroxy_fatty_acid_ester_ms2.review import evaluate_fahfa_review
    fahfa_baseline = evaluate_fahfa_review(profile) if any(c.get('class_key') in ('FAHFA', 'OAHFA') or str(c.get('name', '')).startswith(('FAHFA', 'OAHFA')) for c in candidates) else None
    from ..methods.fatty_acyls.coa.fatty_acyl_coa_ms2.review import evaluate_coa_review
    coa_baseline = evaluate_coa_review(profile) if any(c.get('class_key') in ('CoA', 'Acyl-CoA', 'AcylCoA') or str(c.get('name', '')).startswith(('CoA', 'Acyl-CoA', 'AcylCoA')) for c in candidates) else None
    from ..methods.fatty_acyls.nae.ethanolamine_amide_ms2.review import evaluate_nae_review
    nae_baseline = evaluate_nae_review(profile) if any(c.get('class_key') == 'NAE' or str(c.get('name', '')).startswith(('NAE',)) for c in candidates) else None
    from ..methods.fatty_acyls.pfaa.primary_amide_ms2.review import evaluate_pfaa_review
    pfaa_baseline = evaluate_pfaa_review(profile) if any(c.get('class_key') == 'PFAA' or str(c.get('name', '')).startswith(('PFAA',)) for c in candidates) else None
    from ..methods.fatty_acyls.n_acyl_serotonin.serotonin_amide_ms2.review import evaluate_n_acyl_serotonin_review
    n_acyl_serotonin_baseline = evaluate_n_acyl_serotonin_review(profile) if any(c.get('class_key') in ('N-acyl serotonin', 'Acyl Serotonin', 'NA-5HT') or str(c.get('name', '')).startswith(('N-acyl serotonin', 'Acyl Serotonin', 'NA-5HT', 'Serotonin(')) for c in candidates) else None
    from ..methods.fatty_acyls.nagly.glycine_conjugate_ms2.review import evaluate_nagly_review
    nagly_baseline = evaluate_nagly_review(profile) if any(c.get('class_key') in ('NAGly',) or str(c.get('name', '')).startswith(('NAGly', 'N-acyl glycine')) for c in candidates) else None
    from ..methods.fatty_acyls.naglyser.glycylserine_conjugate_ms2.review import evaluate_naglyser_review
    naglyser_baseline = evaluate_naglyser_review(profile) if any(c.get('class_key') == 'NAGlySer' or str(c.get('name', '')).startswith(('NAGlySer', 'FAHFA-GlySer', 'N-acyl glycylserine')) or c.get('subclass_key') == 'FAHFA glycylserines' for c in candidates) else None
    from ..methods.fatty_acyls.naorn.ornithine_lipid_ms2.review import evaluate_naorn_review
    naorn_baseline = evaluate_naorn_review(profile) if any(c.get('class_key') == 'NAOrn' or str(c.get('name', '')).startswith(('NAOrn', 'OL(', 'Ornithine lipid')) or c.get('subclass_key') == 'Ornithine lipids' for c in candidates) else None
    from ..methods.fatty_acyls.natau.taurine_conjugate_ms2.review import evaluate_natau_review
    natau_baseline = evaluate_natau_review(profile) if any(c.get('class_key') == 'NATau' or str(c.get('name', '')).startswith(('NATau', 'Taurine(', 'N-acyl taurine')) or c.get('subclass_key') == 'N-acyl taurines' for c in candidates) else None
    from ..methods.fatty_acyls.naphe.phenylalanine_conjugate_ms2.review import evaluate_naphe_review
    naphe_baseline = evaluate_naphe_review(profile) if any(c.get('class_key') == 'NAPhe' or str(c.get('name', '')).startswith(('NAPhe', 'Phenylalanine(', 'N-acyl phenylalanine')) or c.get('subclass_key') == 'N-acyl phenylalanines' for c in candidates) else None
    from ..methods.fatty_acyls.naala.alanine_conjugate_ms2.review import evaluate_naala_review
    naala_baseline = evaluate_naala_review(profile) if any(c.get('class_key') == 'NAAla' or str(c.get('name', '')).startswith(('NAAla', 'Alanine(', 'N-acyl alanine')) or c.get('subclass_key') == 'N-acyl alanines' for c in candidates) else None
    from ..methods.fatty_acyls.nagln.glutamine_conjugate_ms2.review import evaluate_nagln_review
    nagln_baseline = evaluate_nagln_review(profile) if any(c.get('class_key') == 'NAGln' or str(c.get('name', '')).startswith(('NAGln', 'Glutamine(', 'N-acyl glutamine')) or c.get('subclass_key') == 'N-acyl glutamines' for c in candidates) else None
    from ..methods.sterol_lipids.ce.sterol_ester_ms2.review import evaluate_ce_sterol_ester_review
    ce_baseline = evaluate_ce_sterol_ester_review(profile) if any(c.get('class_key') in ('CE', 'SE(Zy)', 'SE(St)', 'SE(Si)', 'SE(Cm)', 'CE[D7]', 'SE(Eg)', 'SE(Br)', 'SE(Ds)', 'SE(DeEg)') for c in candidates) else None
    from ..methods.glycerophospholipids.mmpe.diacyl_ms2.review import evaluate_mmpe_review
    mmpe_baseline = evaluate_mmpe_review(profile) if any(c.get('class_key') == 'MMPE' for c in candidates) else None
    from ..methods.glycerophospholipids.dmpe.diacyl_ms2.review import evaluate_dmpe_review
    dmpe_baseline = evaluate_dmpe_review(profile) if any(c.get('class_key') == 'DMPE' for c in candidates) else None
    from ..methods.glycerophospholipids.pc.aldehyde_ms2.review import evaluate_pc_aldehyde_review
    pc_aldehyde_baseline = evaluate_pc_aldehyde_review(profile) if any(c.get('class_key') == 'PC' and (c.get('subclass_key') in ('aldehyde', 'diacyl_aldehyde', 'pc_aldehyde') or 'aldehyde' in str((c.get('rule_context') or {}).get('subclass_key', ''))) for c in candidates) else None
    from ..methods.glycerophospholipids.pc.dlabeled_ms2.review import evaluate_pc_dlabeled_review
    pc_dlabeled_baseline = evaluate_pc_dlabeled_review(profile) if any(c.get('class_key') == 'PC' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA') or 'dlabeled' in str((c.get('rule_context') or {}).get('subclass_key', '')).lower()) for c in candidates) else None
    from ..methods.glycerophospholipids.pe.dlabeled_ms2.review import evaluate_pe_dlabeled_review
    pe_dlabeled_baseline = evaluate_pe_dlabeled_review(profile) if any(c.get('class_key') == 'PE' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA') or 'dlabeled' in str((c.get('rule_context') or {}).get('subclass_key', '')).lower()) for c in candidates) else None
    from ..methods.glycerophospholipids.ps.dlabeled_ms2.review import evaluate_ps_dlabeled_review
    ps_dlabeled_baseline = evaluate_ps_dlabeled_review(profile) if any(c.get('class_key') == 'PS' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA') or 'dlabeled' in str((c.get('rule_context') or {}).get('subclass_key', '')).lower()) for c in candidates) else None
    from ..methods.glycerophospholipids.pg.dlabeled_ms2.review import evaluate_pg_dlabeled_review
    pg_dlabeled_baseline = evaluate_pg_dlabeled_review(profile) if any(c.get('class_key') == 'PG' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA') or 'dlabeled' in str((c.get('rule_context') or {}).get('subclass_key', '')).lower()) for c in candidates) else None
    from ..methods.glycerophospholipids.pa.dlabeled_ms2.review import evaluate_pa_dlabeled_review
    pa_dlabeled_baseline = evaluate_pa_dlabeled_review(profile) if any(c.get('class_key') == 'PA' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA') or 'dlabeled' in str((c.get('rule_context') or {}).get('subclass_key', '')).lower()) for c in candidates) else None
    from ..methods.glycerophospholipids.pi.dlabeled_ms2.review import evaluate_pi_dlabeled_review
    pi_dlabeled_baseline = evaluate_pi_dlabeled_review(profile) if any(c.get('class_key') == 'PI' and (c.get('subclass_key') in ('Dlabeled FA', 'dlabeled', 'Dlabeled_FA') or 'dlabeled' in str((c.get('rule_context') or {}).get('subclass_key', '')).lower()) for c in candidates) else None
    from ..methods.glycerophospholipids.cl.cardiolipin_ms2.review import evaluate_cl_review
    cl_baseline = evaluate_cl_review(profile) if any(c.get('class_key') in ('CL', 'MLCL', 'DLCL') for c in candidates) else None
    from ..methods.glycerophospholipids.cl.ether_ms2.review import evaluate_cl_ether_review, CL_ETHER_SUBCLASSES
    cl_ether_baseline = evaluate_cl_ether_review(profile) if any(c.get('class_key') == 'CL' and c.get('subclass_key') in CL_ETHER_SUBCLASSES for c in candidates) else None
    from ..methods.saccharolipids.dap.dialkyl_ms2.review import evaluate_dap_review
    dap_baseline = evaluate_dap_review(profile) if any(c.get('class_key') in ('DAP', 'Phthalate', 'phthalates') for c in candidates) else None
    from ..methods.saccharolipids.lipida.bisphosphate_ms2.review import evaluate_lipida_review
    lipida_baseline = evaluate_lipida_review(profile) if any(c.get('class_key') in ('LipidA', 'Lipid A', 'Lipid_A') or 'lipid a' in (c.get('name') or '').lower() for c in candidates) else None
    from ..methods.fatty_acyls.oxfa.oxfa_ms2.review import evaluate_oxfa_review
    oxfa_baseline = evaluate_oxfa_review(profile) if any(c.get('class_key') == 'OxFA' or (c.get('name') or '').startswith(('OxFA(', 'OxFA ')) for c in candidates) else None
    from ..methods.glycerophospholipids.ox.oxidized_ms2.review import evaluate_ox_review
    ox_baseline = evaluate_ox_review(profile) if any(
        c.get('class_key') in ('OxPC', 'OxPE', 'OxPS', 'OxPG', 'OxPI', 'OxPA', 'EtherOxPC', 'EtherOxPE')
        or (c.get('class_key') in ('PC', 'PE') and c.get('subclass_key') in ('aldehyde', 'carboxylic', 'oxidized', 'alkyl-oxidized'))
        for c in candidates
    ) else None
    from ..methods.derivatized_lipids.pa.bisme_ms2.review import evaluate_bisme_pa_review
    bisme_pa_baseline = evaluate_bisme_pa_review(profile) if any(c.get('class_key') in ('BisMePA', 'BisMeLPA') for c in candidates) else None
    from ..methods.derivatized_lipids.pe_ps_pg.bisme_ms2.review import evaluate_bisme_pe_ps_pg_review
    bisme_pe_ps_pg_baseline = evaluate_bisme_pe_ps_pg_review(profile) if any(c.get('class_key') in ('BisMePE', 'BisMePS', 'BisMePG') for c in candidates) else None
    from ..methods.derivatized_lipids.biotinyl_pe.biotinyl_ms2.review import evaluate_biotinyl_pe_review
    biotinyl_pe_baseline = evaluate_biotinyl_pe_review(profile) if any(c.get('class_key') == 'BiotinylPE' for c in candidates) else None
    from ..methods.derivatized_lipids.pc.mepc_ms2.review import evaluate_mepc_review
    mepc_baseline = evaluate_mepc_review(profile) if any(c.get('class_key') == 'MePC' for c in candidates) else None
    from ..methods.sterol_lipids.bile_acids.bile_acid_ms2.review import evaluate_bile_acid_review
    ba_baseline = evaluate_bile_acid_review(profile) if any(c.get('class_key') in ('CA', 'DCA', 'CDCA', 'LCA', 'UDCA', 'TCA', 'TDCA', 'TCDCA', 'TLCA', 'TUDCA', 'GCA', 'GDCA', 'GCDCA', 'GLCA', 'GUDCA', 'BASulfate', 'BAHex', 'BA') for c in candidates) else None
    from ..methods.sterol_lipids.bae.bile_acid_ester_ms2.review import evaluate_bile_acid_ester_review
    bae_baseline = evaluate_bile_acid_ester_review(profile) if any(c.get('class_key') in ('DCAE', 'LCAE', 'GDCAE', 'GLCAE', 'TDCAE', 'TLCAE', 'KLCAE', 'KDCAE') for c in candidates) else None
    from ..methods.sterol_lipids.sterols.free_sterol_ms2.review import evaluate_free_sterol_review
    fs_baseline = evaluate_free_sterol_review(profile) if any(c.get('class_key') in ('FC[D7]', 'FC', 'Zymosterol', 'Stigmasterol', 'Sitosterol', 'Campesterol', 'Ergosterol', 'Brassicasterol', 'Desmosterol', 'Dihydrocholesterol', 'Dehydroergosterol', 'Vitamin D') for c in candidates) else None
    from ..methods.sterol_lipids.asg.asg_ms2.review import evaluate_asg_review
    asg_baseline = evaluate_asg_review(profile) if any(c.get('class_key') in ('ASG(Si)', 'ASG(St)', 'ASG(Ch)', 'ASG(Zy)', 'ASG(Cm)', 'ASG(Br)') or (c.get('class_key') or '').startswith('ASG(') for c in candidates) else None
    from ..methods.sphingolipids.phosphoceramides.phosphoceramide_ms2.review import evaluate_phosphoceramide_review
    phos_baseline = evaluate_phosphoceramide_review(profile) if any(c.get('class_key') in ('CerPE', 'CerP', 'IPC', 'CerPG', 'MIPC', 'MIP2C', 'PE-Cer', 'PI-Cer') for c in candidates) else None
    from ..methods.sphingolipids.sulfatides.sulfatide_ms2.review import evaluate_sulfatide_review
    sulfatide_baseline = evaluate_sulfatide_review(profile) if any(c.get('class_key') in ('SHexCer', 'ASHexCer', 'Sulfonolipid', 'sulfatide') for c in candidates) else None
    from ..methods.sphingolipids.gangliosides.ganglioside_ms2.review import evaluate_ganglioside_review
    ganglio_baseline = evaluate_ganglioside_review(profile) if any(c.get('class_key') in ('GM3', 'GM2', 'GM1', 'GD3', 'GD2', 'GD1a', 'GD1b', 'GT1a', 'GT1b', 'GT1c', 'GT2', 'GT3', 'GQ1c', 'GQ1b', 'NGcGM3', 'SPHG1') or 'ganglio' in (c.get('class_key') or '').lower() for c in candidates) else None
    from ..methods.sphingolipids.lysosphingolipids.lyso_ms2.review import evaluate_lyso_sphingolipid_review
    lyso_sphingo_baseline = evaluate_lyso_sphingolipid_review(profile) if any(
        c.get('class_key') in ('LSM', 'LysoHexCer', 'Psychosine') or 'lyso' in (c.get('class_key') or '').lower()
        for c in candidates
    ) else None
    from ..methods.sphingolipids.specialized_ceramides.special_cer_ms2.review import evaluate_special_cer_review
    special_cer_baseline = evaluate_special_cer_review(profile) if any(
        c.get('class_key') in ('AHexCer', 'ASM')
        or (c.get('class_key') in ('Cer', 'SM') and (
            c.get('subclass_key') in (
                'acylsphingosines_D7LCB', '1-deoxyceramides', 'acylsphingosines_D9LCB',
                'sphingomyelin_D7LCB', 'oxidized', 'acylsphinganines_beta_hydroxy',
                'acylsphingosines_beta_hydroxy', 'Cer-EBDS', 'Cer-EODS', 'Cer-EOS',
                'Cer_BS', 'Cer_BDS'
            )
            or any(k in str(c.get('name', '')) for k in ('1-deoxy', 'D7', 'D9', 'Cer_BS', 'Cer_BDS', 'Cer-EBDS', 'Cer-EODS', 'Cer-EOS', 'AHexCer', 'ASM', 'SM+O', 'OxSM'))
        ))
        for c in candidates
    ) else None
    if {c['candidate_id'] for c in candidates}!=selected: raise ValueError('evidence profile candidates do not match review selection')
    legacy=validate_review(package,requested.claims)
    structure=validate_structure_claims(profile,requested.structure_claims)
    # Generic chain bookkeeping must not bypass the PC/PE/PS/PI/PG/PA/TG/DG/MG class/precursor gates.
    pc_checks = {c['candidate_id']: c for c in (pc_baseline or {}).get('candidates', [])}
    pe_checks = {c['candidate_id']: c for c in (pe_baseline or {}).get('candidates', [])}
    ps_checks = {c['candidate_id']: c for c in (ps_baseline or {}).get('candidates', [])}
    pi_checks = {c['candidate_id']: c for c in (pi_baseline or {}).get('candidates', [])}
    pg_checks = {c['candidate_id']: c for c in (pg_baseline or {}).get('candidates', [])}
    pa_checks = {c['candidate_id']: c for c in (pa_baseline or {}).get('candidates', [])}
    tg_checks = {c['candidate_id']: c for c in (tg_baseline or {}).get('candidates', [])}
    dg_checks = {c['candidate_id']: c for c in (dg_baseline or {}).get('candidates', [])}
    mg_checks = {c['candidate_id']: c for c in (mg_baseline or {}).get('candidates', [])}
    mgdg_checks = {c['candidate_id']: c for c in (mgdg_baseline or {}).get('candidates', [])}
    mgdg_ether_checks = {c['candidate_id']: c for c in (mgdg_ether_baseline or {}).get('candidates', [])}
    dgdg_checks = {c['candidate_id']: c for c in (dgdg_baseline or {}).get('candidates', [])}
    dgdg_ether_checks = {c['candidate_id']: c for c in (dgdg_ether_baseline or {}).get('candidates', [])}
    sqdg_checks = {c['candidate_id']: c for c in (sqdg_baseline or {}).get('candidates', [])}
    sl_checks = {c['candidate_id']: c for c in (sl_baseline or {}).get('candidates', [])}
    mgmg_checks = {c['candidate_id']: c for c in (mgmg_baseline or {}).get('candidates', [])}
    dgmg_checks = {c['candidate_id']: c for c in (dgmg_baseline or {}).get('candidates', [])}
    sqmg_checks = {c['candidate_id']: c for c in (sqmg_baseline or {}).get('candidates', [])}
    dg_alkyl_acyl_checks = {c['candidate_id']: c for c in (dg_alkyl_acyl_baseline or {}).get('candidates', [])}
    dg_alkenyl_acyl_checks = {c['candidate_id']: c for c in (dg_alkenyl_acyl_baseline or {}).get('candidates', [])}
    dg_ether_checks = {c['candidate_id']: c for c in (dg_ether_baseline or {}).get('candidates', [])}
    tg_alkyl_acyl_checks = {c['candidate_id']: c for c in (tg_alkyl_acyl_baseline or {}).get('candidates', [])}
    tg_alkenyl_acyl_checks = {c['candidate_id']: c for c in (tg_alkenyl_acyl_baseline or {}).get('candidates', [])}
    tg_ether_checks = {c['candidate_id']: c for c in (tg_ether_baseline or {}).get('candidates', [])}
    tg_aldehyde_checks = {c['candidate_id']: c for c in (tg_aldehyde_baseline or {}).get('candidates', [])}
    tg_carboxylic_checks = {c['candidate_id']: c for c in (tg_carboxylic_baseline or {}).get('candidates', [])}
    oxtg_oxidized_checks = {c['candidate_id']: c for c in (oxtg_oxidized_baseline or {}).get('candidates', [])}
    tg_estolide_checks = {c['candidate_id']: c for c in (tg_estolide_baseline or {}).get('candidates', [])}
    dgts_checks = {c['candidate_id']: c for c in (dgts_baseline or {}).get('candidates', [])}
    ldgts_checks = {c['candidate_id']: c for c in (ldgts_baseline or {}).get('candidates', [])}
    dgcc_checks = {c['candidate_id']: c for c in (dgcc_baseline or {}).get('candidates', [])}
    ldgcc_checks = {c['candidate_id']: c for c in (ldgcc_baseline or {}).get('candidates', [])}
    dgta_checks = {c['candidate_id']: c for c in (dgta_baseline or {}).get('candidates', [])}
    ldgta_checks = {c['candidate_id']: c for c in (ldgta_baseline or {}).get('candidates', [])}
    dg_d5_checks = {c['candidate_id']: c for c in (dg_d5_baseline or {}).get('candidates', [])}
    tg_d5_checks = {c['candidate_id']: c for c in (tg_d5_baseline or {}).get('candidates', [])}
    dgga_checks = {c['candidate_id']: c for c in (dgga_baseline or {}).get('candidates', [])}
    adgga_checks = {c['candidate_id']: c for c in (adgga_baseline or {}).get('candidates', [])}
    smgdg_checks = {c['candidate_id']: c for c in (smgdg_baseline or {}).get('candidates', [])}
    smgdg_ether_checks = {c['candidate_id']: c for c in (smgdg_ether_baseline or {}).get('candidates', [])}
    mg_monoalkyl_checks = {c['candidate_id']: c for c in (mg_monoalkyl_baseline or {}).get('candidates', [])}
    mg_monoalkenyl_checks = {c['candidate_id']: c for c in (mg_monoalkenyl_baseline or {}).get('candidates', [])}
    mg_dlabeled_checks = {c['candidate_id']: c for c in (mg_dlabeled_baseline or {}).get('candidates', [])}
    dg_dlabeled_checks = {c['candidate_id']: c for c in (dg_dlabeled_baseline or {}).get('candidates', [])}
    tg_dlabeled_checks = {c['candidate_id']: c for c in (tg_dlabeled_baseline or {}).get('candidates', [])}
    ps_ether_checks = {c['candidate_id']: c for c in (ps_ether_baseline or {}).get('candidates', [])}
    pg_ether_checks = {c['candidate_id']: c for c in (pg_ether_baseline or {}).get('candidates', [])}
    pi_ether_checks = {c['candidate_id']: c for c in (pi_ether_baseline or {}).get('candidates', [])}
    pa_ether_checks = {c['candidate_id']: c for c in (pa_ether_baseline or {}).get('candidates', [])}
    pip_ether_checks = {c['candidate_id']: c for c in (pip_ether_baseline or {}).get('candidates', [])}
    pip_diacyl_checks = {c['candidate_id']: c for c in (pip_diacyl_baseline or {}).get('candidates', [])}
    pme_peth_ether_checks = {c['candidate_id']: c for c in (pme_peth_ether_baseline or {}).get('candidates', [])}
    pme_peth_diacyl_checks = {c['candidate_id']: c for c in (pme_peth_diacyl_baseline or {}).get('candidates', [])}
    cpa_lbpa_hbmp_checks = {c['candidate_id']: c for c in (cpa_lbpa_hbmp_baseline or {}).get('candidates', [])}
    pim_acyl_checks = {c['candidate_id']: c for c in (pim_acyl_baseline or {}).get('candidates', [])}
    gpnae_cdpdg_checks = {c['candidate_id']: c for c in (gpnae_cdpdg_baseline or {}).get('candidates', [])}
    pe_ether_checks = {c['candidate_id']: c for c in (pe_ether_baseline or {}).get('candidates', [])}
    pc_ether_checks = {c['candidate_id']: c for c in (pc_ether_baseline or {}).get('candidates', [])}
    lyso_checks = {c['candidate_id']: c for c in (lyso_baseline or {}).get('candidates', [])}
    cer_checks = {c['candidate_id']: c for c in (cer_baseline or {}).get('candidates', [])}
    fa_checks = {c['candidate_id']: c for c in (fa_baseline or {}).get('candidates', [])}
    car_checks = {c['candidate_id']: c for c in (car_baseline or {}).get('candidates', [])}
    we_checks = {c['candidate_id']: c for c in (we_baseline or {}).get('candidates', [])}
    fahfa_checks = {c['candidate_id']: c for c in (fahfa_baseline or {}).get('candidates', [])}
    coa_checks = {c['candidate_id']: c for c in (coa_baseline or {}).get('candidates', [])}
    nae_checks = {c['candidate_id']: c for c in (nae_baseline or {}).get('candidates', [])}
    pfaa_checks = {c['candidate_id']: c for c in (pfaa_baseline or {}).get('candidates', [])}
    n_acyl_serotonin_checks = {c['candidate_id']: c for c in (n_acyl_serotonin_baseline or {}).get('candidates', [])}
    nagly_checks = {c['candidate_id']: c for c in (nagly_baseline or {}).get('candidates', [])}
    naglyser_checks = {c['candidate_id']: c for c in (naglyser_baseline or {}).get('candidates', [])}
    naorn_checks = {c['candidate_id']: c for c in (naorn_baseline or {}).get('candidates', [])}
    natau_checks = {c['candidate_id']: c for c in (natau_baseline or {}).get('candidates', [])}
    naphe_checks = {c['candidate_id']: c for c in (naphe_baseline or {}).get('candidates', [])}
    naala_checks = {c['candidate_id']: c for c in (naala_baseline or {}).get('candidates', [])}
    nagln_checks = {c['candidate_id']: c for c in (nagln_baseline or {}).get('candidates', [])}
    ce_checks = {c['candidate_id']: c for c in (ce_baseline or {}).get('candidates', [])}
    mmpe_checks = {c['candidate_id']: c for c in (mmpe_baseline or {}).get('candidates', [])}
    dmpe_checks = {c['candidate_id']: c for c in (dmpe_baseline or {}).get('candidates', [])}
    pc_aldehyde_checks = {c['candidate_id']: c for c in (pc_aldehyde_baseline or {}).get('candidates', [])}
    pc_dlabeled_checks = {c['candidate_id']: c for c in (pc_dlabeled_baseline or {}).get('candidates', [])}
    pe_dlabeled_checks = {c['candidate_id']: c for c in (pe_dlabeled_baseline or {}).get('candidates', [])}
    ps_dlabeled_checks = {c['candidate_id']: c for c in (ps_dlabeled_baseline or {}).get('candidates', [])}
    pg_dlabeled_checks = {c['candidate_id']: c for c in (pg_dlabeled_baseline or {}).get('candidates', [])}
    pa_dlabeled_checks = {c['candidate_id']: c for c in (pa_dlabeled_baseline or {}).get('candidates', [])}
    pi_dlabeled_checks = {c['candidate_id']: c for c in (pi_dlabeled_baseline or {}).get('candidates', [])}
    cl_checks = {c['candidate_id']: c for c in (cl_baseline or {}).get('candidates', [])}
    cl_ether_checks = {c['candidate_id']: c for c in (cl_ether_baseline or {}).get('candidates', [])}
    dap_checks = {c['candidate_id']: c for c in (dap_baseline or {}).get('candidates', [])}
    lipida_checks = {c['candidate_id']: c for c in (lipida_baseline or {}).get('candidates', [])}
    oxfa_checks = {c['candidate_id']: c for c in (oxfa_baseline or {}).get('candidates', [])}
    ox_checks = {c['candidate_id']: c for c in (ox_baseline or {}).get('candidates', [])}
    bisme_pa_checks = {c['candidate_id']: c for c in (bisme_pa_baseline or {}).get('candidates', [])}
    bisme_pe_ps_pg_checks = {c['candidate_id']: c for c in (bisme_pe_ps_pg_baseline or {}).get('candidates', [])}
    biotinyl_pe_checks = {c['candidate_id']: c for c in (biotinyl_pe_baseline or {}).get('candidates', [])}
    mepc_checks = {c['candidate_id']: c for c in (mepc_baseline or {}).get('candidates', [])}
    ba_checks = {c['candidate_id']: c for c in (ba_baseline or {}).get('candidates', [])}
    bae_checks = {c['candidate_id']: c for c in (bae_baseline or {}).get('candidates', [])}
    fs_checks = {c['candidate_id']: c for c in (fs_baseline or {}).get('candidates', [])}
    asg_checks = {c['candidate_id']: c for c in (asg_baseline or {}).get('candidates', [])}
    phos_checks = {c['candidate_id']: c for c in (phos_baseline or {}).get('candidates', [])}
    sulfatide_checks = {c['candidate_id']: c for c in (sulfatide_baseline or {}).get('candidates', [])}
    ganglio_checks = {c['candidate_id']: c for c in (ganglio_baseline or {}).get('candidates', [])}
    lyso_sphingo_checks = {c['candidate_id']: c for c in (lyso_sphingo_baseline or {}).get('candidates', [])}
    special_cer_checks = {c['candidate_id']: c for c in (special_cer_baseline or {}).get('candidates', [])}
    for claim in structure['claims']:
        baseline = (pc_checks.get(claim.get('candidate_id')) or pe_checks.get(claim.get('candidate_id'))
                    or ps_checks.get(claim.get('candidate_id')) or pi_checks.get(claim.get('candidate_id'))
                    or pg_checks.get(claim.get('candidate_id')) or pa_checks.get(claim.get('candidate_id'))
                    or tg_checks.get(claim.get('candidate_id')) or dg_checks.get(claim.get('candidate_id'))
                    or mg_checks.get(claim.get('candidate_id')) or mgdg_checks.get(claim.get('candidate_id'))
                    or mgdg_ether_checks.get(claim.get('candidate_id'))
                    or dgdg_checks.get(claim.get('candidate_id'))
                    or dgdg_ether_checks.get(claim.get('candidate_id'))
                    or sqdg_checks.get(claim.get('candidate_id'))
                    or sl_checks.get(claim.get('candidate_id')) or mgmg_checks.get(claim.get('candidate_id'))
                    or dgmg_checks.get(claim.get('candidate_id'))
                    or sqmg_checks.get(claim.get('candidate_id'))
                    or dg_alkyl_acyl_checks.get(claim.get('candidate_id'))
                    or dg_alkenyl_acyl_checks.get(claim.get('candidate_id'))
                    or dg_ether_checks.get(claim.get('candidate_id'))
                    or tg_alkyl_acyl_checks.get(claim.get('candidate_id'))
                    or tg_alkenyl_acyl_checks.get(claim.get('candidate_id'))
                    or tg_ether_checks.get(claim.get('candidate_id'))
                    or tg_aldehyde_checks.get(claim.get('candidate_id'))
                    or tg_carboxylic_checks.get(claim.get('candidate_id'))
                    or oxtg_oxidized_checks.get(claim.get('candidate_id'))
                    or tg_estolide_checks.get(claim.get('candidate_id'))
                    or dgts_checks.get(claim.get('candidate_id'))
                    or ldgts_checks.get(claim.get('candidate_id'))
                    or dgcc_checks.get(claim.get('candidate_id'))
                    or ldgcc_checks.get(claim.get('candidate_id'))
                    or dgta_checks.get(claim.get('candidate_id'))
                    or ldgta_checks.get(claim.get('candidate_id'))
                    or dg_d5_checks.get(claim.get('candidate_id'))
                    or tg_d5_checks.get(claim.get('candidate_id'))
                    or dgga_checks.get(claim.get('candidate_id'))
                    or adgga_checks.get(claim.get('candidate_id'))
                    or smgdg_checks.get(claim.get('candidate_id'))
                    or smgdg_ether_checks.get(claim.get('candidate_id'))
                    or mg_monoalkyl_checks.get(claim.get('candidate_id'))
                    or mg_monoalkenyl_checks.get(claim.get('candidate_id'))
                    or mg_dlabeled_checks.get(claim.get('candidate_id'))
                    or dg_dlabeled_checks.get(claim.get('candidate_id'))
                    or tg_dlabeled_checks.get(claim.get('candidate_id'))
                    or ps_ether_checks.get(claim.get('candidate_id'))
                    or pg_ether_checks.get(claim.get('candidate_id'))
                    or pi_ether_checks.get(claim.get('candidate_id'))
                    or pa_ether_checks.get(claim.get('candidate_id'))
                    or pip_ether_checks.get(claim.get('candidate_id'))
                    or pip_diacyl_checks.get(claim.get('candidate_id'))
                    or pme_peth_ether_checks.get(claim.get('candidate_id'))
                    or pme_peth_diacyl_checks.get(claim.get('candidate_id'))
                    or cpa_lbpa_hbmp_checks.get(claim.get('candidate_id'))
                    or pim_acyl_checks.get(claim.get('candidate_id'))
                    or gpnae_cdpdg_checks.get(claim.get('candidate_id'))
                    or pe_ether_checks.get(claim.get('candidate_id')) or pc_ether_checks.get(claim.get('candidate_id'))
                    or lyso_checks.get(claim.get('candidate_id')) or cer_checks.get(claim.get('candidate_id'))
                    or fa_checks.get(claim.get('candidate_id')) or car_checks.get(claim.get('candidate_id')) or we_checks.get(claim.get('candidate_id')) or fahfa_checks.get(claim.get('candidate_id')) or coa_checks.get(claim.get('candidate_id')) or nae_checks.get(claim.get('candidate_id')) or pfaa_checks.get(claim.get('candidate_id')) or n_acyl_serotonin_checks.get(claim.get('candidate_id')) or nagly_checks.get(claim.get('candidate_id')) or naglyser_checks.get(claim.get('candidate_id')) or naorn_checks.get(claim.get('candidate_id')) or natau_checks.get(claim.get('candidate_id')) or naphe_checks.get(claim.get('candidate_id')) or naala_checks.get(claim.get('candidate_id')) or nagln_checks.get(claim.get('candidate_id')) or ce_checks.get(claim.get('candidate_id'))
                    or mmpe_checks.get(claim.get('candidate_id')) or dmpe_checks.get(claim.get('candidate_id'))
                    or pc_aldehyde_checks.get(claim.get('candidate_id'))
                    or pc_dlabeled_checks.get(claim.get('candidate_id'))
                    or pe_dlabeled_checks.get(claim.get('candidate_id'))
                    or ps_dlabeled_checks.get(claim.get('candidate_id'))
                    or pg_dlabeled_checks.get(claim.get('candidate_id'))
                    or pa_dlabeled_checks.get(claim.get('candidate_id'))
                    or pi_dlabeled_checks.get(claim.get('candidate_id'))
                    or cl_checks.get(claim.get('candidate_id'))
                    or cl_ether_checks.get(claim.get('candidate_id'))
                    or dap_checks.get(claim.get('candidate_id')) or lipida_checks.get(claim.get('candidate_id'))
                    or oxfa_checks.get(claim.get('candidate_id'))
                    or ox_checks.get(claim.get('candidate_id'))
                    or bisme_pa_checks.get(claim.get('candidate_id'))
                    or bisme_pe_ps_pg_checks.get(claim.get('candidate_id'))
                    or biotinyl_pe_checks.get(claim.get('candidate_id'))
                    or mepc_checks.get(claim.get('candidate_id'))
                    or ba_checks.get(claim.get('candidate_id'))
                    or bae_checks.get(claim.get('candidate_id'))
                    or fs_checks.get(claim.get('candidate_id'))
                    or asg_checks.get(claim.get('candidate_id'))
                    or phos_checks.get(claim.get('candidate_id'))
                    or sulfatide_checks.get(claim.get('candidate_id'))
                    or ganglio_checks.get(claim.get('candidate_id'))
                    or lyso_sphingo_checks.get(claim.get('candidate_id'))
                    or special_cer_checks.get(claim.get('candidate_id')))
        role = {'chain_composition': 'unordered_chain_composition', 'sum_composition': 'sum_composition'}.get(claim.get('role'))
        if baseline and baseline['method_coverage'] == 'covered' and role and claim.get('accepted'):
            level = baseline['structure_levels'][role]
            if level['status'] not in ('supported', 'supported_conditionally'):
                claim_cls = baseline.get('class_key', 'Lipid')
                claim.update(accepted=False, status='unresolved',
                             reason_codes=sorted(set(claim.get('reason_codes', []) + [f'{claim_cls}_method_level_not_supported'])))
    saved_assessments={a['candidate_id']:a for a in package.get('assessments',[])}
    saved_support=checked_support(package,[by_id[cid] for cid in ids],saved_assessments)
    saved_matches={m['match_id']:m for m in package.get('matches',[])}
    audit={**legacy,'legacy_claims':legacy,'structure_claims':structure,'claims_version':requested.claims_version,
        'legacy_validation_scope':legacy.get('validation_scope','local_reviewed_role'),
        'structure_validation_scope':structure.get('validation_scope','specific_value_and_combination'),
        'validation_scope':'specific_value_and_combination' if requested.claims_version==2 else 'local_reviewed_role',
        'interpretation':('v2 逐条核对具体结构值、候选关联、实验适用性及支持该值的证据组合；通过只适用于所列层级和具体值，不确认唯一结构。'
            '旧版 claims 的局部角色检查在 legacy_claims 中独立保留。' if requested.claims_version==2 else legacy.get('interpretation')),
        'unique_structure_confirmed':False}
    focus=requested.focus or question_focus(requested.question)
    rows=profile.get('evidence_rows',[])
    comparison=profile.get('comparison')
    observation_comparison=compare(package,ids) if len(ids)>1 else None
    if 'mixed_spectrum' in focus and not profile.get('mixed_spectrum') and sid and callable(getattr(service,'inspect_mixture',None)):
        profile={**profile,'mixed_spectrum':service.inspect_mixture(requested.project_id,requested.result_id,
            requested.feature_id,sid,candidate_ids=ids or None)}
    answers=[]
    lines=['## 脂质候选证据复核','',safe_text(requested.question),'','### 针对问题的回答','']
    roles={**FOCUS_ROLES,'sum_composition':'sum_composition'}
    for topic in focus:
        if topic in roles:
            for candidate in candidates:
                role=roles[topic];support=candidate.get('structure_support',{}).get(role,{})
                text=scientific_sentence(candidate,role)
                refs=support.get('evidence_ids',[])
                pc_candidate=pc_checks.get(candidate['candidate_id'])
                pc_role={'class':'class','sum_composition':'sum_composition','chain_composition':'unordered_chain_composition'}.get(role)
                if pc_candidate and pc_role:
                    level=pc_candidate['structure_levels'][pc_role]
                    pc_labels={'supported_conditionally':'在候选类别与离子形式条件下支持',
                        'supported':'支持','partial':'仅部分支持','unconfirmed':'未确认',
                        'contradicted':'存在矛盾','method_not_covered':'PC方法未覆盖'}
                    text='PC方法'+pc_labels[level['status']]+'；记录值：'+display_value(level['value'])+'。未确认的记录值仅作为候选假设。'
                    refs=level['evidence_ids']
                related=[r for r in rows if any(i.get('candidate_id')==candidate['candidate_id'] for i in r.get('interpretations',[]))]
                checked_refs=saved_support.get(candidate['candidate_id'],{}).get(role,[])
                checked_peaks={saved_matches[ref].get('peak_id') for ref in checked_refs if ref in saved_matches and saved_matches[ref].get('peak_id')}
                answer={'focus':topic,'candidate_id':candidate['candidate_id'],'text':text,'evidence_ids':refs,
                    'counts':{'observed_peaks':len(related),'reviewed_role_peaks':len(checked_peaks),
                        'specific_support_evidence_peaks':len(set(refs))},'validation_scope':'specific_value_and_combination'}
                answers.append(answer);lines.extend([f"**{FOCUS_LABELS[topic]}** · {safe_text(candidate['name'])}：{safe_text(text)}",''])
        elif topic=='matched_fragments':
            text=f"所选候选共涉及 {len(rows)} 个去重观测峰。每个峰保留全部候选和规则解释，多别名不重复计数。"
            answers.append({'focus':topic,'candidate_id':None,'text':text,'evidence_ids':[]});lines.extend([text,''])
        elif topic=='candidate_comparison':
            text=(comparison or {}).get('explanation') or (comparison or {}).get('summary')
            if not isinstance(text,str): text='以下比较只覆盖本次所选候选；独有匹配不是通用化学特异性。' if len(ids)>1 else '当前不足两个候选，不能进行候选之间的比较。'
            answers.append({'focus':topic,'candidate_id':None,'text':text,'evidence_ids':[]});lines.extend([safe_text(text),''])
        elif topic=='mixed_spectrum':
            mixed=profile.get('mixed_spectrum',{})
            text=mixed.get('explanation') or mixed.get('summary') or '混合谱来源需结合隔离窗口、邻近前体及色谱证据核实；仅凭异类头基峰不能确认污染或拆分谱图。'
            if not isinstance(text,str): text='混合谱检查记录见本报告证据档案；当前不据头基峰自动删除匹配。'
            if mixed.get('phosphocholine_related_peaks'):
                text+=f" 当前记录 {len(mixed['phosphocholine_related_peaks'])} 个磷酸胆碱相关质量峰；它们不专属于 PC。"
            window=mixed.get('precursor_window_summary') or {}
            unassigned=window.get('additional_unassigned_signal_count',window.get('unassigned_other_signal_count'))
            if isinstance(unassigned,int) and not isinstance(unassigned,bool) and unassigned>=0:
                text+=f" 隔离窗口内另有 {unassigned} 个未归属 MS1 信号；该计数不确认某个 MS2 峰的来源。"
            text+=' '+' '.join(acquisition_sentences(mixed,spectrum))
            answers.append({'focus':topic,'candidate_id':None,'text':text,'evidence_ids':[]});lines.extend([safe_text(text),''])
        elif topic=='experimental_context':
            text='候选离子形式与实验输入加合物分别记录；未提供实验条件时保留未确定。'
            if context is not None: text+='本次补充条件来自复核请求，不能改写成原始采集事实。'
            answers.append({'focus':topic,'candidate_id':None,'text':text,'evidence_ids':[]});lines.extend([text,''])
    if not candidates: lines.extend(['所选谱图没有保存候选，本次没有候选层面的结构结论。',''])
    if sid is None: lines.extend(['当前特征没有保存 MS2 谱图，不能提供碎片层面的结构判断。',''])
    lines.extend(['### 输入与候选','',f"前体 m/z：{number(feature.get('precursor_mz'),6)}。",
        f"实验输入极性：{safe_text(spectrum.get('polarity') or '未提供')}；实验输入加合物：{safe_text(spectrum.get('adduct') or '未提供')}。",''])
    if context is not None:
        declared={'performed':'声明已衍生化','not_performed':'声明未衍生化','unknown':'衍生化情况未知'}[context['derivatization']]
        details=[context[key] for key in ('method','name','source','isotope_label') if context.get(key)]
        lines.extend(['审查时提供的实验背景：'+safe_text('；'.join([declared]+details))+'。此声明不构成方法验证。',''])
    lines.extend(['| 候选 | 候选离子形式 | 原引擎分数 | 实验适用性 |','| --- | --- | ---: | --- |'])
    for c in candidates:
        applicability=c.get('applicability',{}).get('status','unknown')
        labels={'applicable':'记录条件符合','unknown':'条件待核实','not_applicable':'记录条件不适用'}
        display=(c.get('ion_form') or {}).get('display') or c.get('adduct') or '未记录'
        lines.append(f"| {safe_text(c['name'])} | {safe_text(display)} | {number(c.get('score'),6)} | {labels.get(applicability,'条件待核实')} |")
    lines.extend(['','候选名称和分数保留引擎结果。候选离子形式是匹配假设，不等于实验输入已经确认。实验条件待核实或不适用者，不作为已确认鉴定。',''])
    ion_explanations=ion_form_explanations(candidates)
    for explanation in ion_explanations:
        lines.extend([safe_text('、'.join(explanation['candidate_names']))+'：'+safe_text(explanation['text']),''])
    if candidates:
        if pc_baseline:
            lines.extend(['### PC 方法逐层复核', '',
                          '以下结论由PC程序读取已保存的匹配证据生成。高层未确认不清空低层支持；复核不改写引擎排序。', '',
                          '| 候选 | 类别 | 总组成 | 无序链组成 |', '| --- | --- | --- | --- |'])
            labels={'supported_conditionally':'条件性支持','supported':'支持','partial':'部分支持',
                    'unconfirmed':'未确认','contradicted':'存在矛盾','method_not_covered':'方法未覆盖'}
            for candidate in pc_baseline['candidates']:
                levels=candidate['structure_levels']
                cells=[labels[levels[role]['status']]+'：'+display_value(levels[role]['value'])
                       for role in ('class','sum_composition','unordered_chain_composition')]
                lines.append('| '+safe_text(candidate.get('name') or candidate['candidate_id'])+' | '+' | '.join(safe_text(cell) for cell in cells)+' |')
            lines.extend(['', 'R1/R2为规则计算变量；本方法不确认sn位点、双键位置或构型。前体相容但没有类别证据的结果仅保留为候选假设。', ''])
        if pc_baseline:
            lines.extend(['通用证据档案中的规则相容性和链关联如下；PC最终可报告层级以上方PC方法门控结果为准。', ''])
        lines.extend(['### 结构支持层级','','| 候选 | 类别 | 总组成 | 链组成 | sn 位点 | 双键位置 | 双键构型 |','| --- | --- | --- | --- | --- | --- | --- |'])
        for c in candidates:
            states=[]
            for role in ROLE_LABELS:
                s=c.get('structure_support',{}).get(role,{})
                states.append(safe_text(SUPPORT_LABELS.get(s.get('status','unresolved'),'程序未作该层级确认')+'：'+display_value(s.get('value'))))
            lines.append('| '+safe_text(c['name'])+' | '+' | '.join(states)+' |')
        lines.extend(['','直接观测与组成推导分别保留在下方解释中；同一观测峰不能作为多份独立证据。',''])
        for c in candidates:
            entries=c.get('chain_evidence',[])
            if entries:
                labels=[f"{entry.get('site','')}={display_value(entry.get('value'))}：{ORIGIN_LABELS.get(entry.get('origin'),'规则关联')}" for entry in entries]
                lines.extend([safe_text(c['name'])+'：'+safe_text('；'.join(labels))+'。',''])
    if comparison and comparison.get('pairs'):
        lines.extend(['### 候选区别',''])
        labels={'tied_observed_evidence':'观测峰和当前规则解释未区分这两个候选',
            'shared_peaks_with_different_structural_interpretations':'观测峰相同，结构解释不同，不能仅按峰数判断',
            'different_evidence_requires_structural_interpretation':'匹配证据不同，当前未给出足以确定偏好的结构判断',
            'no_applicable_observed_evidence':'当前没有可适用的观测证据'}
        for pair in comparison['pairs']:
            names=' 与 '.join(by_id.get(cid,{}).get('name',cid) for cid in pair.get('candidate_ids',[]))
            preferred=pair.get('preferred_candidate_id')
            if preferred:
                dimensions='、'.join({'experimental_applicability':'实验适用性','chain_composition':'链组成'}.get(role,role) for role in pair.get('better_supported_at',[]))
                judgment=f"{by_id.get(preferred,{}).get('name',preferred)} 在{dimensions}维度有更多支持"
            else: judgment=labels.get(pair.get('assessment'),'程序尚未给出候选偏好')
            lines.extend([safe_text(names)+'：'+safe_text(judgment)+'。',''])
            detail=[f"{by_id.get(c['candidate_id'],{}).get('name',c['candidate_id'])} 独有观测峰 {c.get('exclusive_peak_count',0)} 个" for c in pair.get('candidates',[])]
            lines.extend([f"共同观测峰 {len(pair.get('shared_evidence_ids',[]))} 个；"+safe_text('；'.join(detail))+'。',''])
        lines.extend(['偏好仅覆盖所选候选和上述判断维度，原引擎分数及排序保持原值。',''])
    if observation_comparison:
        lines.extend([f"所选候选共有 {observation_comparison['shared_peak_count']} 个匹配观测峰。",''])
        for c in observation_comparison['candidates']:
            lines.extend([safe_text(c['name'])+f"：独有匹配观测峰：{c['unique_peak_count']} 个；部分共享峰：{c['partially_shared_peak_count']} 个。",''])
    lines.extend(['### 观测峰证据表','','| 观测 m/z | 相对强度 % | 解释条数 |','| ---: | ---: | ---: |'])
    shown=sorted(rows,key=lambda r:-(r.get('intensity') or 0))[:20]
    for row in shown:
        relative=row.get('relative_intensity')
        percent=relative*100 if isinstance(relative,(int,float)) and not isinstance(relative,bool) else None
        lines.append(f"| {number(row.get('observed_mz'))} | {number(percent,2)} | {len(row.get('interpretations',[]))} |")
    lines.extend(['',f"共 {len(rows)} 个观测峰；正文展示强度最高的 {len(shown)} 个，完整档案保留全部峰和全部解释。",''])
    for row in shown:
        lines.extend([f"<details><summary>m/z {number(row.get('observed_mz'))}：查看候选与规则解释</summary>",'',
            '| 候选 | 规则产物 | 理论 m/z | 误差 ppm | 碎片意义 | 保留 / 丢失 / 继承位置 | 结构贡献 |',
            '| --- | --- | ---: | ---: | --- | --- | --- |'])
        for interpretation in row.get('interpretations',[]):
            c=by_id.get(interpretation.get('candidate_id'),{})
            semantic=interpretation.get('semantic',{})
            kinds='、'.join(FRAGMENT_LABELS.get(t,t) for t in semantic.get('fragment_types',[])) or '含义待解释'
            sites='保留 '+','.join(semantic.get('retained_sites',[]))+'；丢失 '+','.join(semantic.get('lost_sites',[]))+'；继承 '+','.join(semantic.get('inherited_sites',[]))
            contributions=[]
            for contribution in interpretation.get('structure_contributions',[]):
                role=ROLE_LABELS.get(contribution.get('role'),contribution.get('role',''))
                origin=ORIGIN_LABELS.get(contribution.get('origin'),'规则关联')
                contributions.append(f"{role} {display_value(contribution.get('value'))}（{origin}）")
            if not interpretation.get('identity_valid',False): kinds+='；规则身份未通过核对'
            lines.append(f"| {safe_text(c.get('name',interpretation.get('candidate_id','')))} | {safe_text(interpretation.get('product_key',''))} | {number(interpretation.get('theoretical_mz'))} | {number(interpretation.get('ppm_error'),2)} | {safe_text(kinds)} | {safe_text(sites)} | {safe_text('；'.join(contributions) or '无具体结构值贡献')} |")
        lines.extend(['','</details>',''])
    quant=[q for q in package.get('quantification',[]) if q.get('feature_id')==feature['feature_id']]
    if quant:
        from collections import Counter
        counts=Counter(q.get('status') for q in quant)
        lines.extend(['### 样本来源','',f"实测 {counts['detected']}；补峰 {counts['gap_filled']}；缺失 {counts['missing']}。代表谱证据不能解释为每个样本均获得相同 MS2 证据。",''])
    rejected=sum(not claim.get('accepted',False) for claim in legacy.get('claims',[]))+sum(not claim.get('accepted',False) for claim in structure.get('claims',[]))
    if rejected: lines.extend([f'{rejected} 条请求结论未通过程序检查，不作为已支持结论。',''])
    if requested.claims_version==2:
        lines.extend(['具体结构结论检查核对所列值及其证据组合；通过只支持对应层级和具体值，不能解释为唯一结构确认。旧版局部角色检查单独保留。',''])
    query_summaries=[]
    for qid in requested.query_ids:
        with service.store.connection() as db: saved=db.execute('SELECT request FROM queries WHERE id=?',(qid,)).fetchone()
        if not saved: raise ValueError('unknown review query')
        query=json.loads(saved[0]);query.update(limit=1,offset=0)
        result=service.query_results(query)
        query_summaries.append({'query_id':qid,'verification_query_id':result['query_id'],'total':result['total'],
            'scope':{k:query.get(k) for k in ('project_id','result_id','candidate_scope','evidence_scope')}})
        lines.extend([f"保存时重新核对项目查询 {safe_text(qid)}：{result['total']} 个特征符合原条件。",''])
    artifacts=[]
    for aid in requested.artifact_ids:
        with service.store.connection() as db: artifact=db.execute('SELECT media_type,data FROM artifacts WHERE id=?',(aid,)).fetchone()
        if not artifact: raise ValueError('unknown review artifact')
        artifacts.append({'asset_id':aid,'media_type':artifact['media_type'],'metadata':json.loads(artifact['data'])})
    profile_artifacts=profile.get('profile_artifacts',[])
    if isinstance(profile_artifacts,dict): profile_artifacts=[{'format':key,**value} if isinstance(value,dict) else {'format':key,'asset_id':value} for key,value in profile_artifacts.items()]
    if artifacts or profile_artifacts:
        lines.extend(['### 完整证据与图件',''])
        for artifact in profile_artifacts+artifacts:
            aid=artifact.get('asset_id')
            url=artifact.get('url') or ('/lipidexplorer/assets/'+aid if aid else None)
            if url: lines.extend([f"[{safe_text(artifact.get('label') or artifact.get('format') or '查看图件或完整证据')} ]({url})",''])
    review_id=identifier('review');markdown='\n'.join(lines)
    report={'review_id':review_id,'created_at':now(),'result_id':requested.result_id,'project_id':requested.project_id,
        'feature_id':feature['feature_id'],'spectrum_id':sid,'candidate_ids':ids,'question':requested.question,
        'query_ids':requested.query_ids,'artifact_ids':requested.artifact_ids,'claim_checks':audit,'comparison':comparison,
        'observed_peak_comparison':observation_comparison,'pc_method_baseline':pc_baseline,'pe_method_baseline':pe_baseline,'ps_method_baseline':ps_baseline,'pi_method_baseline':pi_baseline,'pg_method_baseline':pg_baseline,'pa_method_baseline':pa_baseline,
        'car_method_baseline':car_baseline,
        'we_method_baseline':we_baseline,
        'fahfa_method_baseline':fahfa_baseline,
        'coa_method_baseline':coa_baseline,
        'nae_method_baseline':nae_baseline,
        'pfaa_method_baseline':pfaa_baseline,
        'n_acyl_serotonin_method_baseline':n_acyl_serotonin_baseline,
        'nagly_method_baseline':nagly_baseline,
        'naglyser_method_baseline':naglyser_baseline,
        'naorn_method_baseline':naorn_baseline,
        'natau_method_baseline':natau_baseline,
        'naphe_method_baseline':naphe_baseline,
        'naala_method_baseline':naala_baseline,
        'nagln_method_baseline':nagln_baseline,
        'ox_method_baseline':ox_baseline,
        'focus':focus,'focus_source':'explicit' if requested.focus else 'question_keywords','focus_answers':answers,
        'queries':query_summaries,'artifacts':artifacts,'profile_artifacts':profile_artifacts,
        'evidence_profile':profile,'experimental_context_override':context,'ion_form_explanations':ion_explanations,
        'markdown':markdown,'assessment_version':profile.get('version','1.0'),'report_version':PROFILE_REPORT_VERSION,
        'library':package.get('library',{}),'scope':{**scope,'candidate_ids':ids,'collision_energy':spectrum.get('collision_energy')},
        'model_metadata':requested.model_metadata,'source':'program_rendered_evidence'}
    path=service.store.root/'reviews'/(review_id+'.json');atomic_json(path,report)
    with service.store.connection() as db:
        db.execute('INSERT INTO reviews VALUES(?,?,?,?,?,?)',(review_id,requested.project_id,requested.result_id,feature['feature_id'],str(path),now()))
        aid=identifier('asset');db.execute('INSERT INTO artifacts VALUES(?,?,?,?,?)',(aid,None,str(path),'application/json',encode({'review_id':review_id,'project_id':requested.project_id})))
    return {'review_id':review_id,'markdown':markdown,'asset_id':aid,'claim_checks':audit,
        'pc_method_baseline':pc_baseline,
        'assessment_version':profile.get('version','1.0'),'report_version':PROFILE_REPORT_VERSION,'profile_artifacts':profile_artifacts}
