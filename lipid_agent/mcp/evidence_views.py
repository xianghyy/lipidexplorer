"""Small, explicit Agent views; the saved scientific package stays complete."""
from __future__ import annotations

import json

MAX_RESPONSE_BYTES=48*1024
MAX_TEXT_CHARS=800
MATCH_FIELDS=('match_id','candidate_id','spectrum_id','feature_id','peak_id','annotation_id',
    'rule_local_index','product_local_index','target_ordinal','peak_index','product_key',
    'observed_mz','theoretical_mz','ppm_error','intensity','identity_source')
CANDIDATE_FIELDS=('candidate_id','feature_id','spectrum_id','rank','name','display_name','class_key',
    'adduct','charge','score','grade','matched_ions','total_theoretical_ions','rule_local_index',
    'formula','precursor_mz','precursor_ppm_error','variables_sub_key','variables_modifications')
FEATURE_FIELDS=('feature_id','project_id','result_id','sample_id','peak_id','precursor_mz','rt','area',
    'height','signal_to_noise','status','primary_spectrum_id','top_candidate_id','candidate_count',
    'class_key','top_name','score')

def pick(value, fields):
    return {key:value[key] for key in fields if key in value}

def assessment_view(value):
    result=pick(value,('assessment_id','candidate_id','spectrum_id','version','match_relation_count',
        'unique_observed_peak_count','structure_support','limitations'))
    for key in ('fragment_groups','reviewed_support'):
        groups=value.get(key,{})
        result[key]={k:refs[:20] for k,refs in groups.items()}
        result[key+'_counts']={k:len(refs) for k,refs in groups.items()}
        result[key+'_references_truncated']=any(len(refs)>20 for refs in groups.values())
    result['validation_scope']='local_reviewed_role'
    result['unique_structure_confirmed']=False
    return result

def annotation_view(value):
    result=pick(value,('annotation_id','rule_local_index','product_local_index','class_key','library_sha256',
        'proposed_tags','reviewed_tags','support_roles','review_status','review_basis','applicability',
        'review_version','taxonomy_version','calculation_chain_refs','chain_ref_meaning'))
    # Preserve exact rule metadata, rather than candidate SMILES or an engine snapshot.
    result['effective_attributes']=value.get('effective_attributes',{})
    result['raw_attributes']=value.get('raw_attributes')
    return result

def bounded_response(value, recovery):
    """A byte bound is not a tokenizer-specific input or task token budget."""
    truncations=[]
    def visit(item,path=''):
        if isinstance(item,str) and len(item)>MAX_TEXT_CHARS:
            truncations.append({'field':path,'total_chars':len(item),'shown_chars':MAX_TEXT_CHARS})
            return item[:MAX_TEXT_CHARS]
        if isinstance(item,list):
            if len(item)>100: truncations.append({'field':path,'total':len(item),'shown':100})
            return [visit(child,f'{path}/{i}') for i,child in enumerate(item[:100])]
        if isinstance(item,dict): return {k:visit(v,f'{path}/{k}') for k,v in item.items()}
        return item
    result=visit(value)
    bounds={'version':'1.0','max_utf8_bytes':MAX_RESPONSE_BYTES,'truncated':bool(truncations),
        'truncation_count':len(truncations),'truncated_fields':truncations[:20],
        'recovery':recovery,
        'interpretation':'分页和省略仅影响本次工具返回；总数来自保存数据。截断表达式不可用作完整规则解释。'}
    result['response_bounds']=bounds
    size=lambda:len(json.dumps(result,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode('utf8'))
    if size()>MAX_RESPONSE_BYTES:
        # Never silently return the beginning of an oversized evidence response as a complete answer.
        result={'evidence_available':False,'scope':recovery,'response_bounds':{
            'version':'1.0','max_utf8_bytes':MAX_RESPONSE_BYTES,'truncated':True,
            'reason':'evidence_response_too_large','recovery':'Repeat the evidence read with limit=1 and candidate_limit=1; use export for complete data.'}}
    result['response_bounds']['utf8_bytes']=0
    for _ in range(3): result['response_bounds']['utf8_bytes']=size()
    return result

def feature_view(detail):
    result=pick(detail,('selected_spectrum_id','spectrum_total','next_spectrum_offset','candidate_scope',
        'candidate_offset','candidate_total','spectrum_candidate_total','next_candidate_offset',
        'match_offset','match_total','match_scope_candidate_ids','next_match_offset',
        'quantification_total','quantification_status_counts','available_trace_total'))
    result['feature']=pick(detail['feature'],FEATURE_FIELDS)
    spectrum_fields=('spectrum_id','collision_energy','source_file_id','source_peak_id',
        'is_primary','input_provided','spectrum_kind','polarity','adduct')
    result['spectra']=[pick(s,spectrum_fields) for s in detail.get('spectra',[])]
    result['selected_spectrum']=pick(detail.get('selected_spectrum') or {},spectrum_fields)
    result['library']=pick(detail.get('library',{}),('sha256','product_count','rule_count','version'))
    method=detail.get('method',{})
    result['method_summary']={'processing':pick(method.get('processing',{}),('acquisition_type','ion_mode')),
        'identification':pick(method.get('identification',{}),('precursor_tol_ppm','precursor_search_tol_ppm','product_tol_ppm'))}
    result['candidates']=[pick(c,CANDIDATE_FIELDS) for c in detail.get('candidates',[])]
    result['assessments']=[assessment_view(a) for a in detail.get('assessments',[])]
    result['matches']=[pick(m,MATCH_FIELDS) for m in detail.get('matches',[])]
    result['fragment_annotations']=[annotation_view(a) for a in detail.get('fragment_annotations',[])]
    for key in ('quantification','available_traces'):
        rows=detail.get(key,[])
        result[key]=rows[:20];result[key+'_returned_total']=len(rows)
        result[key+'_truncated']=len(rows)>20
    result['shown']={k:len(result[k]) for k in ('spectra','candidates','matches','assessments','fragment_annotations')}
    result['page_note']='候选、审核与匹配使用相同候选页；match_total 是该页候选的匹配总数。语义角色引用最多显示 20 个，各组完整总数另列。样本完整数据通过导出读取。'
    f=result['feature']
    return bounded_response(result,{'tool':'lipid_get_feature','project_id':f.get('project_id'),
        'result_id':f.get('result_id'),'feature_id':f['feature_id'],'spectrum_id':detail['selected_spectrum_id'],
        'next_match_offset':detail.get('next_match_offset'),'next_candidate_offset':detail.get('next_candidate_offset'),
        'next_spectrum_offset':detail.get('next_spectrum_offset')})

def comparison_view(detail, result_id):
    result=pick(detail,('spectrum_id','feature_id','shared_peak_count','distinct_match_scope','exclusive_match_scope','limitations',
        'structural_comparison','profile_scope','profile_artifacts'))
    result['shared_peak_ids']=detail.get('shared_peak_ids',[])[:20]
    result['shared_peak_ids_shown']=len(result['shared_peak_ids'])
    result['candidates']=[]
    for candidate in detail['candidates']:
        row=pick(candidate,('candidate_id','name','score','unique_peak_count','partially_shared_peak_count',
            'unresolved_match_count'))
        for key in ('unique_peak_ids','partially_shared_peak_ids'):
            row[key]=candidate.get(key,[])[:20];row[key+'_shown']=len(row[key])
        for key in ('distinct_matches','exclusive_matches','partially_shared_matches'):
            fields=('match_id','peak_id','candidate_id') if key=='distinct_matches' else MATCH_FIELDS
            row[key]=[pick(m,fields) for m in candidate.get(key,[])[:8]]
            row[key+'_total']=candidate.get(key+'_total',len(candidate.get(key,[])))
            row[key+'_shown']=len(row[key])
        row['assessment']=assessment_view(candidate['assessment']) if candidate.get('assessment') else None
        row['detail_ref']={'tool':'lipid_get_feature','feature_id':detail['feature_id'],
            'result_id':result_id,'spectrum_id':detail['spectrum_id'],'candidate_ids':[candidate['candidate_id']]}
        result['candidates'].append(row)
    return bounded_response(result,{'tool':'lipid_get_feature','feature_id':detail['feature_id'],'result_id':result_id,'spectrum_id':detail['spectrum_id'],
        'candidate_ids':[c['candidate_id'] for c in detail['candidates']]})

def evidence_profile_view(profile, offset=0, limit=12):
    """Paginate physical peaks, preserving alias counts and complete export refs."""
    result=pick(profile,('version','semantic_version','scope','candidate_ids','conditions','comparison_limits',
        'comparison','profile_artifacts','experimental_context_provenance','source_archive_sha256',
        'counts','limitations','library_source','gate_audit'))
    conditions=profile.get('conditions', [])
    result['conditions']=conditions[:12]
    result['condition_total']=len(conditions)
    result['conditions_truncated']=len(conditions)>12
    gate=profile.get('gate_audit') or {}
    if gate:
        result['gate_audit']=pick(gate,('version','scope','saved_evaluated_scope','search_and_output_settings',
            'missing_discarded_candidate_diagnostics','limitations'))
        result['gate_audit']['candidates']=[]
        for source in gate.get('candidates', []):
            item=pick(source,('candidate_id','status','summary'))
            checks=source.get('conditions', [])
            item.update(conditions=checks[:8],condition_total=len(checks),conditions_truncated=len(checks)>8)
            result['gate_audit']['candidates'].append(item)
    result['candidates']=[]
    for source in profile.get('candidates', []):
        row=pick(source,('candidate_id','name','class_key','adduct','rank','score','grade','rule_local_index',
            'chain_bindings','binding_source','modifications','chain_evidence','structure_support',
            'applicability','ion_form','precursor_agreement','headgroup_families'))
        components=source.get('score_components') or {}
        row['recorded_score_summary']=pick(components,('id_score','total_score','final_score',
            'intensity_fraction','intensity_score','precursor_ppm_error','precursor_theoretical_mz','precursor_weight'))
        row['rule_context']=pick(source.get('rule_context',{}),('group','tname','subclass_key','subclass_name','adducts'))
        result['candidates'].append(row)
    rows=profile.get('evidence_rows', [])
    result['evidence_total']=len(rows)
    result['evidence_offset']=offset
    result['evidence_rows']=[]
    for source in rows[offset:offset+limit]:
        row={k:v for k,v in source.items() if k!='interpretations'}
        aliases=source.get('interpretations', [])
        row.update(interpretations=aliases[:12], interpretation_total=len(aliases),
            interpretations_truncated=len(aliases)>12)
        result['evidence_rows'].append(row)
    result['next_evidence_offset']=offset+limit if offset+limit<len(rows) else None
    scope=profile.get('scope', {})
    result['scope_note']='每行是一条观测峰；同峰所有规则解释保存在完整 JSON/CSV。结构结论需引用 evidence_id 并验证具体值。'
    return bounded_response(result, {'tool':'lipid_get_evidence_profile', **scope,
        'candidate_ids':profile.get('candidate_ids'), 'offset':result['next_evidence_offset'],
        'full_exports':profile.get('profile_artifacts', [])})
