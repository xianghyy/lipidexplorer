from .provenance import digest_json

def build_evidence(run_id, record, result, manifest, session_id=None):
    rows=[]
    score_components={}
    for rank,c in enumerate(result.get('results',[]),1):
        cid=c.get('candidate_id') or c.get('class_keyID') or f"{c.get('class_key')}|{c.get('name')}|{c.get('adduct')}"
        c['candidate_id']=cid; c['rank']=rank
        score_components[cid] = {
            'raw_score': c.get('raw_score', c.get('final_score', c.get('score', 0))),
            **(((c.get('details') or {}).get('scoring') or {})),
        }
        rule_products = ((c.get('details') or {}).get('rule') or {}).get('product_ions') or []
        product_indices = {}
        for product_index, product in enumerate(rule_products):
            product_indices.setdefault(product.get('product_key'), []).append((product_index, product))
        for i,m in enumerate((c.get('details') or {}).get('matched',[])):
            product_key = m.get('product_key')
            candidates = product_indices.get(product_key, [])
            exact_index = m.get('product_local_index')
            if isinstance(exact_index, int) and 0 <= exact_index < len(rule_products):
                product_local_index, product = exact_index, rule_products[exact_index]
            elif len(candidates) == 1:
                product_local_index, product = candidates[0]
            else:
                product_local_index, product = None, {}
            from .analysis.semantics import semantic_proposal
            rows.append({
                'evidence_id':f'ev_{rank:04d}_{i:04d}',
                'candidate_id':cid,
                'product_key':product_key,
                'rule_local_index':(c.get('details') or {}).get('rule_local_index'),
                'product_local_index':product_local_index,
                'category':product.get('category'),
                'level':product.get('level'),
                'theoretical_mz':m.get('theoretical_mz'),
                'observed_mz':m.get('observed_mz'),
                'ppm_error':m.get('ppm_error'),
                'intensity':m.get('intensity'),
                'peak_index':m.get('peak_index'),
                'target_ordinal': m.get('target_ordinal'),
                'expression': product.get('expression'),
                'parent_key': product.get('parent_key'),
                'ion_filter': product.get('ion_filter'),
                'proposed_tags': semantic_proposal(product, c.get('class_key', '')),
                'support_roles': [],
                'review_status': 'unreviewed',
            })
    snapshot={'run_id':run_id,'record_id':record.record_id,'session_id':session_id,'input':{'precursor_mz':record.precursor_mz,'polarity':record.polarity,'peak_count':len(record.ms2)},'engine':manifest,'candidates':[{'candidate_id':c['candidate_id'],'rank':c['rank'],'score':c.get('final_score',0),'raw_score':c.get('raw_score',c.get('final_score',0)),'csa_key':c.get('csa_key')} for c in result.get('results',[])],'matches':rows,'score_components':score_components,'claim_limits':['double_bond_position_not_supported','sn_position_not_supported'],'snapshot_sha256':None}
    snapshot['snapshot_sha256']=digest_json({k:v for k,v in snapshot.items() if k!='snapshot_sha256'})
    return snapshot
