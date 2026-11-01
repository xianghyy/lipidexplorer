from .claim_gate import ClaimGate

def audit_default_claims(evidence):
    top = (evidence.get('candidates') or [None])[0]
    top_id = top.get('candidate_id') if top else None
    evidence_ids = [
        match.get('evidence_id')
        for match in evidence.get('matches', [])
        if top_id and match.get('candidate_id') == top_id and match.get('evidence_id')
    ]
    supported = bool(evidence_ids)
    claims=[]
    for typ,text in [('class','候选类别由规则库和 MS2 证据支持'),('adduct','加合物由前体和规则证据支持'),('sn_position','确认 sn 位点'),('double_bond_position','确认双键位置')]:
        claims.append({
            'claim_id':'claim_'+typ,
            'claim_type':typ,
            'candidate_id': top_id,
            'text':text,
            'evidence_ids':evidence_ids if typ in ('class','adduct') else [],
            'supported_level':'candidate_evidence' if supported and typ in ('class','adduct') else 'none',
            'reason':'Evidence supports this candidate path; it does not by itself establish a unique identification.' if supported and typ in ('class','adduct') else None,
            'decision':'PARTIALLY_SUPPORTED' if supported and typ in ('class','adduct') else 'UNKNOWN',
        })
    return [x.model_dump() for x in ClaimGate().check(claims,evidence)]
