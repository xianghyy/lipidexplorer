from .claim_model import ScientificClaim

_LIMITS = {'sn_position':'sn_position_not_supported','double_bond_position':'double_bond_position_not_supported','absolute_structure':'absolute_structure_not_supported'}
class ClaimGate:
    def check(self, claims, evidence):
        matches = evidence.get('matches', [])
        ids = {m.get('evidence_id') for m in matches}
        out=[]
        for claim in claims:
            c=claim if isinstance(claim,ScientificClaim) else ScientificClaim.model_validate(claim)
            scoped = [m for m in matches if m.get('evidence_id') in c.evidence_ids]
            owned = bool(c.candidate_id and scoped and all(m.get('candidate_id') == c.candidate_id for m in scoped))
            role_supported = owned and all(c.claim_type in m.get('support_roles', []) for m in scoped)
            if c.decision in ('SUPPORTED', 'PARTIALLY_SUPPORTED') and not role_supported:
                c=c.model_copy(update={'decision':'UNKNOWN','reason':'Exact candidate ownership and reviewed fragment role are required.', 'supported_level':'none'})
            if c.claim_type in _LIMITS and not role_supported:
                c=c.model_copy(update={'decision':'UNSUPPORTED','reason':_LIMITS[c.claim_type], 'supported_level':'none'})
            elif c.evidence_ids and not set(c.evidence_ids).issubset(ids):
                c=c.model_copy(update={'decision':'UNKNOWN','reason':'one or more evidence IDs are absent'})
            out.append(c)
        return out
