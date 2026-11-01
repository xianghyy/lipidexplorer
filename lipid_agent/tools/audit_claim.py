from ..claims.claim_gate import ClaimGate
def audit_claims(claims,evidence): return [c.model_dump() for c in ClaimGate().check(claims,evidence)]
