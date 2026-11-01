"""Keep PC-only scientific proposals separate from production activation."""
from __future__ import annotations


def apply_pc_audit_policy(package, apply=False):
    candidates={c['candidate_id']:c for c in package.get('candidates',[])}
    for spectrum in package.get('spectra',[]):
        audit=spectrum.get('pc_audit')
        if audit is None:
            continue
        original=list(spectrum.get('engine_candidate_ids',spectrum['candidate_ids']))
        proposed=list(audit['ordered_candidate_ids'])
        if set(original)!=set(proposed) or len(original)!=len(proposed):
            raise ValueError('PC activation cannot change candidate membership')
        audit['application']='applied' if apply else 'shadow'
        spectrum['candidate_ids']=proposed if apply else original
        for i,cid in enumerate(spectrum['candidate_ids'],1):
            candidates[cid]['active_rank']=i
    package.setdefault('execution',{})['pc_audit_application']='applied' if apply else 'shadow'
    return package
