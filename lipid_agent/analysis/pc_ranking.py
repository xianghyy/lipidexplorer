"""Stable partial ordering. Incomparability is not a scientific tie-break."""
from __future__ import annotations

import heapq


def order_preferences(candidates, pairs):
    original = [c['candidate_id'] for c in sorted(candidates, key=lambda c: c.get('rank') or 10**9)]
    if len(original) != len(set(original)):
        raise ValueError('duplicate candidate identity before ranking')
    position = {cid: i for i, cid in enumerate(original)}
    edges = {cid: set() for cid in original}
    for pair in pairs:
        winner = pair.get('preferred_candidate_id')
        if winner is None:
            continue
        ids = pair['candidate_ids']
        if winner not in ids or len(ids) != 2 or not pair.get('evidence_ids'):
            raise ValueError('preference requires two candidates and traceable evidence')
        loser = next(cid for cid in ids if cid != winner)
        if loser not in edges or winner not in edges:
            raise ValueError('preference outside saved candidate pool')
        edges[winner].add(loser)
    incoming = {cid: 0 for cid in original}
    for targets in edges.values():
        for cid in targets:
            incoming[cid] += 1
    unbeaten = [cid for cid in original if incoming[cid] == 0]
    ready = [(position[cid], cid) for cid in unbeaten]
    heapq.heapify(ready)
    ordered = []
    while ready:
        _, cid = heapq.heappop(ready)
        ordered.append(cid)
        for other in edges[cid]:
            incoming[other] -= 1
            if incoming[other] == 0:
                heapq.heappush(ready, (position[other], other))
    cyclic = len(ordered) != len(original)
    if cyclic:
        ordered = original
    else:
        # A global topological sort can promote an unrelated class merely
        # because the old top was delayed by a within-PC comparison. Reorder
        # only inside each weak comparison component's original display slots.
        neighbours = {cid:set(targets) for cid,targets in edges.items()}
        for cid,targets in edges.items():
            for other in targets:
                neighbours[other].add(cid)
        components=[];remaining=set(original)
        while remaining:
            seed=min(remaining,key=position.get);component=set();pending=[seed]
            while pending:
                cid=pending.pop()
                if cid not in component:
                    component.add(cid);pending.extend(neighbours[cid]-component)
            remaining-=component;components.append(component)
        topological=ordered;ordered=list(original)
        for component in components:
            slots=sorted(position[cid] for cid in component)
            members=[cid for cid in topological if cid in component]
            for slot,cid in zip(slots,members):
                ordered[slot]=cid
    preferred = None
    if not cyclic and len(original) > 1 and len(unbeaten) == 1:
        seen, pending = set(), [unbeaten[0]]
        while pending:
            cid = pending.pop()
            if cid not in seen:
                seen.add(cid)
                pending.extend(edges[cid])
        if len(seen) == len(original):
            preferred = unbeaten[0]
    return {'ordered_candidate_ids': ordered, 'unbeaten_candidate_ids': unbeaten,
            'unique_preferred_candidate_id': preferred, 'cycle_detected': cyclic,
            'candidate_set_preserved': set(ordered) == set(original),
            'display_tiebreak': 'engine_order_only_not_scientific_preference'}
