def classify_confidence(candidate, next_score=None, peak_count=0):
    score=float(candidate.get('raw_score', candidate.get('final_score', candidate.get('score', 0))) or 0)
    margin=score-(float(next_score) if next_score is not None else score)
    ions=int(candidate.get('matched_ions',0)); total=max(1,int(candidate.get('total_theoretical_ions',1)))
    if not ions or not peak_count: return 'abstain'
    if ions >= 3 and ions/total >= .5 and margin >= .1: return 'high'
    if ions >= 1 and score > 0: return 'medium' if margin >= .02 else 'low'
    return 'abstain'
