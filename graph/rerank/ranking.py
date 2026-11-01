"""Shared, truth-independent ordering and explicitly separate tie metrics."""
import math


def ranked_indices(scores, baseline_scores=None, baseline_orders=None, identities=None):
    n = len(scores)
    base = scores if baseline_scores is None else baseline_scores
    orders = list(range(n)) if baseline_orders is None else baseline_orders
    ids = list(range(n)) if identities is None else identities
    if not (len(base) == len(orders) == len(ids) == n):
        raise ValueError("Ranking inputs must have identical lengths")
    if not all(math.isfinite(float(s)) for s in scores):
        raise ValueError("Ranking scores must be finite")
    return sorted(range(n), key=lambda i: (-float(scores[i]), -float(base[i]), int(orders[i]), str(ids[i])))


def ranking_metrics(keys, scores, acceptable, baseline_scores=None, baseline_orders=None, atol=1e-8):
    acceptable = set(acceptable)
    order = ranked_indices(scores, baseline_scores, baseline_orders, keys)
    hits = [j + 1 for j, i in enumerate(order) if keys[i] in acceptable]
    rank = min(hits) if hits else None
    result = {"rank": rank, "recall": int(bool(hits)), "mrr": 1.0 / rank if rank else 0.0,
              "top1": int(rank == 1), "top3": int(rank is not None and rank <= 3),
              "top5": int(rank is not None and rank <= 5), "top_score_set_hit": 0,
              "top_score_set_size": 0, "tie_expected_mrr": 0.0}
    if not order:
        return result
    top = float(scores[order[0]])
    top_set = [i for i in order if abs(float(scores[i]) - top) <= atol]
    result["top_score_set_size"] = len(top_set)
    result["top_score_set_hit"] = int(any(keys[i] in acceptable for i in top_set))
    if rank is None:
        return result
    best_true_score = max(float(scores[i]) for i in order if keys[i] in acceptable)
    preceding = sum(float(scores[i]) > best_true_score + atol for i in order)
    tied = [i for i in order if abs(float(scores[i]) - best_true_score) <= atol]
    positives = sum(keys[i] in acceptable for i in tied)
    denominator = math.comb(len(tied), positives)
    result["tie_expected_mrr"] = sum(
        math.comb(len(tied) - k, positives - 1) / denominator / (preceding + k)
        for k in range(1, len(tied) - positives + 2)
    )
    return result
