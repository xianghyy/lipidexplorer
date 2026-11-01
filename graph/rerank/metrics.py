"""Evaluation metrics for CSA candidate reranking (Section 35)."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence


@dataclass
class SpectrumEvaluationItem:
    """Evaluation result for a single spectrum."""

    spectrum_uid: str
    truth_in_pool: bool
    baseline_top1_correct: bool
    baseline_rank: int | None  # 1-based, None if truth not in pool
    baseline_rr: float

    rerank_top1_correct: bool
    rerank_top3_correct: bool
    rerank_top5_correct: bool
    rerank_rank: int | None    # 1-based, None if truth not in pool
    rerank_rr: float

    is_win: bool    # baseline wrong -> rerank correct
    is_loss: bool   # baseline correct -> rerank wrong
    is_tie: bool    # both correct or both wrong


@dataclass
class RankingMetricsSummary:
    """Aggregated metrics summary for a dataset split."""

    total_spectra: int
    recalled_spectra: int
    candidate_recall: float

    # End-to-end metrics (counting missing recall as 0)
    baseline_top1: float
    baseline_mrr: float

    rerank_top1: float
    rerank_top3: float
    rerank_top5: float
    rerank_mrr: float

    # Conditional metrics (given truth in pool)
    top1_given_truth_in_pool: float
    mrr_given_truth_in_pool: float

    # Comparative metrics
    wins: int   # baseline wrong -> rerank correct
    losses: int # baseline correct -> rerank wrong
    ties: int   # unchanged
    net_win: int

    zero_mr_count: int

    def to_dict(self) -> dict[str, float | int]:
        return {
            "total_spectra": self.total_spectra,
            "recalled_spectra": self.recalled_spectra,
            "candidate_recall": round(self.candidate_recall, 4),
            "baseline_top1": round(self.baseline_top1, 4),
            "baseline_mrr": round(self.baseline_mrr, 4),
            "rerank_top1": round(self.rerank_top1, 4),
            "rerank_top3": round(self.rerank_top3, 4),
            "rerank_top5": round(self.rerank_top5, 4),
            "rerank_mrr": round(self.rerank_mrr, 4),
            "top1_given_truth_in_pool": round(self.top1_given_truth_in_pool, 4),
            "mrr_given_truth_in_pool": round(self.mrr_given_truth_in_pool, 4),
            "wins": self.wins,
            "losses": self.losses,
            "ties": self.ties,
            "net_win": self.net_win,
            "zero_mr_count": self.zero_mr_count,
        }

    def markdown_table(self) -> str:
        lines = [
            "| Metric | Baseline (Rulelib) | Rerank (Model) | Delta |",
            "| :--- | :--- | :--- | :--- |",
            f"| End-to-end Top-1 | {self.baseline_top1:.2%} | {self.rerank_top1:.2%} | {self.rerank_top1 - self.baseline_top1:+.2%} |",
            f"| MRR | {self.baseline_mrr:.4f} | {self.rerank_mrr:.4f} | {self.rerank_mrr - self.baseline_mrr:+.4f} |",
            f"| Top-3 | - | {self.rerank_top3:.2%} | - |",
            f"| Top-5 | - | {self.rerank_top5:.2%} | - |",
            f"| Top-1 (Given Recall) | - | {self.top1_given_truth_in_pool:.2%} | - |",
            f"| Candidate Recall | {self.candidate_recall:.2%} | {self.candidate_recall:.2%} | 0.00% |",
            "",
            f"**Comparative**: Wins: {self.wins} | Losses: {self.losses} | Net: {self.net_win:+d} | Total: {self.total_spectra}",
        ]
        return "\n".join(lines)


class RankingMetricsAccumulator:
    """Accumulates predictions and calculates ranking metrics."""

    def __init__(self) -> None:
        self.items: list[SpectrumEvaluationItem] = []

    def add_prediction(
        self,
        spectrum_uid: str,
        csa_keys: Sequence[tuple[str, str, str]],
        baseline_scores: Sequence[float],
        rerank_scores: Sequence[float],
        true_csa: tuple[str, str, str] | Sequence[tuple[str, str, str]],
    ) -> SpectrumEvaluationItem:
        """Add evaluation item for a single spectrum.
        
        Args:
            spectrum_uid: spectrum identifier
            csa_keys: list of CSA keys scored
            baseline_scores: raw baseline scores
            rerank_scores: neural fused scores s_H
            true_csa: single ground-truth CSA or set of acceptable CSAs
        """
        if isinstance(true_csa, tuple) and len(true_csa) == 3 and isinstance(true_csa[0], str):
            acceptable = {true_csa}
        else:
            acceptable = set(true_csa)

        # 1. Check if truth is in candidate pool
        truth_indices = [i for i, k in enumerate(csa_keys) if k in acceptable]
        truth_in_pool = len(truth_indices) > 0

        # 2. Baseline rank
        # Sort descending by score; break ties deterministically by index
        baseline_sorted = sorted(
            range(len(csa_keys)),
            key=lambda i: (baseline_scores[i], -i),
            reverse=True,
        )
        # Find best rank for any acceptable ground truth
        baseline_rank: int | None = None
        if truth_in_pool:
            for rank_0, idx in enumerate(baseline_sorted):
                if csa_keys[idx] in acceptable:
                    baseline_rank = rank_0 + 1
                    break

        baseline_top1_correct = (baseline_rank == 1)
        baseline_rr = 1.0 / baseline_rank if baseline_rank is not None else 0.0

        # 3. Rerank rank
        rerank_sorted = sorted(
            range(len(csa_keys)),
            key=lambda i: (rerank_scores[i], baseline_scores[i], -i),
            reverse=True,
        )
        rerank_rank: int | None = None
        if truth_in_pool:
            for rank_0, idx in enumerate(rerank_sorted):
                if csa_keys[idx] in acceptable:
                    rerank_rank = rank_0 + 1
                    break

        rerank_top1_correct = (rerank_rank == 1)
        rerank_top3_correct = (rerank_rank is not None and rerank_rank <= 3)
        rerank_top5_correct = (rerank_rank is not None and rerank_rank <= 5)
        rerank_rr = 1.0 / rerank_rank if rerank_rank is not None else 0.0

        is_win = (not baseline_top1_correct) and rerank_top1_correct
        is_loss = baseline_top1_correct and (not rerank_top1_correct)
        is_tie = (baseline_top1_correct == rerank_top1_correct)

        item = SpectrumEvaluationItem(
            spectrum_uid=spectrum_uid,
            truth_in_pool=truth_in_pool,
            baseline_top1_correct=baseline_top1_correct,
            baseline_rank=baseline_rank,
            baseline_rr=baseline_rr,
            rerank_top1_correct=rerank_top1_correct,
            rerank_top3_correct=rerank_top3_correct,
            rerank_top5_correct=rerank_top5_correct,
            rerank_rank=rerank_rank,
            rerank_rr=rerank_rr,
            is_win=is_win,
            is_loss=is_loss,
            is_tie=is_tie,
        )
        self.items.append(item)
        return item

    def summarize(self) -> RankingMetricsSummary:
        """Calculate summary metrics across all accumulated spectra."""
        N = len(self.items)
        if N == 0:
            return RankingMetricsSummary(
                total_spectra=0,
                recalled_spectra=0,
                candidate_recall=0.0,
                baseline_top1=0.0,
                baseline_mrr=0.0,
                rerank_top1=0.0,
                rerank_top3=0.0,
                rerank_top5=0.0,
                rerank_mrr=0.0,
                top1_given_truth_in_pool=0.0,
                mrr_given_truth_in_pool=0.0,
                wins=0,
                losses=0,
                ties=0,
                net_win=0,
                zero_mr_count=0,
            )

        recalled = sum(1 for x in self.items if x.truth_in_pool)
        candidate_recall = recalled / N

        baseline_top1 = sum(1 for x in self.items if x.baseline_top1_correct) / N
        baseline_mrr = sum(x.baseline_rr for x in self.items) / N

        rerank_top1 = sum(1 for x in self.items if x.rerank_top1_correct) / N
        rerank_top3 = sum(1 for x in self.items if x.rerank_top3_correct) / N
        rerank_top5 = sum(1 for x in self.items if x.rerank_top5_correct) / N
        rerank_mrr = sum(x.rerank_rr for x in self.items) / N

        if recalled > 0:
            top1_given_recalled = sum(1 for x in self.items if x.truth_in_pool and x.rerank_top1_correct) / recalled
            mrr_given_recalled = sum(x.rerank_rr for x in self.items if x.truth_in_pool) / recalled
        else:
            top1_given_recalled = 0.0
            mrr_given_recalled = 0.0

        wins = sum(1 for x in self.items if x.is_win)
        losses = sum(1 for x in self.items if x.is_loss)
        ties = sum(1 for x in self.items if x.is_tie)
        net_win = wins - losses
        zero_mr_count = sum(1 for x in self.items if x.rerank_rr == 0.0)

        return RankingMetricsSummary(
            total_spectra=N,
            recalled_spectra=recalled,
            candidate_recall=candidate_recall,
            baseline_top1=baseline_top1,
            baseline_mrr=baseline_mrr,
            rerank_top1=rerank_top1,
            rerank_top3=rerank_top3,
            rerank_top5=rerank_top5,
            rerank_mrr=rerank_mrr,
            top1_given_truth_in_pool=top1_given_recalled,
            mrr_given_truth_in_pool=mrr_given_recalled,
            wins=wins,
            losses=losses,
            ties=ties,
            net_win=net_win,
            zero_mr_count=zero_mr_count,
        )

