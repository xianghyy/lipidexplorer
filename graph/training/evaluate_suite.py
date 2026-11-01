"""Archived V2 baseline and budget evaluation from saved truth ranks.

This historical report is not a current-engine strict ranking benchmark.
Use graph.training.research for frozen evidence and paired model comparisons.

Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 8 & Section 12:
- 20 CSA budget evaluation
- Three distinct evaluation criteria:
  1. full_pool_baseline: Full ordinary CSA rank
  2. budget_pipeline: Frozen budget pool (rank > 20 or candidate miss -> 0)
  3. given_truth_in_budget: Conditional on truth in top-20 budget
- Both record-weighted and spectrum-equal-weighted metrics
- Stratification across source_dataset, polarity, resolution
- Fitted B = P99(|b_H|) exclusively on train split
"""
from __future__ import annotations

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional

import duckdb
import numpy as np

from graph.rerank.baseline_scaler import BaselineScaler
from graph.training.protocol import ProtocolManager


@dataclass
class SplitEvaluationSummary:
    split_name: str
    total_records: int
    total_unique_spectra: int
    total_unique_inputs: int
    truth_in_budget_count: int
    candidate_recall: float  # truth_in_budget_count / total_records

    # 1. Budget pipeline metrics (end-to-end, outside budget = 0)
    budget_top1: float
    budget_top3: float
    budget_top5: float
    budget_top10: float
    budget_top20: float
    budget_mrr: float

    # 2. Conditional metrics (given truth in budget)
    conditional_top1: float
    conditional_top3: float
    conditional_top5: float
    conditional_mrr: float

    # 3. Spectrum-equal-weighted metrics
    spectrum_weighted_top1: float
    spectrum_weighted_top3: float
    spectrum_weighted_top5: float
    spectrum_weighted_mrr: float
    spectrum_weighted_recall: float

    # Stratified breakdowns
    by_dataset: Dict[str, Dict[str, float]]
    by_polarity: Dict[str, Dict[str, float]]
    by_resolution: Dict[str, Dict[str, float]]


class BaselineEvaluationSuite:
    """Evaluates rule baseline (A0) under official Phase 4 contracts."""

    def __init__(
        self,
        data_cleaned_dir: Optional[Path | str] = None,
        seed: int = 42,
    ) -> None:
        self.data_cleaned_dir = Path(
            data_cleaned_dir or "/data1/xiahy/software/graph/data_cleaned_v2"
        ).resolve()
        self.pm = ProtocolManager(data_cleaned_dir=self.data_cleaned_dir)
        self.val_subsplit_map = self.pm.get_val_subsplit_mapping(seed=seed)
        self.con = duckdb.connect()
        self.candidates_parquet = self.data_cleaned_dir / "manifests/rerank_candidates.parquet"
        self.misses_parquet = self.data_cleaned_dir / "manifests/candidate_misses.parquet"

    def compute_train_baseline_scale(self) -> float:
        """Compute B = P99(|b_H|) strictly on training split."""
        return BaselineScaler.fit_csa_max_from_train_manifest(self.candidates_parquet)

    def evaluate_split(
        self,
        split: str,  # 'train', 'val_model_selection', 'val_calibration'
        budget_k: int = 20,
    ) -> SplitEvaluationSummary:
        """Evaluate A0 baseline on a specified split."""
        if split == "test":
            raise ValueError(
                "TEST SPLIT SEALED: In accordance with Section 8 & Section 12, "
                "the test split is strictly sealed during Phase 4 baseline validation!"
            )

        base_split = "val" if split.startswith("val") else split

        q = f"""
        SELECT record_uid, spectrum_uid, spectrum_key, engine_input_key,
               source_dataset, polarity, resolution, saved_csa_rank, leakage_group_id
        FROM '{self.candidates_parquet}'
        WHERE split = '{base_split}'
        ORDER BY record_uid
        """
        rows = self.con.execute(q).fetchall()

        # Filter by subsplit if val
        filtered_rows = []
        for r in rows:
            lg_id = r[8]
            if base_split == "val":
                assigned_sub = self.val_subsplit_map.get(lg_id, "val_model_selection")
                if assigned_sub != split:
                    continue
            filtered_rows.append(r)

        total_records = len(filtered_rows)
        if total_records == 0:
            raise ValueError(f"No records found for split {split}")

        # Unique spectrum & input sets
        unique_spectra = {r[2] for r in filtered_rows}
        unique_inputs = {r[3] for r in filtered_rows}

        # 1. Record-level calculations
        ranks = []
        for r in filtered_rows:
            rank_val = r[7]  # saved_csa_rank
            ranks.append(rank_val if rank_val is not None else None)

        def calc_metrics_for_ranks(rank_list: List[Optional[int]]) -> Dict[str, float]:
            N = len(rank_list)
            if N == 0:
                return {}
            in_budget = [r for r in rank_list if r is not None and r <= budget_k]
            top1 = sum(1 for r in rank_list if r == 1) / N
            top3 = sum(1 for r in rank_list if r is not None and r <= 3) / N
            top5 = sum(1 for r in rank_list if r is not None and r <= 5) / N
            top10 = sum(1 for r in rank_list if r is not None and r <= 10) / N
            top20 = sum(1 for r in rank_list if r is not None and r <= 20) / N
            mrr_budget = sum(1.0 / r for r in rank_list if r is not None and r <= budget_k) / N
            recall = len(in_budget) / N

            # Conditional metrics
            cond_n = max(len(in_budget), 1)
            cond_top1 = sum(1 for r in in_budget if r == 1) / cond_n
            cond_top3 = sum(1 for r in in_budget if r <= 3) / cond_n
            cond_top5 = sum(1 for r in in_budget if r <= 5) / cond_n
            cond_mrr = sum(1.0 / r for r in in_budget) / cond_n

            return {
                "top1": top1,
                "top3": top3,
                "top5": top5,
                "top10": top10,
                "top20": top20,
                "mrr_budget": mrr_budget,
                "recall": recall,
                "cond_top1": cond_top1,
                "cond_top3": cond_top3,
                "cond_top5": cond_top5,
                "cond_mrr": cond_mrr,
            }

        rec_m = calc_metrics_for_ranks(ranks)

        # 2. Spectrum-equal-weighted metrics
        # Group by spectrum_key and take average or first rank
        spec_groups: Dict[str, List[Optional[int]]] = {}
        for r in filtered_rows:
            skey = r[2]
            spec_groups.setdefault(skey, []).append(r[7])

        spec_ranks = [groups[0] for groups in spec_groups.values()]
        spec_m = calc_metrics_for_ranks(spec_ranks)

        # 3. Stratifications
        by_dataset: Dict[str, List[Optional[int]]] = {}
        by_polarity: Dict[str, List[Optional[int]]] = {}
        by_resolution: Dict[str, List[Optional[int]]] = {}

        for r in filtered_rows:
            ds = r[4]
            pol = str(r[5])
            res = str(r[6])
            rank_val = r[7]
            by_dataset.setdefault(ds, []).append(rank_val)
            by_polarity.setdefault(pol, []).append(rank_val)
            by_resolution.setdefault(res, []).append(rank_val)

        strat_dataset = {k: calc_metrics_for_ranks(v) for k, v in by_dataset.items()}
        strat_polarity = {k: calc_metrics_for_ranks(v) for k, v in by_polarity.items()}
        strat_resolution = {k: calc_metrics_for_ranks(v) for k, v in by_resolution.items()}

        truth_in_budget_cnt = sum(1 for r in ranks if r is not None and r <= budget_k)

        return SplitEvaluationSummary(
            split_name=split,
            total_records=total_records,
            total_unique_spectra=len(unique_spectra),
            total_unique_inputs=len(unique_inputs),
            truth_in_budget_count=truth_in_budget_cnt,
            candidate_recall=rec_m["recall"],
            budget_top1=rec_m["top1"],
            budget_top3=rec_m["top3"],
            budget_top5=rec_m["top5"],
            budget_top10=rec_m["top10"],
            budget_top20=rec_m["top20"],
            budget_mrr=rec_m["mrr_budget"],
            conditional_top1=rec_m["cond_top1"],
            conditional_top3=rec_m["cond_top3"],
            conditional_top5=rec_m["cond_top5"],
            conditional_mrr=rec_m["cond_mrr"],
            spectrum_weighted_top1=spec_m["top1"],
            spectrum_weighted_top3=spec_m["top3"],
            spectrum_weighted_top5=spec_m["top5"],
            spectrum_weighted_mrr=spec_m["mrr_budget"],
            spectrum_weighted_recall=spec_m["recall"],
            by_dataset=strat_dataset,
            by_polarity=strat_polarity,
            by_resolution=strat_resolution,
        )

    def run_phase4_suite(
        self,
        output_dir: Optional[Path | str] = None,
    ) -> Dict[str, Any]:
        """Run complete Phase 4 Baseline & Budget audit and generate official artifact."""
        out_path = Path(
            output_dir or "/data1/xiahy/software/graph/artifacts/v2_training/phase4_baseline"
        ).resolve()
        out_path.mkdir(parents=True, exist_ok=True)

        print("[Phase 4] Fitting baseline scale B on training split...")
        baseline_scale_b = self.compute_train_baseline_scale()
        print(f"[Phase 4] Fitted Baseline Scale B = P99(|b_H|): {baseline_scale_b:.6f}")

        print("[Phase 4] Evaluating train split (55,060 records)...")
        train_summary = self.evaluate_split("train")

        print("[Phase 4] Evaluating val_model_selection split (10,689 records)...")
        val_model_summary = self.evaluate_split("val_model_selection")

        print("[Phase 4] Evaluating val_calibration split (2,121 records)...")
        val_calib_summary = self.evaluate_split("val_calibration")

        # Check 99.5% pre-registered recall contract
        train_recall_ok = train_summary.candidate_recall >= 0.995
        val_recall_ok = val_model_summary.candidate_recall >= 0.995
        budget_frozen = train_recall_ok and val_recall_ok

        report = {
            "phase": 4,
            "experiment_id": "v2_phase4_baseline_budget",
            "baseline_scale_b": baseline_scale_b,
            "budget_policy": {
                "max_csas": 20,
                "max_chains_per_csa": 5,
                "max_encoder_peaks": 1024,
                "target_recall": 0.995,
                "train_recall": train_summary.candidate_recall,
                "val_model_selection_recall": val_model_summary.candidate_recall,
                "status": "FROZEN" if budget_frozen else "NEEDS_EXPANSION",
            },
            "evaluations": {
                "train": asdict(train_summary),
                "val_model_selection": asdict(val_model_summary),
                "val_calibration": asdict(val_calib_summary),
            },
            "test_split_policy": "STRICTLY_SEALED",
        }

        report_file = out_path / "baseline_budget_report.json"
        with open(report_file, "w", encoding="utf-8") as f:
            json.dump(report, f, indent=2)

        print(f"[Phase 4] Official report saved to: {report_file}")
        return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase 4 Baseline and Budget Evaluation Suite")
    parser.add_argument(
        "--data-cleaned-dir",
        type=str,
        default="/data1/xiahy/software/graph/data_cleaned_v2",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default="/data1/xiahy/software/graph/artifacts/v2_training/phase4_baseline",
    )
    args = parser.parse_args()

    suite = BaselineEvaluationSuite(data_cleaned_dir=args.data_cleaned_dir)
    report = suite.run_phase4_suite(output_dir=args.output_dir)

    print("\n" + "=" * 70)
    print("PHASE 4 BASELINE (A0) & BUDGET CONTRACT AUDIT SUMMARY")
    print("=" * 70)
    print(f"Fitted Baseline Scale B: {report['baseline_scale_b']:.4f}")
    print(f"Budget Status: {report['budget_policy']['status']} (Target >= 99.5%)")
    print("-" * 70)
    for name, s in report["evaluations"].items():
        print(
            f"Split: {name:20s} | Rec: {s['total_records']:5d} (Spec: {s['total_unique_spectra']:5d}) | "
            f"Recall: {s['candidate_recall']:.2%} | Top1: {s['budget_top1']:.2%} | "
            f"Top3: {s['budget_top3']:.2%} | Top5: {s['budget_top5']:.2%} | MRR: {s['budget_mrr']:.4f}"
        )
    print("=" * 70)


if __name__ == "__main__":
    main()
