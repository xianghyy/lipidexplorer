import pytest
from graph.training.evaluate_suite import BaselineEvaluationSuite


def test_test_split_sealed_contract():
    suite = BaselineEvaluationSuite()
    with pytest.raises(ValueError, match="TEST SPLIT SEALED"):
        suite.evaluate_split("test")


def test_val_model_selection_contract():
    suite = BaselineEvaluationSuite()
    summary = suite.evaluate_split("val_model_selection")

    # Contract assertions
    assert summary.total_records == 10689
    assert summary.candidate_recall >= 0.995, f"Recall {summary.candidate_recall} below 99.5% target"
    assert summary.budget_top1 > 0.80, f"Top-1 {summary.budget_top1} unexpectedly low"
    assert summary.budget_mrr > 0.90, f"MRR {summary.budget_mrr} unexpectedly low"

    # Datasets covered
    assert "LipidSearch" in summary.by_dataset
    assert "MS2Lipid" in summary.by_dataset
    assert "lipidmaps" in summary.by_dataset


def test_baseline_budget_report_artifact():
    from pathlib import Path
    import json

    report_path = Path("/data1/xiahy/software/graph/artifacts/v2_training/phase4_baseline/baseline_budget_report.json")
    assert report_path.exists(), "Phase 4 report not found"

    with open(report_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    assert data["phase"] == 4
    assert data["baseline_scale_b"] == 1.0
    assert data["budget_policy"]["status"] == "FROZEN"
    assert data["test_split_policy"] == "STRICTLY_SEALED"

