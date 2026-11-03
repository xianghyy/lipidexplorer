import pytest
import torch
from pathlib import Path

from graph.rerank.config import RerankConfig
from graph.rerank.model import CandidateRelationReranker
from graph.training.train_rerank_v2 import build_optimizer_and_groups


def test_reranker_initialization_with_phase2_encoder():
    enc_path = Path("/data1/xiahy/software/graph/artifacts/v2_training/phase2_exp_broad_adapt/encoder_best.pt")
    assert enc_path.exists()

    cfg = RerankConfig()
    model = CandidateRelationReranker(cfg)
    weights = torch.load(enc_path, map_location="cpu", weights_only=True)
    missing, unexpected = model.spectrum_encoder.load_state_dict(weights, strict=True)
    assert len(missing) == 0
    assert len(unexpected) == 0


def test_optimizer_parameter_groups_freeze_policy():
    cfg = RerankConfig()
    model = CandidateRelationReranker(cfg)

    # 1. Test A1 scratch: single group, all trainable
    opt_a1 = build_optimizer_and_groups(model, experiment_id="v2_native_scratch", base_lr=1e-4)
    assert len(opt_a1.param_groups) == 1
    assert opt_a1.param_groups[0]["lr"] == 1e-4
    assert all(p.requires_grad for p in model.spectrum_encoder.parameters())

    # 2. Test A2/A3 frozen (Epoch 1-2)
    opt_frozen = build_optimizer_and_groups(
        model, experiment_id="v2_native_theory", base_lr=1e-4, encoder_lr=1e-5, freeze_encoder=True
    )
    assert len(opt_frozen.param_groups) == 1
    assert all(not p.requires_grad for p in model.spectrum_encoder.parameters())
    assert not model.spectrum_encoder.training

    # 3. Test A2/A3 unfrozen (Epoch 3+)
    opt_unfrozen = build_optimizer_and_groups(
        model, experiment_id="v2_native_theory", base_lr=1e-4, encoder_lr=1e-5, freeze_encoder=False
    )
    assert len(opt_unfrozen.param_groups) == 2
    assert opt_unfrozen.param_groups[0]["lr"] == 1e-4  # other params
    assert opt_unfrozen.param_groups[1]["lr"] == 1e-5  # encoder params
    assert all(p.requires_grad for p in model.spectrum_encoder.parameters())
    assert model.spectrum_encoder.training


def test_paired_cluster_bootstrap():
    from graph.training.evaluate_models import SingleSpectrumPred, compute_paired_cluster_bootstrap

    # Create synthetic predictions across 10 leakage groups
    preds_a = []
    preds_b = []
    for g in range(10):
        lg_id = f"group_{g}"
        for i in range(5):
            # Model A is superior
            pa = SingleSpectrumPred(
                record_uid=f"rec_{g}_{i}",
                spectrum_uid=f"spec_{g}_{i}",
                leakage_group_id=lg_id,
                truth_csa=("PC", "16:0_18:1", "[M+H]+"),
                candidate_csas=[],
                baseline_scores=[],
                model_scores=[],
                truth_in_budget=True,
                baseline_rank=2,
                model_rank=1,
                baseline_mrr=0.5,
                model_mrr=1.0,
                baseline_top1=0,
                model_top1=1,
                baseline_top3=1,
                model_top3=1,
                baseline_top5=1,
                model_top5=1,
                is_win=True,
                is_loss=False,
                is_tie=False,
            )
            # Model B is inferior
            pb = SingleSpectrumPred(
                record_uid=f"rec_{g}_{i}",
                spectrum_uid=f"spec_{g}_{i}",
                leakage_group_id=lg_id,
                truth_csa=("PC", "16:0_18:1", "[M+H]+"),
                candidate_csas=[],
                baseline_scores=[],
                model_scores=[],
                truth_in_budget=True,
                baseline_rank=2,
                model_rank=3,
                baseline_mrr=0.5,
                model_mrr=0.333,
                baseline_top1=0,
                model_top1=0,
                baseline_top3=1,
                model_top3=1,
                baseline_top5=1,
                model_top5=1,
                is_win=False,
                is_loss=False,
                is_tie=True,
            )
            preds_a.append(pa)
            preds_b.append(pb)

    res = compute_paired_cluster_bootstrap(preds_a, preds_b, n_resamples=100, seed=42)
    assert res["num_clusters"] == 10
    assert res["delta_mrr_mean"] > 0.6
    assert res["delta_mrr_ci95"][0] > 0.5
    assert res["p_val_mrr"] == 0.0
    assert res["significant"] is True


