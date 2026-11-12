"""Training, evaluation, and smoke test runner for Candidate Relation Reranker (Step 12)."""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import torch
import torch.nn as nn
from torch.optim import AdamW
from torch.utils.data import DataLoader

from .config import RerankConfig, TrainConfig
from .dataset import EvidenceDataset, SpectrumBatchData, collate_evidence_batch
from .loss import ListwiseRankingLoss
from .metrics import RankingMetricsAccumulator, RankingMetricsSummary
from .model import CandidateRelationReranker, RerankForwardOutput


@dataclass
class BatchLossResult:
    """Loss computation result for a collated batch."""

    loss: torch.Tensor
    rank_loss: float
    res_loss: float
    num_valid_spectra: int
    num_total_spectra: int
    num_molecular_spectra: int = 0


def compute_batch_loss(
    model: CandidateRelationReranker,
    batch: SpectrumBatchData,
    loss_fn: ListwiseRankingLoss,
    device: torch.device,
) -> tuple[RerankForwardOutput, BatchLossResult]:
    """Execute model forward pass and compute listwise ranking loss per spectrum."""
    precursor_mz = batch.precursor_mz.to(device)
    polarity = batch.polarity.to(device)
    peak_mz = batch.peak_mz.to(device)
    peak_intensity = batch.peak_intensity.to(device)
    peak_mask = batch.peak_mask.to(device)
    csa_baseline_scores = batch.csa_baseline_scores.to(device)

    # Move graph batch tensors to device
    gb = batch.graph_batch.to(device)

    out = model(
        precursor_mz=precursor_mz,
        polarity=polarity,
        peak_mz=peak_mz,
        peak_intensity=peak_intensity,
        peak_mask=peak_mask,
        graph_batch=gb,
        csa_baseline_scores=csa_baseline_scores,
    )

    B = len(batch.spectrum_uids)
    spec_losses: list[torch.Tensor] = []
    csa_rank_losses: list[torch.Tensor] = []
    mol_rank_losses: list[torch.Tensor] = []
    res_loss_tensors: list[torch.Tensor] = []
    valid_count = 0
    molecular_count = 0

    # Fast CPU grouping: eliminates 500+ PCIe sync barriers per batch
    csa_spec_cpu = gb.csa_to_spectrum.detach().cpu().numpy()
    graph_spec_cpu = gb.graph_to_spectrum.detach().cpu().numpy()

    csa_groups: dict[int, list[int]] = {}
    for i, s_idx in enumerate(csa_spec_cpu):
        csa_groups.setdefault(int(s_idx), []).append(i)

    graph_groups: dict[int, list[int]] = {}
    for i, s_idx in enumerate(graph_spec_cpu):
        graph_groups.setdefault(int(s_idx), []).append(i)

    mol_targets_all = getattr(batch, "molecular_target_indices_per_spectrum", None)
    mol_lambda = getattr(loss_fn, "molecular_lambda", 1.0)

    for b_idx in range(B):
        has_csa_loss = False
        csa_loss_val = torch.tensor(0.0, device=device)

        if batch.is_valid_for_loss[b_idx]:
            csa_indices = csa_groups.get(b_idx)
            if csa_indices:
                abs_targets = batch.target_indices_per_spectrum[b_idx]
                csa_idx_map = {idx: i for i, idx in enumerate(csa_indices)}
                rel_targets = [csa_idx_map[idx] for idx in abs_targets if idx in csa_idx_map]

                if rel_targets:
                    spec_s_H = out.s_H[csa_indices]
                    c_loss, is_c_valid = loss_fn.compute_rank_loss(spec_s_H, rel_targets)
                    if is_c_valid:
                        csa_loss_val = c_loss
                        has_csa_loss = True
                        csa_rank_losses.append(c_loss)
                        valid_count += 1

        has_mol_loss = False
        mol_loss_val = torch.tensor(0.0, device=device)
        if mol_targets_all and b_idx < len(mol_targets_all):
            targets = mol_targets_all[b_idx]
            cand_indices = graph_groups.get(b_idx, [])
            if targets and len(cand_indices) > 1:
                cand_idx_map = {idx: i for i, idx in enumerate(cand_indices)}
                relative = [cand_idx_map[i] for i in targets if i in cand_idx_map]
                if relative:
                    m_loss, is_m_valid = loss_fn.compute_rank_loss(out.s_C[cand_indices], relative)
                    if is_m_valid:
                        mol_loss_val = m_loss
                        has_mol_loss = True
                        mol_rank_losses.append(m_loss)
                        molecular_count += 1

        if has_csa_loss or has_mol_loss:
            # Residual regularization computed exactly ONCE per spectrum
            g_indices = graph_groups.get(b_idx, [])
            if out.r_C is not None and g_indices:
                res_s = torch.mean(out.r_C[g_indices] ** 2)
            elif out.r_H is not None and b_idx in csa_groups:
                res_s = torch.mean(out.r_H[csa_groups[b_idx]] ** 2)
            else:
                res_s = torch.tensor(0.0, device=device)

            res_loss_tensors.append(res_s)

            # Unified per-spectrum loss: L_s = L_CSA,s + lambda_MOL * 1_MOL,s * L_MOL,s + lambda_r * R_s
            spec_loss = (csa_loss_val if has_csa_loss else 0.0) + \
                        (mol_lambda * mol_loss_val if has_mol_loss else 0.0) + \
                        loss_fn.res_lambda * res_s
            spec_losses.append(spec_loss)

    if spec_losses:
        total_batch_loss = torch.stack(spec_losses).mean()
        mean_csa = float(torch.stack(csa_rank_losses).mean().item()) if csa_rank_losses else 0.0
        mean_mol = float(torch.stack(mol_rank_losses).mean().item()) if mol_rank_losses else 0.0
        mean_rank = mean_csa + (mol_lambda * mean_mol if mean_mol > 0 else 0.0)
        mean_res = float(torch.stack(res_loss_tensors).mean().item()) if res_loss_tensors else 0.0
    else:
        # No valid spectra in batch (e.g. no targets provided or single CSA)
        total_batch_loss = torch.tensor(0.0, device=device, requires_grad=True)
        mean_rank = 0.0
        mean_res = 0.0

    return out, BatchLossResult(
        loss=total_batch_loss,
        rank_loss=mean_rank,
        res_loss=mean_res,
        num_valid_spectra=valid_count,
        num_total_spectra=B,
        num_molecular_spectra=molecular_count,
    )


def evaluate_dataset(
    model: CandidateRelationReranker,
    dataset: EvidenceDataset,
    device: torch.device,
    batch_size: int = 16,
) -> tuple[RankingMetricsSummary, RankingMetricsAccumulator]:
    """Run full evaluation on an EvidenceDataset and return metrics summary."""
    model.eval()
    acc = RankingMetricsAccumulator()

    loader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=False,
        collate_fn=lambda items: collate_evidence_batch(items, budget=dataset.budget),
    )

    with torch.no_grad():
        for batch in loader:
            precursor_mz = batch.precursor_mz.to(device)
            polarity = batch.polarity.to(device)
            peak_mz = batch.peak_mz.to(device)
            peak_intensity = batch.peak_intensity.to(device)
            peak_mask = batch.peak_mask.to(device)
            csa_baseline_scores = batch.csa_baseline_scores.to(device)

            gb = batch.graph_batch.to(device)

            out = model(
                precursor_mz=precursor_mz,
                polarity=polarity,
                peak_mz=peak_mz,
                peak_intensity=peak_intensity,
                peak_mask=peak_mask,
                graph_batch=gb,
                csa_baseline_scores=csa_baseline_scores,
            )

            B = len(batch.spectrum_uids)
            for b_idx in range(B):
                true_csa = batch.true_csas[b_idx]
                if true_csa is None:
                    continue

                csa_mask = gb.csa_to_spectrum == b_idx
                csa_indices = torch.nonzero(csa_mask, as_tuple=False).squeeze(-1).tolist()
                spec_csa_keys = [gb.csa_keys[i] for i in csa_indices]
                spec_baselines = [float(csa_baseline_scores[i].item()) for i in csa_indices]
                spec_reranks = [float(out.s_H[i].item()) for i in csa_indices]

                acc.add_prediction(
                    spectrum_uid=batch.spectrum_uids[b_idx],
                    csa_keys=spec_csa_keys,
                    baseline_scores=spec_baselines,
                    rerank_scores=spec_reranks,
                    true_csa=true_csa,
                )

    return acc.summarize(), acc


def save_checkpoint(
    model: CandidateRelationReranker,
    optimizer: torch.optim.Optimizer,
    cfg: RerankConfig,
    epoch: int,
    best_metric: float,
    path: Path | str,
) -> None:
    """Save model checkpoint with config and metadata."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = p.with_suffix(p.suffix + ".tmp")
    state = {
        "checkpoint_schema": "rerank_checkpoint/2",
        "model_state": model.state_dict(),
        "optimizer_state": optimizer.state_dict(),
        "config": cfg.to_dict(),
        "model_config": cfg.to_dict(),
        "provenance": getattr(model, "provenance", {}),
        "epoch": epoch,
        "best_metric": best_metric,
    }
    torch.save(state, tmp_path)
    tmp_path.replace(p)


def load_checkpoint(
    path: Path | str,
    device: torch.device | str = "cpu",
) -> tuple[CandidateRelationReranker, RerankConfig, int, float]:
    """Load model and config from checkpoint."""
    p = Path(path)
    state = torch.load(p, map_location=device, weights_only=True)
    config = state.get("model_config", state.get("config", {}))
    if "data" in config or "phase" in config:
        raise ValueError("Legacy training checkpoint lacks model_config; retrain or explicitly migrate it")
    cfg = RerankConfig.from_dict(config)
    model = CandidateRelationReranker(cfg)
    model.load_state_dict(state["model_state"])
    model.to(device)
    model.provenance = state.get("provenance", {})
    epoch = int(state.get("epoch", 0))
    best_metric = float(state.get("best_metric", 0.0))
    return model, cfg, epoch, best_metric
