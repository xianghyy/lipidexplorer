"""Phase 6: Multi-Model Multi-Seed Evaluation and Paired Cluster Bootstrap Suite.

Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 9, 12 & 13:
- Architectures:
  - A0: v2_rule_baseline (rule baseline only, B=1.0)
  - A1: v2_native_scratch (seeds 17, 29, 43)
  - A2: v2_native_theory (Phase 1 theoretical pretrain, seeds 17, 29, 43)
  - A3: v2_native_theory_exp (Phase 2 theoretical+experimental adapt, seeds 17, 29, 43)
- Metrics:
  - Budget End-to-End MRR (out of budget or missing = 0)
  - Budget Top-1, Top-3, Top-5
  - Candidate Recall
  - Corrected (Win), Damaged (Loss), NetWin
- Paired cluster bootstrap CI:
  - Clustered by leakage_group_id
  - 2,000 bootstrap resamples
  - 95% Confidence Intervals for Delta MRR and Delta Top1
  - Explicit comparisons:
    * A1 vs A0 (neural reranking over baseline)
    * A2 vs A1 (pretraining benefit over scratch)
    * A3 vs A2 (experimental adaptation benefit)
    * A3 vs A0 (full system gain)
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import duckdb
import numpy as np
import torch
from torch.utils.data import DataLoader

from graph.rerank.config import BudgetConfig, RerankConfig
from graph.rerank.dataset import EvidenceDataset, SpectrumBatchData, collate_evidence_batch
from graph.rerank.model import CandidateRelationReranker
from graph.training.protocol import ProtocolManager


@dataclass
class SingleSpectrumPred:
    record_uid: str
    spectrum_uid: str
    leakage_group_id: str
    truth_csa: Optional[Tuple[str, str, str]]
    candidate_csas: List[Tuple[str, str, str]]
    baseline_scores: List[float]
    model_scores: List[float]
    truth_in_budget: bool
    baseline_rank: Optional[int]  # 1-based, None if not in budget
    model_rank: Optional[int]     # 1-based, None if not in budget
    baseline_mrr: float
    model_mrr: float
    baseline_top1: int
    model_top1: int
    baseline_top3: int
    model_top3: int
    baseline_top5: int
    model_top5: int
    is_win: bool
    is_loss: bool
    is_tie: bool


def evaluate_checkpoint_on_split(
    checkpoint_path: Path | str,
    manifest_parquet: Path | str,
    evidence_dir: Path | str,
    split: str = "val_model_selection",
    device_str: str = "cuda:0",
    batch_size: int = 128,
    num_workers: int = 8,
    seed: Optional[int] = None,
    split_seed: int = 42,
) -> Tuple[Dict[str, float], List[SingleSpectrumPred]]:
    """Evaluates a single model checkpoint on the specified evaluation split."""
    device = torch.device(device_str if torch.cuda.is_available() else "cpu")
    ev_path = Path(evidence_dir).resolve()
    cleaned_dir = Path(manifest_parquet).parent.parent

    # 1. Load model from checkpoint and detect seed
    ckpt = torch.load(checkpoint_path, map_location="cpu", weights_only=True)
    if seed is None:
        seed = int(ckpt.get("seed", 42))

    pm = ProtocolManager(data_cleaned_dir=cleaned_dir)
    val_map = pm.get_val_subsplit_mapping(seed=split_seed)

    # 2. Load manifest records for split
    con = duckdb.connect()
    base_split = "val" if split.startswith("val") else split
    q = f"""
    SELECT record_uid, spectrum_uid, csa_json, leakage_group_id
    FROM '{manifest_parquet}'
    WHERE split = '{base_split}'
      AND rerank_record_candidate = true
    ORDER BY record_uid
    """
    rows = con.execute(q).fetchall()

    records = []
    missing_evidence = []
    for r in rows:
        rec_uid = str(r[0])
        lg_id = str(r[3])
        if base_split == "val":
            effective_split = val_map.get(lg_id, "val_model_selection")
            if effective_split != split:
                continue
        ev_file = ev_path / f"{rec_uid}.evidence.json"
        if ev_file.exists():
            records.append({
                "record_uid": rec_uid,
                "spectrum_uid": str(r[1]),
                "evidence_file": str(ev_file),
                "csa_json": r[2],
                "leakage_group_id": lg_id,
            })
        else:
            missing_evidence.append(rec_uid)
    if missing_evidence:
        raise ValueError(f"{len(missing_evidence)} missing evidence records; evaluation cohort cannot be filtered")

    budget_cfg = BudgetConfig(max_csa_per_spectrum=20, max_chain_candidates_per_csa=5)
    ev_files = [r["evidence_file"] for r in records]
    labels_dict = {}
    for r in records:
        try:
            cj = json.loads(r["csa_json"]) if isinstance(r["csa_json"], str) else r["csa_json"]
            labels_dict[r["record_uid"]] = (str(cj[0]), str(cj[1]), str(cj[2]))
        except Exception:
            pass

    dataset = EvidenceDataset(ev_files, labels=labels_dict, budget=budget_cfg)
    dataloader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=False,
        num_workers=num_workers,
        pin_memory=torch.cuda.is_available(),
        collate_fn=lambda items: collate_evidence_batch(items, budget=budget_cfg),
    )

    baseline_scale = float(ckpt.get("baseline_scale", 1.0))
    model_config = ckpt.get("model_config")
    if model_config is None:
        raise ValueError("Legacy checkpoint lacks explicit model_config")
    rerank_cfg = RerankConfig.from_dict(model_config)
    rerank_cfg.pooling_fusion.baseline_scale = baseline_scale
    model = CandidateRelationReranker(rerank_cfg)
    model.load_state_dict(ckpt["model_state"], strict=True)
    model.to(device)
    model.eval()

    # 3. Evaluate records
    preds: List[SingleSpectrumPred] = []
    total_valid = 0
    top1_correct = 0
    top3_correct = 0
    top5_correct = 0
    mrr_sum = 0.0

    rec_to_group = {r["record_uid"]: r["leakage_group_id"] for r in records}

    with torch.no_grad():
        for batch in dataloader:
            precursor_mz = batch.precursor_mz.to(device)
            polarity = batch.polarity.to(device)
            peak_mz = batch.peak_mz.to(device)
            peak_intensity = batch.peak_intensity.to(device)
            peak_mask = batch.peak_mask.to(device)
            csa_baseline_scores = batch.csa_baseline_scores.to(device)
            gb = batch.graph_batch.to(device)

            if device.type == "cuda" and torch.cuda.is_bf16_supported():
                with torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
                    out = model(
                        precursor_mz=precursor_mz,
                        polarity=polarity,
                        peak_mz=peak_mz,
                        peak_intensity=peak_intensity,
                        peak_mask=peak_mask,
                        graph_batch=gb,
                        csa_baseline_scores=csa_baseline_scores,
                    )
            else:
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
                rec_uid = batch.spectrum_uids[b_idx]
                true_csa = batch.true_csas[b_idx]
                lg_id = rec_to_group.get(rec_uid, "unknown")

                csa_mask = gb.csa_to_spectrum == b_idx
                csa_indices = torch.nonzero(csa_mask, as_tuple=False).squeeze(-1).tolist()
                spec_csa_keys = [gb.csa_keys[i] for i in csa_indices]
                spec_model_scores = [float(out.s_H[i].item()) for i in csa_indices]
                spec_base_scores = [float(csa_baseline_scores[i].item()) for i in csa_indices]

                # Model rank
                model_order = sorted(range(len(spec_model_scores)), key=lambda i: spec_model_scores[i], reverse=True)
                ranked_model_csas = [spec_csa_keys[i] for i in model_order]

                # Baseline rank
                base_order = sorted(range(len(spec_base_scores)), key=lambda i: spec_base_scores[i], reverse=True)
                ranked_base_csas = [spec_csa_keys[i] for i in base_order]

                truth_in_budget = False
                model_rank = None
                base_rank = None

                if true_csa is not None:
                    total_valid += 1
                    for r_idx, csa in enumerate(ranked_model_csas, start=1):
                        if csa == true_csa:
                            model_rank = r_idx
                            truth_in_budget = True
                            break
                    for r_idx, csa in enumerate(ranked_base_csas, start=1):
                        if csa == true_csa:
                            base_rank = r_idx
                            break

                b_top1 = 1 if base_rank == 1 else 0
                b_top3 = 1 if (base_rank is not None and base_rank <= 3) else 0
                b_top5 = 1 if (base_rank is not None and base_rank <= 5) else 0
                b_rr = 1.0 / base_rank if base_rank is not None else 0.0

                m_top1 = 1 if model_rank == 1 else 0
                m_top3 = 1 if (model_rank is not None and model_rank <= 3) else 0
                m_top5 = 1 if (model_rank is not None and model_rank <= 5) else 0
                m_rr = 1.0 / model_rank if model_rank is not None else 0.0

                is_win = (b_top1 == 0 and m_top1 == 1)
                is_loss = (b_top1 == 1 and m_top1 == 0)
                is_tie = (b_top1 == m_top1)

                if m_top1:
                    top1_correct += 1
                if m_top3:
                    top3_correct += 1
                if m_top5:
                    top5_correct += 1
                mrr_sum += m_rr

                preds.append(
                    SingleSpectrumPred(
                        record_uid=rec_uid,
                        spectrum_uid=batch.spectrum_uids[b_idx],
                        leakage_group_id=lg_id,
                        truth_csa=true_csa,
                        candidate_csas=spec_csa_keys,
                        baseline_scores=spec_base_scores,
                        model_scores=spec_model_scores,
                        truth_in_budget=truth_in_budget,
                        baseline_rank=base_rank,
                        model_rank=model_rank,
                        baseline_mrr=b_rr,
                        model_mrr=m_rr,
                        baseline_top1=b_top1,
                        model_top1=m_top1,
                        baseline_top3=b_top3,
                        model_top3=m_top3,
                        baseline_top5=b_top5,
                        model_top5=m_top5,
                        is_win=is_win,
                        is_loss=is_loss,
                        is_tie=is_tie,
                    )
                )

    N = max(total_valid, 1)
    metrics = {
        "total_records": len(preds),
        "valid_evaluated": total_valid,
        "candidate_recall": sum(1 for p in preds if p.truth_in_budget) / N,
        "top1": top1_correct / N,
        "top3": top3_correct / N,
        "top5": top5_correct / N,
        "mrr": mrr_sum / N,
        "wins": sum(1 for p in preds if p.is_win),
        "losses": sum(1 for p in preds if p.is_loss),
        "net_win": sum(1 for p in preds if p.is_win) - sum(1 for p in preds if p.is_loss),
    }
    return metrics, preds


def compute_paired_cluster_bootstrap(
    preds_a: List[SingleSpectrumPred],
    preds_b: List[SingleSpectrumPred],
    n_resamples: int = 2000,
    seed: int = 42,
) -> Dict[str, Any]:
    """Computes paired cluster bootstrap CI clustered by leakage_group_id."""
    rng = np.random.default_rng(seed)
    map_a = {p.record_uid: p for p in preds_a}
    map_b = {p.record_uid: p for p in preds_b}
    if len(map_a) != len(preds_a) or len(map_b) != len(preds_b):
        raise ValueError("Duplicate record UID in paired evaluation")
    if set(map_a) != set(map_b):
        raise ValueError("Paired evaluation requires identical record UIDs")
    for uid in map_a:
        if map_a[uid].leakage_group_id != map_b[uid].leakage_group_id:
            raise ValueError("Paired leakage groups differ")
    preds_b = [map_b[p.record_uid] for p in preds_a]

    # Group predictions by leakage_group_id
    groups_a: Dict[str, List[SingleSpectrumPred]] = defaultdict(list)
    groups_b: Dict[str, List[SingleSpectrumPred]] = defaultdict(list)

    for p in preds_a:
        groups_a[p.leakage_group_id].append(p)
    for p in preds_b:
        groups_b[p.leakage_group_id].append(p)

    unique_groups = sorted(list(set(groups_a.keys()) & set(groups_b.keys())))
    num_groups = len(unique_groups)
    if not num_groups:
        raise ValueError("Empty paired evaluation")

    delta_mrrs = []
    delta_top1s = []

    for _ in range(n_resamples):
        sampled_groups = rng.choice(unique_groups, size=num_groups, replace=True)
        mrr_a_sum = 0.0
        mrr_b_sum = 0.0
        top1_a_sum = 0.0
        top1_b_sum = 0.0
        total_items = 0

        for g in sampled_groups:
            items_a = groups_a[g]
            items_b = groups_b[g]
            total_items += len(items_a)
            for pa, pb in zip(items_a, items_b):
                mrr_a_sum += pa.model_mrr
                mrr_b_sum += pb.model_mrr
                top1_a_sum += pa.model_top1
                top1_b_sum += pb.model_top1

        if total_items > 0:
            delta_mrrs.append((mrr_a_sum - mrr_b_sum) / total_items)
            delta_top1s.append((top1_a_sum - top1_b_sum) / total_items)

    delta_mrr_arr = np.array(delta_mrrs)
    delta_top1_arr = np.array(delta_top1s)

    mrr_ci_low, mrr_ci_high = np.percentile(delta_mrr_arr, [2.5, 97.5])
    top1_ci_low, top1_ci_high = np.percentile(delta_top1_arr, [2.5, 97.5])
    p_val_mrr = float(np.mean(delta_mrr_arr <= 0.0))

    return {
        "n_resamples": n_resamples,
        "num_clusters": num_groups,
        "delta_mrr_mean": float(np.mean(delta_mrr_arr)),
        "delta_mrr_ci95": [float(mrr_ci_low), float(mrr_ci_high)],
        "p_val_mrr": p_val_mrr,
        "delta_top1_mean": float(np.mean(delta_top1_arr)),
        "delta_top1_ci95": [float(top1_ci_low), float(top1_ci_high)],
        "significant": bool(mrr_ci_low > 0.0),
    }


def main():
    parser = argparse.ArgumentParser(description="Phase 6 Model Evaluation and Comparison Suite")
    parser.add_argument("--manifest", type=str, default="/data1/xiahy/software/graph/data_cleaned_v2/manifests/rerank_candidates.parquet")
    parser.add_argument("--evidence-dir", type=str, default="/data1/xiahy/software/graph/artifacts/v2_training/evidence")
    parser.add_argument("--checkpoints", nargs="+", help="Checkpoints to evaluate", default=[])
    parser.add_argument("--output-json", type=str, default="/data1/xiahy/software/graph/artifacts/v2_training/evaluation_summary.json")
    parser.add_argument("--split", type=str, default="val_model_selection")
    parser.add_argument("--device", type=str, default="cuda:0")
    args = parser.parse_args()

    results = {}
    all_preds = {}

    for ckpt_p in args.checkpoints:
        p = Path(ckpt_p)
        name = p.parent.name if p.name in ("best_mrr.pt", "last.pt") else p.stem
        print(f"Evaluating: {name} ({ckpt_p})...")
        metrics, preds = evaluate_checkpoint_on_split(
            checkpoint_path=p,
            manifest_parquet=args.manifest,
            evidence_dir=args.evidence_dir,
            split=args.split,
            device_str=args.device,
        )
        results[name] = metrics
        all_preds[name] = preds
        print(f"  [{name}] MRR: {metrics['mrr']:.4f} | Top1: {metrics['top1']:.2%} | Top3: {metrics['top3']:.2%} | NetWin: {metrics['net_win']}")

    # Paired cluster bootstrap comparisons by seed
    bootstrap_comparisons = {}
    seeds = [17, 29, 43]
    for s in seeds:
        a1_k = f"rerank_a1_scratch_s{s}"
        a2_k = f"rerank_a2_theory_s{s}"
        a3_k = f"rerank_a3_adapt_s{s}"

        if a1_k in all_preds:
            a0_preds = [
                SingleSpectrumPred(
                    record_uid=p.record_uid,
                    spectrum_uid=p.spectrum_uid,
                    leakage_group_id=p.leakage_group_id,
                    truth_csa=p.truth_csa,
                    candidate_csas=p.candidate_csas,
                    baseline_scores=p.baseline_scores,
                    model_scores=p.baseline_scores,
                    truth_in_budget=p.truth_in_budget,
                    baseline_rank=p.baseline_rank,
                    model_rank=p.baseline_rank,
                    baseline_mrr=p.baseline_mrr,
                    model_mrr=p.baseline_mrr,
                    baseline_top1=p.baseline_top1,
                    model_top1=p.baseline_top1,
                    baseline_top3=p.baseline_top3,
                    model_top3=p.baseline_top3,
                    baseline_top5=p.baseline_top5,
                    model_top5=p.baseline_top5,
                    is_win=False,
                    is_loss=False,
                    is_tie=True,
                )
                for p in all_preds[a1_k]
            ]
            print(f"Running Bootstrap: A1 vs A0 (Seed {s})...")
            bootstrap_comparisons[f"A1_vs_A0_s{s}"] = compute_paired_cluster_bootstrap(all_preds[a1_k], a0_preds)

        if a2_k in all_preds and a1_k in all_preds:
            print(f"Running Bootstrap: A2 vs A1 (Seed {s})...")
            bootstrap_comparisons[f"A2_vs_A1_s{s}"] = compute_paired_cluster_bootstrap(all_preds[a2_k], all_preds[a1_k])

        if a3_k in all_preds and a2_k in all_preds:
            print(f"Running Bootstrap: A3 vs A2 (Seed {s})...")
            bootstrap_comparisons[f"A3_vs_A2_s{s}"] = compute_paired_cluster_bootstrap(all_preds[a3_k], all_preds[a2_k])

        if a3_k in all_preds and a1_k in all_preds:
            print(f"Running Bootstrap: A3 vs A0 (Seed {s})...")
            bootstrap_comparisons[f"A3_vs_A0_s{s}"] = compute_paired_cluster_bootstrap(all_preds[a3_k], a0_preds)

    full_output = {
        "models": results,
        "bootstrap_comparisons": bootstrap_comparisons,
    }

    # Save summary
    out_file = Path(args.output_json)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    with open(out_file, "w", encoding="utf-8") as f:
        json.dump(full_output, f, indent=2)
    print(f"\nSaved evaluation summary to: {out_file}")


if __name__ == "__main__":
    main()
