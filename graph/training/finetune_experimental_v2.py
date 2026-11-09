"""finetune_experimental_v2.py
Two-Stage Nature Protocol:
Stage 1: Pretrained on 1.01M in-silico theoretical spectra (Exp2_Post_Arbitration).
Stage 2: Fine-tuned on 55,060 real experimental spectra from precomputed_graphs.lmdb.
Evaluates and outputs exact before-and-after accuracy on 10,689 real experimental spectra.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import duckdb
import lmdb
import pickle
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, Dataset

from graph.rerank.config import RerankConfig
from graph.rerank.dataset import collate_precomputed_batch, SpectrumBatchData
from graph.rerank.loss import ListwiseRankingLoss
from graph.rerank.model import CandidateRelationReranker
from graph.rerank.train import compute_batch_loss


class PrecomputedExperimentalDataset(Dataset):
    """Zero-copy fast dataset accessing precomputed experimental graphs from LMDB."""

    def __init__(self, lmdb_path: str, records: List[Dict[str, Any]]) -> None:
        self.lmdb_path = str(lmdb_path)
        self.records = records
        self.env: Optional[lmdb.Environment] = None

    def _init_env(self) -> None:
        if self.env is None:
            self.env = lmdb.open(
                self.lmdb_path,
                readonly=True,
                lock=False,
                readahead=False,
                meminit=False,
                max_readers=128,
            )

    def __len__(self) -> int:
        return len(self.records)

    def __getitem__(self, idx: int) -> Tuple[Dict[str, Any], Any]:
        self._init_env()
        assert self.env is not None
        rec = self.records[idx]
        uid = rec["record_uid"]
        with self.env.begin() as txn:
            raw = txn.get(uid.encode("utf-8"))
            if raw is None:
                raise KeyError(f"Key {uid} not in LMDB")
            data = pickle.loads(raw)
        return data, rec["truth_csa"]


def evaluate_reranker(
    model: CandidateRelationReranker,
    loader: DataLoader,
    device: torch.device,
) -> Dict[str, Any]:
    """Evaluate baseline vs model rerank ranking metrics."""
    model.eval()
    top1_c = 0
    top3_c = 0
    top5_c = 0
    mrr_sum = 0.0

    base_top1_c = 0
    base_top3_c = 0
    base_top5_c = 0
    base_mrr_sum = 0.0

    wins = 0
    losses = 0
    ties = 0
    total = 0

    t0 = time.time()
    with torch.no_grad():
        for batch in loader:
            precursor_mz = batch.precursor_mz.to(device)
            polarity = batch.polarity.to(device)
            peak_mz = batch.peak_mz.to(device)
            peak_intensity = batch.peak_intensity.to(device)
            peak_mask = batch.peak_mask.to(device)
            csa_baseline_scores = batch.csa_baseline_scores.to(device)
            gb = batch.graph_batch.to(device)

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

            csa_spec_cpu = gb.csa_to_spectrum.detach().cpu().numpy()
            csa_groups: Dict[int, List[int]] = {}
            for i, s_idx in enumerate(csa_spec_cpu):
                csa_groups.setdefault(int(s_idx), []).append(i)

            B = len(batch.spectrum_uids)
            model_scores = out.s_H.detach().cpu().numpy()
            base_scores = csa_baseline_scores.detach().cpu().numpy()

            for b_i in range(B):
                true_csa = batch.true_csas[b_i]
                if true_csa is None:
                    continue

                csa_indices = csa_groups.get(b_i, [])
                if not csa_indices:
                    continue

                spec_csas = [gb.csa_keys[i] for i in csa_indices]
                spec_m_scores = [model_scores[i] for i in csa_indices]
                spec_b_scores = [base_scores[i] for i in csa_indices]

                # Model ranking
                m_order = sorted(range(len(spec_m_scores)), key=lambda i: spec_m_scores[i], reverse=True)
                ranked_m_csas = [spec_csas[i] for i in m_order]

                # Baseline ranking
                b_order = sorted(range(len(spec_b_scores)), key=lambda i: spec_b_scores[i], reverse=True)
                ranked_b_csas = [spec_csas[i] for i in b_order]

                m_rank = None
                for r_idx, csa in enumerate(ranked_m_csas, start=1):
                    if csa == true_csa:
                        m_rank = r_idx
                        break

                b_rank = None
                for r_idx, csa in enumerate(ranked_b_csas, start=1):
                    if csa == true_csa:
                        b_rank = r_idx
                        break

                if m_rank is not None:
                    if m_rank == 1:
                        top1_c += 1
                    if m_rank <= 3:
                        top3_c += 1
                    if m_rank <= 5:
                        top5_c += 1
                    mrr_sum += 1.0 / m_rank

                if b_rank is not None:
                    if b_rank == 1:
                        base_top1_c += 1
                    if b_rank <= 3:
                        base_top3_c += 1
                    if b_rank <= 5:
                        base_top5_c += 1
                    base_mrr_sum += 1.0 / b_rank

                if m_rank is not None and b_rank is not None:
                    if m_rank < b_rank:
                        wins += 1
                    elif m_rank > b_rank:
                        losses += 1
                    else:
                        ties += 1

                total += 1

    N = max(total, 1)
    return {
        "total": total,
        "elapsed_s": time.time() - t0,
        "model_top1": top1_c / N,
        "model_top3": top3_c / N,
        "model_top5": top5_c / N,
        "model_mrr": mrr_sum / N,
        "base_top1": base_top1_c / N,
        "base_top3": base_top3_c / N,
        "base_top5": base_top5_c / N,
        "base_mrr": base_mrr_sum / N,
        "wins": wins,
        "losses": losses,
        "ties": ties,
        "net_gain_top1": (top1_c - base_top1_c) / N,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--batch_size", type=int, default=64)
    parser.add_argument("--num_workers", type=int, default=8)
    parser.add_argument("--epochs", type=int, default=3)
    parser.add_argument("--lr", type=float, default=2e-5)
    args = parser.parse_args()

    device = torch.device(args.device if torch.cuda.is_available() else "cpu")
    print(f"=== Starting Experimental Fine-Tuning on {device} ({torch.cuda.get_device_name(device)}) ===")

    manifest_path = "graph/data_cleaned_v2/manifests/rerank_candidates.parquet"
    lmdb_path = "graph/artifacts/v2_training/precomputed_graphs.lmdb"
    pretrained_ckpt = "graph/artifacts/v2_training/exp2_post_arbitration/best_checkpoint.pt"
    output_dir = Path("graph/artifacts/v2_training/finetuned_experimental")
    output_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load train and val records
    con = duckdb.connect()
    rows = con.execute(f"""
        SELECT record_uid, split, csa_json 
        FROM '{manifest_path}' 
        WHERE rerank_record_candidate = true
    """).fetchall()

    env = lmdb.open(lmdb_path, readonly=True, max_readers=1, lock=False)
    train_recs = []
    val_recs = []
    with env.begin() as txn:
        for r_uid, split, csa_str in rows:
            if txn.get(r_uid.encode("utf-8")) is not None:
                try:
                    cj = json.loads(csa_str) if isinstance(csa_str, str) else csa_str
                    truth_csa = (str(cj[0]), str(cj[1]), str(cj[2]))
                except Exception:
                    truth_csa = None
                rec_dict = {"record_uid": r_uid, "truth_csa": truth_csa}
                if split == "train":
                    train_recs.append(rec_dict)
                elif split == "val":
                    val_recs.append(rec_dict)
    env.close()

    print(f"Loaded Experimental Cohorts: Train={len(train_recs):,} spectra, Val={len(val_recs):,} spectra")

    train_ds = PrecomputedExperimentalDataset(lmdb_path, train_recs)
    val_ds = PrecomputedExperimentalDataset(lmdb_path, val_recs)

    train_loader = DataLoader(
        train_ds,
        batch_size=args.batch_size,
        shuffle=True,
        num_workers=args.num_workers,
        pin_memory=True,
        persistent_workers=(args.num_workers > 0),
        prefetch_factor=2 if args.num_workers > 0 else None,
        collate_fn=collate_precomputed_batch,
    )

    val_loader = DataLoader(
        val_ds,
        batch_size=args.batch_size,
        shuffle=False,
        num_workers=args.num_workers,
        pin_memory=True,
        persistent_workers=(args.num_workers > 0),
        prefetch_factor=2 if args.num_workers > 0 else None,
        collate_fn=collate_precomputed_batch,
    )

    # 2. Build Rerank-Large and load Stage 1 in-silico pretrained weights
    cfg = RerankConfig()
    cfg.spectrum_encoder.d_model = 256
    cfg.spectrum_encoder.n_layers = 6
    cfg.spectrum_encoder.n_heads = 8
    cfg.spectrum_encoder.d_ff = 1024
    cfg.gnn.node_dim = 256
    cfg.gnn.n_layers = 4
    cfg.gnn.num_heads = 8

    model = CandidateRelationReranker(cfg).to(device)
    print(f"Loading Stage 1 In-Silico Pretrained Weights from {pretrained_ckpt}...")
    ckpt = torch.load(pretrained_ckpt, map_location="cpu", weights_only=False)
    missing, unexpected = model.load_state_dict(ckpt["model_state"], strict=False)
    print(f"Loaded successfully! (missing={len(missing)}, unexpected={len(unexpected)})")

    # 3. Pre-Finetune Baseline Evaluation
    print("\n--------------------------------------------------------------")
    print(f"Running PRE-FINETUNE Evaluation on {len(val_recs):,} Real Experimental Spectra...")
    print("--------------------------------------------------------------")
    metrics_before = evaluate_reranker(model, val_loader, device)
    print(
        f"BEFORE Fine-Tuning:\n"
        f"  Baseline Top-1: {metrics_before['base_top1']*100:6.2f}% | Top-3: {metrics_before['base_top3']*100:6.2f}% | MRR: {metrics_before['base_mrr']:6.4f}\n"
        f"  ZeroShot Top-1: {metrics_before['model_top1']*100:6.2f}% | Top-3: {metrics_before['model_top3']*100:6.2f}% | MRR: {metrics_before['model_mrr']:6.4f}\n"
    )

    # 4. Fine-Tuning Loop
    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2, fused=True)
    loss_fn = ListwiseRankingLoss(res_lambda=1e-3, temperature=1.0)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=args.epochs, eta_min=1e-6)

    n_batches = len(train_loader)
    print(f"Starting Fine-Tuning: {args.epochs} epochs, {n_batches} batches/epoch (BS={args.batch_size})")

    best_top1 = metrics_before["model_top1"]
    for epoch in range(args.epochs):
        model.train()
        t0 = time.time()
        running_loss = 0.0
        steps = 0

        for b_idx, batch in enumerate(train_loader):
            optimizer.zero_grad()
            with torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
                out, loss_res = compute_batch_loss(model, batch, loss_fn, device)

            loss_res.loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimizer.step()

            running_loss += float(loss_res.loss.item())
            steps += 1

            if (b_idx + 1) % 150 == 0 or (b_idx + 1) == n_batches:
                elapsed = time.time() - t0
                step_speed = steps / max(elapsed, 0.1)
                spec_speed = step_speed * args.batch_size
                print(
                    f"  Epoch {epoch+1}/{args.epochs} | Step {b_idx+1:4d}/{n_batches:4d} | "
                    f"Loss: {loss_res.loss.item():.4f} (Avg: {running_loss/steps:.4f}) | "
                    f"Speed: {spec_speed:5.1f} spec/s | ETA: {(n_batches - b_idx - 1)/step_speed:.0f}s",
                    flush=True,
                )

        scheduler.step()
        epoch_time = time.time() - t0

        # Evaluate at end of epoch
        eval_metrics = evaluate_reranker(model, val_loader, device)
        cur_top1 = eval_metrics["model_top1"]
        cur_mrr = eval_metrics["model_mrr"]
        net_gain = eval_metrics["net_gain_top1"]

        print(
            f"\n>>> Epoch {epoch+1} Completed ({epoch_time:.1f}s) <<<\n"
            f"  Train Loss : {running_loss/steps:.4f}\n"
            f"  Val Top-1  : {cur_top1*100:6.2f}% (Net Gain: {net_gain*100:+6.2f}% vs Baseline {eval_metrics['base_top1']*100:.2f}%)\n"
            f"  Val Top-3  : {eval_metrics['model_top3']*100:6.2f}%\n"
            f"  Val Top-5  : {eval_metrics['model_top5']*100:6.2f}%\n"
            f"  Val MRR    : {cur_mrr:6.4f}\n"
            f"  Wins/Losses: Wins={eval_metrics['wins']:,}, Losses={eval_metrics['losses']:,}, Ties={eval_metrics['ties']:,}\n"
        )

        if cur_top1 > best_top1:
            best_top1 = cur_top1
            save_path = output_dir / "best_finetuned_checkpoint.pt"
            torch.save({
                "epoch": epoch + 1,
                "model_state": model.state_dict(),
                "optimizer_state": optimizer.state_dict(),
                "config": cfg.to_dict(),
                "metrics": eval_metrics,
            }, save_path)
            print(f"  [Saved Best Fine-Tuned Checkpoint to {save_path}]")

    # 5. Final Report
    print("\n==============================================================")
    print("      FINAL COMPARISON: BEFORE vs AFTER FINE-TUNING          ")
    print("==============================================================")
    print(f"{'Method / Stage':<35} | {'Top-1':<9} | {'Top-3':<9} | {'Top-5':<9} | {'MRR':<8} | {'Net Win':<9}")
    print("-" * 88)
    print(f"{'LipidExplorer Baseline (Rule)':<35} | {metrics_before['base_top1']*100:6.2f}%   | {metrics_before['base_top3']*100:6.2f}%   | {metrics_before['base_top5']*100:6.2f}%   | {metrics_before['base_mrr']:6.4f}   | {'-':<9}")
    print(f"{'Before Fine-Tuning (Exp2 In-Silico)':<35} | {metrics_before['model_top1']*100:6.2f}%   | {metrics_before['model_top3']*100:6.2f}%   | {metrics_before['model_top5']*100:6.2f}%   | {metrics_before['model_mrr']:6.4f}   | {metrics_before['net_gain_top1']*100:+6.2f}%")
    print(f"{'After Fine-Tuning (Stage 2)':<35} | {eval_metrics['model_top1']*100:6.2f}%   | {eval_metrics['model_top3']*100:6.2f}%   | {eval_metrics['model_top5']*100:6.2f}%   | {eval_metrics['model_mrr']:6.4f}   | {eval_metrics['net_gain_top1']*100:+6.2f}%")

    with open(output_dir / "finetune_report.json", "w", encoding="utf-8") as f:
        json.dump({
            "before": metrics_before,
            "after": eval_metrics,
        }, f, indent=2)


if __name__ == "__main__":
    main()

