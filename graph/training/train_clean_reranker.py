"""Clean Relational Evidence Reranker Training Script.

Fixes the P0 issues from the 100w in-silico pretraining:
1. Full Candidate Relational Graphs (P, F, R nodes, Fourier neutral loss edges, chain edges).
2. Elimination of Unexplained Spectrum Shortcut (variant='no_unexplained').
3. Bounded Residual Fusion (|r| <= 0.05) to prevent overturning valid baseline scores.
4. Physical zero-match fallback (zero_match_residual_zero=True) for candidates with zero fragment matches.
5. Vocabulary-aware Class/Subclass/Adduct identity embedding.
"""
from __future__ import annotations

import argparse
import json
from multiprocessing import Pool
import os
from pathlib import Path
import pickle
import time
from typing import Any, Dict, List, Optional

import lmdb
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, Dataset

from graph.rerank.config import RerankConfig
from graph.rerank.collate_fullgraph import collate_fullgraph_batch
from graph.rerank.baseline_scaler import BaselineScaler
from graph.rerank.loss import ListwiseRankingLoss
from graph.rerank.model import CandidateRelationReranker


ARCHS = {
    "base": {"d_model": 128, "enc_layers": 2, "enc_heads": 4, "ffn_dim": 256, "gnn_layers": 3, "gnn_heads": 4},
    "large": {"d_model": 256, "enc_layers": 4, "enc_heads": 8, "ffn_dim": 512, "gnn_layers": 4, "gnn_heads": 8},
    "xlarge": {"d_model": 384, "enc_layers": 6, "enc_heads": 8, "ffn_dim": 768, "gnn_layers": 4, "gnn_heads": 8},
}


def apply_arch(cfg: RerankConfig, arch_name: str) -> RerankConfig:
    a = ARCHS[arch_name]
    cfg.spectrum_encoder.d_model = a["d_model"]
    cfg.spectrum_encoder.num_layers = a["enc_layers"]
    cfg.spectrum_encoder.num_heads = a["enc_heads"]
    cfg.spectrum_encoder.ffn_dim = a["ffn_dim"]
    cfg.gnn.node_dim = a["d_model"]
    cfg.gnn.num_layers = a["gnn_layers"]
    cfg.gnn.num_heads = a["gnn_heads"]
    return cfg


class MonaTheoreticalDataset(Dataset):
    """Zero-copy dataset accessing spectra and candidate graphs from LMDB."""

    def __init__(self, lmdb_path: str | Path, uids: Optional[List[str]] = None, check_keys: bool = False) -> None:
        self.lmdb_path = str(lmdb_path)
        self.uids = uids
        if self.uids is not None:
            if check_keys:
                env = lmdb.open(self.lmdb_path, readonly=True, lock=False)
                with env.begin() as txn:
                    self.uids = [k for k in self.uids if txn.get(k.encode("utf-8")) is not None]
                env.close()
        else:
            env = lmdb.open(self.lmdb_path, readonly=True, lock=False)
            with env.begin() as txn:
                cursor = txn.cursor()
                self.uids = [k.decode("utf-8") for k in cursor.iternext(keys=True, values=False)]
            env.close()
        self.length = len(self.uids)
        self.env: Optional[lmdb.Environment] = None

    def _init_env(self) -> None:
        if self.env is None:
            self.env = lmdb.open(
                self.lmdb_path,
                readonly=True,
                lock=False,
                readahead=False,
                meminit=False,
                max_readers=256,
            )

    def __len__(self) -> int:
        return self.length

    def __getitem__(self, idx: int) -> Dict[str, Any]:
        self._init_env()
        assert self.env is not None
        uid = self.uids[idx]
        with self.env.begin() as txn:
            raw = txn.get(uid.encode("utf-8"))
            if raw is None:
                raise KeyError(f"Key {uid} not in LMDB")
            data = pickle.loads(raw)
        return data


def fit_baseline_scale(
    lmdb_path: str | Path,
    uids: List[str],
    max_spectra: int = 50_000,
) -> float:
    """Fit B = P99(|b_H|) on training split."""
    n = len(uids)
    if n == 0:
        return 1.0
    stride = max(1, n // max_spectra)
    scores: List[float] = []
    env = lmdb.open(str(lmdb_path), readonly=True, lock=False, readahead=False, meminit=False)
    try:
        with env.begin() as txn:
            for i in range(0, n, stride):
                raw = txn.get(uids[i].encode("utf-8"))
                if raw is None:
                    continue
                rec = pickle.loads(raw)
                best: Dict[Any, float] = {}
                for cand in rec.get("candidates", []):
                    key = cand.get("csa_key")
                    key = tuple(key) if isinstance(key, (list, tuple)) else str(key)
                    s = float(cand.get("score", 0.0))
                    if s > best.get(key, float("-inf")):
                        best[key] = s
                scores.extend(best.values())
    finally:
        env.close()
    return BaselineScaler.compute_p99_scale(scores)


def evaluate_clean(
    model: CandidateRelationReranker,
    loader: DataLoader,
    device: torch.device,
    max_eval_batches: int = 50,
) -> Dict[str, float]:
    """Validation evaluation on clean candidate reranker."""
    model.eval()
    top1_c = 0
    top3_c = 0
    top5_c = 0
    mrr_sum = 0.0
    total = 0

    with torch.no_grad():
        for b_i, batch in enumerate(loader):
            if b_i >= max_eval_batches:
                break
            gb = batch["graph_batch"].to(device)
            precursor_mz = batch["precursor_mz"].to(device)
            polarity = batch["polarity"].to(device)
            peak_mz = batch["peak_mz"].to(device)
            peak_intensity = batch["peak_intensity"].to(device)
            peak_mask = batch["peak_mask"].to(device)
            csa_baselines = batch["csa_baselines"].to(device)

            with torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
                out = model(
                    precursor_mz=precursor_mz,
                    polarity=polarity,
                    peak_mz=peak_mz,
                    peak_intensity=peak_intensity,
                    peak_mask=peak_mask,
                    graph_batch=gb,
                    csa_baseline_scores=csa_baselines,
                )

            csa_spec_cpu = gb.csa_to_spectrum.detach().cpu().numpy()
            csa_groups: Dict[int, List[int]] = {}
            for i, s_idx in enumerate(csa_spec_cpu):
                csa_groups.setdefault(int(s_idx), []).append(i)

            B = len(batch["spectrum_uids"])
            scores = out.s_H.detach().cpu().numpy()

            for b_idx in range(B):
                csa_indices = csa_groups.get(b_idx, [])
                if not csa_indices:
                    continue
                targets = batch["target_indices_per_spectrum"][b_idx]
                if not targets:
                    continue

                spec_scores = [scores[i] for i in csa_indices]
                ranked_order = sorted(range(len(spec_scores)), key=lambda i: spec_scores[i], reverse=True)
                ranked_abs_csas = [csa_indices[i] for i in ranked_order]

                rank = None
                for r_idx, csa_idx in enumerate(ranked_abs_csas, start=1):
                    if csa_idx in targets:
                        rank = r_idx
                        break

                if rank is not None:
                    if rank == 1:
                        top1_c += 1
                    if rank <= 3:
                        top3_c += 1
                    if rank <= 5:
                        top5_c += 1
                    mrr_sum += 1.0 / rank
                total += 1

    N = max(total, 1)
    return {
        "val_mrr": mrr_sum / N,
        "val_top1": top1_c / N,
        "val_top3": top3_c / N,
        "val_top5": top5_c / N,
        "val_total": total,
    }


def main():
    parser = argparse.ArgumentParser(description="Clean Relational Reranker Retraining")
    parser.add_argument("--lmdb_path", type=str, required=True, help="Path to LMDB")
    parser.add_argument("--splits_path", type=str, required=True, help="Path to splits JSON")
    parser.add_argument("--output_dir", type=str, required=True, help="Output directory")
    parser.add_argument("--exp_name", type=str, default="clean_rerank_run", help="Experiment name")
    parser.add_argument("--device", type=str, default="cuda:0", help="CUDA device string")
    parser.add_argument("--batch_size", type=int, default=256, help="Batch size per step")
    parser.add_argument("--num_workers", type=int, default=6, help="DataLoader num workers")
    parser.add_argument("--epochs", type=int, default=3, help="Total training epochs")
    parser.add_argument("--lr", type=float, default=1e-4, help="Learning rate")
    parser.add_argument("--seed", type=int, default=42, help="Random seed")
    parser.add_argument("--arch", type=str, default="large", choices=sorted(ARCHS))
    parser.add_argument("--use_identity", action="store_true", help="Enable identity embeddings")
    parser.add_argument("--vocab_cache", type=str, default="", help="Path to vocab JSON")
    parser.add_argument("--baseline_scale", type=float, default=1.0, help="Baseline scale B (default 1.0, skips slow scan if > 0)")
    parser.add_argument("--max_residual_bound", type=float, default=0.05, help="Bounded residual limit")
    parser.add_argument("--variant", type=str, default="no_unexplained", help="GNN variant")
    parser.add_argument("--fusion_head", type=str, default="residual", help="Fusion head architecture")
    args = parser.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(args.seed)

    device = torch.device(args.device if torch.cuda.is_available() else "cpu")
    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"=== Starting Clean Reranker Retraining: {args.exp_name} ===")
    print(f"Device: {device} ({torch.cuda.get_device_name(device)})")
    print(f"LMDB: {args.lmdb_path}")
    print(f"Splits: {args.splits_path}")
    print(f"Output: {out_dir}")
    print(f"Batch Size: {args.batch_size} | LR: {args.lr} | Variant: {args.variant} | Fusion: {args.fusion_head} (bound={args.max_residual_bound})")

    with open(args.splits_path, "r", encoding="utf-8") as f:
        splits = json.load(f)
    train_keys = splits["train_theory_keys"]
    val_keys = splits["val_theory_keys"]
    print(f"Splits loaded: Train={len(train_keys):,}, Val={len(val_keys):,}")

    train_ds = MonaTheoreticalDataset(args.lmdb_path, uids=train_keys)
    val_ds = MonaTheoreticalDataset(args.lmdb_path, uids=val_keys)

    cfg = apply_arch(RerankConfig(), args.arch)
    cfg.gnn.variant = args.variant
    cfg.pooling_fusion.fusion_head = args.fusion_head
    cfg.pooling_fusion.max_residual_bound = args.max_residual_bound
    cfg.pooling_fusion.zero_match_residual_zero = True

    if args.use_identity and args.vocab_cache:
        vpath = Path(args.vocab_cache)
        if vpath.exists():
            cfg.candidate_vocabulary = json.loads(vpath.read_text())
            print(f"Loaded identity vocabulary from {vpath}")

    train_collate_fn = lambda b: collate_fullgraph_batch(b, cfg=cfg)
    val_collate_fn = lambda b: collate_fullgraph_batch(b, cfg=cfg)

    train_loader = DataLoader(
        train_ds,
        batch_size=args.batch_size,
        shuffle=True,
        num_workers=args.num_workers,
        pin_memory=True,
        persistent_workers=(args.num_workers > 0),
        prefetch_factor=2 if args.num_workers > 0 else None,
        collate_fn=train_collate_fn,
    )
    val_loader = DataLoader(
        val_ds,
        batch_size=args.batch_size,
        shuffle=False,
        num_workers=args.num_workers,
        pin_memory=True,
        persistent_workers=(args.num_workers > 0),
        prefetch_factor=2 if args.num_workers > 0 else None,
        collate_fn=val_collate_fn,
    )

    model = CandidateRelationReranker(cfg).to(device)
    total_params = sum(p.numel() for p in model.parameters())
    print(f"Initialized Clean CandidateRelationReranker: {total_params:,} parameters")

    if args.baseline_scale > 0:
        train_scale = args.baseline_scale
    else:
        train_scale = fit_baseline_scale(args.lmdb_path, train_ds.uids[:20000])
    model.set_baseline_scale(train_scale)
    print(f"Baseline scale B fitted: {train_scale:.4f}")

    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2, fused=True)
    loss_fn = ListwiseRankingLoss(res_lambda=1e-3, temperature=1.0)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=args.epochs, eta_min=1e-6)

    best_mrr = -1.0
    history = []
    n_train_batches = len(train_loader)
    print(f"Training loop: {args.epochs} epochs, {n_train_batches} batches/epoch (BS={args.batch_size})")

    for epoch in range(args.epochs):
        model.train()
        t0 = time.time()
        running_loss = 0.0
        total_steps = 0

        for b_i, batch in enumerate(train_loader):
            optimizer.zero_grad()

            gb = batch["graph_batch"].to(device)
            precursor_mz = batch["precursor_mz"].to(device)
            polarity = batch["polarity"].to(device)
            peak_mz = batch["peak_mz"].to(device)
            peak_intensity = batch["peak_intensity"].to(device)
            peak_mask = batch["peak_mask"].to(device)
            csa_baselines = batch["csa_baselines"].to(device)

            with torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
                out = model(
                    precursor_mz=precursor_mz,
                    polarity=polarity,
                    peak_mz=peak_mz,
                    peak_intensity=peak_intensity,
                    peak_mask=peak_mask,
                    graph_batch=gb,
                    csa_baseline_scores=csa_baselines,
                )

                csa_spec_cpu = gb.csa_to_spectrum.detach().cpu().numpy()
                csa_groups: Dict[int, List[int]] = {}
                for i, s_idx in enumerate(csa_spec_cpu):
                    csa_groups.setdefault(int(s_idx), []).append(i)

                B = len(batch["spectrum_uids"])
                batch_losses = []
                for b_idx in range(B):
                    csa_indices = csa_groups.get(b_idx, [])
                    if not csa_indices:
                        continue
                    abs_targets = batch["target_indices_per_spectrum"][b_idx]
                    csa_idx_map = {idx: i for i, idx in enumerate(csa_indices)}
                    rel_targets = [csa_idx_map[idx] for idx in abs_targets if idx in csa_idx_map]
                    if not rel_targets:
                        continue

                    spec_s_H = out.s_H[csa_indices]
                    spec_r_H = out.r_H[csa_indices]
                    loss_out = loss_fn(spec_s_H, spec_r_H, rel_targets)
                    if loss_out.is_valid:
                        batch_losses.append(loss_out.total_loss)

                if batch_losses:
                    loss = torch.stack(batch_losses).mean()
                else:
                    loss = out.s_H.mean() * 0.0

            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimizer.step()

            running_loss += float(loss.item())
            total_steps += 1

            if (b_i + 1) % 100 == 0 or (b_i + 1) == n_train_batches:
                elapsed = time.time() - t0
                step_speed = total_steps / max(elapsed, 0.1)
                spec_speed = step_speed * args.batch_size
                avg_l = running_loss / total_steps
                print(
                    f"[{args.exp_name}] Epoch {epoch+1:2d}/{args.epochs:2d} | "
                    f"Step {b_i+1:4d}/{n_train_batches:4d} | "
                    f"Loss: {loss.item():.4f} (Avg: {avg_l:.4f}) | "
                    f"Speed: {spec_speed:5.1f} spec/s | "
                    f"ETA: {(n_train_batches - b_i - 1)/step_speed/60:.1f}m",
                    flush=True,
                )

        scheduler.step()
        epoch_time = time.time() - t0
        train_loss = running_loss / max(total_steps, 1)

        print(f"Evaluating {args.exp_name} on validation set...")
        val_metrics = evaluate_clean(model, val_loader, device)
        val_mrr = val_metrics["val_mrr"]
        val_top1 = val_metrics["val_top1"]
        val_top3 = val_metrics["val_top3"]
        val_top5 = val_metrics["val_top5"]

        print(
            f"=== [{args.exp_name}] Epoch {epoch+1:2d} Summary ({epoch_time/60:.1f} min) ===\n"
            f"Train Loss: {train_loss:.4f} | Val MRR: {val_mrr:.4f} | "
            f"Val Top1: {val_top1:.2%} | Val Top3: {val_top3:.2%} | Val Top5: {val_top5:.2%}\n",
            flush=True,
        )

        history.append({
            "epoch": epoch + 1,
            "train_loss": train_loss,
            "val_mrr": val_mrr,
            "val_top1": val_top1,
            "val_top3": val_top3,
            "val_top5": val_top5,
            "epoch_time_s": epoch_time,
        })

        ckpt = {
            "epoch": epoch + 1,
            "model_state": model.state_dict(),
            "optimizer_state": optimizer.state_dict(),
            "config": cfg.to_dict(),
            "baseline_scale": train_scale,
            "val_mrr": val_mrr,
            "val_top1": val_top1,
            "history": history,
        }
        torch.save(ckpt, out_dir / "last.pt")
        if val_mrr > best_mrr:
            best_mrr = val_mrr
            torch.save(ckpt, out_dir / "best_checkpoint.pt")
            print(f"Saved new best checkpoint with Val MRR: {best_mrr:.4f}")

        with open(out_dir / "training_log.json", "w", encoding="utf-8") as f:
            json.dump(history, f, indent=2)

    print(f"=== Experiment {args.exp_name} completed successfully! Best Val MRR: {best_mrr:.4f} ===")


if __name__ == "__main__":
    main()
