"""Comprehensive Mass Spectrometry Evidence Ablation Study.

Evaluates the four core architectural hypotheses:
1. ghost_baseline: Old graph with all-generated ghost fragments & zeroed chemical features.
2. matched_only: Ghost fragments eliminated; strictly matched-only graph (P <-> F). Zero-match candidates receive residual = 0.
3. matched_plus_chem: Matched-only graph + authentic 12-dim fragment chemical semantics (C0, C1, C2, C01, HG, NL, Chain) + 10-dim chain descriptors.
4. full_evidence_complete: Matched-only + chemical semantics + 6-dim explicit physical evidence completeness vector [HG, NL, ChainCov, BasePeak, TIC, JointGate] with neural evidence gating.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import pickle
import sys
sys.path.insert(0, "/data1/xiahy/software")
import time
from typing import Any, Dict, List, Optional

import lmdb
import numpy as np
import torch
import torch.distributed as dist
import torch.nn as nn
from torch.nn.parallel import DistributedDataParallel as DDP
from torch.utils.data import DataLoader, Dataset
from torch.utils.data.distributed import DistributedSampler

from graph.rerank.config import RerankConfig
from graph.rerank.collate_fullgraph import collate_fullgraph_batch
from graph.rerank.baseline_scaler import BaselineScaler
from graph.rerank.loss import ListwiseRankingLoss
from graph.rerank.model import CandidateRelationReranker


class MonaTheoreticalDataset(Dataset):
    """Zero-copy dataset accessing spectra from LMDB."""

    def __init__(self, lmdb_path: str | Path, uids: Optional[List[str]] = None) -> None:
        self.lmdb_path = str(lmdb_path)
        self.uids = uids
        if self.uids is None:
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


def create_ablation_collate_fn(arm: str, cfg: RerankConfig):
    """Create batch collator tailored for each ablation arm."""
    def collate_fn(batch_samples):
        batch = collate_fullgraph_batch(batch_samples, cfg=cfg, max_peaks=64, max_cands_per_spec=16)
        gb = batch["graph_batch"]

        if arm == "ghost_baseline":
            # Mask chemical features to zero (reproducing the old zeroed bug)
            gb.frag_chem_attr = torch.zeros_like(gb.frag_chem_attr)
            gb.chain_chem_attr = torch.zeros_like(gb.chain_chem_attr)
            gb.evidence_vec = None
            gb.graph_neural_valid = torch.ones_like(gb.graph_neural_valid)
            gb.graph_match_valid = torch.ones_like(gb.graph_match_valid)

        elif arm == "matched_only":
            # Matched-only graph and zero-match invalidation, but with zeroed chemistry
            gb.frag_chem_attr = torch.zeros_like(gb.frag_chem_attr)
            gb.chain_chem_attr = torch.zeros_like(gb.chain_chem_attr)
            gb.evidence_vec = None

        elif arm == "matched_plus_chem":
            # Matched-only graph + real chemistry, but without evidence MLP
            gb.evidence_vec = None

        elif arm == "full_evidence_complete":
            # Everything enabled: matched-only + real chemistry + 6D evidence vector
            pass

        return batch
    return collate_fn


def evaluate_model(
    model: nn.Module,
    val_loader: DataLoader,
    device: torch.device,
    arm: str,
) -> Dict[str, float]:
    """Evaluate model ranking, pure neural accuracy, and class-specific metrics."""
    model.eval()
    total_samples = 0
    fused_top1_correct = 0
    fused_top3_correct = 0
    neural_top1_correct = 0
    reciprocal_ranks = []

    # Class-specific tracking
    pc_total = 0
    pc_fused_top1 = 0
    pc_neural_top1 = 0

    with torch.no_grad():
        for batch in val_loader:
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
                    pool_mode="hardmax",
                )

            s_H = out.s_H.float().cpu().numpy()
            delta_H = out.delta_H.float().cpu().numpy()
            csa_spec = gb.csa_to_spectrum.cpu().numpy()
            csa_keys = gb.csa_keys

            csa_groups: Dict[int, List[int]] = {}
            for i, s_idx in enumerate(csa_spec):
                csa_groups.setdefault(int(s_idx), []).append(i)

            B = len(batch["spectrum_uids"])
            for b_idx in range(B):
                csa_indices = csa_groups.get(b_idx, [])
                if not csa_indices:
                    continue
                abs_targets = batch["target_indices_per_spectrum"][b_idx]
                if not abs_targets:
                    continue
                target_csa = abs_targets[0]
                if target_csa not in csa_indices:
                    continue

                target_rel = csa_indices.index(target_csa)
                spec_scores = s_H[csa_indices]
                spec_neural = delta_H[csa_indices]

                # Fused ranking
                sorted_fused = np.argsort(-spec_scores)
                rank = int(np.where(sorted_fused == target_rel)[0][0]) + 1
                reciprocal_ranks.append(1.0 / rank)
                if rank == 1:
                    fused_top1_correct += 1
                if rank <= 3:
                    fused_top3_correct += 1

                # Pure Neural ranking (without baseline score!)
                sorted_neural = np.argsort(-spec_neural)
                neural_rank = int(np.where(sorted_neural == target_rel)[0][0]) + 1
                if neural_rank == 1:
                    neural_top1_correct += 1

                # Check if target is PC
                target_key = csa_keys[target_csa]
                if target_key[0] == "PC":
                    pc_total += 1
                    if rank == 1:
                        pc_fused_top1 += 1
                    if neural_rank == 1:
                        pc_neural_top1 += 1

                total_samples += 1

    mrr = float(np.mean(reciprocal_ranks)) if reciprocal_ranks else 0.0
    top1 = float(fused_top1_correct / max(total_samples, 1)) * 100.0
    top3 = float(fused_top3_correct / max(total_samples, 1)) * 100.0
    neural_top1 = float(neural_top1_correct / max(total_samples, 1)) * 100.0

    pc_top1 = float(pc_fused_top1 / max(pc_total, 1)) * 100.0 if pc_total > 0 else 0.0
    pc_n_top1 = float(pc_neural_top1 / max(pc_total, 1)) * 100.0 if pc_total > 0 else 0.0

    return {
        "mrr": mrr,
        "top1": top1,
        "top3": top3,
        "pure_neural_top1": neural_top1,
        "pc_total": pc_total,
        "pc_top1": pc_top1,
        "pc_pure_neural_top1": pc_n_top1,
        "total_evaluated": total_samples,
    }


def main():
    parser = argparse.ArgumentParser(description="Run Mass Spectrometry Evidence Ablation")
    parser.add_argument("--arm", type=str, required=True,
                        choices=["ghost_baseline", "matched_only", "matched_plus_chem", "full_evidence_complete"])
    parser.add_argument("--lmdb_path", type=str, default="/data1/xiahy/software/graph/artifacts/v2_training/mona_lmdb/mona_post_arbitration_top50.lmdb")
    parser.add_argument("--splits_path", type=str, default="/data1/xiahy/software/graph/artifacts/v2_training/mona_nature_splits.json")
    parser.add_argument("--vocab_cache", type=str, default="/data1/xiahy/software/graph/corpus_3way_merged/candidate_vocab_369w.json")
    parser.add_argument("--output_dir", type=str, required=True)
    parser.add_argument("--batch_size", type=int, default=512)
    parser.add_argument("--num_workers", type=int, default=6)
    parser.add_argument("--epochs", type=int, default=3)
    parser.add_argument("--lr", type=float, default=1e-4)
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--max_residual_bound", type=float, default=0.05)
    parser.add_argument("--resume", type=str, default=None, help="Path to checkpoint to resume training from")
    args = parser.parse_args()

    is_ddp = "WORLD_SIZE" in os.environ and int(os.environ.get("WORLD_SIZE", "1")) > 1
    if is_ddp:
        dist.init_process_group("nccl")
        rank = int(os.environ["RANK"])
        world_size = int(os.environ["WORLD_SIZE"])
        local_rank = int(os.environ["LOCAL_RANK"])
        device = torch.device(f"cuda:{local_rank}")
        torch.cuda.set_device(device)
    else:
        rank = 0
        world_size = 1
        local_rank = 0
        device = torch.device(args.device if torch.cuda.is_available() else "cpu")

    if rank == 0:
        os.makedirs(args.output_dir, exist_ok=True)
        print(f"=== Starting Ablation Arm: {args.arm} (DDP={is_ddp}, world_size={world_size}) on {device} ===")

    with open(args.splits_path, "r", encoding="utf-8") as f:
        splits = json.load(f)
    train_keys = splits["train_theory_keys"]
    val_keys = splits["val_theory_keys"][:5000]  # Standard 5k validation subset for fast, robust evaluation
    if rank == 0:
        print(f"Dataset splits: Train={len(train_keys):,}, Val={len(val_keys):,}")

    train_ds = MonaTheoreticalDataset(args.lmdb_path, uids=train_keys)
    val_ds = MonaTheoreticalDataset(args.lmdb_path, uids=val_keys)

    cfg = RerankConfig()
    cfg.pooling_fusion.max_residual_bound = args.max_residual_bound
    cfg.pooling_fusion.zero_match_residual_zero = (args.arm != "ghost_baseline")
    cfg.pooling_fusion.use_evidence_mlp = (args.arm == "full_evidence_complete")

    if args.vocab_cache and Path(args.vocab_cache).exists():
        cfg.candidate_vocabulary = json.loads(Path(args.vocab_cache).read_text())
        if rank == 0:
            print(f"Loaded identity vocabulary from {args.vocab_cache}")

    collate_fn = create_ablation_collate_fn(args.arm, cfg)

    train_sampler = DistributedSampler(train_ds, shuffle=True) if is_ddp else None
    train_loader = DataLoader(
        train_ds,
        batch_size=args.batch_size,
        shuffle=(train_sampler is None),
        sampler=train_sampler,
        num_workers=args.num_workers,
        pin_memory=True,
        persistent_workers=(args.num_workers > 0),
        prefetch_factor=2 if args.num_workers > 0 else None,
        collate_fn=collate_fn,
    )
    val_loader = DataLoader(
        val_ds,
        batch_size=args.batch_size,
        shuffle=False,
        num_workers=args.num_workers,
        pin_memory=True,
        persistent_workers=(args.num_workers > 0),
        prefetch_factor=2 if args.num_workers > 0 else None,
        collate_fn=collate_fn,
    )

    model = CandidateRelationReranker(cfg).to(device)
    total_params = sum(p.numel() for p in model.parameters())
    if rank == 0:
        print(f"Initialized CandidateRelationReranker [{args.arm}]: {total_params:,} parameters")

    if is_ddp:
        model = DDP(model, device_ids=[local_rank], find_unused_parameters=True)

    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2)
    loss_fn = ListwiseRankingLoss(res_lambda=1e-3, temperature=1.0)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=args.epochs, eta_min=1e-6)

    best_mrr = -1.0
    history = []
    start_epoch = 1

    if args.resume and os.path.isfile(args.resume):
        if rank == 0:
            print(f"Loading checkpoint to resume from {args.resume}...", flush=True)
        ckpt = torch.load(args.resume, map_location=device, weights_only=False)
        raw_m = model.module if is_ddp else model
        raw_m.load_state_dict(ckpt["model_state_dict"])
        if "optimizer_state_dict" in ckpt:
            try:
                optimizer.load_state_dict(ckpt["optimizer_state_dict"])
                if rank == 0:
                    print("Loaded optimizer state successfully.", flush=True)
            except Exception as e:
                if rank == 0:
                    print(f"Could not load optimizer state: {e}", flush=True)
        start_epoch = ckpt.get("epoch", 0) + 1
        best_mrr = ckpt.get("val_metrics", {}).get("mrr", -1.0)
        if rank == 0:
            print(f"Resuming training: starting at Epoch {start_epoch}, previous best MRR: {best_mrr:.4f}", flush=True)

        history_path = os.path.join(args.output_dir, "ablation_history.json")
        if os.path.isfile(history_path):
            try:
                with open(history_path, "r") as f:
                    history = json.load(f)
                if rank == 0:
                    print(f"Loaded existing history with {len(history)} entries.", flush=True)
            except Exception as e:
                if rank == 0:
                    print(f"Could not load existing history: {e}", flush=True)

    for epoch in range(start_epoch, args.epochs + 1):
        if is_ddp and train_sampler is not None:
            train_sampler.set_epoch(epoch)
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
            target_mask = batch["target_csa_mask"].to(device)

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

                s_H = out.s_H.float()
                r_H = out.r_H.float()
                csa_to_spec = gb.csa_to_spectrum
                B = len(batch["spectrum_uids"])

                cand_counts = torch.zeros(B, device=device, dtype=s_H.dtype).scatter_add(0, csa_to_spec, torch.ones_like(s_H))
                target_counts = torch.zeros(B, device=device, dtype=s_H.dtype).scatter_add(0, csa_to_spec, target_mask.float())
                valid = (cand_counts >= 2) & (target_counts >= 1) & (target_counts < cand_counts)

                max_val = torch.full((B,), -1e9, device=device, dtype=s_H.dtype).scatter_reduce(
                    0, csa_to_spec, s_H, reduce="amax", include_self=False
                )
                max_val = torch.where(cand_counts > 0, max_val, torch.zeros_like(max_val))
                safe_diff_all = torch.clamp(s_H - max_val[csa_to_spec], min=-100.0, max=50.0)
                exp_s = torch.exp(safe_diff_all)
                sum_exp = torch.zeros(B, device=device, dtype=s_H.dtype).scatter_add(0, csa_to_spec, exp_s)
                lse_all = torch.log(sum_exp.clamp(min=1e-12)) + max_val

                s_target = torch.where(target_mask, s_H, torch.tensor(-1e9, device=device, dtype=s_H.dtype))
                max_target = torch.full((B,), -1e9, device=device, dtype=s_H.dtype).scatter_reduce(
                    0, csa_to_spec, s_target, reduce="amax", include_self=False
                )
                max_target = torch.where(target_counts > 0, max_target, max_val)
                diff_target = torch.clamp(s_H - max_target[csa_to_spec], min=-100.0, max=50.0)
                safe_diff_target = torch.where(target_mask, diff_target, torch.tensor(-100.0, device=device, dtype=s_H.dtype))
                exp_target = torch.where(target_mask, torch.exp(safe_diff_target), torch.zeros_like(s_H))
                sum_exp_target = torch.zeros(B, device=device, dtype=s_H.dtype).scatter_add(0, csa_to_spec, exp_target)
                lse_target = torch.log(sum_exp_target.clamp(min=1e-12)) + max_target

                if valid.any():
                    rank_loss = (lse_all - lse_target)[valid].mean()
                    res_loss = 1e-3 * (r_H ** 2).mean()
                    loss = rank_loss + res_loss
                else:
                    loss = out.s_H.sum() * 0.0

            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=5.0)
            optimizer.step()
            running_loss += loss.item()
            total_steps += 1

            if rank == 0 and ((b_i + 1) % 50 == 0 or (b_i + 1) == len(train_loader)):
                elapsed = time.time() - t0
                rate = (b_i + 1) * args.batch_size * world_size / max(elapsed, 1e-3)
                eta = (len(train_loader) - (b_i + 1)) * args.batch_size * world_size / max(rate, 1e-3) / 60.0
                print(f"[{args.arm}] Epoch {epoch:2d}/{args.epochs:2d} | Step {b_i+1:4d}/{len(train_loader)} | Loss: {loss.item():.4f} (Avg: {running_loss/total_steps:.4f}) | Speed: {rate:.1f} spec/s | ETA: {eta:.1f}m", flush=True)

        scheduler.step()
        epoch_loss = running_loss / max(total_steps, 1)

        if rank == 0:
            print(f"Evaluating {args.arm} Epoch {epoch} on Validation Set...", flush=True)
            raw_model = model.module if is_ddp else model
            val_metrics = evaluate_model(raw_model, val_loader, device, args.arm)
            val_metrics["epoch"] = epoch
            val_metrics["train_loss"] = epoch_loss
            history.append(val_metrics)
            with open(os.path.join(args.output_dir, "ablation_history.json"), "w") as f:
                json.dump(history, f, indent=2)

            print(f"=== [{args.arm}] Epoch {epoch} Summary ===", flush=True)
            print(f"Train Loss: {epoch_loss:.4f} | Val MRR: {val_metrics['mrr']:.4f} | Val Top-1: {val_metrics['top1']:.2f}% | Pure Neural Top-1: {val_metrics['pure_neural_top1']:.2f}%", flush=True)
            print(f"PC Subset ({val_metrics['pc_total']} specs): Fused Top-1: {val_metrics['pc_top1']:.2f}% | Pure Neural Top-1: {val_metrics['pc_pure_neural_top1']:.2f}%", flush=True)

            if val_metrics["mrr"] > best_mrr:
                best_mrr = val_metrics["mrr"]
                torch.save({
                    "epoch": epoch,
                    "arm": args.arm,
                    "model_state_dict": raw_model.state_dict(),
                    "optimizer_state_dict": optimizer.state_dict(),
                    "cfg": cfg,
                    "val_metrics": val_metrics,
                }, os.path.join(args.output_dir, "best_checkpoint.pt"))
                print(f"Saved new best checkpoint with Val MRR: {best_mrr:.4f}", flush=True)

        if is_ddp:
            dist.barrier()

    if rank == 0:
        with open(os.path.join(args.output_dir, "ablation_history.json"), "w") as f:
            json.dump(history, f, indent=2)
        print(f"Ablation arm {args.arm} finished successfully!", flush=True)

    if is_ddp:
        dist.destroy_process_group()


if __name__ == "__main__":
    main()
