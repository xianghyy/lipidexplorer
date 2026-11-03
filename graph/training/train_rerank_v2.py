"""Phase 5: Supervised Candidate Relation Reranker Training and Fair Control Suite.

Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 9 & Section 13:
- Architectures:
  - A0: v2_rule_baseline (rule baseline only, evaluated in Phase 4)
  - A1: v2_native_scratch (random initialization)
  - A2: v2_native_theory (Phase 1 theoretical pretraining encoder)
  - A3: v2_native_theory_exp (Phase 2 theoretical+experimental adapted encoder)
- Seeds: 17, 29, 43
- Optimizer groups:
  - A1: full network lr=1e-4
  - A2/A3: Epoch 1-2 freeze encoder, then encoder lr=1e-5, remaining lr=1e-4
- Loss: Listwise Ranking Loss + residual penalty
- Metric: budget end-to-end MRR on val_model_selection
- Hardware: GPU 1 (RTX 3090, cuda:0 via CUDA_VISIBLE_DEVICES=1)
- WandB project: lipidexplorer
"""
from __future__ import annotations

import argparse
import copy
from dataclasses import asdict
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

os.environ.setdefault("WANDB_NETWORK_TIMEOUT", "30")
os.environ.setdefault("WANDB_SERVICE_WAIT", "30")

import numpy as np
import torch
import torch.nn as nn
from torch.optim import AdamW
from torch.utils.data import DataLoader
import yaml

import wandb
from graph.rerank.baseline_scaler import BaselineScaler
from graph.rerank.config import BudgetConfig, RerankConfig
from graph.rerank.dataset import EvidenceDataset, SpectrumBatchData, collate_evidence_batch
from graph.rerank.evidence import EvidenceSnapshot
from graph.rerank.loss import ListwiseRankingLoss
from graph.rerank.metrics import RankingMetricsAccumulator, RankingMetricsSummary
from graph.rerank.model import CandidateRelationReranker, RerankForwardOutput
from graph.rerank.train import compute_batch_loss
from graph.training.protocol import ProtocolManager


def load_evidence_manifest_dataset(
    manifest_parquet: Path | str,
    evidence_dir: Path | str,
    split: str,
    seed: int = 42,
    max_samples: Optional[int] = None,
    budget: Optional[BudgetConfig] = None,
    split_seed: int = 42,
    lmdb_path: Optional[str | Path] = None,
    precomputed_lmdb_path: Optional[str | Path] = None,
    in_memory: bool = False,
) -> Tuple[EvidenceDataset, List[str]]:
    """Loads EvidenceDataset strictly filtering eligible records with evidence available."""
    import duckdb

    ev_path = Path(evidence_dir).resolve()
    cleaned_dir = Path(manifest_parquet).parent.parent
    pm = ProtocolManager(data_cleaned_dir=cleaned_dir)
    val_map = pm.get_val_subsplit_mapping(seed=split_seed)

    lmdb_p = Path(lmdb_path).resolve() if lmdb_path else None
    if lmdb_p is None:
        candidate1 = ev_path.with_suffix(".lmdb")
        candidate2 = ev_path / "evidence.lmdb"
        if candidate1.exists():
            lmdb_p = candidate1
        elif candidate2.exists():
            lmdb_p = candidate2

    precomputed_lmdb_p = Path(precomputed_lmdb_path).resolve() if precomputed_lmdb_path else None
    if precomputed_lmdb_p is None:
        p_cand1 = ev_path.parent / "precomputed_graphs.lmdb"
        p_cand2 = ev_path / "precomputed_graphs.lmdb"
        if p_cand1.exists():
            precomputed_lmdb_p = p_cand1
        elif p_cand2.exists():
            precomputed_lmdb_p = p_cand2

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

    filtered_records = []
    missing_evidence = []
    has_lmdb = bool(lmdb_p is not None and lmdb_p.exists())

    for r in rows:
        rec_uid = str(r[0])
        lg_id = str(r[3])
        if base_split == "val":
            effective_split = val_map.get(lg_id, "val_model_selection")
            if effective_split != split:
                continue

        evidence_file = ev_path / f"{rec_uid}.evidence.json"
        if has_lmdb or evidence_file.exists():
            filtered_records.append(
                {
                    "record_uid": rec_uid,
                    "spectrum_uid": str(r[1]),
                    "evidence_file": str(evidence_file),
                    "csa_json": r[2],
                }
            )
        else:
            missing_evidence.append(rec_uid)

    if missing_evidence:
        raise ValueError(f"{len(missing_evidence)} records lack evidence in {split}; rebuild the fixed cohort")

    if max_samples:
        filtered_records = filtered_records[:max_samples]

    evidence_files = [r["evidence_file"] for r in filtered_records]
    labels: Dict[str, Any] = {}
    for r in filtered_records:
        try:
            csa = json.loads(r["csa_json"])
            val = tuple(csa) if isinstance(csa, list) else None
        except Exception:
            val = None
        labels[r["record_uid"]] = val
        labels[r["spectrum_uid"]] = val

    dataset = EvidenceDataset(
        evidence_files,
        labels=labels,
        budget=budget or BudgetConfig(max_csa_per_spectrum=20, max_chain_candidates_per_csa=5),
        lmdb_path=lmdb_p,
        precomputed_lmdb_path=precomputed_lmdb_p,
        in_memory=in_memory,
    )
    return dataset, [r["record_uid"] for r in filtered_records]


def build_optimizer_and_groups(
    model: CandidateRelationReranker,
    experiment_id: str,
    base_lr: float = 1e-4,
    encoder_lr: float = 1e-5,
    weight_decay: float = 1e-4,
    freeze_encoder: bool = False,
) -> AdamW:
    """Builds optimizer with parameter groups adhering to Section 9 protocol."""
    encoder_params = list(model.spectrum_encoder.parameters())
    encoder_param_ids = {id(p) for p in encoder_params}
    other_params = [p for p in model.parameters() if id(p) not in encoder_param_ids]

    if experiment_id == "v2_native_scratch":
        # A1: All parameters trained at base_lr
        for p in model.parameters():
            p.requires_grad = True
        return AdamW(model.parameters(), lr=base_lr, weight_decay=weight_decay)
    else:
        # A2 / A3: Two parameter groups with dynamic freeze policy
        if freeze_encoder:
            for p in encoder_params:
                p.requires_grad = False
            model.spectrum_encoder.eval()
            param_groups = [{"params": other_params, "lr": base_lr, "weight_decay": weight_decay}]
        else:
            for p in encoder_params:
                p.requires_grad = True
            model.spectrum_encoder.train()
            param_groups = [
                {"params": other_params, "lr": base_lr, "weight_decay": weight_decay},
                {"params": encoder_params, "lr": encoder_lr, "weight_decay": weight_decay},
            ]
        return AdamW(param_groups)


def evaluate_reranker(
    model: CandidateRelationReranker,
    dataloader: DataLoader,
    device: torch.device,
) -> Dict[str, float]:
    """Evaluates candidate relation reranker on validation dataset."""
    model.eval()
    total_valid = 0
    top1_correct = 0
    top3_correct = 0
    top5_correct = 0
    top20_correct = 0
    mrr_sum = 0.0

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
                true_csa = batch.true_csas[b_idx]
                if true_csa is None:
                    continue

                total_valid += 1
                csa_mask = gb.csa_to_spectrum == b_idx
                csa_indices = torch.nonzero(csa_mask, as_tuple=False).squeeze(-1).tolist()
                spec_csa_keys = [gb.csa_keys[i] for i in csa_indices]
                spec_reranks = [float(out.s_H[i].item()) for i in csa_indices]

                # Rank candidates descending by score
                ranked_order = sorted(range(len(spec_reranks)), key=lambda i: spec_reranks[i], reverse=True)
                ranked_csas = [spec_csa_keys[i] for i in ranked_order]

                rank = None
                for r_idx, csa in enumerate(ranked_csas, start=1):
                    if csa == true_csa:
                        rank = r_idx
                        break

                if rank is not None:
                    if rank == 1:
                        top1_correct += 1
                    if rank <= 3:
                        top3_correct += 1
                    if rank <= 5:
                        top5_correct += 1
                    if rank <= 20:
                        top20_correct += 1
                    mrr_sum += 1.0 / rank

    N = max(total_valid, 1)
    return {
        "val_total": total_valid,
        "val_top1": top1_correct / N,
        "val_top3": top3_correct / N,
        "val_top5": top5_correct / N,
        "val_top20": top20_correct / N,
        "val_mrr": mrr_sum / N,
    }


def train_rerank_model(
    config_path: Path | str,
    device_str: str = "cuda:0",
    smoke_test: bool = False,
    no_wandb: bool = False,
    override_seed: Optional[int] = None,
    override_batch_size: Optional[int] = None,
    override_lmdb_path: Optional[str] = None,
    override_resume: Optional[str | bool] = None,
    override_precomputed_lmdb_path: Optional[str] = None,
    override_in_memory: Optional[bool] = None,
) -> Dict[str, Any]:
    """Executes full Phase 5 training session for one model configuration."""
    with open(config_path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    experiment_id = cfg.get("experiment_id", "v2_native_scratch")
    seed = override_seed or cfg.get("seed", 42)
    torch.manual_seed(seed)
    np.random.seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)

    device = torch.device(device_str if torch.cuda.is_available() else "cpu")
    print(f"[{experiment_id}] Training with seed {seed} on device: {device}")

    # Output directory
    base_out = str(cfg["data"].get("output_dir", f"graph/artifacts/v2_training/{experiment_id}"))
    if not base_out.endswith(f"_s{seed}"):
        output_dir = Path(f"{base_out}_s{seed}").resolve()
    else:
        output_dir = Path(base_out).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    # Initialize RerankConfig
    rerank_cfg = RerankConfig.from_dict(cfg.get("model_config", {}))
    rerank_cfg.pooling_fusion.baseline_scale = float(cfg.get("baseline_scale", 1.0))
    model = CandidateRelationReranker(rerank_cfg).to(device)

    # Checkpoint initialization for A2 / A3
    init_enc_path = cfg.get("init", {}).get("encoder_checkpoint")
    if init_enc_path and Path(init_enc_path).exists():
        enc_weights = torch.load(init_enc_path, map_location="cpu", weights_only=True)
        missing, unexpected = model.spectrum_encoder.load_state_dict(enc_weights, strict=False)
        print(f"[{experiment_id}] Loaded pretrained encoder weights from {init_enc_path}")

    # Datasets
    manifest_p = Path(cfg["data"]["manifest_parquet"])
    evidence_dir = Path(cfg["data"]["evidence_dir"])
    lmdb_p = override_lmdb_path or cfg["data"].get("lmdb_path")
    precomputed_lmdb_p = override_precomputed_lmdb_path or cfg["data"].get("precomputed_lmdb_path")
    in_memory = cfg["training"].get("in_memory", False) if override_in_memory is None else override_in_memory
    batch_size = override_batch_size or int(cfg["training"].get("batch_size", 192))
    num_workers = int(cfg["training"].get("num_workers", 8))
    budget_cfg = rerank_cfg.budget

    max_train_samples = 50 if smoke_test else cfg["training"].get("max_train_samples")
    max_val_samples = 50 if smoke_test else cfg["training"].get("max_val_samples")

    train_ds, train_uids = load_evidence_manifest_dataset(
        manifest_p, evidence_dir, split="train", seed=seed, max_samples=max_train_samples, budget=budget_cfg, lmdb_path=lmdb_p, precomputed_lmdb_path=precomputed_lmdb_p, in_memory=in_memory
    )
    val_ds, val_uids = load_evidence_manifest_dataset(
        manifest_p, evidence_dir, split="val_model_selection", seed=seed, split_seed=int(cfg.get("split_seed", 42)), max_samples=max_val_samples, budget=budget_cfg, lmdb_path=lmdb_p, precomputed_lmdb_path=precomputed_lmdb_p, in_memory=in_memory
    )

    print(f"[{experiment_id}] Loaded Train: {len(train_ds)} samples, Val: {len(val_ds)} samples.")

    if smoke_test and len(train_ds) == 0 and len(val_ds) > 0:
        print(f"[{experiment_id}] Smoke test fallback: using val samples for pipeline smoke verification.")
        train_ds = val_ds

    train_loader = DataLoader(
        train_ds,
        batch_size=batch_size,
        shuffle=True,
        num_workers=num_workers,
        pin_memory=torch.cuda.is_available(),
        persistent_workers=(num_workers > 0),
        prefetch_factor=2 if num_workers > 0 else None,
        collate_fn=lambda items: collate_evidence_batch(items, budget=budget_cfg),
    )
    val_loader = DataLoader(
        val_ds,
        batch_size=batch_size,
        shuffle=False,
        num_workers=num_workers,
        pin_memory=torch.cuda.is_available(),
        persistent_workers=(num_workers > 0),
        prefetch_factor=2 if num_workers > 0 else None,
        collate_fn=lambda items: collate_evidence_batch(items, budget=budget_cfg),
    )

    # Training parameters
    train_cfg = cfg["training"]
    epochs = 1 if smoke_test else int(train_cfg.get("epochs", 20))
    patience = int(train_cfg.get("patience", 5))
    base_lr = float(train_cfg.get("lr", 1e-4))
    encoder_lr = float(train_cfg.get("encoder_lr", 1e-5))
    grad_clip = float(train_cfg.get("grad_clip_norm", 1.0))
    loss_fn = ListwiseRankingLoss(res_lambda=1e-3, temperature=1.0)

    # WandB
    use_wandb = (not no_wandb) and (not smoke_test)
    if use_wandb:
        wb_cfg = cfg.get("wandb", {})
        wb_project = wb_cfg.get("project", "lipidexplorer")
        wb_name = f"{experiment_id}_seed{seed}"
        wb_dir = str(Path(".").resolve())
        for attempt in range(1, 4):
            try:
                wandb.init(
                    project=wb_project,
                    name=wb_name,
                    config=cfg,
                    dir=wb_dir,
                    settings=wandb.Settings(init_timeout=120),
                )
                print(f"[{experiment_id}] Initialized WandB run '{wb_name}' (attempt {attempt})")
                break
            except Exception as e:
                print(f"[{experiment_id}] Warning: WandB init attempt {attempt}/3 failed: {e}")
                if attempt == 3:
                    print(f"[{experiment_id}] Falling back to offline mode for WandB...")
                    try:
                        wandb.init(
                            project=wb_project,
                            name=wb_name,
                            config=cfg,
                            dir=wb_dir,
                            mode="offline",
                        )
                        print(f"[{experiment_id}] Initialized WandB in offline mode.")
                    except Exception as e_off:
                        print(f"[{experiment_id}] Warning: Could not init offline WandB: {e_off}. Disabling WandB.")
                        use_wandb = False
                else:
                    time.sleep(5)

    start_epoch = 0
    best_val_mrr = -1.0
    patience_counter = 0

    # Resume from checkpoint if exists
    resume_path = None
    if override_resume is not False:
        if isinstance(override_resume, (str, Path)):
            resume_path = Path(override_resume).resolve()
        elif not smoke_test and (output_dir / "last.pt").exists():
            resume_path = output_dir / "last.pt"

    if resume_path and resume_path.exists():
        ckpt = torch.load(str(resume_path), map_location="cpu", weights_only=False)
        if isinstance(ckpt, dict) and "model_state" in ckpt:
            model.load_state_dict(ckpt["model_state"], strict=False)
            start_epoch = int(ckpt.get("epoch", 0))
            best_val_mrr = float(ckpt.get("best_val_mrr", -1.0))
            print(f"[{experiment_id}] Resumed model weights from {resume_path} (epoch {start_epoch}, best_val_mrr {best_val_mrr:.4f})")

    # Optimizer initialization with freeze policy
    current_freeze = (experiment_id in ("v2_native_theory", "v2_native_theory_exp")) and (start_epoch < 2)
    optimizer = build_optimizer_and_groups(
        model=model,
        experiment_id=experiment_id,
        base_lr=base_lr,
        encoder_lr=encoder_lr,
        freeze_encoder=current_freeze,
    )
    if start_epoch >= 2 and (experiment_id in ("v2_native_theory", "v2_native_theory_exp")):
        print(f"[{experiment_id}] Resumed in unfrozen encoder regime: encoder_lr={encoder_lr}, base_lr={base_lr}")

    print(f"[{experiment_id}] Starting training (epoch {start_epoch+1}/{epochs})...")
    for epoch in range(start_epoch, epochs):
        t0 = time.time()

        # Dynamic freeze policy for A2 / A3: freeze encoder for first 2 epochs
        freeze_encoder = (experiment_id in ("v2_native_theory", "v2_native_theory_exp")) and (epoch < 2)
        if freeze_encoder != current_freeze:
            current_freeze = freeze_encoder
            optimizer = build_optimizer_and_groups(
                model=model,
                experiment_id=experiment_id,
                base_lr=base_lr,
                encoder_lr=encoder_lr,
                freeze_encoder=freeze_encoder,
            )
            print(f"[{experiment_id}] Dynamic unfreeze transition at epoch {epoch+1}: encoder_lr={encoder_lr}, base_lr={base_lr}")

        model.train()
        progress = epoch / max(epochs - 1, 1)
        pf = rerank_cfg.pooling_fusion
        model.set_temperature(pf.tau_start * (pf.tau_end / pf.tau_start) ** progress)
        if freeze_encoder:
            model.spectrum_encoder.eval()

        epoch_loss = 0.0
        epoch_rank_loss = 0.0
        epoch_res_loss = 0.0
        total_batches = 0
        n_train_batches = len(train_loader)
        use_amp = (device.type == "cuda" and torch.cuda.is_bf16_supported())
        for b_i, batch in enumerate(train_loader):
            optimizer.zero_grad()
            if use_amp:
                with torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
                    out, loss_res = compute_batch_loss(model, batch, loss_fn, device)
            else:
                out, loss_res = compute_batch_loss(model, batch, loss_fn, device)
            loss_res.loss.backward()
            if grad_clip > 0:
                torch.nn.utils.clip_grad_norm_(model.parameters(), grad_clip)
            optimizer.step()

            epoch_loss += float(loss_res.loss.item())
            epoch_rank_loss += float(loss_res.rank_loss)
            epoch_res_loss += float(loss_res.res_loss)
            total_batches += 1

            log_interval = min(5, max(1, n_train_batches // 20))
            if (b_i + 1) == 1 or (b_i + 1) % log_interval == 0 or (b_i + 1) == n_train_batches:
                avg_b_loss = epoch_loss / total_batches
                print(f"    [Epoch {epoch+1:2d} | Step {b_i+1:4d}/{n_train_batches:4d}] Batch Loss: {loss_res.loss.item():.4f} (Avg: {avg_b_loss:.4f})", flush=True)
                if use_wandb:
                    wandb.log({
                        "train/step_loss": loss_res.loss.item(),
                        "train/step_rank_loss": float(loss_res.rank_loss),
                        "train/step_res_loss": float(loss_res.res_loss),
                    })

        n_b = max(total_batches, 1)
        train_loss = epoch_loss / n_b
        val_metrics = evaluate_reranker(model, val_loader, device)
        elapsed = time.time() - t0

        val_mrr = val_metrics["val_mrr"]
        val_top1 = val_metrics["val_top1"]

        if use_wandb:
            wandb.log(
                {
                    "epoch": epoch + 1,
                    "train/loss_total": train_loss,
                    "train/rank_loss": epoch_rank_loss / n_b,
                    "train/res_loss": epoch_res_loss / n_b,
                    "val/mrr": val_mrr,
                    "val/top1": val_top1,
                    "val/top3": val_metrics["val_top3"],
                    "val/top5": val_metrics["val_top5"],
                    "encoder_frozen": freeze_encoder,
                }
            )

        print(
            f"Epoch {epoch+1:2d}/{epochs:2d} ({elapsed:.1f}s) | "
            f"Train Loss: {train_loss:.4f} | "
            f"Val MRR: {val_mrr:.4f} | Val Top1: {val_top1:.2%} | "
            f"Encoder Frozen: {freeze_encoder}"
        )

        # Checkpoint management
        checkpoint_dict = {
            "checkpoint_schema": "rerank_checkpoint/2",
            "epoch": epoch + 1,
            "best_val_mrr": best_val_mrr,
            "val_mrr": val_mrr,
            "val_top1": val_top1,
            "model_state": model.state_dict(),
            "baseline_scale": float(cfg.get("baseline_scale", 1.0)),
            "budget": asdict(budget_cfg),
            "model_config": rerank_cfg.to_dict(),
            "config": rerank_cfg.to_dict(),
            "training_config": cfg,
            "split_seed": int(cfg.get("split_seed", 42)),
            "seed": seed,
            "experiment_id": experiment_id,
        }

        if val_mrr > best_val_mrr:
            best_val_mrr = val_mrr
            patience_counter = 0
            best_path = output_dir / "best_mrr.pt"
            checkpoint_dict["best_val_mrr"] = best_val_mrr
            torch.save(checkpoint_dict, str(best_path))
            print(f"  [*] New best Val MRR: {val_mrr:.4f}, saved to {best_path.name}")
        else:
            patience_counter += 1
            if patience_counter >= patience:
                print(f"  [!] Early stopping triggered at epoch {epoch+1}")
                break

        # Save last checkpoint
        last_path = output_dir / "last.pt"
        torch.save(checkpoint_dict, str(last_path))

    if use_wandb:
        try:
            wandb.finish()
        except Exception as e:
            print(f"[{experiment_id}] Warning: wandb.finish encountered exception: {e}")

    return {
        "experiment_id": experiment_id,
        "seed": seed,
        "best_val_mrr": best_val_mrr,
        "output_dir": str(output_dir),
    }


def main():
    parser = argparse.ArgumentParser(description="Phase 5 Candidate Relation Reranker Trainer")
    parser.add_argument("--config", type=str, required=True, help="YAML configuration file path")
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--smoke-test", action="store_true", help="Quick 1-epoch smoke test")
    parser.add_argument("--no-wandb", action="store_true", help="Disable WandB sync")
    parser.add_argument("--seed", type=int, default=None, help="Override random seed")
    parser.add_argument("--batch-size", type=int, default=None, help="Override training batch size")
    parser.add_argument("--lmdb-path", type=str, default=None, help="Explicit path to LMDB cache directory")
    parser.add_argument("--precomputed-lmdb", type=str, default=None, help="Explicit path to precomputed graphs LMDB")
    parser.add_argument("--in-memory", action="store_true", default=None, help="Preload precomputed dataset into RAM")
    parser.add_argument("--no-in-memory", action="store_true", help="Disable RAM preloading")
    parser.add_argument("--resume", type=str, default=None, help="Explicit path to checkpoint to resume from")
    parser.add_argument("--no-resume", action="store_true", help="Do not auto-resume from existing last.pt")
    args = parser.parse_args()

    in_mem_override = False if args.no_in_memory else (True if args.in_memory else None)

    train_rerank_model(
        config_path=args.config,
        device_str=args.device,
        smoke_test=args.smoke_test,
        no_wandb=args.no_wandb,
        override_seed=args.seed,
        override_batch_size=args.batch_size,
        override_lmdb_path=args.lmdb_path,
        override_resume=False if args.no_resume else args.resume,
        override_precomputed_lmdb_path=args.precomputed_lmdb,
        override_in_memory=in_mem_override,
    )


if __name__ == "__main__":
    main()
