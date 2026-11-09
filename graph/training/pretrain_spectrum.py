"""Native Spectrum Self-Supervised Pretrainer and Adaptation Module.

Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 5:
- Dual-view training: Mass view (single mass token mask) + Intensity view (20% mask)
- Native 2-layer 4-head Transformer with Fourier mass encoding (no positional embedding)
- Loss: L_pre = L_mass + 0.5 * L_intensity
- Separation of pretraining heads and transferable encoder weights
"""
from __future__ import annotations

import argparse
import dataclasses
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
import wandb
import yaml
from torch import BoolTensor, LongTensor, Tensor
from torch.utils.data import DataLoader

from graph.rerank.config import SpectrumEncoderConfig
from graph.rerank.spectrum_encoder import NativeSpectrumEncoder, SpectrumEncoderOutput
from graph.training.protocol import ProtocolManager
from graph.training.spectrum_dataset import (
    TheorySpectrumDataset,
    ExperimentalSpectrumDataset,
    InterleavedAdaptationDataset,
    collate_spectrum_batch,
)


class MaskedSpectrumPretrainer(nn.Module):
    """Wrapper around NativeSpectrumEncoder for self-supervised dual-view pretraining."""

    def __init__(
        self,
        encoder: NativeSpectrumEncoder,
        num_mass_bins: int = 2000,
        max_mass_da: float = 2000.0,
    ) -> None:
        super().__init__()
        self.encoder = encoder
        self.num_mass_bins = num_mass_bins
        self.max_mass_da = max_mass_da
        self.bin_width = max_mass_da / num_mass_bins

        d_model = encoder.cfg.d_model
        # 64 (mz Fourier) + 32 (delta Fourier) = 96
        fourier_dim = encoder.mz_fourier.output_dim + encoder.delta_fourier.output_dim
        intensity_dim = encoder.cfg.intensity_dim

        # Learned mask tokens
        self.mass_mask_token = nn.Parameter(torch.randn(1, 1, fourier_dim) * 0.02)
        self.intensity_mask_token = nn.Parameter(torch.randn(1, 1, intensity_dim) * 0.02)

        # Pretraining prediction heads
        self.mass_bin_head = nn.Sequential(
            nn.Linear(d_model, 256),
            nn.GELU(),
            nn.Linear(256, num_mass_bins),
        )
        self.mass_res_head = nn.Sequential(
            nn.Linear(d_model, 256),
            nn.GELU(),
            nn.Linear(256, 1),
            nn.Sigmoid(),  # Residual within [0, 1] Da
        )
        self.intensity_pred_head = nn.Sequential(
            nn.Linear(d_model, 128),
            nn.GELU(),
            nn.Linear(128, 1),
        )

    def _get_peak_tokens(
        self,
        precursor_mz: Tensor,
        peak_mz: Tensor,
        peak_intensity: Tensor,
        mask_fourier_indices: Optional[List[Tuple[int, int]]] = None,
        mask_intensity_indices: Optional[List[Tuple[int, int]]] = None,
    ) -> Tensor:
        """Compute peak tokens with optional Fourier or Intensity masking."""
        B, N = peak_mz.shape
        device = peak_mz.device
        max_int, _ = peak_intensity.max(dim=-1, keepdim=True)

        e_mz = self.encoder.mz_fourier(peak_mz)
        delta_mz = peak_mz - precursor_mz.unsqueeze(-1)
        e_delta = self.encoder.delta_fourier(delta_mz)
        e_fourier = torch.cat([e_mz, e_delta], dim=-1)  # [B, N, 96]

        e_int = self.encoder.intensity_encoder(peak_intensity, max_int)  # [B, N, 16]

        # Apply Fourier masking if requested
        if mask_fourier_indices:
            for b_idx, p_idx in mask_fourier_indices:
                e_fourier[b_idx, p_idx] = self.mass_mask_token[0, 0]

        # Apply Intensity masking if requested
        if mask_intensity_indices:
            for b_idx, p_idx in mask_intensity_indices:
                e_int[b_idx, p_idx] = self.intensity_mask_token[0, 0]

        peak_raw_cat = torch.cat([e_fourier, e_int], dim=-1)  # [B, N, 112]
        return self.encoder.peak_proj(peak_raw_cat)  # [B, N, d_model]

    def forward_transformer(
        self,
        precursor_mz: Tensor,
        polarity: Tensor,
        peak_tokens: Tensor,
        peak_mask: BoolTensor,
    ) -> Tuple[Tensor, Tensor]:
        """Runs the precursor embedding, SPEC token, and Transformer encoder."""
        B, N, d_model = peak_tokens.shape
        device = peak_tokens.device

        prec_mz_fourier = self.encoder.mz_fourier(precursor_mz)
        pol_idx = torch.clamp(polarity + 1, min=0, max=2).to(torch.long)
        pol_emb = self.encoder.polarity_embed(pol_idx)
        prec_cat = torch.cat([prec_mz_fourier, pol_emb], dim=-1)
        prec_token = self.encoder.prec_proj(prec_cat).unsqueeze(1)

        spec_tokens = self.encoder.spec_token.expand(B, 1, -1)
        seq = torch.cat([spec_tokens, prec_token, peak_tokens], dim=1)  # [B, 2 + N, d_model]

        spec_prec_mask = torch.zeros((B, 2), dtype=torch.bool, device=device)
        seq_pad_mask = torch.cat([spec_prec_mask, ~peak_mask], dim=1)

        out = self.encoder.transformer(seq, src_key_padding_mask=seq_pad_mask)
        out = self.encoder.final_ln(out)

        zS = out[:, 0, :]
        Hpeak = out[:, 2:, :]
        return zS, Hpeak

    def forward_mass_view(
        self,
        precursor_mz: Tensor,
        polarity: Tensor,
        peak_mz: Tensor,
        peak_intensity: Tensor,
        peak_mask: BoolTensor,
        eval_seed: Optional[int] = None,
    ) -> Tuple[Tensor, Dict[str, float]]:
        """Mass view: mask 1 peak per spectrum, predict 1 Da bin + residual."""
        B, N = peak_mz.shape
        device = peak_mz.device

        rng = np.random.default_rng(eval_seed) if eval_seed is not None else np.random

        mask_indices: List[Tuple[int, int]] = []
        target_bins: List[int] = []
        target_residuals: List[float] = []
        valid_b_indices: List[int] = []

        for b in range(B):
            valid_peaks = torch.nonzero(peak_mask[b], as_tuple=False).squeeze(-1).tolist()
            if not valid_peaks:
                continue
            # Pick 1 random valid peak to mask
            p_idx = int(rng.choice(valid_peaks))
            real_mz = float(peak_mz[b, p_idx].item())

            bin_idx = int(math.floor(real_mz / self.bin_width))
            if 0 <= bin_idx < self.num_mass_bins:
                res_val = (real_mz - bin_idx * self.bin_width) / self.bin_width
                mask_indices.append((b, p_idx))
                target_bins.append(bin_idx)
                target_residuals.append(res_val)
                valid_b_indices.append(b)

        if not mask_indices:
            zero = torch.tensor(0.0, device=device, requires_grad=True)
            return zero, {"loss_mass": 0.0, "loss_mass_ce": 0.0, "loss_mass_res": 0.0}

        # Forward with Fourier masked
        peak_tokens = self._get_peak_tokens(
            precursor_mz, peak_mz, peak_intensity, mask_fourier_indices=mask_indices
        )
        _, Hpeak = self.forward_transformer(precursor_mz, polarity, peak_tokens, peak_mask)

        # Gather masked peak embeddings
        masked_h = torch.stack([Hpeak[b, p] for b, p in mask_indices], dim=0)  # [M, d_model]

        bin_logits = self.mass_bin_head(masked_h)  # [M, num_bins]
        res_preds = self.mass_res_head(masked_h).squeeze(-1)  # [M]

        target_bins_t = torch.tensor(target_bins, dtype=torch.long, device=device)
        target_res_t = torch.tensor(target_residuals, dtype=torch.float32, device=device)

        loss_ce = F.cross_entropy(bin_logits, target_bins_t)
        loss_res = F.smooth_l1_loss(res_preds, target_res_t)
        loss_mass = loss_ce + loss_res

        return loss_mass, {
            "loss_mass": float(loss_mass.item()),
            "loss_mass_ce": float(loss_ce.item()),
            "loss_mass_res": float(loss_res.item()),
        }

    def forward_intensity_view(
        self,
        precursor_mz: Tensor,
        polarity: Tensor,
        peak_mz: Tensor,
        peak_intensity: Tensor,
        peak_mask: BoolTensor,
        mask_ratio: float = 0.20,
        eval_seed: Optional[int] = None,
    ) -> Tuple[Tensor, Dict[str, float]]:
        """Intensity view: mask 20% of peaks, predict log1p(100 * I / Imax)."""
        B, N = peak_mz.shape
        device = peak_mz.device

        rng = np.random.default_rng(eval_seed) if eval_seed is not None else np.random

        max_int, _ = peak_intensity.max(dim=-1, keepdim=True)
        safe_max = torch.clamp(max_int, min=1e-8)

        mask_indices: List[Tuple[int, int]] = []
        target_log_ints: List[float] = []

        for b in range(B):
            valid_peaks = torch.nonzero(peak_mask[b], as_tuple=False).squeeze(-1).tolist()
            if not valid_peaks:
                continue
            k = max(1, int(round(len(valid_peaks) * mask_ratio)))
            chosen = rng.choice(valid_peaks, size=k, replace=False)
            for p_idx in chosen:
                real_int = float(peak_intensity[b, p_idx].item())
                m_int = float(safe_max[b, 0].item())
                norm_int = min(max(real_int / m_int, 0.0), 1.0)
                target_val = float(math.log1p(100.0 * norm_int))

                mask_indices.append((b, p_idx))
                target_log_ints.append(target_val)

        if not mask_indices:
            zero = torch.tensor(0.0, device=device, requires_grad=True)
            return zero, {"loss_intensity": 0.0}

        peak_tokens = self._get_peak_tokens(
            precursor_mz, peak_mz, peak_intensity, mask_intensity_indices=mask_indices
        )
        _, Hpeak = self.forward_transformer(precursor_mz, polarity, peak_tokens, peak_mask)

        masked_h = torch.stack([Hpeak[b, p] for b, p in mask_indices], dim=0)  # [K, d_model]
        pred_ints = self.intensity_pred_head(masked_h).squeeze(-1)  # [K]

        target_ints_t = torch.tensor(target_log_ints, dtype=torch.float32, device=device)
        loss_int = F.smooth_l1_loss(pred_ints, target_ints_t)

        return loss_int, {"loss_intensity": float(loss_int.item())}

    def forward(
        self,
        precursor_mz: Tensor,
        polarity: Tensor,
        peak_mz: Tensor,
        peak_intensity: Tensor,
        peak_mask: BoolTensor,
        eval_seed: Optional[int] = None,
    ) -> Tuple[Tensor, Dict[str, float]]:
        """Dual-view forward: L_pre = L_mass + 0.5 * L_intensity."""
        loss_mass, metrics_mass = self.forward_mass_view(
            precursor_mz, polarity, peak_mz, peak_intensity, peak_mask, eval_seed=eval_seed
        )
        loss_int, metrics_int = self.forward_intensity_view(
            precursor_mz, polarity, peak_mz, peak_intensity, peak_mask, eval_seed=eval_seed
        )

        total_loss = loss_mass + 0.5 * loss_int

        metrics = {
            "loss_total": float(total_loss.item()),
            **metrics_mass,
            **metrics_int,
        }
        return total_loss, metrics

    def save_transferable_encoder(self, path: Path | str) -> None:
        """Saves only the NativeSpectrumEncoder weights with 100% strict compatibility."""
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        torch.save(self.encoder.state_dict(), str(p))


def train_epoch(
    model: MaskedSpectrumPretrainer,
    dataloader: DataLoader,
    optimizer: torch.optim.Optimizer,
    scheduler: Optional[Any],
    device: torch.device,
    grad_clip_norm: float = 1.0,
    gradient_accumulation_steps: int = 1,
    max_steps: Optional[int] = None,
    use_wandb: bool = False,
    epoch_idx: int = 0,
) -> Dict[str, float]:
    model.train()
    total_loss = 0.0
    total_mass_loss = 0.0
    total_int_loss = 0.0
    total_samples = 0
    t0 = time.time()

    optimizer.zero_grad()
    step = 0

    for batch_idx, batch in enumerate(dataloader):
        precursor_mz = batch["precursor_mz"].to(device)
        polarity = batch["polarity"].to(device)
        peak_mz = batch["peak_mz"].to(device)
        peak_intensity = batch["peak_intensity"].to(device)
        peak_mask = batch["peak_mask"].to(device)
        B = len(precursor_mz)

        loss, metrics = model(precursor_mz, polarity, peak_mz, peak_intensity, peak_mask)

        # Scale loss for gradient accumulation
        scaled_loss = loss / gradient_accumulation_steps
        scaled_loss.backward()

        total_loss += float(loss.item()) * B
        total_mass_loss += metrics["loss_mass"] * B
        total_int_loss += metrics["loss_intensity"] * B
        total_samples += B

        if (batch_idx + 1) % gradient_accumulation_steps == 0:
            if grad_clip_norm > 0:
                torch.nn.utils.clip_grad_norm_(model.parameters(), grad_clip_norm)
            optimizer.step()
            optimizer.zero_grad()
            if scheduler is not None:
                scheduler.step()
            step += 1

            if use_wandb and (step % 10 == 0):
                current_lr = optimizer.param_groups[0]["lr"]
                elapsed = time.time() - t0
                throughput = total_samples / max(elapsed, 1e-5)
                wandb.log(
                    {
                        "train/loss_total": metrics["loss_total"],
                        "train/loss_mass": metrics["loss_mass"],
                        "train/loss_intensity": metrics["loss_intensity"],
                        "train/lr": current_lr,
                        "train/throughput_spectra_sec": throughput,
                        "train/epoch": epoch_idx + 1,
                        "train/step": step,
                    }
                )

        if max_steps and step >= max_steps:
            break

    n = max(total_samples, 1)
    return {
        "train_loss": total_loss / n,
        "train_loss_mass": total_mass_loss / n,
        "train_loss_int": total_int_loss / n,
    }


def evaluate(
    model: MaskedSpectrumPretrainer,
    dataloader: DataLoader,
    device: torch.device,
    fixed_seed: int = 42,
    max_eval_batches: Optional[int] = 100,
) -> Dict[str, float]:
    model.eval()
    total_loss = 0.0
    total_mass_loss = 0.0
    total_int_loss = 0.0
    total_samples = 0

    with torch.no_grad():
        for batch_idx, batch in enumerate(dataloader):
            precursor_mz = batch["precursor_mz"].to(device)
            polarity = batch["polarity"].to(device)
            peak_mz = batch["peak_mz"].to(device)
            peak_intensity = batch["peak_intensity"].to(device)
            peak_mask = batch["peak_mask"].to(device)
            B = len(precursor_mz)

            # Deterministic eval mask seed
            seed = fixed_seed + batch_idx * 1000
            loss, metrics = model(
                precursor_mz, polarity, peak_mz, peak_intensity, peak_mask, eval_seed=seed
            )

            total_loss += float(loss.item()) * B
            total_mass_loss += metrics["loss_mass"] * B
            total_int_loss += metrics["loss_intensity"] * B
            total_samples += B

            if max_eval_batches and (batch_idx + 1) >= max_eval_batches:
                break

    n = max(total_samples, 1)
    return {
        "val_loss": total_loss / n,
        "val_loss_mass": total_mass_loss / n,
        "val_loss_int": total_int_loss / n,
    }


def main():
    parser = argparse.ArgumentParser(description="LipidExplorer V2 Self-Supervised Spectrum Pretraining")
    parser.add_argument("--config", type=str, default="configs/v2_training/pretrain_phase1.yaml")
    parser.add_argument("--smoke-test", action="store_true", help="Run 100-step smoke test on 1000 spectra")
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--batch-size", type=int, default=None)
    parser.add_argument("--epochs", type=int, default=None)
    parser.add_argument("--num-workers", type=int, default=None)
    parser.add_argument("--no-wandb", action="store_true", help="Disable WandB logging")
    args = parser.parse_args()

    # Load configuration
    cfg_path = Path(args.config)
    with open(cfg_path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    device_str = args.device or cfg.get("device", "cuda:0")
    device = torch.device(device_str if torch.cuda.is_available() else "cpu")
    print(f"Using device: {device} ({torch.cuda.get_device_name(device) if device.type == 'cuda' else 'CPU'})")

    # Set seed
    seed = cfg.get("seed", 42)
    torch.manual_seed(seed)
    np.random.seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)

    # Initialize ProtocolManager and verify
    drift_cfg = (cfg.get("data") or {}).get("library_drift") or {}
    pm = ProtocolManager(
        data_cleaned_dir=cfg["data"]["data_cleaned_dir"],
        acknowledge_library_drift=bool(drift_cfg.get("acknowledge", False)),
        library_drift_reason=drift_cfg.get("reason"),
    )
    pm.verify_frozen_assets()
    counts = pm.recalculate_counts()
    print("Asset verification passed. Master counts verified:", counts)

    # Output directory
    output_dir = Path(cfg["data"]["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_file = pm.generate_run_manifest(cfg["run_id"], output_dir=output_dir)
    print(f"Generated run manifest: {manifest_file}")

    # Build model
    spec_field_names = {f.name for f in dataclasses.fields(SpectrumEncoderConfig)}
    model_cfg = cfg.get("model", {})
    encoder_kwargs = {k: v for k, v in model_cfg.items() if k in spec_field_names}
    spec_cfg = SpectrumEncoderConfig(**encoder_kwargs)
    encoder = NativeSpectrumEncoder(spec_cfg)
    model = MaskedSpectrumPretrainer(
        encoder=encoder,
        num_mass_bins=model_cfg.get("num_mass_bins", 2000),
    ).to(device)

    phase = cfg.get("phase", 1)

    # Initialize weights from checkpoint if configured
    init_cfg = cfg.get("init", {})
    enc_ckpt = init_cfg.get("encoder_checkpoint")
    if enc_ckpt and Path(enc_ckpt).exists():
        loaded_enc = torch.load(enc_ckpt, map_location="cpu", weights_only=True)
        model.encoder.load_state_dict(loaded_enc)
        print(f"[*] Loaded pretrained encoder weights from {enc_ckpt}")
    heads_ckpt = init_cfg.get("pretrain_heads_checkpoint")
    if heads_ckpt and Path(heads_ckpt).exists():
        ckpt_data = torch.load(heads_ckpt, map_location="cpu", weights_only=False)
        st = ckpt_data.get("model_state_dict", ckpt_data)
        head_keys = {
            k: v for k, v in st.items()
            if k.startswith("mass_head") or k.startswith("intensity_head") or "mask_token" in k
        }
        if head_keys:
            model.load_state_dict(head_keys, strict=False)
            print(f"[*] Warm-started {len(head_keys)} pretraining head weights from {heads_ckpt}")

    # Datasets
    data_cfg = cfg["data"]
    train_cfg = cfg["training"]
    batch_size = args.batch_size or train_cfg.get("batch_size", 128)
    num_workers = 0 if args.smoke_test else (args.num_workers if args.num_workers is not None else train_cfg.get("num_workers", 4))

    # Optional spectrum-key allowlist (ablation arm); None -> use all admitted spectra
    allowlist_path = data_cfg.get("allowlist_path") or None
    allowlist_splits = tuple(data_cfg.get("allowlist_splits", ["train"]))

    if phase == 1:
        train_dataset = TheorySpectrumDataset(
            split="train",
            data_cleaned_dir=data_cfg["data_cleaned_dir"],
            seed=seed,
            allowlist_path=allowlist_path,
            allowlist_splits=allowlist_splits,
        )
        val_loader_exp = None
        val_dataset_theory = TheorySpectrumDataset(
            split="val_model_selection",
            data_cleaned_dir=data_cfg["data_cleaned_dir"],
            seed=seed,
            allowlist_path=allowlist_path,
            allowlist_splits=allowlist_splits,
        )
        val_loader_theory = DataLoader(
            val_dataset_theory,
            batch_size=batch_size,
            collate_fn=collate_spectrum_batch,
            num_workers=0,
        )
        total_train_samples = counts["theoretical_train_spectra"]
        if allowlist_path and "train" in allowlist_splits:
            import pyarrow.parquet as _pq

            _t = _pq.read_table(allowlist_path, columns=["split"])
            total_train_samples = int(
                sum(1 for s in _t.column("split").to_pylist() if s == "train")
            )
            print(
                f"[*] allowlist active: {allowlist_path} -> {total_train_samples} train spectra "
                f"(from {counts['theoretical_train_spectra']})"
            )
    elif phase == 2:
        exp_view = data_cfg.get("exp_view", "broad")
        exp_train = ExperimentalSpectrumDataset(
            view=exp_view,
            split="train",
            data_cleaned_dir=data_cfg["data_cleaned_dir"],
            seed=seed,
        )
        theory_replay = TheorySpectrumDataset(
            split="train",
            data_cleaned_dir=data_cfg["data_cleaned_dir"],
            seed=seed,
        )
        train_dataset = InterleavedAdaptationDataset(
            exp_dataset=exp_train,
            theory_dataset=theory_replay,
            exp_ratio=4,
        )
        val_dataset_exp = ExperimentalSpectrumDataset(
            view=exp_view,
            split="val_model_selection",
            data_cleaned_dir=data_cfg["data_cleaned_dir"],
            seed=seed,
        )
        val_dataset_theory = TheorySpectrumDataset(
            split="val_model_selection",
            data_cleaned_dir=data_cfg["data_cleaned_dir"],
            seed=seed,
        )
        val_loader_exp = DataLoader(
            val_dataset_exp,
            batch_size=batch_size,
            collate_fn=collate_spectrum_batch,
            num_workers=0,
        )
        val_loader_theory = DataLoader(
            val_dataset_theory,
            batch_size=batch_size,
            collate_fn=collate_spectrum_batch,
            num_workers=0,
        )
        total_train_samples = len(exp_train._eligible_keys) + (len(exp_train._eligible_keys) // 4)
    else:
        raise ValueError(f"Unsupported phase: {phase}")

    train_loader = DataLoader(
        train_dataset,
        batch_size=batch_size,
        collate_fn=collate_spectrum_batch,
        num_workers=num_workers,
    )

    # Optimizer & Scheduler
    lr = float(train_cfg.get("lr", 3.0e-4 if phase == 1 else 2.0e-5))
    weight_decay = float(train_cfg.get("weight_decay", 0.01))
    optimizer = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)

    epochs = 1 if args.smoke_test else (args.epochs or train_cfg.get("epochs", 20 if phase == 1 else 5))
    grad_accum = train_cfg.get("gradient_accumulation_steps", 2)
    est_steps_per_epoch = total_train_samples // (batch_size * grad_accum)
    total_steps = est_steps_per_epoch * epochs
    warmup_steps = int(total_steps * train_cfg.get("warmup_ratio", 0.05))

    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(
        optimizer, T_max=max(total_steps - warmup_steps, 100), eta_min=float(train_cfg.get("min_lr", 1e-7))
    )

    # WandB initialization
    use_wandb = (not args.no_wandb) and (not args.smoke_test)
    if use_wandb:
        wb_cfg = cfg.get("wandb", {})
        wandb.init(
            project=wb_cfg.get("project", "lipidexplorer"),
            name=wb_cfg.get("name", cfg["run_id"]),
            config=cfg,
            dir=str(pm.project_root),
        )
        print("Initialized WandB project 'lipidexplorer'")

    best_val_loss = float("inf")
    smoke_steps = 100 if args.smoke_test else None

    print(f"Starting Phase {phase} pretraining/adaptation ({'SMOKE TEST' if args.smoke_test else 'FULL RUN'})...")
    for epoch in range(epochs):
        t0 = time.time()
        train_metrics = train_epoch(
            model=model,
            dataloader=train_loader,
            optimizer=optimizer,
            scheduler=scheduler,
            device=device,
            grad_clip_norm=train_cfg.get("grad_clip_norm", 1.0),
            gradient_accumulation_steps=grad_accum,
            max_steps=smoke_steps,
            use_wandb=use_wandb,
            epoch_idx=epoch,
        )

        if phase == 1:
            val_metrics = evaluate(
                model=model,
                dataloader=val_loader_theory,
                device=device,
                max_eval_batches=50 if args.smoke_test else 200,
            )
            val_loss = val_metrics["val_loss"]
            if use_wandb:
                wandb.log(
                    {
                        "epoch": epoch + 1,
                        "val/loss_total": val_metrics["val_loss"],
                        "val/loss_mass": val_metrics["val_loss_mass"],
                        "val/loss_int": val_metrics["val_loss_int"],
                    }
                )
            elapsed = time.time() - t0
            print(
                f"Epoch {epoch+1}/{epochs} ({elapsed:.1f}s) | "
                f"Train Loss: {train_metrics['train_loss']:.4f} (Mass: {train_metrics['train_loss_mass']:.4f}, Int: {train_metrics['train_loss_int']:.4f}) | "
                f"Val Loss: {val_loss:.4f}"
            )
        else:
            val_metrics_exp = evaluate(
                model=model,
                dataloader=val_loader_exp,
                device=device,
                max_eval_batches=50 if args.smoke_test else 100,
            )
            val_metrics_theory = evaluate(
                model=model,
                dataloader=val_loader_theory,
                device=device,
                max_eval_batches=50 if args.smoke_test else 100,
            )
            val_loss = val_metrics_exp["val_loss"]
            if use_wandb:
                wandb.log(
                    {
                        "epoch": epoch + 1,
                        "val_exp/loss_total": val_metrics_exp["val_loss"],
                        "val_exp/loss_mass": val_metrics_exp["val_loss_mass"],
                        "val_exp/loss_int": val_metrics_exp["val_loss_int"],
                        "val_theory/loss_total": val_metrics_theory["val_loss"],
                        "val_theory/loss_mass": val_metrics_theory["val_loss_mass"],
                        "val_theory/loss_int": val_metrics_theory["val_loss_int"],
                    }
                )
            elapsed = time.time() - t0
            print(
                f"Epoch {epoch+1}/{epochs} ({elapsed:.1f}s) | "
                f"Train Loss: {train_metrics['train_loss']:.4f} | "
                f"Val Exp Loss: {val_metrics_exp['val_loss']:.4f} | "
                f"Val Theory Loss: {val_metrics_theory['val_loss']:.4f}"
            )

        # Checkpoint management
        if val_loss < best_val_loss:
            best_val_loss = val_loss
            best_encoder_path = output_dir / "encoder_best.pt"
            model.save_transferable_encoder(best_encoder_path)
            print(f"[*] New best val loss: {val_loss:.4f}, saved encoder to {best_encoder_path}")

        # Save last checkpoint
        last_ckpt_path = output_dir / "last.pt"
        torch.save(
            {
                "epoch": epoch + 1,
                "model_state_dict": model.state_dict(),
                "optimizer_state_dict": optimizer.state_dict(),
                "scheduler_state_dict": scheduler.state_dict() if scheduler else None,
                "best_val_loss": best_val_loss,
                "config": cfg,
            },
            str(last_ckpt_path),
        )

        if args.smoke_test:
            break

    if use_wandb:
        wandb.finish()
    print("Pretraining completed successfully!")


if __name__ == "__main__":
    main()
