#!/usr/bin/env python3
"""scripts/finetune_real_experimental.py
Fine-Tuning Full-Graph Candidate Relation Reranker on Real Experimental Spectra.

Protocol:
1. Base: 100w In-Silico Pre-trained Model (fullgraph_post_base/best_checkpoint.pt).
2. Fine-tune: Real Experimental Spectra from precomputed_graphs.lmdb (train split).
   - Supports `--holdout_class <CLASS>` (e.g. PC): strictly removes all spectra of this class
     from training, holding it out for zero-shot cross-class generalization testing.
3. Evaluate: Real Experimental Spectra from precomputed_graphs.lmdb (val split).
   - Evaluates independently on:
     a) Held-Out Class Cohort (e.g. PC): True Zero-Shot Generalization (unseen headgroups & molecules)
     b) In-Domain Classes Cohort (e.g. PE, TG, DG, etc.): Seen headgroups, unseen molecules
     c) Overall Combined Cohort
   - Reports Baseline (LipidExplorer), Pre-Finetune (Zero-Shot), Post-Finetune (Fused),
     and Zero-Baseline (Pure Deep Learning, No Rule Baseline).
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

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
    mode: str = "normal",  # "normal" (fused) or "zero_baseline"
) -> Dict[str, Any]:
    """Evaluate baseline vs model reranking metrics on experimental spectra.
    
    Computes both:
    1. Strict Rank: Standard descending sort with stable tie-breaking.
    2. Competition Rank (1224 rank): Standard IR evaluation where tied candidates share the highest rank.
    """
    model.eval()
    top1_c = 0
    top3_c = 0
    top5_c = 0
    mrr_sum = 0.0

    comp_top1_c = 0
    comp_top3_c = 0
    comp_top5_c = 0
    comp_mrr_sum = 0.0

    base_top1_c = 0
    base_top3_c = 0
    base_top5_c = 0
    base_mrr_sum = 0.0

    base_comp_top1_c = 0
    base_comp_top3_c = 0
    base_comp_top5_c = 0
    base_comp_mrr_sum = 0.0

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

            if mode == "zero_baseline":
                gb = dataclasses.replace(gb, baseline_final_scores=torch.zeros_like(gb.baseline_final_scores))
                csa_baseline_scores = torch.zeros_like(csa_baseline_scores)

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
            model_scores = out.s_H.detach().float().cpu().numpy()
            base_scores = batch.csa_baseline_scores.detach().float().cpu().numpy()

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

                # Model strict ranking
                m_order = sorted(range(len(spec_m_scores)), key=lambda i: spec_m_scores[i], reverse=True)
                ranked_m_csas = [spec_csas[i] for i in m_order]

                # Baseline strict ranking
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

                # Competition ranking (Standard IR min-rank: ties share the highest rank)
                m_comp_rank = None
                b_comp_rank = None
                if true_csa in spec_csas:
                    t_idx = spec_csas.index(true_csa)
                    m_true = spec_m_scores[t_idx]
                    b_true = spec_b_scores[t_idx]
                    m_comp_rank = 1 + sum(1 for s in spec_m_scores if s > m_true + 1e-6)
                    b_comp_rank = 1 + sum(1 for s in spec_b_scores if s > b_true + 1e-6)

                if m_rank is not None:
                    if m_rank == 1:
                        top1_c += 1
                    if m_rank <= 3:
                        top3_c += 1
                    if m_rank <= 5:
                        top5_c += 1
                    mrr_sum += 1.0 / m_rank

                if m_comp_rank is not None:
                    if m_comp_rank == 1:
                        comp_top1_c += 1
                    if m_comp_rank <= 3:
                        comp_top3_c += 1
                    if m_comp_rank <= 5:
                        comp_top5_c += 1
                    comp_mrr_sum += 1.0 / m_comp_rank

                if b_rank is not None:
                    if b_rank == 1:
                        base_top1_c += 1
                    if b_rank <= 3:
                        base_top3_c += 1
                    if b_rank <= 5:
                        base_top5_c += 1
                    base_mrr_sum += 1.0 / b_rank

                if b_comp_rank is not None:
                    if b_comp_rank == 1:
                        base_comp_top1_c += 1
                    if b_comp_rank <= 3:
                        base_comp_top3_c += 1
                    if b_comp_rank <= 5:
                        base_comp_top5_c += 1
                    base_comp_mrr_sum += 1.0 / b_comp_rank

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
        "mode": mode,
        "total": total,
        "elapsed_s": round(time.time() - t0, 1),
        "model_top1": top1_c / N,
        "model_top3": top3_c / N,
        "model_top5": top5_c / N,
        "model_mrr": mrr_sum / N,
        "comp_model_top1": comp_top1_c / N,
        "comp_model_top3": comp_top3_c / N,
        "comp_model_top5": comp_top5_c / N,
        "comp_model_mrr": comp_mrr_sum / N,
        "base_top1": base_top1_c / N,
        "base_top3": base_top3_c / N,
        "base_top5": base_top5_c / N,
        "base_mrr": base_mrr_sum / N,
        "comp_base_top1": base_comp_top1_c / N,
        "comp_base_top3": base_comp_top3_c / N,
        "comp_base_top5": base_comp_top5_c / N,
        "comp_base_mrr": base_comp_mrr_sum / N,
        "wins": wins,
        "losses": losses,
        "ties": ties,
        "net_gain_top1": (top1_c - base_top1_c) / N,
        "comp_net_gain_top1": (comp_top1_c - base_comp_top1_c) / N,
    }


def format_table(header_title: str, rows_data: List[Tuple[str, Dict[str, Any]]]) -> str:
    """Format benchmark rows into a markdown/terminal table with both strict and competition metrics."""
    lines = []
    lines.append("=" * 112)
    lines.append(f" {header_title.center(110)} ")
    lines.append("=" * 112)
    lines.append(f"{'Method / Protocol':<42} | {'Top-1 (Strict / Comp)':<22} | {'Top-3 (Comp)':<12} | {'MRR (Strict / Comp)':<20} | {'Net Gain':<10}")
    lines.append("-" * 112)
    for label, m in rows_data:
        if "model_top1" in m:
            t1 = f"{m['model_top1']*100:5.2f}% / {m.get('comp_model_top1', m['model_top1'])*100:5.2f}%"
            t3 = f"{m.get('comp_model_top3', m['model_top3'])*100:5.2f}%"
            mrr = f"{m['model_mrr']:6.4f} / {m.get('comp_model_mrr', m['model_mrr']):6.4f}"
            ng = f"{m.get('comp_net_gain_top1', m['net_gain_top1'])*100:+6.2f}%"
        else:
            t1 = f"{m['base_top1']*100:5.2f}% / {m.get('comp_base_top1', m['base_top1'])*100:5.2f}%"
            t3 = f"{m.get('comp_base_top3', m['base_top3'])*100:5.2f}%"
            mrr = f"{m['base_mrr']:6.4f} / {m.get('comp_base_mrr', m['base_mrr']):6.4f}"
            ng = "Baseline"
        lines.append(f"{label:<42} | {t1:<22} | {t3:<12} | {mrr:<20} | {ng:<10}")
    lines.append("=" * 112)
    return "\n".join(lines)
    lines.append("=" * 96)
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="Fine-tune Full-Graph Reranker on Real Experimental Spectra")
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--pretrained_ckpt", type=str,
                        default="/data1/xiahy/software/graph/artifacts/v2_training/runs_fullgraph_20261111/fullgraph_post_base/best_checkpoint.pt")
    parser.add_argument("--manifest_path", type=str,
                        default="/data1/xiahy/software/graph/data_cleaned_v2/manifests/rerank_candidates.parquet")
    parser.add_argument("--lmdb_path", type=str,
                        default="/data1/xiahy/software/graph/artifacts/v2_training/precomputed_graphs.lmdb")
    parser.add_argument("--output_dir", type=str,
                        default="/data1/xiahy/software/graph/artifacts/v2_training/runs_fullgraph_20261111/finetuned_post_real")
    parser.add_argument("--batch_size", type=int, default=128)
    parser.add_argument("--num_workers", type=int, default=8)
    parser.add_argument("--epochs", type=int, default=2)
    parser.add_argument("--lr", type=float, default=2e-5)
    parser.add_argument("--holdout_class", type=str, default=None,
                        help="Lipid class (or comma-separated classes, e.g. 'PC') to strictly exclude from training and test as holdout.")
    parser.add_argument("--no_ontology", action="store_true", default=False,
                        help="Strictly disable discrete class/subclass/adduct ontology embeddings to force pure physical evidence reasoning.")
    parser.add_argument("--use_ontology", action="store_true", default=False,
                        help="Enable discrete class/subclass/adduct ontology embeddings (transductive mode).")
    args = parser.parse_args()

    device = torch.device(args.device if torch.cuda.is_available() else "cpu")
    print("=" * 80)
    print(f"Starting Real Experimental Fine-Tuning on {device} ({torch.cuda.get_device_name(device)})")
    print(f"Pretrained Model: {args.pretrained_ckpt}")
    if args.holdout_class:
        print(f"Holdout Mode: CLASS-LEVEL HOLDOUT ACTIVE for [{args.holdout_class}]")
        print("  - ALL spectra of this class will be EXCLUDED from training cohort.")
        print("  - Validation will evaluate zero-shot cross-class generalization on this class.")
    else:
        print("Holdout Mode: Standard Species-Level Holdout (Zero Molecular Overlap)")
    print("=" * 80, flush=True)

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Parse holdout classes
    holdout_classes: Set[str] = set()
    if args.holdout_class:
        holdout_classes = {c.strip() for c in args.holdout_class.split(",") if c.strip()}

    # 1. Fast Key Extraction from LMDB (Sequential cursor scan)
    print("Scanning LMDB keys...", flush=True)
    t_start = time.time()
    env = lmdb.open(args.lmdb_path, readonly=True, max_readers=1, lock=False)
    with env.begin() as txn:
        cursor = txn.cursor()
        lmdb_keys = set(k.decode("utf-8") for k in cursor.iternext(keys=True, values=False))
    env.close()
    print(f"Total keys in LMDB: {len(lmdb_keys):,} ({time.time() - t_start:.1f}s)")

    # 2. Load Train and Validation Cohorts from Parquet
    con = duckdb.connect()
    rows = con.execute(f"""
        SELECT record_uid, split, csa_json, molecule_id, leakage_group_id, source_dataset
        FROM '{args.manifest_path}'
        WHERE rerank_record_candidate = true
    """).fetchall()

    train_recs = []
    val_recs = []
    val_holdout_recs = []
    val_indomain_recs = []

    train_mols = set()
    val_mols = set()
    train_groups = set()
    val_groups = set()
    excluded_train_count = 0

    for r_uid, split, csa_str, mol_id, l_grp, src in rows:
        if r_uid in lmdb_keys:
            try:
                cj = json.loads(csa_str) if isinstance(csa_str, str) else csa_str
                truth_csa = (str(cj[0]), str(cj[1]), str(cj[2]))
            except Exception:
                truth_csa = None
            rec = {"record_uid": r_uid, "truth_csa": truth_csa}
            lipid_class = truth_csa[0] if truth_csa else None

            is_holdout = bool(lipid_class and lipid_class in holdout_classes)

            if split == "train":
                if is_holdout:
                    excluded_train_count += 1
                    continue
                train_recs.append(rec)
                if mol_id: train_mols.add(mol_id)
                if l_grp: train_groups.add(l_grp)
            elif split == "val":
                val_recs.append(rec)
                if is_holdout:
                    val_holdout_recs.append(rec)
                else:
                    val_indomain_recs.append(rec)
                if mol_id: val_mols.add(mol_id)
                if l_grp: val_groups.add(l_grp)

    print(f"\nCohort Breakdown:")
    print(f"  Train Cohort: {len(train_recs):,} experimental spectra ({len(train_mols):,} distinct molecules)")
    if holdout_classes:
        print(f"  Train Holdout Filtered: {excluded_train_count:,} spectra excluded for class(es) {holdout_classes}")
    print(f"  Val Cohort (Total)    : {len(val_recs):,} experimental spectra ({len(val_mols):,} distinct molecules)")
    if holdout_classes:
        print(f"    - Val Holdout Cohort: {len(val_holdout_recs):,} spectra ({holdout_classes})")
        print(f"    - Val In-Domain     : {len(val_indomain_recs):,} spectra (Other classes)")

    # Audit Leakage
    mol_overlap = len(train_mols & val_mols)
    grp_overlap = len(train_groups & val_groups)
    print(f"\nLeakage Audit:")
    print(f"  Molecule Overlap between Train & Val: {mol_overlap}")
    print(f"  Leakage Group Overlap               : {grp_overlap}")
    assert mol_overlap == 0 and grp_overlap == 0, "DATA LEAKAGE DETECTED! Train and Val must be completely disjoint."

    if holdout_classes:
        train_leaked_holdouts = sum(1 for r in train_recs if r["truth_csa"] and r["truth_csa"][0] in holdout_classes)
        print(f"  Class Holdout Leakage Check         : {train_leaked_holdouts} holdout samples in train")
        assert train_leaked_holdouts == 0, "CLASS LEAKAGE! Holdout class found in training set!"
    print("  [PASSED] Zero data leakage verified!\n")

    train_ds = PrecomputedExperimentalDataset(args.lmdb_path, train_recs)
    val_ds = PrecomputedExperimentalDataset(args.lmdb_path, val_recs)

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

    val_holdout_loader = None
    if val_holdout_recs:
        val_holdout_ds = PrecomputedExperimentalDataset(args.lmdb_path, val_holdout_recs)
        val_holdout_loader = DataLoader(
            val_holdout_ds,
            batch_size=args.batch_size,
            shuffle=False,
            num_workers=min(args.num_workers, 4),
            pin_memory=True,
            collate_fn=collate_precomputed_batch,
        )

    val_indomain_loader = None
    if val_indomain_recs:
        val_indomain_ds = PrecomputedExperimentalDataset(args.lmdb_path, val_indomain_recs)
        val_indomain_loader = DataLoader(
            val_indomain_ds,
            batch_size=args.batch_size,
            shuffle=False,
            num_workers=min(args.num_workers, 4),
            pin_memory=True,
            collate_fn=collate_precomputed_batch,
        )

    # 3. Load Pretrained Model
    print(f"Loading In-Silico Pretrained Checkpoint from:\n  {args.pretrained_ckpt}")
    ckpt = torch.load(args.pretrained_ckpt, map_location="cpu", weights_only=False)
    if "config" in ckpt:
        cfg = RerankConfig.from_dict(ckpt["config"])
    else:
        cfg = RerankConfig()

    if args.no_ontology:
        print("  [ABLATION ACTIVE] --no_ontology specified: Candidate discrete ontology embeddings DISABLED.")
        cfg.pooling_fusion.use_ontology_embedding = False
    elif args.use_ontology:
        print("  [TRANSDUCTIVE ACTIVE] --use_ontology specified: Candidate discrete ontology embeddings ENABLED.")
        cfg.pooling_fusion.use_ontology_embedding = True
    else:
        # Default to False for robust physical inductive generalization
        cfg.pooling_fusion.use_ontology_embedding = False

    model = CandidateRelationReranker(cfg).to(device)
    missing, unexpected = model.load_state_dict(ckpt["model_state"], strict=False)
    print(f"Model loaded successfully! (missing={len(missing)}, unexpected={len(unexpected)})")
    if "baseline_scale" in ckpt:
        model.set_baseline_scale(ckpt["baseline_scale"])
    f_head = getattr(cfg.pooling_fusion, "fusion_head", "residual")
    onto_status = "ENABLED" if cfg.pooling_fusion.use_ontology_embedding else "DISABLED (Pure Physical Evidence)"
    print(f"Architecture: SpectrumEncoder(layers={cfg.spectrum_encoder.num_layers}, dim={cfg.spectrum_encoder.d_model}), "
          f"GNN(layers={cfg.gnn.num_layers}, dim={cfg.gnn.node_dim}), Fusion={f_head}, Ontology={onto_status}")

    # 4. Zero-Shot Evaluation (Before Fine-Tuning)
    print("\n" + "=" * 80)
    print(f"STAGE 1: Evaluating Pre-Finetune (Zero-Shot Transfer on Real Spectra)...")
    print("=" * 80, flush=True)

    metrics_before_all = evaluate_reranker(model, val_loader, device, mode="normal")
    metrics_before_all_zero = evaluate_reranker(model, val_loader, device, mode="zero_baseline")

    metrics_before_holdout = None
    metrics_before_holdout_zero = None
    if val_holdout_loader:
        print(f"  Evaluating Holdout Class [{','.join(holdout_classes)}] ({len(val_holdout_recs)} spectra)...", flush=True)
        metrics_before_holdout = evaluate_reranker(model, val_holdout_loader, device, mode="normal")
        metrics_before_holdout_zero = evaluate_reranker(model, val_holdout_loader, device, mode="zero_baseline")
        print(
            f"  [Pre-Finetune HOLDOUT {holdout_classes}]\n"
            f"    Rule Baseline Top-1: {metrics_before_holdout['base_top1']*100:6.2f}% | MRR: {metrics_before_holdout['base_mrr']:6.4f}\n"
            f"    Zero-Shot Fused    : {metrics_before_holdout['model_top1']*100:6.2f}% | MRR: {metrics_before_holdout['model_mrr']:6.4f} (Net Gain: {metrics_before_holdout['net_gain_top1']*100:+6.2f}%)\n"
            f"    Zero-Baseline      : {metrics_before_holdout_zero['model_top1']*100:6.2f}% | MRR: {metrics_before_holdout_zero['model_mrr']:6.4f}\n",
            flush=True,
        )

    metrics_before_indomain = None
    if val_indomain_loader:
        metrics_before_indomain = evaluate_reranker(model, val_indomain_loader, device, mode="normal")

    print(
        f"  [Pre-Finetune OVERALL VAL ({len(val_recs)} spectra)]\n"
        f"    Rule Baseline Top-1: {metrics_before_all['base_top1']*100:6.2f}% | MRR: {metrics_before_all['base_mrr']:6.4f}\n"
        f"    Zero-Shot Fused    : {metrics_before_all['model_top1']*100:6.2f}% | MRR: {metrics_before_all['model_mrr']:6.4f} (Net Gain: {metrics_before_all['net_gain_top1']*100:+6.2f}%)\n"
        f"    Zero-Baseline      : {metrics_before_all_zero['model_top1']*100:6.2f}% | MRR: {metrics_before_all_zero['model_mrr']:6.4f}\n",
        flush=True,
    )

    # 5. Fine-Tuning Loop
    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2, fused=True)
    loss_fn = ListwiseRankingLoss(res_lambda=1e-3, temperature=1.0)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=args.epochs, eta_min=1e-6)

    n_batches = len(train_loader)
    print("=" * 80)
    print(f"STAGE 2: Fine-Tuning on {len(train_recs):,} Real Spectra ({args.epochs} epochs, {n_batches} batches/epoch, lr={args.lr})")
    if holdout_classes:
        print(f"  Note: ZERO {holdout_classes} spectra in training set!")
    print("=" * 80, flush=True)

    best_overall_metric = 0.0
    best_holdout_metric = 0.0
    history = []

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

            if (b_idx + 1) % 100 == 0 or (b_idx + 1) == n_batches:
                elapsed = time.time() - t0
                step_speed = steps / max(elapsed, 0.1)
                spec_speed = step_speed * args.batch_size
                print(
                    f"  [Epoch {epoch+1:2d}/{args.epochs:2d}] Step {b_idx+1:4d}/{n_batches:4d} | "
                    f"Loss: {loss_res.loss.item():.4f} (Avg: {running_loss/steps:.4f}) | "
                    f"Speed: {spec_speed:5.1f} spec/s | ETA: {(n_batches - b_idx - 1)/step_speed/60:.1f}m",
                    flush=True,
                )

        scheduler.step()
        epoch_time = time.time() - t0

        # Evaluate at end of epoch
        eval_metrics_all = evaluate_reranker(model, val_loader, device, mode="normal")
        eval_metrics_holdout = evaluate_reranker(model, val_holdout_loader, device, mode="normal") if val_holdout_loader else None
        eval_metrics_indomain = evaluate_reranker(model, val_indomain_loader, device, mode="normal") if val_indomain_loader else None

        print(
            f"\n>>> Epoch {epoch+1} Completed ({epoch_time/60:.1f} min) <<<\n"
            f"  Train Loss : {running_loss/steps:.4f}\n"
            f"  Val Overall Top-1 : {eval_metrics_all['model_top1']*100:6.2f}% (Comp: {eval_metrics_all['comp_model_top1']*100:6.2f}%, Net Gain: {eval_metrics_all['comp_net_gain_top1']*100:+6.2f}%, MRR: {eval_metrics_all['comp_model_mrr']:.4f})",
            flush=True,
        )
        if eval_metrics_holdout:
            print(
                f"  Val HOLDOUT [{','.join(holdout_classes)}] Top-1: {eval_metrics_holdout['model_top1']*100:6.2f}% (Comp: {eval_metrics_holdout['comp_model_top1']*100:6.2f}%) "
                f"(Baseline: {eval_metrics_holdout['base_top1']*100:6.2f}% / {eval_metrics_holdout['comp_base_top1']*100:6.2f}%, Net Gain: {eval_metrics_holdout['comp_net_gain_top1']*100:+6.2f}%, MRR: {eval_metrics_holdout['comp_model_mrr']:.4f})",
                flush=True,
            )
        if eval_metrics_indomain:
            print(
                f"  Val IN-DOMAIN Top-1  : {eval_metrics_indomain['model_top1']*100:6.2f}% (Comp: {eval_metrics_indomain['comp_model_top1']*100:6.2f}%) "
                f"(Baseline: {eval_metrics_indomain['base_top1']*100:6.2f}% / {eval_metrics_indomain['comp_base_top1']*100:6.2f}%, Net Gain: {eval_metrics_indomain['comp_net_gain_top1']*100:+6.2f}%, MRR: {eval_metrics_indomain['comp_model_mrr']:.4f})",
                flush=True,
            )
        print()

        epoch_record = {
            "epoch": epoch + 1,
            "train_loss": running_loss / steps,
            "val_all_top1": eval_metrics_all["model_top1"],
            "val_all_comp_top1": eval_metrics_all["comp_model_top1"],
            "val_all_mrr": eval_metrics_all["model_mrr"],
            "val_all_comp_mrr": eval_metrics_all["comp_model_mrr"],
            "val_all_net_gain": eval_metrics_all["net_gain_top1"],
        }
        if eval_metrics_holdout:
            epoch_record["val_holdout_top1"] = eval_metrics_holdout["model_top1"]
            epoch_record["val_holdout_comp_top1"] = eval_metrics_holdout["comp_model_top1"]
            epoch_record["val_holdout_mrr"] = eval_metrics_holdout["model_mrr"]
            epoch_record["val_holdout_comp_mrr"] = eval_metrics_holdout["comp_model_mrr"]
            epoch_record["val_holdout_net_gain"] = eval_metrics_holdout["net_gain_top1"]
        if eval_metrics_indomain:
            epoch_record["val_indomain_top1"] = eval_metrics_indomain["model_top1"]
            epoch_record["val_indomain_comp_top1"] = eval_metrics_indomain["comp_model_top1"]
            epoch_record["val_indomain_mrr"] = eval_metrics_indomain["model_mrr"]
            epoch_record["val_indomain_comp_mrr"] = eval_metrics_indomain["comp_model_mrr"]
        history.append(epoch_record)

        # 1. Unconditionally save per-epoch checkpoint
        epoch_path = out_dir / f"checkpoint_epoch_{epoch+1}.pt"
        torch.save({
            "epoch": epoch + 1,
            "model_state": model.state_dict(),
            "optimizer_state": optimizer.state_dict(),
            "config": cfg.to_dict(),
            "baseline_scale": getattr(model, "baseline_scale", 1.0),
            "metrics_all": eval_metrics_all,
            "metrics_holdout": eval_metrics_holdout,
            "metrics_indomain": eval_metrics_indomain,
        }, epoch_path)
        print(f"  [Saved Epoch {epoch+1} Checkpoint to {epoch_path}]")

        # 2. Save best overall model (in-domain / overall convergence)
        current_overall = eval_metrics_all["model_top1"]
        if current_overall > best_overall_metric or epoch == 0:
            best_overall_metric = current_overall
            save_path = out_dir / "best_finetuned_checkpoint.pt"
            torch.save({
                "epoch": epoch + 1,
                "model_state": model.state_dict(),
                "optimizer_state": optimizer.state_dict(),
                "config": cfg.to_dict(),
                "baseline_scale": getattr(model, "baseline_scale", 1.0),
                "metrics_all": eval_metrics_all,
                "metrics_holdout": eval_metrics_holdout,
                "metrics_indomain": eval_metrics_indomain,
            }, save_path)
            print(f"  [Saved New Best Overall Checkpoint to {save_path}]")

        # 3. Save best holdout model (zero-shot cross-class generalization)
        if eval_metrics_holdout:
            current_holdout = eval_metrics_holdout["model_top1"]
            if current_holdout > best_holdout_metric or epoch == 0:
                best_holdout_metric = current_holdout
                holdout_save_path = out_dir / "best_holdout_checkpoint.pt"
                torch.save({
                    "epoch": epoch + 1,
                    "model_state": model.state_dict(),
                    "optimizer_state": optimizer.state_dict(),
                    "config": cfg.to_dict(),
                    "baseline_scale": getattr(model, "baseline_scale", 1.0),
                    "metrics_all": eval_metrics_all,
                    "metrics_holdout": eval_metrics_holdout,
                    "metrics_indomain": eval_metrics_indomain,
                }, holdout_save_path)
                print(f"  [Saved New Best Holdout Checkpoint to {holdout_save_path}]")
        print(flush=True)

    # 6. Post-Finetuning Full Evaluation
    print("=" * 80)
    print(f"STAGE 3: Running Comprehensive Post-Finetune Evaluation...")
    print("=" * 80, flush=True)
    best_ckpt = torch.load(out_dir / "best_finetuned_checkpoint.pt", map_location="cpu", weights_only=False)
    model.load_state_dict(best_ckpt["model_state"])

    metrics_after_all = evaluate_reranker(model, val_loader, device, mode="normal")
    metrics_after_all_zero = evaluate_reranker(model, val_loader, device, mode="zero_baseline")

    metrics_after_holdout = None
    metrics_after_holdout_zero = None
    if val_holdout_loader:
        metrics_after_holdout = evaluate_reranker(model, val_holdout_loader, device, mode="normal")
        metrics_after_holdout_zero = evaluate_reranker(model, val_holdout_loader, device, mode="zero_baseline")

    metrics_after_indomain = None
    metrics_after_indomain_zero = None
    if val_indomain_loader:
        metrics_after_indomain = evaluate_reranker(model, val_indomain_loader, device, mode="normal")
        metrics_after_indomain_zero = evaluate_reranker(model, val_indomain_loader, device, mode="zero_baseline")

    # Display Tables
    if val_holdout_loader and metrics_before_holdout and metrics_after_holdout:
        holdout_rows = [
            ("1. Rule Baseline (LipidExplorer)", {"base_top1": metrics_before_holdout["base_top1"], "base_top3": metrics_before_holdout["base_top3"], "base_top5": metrics_before_holdout["base_top5"], "base_mrr": metrics_before_holdout["base_mrr"]}),
            ("2. Pre-Finetune In-Silico (Zero-Shot)", metrics_before_holdout),
            ("3. Pre-Finetune Zero-Baseline (No Rule)", metrics_before_holdout_zero),
            ("4. Post-Finetune Fused (Zero PC in Train)", metrics_after_holdout),
            ("5. Post-Finetune Zero-Baseline (No Rule)", metrics_after_holdout_zero),
        ]
        t_str = format_table(f"HELD-OUT CLASS [{','.join(holdout_classes)}]: ZERO-SHOT GENERALIZATION ({len(val_holdout_recs):,} Spectra)", holdout_rows)
        print("\n" + t_str + "\n", flush=True)

    if val_indomain_loader and metrics_before_indomain and metrics_after_indomain:
        indomain_rows = [
            ("1. Rule Baseline (LipidExplorer)", {"base_top1": metrics_before_indomain["base_top1"], "base_top3": metrics_before_indomain["base_top3"], "base_top5": metrics_before_indomain["base_top5"], "base_mrr": metrics_before_indomain["base_mrr"]}),
            ("2. Pre-Finetune In-Silico (Zero-Shot)", metrics_before_indomain),
            ("3. Post-Finetune Fused (Seen Classes)", metrics_after_indomain),
            ("4. Post-Finetune Zero-Baseline (No Rule)", metrics_after_indomain_zero),
        ]
        t_str = format_table(f"IN-DOMAIN CLASSES: UNSEEN MOLECULES ({len(val_indomain_recs):,} Spectra)", indomain_rows)
        print("\n" + t_str + "\n", flush=True)

    overall_rows = [
        ("1. Rule Baseline (LipidExplorer)", {"base_top1": metrics_before_all["base_top1"], "base_top3": metrics_before_all["base_top3"], "base_top5": metrics_before_all["base_top5"], "base_mrr": metrics_before_all["base_mrr"]}),
        ("2. Pre-Finetune In-Silico (Zero-Shot)", metrics_before_all),
        ("3. Pre-Finetune Zero-Baseline (No Rule)", metrics_before_all_zero),
        ("4. Post-Finetune Fused (All Test)", metrics_after_all),
        ("5. Post-Finetune Zero-Baseline (No Rule)", metrics_after_all_zero),
    ]
    t_str = format_table(f"OVERALL COMBINED VALIDATION ({len(val_recs):,} Spectra)", overall_rows)
    print("\n" + t_str + "\n", flush=True)

    # Save JSON Report
    report_data = {
        "holdout_classes": list(holdout_classes),
        "history": history,
        "overall": {
            "before_normal": metrics_before_all,
            "before_zero": metrics_before_all_zero,
            "after_normal": metrics_after_all,
            "after_zero": metrics_after_all_zero,
        },
    }
    if val_holdout_loader:
        report_data["holdout"] = {
            "before_normal": metrics_before_holdout,
            "before_zero": metrics_before_holdout_zero,
            "after_normal": metrics_after_holdout,
            "after_zero": metrics_after_holdout_zero,
        }
    if val_indomain_loader:
        report_data["indomain"] = {
            "before_normal": metrics_before_indomain,
            "after_normal": metrics_after_indomain,
            "after_zero": metrics_after_indomain_zero,
        }

    report_path = out_dir / "finetune_report.json"
    with open(report_path, "w", encoding="utf-8") as f:
        json.dump(report_data, f, indent=2)
    print(f"Report saved to: {report_path}")
    print("All Real Experimental Fine-Tuning and Holdout Evaluations Completed Successfully!")


if __name__ == "__main__":
    main()
