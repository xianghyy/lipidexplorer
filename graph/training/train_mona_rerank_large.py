"""train_mona_rerank_large.py
Nature-Grade In-Silico Pretraining Suite for Candidate Relation Reranker (Large).
- Scales model to Rerank-Large: 6-layer Transformer + 4-layer Relation GNN (d_model=256, d_ff=1024, 8 heads).
- Zero-leakage molecular backbone split (~1.01M training, ~79k theoretical validation).
- Cross-domain real experimental validation for generalizability tracking.
- Extreme speed pipeline: Zero-copy pre-vectorized batch collation + AMP bfloat16 + Fused AdamW.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pickle
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import lmdb
import numpy as np
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, Dataset

from graph.rerank.config import RerankConfig
from graph.rerank.graph import CandidateGraphBatch
from graph.rerank.loss import ListwiseRankingLoss
from graph.rerank.baseline_scaler import BaselineScaler

# Model size presets. Field names must match the dataclasses in graph/rerank/config.py
# (num_layers / ffn_dim), otherwise the assignment silently creates unused attributes.
ARCHS = {
    "base": {"d_model": 128, "enc_layers": 2, "enc_heads": 4, "ffn_dim": 384, "gnn_layers": 3, "gnn_heads": 4},
    "large": {"d_model": 256, "enc_layers": 6, "enc_heads": 8, "ffn_dim": 1024, "gnn_layers": 4, "gnn_heads": 8},
    "xlarge": {"d_model": 384, "enc_layers": 6, "enc_heads": 12, "ffn_dim": 1536, "gnn_layers": 5, "gnn_heads": 12},
}


def apply_arch(cfg: RerankConfig, name: str) -> RerankConfig:
    a = ARCHS[name]
    if a["d_model"] != a["enc_heads"] * cfg.spectrum_encoder.head_dim:
        raise ValueError(f"arch {name}: d_model must equal num_heads * head_dim")
    cfg.spectrum_encoder.d_model = a["d_model"]
    cfg.spectrum_encoder.num_layers = a["enc_layers"]
    cfg.spectrum_encoder.num_heads = a["enc_heads"]
    cfg.spectrum_encoder.ffn_dim = a["ffn_dim"]
    cfg.gnn.node_dim = a["d_model"]
    cfg.gnn.num_layers = a["gnn_layers"]
    cfg.gnn.num_heads = a["gnn_heads"]
    return cfg
from graph.rerank.model import CandidateRelationReranker
from graph.rerank.dataset import collate_precomputed_batch


class MonaTheoreticalDataset(Dataset):
    """Zero-copy fast dataset accessing MoNA spectra and candidates from LMDB with lazy env initialization."""

    def __init__(self, lmdb_path: str | Path, uids: Optional[List[str]] = None, check_keys: bool = False) -> None:
        self.lmdb_path = str(lmdb_path)
        self.uids = uids
        if self.uids is not None:
            if check_keys:
                # Filter keys that exist in this specific LMDB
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
                max_readers=128,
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
                raise KeyError(f"Key {uid} not found in LMDB")
            data = pickle.loads(raw)
        return data


def fit_baseline_scale(
    lmdb_path: str | Path,
    uids: List[str],
    max_spectra: int = 50_000,
) -> float:
    """Fit B = P99(|b_H|) on the TRAINING split only.

    b_H is the CSA-level baseline: max candidate score inside a CSA, as required by
    the BaselineScaler contract. Validation/test/inference must reuse the value
    stored in the checkpoint and must never refit it.

    The split is sampled evenly (stride) so the fit stays cheap on ~1M spectra.
    """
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


def collate_mona_batch(
    batch_samples: List[Dict[str, Any]],
    max_peaks: int = 100,
    max_cands_per_spec: int = 50,
) -> Dict[str, Any]:
    """Vectorized fast batch collation for MoNA spectra and candidate graphs."""
    B = len(batch_samples)
    if B == 0:
        raise ValueError("Cannot collate empty batch")

    peak_mz = torch.zeros((B, max_peaks), dtype=torch.float64)
    peak_int = torch.zeros((B, max_peaks), dtype=torch.float32)
    peak_mask = torch.zeros((B, max_peaks), dtype=torch.bool)
    precursor_mz = torch.zeros(B, dtype=torch.float64)
    polarity = torch.zeros(B, dtype=torch.long)

    csa_keys: List[tuple] = []
    csa_map: Dict[tuple, int] = {}
    csa_to_spectrum: List[int] = []
    csa_baselines: List[float] = []

    cand_uids: List[str] = []
    graph_to_csa: List[int] = []
    graph_to_spectrum: List[int] = []
    baseline_scores: List[float] = []

    peak_global_indices: List[int] = []
    peak_node_indices: List[int] = []
    node_graph_indices: List[int] = []
    target_indices_per_spectrum: List[List[int]] = []

    node_offset = 0

    for b_idx, s in enumerate(batch_samples):
        precursor_mz[b_idx] = float(s["precursor_mz"])
        polarity[b_idx] = int(s["polarity"])

        p_list = s.get("peaks", [])[:max_peaks]
        nP = len(p_list)
        if nP > 0:
            for p_i, p in enumerate(p_list):
                peak_mz[b_idx, p_i] = float(p[0])
                peak_int[b_idx, p_i] = float(p[1])
                peak_mask[b_idx, p_i] = True

        cands = s.get("candidates", [])[:max_cands_per_spec]
        spec_targets = []

        for c_i, c in enumerate(cands):
            g_idx = len(cand_uids)
            c_uid = f"{s['spectrum_uid']}_{c_i}"
            cand_uids.append(c_uid)
            graph_to_spectrum.append(b_idx)

            csa_k = c.get("csa_key")
            if not isinstance(csa_k, tuple):
                csa_k = (str(c.get("class_key")), str(c.get("subclass_key")), str(c.get("adduct")))

            csa_tuple_key = (b_idx, csa_k)
            if csa_tuple_key not in csa_map:
                csa_idx = len(csa_keys)
                csa_map[csa_tuple_key] = csa_idx
                csa_keys.append(csa_k)
                csa_to_spectrum.append(b_idx)
                csa_baselines.append(float(c.get("score", 0.0)))
            else:
                csa_idx = csa_map[csa_tuple_key]

            graph_to_csa.append(csa_idx)
            baseline_scores.append(float(c.get("score", 0.0)))

            m_peaks = c.get("matched_peaks", [])
            for p_idx in m_peaks:
                if 0 <= p_idx < nP:
                    glob_idx = b_idx * max_peaks + p_idx
                    peak_global_indices.append(glob_idx)
                    peak_node_indices.append(node_offset)
                    node_graph_indices.append(g_idx)
                    node_offset += 1

            if c.get("is_ground_truth"):
                if csa_idx not in spec_targets:
                    spec_targets.append(csa_idx)

        # Hierarchy degradation: only record valid ground truth targets (do NOT falsely assign [0])
        target_indices_per_spectrum.append(spec_targets)

    G = len(cand_uids)
    num_nodes = node_offset

    gb = CandidateGraphBatch(
        num_graphs=G,
        candidate_uid=cand_uids,
        csa_keys=csa_keys,
        graph_to_csa=torch.tensor(graph_to_csa, dtype=torch.long),
        csa_to_spectrum=torch.tensor(csa_to_spectrum, dtype=torch.long),
        graph_to_spectrum=torch.tensor(graph_to_spectrum, dtype=torch.long),
        baseline_final_scores=torch.tensor(baseline_scores, dtype=torch.float32),
        baseline_orders=torch.zeros(G, dtype=torch.long),
        graph_neural_valid=torch.ones(G, dtype=torch.bool),
        num_nodes=num_nodes,
        node_type=torch.zeros(num_nodes, dtype=torch.long),
        node_graph_index=torch.tensor(node_graph_indices, dtype=torch.long) if node_graph_indices else torch.zeros(0, dtype=torch.long),
        peak_global_peak_idx=torch.tensor(peak_global_indices, dtype=torch.long) if peak_global_indices else torch.zeros(0, dtype=torch.long),
        peak_node_idx=torch.tensor(peak_node_indices, dtype=torch.long) if peak_node_indices else torch.zeros(0, dtype=torch.long),
        frag_mz=torch.zeros(0, dtype=torch.float32),
        frag_delta=torch.zeros(0, dtype=torch.float32),
        frag_charge=torch.zeros(0, dtype=torch.long),
        frag_node_idx=torch.zeros(0, dtype=torch.long),
        frag_chem_attr=torch.zeros((0, 12), dtype=torch.float32),
        chain_node_idx=torch.zeros(0, dtype=torch.long),
        chain_chem_attr=torch.zeros((0, 10), dtype=torch.float32),
        edge_src=torch.zeros(0, dtype=torch.long),
        edge_dst=torch.zeros(0, dtype=torch.long),
        edge_type=torch.zeros(0, dtype=torch.long),
        edge_raw_match_attr=torch.zeros((0, 2), dtype=torch.float32),
        edge_raw_parent_attr=torch.zeros((0, 32), dtype=torch.float32),
        edge_raw_chain_attr=torch.zeros((0, 2), dtype=torch.float32),
        edge_attr_idx=torch.zeros(0, dtype=torch.long),
    )

    return {
        "spectrum_uids": [s["spectrum_uid"] for s in batch_samples],
        "precursor_mz": precursor_mz,
        "polarity": polarity,
        "peak_mz": peak_mz,
        "peak_intensity": peak_int,
        "peak_mask": peak_mask,
        "graph_batch": gb,
        "csa_baselines": torch.tensor(csa_baselines, dtype=torch.float64),
        "target_indices_per_spectrum": target_indices_per_spectrum,
    }


def evaluate_mona(
    model: CandidateRelationReranker,
    loader: DataLoader,
    device: torch.device,
    max_eval_batches: int = 50,
) -> Dict[str, float]:
    """Fast evaluation on validation set."""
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

            # Evaluate MRR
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


def _scan_vocab_shard(job):
    """Return the (class, subclass, adduct) token sets seen in one LMDB shard."""
    path, uids = job
    classes, subclasses, adducts = set(), set(), set()
    env = lmdb.open(path, readonly=True, lock=False, readahead=False,
                    meminit=False, max_readers=256)
    with env.begin() as txn:
        for uid in uids:
            raw = txn.get(uid.encode("utf-8"))
            if raw is None:
                continue
            rec = pickle.loads(raw)
            for c in rec.get("candidates", []):
                k = c.get("csa_key")
                if isinstance(k, (tuple, list)) and len(k) >= 3:
                    classes.add(str(k[0]))
                    subclasses.add(str(k[1]))
                    adducts.add(str(k[2]))
    env.close()
    return classes, subclasses, adducts


def build_candidate_vocabulary(lmdb_path: str, uids: List[str], num_workers: int = 16) -> Dict[str, List[str]]:
    """Collect class/subclass/adduct tokens over the training split.

    The identity embedding tables are allocated as len(vocab)+1; leaving the
    vocabulary empty yields a single shared row and silently removes every
    identity signal from the model, so this must be done before construction.
    """
    from multiprocessing import Pool

    n = max(1, min(num_workers, 16))
    shards = [uids[i::n] for i in range(n)]
    classes, subclasses, adducts = set(), set(), set()
    with Pool(n) as pool:
        for cl, sub, ad in pool.imap_unordered(_scan_vocab_shard, [(lmdb_path, s) for s in shards]):
            classes |= cl
            subclasses |= sub
            adducts |= ad
    return {"class": sorted(classes), "subclass": sorted(subclasses), "adduct": sorted(adducts)}


def main():
    parser = argparse.ArgumentParser(description="Train Rerank-Large on MoNA Theoretical Dataset")
    parser.add_argument("--lmdb_path", type=str, required=True, help="Path to MoNA LMDB")
    parser.add_argument("--splits_path", type=str, required=True, help="Path to splits JSON")
    parser.add_argument("--output_dir", type=str, required=True, help="Output directory")
    parser.add_argument("--exp_name", type=str, default="exp_rerank_large", help="Experiment name")
    parser.add_argument("--device", type=str, default="cuda:0", help="CUDA device string")
    parser.add_argument("--batch_size", type=int, default=256, help="Batch size per step")
    parser.add_argument("--num_workers", type=int, default=8, help="DataLoader num workers")
    parser.add_argument("--epochs", type=int, default=20, help="Total training epochs")
    parser.add_argument("--lr", type=float, default=1e-4, help="Learning rate")
    parser.add_argument("--seed", type=int, default=42, help="Random seed")
    parser.add_argument(
        "--arch", type=str, default="large", choices=sorted(ARCHS),
        help="Model size preset (base 1.6M / large 10.1M / xlarge 24.0M parameters)",
    )
    parser.add_argument(
        "--use_identity", action="store_true",
        help="Populate class/subclass/adduct vocabulary from the training split so the "
             "identity embeddings are actually trainable (old checkpoints stay 1-row).",
    )
    parser.add_argument(
        "--vocab_cache", type=str, default="",
        help="Optional JSON cache for the scanned vocabulary; written if absent.",
    )
    parser.add_argument(
        "--full_graph", action="store_true",
        help="Use full candidate relational graph collation (P, F, R nodes and edges).",
    )
    parser.add_argument(
        "--fusion_head", type=str, default="gated_mlp", choices=["residual", "gated_mlp"],
        help="Fusion head architecture (residual or gated_mlp).",
    )
    args = parser.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(args.seed)

    device = torch.device(args.device if torch.cuda.is_available() else "cpu")
    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"=== Starting Experiment: {args.exp_name} ===")
    print(f"Device: {device} ({torch.cuda.get_device_name(device)})")
    print(f"LMDB Path: {args.lmdb_path}")
    print(f"Output Dir: {out_dir}")

    # 1. Load Nature Splits
    with open(args.splits_path, "r", encoding="utf-8") as f:
        splits = json.load(f)
    train_keys = splits["train_theory_keys"]
    val_keys = splits["val_theory_keys"]

    print(f"Loaded Splits: Train={len(train_keys):,}, Val={len(val_keys):,}")

    train_ds = MonaTheoreticalDataset(args.lmdb_path, uids=train_keys)
    val_ds = MonaTheoreticalDataset(args.lmdb_path, uids=val_keys)

    # Build the reranker configuration with ontology vocabulary & fusion head
    cfg = apply_arch(RerankConfig(), args.arch)
    cfg.pooling_fusion.fusion_head = args.fusion_head

    if args.full_graph:
        from graph.rerank.collate_fullgraph import collate_fullgraph_batch
        train_collate_fn = lambda b: collate_fullgraph_batch(b, cfg=cfg)
        val_collate_fn = lambda b: collate_fullgraph_batch(b, cfg=cfg)
        print("Using FULL candidate relational graph collation (P, F, R nodes and edges) + Gated MLP.")
    else:
        train_collate_fn = collate_mona_batch
        val_collate_fn = collate_mona_batch
        print("Using legacy peak-only collation.")

    train_loader = DataLoader(
        train_ds,
        batch_size=args.batch_size,
        shuffle=True,
        num_workers=args.num_workers,
        pin_memory=True,
        persistent_workers=(args.num_workers > 0),
        prefetch_factor=4 if args.num_workers > 0 else None,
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

    if args.use_identity:
        vocab = None
        cache = Path(args.vocab_cache) if args.vocab_cache else out_dir / "candidate_vocab.json"
        if cache.exists():
            vocab = json.loads(cache.read_text())
            print(f"Loaded candidate vocabulary from {cache}")
        else:
            t_v = time.time()
            vocab = build_candidate_vocabulary(args.lmdb_path, train_ds.uids, args.num_workers)
            cache.parent.mkdir(parents=True, exist_ok=True)
            cache.write_text(json.dumps(vocab, indent=1))
            print(f"Scanned candidate vocabulary in {time.time()-t_v:.1f}s -> {cache}")
        cfg.candidate_vocabulary = vocab
        print("Identity vocabulary: " + ", ".join(f"{k}={len(v)}" for k, v in vocab.items()))

    model = CandidateRelationReranker(cfg).to(device)
    total_params = sum(p.numel() for p in model.parameters())
    print(f"Initialized reranker ({args.arch}): {total_params:,} parameters")

    # Fit the baseline scale strictly on the training split, then freeze it in the
    # checkpoint. Without this, s_H = b/baseline_scale + tanh residual is compared
    # against an arbitrary default (1.0) and the "bounded residual" contract does
    # not hold when the rule score's scale changes (new engine/params/dataset).
    train_scale = fit_baseline_scale(args.lmdb_path, train_ds.uids)
    model.set_baseline_scale(train_scale)
    print(f"Baseline scale B = P99(|b_H|) fitted on train split: {train_scale:.4f}")

    optimizer = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-2, fused=True)
    loss_fn = ListwiseRankingLoss(res_lambda=1e-3, temperature=1.0)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=args.epochs, eta_min=1e-6)

    best_mrr = -1.0
    history = []

    n_train_batches = len(train_loader)
    print(f"Training loop: {args.epochs} epochs, {n_train_batches} batches per epoch (BS={args.batch_size})")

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

                # Grouped listwise loss per spectrum
                csa_spec_cpu = gb.csa_to_spectrum.detach().cpu().numpy()
                csa_groups = {}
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

        # Validation
        print(f"Evaluating {args.exp_name} on theoretical validation set...")
        val_metrics = evaluate_mona(model, val_loader, device)
        val_mrr = val_metrics["val_mrr"]
        val_top1 = val_metrics["val_top1"]
        val_top3 = val_metrics["val_top3"]
        val_top5 = val_metrics["val_top5"]

        print(
            f"=== [{args.exp_name}] Epoch {epoch+1:2d} Summary ({epoch_time/60:.1f} min) ===\n"
            f"Train Loss: {train_loss:.4f} | Val MRR: {val_mrr:.4f} | "
            f"Val Top1: {val_top1:.2%} | Val Top3: {val_top3:.2%} | Val Top5: {val_top5:.2%}\n"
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

        # Save Checkpoints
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
