"""evaluate_test_suite_v2.py
Comprehensive Blind Evaluation on Real Experimental Test Sets:
1. LipidSearch (43,002 real experimental spectra)
2. MS2Lipid (29,882 authentic standard spectra)
Evaluates:
- Baseline (Raw LipidExplorer baseline)
- Exp 1 Model (Trained on Pre-Arbitration in-silico spectra)
- Exp 2 Model (Trained on Post-Arbitration in-silico spectra)
Computes Top-1, Top-3, Top-5, Top-20 accuracy, MRR, Win/Loss/Tie.
"""
from __future__ import annotations

import argparse
import json
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import duckdb
import lmdb
import pickle
import numpy as np
import torch
from torch.utils.data import DataLoader, Dataset

from graph.rerank.config import RerankConfig
from graph.rerank.dataset import collate_precomputed_batch
from graph.rerank.model import CandidateRelationReranker


class PrecomputedEvaluationDataset(Dataset):
    """Fast dataset reading precomputed experimental spectrum graphs from LMDB."""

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


def run_evaluation_on_dataset(
    model_name: str,
    model: CandidateRelationReranker,
    dataset: PrecomputedEvaluationDataset,
    device: torch.device,
    batch_size: int = 128,
    num_workers: int = 8,
) -> Dict[str, Any]:
    """Execute model evaluation and collect exact ranking metrics."""
    loader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=False,
        num_workers=num_workers,
        pin_memory=True,
        persistent_workers=(num_workers > 0),
        prefetch_factor=2 if num_workers > 0 else None,
        collate_fn=collate_precomputed_batch,
    )

    model.eval()
    top1_c = 0
    top3_c = 0
    top5_c = 0
    top20_c = 0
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
        for b_idx, batch in enumerate(loader):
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

                # Model rank
                m_order = sorted(range(len(spec_m_scores)), key=lambda i: spec_m_scores[i], reverse=True)
                ranked_m_csas = [spec_csas[i] for i in m_order]

                # Baseline rank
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
                    if m_rank <= 20:
                        top20_c += 1
                    mrr_sum += 1.0 / m_rank

                if b_rank is not None:
                    if b_rank == 1:
                        base_top1_c += 1
                    if b_rank <= 3:
                        base_top3_c += 1
                    if b_rank <= 5:
                        base_top5_c += 1
                    base_mrr_sum += 1.0 / b_rank

                # Win / Loss
                if m_rank is not None and b_rank is not None:
                    if m_rank < b_rank:
                        wins += 1
                    elif m_rank > b_rank:
                        losses += 1
                    else:
                        ties += 1
                elif m_rank is not None and b_rank is None:
                    wins += 1
                elif m_rank is None and b_rank is not None:
                    losses += 1
                else:
                    ties += 1

                total += 1

    elapsed = time.time() - t0
    N = max(total, 1)

    return {
        "model_name": model_name,
        "total_evaluated": total,
        "elapsed_seconds": elapsed,
        "throughput_spec_s": total / max(elapsed, 0.1),
        "model_top1": top1_c / N,
        "model_top3": top3_c / N,
        "model_top5": top5_c / N,
        "model_top20": top20_c / N,
        "model_mrr": mrr_sum / N,
        "baseline_top1": base_top1_c / N,
        "baseline_top3": base_top3_c / N,
        "baseline_top5": base_top5_c / N,
        "baseline_mrr": base_mrr_sum / N,
        "wins": wins,
        "losses": losses,
        "ties": ties,
        "net_gain_top1": (top1_c - base_top1_c) / N,
    }


def load_model_from_checkpoint(ckpt_path: str, device: torch.device) -> CandidateRelationReranker:
    ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    cfg = RerankConfig()
    cfg.spectrum_encoder.d_model = 256
    cfg.spectrum_encoder.n_layers = 6
    cfg.spectrum_encoder.n_heads = 8
    cfg.spectrum_encoder.d_ff = 1024
    cfg.gnn.node_dim = 256
    cfg.gnn.n_layers = 4
    cfg.gnn.num_heads = 8
    model = CandidateRelationReranker(cfg).to(device)
    model.load_state_dict(ckpt["model_state"], strict=False)
    model.eval()
    return model


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--batch_size", type=int, default=128)
    parser.add_argument("--num_workers", type=int, default=8)
    args = parser.parse_args()

    device = torch.device(args.device if torch.cuda.is_available() else "cpu")
    print(f"=== Starting Real Experimental Blind Test Suite on {device} ===")

    manifest_path = "graph/data_cleaned_v2/manifests/rerank_candidates.parquet"
    lmdb_path = "graph/artifacts/v2_training/precomputed_graphs.lmdb"

    # Query records for LipidSearch and MS2Lipid
    con = duckdb.connect()
    q = f"""
    SELECT record_uid, source_dataset, csa_json
    FROM '{manifest_path}'
    WHERE rerank_record_candidate = true
    """
    all_rows = con.execute(q).fetchall()

    # Filter to available records in LMDB
    print(f"Verifying {len(all_rows)} records against precomputed LMDB...")
    env = lmdb.open(lmdb_path, readonly=True, max_readers=1, lock=False)
    with env.begin() as txn:
        valid_by_dataset = defaultdict(list)
        for r_uid, src, csa_str in all_rows:
            if txn.get(r_uid.encode("utf-8")) is not None:
                try:
                    cj = json.loads(csa_str) if isinstance(csa_str, str) else csa_str
                    truth_csa = (str(cj[0]), str(cj[1]), str(cj[2]))
                except Exception:
                    truth_csa = None
                valid_by_dataset[src].append({
                    "record_uid": r_uid,
                    "truth_csa": truth_csa,
                })
    env.close()

    print("Validated Experimental Cohorts:")
    for src, recs in valid_by_dataset.items():
        print(f"  - {src}: {len(recs):,} records")

    # Load Model Checkpoints
    ckpt_exp1 = "graph/artifacts/v2_training/exp1_pre_arbitration/best_checkpoint.pt"
    ckpt_exp2 = "graph/artifacts/v2_training/exp2_post_arbitration/best_checkpoint.pt"

    print(f"Loading Exp1 Model from {ckpt_exp1}...")
    model_exp1 = load_model_from_checkpoint(ckpt_exp1, device)

    print(f"Loading Exp2 Model from {ckpt_exp2}...")
    model_exp2 = load_model_from_checkpoint(ckpt_exp2, device)

    results_all = {}

    target_datasets = ["LipidSearch", "MS2Lipid"]
    for dset_name in target_datasets:
        recs = valid_by_dataset[dset_name]
        print(f"\n==================================================")
        print(f"   Evaluating on {dset_name} ({len(recs):,} spectra)")
        print(f"==================================================")

        ds = PrecomputedEvaluationDataset(lmdb_path, recs)

        # 1. Evaluate Exp1 (Pre-Arbitration in-silico trained)
        print(f"\nRunning Exp1 (Pre-Arbitration in-silico model)...")
        res_exp1 = run_evaluation_on_dataset(
            "Exp1_Pre_Arbitration", model_exp1, ds, device,
            batch_size=args.batch_size, num_workers=args.num_workers
        )

        # 2. Evaluate Exp2 (Post-Arbitration in-silico trained)
        print(f"Running Exp2 (Post-Arbitration in-silico model)...")
        res_exp2 = run_evaluation_on_dataset(
            "Exp2_Post_Arbitration", model_exp2, ds, device,
            batch_size=args.batch_size, num_workers=args.num_workers
        )

        results_all[dset_name] = {
            "Exp1_Pre_Arbitration": res_exp1,
            "Exp2_Post_Arbitration": res_exp2,
        }

        # Print summary table
        print(f"\n--- Benchmark Results on {dset_name} ---")
        print(f"{'Method / Model':<28} | {'Top-1':<9} | {'Top-3':<9} | {'Top-5':<9} | {'MRR':<8} | {'Net Win':<9}")
        print("-" * 80)
        print(f"{'LipidExplorer Baseline':<28} | {res_exp1['baseline_top1']*100:6.2f}%   | {res_exp1['baseline_top3']*100:6.2f}%   | {res_exp1['baseline_top5']*100:6.2f}%   | {res_exp1['baseline_mrr']:6.4f}   | {'-':<9}")
        print(f"{'Exp1 (Pre-Arbitration Model)':<28} | {res_exp1['model_top1']*100:6.2f}%   | {res_exp1['model_top3']*100:6.2f}%   | {res_exp1['model_top5']*100:6.2f}%   | {res_exp1['model_mrr']:6.4f}   | {res_exp1['net_gain_top1']*100:+6.2f}%")
        print(f"{'Exp2 (Post-Arbitration Model)':<28} | {res_exp2['model_top1']*100:6.2f}%   | {res_exp2['model_top3']*100:6.2f}%   | {res_exp2['model_top5']*100:6.2f}%   | {res_exp2['model_mrr']:6.4f}   | {res_exp2['net_gain_top1']*100:+6.2f}%")

    out_file = Path("graph/artifacts/v2_training/blind_test_evaluation_results.json")
    with open(out_file, "w", encoding="utf-8") as f:
        json.dump(results_all, f, indent=2)
    print(f"\nSaved comprehensive benchmark report to {out_file}")


if __name__ == "__main__":
    main()

