#!/usr/bin/env python3
"""Clean, uncorrupted CSA evaluation of Reranker models.

Fixes the 78.6% False Ground Truth bug in LMDB by dynamically computing
ground-truth match for every candidate using eval_stats_v3_unified logic:
  - Class match: _classes_match(cand.class_key, gt_class)
  - Subclass match: _check_subclass_match(cand.class_key, cand.subclass_key, cand.subclass_key, gt_sub_norm, gt_contents)
  - Adduct match: cand.adduct == gt_adduct
"""
from __future__ import annotations
import argparse, dataclasses, json, os, pickle, sys, time
import lmdb, numpy as np, torch
from torch.utils.data import DataLoader, Dataset

sys.path.insert(0, "/data1/xiahy/software")
from graph.rerank.config import RerankConfig
from graph.rerank.model import CandidateRelationReranker
from graph.training.train_mona_rerank_large import collate_mona_batch
from graph.rerank.eval_stats_v3_unified import (
    _classes_match, _check_subclass_match, parse_lipid_group_key,
    parse_adduct, _normalize_zero_chain_ground_truth, _normalize_st_ground_truth,
    _infer_gt_subclass, _normalize_subclass_name, CLASS_SYNONYMS
)


def get_true_matching_cands(rec: dict) -> list[int]:
    """Return indices of candidates that truly match Ground Truth CSA."""
    gt = rec.get("ground_truth") or {}
    orig_key = gt.get("lipid_group_key") or gt.get("name") or ""
    gt_cls, gt_cnt, gt_add = parse_lipid_group_key(orig_key)
    if not gt_add:
        gt_add = parse_adduct(gt.get("adduct_type") or rec.get("gt_adduct") or "")
    sub_name = gt.get("subclass_name") or ""
    gt_cls, gt_cnt, sub_name, _ = _normalize_zero_chain_ground_truth(
        gt_cls, gt_cnt, sub_name, gt.get("name") or ""
    )
    gt_cls, gt_cnt, sub_name = _normalize_st_ground_truth(
        gt_cls, gt_cnt, sub_name, orig_key, gt
    )
    if not sub_name or sub_name == gt_cls or sub_name in CLASS_SYNONYMS:
        inf = _infer_gt_subclass(gt_cls, gt_cnt, gt_name=gt.get("name") or "")
        if inf:
            sub_name = inf
    gt_sub_norm = _normalize_subclass_name(sub_name)

    matches = []
    for ci, c in enumerate(rec.get("candidates", [])):
        c_ok = _classes_match(c.get("class_key", ""), gt_cls)
        a_ok = (c.get("adduct", "") == gt_add)
        s_ok = _check_subclass_match(
            c.get("class_key", ""), c.get("subclass_key", ""),
            c.get("subclass_key", ""), gt_sub_norm, gt_cnt
        )
        if c_ok and s_ok and a_ok:
            matches.append(ci)
    return matches


class LMDB(Dataset):
    def __init__(self, path: str):
        self.path = path
        with lmdb.open(path, readonly=True, lock=False) as env:
            with env.begin() as txn:
                self.uids = [k.decode() for k, _ in txn.cursor()]
        self.env = None

    def __len__(self):
        return len(self.uids)

    def __getitem__(self, i):
        if self.env is None:
            self.env = lmdb.open(self.path, readonly=True, lock=False,
                                 readahead=False, meminit=False, max_readers=128)
        with self.env.begin() as txn:
            return pickle.loads(txn.get(self.uids[i].encode()))


def collate_eval(b):
    out = collate_mona_batch(b)
    out["raw"] = b
    return out


def evaluate_clean_metrics(sH_per_csa, raws, csa_of_cand, spec_of_cand):
    """Compute top-1 and MRR using ONLY true ground truth matches."""
    cand_hits = 0
    csa_hits = 0
    csa_mrr_sum = 0.0
    n_gt_present = 0
    n_total = 0

    for s, r in enumerate(raws):
        n_total += 1
        pos = spec_of_cand.get(s, [])
        if not pos:
            continue
        cands = r["candidates"]
        L = min(len(pos), len(cands))
        if L == 0:
            continue

        pos_csa = [csa_of_cand[pos[i]] for i in range(L)]
        pos_score = [float(sH_per_csa[pos_csa[i]]) for i in range(L)]

        # Dynamically compute clean GT matches
        true_indices = get_true_matching_cands(r)
        gt_csas = set(pos_csa[i] for i in true_indices if i < L)

        if not gt_csas:
            # GT not in candidate pool
            continue

        n_gt_present += 1

        # Candidate-level top-1
        best_i = max(range(L), key=lambda i: pos_score[i])
        if pos_csa[best_i] in gt_csas:
            cand_hits += 1

        # CSA-level ranking
        csa_list = sorted(set(pos_csa))
        csa_best = {}
        for i, c in enumerate(pos_csa):
            if c not in csa_best or pos_score[i] > csa_best[c]:
                csa_best[c] = pos_score[i]
        csa_list.sort(key=lambda c: csa_best[c], reverse=True)

        for rk, c in enumerate(csa_list, 1):
            if c in gt_csas:
                if rk == 1:
                    csa_hits += 1
                csa_mrr_sum += 1.0 / rk
                break

    return {
        "n_total": n_total,
        "n_gt_present": n_gt_present,
        "cand_hits": cand_hits,
        "csa_hits": csa_hits,
        "csa_mrr_sum": csa_mrr_sum,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ckpt", type=str, default="/data1/xiahy/software/graph/artifacts/v2_training/runs/r1_large/best_checkpoint.pt")
    parser.add_argument("--lmdb", type=str, default="/data1/xiahy/software/graph/artifacts/v2_training/union_top50_20261105/MS2Lipid_input/lmdb_post")
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--batch_size", type=int, default=128)
    parser.add_argument("--max_batches", type=int, default=None)
    args = parser.parse_args()

    dev = torch.device(args.device)
    print(f"Loading checkpoint: {args.ckpt}")
    ck = torch.load(args.ckpt, map_location="cpu", weights_only=False)
    cfg = RerankConfig.from_dict(ck["config"])
    model = CandidateRelationReranker(cfg).to(dev)
    model.load_state_dict(ck["model_state"])
    model.eval()

    ds = LMDB(args.lmdb)
    print(f"Dataset: {args.lmdb} (N={len(ds)})")

    modes = ["baseline", "normal", "zero_baseline", "shuffled"]
    results = {}

    for mode in modes:
        t0 = time.time()
        loader = DataLoader(ds, batch_size=args.batch_size, shuffle=False,
                            num_workers=4, collate_fn=collate_eval)
        
        tot_n = 0
        tot_gt_present = 0
        tot_cand_hits = 0
        tot_csa_hits = 0
        tot_csa_mrr = 0.0

        with torch.no_grad(), torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
            for bi, batch in enumerate(loader):
                if args.max_batches and bi >= args.max_batches:
                    break
                gb = batch["graph_batch"].to(dev)
                kw = dict(
                    precursor_mz=batch["precursor_mz"].to(dev),
                    polarity=batch["polarity"].to(dev),
                    peak_mz=batch["peak_mz"].to(dev),
                    peak_intensity=batch["peak_intensity"].to(dev),
                    peak_mask=batch["peak_mask"].to(dev),
                    graph_batch=gb,
                    csa_baseline_scores=batch["csa_baselines"].to(dev)
                )

                if mode == "baseline":
                    bs = gb.baseline_final_scores.detach().float().cpu().numpy()
                    csa_arr = gb.graph_to_csa.cpu().numpy()
                    num_csas = int(csa_arr.max()) + 1 if len(csa_arr) else 0
                    sH = np.full(num_csas, -1e18, dtype=np.float32)
                    for i in range(len(bs)):
                        c = int(csa_arr[i])
                        if bs[i] > sH[c]:
                            sH[c] = bs[i]
                elif mode == "shuffled":
                    shuffled_bs = gb.baseline_final_scores.clone()
                    g2s = gb.graph_to_spectrum
                    for s in range(g2s.max().item() + 1):
                        mask = (g2s == s)
                        if mask.sum() > 1:
                            perm = torch.randperm(int(mask.sum()), device=dev)
                            shuffled_bs[mask] = shuffled_bs[mask][perm]
                    kw["graph_batch"] = dataclasses.replace(gb, baseline_final_scores=shuffled_bs)
                    out = model(**kw)
                    sH = out.s_H.detach().float().cpu().numpy()
                elif mode == "zero_baseline":
                    kw["graph_batch"] = dataclasses.replace(
                        gb, baseline_final_scores=torch.zeros_like(gb.baseline_final_scores)
                    )
                    out = model(**kw)
                    sH = out.s_H.detach().float().cpu().numpy()
                elif mode == "normal":
                    out = model(**kw)
                    sH = out.s_H.detach().float().cpu().numpy()

                csa_of_cand = {i: int(v) for i, v in enumerate(gb.graph_to_csa.cpu().numpy())}
                g2s = gb.graph_to_spectrum.cpu().numpy()
                spec_of = {}
                for i, s in enumerate(g2s):
                    spec_of.setdefault(int(s), []).append(i)

                m = evaluate_clean_metrics(sH, batch["raw"], csa_of_cand, spec_of)
                tot_n += m["n_total"]
                tot_gt_present += m["n_gt_present"]
                tot_cand_hits += m["cand_hits"]
                tot_csa_hits += m["csa_hits"]
                tot_csa_mrr += m["csa_mrr_sum"]

        elapsed = time.time() - t0
        cond_top1 = tot_csa_hits / tot_gt_present if tot_gt_present else 0.0
        cond_mrr = tot_csa_mrr / tot_gt_present if tot_gt_present else 0.0
        overall_top1 = tot_csa_hits / tot_n if tot_n else 0.0

        results[mode] = {
            "n_total": tot_n,
            "n_gt_present": tot_gt_present,
            "csa_top1_conditional": round(cond_top1 * 100, 3),
            "csa_mrr_conditional": round(cond_mrr, 4),
            "csa_top1_overall": round(overall_top1 * 100, 3),
            "elapsed_s": round(elapsed, 1),
        }
        print(f"[{mode:14s}] Cond Top-1: {cond_top1*100:6.2f}% | Overall Top-1: {overall_top1*100:6.2f}% | MRR: {cond_mrr:.4f} | GT_Present: {tot_gt_present}/{tot_n} ({elapsed:.1f}s)", flush=True)

    print("\n=== FINAL RESULTS (CLEAN EVALUATION) ===")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
