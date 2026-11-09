#!/usr/bin/env python3
"""T0 ablation pass (inference-only): evidence / ontology / both / baseline channels.

Runs multiple forward modes on the SAME checkpoint + data:
  normal          : s_H as-is
  no_evidence     : z_unexp=0, unexp_stats=0 (B1)
  no_ontology     : h_ontology=0 via zeroed embeddings (B2)
  no_both         : B1 + B2 (B3)
  baseline        : pure rule score (sanity; should equal engine)
  zero_baseline   : residual only (check #5)
"""
from __future__ import annotations
import argparse, dataclasses, json, os, pickle, sys, time
import lmdb, numpy as np, torch
from torch.utils.data import DataLoader, Dataset
sys.path.insert(0, "/data1/xiahy/software")

from graph.rerank.config import RerankConfig
from graph.rerank.model import CandidateRelationReranker
from graph.training.train_mona_rerank_large import collate_mona_batch


class ZeroEmbedding(torch.nn.Module):
    """Embedding that always returns zeros -- kills ontology channel."""
    def __init__(self, num_embeddings, embedding_dim, device):
        super().__init__()
        self.num_embeddings = num_embeddings
        self.embedding_dim = embedding_dim
        self.register_buffer("_z", torch.zeros(1, dtype=torch.float32, device=device))
    def forward(self, x):
        return torch.zeros(*x.shape, self.embedding_dim, device=x.device, dtype=torch.float32)


class LMDB(Dataset):
    def __init__(self, path):
        self.path = path
        with lmdb.open(path, readonly=True, lock=False) as env:
            with env.begin() as txn:
                self.uids = [k.decode() for k, _ in txn.cursor()]
        self.env = None
    def __len__(self): return len(self.uids)
    def __getitem__(self, i):
        if self.env is None:
            self.env = lmdb.open(self.path, readonly=True, lock=False,
                                 readahead=False, meminit=False, max_readers=128)
        with self.env.begin() as txn:
            return pickle.loads(txn.get(self.uids[i].encode()))


def collate_eval(b):
    out = collate_mona_batch(b); out["raw"] = b; return out


def compute_accuracy(sH_per_csa, raws, csa_of_cand, spec_of_cand):
    cand_top1 = csa_top1 = 0; csa_mrr = 0.0; n = 0
    for s, r in enumerate(raws):
        pos = spec_of_cand.get(s, [])
        if not pos: continue
        cands = r["candidates"]
        L = min(len(pos), len(cands))
        if L == 0: continue
        # Per-position: candidate position -> CSA index
        pos_csa = [csa_of_cand[pos[i]] for i in range(L)]
        # Per-position score (sH is per-CSA)
        pos_score = [float(sH_per_csa[pos_csa[i]]) for i in range(L)]
        # GT CSA set
        gt_csas = set()
        for i in range(L):
            if cands[i].get("is_ground_truth"):
                gt_csas.add(pos_csa[i])
        if not gt_csas: continue
        # Candidate-level top-1: best candidate position
        best_i = max(range(L), key=lambda i: pos_score[i])
        if pos_csa[best_i] in gt_csas: cand_top1 += 1
        # CSA-level top-1 / MRR
        csa_list = sorted(set(pos_csa))
        csa_best = {}
        for i, c in enumerate(pos_csa):
            if c not in csa_best or pos_score[i] > csa_best[c]:
                csa_best[c] = pos_score[i]
        csa_list.sort(key=lambda c: csa_best[c], reverse=True)
        for rk, c in enumerate(csa_list, 1):
            if c in gt_csas:
                csa_top1 += int(rk == 1); csa_mrr += 1.0 / rk; break
        n += 1
    if n == 0: return (0, 0, 0, 0)
    return (cand_top1 / n, csa_top1 / n, csa_mrr / n, n)


def load_model(ckpt_path, device, kill_ontology=False):
    dev = torch.device(device)
    ck = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    cfg = RerankConfig.from_dict(ck["config"])
    model = CandidateRelationReranker(cfg).to(dev)
    model.load_state_dict(ck["model_state"]); model.eval()
    if kill_ontology:
        for key in ("class", "subclass", "adduct"):
            emb = model.candidate_embeddings[key]
            model.candidate_embeddings[key] = ZeroEmbedding(emb.num_embeddings, emb.embedding_dim, dev)
    return model, ck


def run_pass(args, mode, kill_ontology, zero_unexp, zero_baseline, shuffle_baseline, use_baseline_only):
    model, ck = load_model(args.ckpt, args.device, kill_ontology=kill_ontology)
    ds = LMDB(args.lmdb)
    loader = DataLoader(ds, batch_size=args.batch_size, shuffle=False,
                        num_workers=args.num_workers, collate_fn=collate_eval)
    print(f"[{mode}] n={len(ds):,}  ckpt_epoch={ck.get('epoch')}", flush=True)
    dev = torch.device(args.device)
    cand_hits = csa_hits = 0; csa_mrr_sum = 0.0; n = 0
    t0 = time.time()
    with torch.no_grad(), torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
        for bi, batch in enumerate(loader):
            if args.max_batches and bi >= args.max_batches: break
            gb = batch["graph_batch"].to(dev)
            kw = dict(precursor_mz=batch["precursor_mz"].to(dev), polarity=batch["polarity"].to(dev),
                      peak_mz=batch["peak_mz"].to(dev), peak_intensity=batch["peak_intensity"].to(dev),
                      peak_mask=batch["peak_mask"].to(dev), graph_batch=gb,
                      csa_baseline_scores=batch["csa_baselines"].to(dev))
            if shuffle_baseline:
                # Shuffle baseline_final_scores within each spectrum to destroy rule-engine ranking
                shuffled_bs = gb.baseline_final_scores.clone()
                g2s = gb.graph_to_spectrum
                for s in range(g2s.max().item() + 1):
                    mask = g2s == s
                    if mask.sum() > 1:
                        perm = torch.randperm(int(mask.sum()), device=dev)
                        shuffled_bs[mask] = shuffled_bs[mask][perm]
                kw["graph_batch"] = dataclasses.replace(gb, baseline_final_scores=shuffled_bs)
            if use_baseline_only:
                # Pool per-candidate baseline to per-CSA (max)
                bs = gb.baseline_final_scores.detach().float().cpu().numpy()
                csa_arr = gb.graph_to_csa.cpu().numpy()
                num_csas = int(csa_arr.max()) + 1 if len(csa_arr) else 0
                sH = np.full(num_csas, -1e18, dtype=np.float32)
                for i in range(len(bs)):
                    c = int(csa_arr[i])
                    if bs[i] > sH[c]: sH[c] = bs[i]
            else:
                if zero_baseline:
                    kw["graph_batch"] = dataclasses.replace(gb, baseline_final_scores=torch.zeros_like(gb.baseline_final_scores))
                if zero_unexp:
                    kw["graph_batch"] = dataclasses.replace(gb, graph_neural_valid=torch.zeros_like(gb.graph_neural_valid))
                out = model(**kw)
                if zero_unexp:
                    out.z_unexp.zero_(); out.unexp_stats.zero_()
                sH = out.s_H.detach().float().cpu().numpy()
            # csa_of_cand maps candidate position -> CSA index
            csa_of_cand = {i: int(v) for i, v in enumerate(gb.graph_to_csa.cpu().numpy())}
            # spec_of maps spectrum idx -> list of candidate positions
            spec_of = {}
            for p, s in enumerate(gb.graph_to_spectrum.cpu().numpy()):
                spec_of.setdefault(int(s), []).append(p)
            ct1, st1, sm, sn = compute_accuracy(sH, batch["raw"], csa_of_cand, spec_of)
            cand_hits += ct1 * sn; csa_hits += st1 * sn; csa_mrr_sum += sm * sn; n += sn
    elapsed = time.time() - t0
    if n == 0: return {"mode": mode, "n": 0, "elapsed_s": round(elapsed, 1)}
    return {"mode": mode, "n": int(n), "candidate_top1": round(cand_hits / n, 6),
            "csa_top1": round(csa_hits / n, 6), "csa_mrr": round(csa_mrr_sum / n, 6),
            "elapsed_s": round(elapsed, 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--lmdb", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--batch_size", type=int, default=1024)
    ap.add_argument("--num_workers", type=int, default=6)
    ap.add_argument("--max_batches", type=int, default=0)
    ap.add_argument("--mode", default="all", choices=["all", "normal", "no_evidence",
                   "no_ontology", "no_both", "baseline", "zero_baseline", "shuffled"])
    args = ap.parse_args()

    dispatch = {
        "normal":        (False, False, False, False, False),
        "no_evidence":   (False, True,  False, False, False),
        "no_ontology":   (True,  False, False, False, False),
        "no_both":       (True,  True,  False, False, False),
        "baseline":      (False, False, False, False, True),
        "zero_baseline": (False, False, True,  False, False),
        "shuffled":      (False, False, False, True,  False),
    }

    modes = list(dispatch) if args.mode == "all" else [args.mode]
    results = []
    for m in modes:
        ko, ze, zb, sb, ub = dispatch[m]
        res = run_pass(args, m, kill_ontology=ko, zero_unexp=ze, zero_baseline=zb,
                       shuffle_baseline=sb, use_baseline_only=ub)
        results.append(res)
        print(f"  {m}: n={res['n']} ctop1={res.get('candidate_top1'):.4f}  ctop1={res.get('csa_top1'):.4f}  cmrr={res.get('csa_mrr'):.4f}", flush=True)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as f:
        json.dump({"ckpt": args.ckpt, "lmdb": args.lmdb, "modes": results}, f, indent=2)
    print(f"Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
