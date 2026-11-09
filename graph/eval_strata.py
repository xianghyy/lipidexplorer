#!/usr/bin/env python3
"""Check #2 (evidence-density strata) and #5 (baseline-ablated control).

One pass over the data, two forward passes per batch:
  normal    : s_H = b/baseline_scale + tanh residual
  zero-base : s_H = tanh residual only  (csa_baseline_scores := 0)
"""
import argparse, dataclasses, json, pickle, sys
import lmdb, torch, numpy as np
from torch.utils.data import DataLoader, Dataset
sys.path.insert(0, "/data1/xiahy/software")
from graph.rerank.config import RerankConfig
from graph.rerank.model import CandidateRelationReranker
from graph.training.train_mona_rerank_large import collate_mona_batch


class TestDS(Dataset):
    def __init__(self, path):
        self.path = path
        env = lmdb.open(path, readonly=True, lock=False)
        with env.begin() as txn:
            self.uids = [k.decode() for k, _ in txn.cursor()]
        env.close()
        self.env = None

    def __len__(self):
        return len(self.uids)

    def __getitem__(self, i):
        if self.env is None:
            self.env = lmdb.open(self.path, readonly=True, lock=False, readahead=False,
                                 meminit=False, max_readers=128)
        with self.env.begin() as txn:
            return pickle.loads(txn.get(self.uids[i].encode()))


def collate_eval(b):
    out = collate_mona_batch(b)
    out["raw"] = b
    return out


def per_spectrum(gt_flags, csa_of_cand, spec_of_cand, scores):
    """Return dict spec_idx -> (gt_csas, win_local_cand, pos)."""
    res = {}
    n = (max(spec_of_cand.keys()) + 1) if spec_of_cand else 0
    for s in range(n):
        pos = spec_of_cand.get(s, [])
        if not pos:
            continue
        c2csa = {p: csa_of_cand[p] for p in pos}
        gt = [i for i, f in enumerate(gt_flags[s]) if f]
        gt_csas = {c2csa[pos[i]] for i in gt if i < len(pos)}
        csas = sorted({c2csa[p] for p in pos})
        win = max(csas, key=lambda c: scores[c]) if csas else None
        win_cands = [p for p in pos if c2csa[p] == win] if win is not None else []
        win_local = pos.index(min(win_cands)) if win_cands else -1
        res[s] = (gt_csas, win_local, gt, pos)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--lmdb", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--batch_size", type=int, default=512)
    args = ap.parse_args()

    dev = torch.device(args.device)
    ck = torch.load(args.ckpt, map_location="cpu", weights_only=False)
    model = CandidateRelationReranker(RerankConfig.from_dict(ck["config"])).to(dev)
    model.load_state_dict(ck["model_state"])
    model.eval()

    ds = TestDS(args.lmdb)
    loader = DataLoader(ds, batch_size=args.batch_size, shuffle=False, num_workers=6,
                        collate_fn=collate_eval)
    BINS = [(0, 0), (1, 1), (2, 2), (3, 5), (6, 999)]
    stat = {i: [0, 0, 0] for i in range(len(BINS))}   # n, engine_ok, model_ok
    zero = {"n": 0, "model_ok": 0, "engine_ok": 0, "model_ok_not_engine": 0}

    with torch.no_grad(), torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
        for batch in loader:
            gb = batch["graph_batch"].to(dev)
            kw = dict(precursor_mz=batch["precursor_mz"].to(dev), polarity=batch["polarity"].to(dev),
                      peak_mz=batch["peak_mz"].to(dev), peak_intensity=batch["peak_intensity"].to(dev),
                      peak_mask=batch["peak_mask"].to(dev), graph_batch=gb,
                      csa_baseline_scores=batch["csa_baselines"].to(dev))
            out_n = model(**kw)
            kw0 = dict(kw); kw0["csa_baseline_scores"] = torch.zeros_like(kw["csa_baseline_scores"])
            gb0 = dataclasses.replace(gb, baseline_final_scores=torch.zeros_like(gb.baseline_final_scores))
            kw0["graph_batch"] = gb0
            out_z = model(**kw0)

            csa_of_cand = {i: int(v) for i, v in enumerate(gb.graph_to_csa.cpu().numpy())}
            spec_of = {}
            for p, s in enumerate(gb.graph_to_spectrum.cpu().numpy()):
                spec_of.setdefault(int(s), []).append(p)
            sn = out_n.s_H.detach().float().cpu().numpy()
            sz = out_z.s_H.detach().float().cpu().numpy()

            raws = batch["raw"]
            n = len(raws)
            sg_n = per_spectrum([ [c.get("is_ground_truth", False) for c in r["candidates"]] for r in raws],
                                csa_of_cand, spec_of, sn)
            sg_z = per_spectrum([ [c.get("is_ground_truth", False) for c in r["candidates"]] for r in raws],
                                csa_of_cand, spec_of, sz)

            for s, r in enumerate(raws):
                if s not in sg_n:
                    continue
                gt_csas, win_local, gt, pos = sg_n[s]
                if not gt_csas:
                    continue
                cands = r["candidates"]
                nm = len(cands[gt[0]].get("matched_peaks") or []) if gt else 0
                bi = next(i for i, (lo, hi) in enumerate(BINS) if lo <= nm <= hi)
                eng = 1 if gt and gt[0] == 0 else 0
                mod = 1 if win_local in gt else 0
                stat[bi][0] += 1; stat[bi][1] += eng; stat[bi][2] += mod

                gt_csas_z, win_z, _, _ = sg_z.get(s, (set(), -1, [], []))
                mod_z = 1 if win_z in gt else 0
                zero["n"] += 1; zero["engine_ok"] += eng; zero["model_ok"] += mod_z

    res = {"ckpt": args.ckpt, "lmdb": args.lmdb, "bins": [], "zero_baseline": zero}
    print(f"\n{args.ckpt.split('/')[-2]}  |  {args.lmdb.split('/')[-2]}")
    print(f"{'GT matched peaks':>17s} {'n':>8s} {'engine t1':>10s} {'model t1':>10s} {'delta':>8s}")
    for i, (lo, hi) in enumerate(BINS):
        n, e, m = stat[i]
        if n == 0:
            continue
        lab = f"{lo}" if lo == hi else (f">={lo}" if hi > 900 else f"{lo}-{hi}")
        print(f"{lab:>17s} {n:>8,} {100*e/n:9.2f}% {100*m/n:9.2f}% {100*(m-e)/n:+7.2f}pp")
        res["bins"].append({"bin": lab, "n": n, "engine": e/n, "model": m/n})
    z = zero
    print(f"{'overall (zero baseline)':>17s} {z['n']:>8,} {100*z['engine_ok']/z['n']:9.2f}% "
          f"{100*z['model_ok']/z['n']:9.2f}% {100*(z['model_ok']-z['engine_ok'])/z['n']:+7.2f}pp")
    json.dump(res, open(args.out, "w"), indent=2)


if __name__ == "__main__":
    main()
