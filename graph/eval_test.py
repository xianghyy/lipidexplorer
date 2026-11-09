#!/usr/bin/env python3
"""Evaluate a trained reranker checkpoint on an experimental test LMDB.

Reports, on the identical spectrum set:
  * engine top-1   : the engine's own rank-1 candidate is a ground truth  (the
                     number the benchmark report quotes)
  * model top-1    : after CSA reranking, the best candidate inside the winning
                     CSA is a ground truth
  * CSA-level top-k / MRR for both the baseline ordering and the model
"""
import argparse, json, pickle, sys
import lmdb, torch
from torch.utils.data import DataLoader, Dataset

sys.path.insert(0, "/data1/xiahy/software")
from graph.rerank.config import RerankConfig
from graph.rerank.model import CandidateRelationReranker
from graph.training.train_mona_rerank_large import collate_mona_batch


class TestDS(Dataset):
    def __init__(self, path, uids=None):
        self.path = path
        env = lmdb.open(path, readonly=True, lock=False)
        with env.begin() as txn:
            if uids is None:
                self.uids = [k.decode() for k, _ in txn.cursor()]
            else:
                self.uids = [u for u in uids if txn.get(u.encode()) is not None]
        env.close()
        self.env = None

    def __len__(self):
        return len(self.uids)

    def __getitem__(self, i):
        if self.env is None:
            self.env = lmdb.open(self.path, readonly=True, lock=False,
                                 readahead=False, meminit=False, max_readers=128)
        with self.env.begin() as txn:
            return pickle.loads(txn.get(self.uids[i].encode()))


def collate_eval(batch):
    out = collate_mona_batch(batch)
    out["raw"] = batch
    return out


def group(batch, out_scores):
    """Per spectrum: [{baseline order, model order, gt csas, cand->gt}]."""
    cs = batch["graph_batch"].csa_to_spectrum.detach().cpu().numpy()
    groups = {}
    for i, s in enumerate(cs):
        groups.setdefault(int(s), []).append(i)
    return groups


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--lmdb", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch_size", type=int, default=1024)
    ap.add_argument("--num_workers", type=int, default=8)
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--max_batches", type=int, default=0)
    args = ap.parse_args()

    dev = torch.device(args.device if torch.cuda.is_available() else "cpu")
    ckpt = torch.load(args.ckpt, map_location="cpu", weights_only=False)
    cfg = RerankConfig.from_dict(ckpt["config"])
    model = CandidateRelationReranker(cfg).to(dev)
    model.load_state_dict(ckpt["model_state"])
    model.eval()
    print(f"ckpt epoch={ckpt.get('epoch')} val_mrr={ckpt.get('val_mrr'):.4f}", flush=True)

    ds = TestDS(args.lmdb)
    loader = DataLoader(ds, batch_size=args.batch_size, shuffle=False,
                        num_workers=args.num_workers, collate_fn=collate_eval)
    print(f"test spectra: {len(ds):,}", flush=True)

    n = 0
    no_gt = 0
    eng1 = 0
    mod1 = 0
    base_hit = [0, 0, 0]     # csa-level top1/3/5
    mod_hit = [0, 0, 0]
    base_mrr = 0.0
    mod_mrr = 0.0
    csa_counts = []

    with torch.no_grad(), torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
        for bi, batch in enumerate(loader):
            if args.max_batches and bi >= args.max_batches:
                break
            gb = batch["graph_batch"].to(dev)
            out = model(precursor_mz=batch["precursor_mz"].to(dev), polarity=batch["polarity"].to(dev),
                        peak_mz=batch["peak_mz"].to(dev), peak_intensity=batch["peak_intensity"].to(dev),
                        peak_mask=batch["peak_mask"].to(dev), graph_batch=gb,
                        csa_baseline_scores=batch["csa_baselines"].to(dev))
            sH = out.s_H.detach().float().cpu().numpy()
            base = batch["csa_baselines"].detach().float().cpu().numpy()
            groups = group(batch, sH)

            csa_of_cand = gb.graph_to_csa.detach().cpu().numpy()
            spec_of_cand = gb.graph_to_spectrum.detach().cpu().numpy()
            pos_by_spec = {}
            for p, s in enumerate(spec_of_cand):
                pos_by_spec.setdefault(int(s), []).append(p)

            for s_idx, samples in enumerate(batch["raw"]):
                ci = groups.get(s_idx, [])
                if not ci:
                    continue
                n += 1
                cands = samples["candidates"]
                gt_cand = [i for i, c in enumerate(cands) if c.get("is_ground_truth")]
                pos = pos_by_spec.get(s_idx, [])
                c2csa = {p: int(csa_of_cand[p]) for p in pos}
                gt_csas = {c2csa[pos[i]] for i in gt_cand if i < len(pos)}
                if not gt_csas:
                    no_gt += 1
                    continue
                if gt_cand and gt_cand[0] == 0:
                    eng1 += 1

                order_b = sorted(ci, key=lambda i: -base[i])
                order_m = sorted(ci, key=lambda i: -sH[i])
                rb = next((k + 1 for k, i in enumerate(order_b) if i in gt_csas), None)
                rm = next((k + 1 for k, i in enumerate(order_m) if i in gt_csas), None)
                if rb:
                    base_mrr += 1.0 / rb
                    for k in range(3):
                        base_hit[k] += int(rb <= k + 1)
                if rm:
                    mod_mrr += 1.0 / rm
                    for k in range(3):
                        mod_hit[k] += int(rm <= k + 1)
                csa_counts.append(len(ci))

                # candidate-level top-1 after reranking: best candidate of winning CSA
                win = order_m[0]
                win_cands = [p for p in pos if c2csa[p] == win]
                if win_cands:
                    best_local = pos.index(min(win_cands))
                    if best_local in gt_cand:
                        mod1 += 1

    denom = max(1, n - no_gt)
    res = {
        "spectra": n, "no_ground_truth": no_gt, "answerable": denom,
        "engine_top1_cand": eng1 / denom,
        "model_top1_cand": mod1 / denom,
        "baseline_csa_top1": base_hit[0] / denom, "baseline_csa_top3": base_hit[1] / denom,
        "baseline_csa_top5": base_hit[2] / denom, "baseline_mrr": base_mrr / denom,
        "model_csa_top1": mod_hit[0] / denom, "model_csa_top3": mod_hit[1] / denom,
        "model_csa_top5": mod_hit[2] / denom, "model_mrr": mod_mrr / denom,
        "mean_csa_per_spectrum": sum(csa_counts) / max(1, len(csa_counts)),
        "ckpt": args.ckpt, "lmdb": args.lmdb,
    }
    json.dump(res, open(args.out, "w"), indent=2)
    for k, v in res.items():
        print(f"  {k}: {v:.4f}" if isinstance(v, float) else f"  {k}: {v}")


if __name__ == "__main__":
    main()
