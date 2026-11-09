#!/usr/bin/env python3
"""Check #3: identity-evidence decoupling on real experimental spectra.

Within one spectrum and one CSA (class/subclass/adduct) every identity token
fed to the model is identical; the only per-candidate variation left is the
matched-peak node set. So:

    same CSA + different peaks -> does q_C change?
        dq == 0 : identity encoder (peaks ignored)
        dq != 0 : evidence enters the score

Controls:
    same CSA + same peaks  (literal duplicates) -> must be exactly 0
    diff CSA + same peaks                       -> isolates identity channel
    diff CSA + diff peaks                       -> reference scale

Plus an interventional swap of peak-node sets between two same-CSA candidates.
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
        self.n = len(self.uids)

    def __len__(self):
        return self.n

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


def pairs_within(groups):
    """groups: dict key -> list of (pos, evid). Yield (pos_i, evid_i, pos_j, evid_j)."""
    for key, items in groups.items():
        for a in range(len(items)):
            for b in range(a + 1, len(items)):
                yield items[a][0], items[a][1], items[b][0], items[b][1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--lmdb", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--batch_size", type=int, default=256)
    ap.add_argument("--max_batches", type=int, default=0)
    ap.add_argument("--fp32", action="store_true")
    args = ap.parse_args()

    dev = torch.device(args.device)
    ck = torch.load(args.ckpt, map_location="cpu", weights_only=False)
    model = CandidateRelationReranker(RerankConfig.from_dict(ck["config"])).to(dev)
    model.load_state_dict(ck["model_state"])
    model.eval()

    ds = TestDS(args.lmdb)
    loader = DataLoader(ds, batch_size=args.batch_size, shuffle=False, num_workers=6,
                        collate_fn=collate_eval)

    rows = {"same_id_diff_evid": [], "same_id_same_evid": [],
            "diff_id_same_evid": [], "diff_id_diff_evid": []}
    swap_rows = []
    base_same, base_diff = 0, 0

    import contextlib
    amp = contextlib.nullcontext() if args.fp32 else torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16)
    with torch.no_grad(), amp:
        for bi, batch in enumerate(loader):
            if args.max_batches and bi >= args.max_batches:
                break
            gb = batch["graph_batch"].to(dev)
            kw = dict(precursor_mz=batch["precursor_mz"].to(dev),
                      polarity=batch["polarity"].to(dev),
                      peak_mz=batch["peak_mz"].to(dev),
                      peak_intensity=batch["peak_intensity"].to(dev),
                      peak_mask=batch["peak_mask"].to(dev),
                      graph_batch=gb,
                      csa_baseline_scores=batch["csa_baselines"].to(dev))
            q = model(**kw).q_C.detach().float().cpu().numpy()
            g2s = gb.graph_to_spectrum.cpu().numpy()
            ngi = gb.node_graph_index

            raws = batch["raw"]
            spec_pos = {}
            for p, s in enumerate(g2s):
                spec_pos.setdefault(int(s), []).append(p)

            swap_pairs = []
            for b, rec in enumerate(raws):
                pos = spec_pos.get(b, [])
                if not pos:
                    continue
                cands = rec["candidates"][:len(pos)]
                nP = min(len(rec.get("peaks", [])), 100)
                keys = [tuple(c["csa_key"]) for c in cands]
                evid = [tuple(sorted(i for i in c.get("matched_peaks", []) if i < nP))
                        for c in cands]
                scores = [float(c.get("score", 0.0)) for c in cands]
                if len(set(scores)) == 1:
                    base_same += 1
                else:
                    base_diff += 1

                by_key, by_evid = {}, {}
                for i, p in enumerate(pos):
                    by_key.setdefault(keys[i], []).append((p, evid[i]))
                    by_evid.setdefault(evid[i], []).append((p, keys[i]))

                for pi, ei, pj, ej in pairs_within(by_key):
                    d = abs(float(q[pi] - q[pj]))
                    if ei == ej:
                        rows["same_id_same_evid"].append(d)
                    else:
                        rows["same_id_diff_evid"].append((d, abs(len(ei) - len(ej)), ei, ej))
                        swap_pairs.append((pi, pj))

                for ei, items in by_evid.items():
                    for a in range(len(items)):
                        for b2 in range(a + 1, len(items)):
                            if items[a][1] != items[b2][1]:
                                rows["diff_id_same_evid"].append(abs(float(q[items[a][0]] - q[items[b2][0]])))
                            else:
                                pass

                # diff id + diff evid reference: sample up to 5 random pairs
                n = len(pos)
                if n > 2:
                    rng = np.random.default_rng(b)
                    for _ in range(5):
                        i, j = rng.choice(n, 2, replace=False)
                        if keys[i] != keys[j] and evid[i] != evid[j]:
                            rows["diff_id_diff_evid"].append(abs(float(q[pos[i]] - q[pos[j]])))

            # interventional swap (max 8 pairs per batch)
            if swap_pairs:
                sel, used = [], set()
                for pi, pj in swap_pairs:
                    if pi in used or pj in used:
                        continue
                    sel.append((pi, pj)); used.add(pi); used.add(pj)
                    if len(sel) >= 16:
                        break
                perm = {}
                for pi, pj in sel:
                    perm[pi] = pj
                    perm[pj] = pi
                ngi2 = ngi.clone()
                for g, g2 in perm.items():
                    ngi2[ngi == g] = g2
                gb2 = dataclasses.replace(gb, node_graph_index=ngi2)
                kw2 = dict(kw); kw2["graph_batch"] = gb2
                q2 = model(**kw2).q_C.detach().float().cpu().numpy()
                for pi, pj in sel:
                    swap_rows.append((abs(float(q2[pi] - q[pj])), abs(float(q2[pi] - q[pi]))))

    def summ(v):
        v = np.asarray(v, dtype=np.float64)
        if v.size == 0:
            return {"n": 0}
        return {"n": int(v.size), "mean": float(v.mean()), "median": float(np.median(v)),
                "p90": float(np.percentile(v, 90)), "max": float(v.max()),
                "frac_lt_1e-7": float((v < 1e-7).mean())}

    res = {}
    res["same_id_diff_evid_n_pairs"] = len(rows["same_id_diff_evid"])
    res["same_id_diff_evid_dq"] = summ([r[0] for r in rows["same_id_diff_evid"]])
    dn = np.array([r[1] for r in rows["same_id_diff_evid"]], dtype=np.float64)
    dq = np.array([r[0] for r in rows["same_id_diff_evid"]], dtype=np.float64)
    if dq.size > 2 and dn.std() > 0:
        res["corr_absdq_absdn"] = float(np.corrcoef(dq, dn)[0, 1])
        res["mean_dq_when_dn_ge1"] = float(dq[dn >= 1].mean()) if (dn >= 1).any() else None
    res["same_id_same_evid_dq"] = summ(rows["same_id_same_evid"])
    res["diff_id_same_evid_dq"] = summ(rows["diff_id_same_evid"])
    res["diff_id_diff_evid_dq"] = summ(rows["diff_id_diff_evid"])
    res["baseline_constant_within_csa"] = {"constant": base_same, "varies": base_diff}
    if swap_rows:
        s = np.asarray(swap_rows)
        res["swap"] = {"n": int(len(s)),
                       "mean_q_after_swap_vs_partner_before": float(s[:, 0].mean()),
                       "mean_q_after_swap_vs_self_before": float(s[:, 1].mean()),
                       "frac_exact_partner": float((s[:, 0] < 1e-6).mean()),
                       "frac_exact_self": float((s[:, 1] < 1e-6).mean())}
    res["ckpt"] = args.ckpt
    res["lmdb"] = args.lmdb
    res["n_spectra"] = len(ds)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
