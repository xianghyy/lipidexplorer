#!/usr/bin/env python3
"""High-performance script to clean ground truth in union LMDBs.

Replaces the corrupted `csa_top` boolean mask bug with exact dynamic candidate matching:
  - Class: _classes_match(cand.class_key, gt_class)
  - Subclass: _check_subclass_match(cand.class_key, cand.subclass_key, cand.subclass_key, gt_sub_norm, gt_contents)
  - Adduct: cand.adduct == gt_adduct

Writes clean LMDB with:
  - cand["is_ground_truth"] = true match
  - record["target_indices"] = true match indices
  - record["target_indices_union"] = true match indices
"""
from __future__ import annotations
import argparse, multiprocessing as mp, os, pickle, sys, time
from pathlib import Path
import lmdb

sys.path.insert(0, "/data1/xiahy/software")
from graph.rerank.eval_stats_v3_unified import (
    _classes_match, _check_subclass_match, parse_lipid_group_key,
    parse_adduct, _normalize_zero_chain_ground_truth, _normalize_st_ground_truth,
    _infer_gt_subclass, _normalize_subclass_name, CLASS_SYNONYMS, KNOWN_LIPID_PREFIXES
)
import re


def parse_ground_truth_for_record(rec: dict):
    gt = rec.get("ground_truth") or {}
    orig_key = gt.get("lipid_group_key") or gt.get("name") or ""
    subclass_name = gt.get("subclass_name") or ""
    gt_class, gt_contents, gt_adduct = parse_lipid_group_key(orig_key)
    if not gt_class:
        c_m = re.match(r"^([A-Za-z0-9\-_]+)", orig_key)
        if c_m and (c_m.group(1) in KNOWN_LIPID_PREFIXES or c_m.group(1).upper() in KNOWN_LIPID_PREFIXES):
            gt_class = c_m.group(1)
            gt_contents = ""
            gt_adduct = parse_adduct(gt.get("adduct_type") or rec.get("gt_adduct") or "")
        else:
            gt_class = rec.get("gt_class") or ""
            gt_contents = ""
            gt_adduct = parse_adduct(gt.get("adduct_type") or rec.get("gt_adduct") or "")
    if not gt_adduct:
        gt_adduct = parse_adduct(gt.get("adduct_type") or rec.get("gt_adduct") or "")

    gt_class, gt_contents, subclass_name, _ = _normalize_zero_chain_ground_truth(
        gt_class, gt_contents, subclass_name, gt.get("name") or ""
    )
    gt_class, gt_contents, subclass_name = _normalize_st_ground_truth(
        gt_class, gt_contents, subclass_name, orig_key, gt
    )
    if not subclass_name or subclass_name == gt_class or subclass_name in CLASS_SYNONYMS:
        inferred = _infer_gt_subclass(gt_class, gt_contents, gt_name=gt.get("name") or "")
        if inferred:
            subclass_name = inferred
    gt_sub_norm = _normalize_subclass_name(subclass_name)
    return gt_class, gt_contents, gt_sub_norm, gt_adduct


def clean_single_record(raw_bytes: bytes) -> tuple[dict, list[int]]:
    rec = pickle.loads(raw_bytes)
    gt_cls, gt_cnt, gt_sub_norm, gt_add = parse_ground_truth_for_record(rec)

    matches = []
    cands = rec.get("candidates", [])
    for ci, c in enumerate(cands):
        c_ok = _classes_match(c.get("class_key", ""), gt_cls)
        a_ok = (c.get("adduct", "") == gt_add)
        s_ok = _check_subclass_match(
            c.get("class_key", ""), c.get("subclass_key", ""),
            c.get("subclass_key", ""), gt_sub_norm, gt_cnt
        )
        is_gt = bool(c_ok and s_ok and a_ok)
        c["is_ground_truth"] = is_gt
        if is_gt:
            matches.append(ci)

    rec["target_indices"] = matches
    rec["target_indices_union"] = matches
    return rec, matches


def _worker_clean_chunk(args):
    uids, in_path = args
    env = lmdb.open(in_path, readonly=True, lock=False, readahead=False, meminit=False)
    results = []
    with env.begin() as txn:
        for u in uids:
            raw = txn.get(u.encode())
            if raw is not None:
                cleaned_rec, matches = clean_single_record(raw)
                results.append((u.encode(), pickle.dumps(cleaned_rec, protocol=5), len(matches), len(cleaned_rec.get("candidates", []))))
    env.close()
    return results


def clean_lmdb(in_path: str, out_path: str, key_list_file: str | None = None, num_workers: int = 32, chunk_size: int = 2000):
    os.makedirs(out_path, exist_ok=True)
    t0 = time.time()
    if key_list_file and os.path.exists(key_list_file):
        print(f"Reading keys from key_list file: {key_list_file}...", flush=True)
        with open(key_list_file, "r") as f:
            all_uids = [line.strip() for line in f if line.strip()]
    else:
        print(f"Reading keys from {in_path}...", flush=True)
        with lmdb.open(in_path, readonly=True, lock=False) as env:
            with env.begin() as txn:
                cursor = txn.cursor()
                all_uids = [k.decode() for k in cursor.iternext(keys=True, values=False)]
    
    total = len(all_uids)
    print(f"Total records to clean: {total:,}. Spawning {num_workers} workers...", flush=True)

    chunks = [all_uids[i:i + chunk_size] for i in range(0, total, chunk_size)]
    chunk_args = [(c, in_path) for c in chunks]

    # Target map size: 32 GB
    out_env = lmdb.open(out_path, map_size=64 * 1024 * 1024 * 1024, sync=False)

    total_cleaned = 0
    total_with_gt = 0
    total_all_gt = 0

    with mp.Pool(num_workers) as pool:
        for chunk_res in pool.imap_unordered(_worker_clean_chunk, chunk_args):
            with out_env.begin(write=True) as out_txn:
                for k_bytes, v_bytes, n_matches, n_cands in chunk_res:
                    out_txn.put(k_bytes, v_bytes)
                    total_cleaned += 1
                    if n_matches > 0:
                        total_with_gt += 1
                    if n_matches == n_cands and n_cands > 1:
                        total_all_gt += 1

            if total_cleaned % 50000 == 0 or total_cleaned == total:
                elapsed = time.time() - t0
                rate = total_cleaned / elapsed if elapsed > 0 else 0
                print(f"  Cleaned {total_cleaned:,}/{total:,} ({total_cleaned/total*100:.1f}%) | "
                      f"With GT: {total_with_gt/total_cleaned*100:.1f}% | "
                      f"All-GT: {total_all_gt} ({total_all_gt/total_cleaned*100:.2f}%) | "
                      f"Speed: {rate:.0f} rec/s", flush=True)

    out_env.sync()
    out_env.close()
    elapsed = time.time() - t0
    print(f"Done! Clean LMDB saved to {out_path} in {elapsed:.1f}s.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=str, required=True)
    parser.add_argument("--output", type=str, required=True)
    parser.add_argument("--key_list", type=str, default=None)
    parser.add_argument("--workers", type=int, default=32)
    args = parser.parse_args()
    clean_lmdb(args.input, args.output, key_list_file=args.key_list, num_workers=args.workers)


if __name__ == "__main__":
    main()
