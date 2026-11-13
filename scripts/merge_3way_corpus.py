#!/usr/bin/env python3
"""merge_3way_corpus.py
Merge fast lane and slow lane 3-way corpora into a unified, leak-free master dataset.
- lmdb_all: 3,691,462 entries (Fast: 2,826,649 + Slow: 864,813)
- lmdb_pre: 3,395,080 entries (Fast: 2,618,404 + Slow: 776,676)
- lmdb_post: 3,400,257 entries (Fast: 2,623,581 + Slow: 776,676)
Also generates splits_3way.json and individual splits_set{1,2,3}.json for seamless training.
"""
import json
import os
import shutil
import time
from pathlib import Path
import lmdb

FAST_DIR = Path("/data1/xiahy/software/graph/corpus_3way_fast")
SLOW_DIR = Path("/data1/xiahy/software/graph/corpus_3way_slow")
OUT_DIR = Path("/data1/xiahy/software/graph/corpus_3way_merged")

SETS = [
    ("lmdb_all", 3691462),
    ("lmdb_pre", 3395080),
    ("lmdb_post", 3400257),
]

def merge_lmdb(set_name: str, expected_count: int):
    fast_path = FAST_DIR / set_name
    slow_path = SLOW_DIR / set_name
    out_path = OUT_DIR / set_name
    
    if out_path.exists():
        # Check if already completed
        try:
            test_env = lmdb.open(str(out_path), readonly=True, lock=False)
            with test_env.begin() as txn:
                cnt = txn.stat()["entries"]
            test_env.close()
            if cnt == expected_count:
                print(f"[{set_name}] Already merged ({cnt:,} entries). Skipping.")
                return
            else:
                print(f"[{set_name}] Existing LMDB has {cnt:,} != expected {expected_count:,}. Re-merging...")
                shutil.rmtree(out_path)
        except Exception as e:
            print(f"[{set_name}] Error inspecting existing LMDB: {e}. Re-merging...")
            shutil.rmtree(out_path)

    out_path.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    
    dst_env = lmdb.open(str(out_path), map_size=32 * 1024 * 1024 * 1024, sync=False, metasync=False)
    
    total_written = 0
    batch = []
    BATCH_SIZE = 50000

    def flush_batch(b):
        nonlocal total_written
        with dst_env.begin(write=True) as dst_txn:
            for k, v in b:
                dst_txn.put(k, v)
        total_written += len(b)

    for src_path in [fast_path, slow_path]:
        print(f"[{set_name}] Reading from {src_path.name}...")
        src_env = lmdb.open(str(src_path), readonly=True, lock=False, readahead=False, meminit=False)
        with src_env.begin() as src_txn:
            cursor = src_txn.cursor()
            for k, v in cursor:
                batch.append((k, v))
                if len(batch) >= BATCH_SIZE:
                    flush_batch(batch)
                    batch = []
                    print(f"[{set_name}] Written {total_written:,} entries...", flush=True)
        src_env.close()

    if batch:
        flush_batch(batch)
        batch = []

    dst_env.sync()
    dst_env.close()
    
    # Verification
    verify_env = lmdb.open(str(out_path), readonly=True, lock=False)
    with verify_env.begin() as txn:
        final_cnt = txn.stat()["entries"]
    verify_env.close()
    
    elapsed = time.time() - t0
    print(f"[{set_name}] Merged {final_cnt:,} entries in {elapsed:.1f}s ({final_cnt/elapsed:.1f} entries/s). Expected: {expected_count:,}")
    assert final_cnt == expected_count, f"Entry count mismatch: {final_cnt} vs {expected_count}"


def merge_splits():
    print("Merging splits...")
    with open(FAST_DIR / "splits_3way.json") as f:
        fast_splits = json.load(f)
    with open(SLOW_DIR / "splits_3way.json") as f:
        slow_splits = json.load(f)

    merged_splits = {}
    for k in fast_splits:
        f_list = fast_splits[k]
        s_list = slow_splits[k]
        # Verify no overlap
        assert len(set(f_list).intersection(set(s_list))) == 0, f"Overlap detected in {k}!"
        merged_splits[k] = f_list + s_list
        print(f"  {k}: Fast={len(f_list):,} + Slow={len(s_list):,} -> Merged={len(merged_splits[k]):,}")

    with open(OUT_DIR / "splits_3way.json", "w") as f:
        json.dump(merged_splits, f)
    print(f"Wrote master splits to {OUT_DIR / 'splits_3way.json'}")

    # Also generate individual splits for train_mona_rerank_large.py
    split_configs = [
        ("splits_set1.json", merged_splits["set1_all_train"], merged_splits["set1_all_val"]),
        ("splits_set2.json", merged_splits["set2_pre_train"], merged_splits["set2_pre_val"]),
        ("splits_set3.json", merged_splits["set3_post_train"], merged_splits["set3_post_val"]),
    ]
    for filename, train_keys, val_keys in split_configs:
        data = {
            "train_theory_keys": train_keys,
            "val_theory_keys": val_keys,
        }
        target = OUT_DIR / filename
        with open(target, "w") as f:
            json.dump(data, f)
        print(f"Wrote {filename} (Train={len(train_keys):,}, Val={len(val_keys):,}) -> {target}")

    summary = {
        "total_theoretical_spectra": 3691462,
        "set1_all": {
            "total": len(merged_splits["set1_all_train"]) + len(merged_splits["set1_all_val"]),
            "train": len(merged_splits["set1_all_train"]),
            "val": len(merged_splits["set1_all_val"]),
            "lmdb": str(OUT_DIR / "lmdb_all"),
            "splits": str(OUT_DIR / "splits_set1.json"),
        },
        "set2_pre_recalled": {
            "total": len(merged_splits["set2_pre_train"]) + len(merged_splits["set2_pre_val"]),
            "train": len(merged_splits["set2_pre_train"]),
            "val": len(merged_splits["set2_pre_val"]),
            "lmdb": str(OUT_DIR / "lmdb_pre"),
            "splits": str(OUT_DIR / "splits_set2.json"),
        },
        "set3_post_recalled": {
            "total": len(merged_splits["set3_post_train"]) + len(merged_splits["set3_post_val"]),
            "train": len(merged_splits["set3_post_train"]),
            "val": len(merged_splits["set3_post_val"]),
            "lmdb": str(OUT_DIR / "lmdb_post"),
            "splits": str(OUT_DIR / "splits_set3.json"),
        },
    }
    with open(OUT_DIR / "corpus_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote corpus summary to {OUT_DIR / 'corpus_summary.json'}")


if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    merge_splits()
    for set_name, count in SETS:
        merge_lmdb(set_name, count)
    print("\n=== ALL 3 SETS FULLY MERGED & VERIFIED ===")
