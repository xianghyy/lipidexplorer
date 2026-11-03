"""Build high-performance LMDB cache for EvidenceSnapshots.

Converts loose .evidence.json files into a single LMDB database,
reducing disk space from ~120 GB to ~3 GB and eliminating random file I/O
and JSON parsing bottlenecks in PyTorch training.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import multiprocessing as mp
import os
import pickle
import time
from pathlib import Path
from typing import List, Tuple

import lmdb
from graph.rerank.evidence import EvidenceSnapshot


def _process_file_chunk(file_paths: List[str]) -> List[Tuple[str, bytes]]:
    """Worker function to read, parse, and pickle a batch of evidence files."""
    results = []
    for fp in file_paths:
        try:
            with open(fp, "rb") as f:
                raw = f.read()
            raw_sha256 = hashlib.sha256(raw).hexdigest()
            data = json.loads(raw)
            snapshot = EvidenceSnapshot.from_dict(data)
            uid = os.path.basename(fp).removesuffix(".evidence.json")
            payload = pickle.dumps((snapshot, raw_sha256), protocol=pickle.HIGHEST_PROTOCOL)
            results.append((uid, payload))
        except Exception as e:
            print(f"[ERROR] Failed to process {fp}: {e}")
    return results


def chunk_list(lst: List[str], chunk_size: int):
    for i in range(0, len(lst), chunk_size):
        yield lst[i : i + chunk_size]


def build_evidence_lmdb(
    evidence_dir: str | Path,
    output_lmdb: str | Path,
    num_workers: int = 16,
    batch_size: int = 2000,
    chunk_size: int = 250,
    map_size_gb: int = 100,
) -> None:
    evidence_dir = Path(evidence_dir).resolve()
    output_lmdb = Path(output_lmdb).resolve()

    print(f"[build_evidence_lmdb] Scanning evidence directory: {evidence_dir}")
    t0 = time.time()
    file_paths = []
    with os.scandir(evidence_dir) as it:
        for entry in it:
            if entry.name.endswith(".evidence.json") and entry.is_file():
                file_paths.append(entry.path)
    file_paths.sort()
    total_files = len(file_paths)
    print(f"[build_evidence_lmdb] Found {total_files} evidence files in {time.time() - t0:.2f}s")

    if total_files == 0:
        print("[build_evidence_lmdb] No evidence files found. Exiting.")
        return

    output_lmdb.parent.mkdir(parents=True, exist_ok=True)
    map_size = int(map_size_gb * (1024**3))
    print(f"[build_evidence_lmdb] Opening LMDB at {output_lmdb} with map_size={map_size_gb}GB")
    env = lmdb.open(str(output_lmdb), map_size=map_size, subdir=True, max_dbs=1)

    chunks = list(chunk_list(file_paths, chunk_size))
    print(f"[build_evidence_lmdb] Distributing {len(chunks)} chunks across {num_workers} workers...")

    written_count = 0
    total_bytes = 0
    t_start = time.time()

    txn = env.begin(write=True)
    uncommitted = 0

    with mp.Pool(processes=num_workers) as pool:
        for chunk_results in pool.imap_unordered(_process_file_chunk, chunks):
            for uid, payload in chunk_results:
                txn.put(uid.encode("utf-8"), payload)
                uncommitted += 1
                written_count += 1
                total_bytes += len(payload)

                if uncommitted >= batch_size:
                    txn.commit()
                    txn = env.begin(write=True)
                    uncommitted = 0
                    elapsed = time.time() - t_start
                    rate = written_count / max(elapsed, 0.001)
                    percent = (written_count / total_files) * 100
                    print(
                        f"  [Progress] {written_count}/{total_files} ({percent:.1f}%) "
                        f"| {rate:.1f} items/s | Data written: {total_bytes / (1024*1024):.1f} MB | Elapsed: {elapsed:.1f}s",
                        flush=True,
                    )

    if uncommitted > 0:
        txn.commit()

    # Write metadata record
    with env.begin(write=True) as meta_txn:
        meta_info = {
            "created_at": time.time(),
            "total_records": written_count,
            "format_version": "1.0",
            "source_dir": str(evidence_dir),
        }
        meta_txn.put(b"__meta__", pickle.dumps(meta_info, protocol=pickle.HIGHEST_PROTOCOL))

    env.sync()
    env.close()

    total_time = time.time() - t_start
    print(f"[build_evidence_lmdb] Completed in {total_time:.1f}s!")
    print(f"  Total records: {written_count}")
    print(f"  Total data size: {total_bytes / (1024**3):.2f} GB")
    print(f"  Average speed: {written_count / max(total_time, 0.001):.1f} items/s")

    # Quick verification
    print("[build_evidence_lmdb] Running verification on 10 samples...")
    verify_env = lmdb.open(str(output_lmdb), readonly=True, lock=False)
    with verify_env.begin() as r_txn:
        for p in file_paths[:10]:
            uid = os.path.basename(p).removesuffix(".evidence.json")
            val = r_txn.get(uid.encode("utf-8"))
            assert val is not None, f"Missing key {uid}"
            snap, sha = pickle.loads(val)
            assert isinstance(snap, EvidenceSnapshot), f"Invalid type for {uid}"
            assert len(sha) == 64, f"Invalid sha256 for {uid}"
    verify_env.close()
    print("[build_evidence_lmdb] Verification successful! LMDB cache is ready.")


def main():
    parser = argparse.ArgumentParser(description="Build LMDB cache for EvidenceSnapshots")
    parser.add_argument(
        "--evidence-dir",
        type=str,
        default="/data1/xiahy/software/graph/artifacts/v2_training/evidence",
        help="Directory containing .evidence.json files",
    )
    parser.add_argument(
        "--output-lmdb",
        type=str,
        default="/data1/xiahy/software/graph/artifacts/v2_training/evidence.lmdb",
        help="Destination path for .lmdb folder",
    )
    parser.add_argument("--num-workers", type=int, default=16, help="Number of worker processes")
    parser.add_argument("--batch-size", type=int, default=2000, help="Transaction commit batch size")
    parser.add_argument("--chunk-size", type=int, default=250, help="File chunk size per task")
    parser.add_argument("--map-size-gb", type=int, default=100, help="LMDB map size in GB")

    args = parser.parse_args()
    build_evidence_lmdb(
        evidence_dir=args.evidence_dir,
        output_lmdb=args.output_lmdb,
        num_workers=args.num_workers,
        batch_size=args.batch_size,
        chunk_size=args.chunk_size,
        map_size_gb=args.map_size_gb,
    )


if __name__ == "__main__":
    main()

