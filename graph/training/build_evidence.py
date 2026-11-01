"""Phase 3: Resumable Full Evidence Generation and Verification Suite.

Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 7 & Section 13:
- Contract: record_uid -> engine_input_key -> evidence_uid
- Resumable: skips already extracted and validated evidence snapshots
- Zero leakage: no ground truth enters the evidence generation or cache key
- Preserves full candidate inventory and raw peak mappings
- Generates evidence_index manifest for fast downstream dataset loading
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Dict, List, Optional, Set, Tuple

import duckdb
import numpy as np

from graph.rerank.evidence import (
    CandidateRecord,
    CandidateSummary,
    EvidenceSnapshot,
    compute_library_sha256,
)
from graph.rerank.graph import build_candidate_local_graph
from graph.training.evidence_pilot import (
    compute_evidence_cache_key,
    init_pilot_worker,
)
from graph.training.protocol import ProtocolManager


def process_single_evidence_task(
    sample_info: Dict[str, Any],
    library_path: str,
    output_dir: Path,
    overwrite: bool = False,
) -> Dict[str, Any]:
    """Extract and validate evidence snapshot for a single record."""
    from LipidExplorer.prediction import identify_record
    import graph.training.evidence_pilot as ep

    record_uid = sample_info["record_uid"]
    cleaned_path = Path(sample_info["cleaned_path"])
    evidence_file = output_dir / f"{record_uid}.evidence.json"

    # Resumption check
    if not overwrite and evidence_file.exists():
        try:
            from graph.rerank.provenance import validate_evidence_contract, engine_fingerprint, file_sha256
            snapshot = EvidenceSnapshot.load_json(evidence_file)
            validate_evidence_contract(snapshot, file_sha256(library_path), engine_fingerprint())
            if snapshot.spectrum.metadata.get("source_record_sha256") != file_sha256(cleaned_path):
                raise ValueError("Cached source fingerprint mismatch")
            else:
                return {
                    "record_uid": record_uid,
                    "status": "PASS_CACHED",
                    "elapsed_s": 0.0,
                    "evidence_path": str(evidence_file),
                    "split": sample_info.get("split"),
                }
        except Exception as exc:
            return {"record_uid": record_uid, "status": "ERROR_STALE_CACHE",
                    "error": f"{exc}; use a new evidence directory"}

    if not cleaned_path.exists():
        return {
            "record_uid": record_uid,
            "status": "ERROR_MISSING_CLEANED_FILE",
            "error": f"Missing {cleaned_path}",
        }

    try:
        with open(cleaned_path, "r", encoding="utf-8") as f:
            payload = json.load(f)
    except Exception as e:
        return {"record_uid": record_uid, "status": "ERROR_JSON_CORRUPT", "error": str(e)}

    # Ensure worker engine is initialized
    if ep._WORKER_DB is None:
        init_pilot_worker(library_path)

    inp = payload["input"]
    prec_mz = float(inp["precursor_mz"])
    pol_str = str(inp.get("polarity", "+")).lower()
    pol_int = 1 if pol_str in ("+", "pos", "positive") else (-1 if pol_str in ("-", "neg", "negative") else 0)
    peaks_raw = [(float(p[0]), float(p[1])) for p in inp.get("peaks", [])]
    params = inp.get("parameters", {})
    prod_tol = float(params.get("product_tol_ppm", 10.0))
    prod_thresh = float(params.get("product_threshold", 0.0))

    cache_key = compute_evidence_cache_key(
        precursor_mz=prec_mz,
        polarity=pol_int,
        peaks=peaks_raw,
        product_tol_ppm=prod_tol,
        product_threshold=prod_thresh,
        library_sha256=ep._WORKER_LIB_SHA,
    )

    pred_json = output_dir / f"{record_uid}_temp_pred.json"
    args = SimpleNamespace(
        input=str(cleaned_path),
        output=str(pred_json),
        format="json",
        n_workers=1,
        library=library_path,
        predict_library=library_path,
        chain_mode="auto",
        include_labeled=True,
        precursor_wide_tol_ppm=10.0,
        polarity=None,
        ignore_input_polarity=False,
        debug=False,
        class_key=None,
        max_per_class=30,
        max_per_class_subclass_adduct=2,
        evidence_file=str(evidence_file),
        evidence_dir=None,
    )

    t0 = time.time()
    try:
        identify_record(payload, args, ep._WORKER_DB, ep._WORKER_MZ_RANGES)
    except Exception as e:
        if pred_json.exists():
            pred_json.unlink()
        return {"record_uid": record_uid, "status": "ERROR_IDENTIFY_RECORD", "error": str(e)}

    elapsed = time.time() - t0

    # Cleanup temp pred json
    if pred_json.exists():
        pred_json.unlink()

    if not evidence_file.exists() or evidence_file.stat().st_size < 100:
        return {
            "record_uid": record_uid,
            "status": "ERROR_EVIDENCE_NOT_WRITTEN",
            "error": "Evidence snapshot file not generated or empty",
        }

    from graph.rerank.provenance import file_sha256
    snapshot = EvidenceSnapshot.load_json(evidence_file)
    snapshot.spectrum.metadata["source_record_sha256"] = file_sha256(cleaned_path)
    snapshot.save_json(evidence_file)

    return {
        "record_uid": record_uid,
        "status": "PASS",
        "elapsed_s": elapsed,
        "evidence_path": str(evidence_file),
        "cache_key": cache_key,
        "split": sample_info.get("split"),
    }


def build_evidence_dataset(
    data_cleaned_dir: Path | str = "/data1/xiahy/software/graph/data_cleaned_v2",
    library_path: Path | str = "/data1/xiahy/software/libraryadd.xml",
    output_dir: Path | str = "/data1/xiahy/software/graph/artifacts/v2_training/evidence",
    split_filter: Optional[str] = None,  # e.g. 'train', 'val_model_selection', None for all
    max_samples: Optional[int] = None,
    n_workers: int = 16,
    seed: int = 42,
) -> Dict[str, Any]:
    """Execute evidence building across candidate records."""
    out_dir = Path(output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cleaned_dir = Path(data_cleaned_dir).resolve()
    lib_path = str(Path(library_path).resolve())

    pm = ProtocolManager(data_cleaned_dir=cleaned_dir)
    val_map = pm.get_val_subsplit_mapping(seed=seed)

    con = duckdb.connect()
    manifest_p = cleaned_dir / "manifests/rerank_candidates.parquet"

    query = f"""
    SELECT record_uid, spectrum_uid, spectrum_key, source_dataset,
           polarity, precursor_mz, n_peaks, cleaned_path, split, leakage_group_id
    FROM '{manifest_p}'
    ORDER BY record_uid
    """
    rows = con.execute(query).fetchall()

    tasks = []
    for r in rows:
        rec_split = r[8]
        lg_id = r[9]
        if rec_split == "val":
            effective_split = val_map.get(lg_id, "val_model_selection")
        else:
            effective_split = rec_split

        if split_filter is not None and effective_split != split_filter:
            continue

        cpath = str(r[7]).replace("/data/hyxiang/software", "/data1/xiahy/software")
        tasks.append(
            {
                "record_uid": str(r[0]),
                "spectrum_uid": str(r[1]),
                "spectrum_key": str(r[2]),
                "source_dataset": str(r[3]),
                "polarity": int(r[4]),
                "precursor_mz": float(r[5]),
                "n_peaks": int(r[6]),
                "cleaned_path": cpath,
                "split": effective_split,
            }
        )

    if max_samples:
        tasks = tasks[:max_samples]

    print(f"[Phase 3] Total tasks to process: {len(tasks)} (Split filter: {split_filter})")
    print(f"[Phase 3] Using {n_workers} CPU worker processes...")

    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=n_workers, initializer=init_pilot_worker, initargs=(lib_path,)) as executor:
        futures = {executor.submit(process_single_evidence_task, t, lib_path, out_dir): t for t in tasks}
        for i, fut in enumerate(as_completed(futures)):
            res = fut.result()
            results.append(res)
            if (i + 1) % 50 == 0 or (i + 1) == len(tasks):
                elapsed = time.time() - t0
                rate = (i + 1) / max(elapsed, 1e-5)
                print(f"  [{i+1}/{len(tasks)}] Processed in {elapsed:.1f}s ({rate:.1f} rec/s)...")

    passed = [r for r in results if r["status"] in ("PASS", "PASS_CACHED")]
    failed = [r for r in results if r["status"] not in ("PASS", "PASS_CACHED")]

    print(f"\n[Phase 3] Extraction finished: {len(passed)} passed, {len(failed)} failed in {time.time()-t0:.1f}s")

    # Generate evidence index
    index_file = out_dir / "evidence_index.json"
    index_records = {r["record_uid"]: r for r in passed}
    with open(index_file, "w", encoding="utf-8") as f:
        json.dump(index_records, f, indent=2)

    return {
        "total_tasks": len(tasks),
        "total_passed": len(passed),
        "total_failed": len(failed),
        "index_file": str(index_file),
    }


def main():
    parser = argparse.ArgumentParser(description="Phase 3 Evidence Generation Suite")
    parser.add_argument("--data-cleaned-dir", type=str, default="/data1/xiahy/software/graph/data_cleaned_v2")
    parser.add_argument("--library", type=str, default="/data1/xiahy/software/libraryadd.xml")
    parser.add_argument("--output-dir", type=str, default="/data1/xiahy/software/graph/artifacts/v2_training/evidence")
    parser.add_argument("--split", type=str, default=None, help="Filter by split (train, val_model_selection)")
    parser.add_argument("--max-samples", type=int, default=None, help="Max samples to extract")
    parser.add_argument("--workers", type=int, default=16, help="Number of worker processes")
    args = parser.parse_args()

    build_evidence_dataset(
        data_cleaned_dir=args.data_cleaned_dir,
        library_path=args.library,
        output_dir=args.output_dir,
        split_filter=args.split,
        max_samples=args.max_samples,
        n_workers=args.workers,
    )


if __name__ == "__main__":
    main()
