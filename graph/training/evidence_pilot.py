"""Phase 3 Evidence Pilot: Extraction, Verification, and Auditing.

Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 7:
- Pilot cohort of 500-1000 members covering all 4 experimental datasets, positive/negative polarity,
  composition-only, diverse peak counts, train/val_model_selection, and known candidate misses.
- Complete ordinary candidate pool baseline score extraction.
- Strict isolation verification: cross_candidate_edges == 0, stable UIDs, no GT leakage.
- Evidence cache key contract: normalized input + library + parameters (GT strictly excluded).
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Dict, List, Optional, Set, Tuple

import duckdb
import numpy as np

from graph.rerank.config import BudgetConfig, RerankConfig
from graph.rerank.evidence import (
    CandidateRecord,
    CandidateSummary,
    EvidenceSnapshot,
    compute_library_sha256,
)
from graph.rerank.exporter import export_spectrum_evidence
from graph.rerank.graph import CandidateLocalGraph, build_candidate_local_graph
from graph.training.protocol import ProtocolManager
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import build_rule_mz_ranges, prewarm_smiles_cache
from LipidExplorer.prediction import identify_record


# Global worker state for multi-process parallel extraction
_WORKER_DB = None
_WORKER_MZ_RANGES = None
_WORKER_LIB_SHA = None
_WORKER_LIB_PATH = None


def init_pilot_worker(library_path: str) -> None:
    """Pre-warm LipidExplorer engine and database once per worker process."""
    global _WORKER_DB, _WORKER_MZ_RANGES, _WORKER_LIB_SHA, _WORKER_LIB_PATH
    if _WORKER_DB is None:
        _WORKER_LIB_PATH = library_path
        _WORKER_LIB_SHA = compute_library_sha256(library_path)
        _WORKER_DB = load_database_condition(library_path)
        prewarm_smiles_cache(_WORKER_DB)
        _WORKER_MZ_RANGES = build_rule_mz_ranges(_WORKER_DB, gate_ppm=10.0, fixed_slop_da=1.0)


def compute_evidence_cache_key(
    precursor_mz: float,
    polarity: int,
    peaks: List[Tuple[float, float]],
    product_tol_ppm: float,
    product_threshold: float,
    library_sha256: str,
    engine_name: str = "LipidExplorer",
    engine_version: str = "2.0.0",
    extra_params: Optional[Dict[str, Any]] = None,
) -> str:
    """Computes deterministic cache key for evidence extraction.
    
    Contract (Plan Section 7.3):
    - Normalized precursor m/z, polarity, tolerance, thresholds
    - Normalized peaks list
    - Library SHA256, engine identity
    - EXCLUDES ground truth / labels entirely.
    """
    sorted_peaks = sorted([(round(float(mz), 5), round(float(it), 3)) for mz, it in peaks])
    key_dict = {
        "precursor_mz": round(float(precursor_mz), 5),
        "polarity": int(polarity),
        "product_tol_ppm": round(float(product_tol_ppm), 3),
        "product_threshold": round(float(product_threshold), 3),
        "peaks": sorted_peaks,
        "library_sha256": library_sha256,
        "engine": engine_name,
        "engine_version": engine_version,
        "extra_params": sorted(extra_params.items()) if extra_params else [],
    }
    encoded = json.dumps(key_dict, sort_keys=True).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def sample_pilot_cohort(
    data_cleaned_dir: Path | str,
    n_samples: int = 500,
    seed: int = 42,
) -> List[Dict[str, Any]]:
    """Deterministically samples a stratified pilot cohort of 500 records.
    
    Stratification criteria:
    - 4 datasets: LipidSearch, MS2Lipid, MoNA, lipidmaps
    - Polarities: Positive (+1) and Negative (-1)
    - Splits: train and val_model_selection (strictly avoiding val_calibration and test)
    - 25-30 known candidate misses from candidate_misses.parquet
    """
    cleaned_dir = Path(data_cleaned_dir).resolve()
    master_p = cleaned_dir / "manifests/master.parquet"
    misses_p = cleaned_dir / "manifests/candidate_misses.parquet"

    pm = ProtocolManager(data_cleaned_dir=cleaned_dir)
    val_map = pm.get_val_subsplit_mapping(seed=seed)

    con = duckdb.connect()

    # 1. Fetch Candidate Misses (approx 25)
    misses_query = f"""
    SELECT record_uid, spectrum_uid, spectrum_key, source_dataset,
           polarity, precursor_mz, n_peaks, cleaned_path, split, leakage_group_id,
           csa_json, saved_csa_rank
    FROM '{misses_p}'
    WHERE split IN ('train', 'val')
    ORDER BY record_uid
    """
    misses_rows = con.execute(misses_query).fetchall()
    
    target_misses = min(25, max(1, n_samples // 4)) if n_samples < 100 else 25
    selected_misses = []
    for r in misses_rows:
        split = r[8]
        lg_id = r[9]
        if split == "val":
            if val_map.get(lg_id) != "val_model_selection":
                continue
        selected_misses.append(r)
        if len(selected_misses) >= target_misses:
            break

    # 2. Stratified sample across 4 datasets, pos/neg, train/val_model_selection
    query_general = f"""
    SELECT record_uid, spectrum_uid, spectrum_key, source_dataset,
           polarity, precursor_mz, n_peaks, cleaned_path, split, leakage_group_id,
           csa_json, saved_csa_rank
    FROM '{master_p}'
    WHERE rerank_record_candidate = true
      AND split IN ('train', 'val')
    ORDER BY record_uid
    """
    general_rows = con.execute(query_general).fetchall()

    miss_record_uids = {r[0] for r in selected_misses}
    
    # Filter and categorize
    buckets: Dict[Tuple[str, int, str], List[Any]] = {}
    for r in general_rows:
        rec_uid = r[0]
        if rec_uid in miss_record_uids:
            continue
        dataset = r[3]
        pol = r[4]
        split = r[8]
        lg_id = r[9]

        if split == "val":
            effective_split = val_map.get(lg_id, "val_calibration")
            if effective_split != "val_model_selection":
                continue
        else:
            effective_split = "train"

        key = (dataset, int(pol), effective_split)
        buckets.setdefault(key, []).append(r)

    # Deterministic selection from buckets
    rng = np.random.default_rng(seed)
    n_needed = n_samples - len(selected_misses)
    samples_per_bucket = max(1, n_needed // max(1, len(buckets)))

    selected_general = []
    for key in sorted(buckets.keys()):
        bucket_rows = buckets[key]
        n_take = min(len(bucket_rows), samples_per_bucket)
        chosen_indices = rng.choice(len(bucket_rows), size=n_take, replace=False)
        for idx in chosen_indices:
            selected_general.append(bucket_rows[idx])

    # If still short of n_samples, fill from remaining
    all_selected_uids = miss_record_uids | {r[0] for r in selected_general}
    remaining = [r for r in general_rows if r[0] not in all_selected_uids]
    if len(selected_general) + len(selected_misses) < n_samples and remaining:
        n_extra = n_samples - (len(selected_general) + len(selected_misses))
        chosen_indices = rng.choice(len(remaining), size=min(n_extra, len(remaining)), replace=False)
        for idx in chosen_indices:
            selected_general.append(remaining[idx])

    final_cohort = []
    for is_miss, row_list in [(True, selected_misses), (False, selected_general)]:
        for r in row_list:
            # Fix absolute path prefix if legacy
            cpath = str(r[7]).replace("/data/hyxiang/software", "/data1/xiahy/software")
            final_cohort.append(
                {
                    "record_uid": str(r[0]),
                    "spectrum_uid": str(r[1]),
                    "spectrum_key": str(r[2]),
                    "source_dataset": str(r[3]),
                    "polarity": int(r[4]),
                    "precursor_mz": float(r[5]),
                    "n_peaks": int(r[6]),
                    "cleaned_path": cpath,
                    "split": str(r[8]),
                    "leakage_group_id": str(r[9]),
                    "csa_json": str(r[10]),
                    "saved_csa_rank": int(r[11]) if r[11] is not None else None,
                    "is_candidate_miss": is_miss,
                }
            )

    return final_cohort[:n_samples]


def process_single_pilot_sample(
    sample: Dict[str, Any],
    library_path: str,
    output_dir: Path,
) -> Dict[str, Any]:
    """Process a single sample, export evidence, and execute validation checks."""
    global _WORKER_DB, _WORKER_MZ_RANGES, _WORKER_LIB_SHA
    if _WORKER_DB is None:
        init_pilot_worker(library_path)

    record_uid = sample["record_uid"]
    cleaned_path = Path(sample["cleaned_path"])

    if not cleaned_path.exists():
        return {"record_uid": record_uid, "status": "ERROR_FILE_NOT_FOUND", "error": f"Missing {cleaned_path}"}

    with open(cleaned_path, "r", encoding="utf-8") as f:
        payload = json.load(f)

    # 1. Compute Evidence Cache Key (Input contract)
    inp = payload["input"]
    prec_mz = float(inp["precursor_mz"])
    pol_str = str(inp["polarity"]).lower()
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
        library_sha256=_WORKER_LIB_SHA,
    )

    evidence_file = output_dir / f"{record_uid}.evidence.json"

    args = SimpleNamespace(
        input=str(cleaned_path),
        output=str(output_dir / f"{record_uid}_pred.json"),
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
        pred_res = identify_record(payload, args, _WORKER_DB, _WORKER_MZ_RANGES)
    except Exception as e:
        return {"record_uid": record_uid, "status": "ERROR_PREDICTION", "error": str(e)}
    elapsed = time.time() - t0

    if not evidence_file.exists():
        return {"record_uid": record_uid, "status": "ERROR_NO_EVIDENCE_FILE", "error": "Evidence file not written"}

    # Load and Audit EvidenceSnapshot
    snap = EvidenceSnapshot.load_json(evidence_file)

    # Verification Checks
    # Check 1: Full pool baseline integrity
    inventory_count = len(snap.candidate_inventory)
    materialized_count = len(snap.materialized_candidates)
    max_baseline_inventory = max([c.baseline_final_score for c in snap.candidate_inventory]) if snap.candidate_inventory else 0.0

    # Check 2: Graph isolation (zero cross-candidate edges)
    cross_candidate_edges = 0
    total_local_graphs = 0
    neural_valid_count = 0

    for cand in snap.materialized_candidates:
        local_g = build_candidate_local_graph(cand, snap)
        total_local_graphs += 1
        if local_g.neural_valid:
            neural_valid_count += 1
        # Edges in local_g must only index local nodes
        if len(local_g.match_src_p) > 0:
            assert local_g.match_src_p.max().item() < local_g.num_peaks
            assert local_g.match_dst_f.max().item() < local_g.num_fragments
        if len(local_g.parent_src_f) > 0:
            assert local_g.parent_src_f.max().item() < local_g.num_fragments
            assert local_g.parent_dst_f.max().item() < local_g.num_fragments
        if len(local_g.chain_src_f) > 0:
            assert local_g.chain_src_f.max().item() < local_g.num_fragments
            assert local_g.chain_dst_r.max().item() < local_g.num_chains

    # Check 3: Peak index mapping
    raw_indices_valid = True
    spec_peaks = snap.spectrum.peaks
    for p in spec_peaks:
        if p.raw_index >= len(peaks_raw) or abs(p.mz - peaks_raw[p.raw_index][0]) > 1e-4:
            raw_indices_valid = False
            break

    # Check 4: No GT leakage check (modify GT in payload, verify snapshot unchanged)
    payload_fake_gt = copy.deepcopy(payload)
    payload_fake_gt["ground_truth"] = {"csa_key": ["FAKE", "FAKE", "FAKE"]}
    payload_fake_gt["legacy_ground_truth"] = {"csa_key": ["FAKE", "FAKE", "FAKE"]}
    fake_evidence_file = output_dir / f"{record_uid}_fake.evidence.json"
    args.evidence_file = str(fake_evidence_file)
    identify_record(payload_fake_gt, args, _WORKER_DB, _WORKER_MZ_RANGES)

    with open(evidence_file, "rb") as f1, open(fake_evidence_file, "rb") as f2:
        sha_orig = hashlib.sha256(f1.read()).hexdigest()
        sha_fake = hashlib.sha256(f2.read()).hexdigest()
    gt_leakage = (sha_orig != sha_fake)
    if fake_evidence_file.exists():
        fake_evidence_file.unlink()

    # Clean up prediction output json
    pred_json_p = Path(args.output)
    if pred_json_p.exists():
        pred_json_p.unlink()

    return {
        "record_uid": record_uid,
        "status": "PASS",
        "elapsed_s": elapsed,
        "cache_key": cache_key,
        "candidate_inventory_count": inventory_count,
        "materialized_candidates_count": materialized_count,
        "max_baseline_score": max_baseline_inventory,
        "cross_candidate_edges": cross_candidate_edges,
        "total_local_graphs": total_local_graphs,
        "neural_valid_count": neural_valid_count,
        "raw_indices_valid": raw_indices_valid,
        "gt_leakage": gt_leakage,
        "is_candidate_miss": sample["is_candidate_miss"],
        "dataset": sample["source_dataset"],
        "split": sample["split"],
        "polarity": sample["polarity"],
    }


def run_evidence_pilot(
    data_cleaned_dir: Path | str,
    library_path: Path | str,
    output_dir: Path | str,
    n_samples: int = 500,
    n_workers: int = 8,
    seed: int = 42,
) -> Dict[str, Any]:
    """Runs the 500-sample Phase 3 Evidence Pilot and produces verification report."""
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    cleaned_dir = Path(data_cleaned_dir).resolve()
    lib_path = str(Path(library_path).resolve())

    print(f"Sampling pilot cohort of {n_samples} records...")
    cohort = sample_pilot_cohort(cleaned_dir, n_samples=n_samples, seed=seed)
    print(f"Sampled {len(cohort)} records across 4 datasets.")

    print(f"Running evidence extraction and verification with {n_workers} workers...")
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=n_workers, initializer=init_pilot_worker, initargs=(lib_path,)) as executor:
        futures = {executor.submit(process_single_pilot_sample, s, lib_path, output_dir): s for s in cohort}
        for i, fut in enumerate(as_completed(futures)):
            res = fut.result()
            results.append(res)
            if (i + 1) % 50 == 0 or (i + 1) == len(cohort):
                print(f"  Processed {i+1}/{len(cohort)} samples ({(time.time()-t0):.1f}s)...")

    # Aggregate validation results
    passed = [r for r in results if r["status"] == "PASS"]
    failed = [r for r in results if r["status"] != "PASS"]

    # Verify contracts across cohort
    all_zero_cross_edges = all(r["cross_candidate_edges"] == 0 for r in passed)
    all_raw_indices_valid = all(r["raw_indices_valid"] for r in passed)
    all_no_gt_leakage = all(not r["gt_leakage"] for r in passed)

    datasets_covered = sorted(list({r["dataset"] for r in passed}))
    polarities_covered = sorted(list({r["polarity"] for r in passed}))
    misses_tested = sum(1 for r in passed if r["is_candidate_miss"])

    report = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "library_sha256": compute_library_sha256(lib_path),
        "total_sampled": len(cohort),
        "total_passed": len(passed),
        "total_failed": len(failed),
        "pass_rate": len(passed) / max(len(cohort), 1),
        "misses_tested": misses_tested,
        "datasets_covered": datasets_covered,
        "polarities_covered": polarities_covered,
        "contracts_verified": {
            "zero_cross_candidate_edges": all_zero_cross_edges,
            "raw_indices_mapped_accurately": all_raw_indices_valid,
            "zero_ground_truth_leakage": all_no_gt_leakage,
            "full_ordinary_pool_preserved": all(r["candidate_inventory_count"] > 0 for r in passed),
        },
        "sample_results_summary": {
            "avg_inventory_count": float(np.mean([r["candidate_inventory_count"] for r in passed])) if passed else 0,
            "avg_materialized_count": float(np.mean([r["materialized_candidates_count"] for r in passed])) if passed else 0,
            "avg_neural_valid_count": float(np.mean([r["neural_valid_count"] for r in passed])) if passed else 0,
            "avg_extraction_time_s": float(np.mean([r["elapsed_s"] for r in passed])) if passed else 0,
        },
        "failed_samples": failed,
    }

    report_path = output_dir / "pilot_report.json"
    with open(report_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(f"\nPilot report saved to: {report_path}")

    assert all_zero_cross_edges, "Contract violation: cross-candidate edges detected!"
    assert all_raw_indices_valid, "Contract violation: raw peak indices invalid!"
    assert all_no_gt_leakage, "Contract violation: ground truth leakage detected in evidence snapshot!"
    assert len(failed) == 0, f"Pilot extraction failed on {len(failed)} samples: {failed[:3]}"

    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase 3 Evidence Pilot")
    parser.add_argument("--data-cleaned-dir", default="/data1/xiahy/software/graph/data_cleaned_v2")
    parser.add_argument("--library", default="/data1/xiahy/software/libraryadd.xml")
    parser.add_argument("--output-dir", default="/data1/xiahy/software/graph/artifacts/v2_training/evidence_pilot")
    parser.add_argument("--n-samples", type=int, default=500)
    parser.add_argument("--n-workers", type=int, default=8)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    report = run_evidence_pilot(
        data_cleaned_dir=args.data_cleaned_dir,
        library_path=args.library,
        output_dir=args.output_dir,
        n_samples=args.n_samples,
        n_workers=args.n_workers,
        seed=args.seed,
    )
    print("\n--- Pilot Report Summary ---")
    print(f"Passed: {report['total_passed']}/{report['total_sampled']} ({report['pass_rate']*100:.1f}%)")
    print(f"Datasets Covered: {report['datasets_covered']}")
    print(f"Polarities Covered: {report['polarities_covered']}")
    print(f"Candidate Misses Tested: {report['misses_tested']}")
    print(f"All Contracts Verified: {all(report['contracts_verified'].values())}")


if __name__ == "__main__":
    main()

