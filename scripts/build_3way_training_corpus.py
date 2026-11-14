#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_3way_training_corpus.py

High-performance 3-way training corpus builder for 3.69M theoretical library:
1. Set 1 (Unfiltered All): All theoretical spectra regardless of candidate hits.
2. Set 2 (Pre-Recalled): Filtered to spectra where Ground Truth is in Pre-Arbitration Top-50 (pre_hit_50 == True).
3. Set 3 (Post-Recalled): Filtered to spectra where Ground Truth is in Post-Arbitration Top-50 (post_hit_50 == True).

Outputs:
- LMDBs: lmdb_all/, lmdb_pre/, lmdb_post/
- Index & Splits: splits_3way.json and index_manifest.parquet
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import argparse
import glob
import hashlib
import json
import os
import pickle
import re
import sys
import time
from pathlib import Path
from multiprocessing import Pool

for p in [
    "/data/hyxiang/software/dataprosess",
    "/data/hyxiang/software/dataprosess/LipidExplorer",
    "/data/hyxiang/software/graph",
    "/data/hyxiang/software/graph/rerank",
    "/data1/xiahy/software",
    "/data1/xiahy/software/LipidExplorer",
    "/data1/xiahy/software/graph",
    "/data1/xiahy/software/graph/rerank",
]:
    if os.path.exists(p) and p not in sys.path:
        sys.path.insert(0, p)

import lmdb
import LipidExplorer.loader as loader
import LipidExplorer.precursor_candidate as precursor_candidate
import LipidExplorer.prediction as prediction
import LipidExplorer.universal_arbitrator as ua
from LipidExplorer.physical_evidence_core import parse_chain_string
from LipidExplorer.cli import build_parser

if os.path.exists("/data/hyxiang/software/dataprosess/libraryadd.xml"):
    LIB_PATH = "/data/hyxiang/software/dataprosess/libraryadd.xml"
elif os.path.exists("/data1/xiahy/software/libraryadd.xml"):
    LIB_PATH = "/data1/xiahy/software/libraryadd.xml"
else:
    LIB_PATH = str(Path(__file__).parent / "libraryadd.xml")

GLOBAL_DB = None
GLOBAL_MZ_RANGES = None
GLOBAL_ARGS = None

CLASS_ALIASES = {
    "OxTG": "TG", "TG": "OxTG",
    "AHexCer": "HexCer", "HexCer": "AHexCer",
    "ASHexCer": "SHexCer", "SHexCer": "ASHexCer", "Sulfatides": "ASHexCer",
    "ASM": "SM", "SM": "ASM",
    "EtherOxPC": "OxPC", "OxPC": "EtherOxPC",
    "EtherOxPE": "OxPE", "OxPE": "EtherOxPE",
    "alpha-Tocopherol": "Tocopherol", "gamma-Tocopherol": "Tocopherol", "delta-Tocopherol": "Tocopherol",
    "Tocopherol": "alpha-Tocopherol"
}

def normalize_name(name: str) -> str:
    if not name: return ""
    name = re.sub(r'\[.*?\][+-]?', '', str(name))
    name = name.replace("(", " ").replace(")", " ").replace("/", "_")
    name = re.sub(r'\s+', ' ', name).strip().lower()
    return name

def parse_lipid_parts(name: str):
    norm = normalize_name(name)
    parts = norm.split()
    if not parts: return "", ()
    cls = parts[0]
    rest = parts[1] if len(parts) > 1 else ""
    chains = tuple(rest.split("_"))
    return cls, chains

def get_sum_comp(name: str) -> str:
    cls, chains = parse_lipid_parts(name)
    if not chains or not chains[0]: return normalize_name(name)
    total_c, total_u = 0, 0
    prefix = ""
    for ch in chains:
        p, c, db = parse_chain_string(ch)
        if c > 0:
            total_c += c
            total_u += db
            if p and not prefix: prefix = p
        else:
            return f"{cls} {'_'.join(chains)}"
    return f"{cls} {prefix}{total_c}:{total_u}"

def is_candidate_match(cand_name: str, gt_name: str, spec_type: str = "molecular_species", gt_chains = None) -> bool:
    if not cand_name or not gt_name: return False
    cls_c, ch_c = parse_lipid_parts(cand_name)
    cls_g, ch_g = parse_lipid_parts(gt_name)
    
    if cls_c != cls_g:
        if CLASS_ALIASES.get(cls_c) != cls_g and CLASS_ALIASES.get(cls_g) != cls_c:
            if not ((cls_c == "PC" and cls_g == "LPC") or (cls_c == "PE" and cls_g == "LPE") or (cls_g == "L" + cls_c) or (cls_c == "L" + cls_g)):
                return False
                
    if spec_type == "sum_composition":
        return get_sum_comp(cand_name) == get_sum_comp(gt_name)
        
    if sorted(ch_c) == sorted(ch_g):
        return True
        
    if get_sum_comp(cand_name) == get_sum_comp(gt_name):
        return True
        
    if spec_type in ("partial_chain", "isomer_ambiguity"):
        if gt_chains and any(c in gt_chains for c in ch_c):
            return True
            
    return False

def init_worker():
    global GLOBAL_DB, GLOBAL_MZ_RANGES, GLOBAL_ARGS
    GLOBAL_DB = loader.load_database_condition(LIB_PATH)
    precursor_candidate.prewarm_smiles_cache(GLOBAL_DB)
    GLOBAL_MZ_RANGES = precursor_candidate.build_rule_mz_ranges(GLOBAL_DB, gate_ppm=5.0, fixed_slop_da=0.5)
    parser = build_parser()
    GLOBAL_ARGS = parser.parse_args([
        "predict", "--library", LIB_PATH, "--n-workers", "1",
        "--precursor-tol-ppm", "5.0", "--product-tol-ppm", "8.0",
        "--top-n", "50", "--max-per-class", "5", "--max-per-class-subclass-adduct", "3"
    ])

def process_single_spectrum(spec_data: dict) -> dict:
    prec_mz = float(spec_data["obs_precursor_mz"])
    charge = int(spec_data.get("charge", 1))
    polarity_str = str(spec_data.get("polarity", "positive")).lower()
    polarity_val = 1 if ("pos" in polarity_str or "+" in polarity_str) else -1
    adduct = str(spec_data.get("adduct", "")).strip()
    gt_name = str(spec_data.get("name", "")).strip()
    stype = str(spec_data.get("spec_type", "molecular_species"))
    gt_chains = spec_data.get("chains", [])
    spec_id = str(spec_data.get("spec_id") or spec_data.get("id") or f"spec_{hashlib.md5(gt_name.encode()).hexdigest()[:8]}")
    
    peaks = [(float(f["obs_mz"]), float(f["intensity"])) for f in spec_data.get("fragments", []) if f.get("obs_mz") is not None]
    
    inp = {
        "precursor_mz": prec_mz,
        "polarity": "positive" if polarity_val > 0 else "negative",
        "charge": charge,
        "adduct": adduct,
        "peaks": peaks,
        "parameters": {
            "precursor_tol_ppm": 5.0,
            "product_tol_ppm": 8.0,
            "product_threshold": 0.0,
            "top_n": 50
        }
    }
    
    # 1. Raw Prediction (Stage 1 - Pre-Arbitration)
    try:
        out = prediction.identify_record(inp, GLOBAL_ARGS, GLOBAL_DB, GLOBAL_MZ_RANGES)
        raw_res = out.get("results", [])
    except Exception:
        raw_res = []
        
    # 2. Universal Physical Arbitrator (Stage 2 - Post-Arbitration)
    post_res = []
    if raw_res:
        try:
            spec_dict = {
                "precursor_mz": prec_mz, "polarity": inp["polarity"],
                "charge": charge, "adduct": adduct, "peaks": peaks
            }
            post_res, _ = ua.arbitrate_open_candidate_list(raw_res, spec_dict)
        except Exception:
            post_res = raw_res

    # Deterministic split: hash on (gt_name, adduct, prec_mz) -> 90% train, 10% val
    h_str = f"{gt_name}_{adduct}_{prec_mz:.2f}"
    h_val = int(hashlib.md5(h_str.encode("utf-8")).hexdigest()[:8], 16)
    split = "val" if (h_val % 1000) < 100 else "train"
    
    # Pre-Arbitration Candidate List & Targets
    pre_candidates = []
    pre_targets = []
    for i, r in enumerate(raw_res[:50]):
        c_name = str(r.get("name") or "")
        is_gt = is_candidate_match(c_name, gt_name, stype, gt_chains)
        if is_gt:
            pre_targets.append(i)
        pre_candidates.append({
            "name": c_name,
            "class_key": r.get("class_key"),
            "subclass_key": r.get("subclass_key"),
            "adduct": r.get("adduct"),
            "score": float(r.get("final_score") or r.get("total_score") or r.get("id_score") or 0.0),
            "rank": i + 1,
            "csa_key": (str(r.get("class_key")), str(r.get("subclass_key")), str(r.get("adduct"))),
            "matched_peaks": [m.get("peak_index") for m in (r.get("details") or {}).get("matched", []) if "peak_index" in m],
            "is_ground_truth": is_gt
        })
    pre_hit_50 = len(pre_targets) > 0
    pre_gt_rank = (pre_targets[0] + 1) if pre_hit_50 else 0
    
    # Post-Arbitration Candidate List & Targets (with isomer expansion)
    post_candidates = []
    post_targets = []
    
    # Flatten candidates with underlying isomers (deduplicating identical clones while preserving structural isomers)
    expanded_cands = []
    seen_iso_keys = set()
    for c in post_res[:50]:
        c_name = str(c.get("name") or c.get("representative_name") or "").strip()
        c_add = str(c.get("adduct", "")).strip()
        c_key = (c_name.lower(), c_add)
        if c_key not in seen_iso_keys:
            seen_iso_keys.add(c_key)
            expanded_cands.append(c)
        for iso in c.get("underlying_isomers", []):
            if isinstance(iso, str):
                iso_name = iso.strip()
                iso_key = (iso_name.lower(), c_add)
                if iso_key not in seen_iso_keys:
                    seen_iso_keys.add(iso_key)
                    expanded_cands.append({
                        "name": iso_name,
                        "representative_name": iso_name,
                        "class_key": c.get("class_key"),
                        "subclass_key": c.get("subclass_key"),
                        "adduct": c.get("adduct"),
                        "arbitration_score": c.get("arbitration_score"),
                        "final_score": c.get("final_score"),
                        "total_score": c.get("total_score"),
                        "details": c.get("details")
                    })
            elif isinstance(iso, dict):
                iso_name = str(iso.get("name") or iso.get("representative_name") or c_name).strip()
                iso_key = (iso_name.lower(), c_add)
                if iso_key not in seen_iso_keys:
                    seen_iso_keys.add(iso_key)
                    iso_copy = dict(c)
                    iso_copy.update(iso)
                    expanded_cands.append(iso_copy)
                
    for i, r in enumerate(expanded_cands[:50]):
        c_name = str(r.get("name") or r.get("representative_name") or "")
        is_gt = is_candidate_match(c_name, gt_name, stype, gt_chains)
        if is_gt:
            post_targets.append(i)
        post_candidates.append({
            "name": c_name,
            "class_key": r.get("class_key"),
            "subclass_key": r.get("subclass_key"),
            "adduct": r.get("adduct"),
            "score": float(r.get("arbitration_score") or r.get("final_score") or r.get("total_score") or 0.0),
            "rank": i + 1,
            "csa_key": (str(r.get("class_key")), str(r.get("subclass_key")), str(r.get("adduct"))),
            "matched_peaks": [m.get("peak_index") for m in (r.get("details") or {}).get("matched", []) if "peak_index" in m],
            "is_ground_truth": is_gt
        })
    post_hit_50 = len(post_targets) > 0
    post_gt_rank = (post_targets[0] + 1) if post_hit_50 else 0
    
    base_gt_dict = {
        "name": gt_name,
        "formula": spec_data.get("formula", ""),
        "adduct_type": adduct,
        "total_c": spec_data.get("total_c", 0),
        "total_u": spec_data.get("total_u", 0)
    }
    
    # Set 1 Payload (Unfiltered) - uses post candidates as default feature set
    payload_all = {
        "spectrum_uid": spec_id,
        "relpath": spec_id,
        "split": split,
        "dataset": "theoretical_369w",
        "precursor_mz": prec_mz,
        "polarity": polarity_val,
        "peaks": peaks,
        "annotation_level": stype,
        "ground_truth": base_gt_dict,
        "gt_class": spec_data.get("class", ""),
        "gt_adduct": adduct,
        "target_indices": post_targets if post_targets else (pre_targets if pre_targets else []),
        "candidates": post_candidates if post_candidates else pre_candidates,
        "csa_top50_pre": pre_hit_50,
        "csa_top50_post": post_hit_50,
        "gt_rank": post_gt_rank if post_gt_rank > 0 else pre_gt_rank
    }
    
    # Set 2 Payload (Pre-Arbitration Recalled)
    payload_pre = None
    if pre_hit_50:
        payload_pre = {
            "spectrum_uid": spec_id,
            "relpath": spec_id,
            "split": split,
            "dataset": "theoretical_369w",
            "precursor_mz": prec_mz,
            "polarity": polarity_val,
            "peaks": peaks,
            "annotation_level": stype,
            "ground_truth": base_gt_dict,
            "gt_class": spec_data.get("class", ""),
            "gt_adduct": adduct,
            "target_indices": pre_targets,
            "candidates": pre_candidates,
            "csa_top50_pre": True,
            "gt_rank": pre_gt_rank
        }
        
    # Set 3 Payload (Post-Arbitration Recalled)
    payload_post = None
    if post_hit_50:
        payload_post = {
            "spectrum_uid": spec_id,
            "relpath": spec_id,
            "split": split,
            "dataset": "theoretical_369w",
            "precursor_mz": prec_mz,
            "polarity": polarity_val,
            "peaks": peaks,
            "annotation_level": stype,
            "ground_truth": base_gt_dict,
            "gt_class": spec_data.get("class", ""),
            "gt_adduct": adduct,
            "target_indices": post_targets,
            "candidates": post_candidates,
            "csa_top50_post": True,
            "gt_rank": post_gt_rank
        }
        
    return {
        "spec_id": spec_id,
        "split": split,
        "gt_class": spec_data.get("class", ""),
        "gt_name": gt_name,
        "pre_hit_50": pre_hit_50,
        "post_hit_50": post_hit_50,
        "pre_gt_rank": pre_gt_rank,
        "post_gt_rank": post_gt_rank,
        "payload_all": payload_all,
        "payload_pre": payload_pre,
        "payload_post": payload_post
    }

HEAVY_CLASSES = {"CL", "Ac4PIM2", "Lipid A", "LipidA"}

def item_generator(all_shards, sample_per_shard, lane="fast"):
    for shard_path in all_shards:
        with open(shard_path, "r", encoding="utf-8") as f:
            for line_idx, line in enumerate(f):
                if sample_per_shard > 0 and line_idx >= sample_per_shard:
                    break
                s = line.strip()
                if s:
                    rec = json.loads(s)
                    cls = rec.get("class", "")
                    chains = rec.get("fa_chain", 0)
                    is_heavy = (cls in HEAVY_CLASSES or chains >= 4)
                    if lane == "fast" and is_heavy:
                        continue
                    elif lane == "slow" and not is_heavy:
                        continue
                    yield rec

def main():
    parser = argparse.ArgumentParser(description="Build 3-way training corpus from 3.69M theoretical library")
    parser.add_argument("--lane", type=str, default="fast", choices=["fast", "slow", "all"], help="Processing lane: fast (non-CL/4-chain ~2.82M), slow (CL/4-chain ~864k), all (full 3.69M)")
    parser.add_argument("--sample_per_shard", type=int, default=0, help="Samples per shard (0 for full lane, >0 for subset test)")
    parser.add_argument("--workers", type=int, default=80, help="Number of parallel worker processes (default: 80)")
    parser.add_argument("--output_dir", type=str, default="", help="Output directory for LMDBs and splits (auto-assigned if empty)")
    args = parser.parse_args()
    
    if not args.output_dir:
        args.output_dir = f"/data/hyxiang/software/graph/corpus_3way_{args.lane}"
        
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    
    lmdb_all_path = out_dir / "lmdb_all"
    lmdb_pre_path = out_dir / "lmdb_pre"
    lmdb_post_path = out_dir / "lmdb_post"
    
    # Open LMDB environments (sparse map size 50GB each)
    map_size = 50 * (1024 ** 3)
    env_all = lmdb.open(str(lmdb_all_path), map_size=map_size, subdir=True, max_dbs=1)
    env_pre = lmdb.open(str(lmdb_pre_path), map_size=map_size, subdir=True, max_dbs=1)
    env_post = lmdb.open(str(lmdb_post_path), map_size=map_size, subdir=True, max_dbs=1)
    
    patterns = [
        "/data/hyxiang/software/graph/synthetic_gp_balanced_20261105/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_gl_balanced_20261106/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_sp_balanced_20261106/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_st_balanced_20261106/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_fa_balanced_20261106/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_oxlipids_balanced_20261106/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_multi_expansion_gaussian_700k/metadata/*.gt.jsonl",
        "/data/hyxiang/software/graph/synthetic_supplement_29_rules/metadata/*.gt.jsonl"
    ]
    all_shards = []
    for p in patterns:
        all_shards.extend(sorted(glob.glob(p)))
        
    if args.sample_per_shard > 0:
        total_expected = len(all_shards) * args.sample_per_shard
    else:
        total_expected = 2826649 if args.lane == "fast" else (864813 if args.lane == "slow" else 3691462)
        
    print("=" * 80)
    print(f"3-WAY TRAINING CORPUS BUILDER | Lane: {args.lane.upper()}")
    print(f"Total Shards: {len(all_shards)} across 8 balanced lipid datasets.")
    print(f"Mode: {'Full Lane' if args.sample_per_shard == 0 else f'Subset ({args.sample_per_shard}/shard)'}")
    print(f"Total Expected items: ~{total_expected:,}")
    print(f"Workers: {args.workers}")
    print(f"Output directory: {out_dir}")
    print("=" * 80)
    
    t_start = time.time()
    
    # Splits tracking
    splits_manifest = {
        "set1_all_train": [], "set1_all_val": [],
        "set2_pre_train": [], "set2_pre_val": [],
        "set3_post_train": [], "set3_post_val": []
    }
    
    total_processed = 0
    total_pre_recalled = 0
    total_post_recalled = 0
    
    txn_all = env_all.begin(write=True)
    txn_pre = env_pre.begin(write=True)
    txn_post = env_post.begin(write=True)
    
    commit_interval = 5000
    
    with Pool(args.workers, initializer=init_worker) as pool:
        for res in pool.imap_unordered(process_single_spectrum, item_generator(all_shards, args.sample_per_shard, lane=args.lane), chunksize=32):
            uid = res["spec_id"]
            sp = res["split"]
            
            # 1. Write to Set 1 (All)
            splits_manifest[f"set1_all_{sp}"].append(uid)
            txn_all.put(uid.encode("utf-8"), pickle.dumps(res["payload_all"], protocol=5))
            total_processed += 1
            
            # 2. Write to Set 2 (Pre Recalled)
            if res["pre_hit_50"] and res["payload_pre"]:
                splits_manifest[f"set2_pre_{sp}"].append(uid)
                txn_pre.put(uid.encode("utf-8"), pickle.dumps(res["payload_pre"], protocol=5))
                total_pre_recalled += 1
                
            # 3. Write to Set 3 (Post Recalled)
            if res["post_hit_50"] and res["payload_post"]:
                splits_manifest[f"set3_post_{sp}"].append(uid)
                txn_post.put(uid.encode("utf-8"), pickle.dumps(res["payload_post"], protocol=5))
                total_post_recalled += 1
                
            # Commit LMDB transactions periodically
            if total_processed % commit_interval == 0:
                txn_all.commit(); txn_all = env_all.begin(write=True)
                txn_pre.commit(); txn_pre = env_pre.begin(write=True)
                txn_post.commit(); txn_post = env_post.begin(write=True)
                
                elapsed = time.time() - t_start
                rate = total_processed / elapsed if elapsed > 0 else 1.0
                rem_items = max(0, total_expected - total_processed)
                eta_h = (rem_items / rate) / 3600.0 if rate > 0 else 0.0
                print(f"[Processed: {total_processed:>8,d}/{total_expected:>8,d}] Pre: {total_pre_recalled:>8,d} ({(total_pre_recalled/total_processed)*100:.2f}%) | Post: {total_post_recalled:>8,d} ({(total_post_recalled/total_processed)*100:.2f}%) | Rate: {rate:>5.1f} spec/s | Elapsed: {elapsed/3600.0:>4.2f}h | ETA: {eta_h:>4.2f}h", flush=True)

            if total_processed % 50000 == 0:
                with open(out_dir / "splits_checkpoint.json", "w", encoding="utf-8") as f_sp:
                    json.dump(splits_manifest, f_sp)

    for env, txn in [(env_all, txn_all), (env_pre, txn_pre), (env_post, txn_post)]:
        try:
            txn.commit()
        except Exception:
            pass
        env.close()
    
    # Save splits JSON
    splits_file = out_dir / "splits_3way.json"
    with open(splits_file, "w", encoding="utf-8") as f_sp:
        json.dump(splits_manifest, f_sp, indent=2)
        
    summary_file = out_dir / "corpus_summary.json"
    summary_data = {
        "total_shards": len(all_shards),
        "total_processed": total_processed,
        "set1_all": {
            "total": total_processed,
            "train": len(splits_manifest["set1_all_train"]),
            "val": len(splits_manifest["set1_all_val"]),
            "lmdb": str(lmdb_all_path)
        },
        "set2_pre_recalled": {
            "total": total_pre_recalled,
            "recall_pct": round((total_pre_recalled / total_processed) * 100, 2),
            "train": len(splits_manifest["set2_pre_train"]),
            "val": len(splits_manifest["set2_pre_val"]),
            "lmdb": str(lmdb_pre_path)
        },
        "set3_post_recalled": {
            "total": total_post_recalled,
            "recall_pct": round((total_post_recalled / total_processed) * 100, 2),
            "train": len(splits_manifest["set3_post_train"]),
            "val": len(splits_manifest["set3_post_val"]),
            "lmdb": str(lmdb_post_path)
        },
        "elapsed_seconds": round(time.time() - t_start, 2)
    }
    with open(summary_file, "w", encoding="utf-8") as f_sum:
        json.dump(summary_data, f_sum, indent=2)
        
    print("\n" + "=" * 80)
    print("3-WAY TRAINING CORPUS CONSTRUCTION COMPLETED SUCCESSFULLY!")
    print(f"Set 1 (Unfiltered All):     {total_processed:>8,d} records (Train: {len(splits_manifest['set1_all_train']):,}, Val: {len(splits_manifest['set1_all_val']):,})")
    print(f"Set 2 (Pre-Recalled):       {total_pre_recalled:>8,d} records (Train: {len(splits_manifest['set2_pre_train']):,}, Val: {len(splits_manifest['set2_pre_val']):,}) | Recall: {(total_pre_recalled/total_processed)*100:.2f}%")
    print(f"Set 3 (Post-Recalled):      {total_post_recalled:>8,d} records (Train: {len(splits_manifest['set3_post_train']):,}, Val: {len(splits_manifest['set3_post_val']):,}) | Recall: {(total_post_recalled/total_processed)*100:.2f}%")
    print(f"Output files saved in: {out_dir}")
    print("=" * 80)

if __name__ == "__main__":
    main()
