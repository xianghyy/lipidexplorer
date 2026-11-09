"""Streaming Parquet Datasets for Theoretical and Experimental MS/MS Spectra."""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple, Union

import duckdb
import numpy as np
import pyarrow.parquet as pq
import torch
from torch.utils.data import Dataset, IterableDataset, get_worker_info

from .protocol import ProtocolManager, deterministic_group_split


@dataclass
class SpectrumSample:
    spectrum_key: str
    precursor_mz: float
    polarity: int
    charge: int
    mz: np.ndarray  # float64
    intensity: np.ndarray  # float32
    num_peaks: int


def collate_spectrum_batch(
    samples: Sequence[SpectrumSample],
    max_encoder_peaks: int = 1024,
    buckets: Tuple[int, ...] = (128, 256, 512, 1024),
) -> Dict[str, Any]:
    """Bucket-aware collate function with deterministic peak truncation and padding."""
    B = len(samples)
    if B == 0:
        raise ValueError("Cannot collate empty batch")

    # 1. Truncate peaks if > max_encoder_peaks (pure input-dependent deterministic selection)
    processed_peaks: List[Tuple[np.ndarray, np.ndarray]] = []
    max_len_in_batch = 0
    for s in samples:
        mz = s.mz
        intensity = s.intensity
        n = len(mz)
        if n > max_encoder_peaks:
            # Deterministic top-intensity selection; break ties with smaller m/z
            # Negate intensity for descending, keep mz for ascending
            order = np.lexsort((mz, -intensity))[:max_encoder_peaks]
            # Re-sort retained peaks by m/z ascending
            order = np.sort(order)
            mz = mz[order]
            intensity = intensity[order]
            n = max_encoder_peaks
        processed_peaks.append((mz, intensity))
        if n > max_len_in_batch:
            max_len_in_batch = n

    # 2. Select minimal bucket >= max_len_in_batch
    target_bucket = max_encoder_peaks
    for b in buckets:
        if b >= max_len_in_batch:
            target_bucket = b
            break
    target_bucket = min(target_bucket, max_encoder_peaks)
    # Ensure bucket is at least max_len_in_batch
    target_bucket = max(target_bucket, max_len_in_batch, 1)

    # 3. Allocate tensors
    precursor_mz_t = torch.empty(B, dtype=torch.float64)
    polarity_t = torch.empty(B, dtype=torch.long)
    peak_mz_t = torch.zeros((B, target_bucket), dtype=torch.float64)
    peak_intensity_t = torch.zeros((B, target_bucket), dtype=torch.float32)
    peak_mask_t = torch.zeros((B, target_bucket), dtype=torch.bool)
    spectrum_keys: List[str] = []

    for i, s in enumerate(samples):
        precursor_mz_t[i] = float(s.precursor_mz)
        polarity_t[i] = int(s.polarity)
        spectrum_keys.append(s.spectrum_key)

        mz, intensity = processed_peaks[i]
        k = len(mz)
        if k > 0:
            peak_mz_t[i, :k] = torch.from_numpy(mz)
            peak_intensity_t[i, :k] = torch.from_numpy(intensity)
            peak_mask_t[i, :k] = True

    return {
        "precursor_mz": precursor_mz_t,
        "polarity": polarity_t,
        "peak_mz": peak_mz_t,
        "peak_intensity": peak_intensity_t,
        "peak_mask": peak_mask_t,
        "spectrum_keys": spectrum_keys,
    }


def _allowlist_split_for(split: str) -> str:
    """Map a dataset split name onto the allowlist's ``split`` column."""
    if split == "train":
        return "train"
    if split.startswith("val"):
        return "val"
    if split == "test":
        return "test"
    raise ValueError(f"unsupported split for allowlist: {split!r}")


class TheorySpectrumDataset(IterableDataset):
    """Streaming dataset over 415,967 unique theoretical MS/MS spectra."""

    def __init__(
        self,
        split: str = "train",  # 'train', 'val_model_selection', 'val_calibration'
        data_cleaned_dir: Optional[Union[Path, str]] = None,
        seed: int = 42,
        rank: int = 0,
        world_size: int = 1,
        allowlist_path: Optional[Union[Path, str]] = None,
        allowlist_splits: Sequence[str] = ("train",),
    ) -> None:
        super().__init__()
        self.split = split
        self.data_cleaned_dir = Path(
            data_cleaned_dir or "/data1/xiahy/software/graph/data_cleaned_v2"
        ).resolve()
        self.spectra_dir = self.data_cleaned_dir / "spectra"
        self.seed = seed
        self.rank = rank
        self.world_size = world_size

        self.con = duckdb.connect()

        # Build shard manifest index
        self._shard_files = sorted(self.spectra_dir.glob("*.parquet"))
        self._val_group_map: Optional[Dict[str, str]] = None
        if split.startswith("val"):
            pm = ProtocolManager(data_cleaned_dir=self.data_cleaned_dir)
            self._val_group_map = pm.get_val_subsplit_mapping(seed=seed)

        # Optional spectrum-key allowlist (ablation arm). Applied only to the
        # splits listed in ``allowlist_splits`` so that arms can keep an
        # identical evaluation set and remain numerically comparable.
        self._allowlist: Optional[frozenset[str]] = None
        if allowlist_path is not None and split in set(allowlist_splits):
            table = pq.read_table(Path(allowlist_path), columns=["spectrum_key", "split"])
            keys = table.column("spectrum_key").to_pylist()
            keys_split = table.column("split").to_pylist()
            self._allowlist = frozenset(
                k for k, s in zip(keys, keys_split) if s == _allowlist_split_for(split)
            )

    def _should_include(
        self, origin: str, rec_split: str, eligible: bool, group_id: str, key: str = ""
    ) -> bool:
        if origin != "theoretical" or not eligible:
            return False
        if self._allowlist is not None and key not in self._allowlist:
            return False
        if self.split == "train":
            return rec_split == "train"
        elif self.split.startswith("val"):
            if rec_split != "val":
                return False
            assert self._val_group_map is not None
            sub = self._val_group_map.get(group_id, "val_model_selection")
            return sub == self.split
        return False

    def __iter__(self) -> Iterator[SpectrumSample]:
        worker_info = get_worker_info()
        if worker_info is None:
            worker_id = 0
            num_workers = 1
        else:
            worker_id = worker_info.id
            num_workers = worker_info.num_workers

        total_shards = self.world_size * num_workers
        global_worker_id = self.rank * num_workers + worker_id

        # Deterministic assignment of parquet files to this worker
        assigned_files = [
            f for i, f in enumerate(self._shard_files) if i % total_shards == global_worker_id
        ]

        # Shuffle files deterministically per epoch if seed is provided
        rng = np.random.default_rng(self.seed + global_worker_id)
        rng.shuffle(assigned_files)

        cols = [
            "spectrum_key",
            "precursor_mz",
            "polarity",
            "charge",
            "mz",
            "intensity",
            "spectrum_origin",
            "split",
            "spectrum_pretrain_eligible",
            "leakage_group_id",
        ]

        for fpath in assigned_files:
            try:
                pf = pq.ParquetFile(fpath)
            except Exception:
                continue
            for batch in pf.iter_batches(columns=cols):
                d = batch.to_pydict()
                n = len(d["spectrum_key"])
                for i in range(n):
                    if not self._should_include(
                        d["spectrum_origin"][i],
                        d["split"][i],
                        d["spectrum_pretrain_eligible"][i],
                        d["leakage_group_id"][i],
                        d["spectrum_key"][i],
                    ):
                        continue

                    mz_arr = np.asarray(d["mz"][i], dtype=np.float64)
                    int_arr = np.asarray(d["intensity"][i], dtype=np.float32)

                    chg_val = d["charge"][i]
                    if chg_val is None:
                        pol_val = d["polarity"][i]
                        chg_val = int(pol_val) if pol_val is not None and pol_val != 0 else 1
                    else:
                        chg_val = int(chg_val)

                    yield SpectrumSample(
                        spectrum_key=d["spectrum_key"][i],
                        precursor_mz=float(d["precursor_mz"][i]),
                        polarity=int(d["polarity"][i]),
                        charge=chg_val,
                        mz=mz_arr,
                        intensity=int_arr,
                        num_peaks=len(mz_arr),
                    )


class ExperimentalSpectrumDataset(IterableDataset):
    """Streaming dataset over Experimental MS/MS spectra (Broad, Strict, or Aligned)."""

    def __init__(
        self,
        view: str = "broad",  # 'broad' (43,338), 'strict' (472), 'aligned' (40,600)
        split: str = "train",
        data_cleaned_dir: Optional[Union[Path, str]] = None,
        seed: int = 42,
        rank: int = 0,
        world_size: int = 1,
    ) -> None:
        super().__init__()
        self.view = view.lower()
        self.split = split
        self.data_cleaned_dir = Path(
            data_cleaned_dir or "/data1/xiahy/software/graph/data_cleaned_v2"
        ).resolve()
        self.spectra_dir = self.data_cleaned_dir / "spectra"
        self.master_parquet = self.data_cleaned_dir / "manifests/master.parquet"
        self.seed = seed
        self.rank = rank
        self.world_size = world_size

        self._shard_files = sorted(self.spectra_dir.glob("*.parquet"))

        # Pre-load eligible spectrum_keys for this view from master.parquet
        self.con = duckdb.connect()
        self._eligible_keys: set[str] = self._load_eligible_keys()

    def _load_eligible_keys(self) -> set[str]:
        base_split = "val" if self.split.startswith("val") else self.split
        val_map = None
        if self.split.startswith("val"):
            pm = ProtocolManager(data_cleaned_dir=self.data_cleaned_dir)
            val_map = pm.get_val_subsplit_mapping(seed=self.seed)

        if self.view == "broad":
            q = f"""
            SELECT DISTINCT spectrum_key, leakage_group_id
            FROM '{self.master_parquet}'
            WHERE status = 'valid'
              AND spectrum_origin = 'experimental'
              AND split = '{base_split}'
              AND spectrum_pretrain_eligible = true
              AND resolution IN ('high_resolution_supported', 'unknown')
            """
        elif self.view == "strict":
            q = f"""
            SELECT DISTINCT spectrum_key, leakage_group_id
            FROM '{self.master_parquet}'
            WHERE status = 'valid'
              AND spectrum_origin = 'experimental'
              AND split = '{base_split}'
              AND spectrum_pretrain_eligible = true
              AND resolution = 'high_resolution_supported'
            """
        elif self.view == "aligned":
            q = f"""
            SELECT DISTINCT spectrum_key, leakage_group_id
            FROM '{self.master_parquet}'
            WHERE split = '{base_split}'
              AND rerank_eligible = true
            """
        else:
            raise ValueError(f"Unknown experimental view: {self.view}")

        rows = self.con.execute(q).fetchall()
        if val_map is not None:
            return {r[0] for r in rows if val_map.get(r[1], "val_model_selection") == self.split}
        return {r[0] for r in rows}

    def __len__(self) -> int:
        return len(self._eligible_keys)

    def __iter__(self) -> Iterator[SpectrumSample]:
        worker_info = get_worker_info()
        if worker_info is None:
            worker_id = 0
            num_workers = 1
        else:
            worker_id = worker_info.id
            num_workers = worker_info.num_workers

        total_shards = self.world_size * num_workers
        global_worker_id = self.rank * num_workers + worker_id

        assigned_files = [
            f for i, f in enumerate(self._shard_files) if i % total_shards == global_worker_id
        ]

        rng = np.random.default_rng(self.seed + global_worker_id)
        rng.shuffle(assigned_files)

        cols = [
            "spectrum_key",
            "precursor_mz",
            "polarity",
            "charge",
            "mz",
            "intensity",
        ]

        for fpath in assigned_files:
            try:
                pf = pq.ParquetFile(fpath)
            except Exception:
                continue
            for batch in pf.iter_batches(columns=cols):
                d = batch.to_pydict()
                n = len(d["spectrum_key"])
                for i in range(n):
                    skey = d["spectrum_key"][i]
                    if skey not in self._eligible_keys:
                        continue

                    mz_arr = np.asarray(d["mz"][i], dtype=np.float64)
                    int_arr = np.asarray(d["intensity"][i], dtype=np.float32)

                    chg_val = d["charge"][i]
                    if chg_val is None:
                        pol_val = d["polarity"][i]
                        chg_val = int(pol_val) if pol_val is not None and pol_val != 0 else 1
                    else:
                        chg_val = int(chg_val)

                    yield SpectrumSample(
                        spectrum_key=skey,
                        precursor_mz=float(d["precursor_mz"][i]),
                        polarity=int(d["polarity"][i]),
                        charge=chg_val,
                        mz=mz_arr,
                        intensity=int_arr,
                        num_peaks=len(mz_arr),
                    )


class InterleavedAdaptationDataset(IterableDataset):
    """Interleaves Broad experimental spectra (80%) with theoretical replay (20%).
    
    Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 6:
    - 4:1 ratio (80% experimental, 20% theory replay)
    - One adaptation epoch is defined as Broad experimental spectra traversed once.
    - Accompanying ~N_exp/4 theoretical samples.
    """

    def __init__(
        self,
        exp_dataset: ExperimentalSpectrumDataset,
        theory_dataset: TheorySpectrumDataset,
        exp_ratio: int = 4,
    ) -> None:
        super().__init__()
        self.exp_dataset = exp_dataset
        self.theory_dataset = theory_dataset
        self.exp_ratio = exp_ratio

    def __len__(self) -> int:
        n_exp = len(self.exp_dataset)
        return n_exp + (n_exp // self.exp_ratio)

    def __iter__(self) -> Iterator[SpectrumSample]:
        exp_iter = iter(self.exp_dataset)
        theory_iter = iter(self.theory_dataset)

        while True:
            # Yield exp_ratio experimental samples
            for _ in range(self.exp_ratio):
                try:
                    sample = next(exp_iter)
                    yield sample
                except StopIteration:
                    # Broad experimental spectra completed -> end of epoch
                    return
            # Yield 1 theoretical replay sample
            try:
                theory_sample = next(theory_iter)
                yield theory_sample
            except StopIteration:
                theory_iter = iter(self.theory_dataset)
                try:
                    yield next(theory_iter)
                except StopIteration:
                    pass

