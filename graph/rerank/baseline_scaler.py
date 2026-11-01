"""Baseline score scaler computing B = P99(|b_H|) exclusively from training split."""
from __future__ import annotations

from typing import Any, Iterable, Sequence

import numpy as np
import torch
import torch.nn as nn
from torch import Tensor


class BaselineScaler(nn.Module):
    """Encapsulates baseline scale fitting and normalization.
    
    Rulelib contract:
    - B = P99(|b_H|) fitted strictly on training split.
    - Validation, testing, and inference must reuse this scale without refitting.
    - Buffer `baseline_scale` is saved in checkpoint.
    """

    def __init__(self, initial_scale: float = 1.0) -> None:
        super().__init__()
        self.register_buffer("scale", torch.tensor(float(initial_scale), dtype=torch.float32))
        self.register_buffer("fitted", torch.tensor(False, dtype=torch.bool))

    @staticmethod
    def compute_p99_scale(scores: Tensor | Sequence[float] | np.ndarray) -> float:
        """Compute B = P99(|b_H|) from a collection of raw baseline scores."""
        if isinstance(scores, Tensor):
            arr = scores.detach().cpu().numpy()
        else:
            arr = np.asarray(scores, dtype=np.float32)

        arr = np.abs(arr.flatten())
        arr = arr[np.isfinite(arr)]
        if arr.size == 0 or np.all(arr == 0):
            return 1.0

        p99 = float(np.percentile(arr, 99.0))
        return max(1e-4, p99)

    @classmethod
    def fit_from_dataset(cls, dataset: Any) -> float:
        """Fit baseline scale strictly on an EvidenceDataset or list of EvidenceSnapshots."""
        return cls.fit_csa_max_from_snapshots(dataset)

    @classmethod
    def fit_csa_max_from_snapshots(cls, snapshots: Iterable[Any]) -> float:
        """Fit baseline scale strictly on training CSA maximum scores.
        
        Strictly follows TRAINING_PLAN_MS2_CE_RT_20260923.md Section 8:
        b_H = max_{c in CSA} (baseline_final_score).
        B = P99(|b_H|) aggregated per independent spectrum/input across training set.
        """
        csa_max_scores: list[float] = []
        for item in snapshots:
            snapshot = item[0] if isinstance(item, tuple) else getattr(item, "snapshot", item)
            inv = getattr(snapshot, "candidate_inventory", None)
            if not inv:
                inv = getattr(snapshot, "materialized_candidates", None)
            if not inv:
                continue
            csa_groups: dict[Any, float] = {}
            for c in inv:
                key = tuple(c.csa_key) if hasattr(c, "csa_key") else None
                score = float(c.baseline_final_score)
                if key not in csa_groups or score > csa_groups[key]:
                    csa_groups[key] = score
            csa_max_scores.extend(csa_groups.values())
        return cls.compute_p99_scale(csa_max_scores)

    @classmethod
    def fit_csa_max_from_train_manifest(
        cls,
        manifest_parquet: str | Path = "/data1/xiahy/software/graph/data_cleaned_v2/manifests/rerank_candidates.parquet",
    ) -> float:
        """Fit B = P99(|b_H|) across unique training inputs from manifest and cleaned files."""
        import json
        import duckdb
        con = duckdb.connect()
        q = f"""
        SELECT DISTINCT ON (engine_input_key) cleaned_path
        FROM '{manifest_parquet}'
        WHERE split = 'train'
        """
        rows = con.execute(q).fetchall()
        csa_scores: list[float] = []
        for r in rows:
            cpath = str(r[0]).replace("/data/hyxiang/software", "/data1/xiahy/software")
            try:
                with open(cpath, "r", encoding="utf-8") as f:
                    d = json.load(f)
            except Exception:
                continue
            csa_max: dict[Any, float] = {}
            for cand in d.get("legacy_results", []):
                key = tuple(cand.get("csa_key", ()))
                s = float(cand.get("final_score", 0.0))
                if key not in csa_max or s > csa_max[key]:
                    csa_max[key] = s
            csa_scores.extend(csa_max.values())
        return cls.compute_p99_scale(csa_scores)

    def fit(self, scores: Tensor | Sequence[float] | np.ndarray) -> float:
        """Fit scale on given scores and mark as fitted."""
        computed_scale = self.compute_p99_scale(scores)
        self.scale.fill_(computed_scale)
        self.fitted.fill_(True)
        return computed_scale

    def forward(self, b_H: Tensor) -> Tensor:
        """Scale baseline scores: b_bar_H = b_H / max(scale, 1e-8)."""
        return b_H / torch.clamp(self.scale, min=1e-8)
