"""LipidExplorer V2 Training Protocol, Split Management, and Asset Verification."""
from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import duckdb
import torch

FROZEN_LIBRARYADD_SHA256 = "d65e16f420b1baf3f495dbfbee638b8519990b84f20792879c423ec121d7fda1"
FROZEN_V2_VERSION = "49482863a1014db7ba54e59737b26b5e68b8754d4eb533ff205d4ea1d4ccc474"

EXPECTED_THEORETICAL_TRAIN_COUNT = 415967
EXPECTED_EXPERIMENTAL_BROAD_TRAIN_COUNT = 43338
EXPECTED_EXPERIMENTAL_RERANK_TRAIN_SPECTRA = 40600
EXPECTED_EXPERIMENTAL_RERANK_TRAIN_MEMBERS = 55060
EXPECTED_CANDIDATE_MISSES_COUNT = 257


def sha256_file(file_path: Path | str) -> str:
    """Compute sha256 of file in 64KB chunks."""
    p = Path(file_path)
    if not p.exists():
        raise FileNotFoundError(f"File not found: {p}")
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def deterministic_group_split(
    group_id: str,
    salt: str = "val_subsplit",
    seed: int = 42,
    threshold: int = 80,
) -> str:
    """Deterministically map a leakage group ID to val_model_selection or val_calibration."""
    token = f"{salt}:{seed}:{group_id}".encode("utf-8")
    h = hashlib.sha256(token).hexdigest()
    bucket = int(h[:8], 16) % 100
    if bucket < threshold:
        return "val_model_selection"
    return "val_calibration"


class ProtocolManager:
    """Manages frozen assets, dataset splits, count recalculation, and run manifests."""

    def __init__(
        self,
        project_root: Optional[Path | str] = None,
        data_cleaned_dir: Optional[Path | str] = None,
        acknowledge_library_drift: bool = False,
        library_drift_reason: Optional[str] = None,
    ) -> None:
        self.project_root = Path(project_root or "/data1/xiahy/software").resolve()
        self.data_cleaned_dir = Path(
            data_cleaned_dir or (self.project_root / "graph/data_cleaned_v2")
        ).resolve()
        self.library_xml_path = self.project_root / "libraryadd.xml"
        self.master_parquet_path = self.data_cleaned_dir / "manifests/master.parquet"

        # Opt-in acknowledgement of libraryadd.xml provenance drift.
        # FROZEN_LIBRARYADD_SHA256 stays untouched; an acknowledged drift is
        # recorded (both hashes + reason) in every run manifest instead.
        self.acknowledge_library_drift = bool(acknowledge_library_drift)
        self.library_drift_reason = library_drift_reason

        self._con = duckdb.connect()

    def verify_frozen_assets(self) -> Dict[str, Any]:
        """Verify SHA256 of libraryadd.xml and frozen config."""
        lib_sha256 = sha256_file(self.library_xml_path)
        library_drift: Optional[Dict[str, Any]] = None
        if lib_sha256 != FROZEN_LIBRARYADD_SHA256:
            if not self.acknowledge_library_drift:
                raise ValueError(
                    f"libraryadd.xml SHA256 mismatch! Expected {FROZEN_LIBRARYADD_SHA256}, got {lib_sha256}. "
                    "If this drift is intentional and does not affect the training corpus, re-run with "
                    "data.library_drift.acknowledge=true and a non-empty data.library_drift.reason so that "
                    "both hashes are recorded in the run manifest."
                )
            if not (self.library_drift_reason or "").strip():
                raise ValueError(
                    "libraryadd.xml drift acknowledged but no reason given: set data.library_drift.reason "
                    "to a non-empty explanation; it is written into the run manifest."
                )
            library_drift = {
                "acknowledged": True,
                "reason": self.library_drift_reason,
                "expected_sha256": FROZEN_LIBRARYADD_SHA256,
                "observed_sha256": lib_sha256,
            }
            print(
                "[!] WARNING: libraryadd.xml SHA256 drift acknowledged.\n"
                f"    frozen  : {FROZEN_LIBRARYADD_SHA256}\n"
                f"    observed: {lib_sha256}\n"
                f"    reason  : {self.library_drift_reason}"
            )

        config_path = self.data_cleaned_dir / "config/frozen_config.json"
        if not config_path.exists():
            raise FileNotFoundError(f"Frozen config not found: {config_path}")
        with open(config_path, "r", encoding="utf-8") as f:
            cfg = json.load(f)
        if cfg.get("version") != FROZEN_V2_VERSION:
            raise ValueError(
                f"v2 version mismatch! Expected {FROZEN_V2_VERSION}, got {cfg.get('version')}"
            )

        return {
            "libraryadd_sha256": lib_sha256,
            "libraryadd_sha256_frozen": FROZEN_LIBRARYADD_SHA256,
            "library_drift": library_drift,
            "v2_version": cfg.get("version"),
            "status": "PASS" if library_drift is None else "PASS_WITH_ACKNOWLEDGED_LIBRARY_DRIFT",
        }

    def recalculate_counts(self) -> Dict[str, int]:
        """Recalculate key benchmark counts directly from master.parquet."""
        # 1. Theoretical Train
        q_theo = f"""
        SELECT COUNT(DISTINCT spectrum_key)
        FROM '{self.master_parquet_path}'
        WHERE spectrum_origin = 'theoretical'
          AND split = 'train'
          AND spectrum_pretrain_eligible = true
        """
        theo_train = self._con.execute(q_theo).fetchone()[0]

        # 2. Experimental Broad Adaptation Train
        q_broad = f"""
        SELECT COUNT(DISTINCT spectrum_key)
        FROM '{self.master_parquet_path}'
        WHERE status = 'valid'
          AND spectrum_origin = 'experimental'
          AND split = 'train'
          AND spectrum_pretrain_eligible = true
          AND resolution IN ('high_resolution_supported', 'unknown')
        """
        broad_train = self._con.execute(q_broad).fetchone()[0]

        # 3. Experimental Rerank Train
        q_rerank = f"""
        SELECT COUNT(DISTINCT spectrum_key), COUNT(*)
        FROM '{self.master_parquet_path}'
        WHERE split = 'train'
          AND rerank_eligible = true
        """
        rerank_res = self._con.execute(q_rerank).fetchone()
        rerank_train_spectra = rerank_res[0]
        rerank_train_members = rerank_res[1]

        # 4. Candidate misses
        misses_parquet = self.data_cleaned_dir / "manifests/candidate_misses.parquet"
        misses_count = self._con.execute(
            f"SELECT COUNT(*) FROM '{misses_parquet}'"
        ).fetchone()[0]

        counts = {
            "theoretical_train_spectra": theo_train,
            "experimental_broad_train_spectra": broad_train,
            "experimental_rerank_train_spectra": rerank_train_spectra,
            "experimental_rerank_train_members": rerank_train_members,
            "candidate_misses_count": misses_count,
        }

        # Assert contract counts
        assert (
            theo_train == EXPECTED_THEORETICAL_TRAIN_COUNT
        ), f"Theoretical count mismatch: {theo_train} vs {EXPECTED_THEORETICAL_TRAIN_COUNT}"
        assert (
            broad_train == EXPECTED_EXPERIMENTAL_BROAD_TRAIN_COUNT
        ), f"Broad count mismatch: {broad_train} vs {EXPECTED_EXPERIMENTAL_BROAD_TRAIN_COUNT}"
        assert (
            rerank_train_spectra == EXPECTED_EXPERIMENTAL_RERANK_TRAIN_SPECTRA
        ), f"Rerank spectra mismatch: {rerank_train_spectra} vs {EXPECTED_EXPERIMENTAL_RERANK_TRAIN_SPECTRA}"
        assert (
            rerank_train_members == EXPECTED_EXPERIMENTAL_RERANK_TRAIN_MEMBERS
        ), f"Rerank members mismatch: {rerank_train_members} vs {EXPECTED_EXPERIMENTAL_RERANK_TRAIN_MEMBERS}"
        assert (
            misses_count == EXPECTED_CANDIDATE_MISSES_COUNT
        ), f"Misses mismatch: {misses_count} vs {EXPECTED_CANDIDATE_MISSES_COUNT}"

        return counts

    def get_val_subsplit_mapping(
        self, seed: int = 42
    ) -> Dict[str, str]:
        """Generate a global group-level mapping for all val leakage groups."""
        q = f"""
        SELECT DISTINCT leakage_group_id
        FROM '{self.master_parquet_path}'
        WHERE split = 'val'
        ORDER BY leakage_group_id
        """
        groups = [row[0] for row in self._con.execute(q).fetchall()]
        return {
            gid: deterministic_group_split(gid, seed=seed) for gid in groups
        }

    def generate_run_manifest(
        self,
        run_id: str,
        output_dir: Optional[Path | str] = None,
        custom_metadata: Optional[Dict[str, Any]] = None,
    ) -> Path:
        """Create a verifiable run_manifest.json."""
        out_root = (
            Path(output_dir or (self.project_root / f"graph/artifacts/v2_training/{run_id}"))
            .resolve()
        )
        manifest_dir = out_root / "manifests"
        manifest_dir.mkdir(parents=True, exist_ok=True)
        manifest_file = manifest_dir / "run_manifest.json"

        # Verify assets and get counts
        asset_info = self.verify_frozen_assets()
        counts = self.recalculate_counts()

        # Git status
        git_info: Dict[str, Any] = {}
        try:
            commit = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=self.project_root, text=True, stderr=subprocess.DEVNULL
            ).strip()
            status = subprocess.check_output(
                ["git", "status", "--porcelain"], cwd=self.project_root, text=True, stderr=subprocess.DEVNULL
            ).strip()
            git_info = {
                "commit": commit,
                "is_dirty": bool(status),
                "dirty_files": status.splitlines() if status else [],
            }
        except Exception as e:
            git_info = {"error": str(e)}

        # Hardware info
        cuda_info = {
            "cuda_available": torch.cuda.is_available(),
            "device_count": torch.cuda.device_count() if torch.cuda.is_available() else 0,
            "device_name": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "None",
            "cuda_version": torch.version.cuda if torch.cuda.is_available() else None,
        }

        manifest = {
            "run_id": run_id,
            "created_at": str(subprocess.check_output(["date", "-Iseconds"], text=True).strip()),
            "project_root": str(self.project_root),
            "data_cleaned_dir": str(self.data_cleaned_dir),
            "assets": asset_info,
            "counts": counts,
            "git": git_info,
            "system": {
                "python": sys.version,
                "platform": platform.platform(),
                "torch": torch.__version__,
                "cuda": cuda_info,
            },
            "custom_metadata": custom_metadata or {},
        }

        with open(manifest_file, "w", encoding="utf-8") as f:
            json.dump(manifest, f, indent=2)

        return manifest_file
