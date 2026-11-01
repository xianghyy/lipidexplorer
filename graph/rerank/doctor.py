"""Doctor script to inspect and freeze baseline environment before reranking implementation.

Generates:
  artifacts/rerank/baseline/environment.json
  artifacts/rerank/baseline/pytest_before.txt
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT_DIR = Path("/data/hyxiang/software").resolve()
BASELINE_DIR = ROOT_DIR / "artifacts" / "rerank" / "baseline"
LIBRARY_PATH = ROOT_DIR / "library.xml"


def compute_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def get_git_info() -> dict:
    info = {}
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=str(ROOT_DIR), text=True
        ).strip()
        info["commit_head"] = commit
    except Exception as e:
        info["commit_head"] = f"Error: {e}"

    try:
        branch = subprocess.check_output(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(ROOT_DIR), text=True
        ).strip()
        info["branch"] = branch
    except Exception as e:
        info["branch"] = f"Error: {e}"

    try:
        status = subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=str(ROOT_DIR), text=True
        ).strip()
        info["dirty"] = bool(status)
        info["status_porcelain"] = status.splitlines()[:50]
    except Exception as e:
        info["status_porcelain"] = f"Error: {e}"

    return info


def run_doctor(library_path: Path | str | None = None, run_pytest: bool = False) -> dict[str, Any]:
    BASELINE_DIR.mkdir(parents=True, exist_ok=True)
    target_lib = Path(library_path) if library_path else LIBRARY_PATH

    # 1. Python & Torch & CUDA info
    import torch
    import LipidExplorer
    import LipidExplorer.cli

    torch_info = {
        "version": torch.__version__,
        "cuda_available": torch.cuda.is_available(),
        "cuda_version": torch.version.cuda,
        "device_count": torch.cuda.device_count() if torch.cuda.is_available() else 0,
        "devices": [
            torch.cuda.get_device_name(i)
            for i in range(torch.cuda.device_count())
        ] if torch.cuda.is_available() else [],
    }

    parser = LipidExplorer.cli.build_parser()
    rulelib_defaults = {action.dest: action.default for action in parser._actions if action.dest != "help"}

    lib_sha = compute_sha256(target_lib) if target_lib.exists() else "MISSING"

    env_data = {
        "python": {
            "version": sys.version,
            "executable": sys.executable,
        },
        "torch": torch_info,
        "LipidExplorer": {
            "path": LipidExplorer.__file__,
            "defaults": {k: str(v) if not isinstance(v, (int, float, bool, type(None))) else v for k, v in rulelib_defaults.items()},
        },
        "library_xml": {
            "path": str(target_lib),
            "sha256": lib_sha,
        },
        "git": get_git_info(),
        "batch_scripts": {
            "scripts_run_batch_v3": str(ROOT_DIR / "scripts" / "run_batch_v3.py"),
            "scripts_run_batch_v3_exists": (ROOT_DIR / "scripts" / "run_batch_v3.py").exists(),
        },
    }

    env_json_path = BASELINE_DIR / "environment.json"
    env_tmp = BASELINE_DIR / "environment.json.tmp"
    with open(env_tmp, "w", encoding="utf-8") as f:
        json.dump(env_data, f, indent=2, ensure_ascii=False)
        f.flush()
        os.fsync(f.fileno())
    env_tmp.replace(env_json_path)

    # 2. Optional Pytest baseline
    if run_pytest:
        active_test_files = [
            "tests/test_added_rule_integrity.py",
            "tests/test_cli_candidate_diversity.py",
            "tests/test_fixed_precursor_and_isotope_output.py",
            "tests/test_lipidsearch_grade.py",
            "tests/test_ms2_hotpath_cache.py",
            "tests/test_neutral_lipid_path_score.py",
            "tests/test_precursor_mass_index.py",
            "tests/test_precursor_modifications_and_labels.py",
            "tests/test_unique_observed_peak_count.py",
            "tests/test_unresolved_total_candidate.py",
        ]
        pytest_bin = "/data/hyxiang/anaconda3/envs/software/bin/pytest"
        if not Path(pytest_bin).exists():
            pytest_bin = "pytest"

        cmd = [pytest_bin, "-v"] + active_test_files
        print(f"Running pytest baseline: {' '.join(cmd)}")
        res = subprocess.run(cmd, cwd=str(ROOT_DIR), capture_output=True, text=True)
        
        pytest_txt_path = BASELINE_DIR / "pytest_before.txt"
        pytest_tmp = BASELINE_DIR / "pytest_before.txt.tmp"
        with open(pytest_tmp, "w", encoding="utf-8") as f:
            f.write(f"COMMAND: {' '.join(cmd)}\n")
            f.write(f"EXIT_CODE: {res.returncode}\n\n")
            f.write("=== STDOUT ===\n")
            f.write(res.stdout)
            f.write("\n=== STDERR ===\n")
            f.write(res.stderr)
            f.flush()
            os.fsync(f.fileno())
        pytest_tmp.replace(pytest_txt_path)

    device_name = torch_info["devices"][0] if torch_info["devices"] else "None"
    return {
        "python_version": sys.version.split()[0],
        "torch_version": torch.__version__,
        "cuda_available": torch_info["cuda_available"],
        "device_name": device_name,
        "library_sha256": lib_sha,
        "overall_ok": target_lib.exists(),
    }


if __name__ == "__main__":
    run_doctor()
