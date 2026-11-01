"""Deterministic scientific asset fingerprints; excludes annotations and labels."""
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def file_sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def engine_fingerprint():
    sources = sorted((PROJECT_ROOT / "LipidExplorer").glob("*.py"))
    sources += [Path(__file__).with_name(name) for name in
                ("exporter.py", "evidence.py", "fragment_chemistry.py", "provenance.py")]
    manifest = {str(p.relative_to(PROJECT_ROOT)): file_sha256(p) for p in sources}
    return hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()


def input_fingerprint(inp):
    data = asdict(inp)
    # Reference identity never participates in candidate generation or caching.
    data.pop("ground_truth", None)
    data.pop("extra_input", None)
    return hashlib.sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


def validate_evidence_contract(snapshot, library_sha256=None, engine_sha256=None):
    if library_sha256 and snapshot.library_sha256 != library_sha256:
        raise ValueError("Evidence rule-library fingerprint mismatch")
    if engine_sha256 and snapshot.engine_version != engine_sha256:
        raise ValueError("Evidence engine fingerprint mismatch")
    if snapshot.schema_version != "1.1.0":
        raise ValueError("Legacy evidence schema; rebuild evidence into a new directory")
    if not snapshot.effective_parameters.get("input_sha256"):
        raise ValueError("Evidence input fingerprint missing")
    for candidate in snapshot.materialized_candidates:
        for fragment in candidate.fragments:
            if fragment.generation_status in ("generated", "applicable"):
                if not fragment.semantics.get("features"):
                    raise ValueError("Frozen fragment semantics missing")
                features=fragment.semantics['features']
                if len(features)!=12 or not all(math.isfinite(float(v)) for v in features):
                    raise ValueError('Invalid frozen fragment features')
    return True
