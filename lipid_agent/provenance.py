import hashlib
import json
import subprocess
from pathlib import Path


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def digest_json(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, ensure_ascii=False,
                                     allow_nan=False, separators=(',', ':')).encode()).hexdigest()


def engine_manifest(engine_root):
    root = Path(engine_root)
    try:
        commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=root.parent,
                                capture_output=True, text=True, timeout=5, check=True).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        commit = None
    sources = {p.name: sha256_file(p) for p in sorted(root.glob('*.py'))}
    return {'name': 'LipidExplorer', 'version': '0.1.0', 'git_commit': commit,
            'source_sha256': digest_json(sources), 'source_files': sources}
