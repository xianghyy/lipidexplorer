from dataclasses import dataclass
import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
WORKSPACE_ROOT = PROJECT_ROOT.parent

@dataclass(frozen=True)
class Settings:
    library_path: Path = WORKSPACE_ROOT / 'libraryadd.xml'
    runs_root: Path = PROJECT_ROOT / 'runs'
    timeout_seconds: int = 300
    max_batch_records: int = 100
    max_input_bytes: int = 20 * 1024 * 1024
    analysis_root: Path = PROJECT_ROOT / 'workspace'
    identification_workers: int = max(2, (os.cpu_count() or 4) - 2)
    compute_threads: int = max(1, max(2, (os.cpu_count() or 4) - 2) // 2)
    max_active_jobs: int = 1
    worker_memory_mb: int = 16384
    max_result_bytes: int = 1024 * 1024 * 1024
    result_cache_mb: int = 128
    fragment_review_path: Path | None = None
    pc_audit_apply: bool = False
    input_roots: tuple[Path, ...] = (PROJECT_ROOT / 'rawdata', PROJECT_ROOT / 'examples',
                                    WORKSPACE_ROOT / 'examples', WORKSPACE_ROOT / 'graph' / 'data')

    @classmethod
    def from_env(cls) -> 'Settings':
        """Build runtime settings from the environment used by MCP hosts."""
        defaults = cls()
        roots_value = os.environ.get('LIPID_INPUT_ROOTS')
        input_roots = defaults.input_roots
        if roots_value:
            input_roots = tuple(Path(item) for item in roots_value.split(os.pathsep) if item)
        from .calibrate import load_hardware_profile
        hw = load_hardware_profile()

        env_workers = os.environ.get('LIPID_IDENTIFICATION_WORKERS')
        if env_workers is not None and int(env_workers) > 0:
            ident_workers = min(max(1, int(env_workers)), hw['identification_workers'])
        else:
            ident_workers = hw['identification_workers']

        env_compute = os.environ.get('LIPID_COMPUTE_THREADS')
        if env_compute is not None and int(env_compute) > 0:
            comp_threads = min(max(1, int(env_compute)), max(1, ident_workers // 2))
        else:
            comp_threads = max(1, ident_workers // 2)

        def _calc_memory_mb():
            env_mem = os.environ.get('LIPID_WORKER_MEMORY_MB')
            if env_mem is not None and int(env_mem) > 0:
                return min(int(env_mem), hw['worker_memory_mb'])
            return hw['worker_memory_mb']

        return cls(
            library_path=Path(os.environ.get('LIPID_LIBRARY_PATH', defaults.library_path)),
            runs_root=Path(os.environ.get('LIPID_RUNS_ROOT', defaults.runs_root)),
            timeout_seconds=int(os.environ.get('LIPID_TIMEOUT_SECONDS', defaults.timeout_seconds)),
            max_batch_records=int(os.environ.get('LIPID_MAX_BATCH_RECORDS', defaults.max_batch_records)),
            max_input_bytes=int(os.environ.get('LIPID_MAX_INPUT_BYTES', defaults.max_input_bytes)),
            input_roots=input_roots,
            analysis_root=Path(os.environ.get('LIPID_ANALYSIS_ROOT', defaults.analysis_root)),
            compute_threads=comp_threads,
            identification_workers=ident_workers,
            max_active_jobs=max(1, int(os.environ.get('LIPID_MAX_ACTIVE_JOBS', defaults.max_active_jobs))),
            worker_memory_mb=_calc_memory_mb(),
            max_result_bytes=int(os.environ.get('LIPID_MAX_RESULT_BYTES', defaults.max_result_bytes)),
            result_cache_mb=max(0, min(8192, int(os.environ.get('LIPID_RESULT_CACHE_MB', hw.get('result_cache_mb', defaults.result_cache_mb))))),
            fragment_review_path=Path(os.environ['LIPID_FRAGMENT_REVIEW']) if os.environ.get('LIPID_FRAGMENT_REVIEW') else None,
            pc_audit_apply=os.environ.get('LIPID_PC_AUDIT_APPLY','').strip().lower() in {'1','true','yes','on'},
        )
