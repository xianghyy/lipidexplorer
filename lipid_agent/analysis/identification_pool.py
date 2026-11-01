"""Reuse one engine per process; parallelize spectra without nested rule pools."""
from concurrent.futures import ProcessPoolExecutor, FIRST_COMPLETED, wait
import json
import multiprocessing
import os
import time
from pathlib import Path

from ..provenance import digest_json
from .store import atomic_json
from .identification_journal import IdentificationJournal, save_record

_ENGINE = None
_ENGINE_QOS = None


def initialize_engine(library):
    global _ENGINE, _ENGINE_QOS
    # Each process scores one spectrum. Keep native library threads inside it
    # at one so the requested worker count remains the actual CPU concurrency.
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['NUMBA_NUM_THREADS'] = '1'
    from .runtime import configure_compute_qos
    _ENGINE_QOS = configure_compute_qos()
    from ..engine_adapter import LipidExplorerEngine
    _ENGINE = LipidExplorerEngine(library)


def identify_payload(payload):
    from ..schemas import normalize_payload
    record, config = normalize_payload(payload)
    return _ENGINE.identify(record, config)


def identify_to_checkpoint(payload, cached, key):
    """Persist in the computing process; return no scientific arrays over IPC.

    The parent assembles from these same atomic checkpoints in native order.
    This matches the website's worker-side result writing and avoids copying
    every full rule/match dictionary through the process pipe and parent heap.
    """
    started=time.perf_counter();cpu=time.process_time()
    try:
        saved={'key':key,'result':identify_payload(payload)}
    except Exception as exc:
        saved={'key':key,'error':str(exc)}
    saved['timing']={'identification_seconds':time.perf_counter()-started,
        'cpu_seconds':time.process_time()-cpu,'pid':os.getpid()}
    atomic_json(Path(cached),saved)
    return {'persisted':True}


def read_checkpoint(path, key):
    if not Path(path).is_file():
        return None
    saved = json.loads(Path(path).read_text(encoding='utf8'))
    return saved if saved.get('key') == key else None


def identify_to_journal(payload, directory, spec_id, key):
    started = time.perf_counter(); cpu = time.process_time()
    try:
        saved = {'key': key, 'result': identify_payload(payload)}
    except Exception as exc:
        saved = {'key': key, 'error': str(exc)}
    saved['timing'] = {'identification_seconds': time.perf_counter()-started,
        'cpu_seconds': time.process_time()-cpu, 'pid': os.getpid()}
    saved['timing']['compute_qos'] = _ENGINE_QOS
    save_record(directory, spec_id, key, saved)
    return {'persisted': True}


def identify_pending(tasks, *, library, workers, identity, directory, check_cancel, progress):
    """Persist completed futures promptly with at most 2 * workers in flight.

    Package construction later follows native feature order, so completion
    order cannot change scientific IDs, rankings or evidence associations.
    """
    tasks = iter(tasks)
    completed = 0
    journal = IdentificationJournal(directory)
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
                             initializer=initialize_engine, initargs=(str(library),)) as pool:
        pending = {}
        exhausted = False
        while pending or not exhausted:
            check_cancel()
            while not exhausted and len(pending) < workers * 2:
                try:
                    spec_id, payload = next(tasks)
                except StopIteration:
                    exhausted = True
                    break
                key = digest_json({'identity': identity, 'spectrum': payload})
                if journal.has(spec_id, key):
                    completed += 1
                    progress(completed)
                    continue
                pending[pool.submit(identify_to_journal, payload, str(directory), spec_id, key)] = (spec_id, key)
            if not pending:
                continue
            done, _ = wait(pending, timeout=.25, return_when=FIRST_COMPLETED)
            for future in done:
                spec_id, key = pending.pop(future)
                try:
                    future.result()
                except Exception as exc:
                    save_record(directory, spec_id, key, {'key': key, 'error': str(exc)})
                completed += 1
                progress(completed)
    journal.close()
    return completed
