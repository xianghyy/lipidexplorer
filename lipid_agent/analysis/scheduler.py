"""Own worker processes and recover durable jobs after an application restart."""
from __future__ import annotations
import os
import signal
import subprocess
import sys
import threading
import time
import psutil

from .store import now
from .service import TERMINAL
from .runtime import numba_cache_directory

class Scheduler:
    def __init__(self, service):
        self.service = service; self.children = {}; self.cancel_times = {}
        self.stopping = threading.Event(); self.thread = None

    def start(self):
        store = self.service.store
        with store.connection() as db:
            previous = db.execute("SELECT id,pid FROM jobs WHERE state NOT IN ('queued','completed','partial','failed','cancelled','interrupted','awaiting_input')").fetchall()
        for row in previous:
            pid = row["pid"]
            if pid:
                # Check the full argv to avoid terminating a recycled PID.
                try:
                    process = psutil.Process(pid)
                    command = process.cmdline()
                    if "lipid_agent.analysis.worker" in command and row["id"] in command:
                        processes=process.children(recursive=True)+[process]
                        for member in processes:
                            try: member.terminate()
                            except psutil.NoSuchProcess: pass
                        _,live=psutil.wait_procs(processes,timeout=3)
                        for member in live:
                            try: member.kill()
                            except psutil.NoSuchProcess: pass
                        _,live=psutil.wait_procs(live,timeout=3)
                        if live: raise RuntimeError('Previous scientific worker could not be stopped; recovery cannot start duplicate work')
                except psutil.NoSuchProcess:
                    # An absent previous process is already quiescent.
                    pass
            store.update(row["id"], state="interrupted", error={"code": "APPLICATION_INTERRUPTED", "message": "上次运行中断；可从已完成阶段恢复。", "retryable": True})
        self.thread = threading.Thread(target=self.run, name="lipid-science-scheduler", daemon=True)
        self.thread.start()

    def environment(self):
        env = {k: v for k, v in os.environ.items() if not any(term in k.upper() for term in ("KEY", "SECRET", "TOKEN", "PASSWORD"))}
        settings = self.service.settings
        threads=max(1,settings.compute_threads//settings.max_active_jobs)
        workers=max(1,settings.identification_workers//settings.max_active_jobs)
        env.update(LIPID_ANALYSIS_ROOT=str(self.service.store.root), LIPID_LIBRARY_PATH=str(settings.library_path),
            LIPID_COMPUTE_THREADS=str(threads), LIPID_WORKER_MEMORY_MB=str(settings.worker_memory_mb),
            LIPID_MAX_RESULT_BYTES=str(settings.max_result_bytes), PYTHONUNBUFFERED="1")
        env['LIPID_IDENTIFICATION_WORKERS'] = str(workers)
        if settings.fragment_review_path: env["LIPID_FRAGMENT_REVIEW"] = str(settings.fragment_review_path)
        paths = [str(__import__('pathlib').Path(__file__).resolve().parents[2]), str(__import__('pathlib').Path(__file__).resolve().parents[3])]
        env["PYTHONPATH"] = os.pathsep.join(paths + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
        env["OMP_NUM_THREADS"] = str(threads); env["NUMBA_NUM_THREADS"]=str(threads); env["OPENBLAS_NUM_THREADS"] = "1"
        env["NUMBA_CACHE_DIR"] = str(numba_cache_directory(self.service.store.root))
        env["MPLCONFIGDIR"] = str(self.service.store.root / 'cache' / 'matplotlib')
        return env

    def terminate(self, job_id, state):
        child, log = self.children[job_id]
        if child.poll() is None:
            if os.name == "posix": os.killpg(child.pid, signal.SIGTERM)
            else:
                subprocess.run(["taskkill", "/PID", str(child.pid), "/T", "/F"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
            try: child.wait(timeout=5)
            except subprocess.TimeoutExpired:
                if os.name == "posix": os.killpg(child.pid, signal.SIGKILL)
                else: child.kill()
                child.wait()
        log.close()
        self.service.store.update(job_id, state=state)
        del self.children[job_id]

    def run(self):
        store = self.service.store
        while not self.stopping.wait(.4):
            try:
                for job_id, (child, log) in list(self.children.items()):
                    if child.poll() is not None:
                        log.close(); del self.children[job_id]
                        job = store.job(job_id)
                        if job["state"] not in TERMINAL:
                            store.update(job_id, state="cancelled" if job["cancel_requested"] else "failed", error={"code": "WORKER_EXITED", "exit_code": child.returncode, "message": "计算进程退出；日志与已完成快照已保留。"})
                    elif store.cancelled(job_id):
                        self.cancel_times.setdefault(job_id, time.monotonic())
                        if time.monotonic() - self.cancel_times[job_id] > 3: self.terminate(job_id, "cancelled")
                if self.service.settings.worker_memory_mb and self.children:
                    # Non-intrusive memory health observation; never terminate running user scientific analysis jobs.
                    measured = []
                    for jid, (process, _) in self.children.items():
                        try:
                            parent = psutil.Process(process.pid)
                            memory = parent.memory_info().rss + sum(p.memory_info().rss for p in parent.children(recursive=True))
                            measured.append((memory, jid))
                        except psutil.Error:
                            continue
                quota = min(self.service.settings.max_active_jobs,self.service.settings.compute_threads) - len(self.children)
                if quota <= 0: continue
                with store.connection() as db:
                    queued = db.execute("SELECT id FROM jobs WHERE state='queued' AND cancel_requested=0 ORDER BY created LIMIT ?", (quota,)).fetchall()
                    for row in queued:
                        timestamp = now()
                        db.execute("UPDATE jobs SET state='inspecting',started=?,finished=NULL,updated=? WHERE id=? AND state='queued'", (timestamp, timestamp, row["id"]))
                for row in queued:
                    job_id = row["id"]; log = open(store.directory(job_id) / "worker.log", "ab", buffering=0)
                    try:
                        child = subprocess.Popen([sys.executable, "-m", "lipid_agent.analysis.worker", job_id],
                            env=self.environment(), stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                            start_new_session=os.name == "posix", creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
                    except Exception as exc:
                        log.close(); store.update(job_id, state="failed", error={"code": "WORKER_START_FAILED", "message": str(exc)}); continue
                    self.children[job_id] = (child, log)
                    with store.connection() as db: db.execute("UPDATE jobs SET pid=? WHERE id=?", (child.pid, job_id))
            except Exception:
                import traceback
                traceback.print_exc(file=sys.stderr)
        for job_id in list(self.children): self.terminate(job_id, "interrupted")

    def close(self):
        self.stopping.set()
        if self.thread: self.thread.join()
