"""Private loopback RPC owned by the desktop host, with no user-managed port."""
from __future__ import annotations

import argparse
from functools import partial
import hmac
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import secrets
import signal
import sys
import threading

from ..config import Settings
from .service import AnalysisService
from .store import atomic_json, encode
from .scheduler import Scheduler

OPERATIONS = {"register_inputs", "projects", "identify_ms2", "submit_analysis", "get_job", "jobs", "control_job",
    "query_results", "get_feature", "get_trace", "compare_candidates", "audit_review", "bind_selection",
    "get_selection", "import_results", "export_result", "build_plot", "list_results",'render_review','list_reviews',
    'queue_review','pending_reviews','control_pending_review','project_summary','build_project_plot','submit_saved_spectrum',
    'bind_analysis_inputs','submit_current_analysis','method_defaults','inspect_inputs','preview_analysis',
    'register_rule_library','list_rule_libraries','rule_catalog','preview_rule_selection','list_rule_profiles',
    'save_rule_profile','delete_rule_profile','export_rule_profile','import_rule_profile','compare_rule_libraries','result_method'}
OPERATIONS.update({'get_evidence_profile','inspect_mixture','submit_deconvolution'})
OPERATIONS.add('pc_method_review')
OPERATIONS.add('pc_family_audit')
OPERATIONS.add('pc_agent_plan')
OPERATIONS.add('pc_native_check')
OPERATIONS.add('pe_method_review')
OPERATIONS.add('pe_agent_plan')
OPERATIONS.add('pe_native_check')
OPERATIONS.add('pg_method_review')
OPERATIONS.add('pg_agent_plan')
OPERATIONS.add('pg_native_check')
OPERATIONS.add('pa_method_review')
OPERATIONS.add('pa_agent_plan')
OPERATIONS.add('pa_native_check')
OPERATIONS.update({'create_custom_rule', 'delete_custom_rule', 'list_custom_rules'})


def acquire_lock(root):
    lock = open(root / ".service.lock", "a+b")
    if os.name == "nt":
        import msvcrt
        lock.seek(0); lock.write(b"0"); lock.flush(); lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
    else:
        import fcntl
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    return lock

class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    def log_message(self, format, *args):
        pass  # RPC metadata never includes credential-bearing headers in a log.

    def reply(self, code, value):
        data = encode(value).encode("utf8")
        self.send_response(code); self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data))); self.send_header("Cache-Control", "no-store")
        self.end_headers(); self.wfile.write(data)

    def admitted(self):
        token = self.headers.get("Authorization", "")
        if not hmac.compare_digest(token, "Bearer " + self.server.token):
            self.close_connection=True
            self.reply(401, {"error": {"code": "LOCAL_AUTH_REQUIRED", "message": "local host authentication required"}})
            return False
        return True

    def do_GET(self):
        if not self.admitted(): return
        if self.path == "/health": return self.reply(200, {"ready": True, "protocol_version": 1, "model_calls": 0,
            'library_path':str(self.server.service.settings.library_path.resolve()),'workspace':str(self.server.service.store.root)})
        if self.path.startswith(("/asset/", "/assets/", "/lipidexplorer/assets/")):
            try:
                asset_id = self.path.split("?")[0].rstrip("/").split("/")[-1]
                asset = self.server.service.asset(asset_id); path = Path(asset["path"])
                stream=path.open('rb')
            except Exception as exc:
                return self.reply(404, {'error':{'code':'ASSET_UNAVAILABLE','message':str(exc)}})
            with stream:
                self.send_response(200); self.send_header("Content-Type", asset["media_type"])
                self.send_header("Content-Length", str(path.stat().st_size)); self.send_header("Cache-Control", "no-store")
                self.send_header("Content-Disposition", f'attachment; filename="{path.name}"')
                self.end_headers()
                try:
                    while data := stream.read(1024 * 1024): self.wfile.write(data)
                except (BrokenPipeError,ConnectionResetError): self.close_connection=True
            return
        self.reply(404, {"error": {"code": "NOT_FOUND", "message": "unknown operation"}})

    def do_POST(self):
        if not self.admitted(): return
        if self.path != "/rpc": return self.reply(404, {"error": {"code": "NOT_FOUND", "message": "unknown operation"}})
        try:
            length = int(self.headers.get("Content-Length", "0"))
            if not 0 < length <= self.server.service.settings.max_input_bytes: raise ValueError("RPC input size out of range")
            request = json.loads(self.rfile.read(length))
            method = request["method"]
            if method not in OPERATIONS: raise ValueError("unknown domain operation")
            result = getattr(self.server.service, method)(**request.get("params", {}))
            self.reply(200, {"result": result})
        except Exception as exc:
            self.reply(400, {"error": {"code": getattr(exc, "code", "INVALID_REQUEST"), "message": str(exc)}})

def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument("--root"); args = parser.parse_args()
    settings = Settings.from_env(); service = AnalysisService(settings, args.root)
    try: lock = acquire_lock(service.store.root)
    except OSError: raise SystemExit("A scientific service already owns this workspace")
    endpoint = service.store.root / "service.json"
    token = secrets.token_urlsafe(48)
    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    server.daemon_threads = True; server.token = token; server.service = service
    scheduler = Scheduler(service); scheduler.start()
    atomic_json(endpoint, {"url": f"http://127.0.0.1:{server.server_port}", "token": token, "pid": os.getpid(), "protocol_version": 1})
    if os.name != "nt": endpoint.chmod(0o600)
    def stop(signum, frame):
        threading.Thread(target=server.shutdown, daemon=True).start()
    signal.signal(signal.SIGTERM, stop); signal.signal(signal.SIGINT, stop)
    print(encode({"ready": True, "endpoint_file": str(endpoint)}), flush=True)
    try: server.serve_forever(poll_interval=.3)
    finally:
        scheduler.close(); server.server_close(); endpoint.unlink(missing_ok=True); lock.close()

if __name__ == "__main__": main()
