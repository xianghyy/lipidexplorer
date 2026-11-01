"""Durable task/index storage; scientific arrays remain in atomic snapshots."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import sqlite3
import tempfile
from contextlib import contextmanager
from datetime import datetime, timezone
from uuid import uuid4

def now():
    return datetime.now(timezone.utc).isoformat()

TERMINAL_STATES = ('completed', 'partial', 'failed', 'cancelled', 'interrupted', 'awaiting_input')

def identifier(prefix):
    return f"{prefix}_{uuid4().hex}"

def encode(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":"))

def atomic_json(path: Path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=".", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf8") as stream:
            stream.write(encode(value)); stream.flush(); os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary): os.unlink(temporary)

class AnalysisStore:
    def __init__(self, root):
        self.root = Path(root).expanduser().resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        self.database = self.root / "analysis.sqlite3"
        with self.connection() as db:
            db.executescript("""
            PRAGMA journal_mode=WAL;
            CREATE TABLE IF NOT EXISTS schema_version(version INTEGER NOT NULL);
            INSERT INTO schema_version SELECT 1 WHERE NOT EXISTS(SELECT 1 FROM schema_version);
            CREATE TABLE IF NOT EXISTS projects(id TEXT PRIMARY KEY, name TEXT NOT NULL, created TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS inputs(id TEXT PRIMARY KEY, path TEXT UNIQUE NOT NULL, data TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS jobs(id TEXT PRIMARY KEY, project TEXT NOT NULL, kind TEXT NOT NULL,
              state TEXT NOT NULL, created TEXT NOT NULL, updated TEXT NOT NULL, request TEXT NOT NULL,
              progress TEXT NOT NULL DEFAULT '{}', error TEXT, results TEXT NOT NULL DEFAULT '[]',
              idempotency TEXT UNIQUE, cancel_requested INTEGER NOT NULL DEFAULT 0, pid INTEGER,
              started TEXT, finished TEXT);
            CREATE TABLE IF NOT EXISTS packages(id TEXT NOT NULL, project TEXT NOT NULL, job TEXT NOT NULL,
              name TEXT NOT NULL, path TEXT NOT NULL, sha TEXT NOT NULL, summary TEXT NOT NULL,
              PRIMARY KEY(project,id), UNIQUE(project, sha));
            CREATE TABLE IF NOT EXISTS features(id TEXT NOT NULL, project TEXT NOT NULL, job TEXT NOT NULL,
              package TEXT NOT NULL, sample TEXT, rt REAL, mz REAL, area REAL, height REAL, score REAL,
              status TEXT NOT NULL, class_key TEXT, name TEXT, tags TEXT NOT NULL, data TEXT NOT NULL,
              PRIMARY KEY(project,id));
            CREATE INDEX IF NOT EXISTS features_project ON features(project, rt, id);
            CREATE INDEX IF NOT EXISTS features_package ON features(package);
            CREATE TABLE IF NOT EXISTS queries(id TEXT PRIMARY KEY, request TEXT NOT NULL, created TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS artifacts(id TEXT PRIMARY KEY, job TEXT, path TEXT NOT NULL,
              media_type TEXT NOT NULL, data TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS selections(session TEXT PRIMARY KEY, data TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS submissions(key TEXT PRIMARY KEY, request TEXT NOT NULL, response TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS candidate_profiles(id TEXT NOT NULL, project TEXT NOT NULL, feature TEXT NOT NULL,
              spectrum TEXT NOT NULL, class_key TEXT, rank INTEGER NOT NULL, tags TEXT NOT NULL, roles TEXT NOT NULL,
              PRIMARY KEY(project,id));
            CREATE INDEX IF NOT EXISTS profiles_feature ON candidate_profiles(project,feature,spectrum);
            CREATE TABLE IF NOT EXISTS quant_values(project TEXT NOT NULL, feature TEXT NOT NULL, sample TEXT NOT NULL,
              status TEXT NOT NULL, area REAL, height REAL, PRIMARY KEY(project,feature,sample));
            CREATE TABLE IF NOT EXISTS reviews(id TEXT PRIMARY KEY, project TEXT NOT NULL, result TEXT NOT NULL,
              feature TEXT NOT NULL, path TEXT NOT NULL, created TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS pending_reviews(id TEXT PRIMARY KEY, session TEXT NOT NULL, project TEXT NOT NULL,
              jobs TEXT NOT NULL, question TEXT NOT NULL, state TEXT NOT NULL DEFAULT 'pending');
            CREATE TABLE IF NOT EXISTS feature_summary_versions(project TEXT NOT NULL, package TEXT NOT NULL,
              version INTEGER NOT NULL, PRIMARY KEY(project,package));
            CREATE TABLE IF NOT EXISTS candidate_role_versions(project TEXT NOT NULL, package TEXT NOT NULL,
              version INTEGER NOT NULL, PRIMARY KEY(project,package));
            CREATE TABLE IF NOT EXISTS package_contexts(project TEXT NOT NULL, package TEXT NOT NULL,
              source_size INTEGER NOT NULL, source_mtime INTEGER NOT NULL, header TEXT NOT NULL, PRIMARY KEY(project,package));
            CREATE TABLE IF NOT EXISTS feature_packets(project TEXT NOT NULL, package TEXT NOT NULL,
              feature TEXT NOT NULL, payload BLOB NOT NULL, PRIMARY KEY(project,package,feature));
            CREATE TABLE IF NOT EXISTS trace_packets(project TEXT NOT NULL, package TEXT NOT NULL,
              trace TEXT NOT NULL, feature TEXT NOT NULL, PRIMARY KEY(project,package,trace));
            CREATE TABLE IF NOT EXISTS rule_libraries(sha TEXT PRIMARY KEY, data TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS rule_profiles(id TEXT NOT NULL, revision INTEGER NOT NULL,
              data TEXT NOT NULL, PRIMARY KEY(id,revision));
            CREATE TABLE IF NOT EXISTS rule_preferences(key TEXT PRIMARY KEY, data TEXT NOT NULL);
            """)
            if db.execute("SELECT version FROM schema_version").fetchone()[0] != 1:
                raise RuntimeError("unsupported analysis database version")
            # Additive migration: old tasks retain their recorded submission/update times.
            db.execute('BEGIN IMMEDIATE')
            columns = {row['name'] for row in db.execute('PRAGMA table_info(jobs)')}
            for column in ('started', 'finished'):
                if column not in columns:
                    db.execute(f'ALTER TABLE jobs ADD COLUMN {column} TEXT')

    @contextmanager
    def connection(self):
        db = sqlite3.connect(self.database, timeout=30)
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA busy_timeout=30000")
        try:
            with db: yield db
        finally: db.close()

    def directory(self, job_id):
        if not re.fullmatch(r"job_[a-f0-9]{32}", job_id):
            raise ValueError("invalid job_id")
        path = self.root / "jobs" / job_id
        path.mkdir(parents=True, exist_ok=True)
        return path

    def job(self, job_id):
        with self.connection() as db:
            row = db.execute("SELECT * FROM jobs WHERE id=?", (job_id,)).fetchone()
        if row is None: raise ValueError("unknown job_id")
        result = dict(row)
        for k in ("request", "progress", "results", "error"):
            result[k] = json.loads(result[k]) if result[k] else None
        result["job_id"] = result.pop("id"); result["project_id"] = result.pop("project")
        result.pop("idempotency", None)
        return result

    def update(self, job_id, state=None, progress=None, error=None, results=None):
        values = {"updated": now()}
        if state is not None: values["state"] = state
        if progress is not None: values["progress"] = encode(progress)
        if error is not None: values["error"] = encode(error)
        if results is not None: values["results"] = encode(results)
        timing = ''
        timing_values = ()
        if state == 'queued':
            timing = ',started=NULL,finished=NULL'
        elif state in TERMINAL_STATES:
            # Keep the completion time when later diagnostic/error updates arrive.
            timing = ',finished=COALESCE(finished,?)'
            timing_values = (values['updated'],)
        elif state is not None:
            # A retry may still have old timestamps if an older daemon queued it.
            timing = ",started=CASE WHEN state='queued' OR started IS NULL OR finished IS NOT NULL THEN ? ELSE started END,finished=NULL"
            timing_values = (values['updated'],)
        with self.connection() as db:
            db.execute("UPDATE jobs SET " + ",".join(k + "=?" for k in values) + timing + " WHERE id=?", (*values.values(), *timing_values, job_id))

    def cancelled(self, job_id):
        with self.connection() as db:
            row = db.execute("SELECT cancel_requested FROM jobs WHERE id=?", (job_id,)).fetchone()
        return bool(row and row[0])
