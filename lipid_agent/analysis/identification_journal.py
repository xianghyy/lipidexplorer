"""One durable SQLite journal per computing process, with small IPC receipts."""
import os
from pathlib import Path
import sqlite3

from .checkpoints import dumps, loads


class IdentificationJournal:
    def __init__(self, directory):
        self.directory = Path(directory) / 'identifications'
        self.references = {}
        self.connections = {}
        self.refresh()

    def refresh(self):
        self.references.clear()
        for path in sorted(self.directory.glob('worker-*.sqlite3')):
            db = self.connection(path)
            for spec_id, key, successful, finished in db.execute('SELECT spectrum,key,successful,finished FROM records'):
                previous = self.references.get(spec_id)
                if previous is None or finished > previous[3]:
                    self.references[spec_id] = (path, key, bool(successful), finished)

    def connection(self, path):
        if path not in self.connections:
            self.connections[path] = sqlite3.connect(f'{path.as_uri()}?mode=ro', uri=True, timeout=30)
        return self.connections[path]

    def has(self, spec_id, key):
        ref = self.references.get(spec_id)
        return bool(ref and ref[1] == key and ref[2])

    def read(self, spec_id, key):
        ref = self.references.get(spec_id)
        if not ref or ref[1] != key:
            return None
        row = self.connection(ref[0]).execute('SELECT payload FROM records WHERE spectrum=? AND key=?', (spec_id, key)).fetchone()
        return loads(row[0]) if row else None

    def close(self):
        for db in self.connections.values():
            db.close()
        self.connections.clear()


_WRITER = None
_WRITER_PATH = None


def close_writer():
    global _WRITER, _WRITER_PATH
    if _WRITER is not None:
        _WRITER.close()
    _WRITER = None
    _WRITER_PATH = None


def save_record(directory, spec_id, key, saved):
    global _WRITER, _WRITER_PATH
    folder = Path(directory) / 'identifications'
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f'worker-{os.getpid()}.sqlite3'
    if _WRITER_PATH != path:
        if _WRITER is not None:
            _WRITER.close()
        _WRITER = sqlite3.connect(path, timeout=30)
        _WRITER.execute('PRAGMA journal_mode=WAL')
        _WRITER.execute('PRAGMA synchronous=FULL')
        _WRITER.execute('CREATE TABLE IF NOT EXISTS records(spectrum TEXT PRIMARY KEY,key TEXT NOT NULL,successful INTEGER NOT NULL,finished REAL NOT NULL,payload BLOB NOT NULL)')
        _WRITER.commit()
        _WRITER_PATH = path
    import time
    with _WRITER:
        _WRITER.execute('INSERT OR REPLACE INTO records VALUES(?,?,?,?,?)', (spec_id, key, int('error' not in saved), time.time(), dumps(saved)))
