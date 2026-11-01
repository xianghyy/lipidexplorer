from pathlib import Path
from .errors import AgentError

class PathPolicy:
    def __init__(self, roots):
        self.roots = tuple(Path(p).resolve() for p in roots)

    def check(self, path, must_exist=True):
        resolved = Path(path).expanduser().resolve()
        if not any(resolved == r or r in resolved.parents for r in self.roots):
            raise AgentError('PATH_DENIED', f'Path outside configured roots: {resolved}')
        if must_exist and not resolved.exists():
            raise AgentError('FILE_NOT_FOUND', str(resolved))
        return resolved
