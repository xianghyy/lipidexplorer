import json, os, re, tempfile
from pathlib import Path
from .errors import AgentError

class RunStore:
    _RUN_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")

    def __init__(self, root): self.root = Path(root); self.root.mkdir(parents=True, exist_ok=True)
    def run_dir(self, run_id):
        if not isinstance(run_id, str) or not self._RUN_ID.fullmatch(run_id):
            raise AgentError('INVALID_RUN_ID', 'run_id contains unsupported path characters')
        return self.root / run_id
    def create(self, run_id, request):
        d=self.run_dir(run_id); d.mkdir(parents=True, exist_ok=False); self.write(run_id,'request.json',request); return d
    def write(self, run_id, name, value):
        d=self.run_dir(run_id); d.mkdir(parents=True, exist_ok=True); target=d/name
        fd,tmp=tempfile.mkstemp(prefix=f'.{target.name}.', dir=d)
        try:
            with os.fdopen(fd,'w',encoding='utf-8') as f: json.dump(value,f,ensure_ascii=False,indent=2,allow_nan=False); f.flush(); os.fsync(f.fileno())
            os.replace(tmp,target)
        finally:
            if os.path.exists(tmp): os.unlink(tmp)
        return target
    def read(self,run_id,name):
        p=self.run_dir(run_id)/name
        if not p.exists(): raise AgentError('RUN_FILE_NOT_FOUND',str(p))
        return json.loads(p.read_text(encoding='utf-8'))
