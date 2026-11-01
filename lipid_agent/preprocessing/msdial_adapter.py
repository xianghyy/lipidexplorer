from pathlib import Path
from .base import PreprocessingAdapter
from ..errors import AgentError
class MSdialAdapter(PreprocessingAdapter):
 def __init__(self, executable=None, timeout_seconds=3600): self.executable=executable; self.timeout_seconds=timeout_seconds
 def inspect(self,path):
  p=Path(path)
  if not p.exists(): raise AgentError('FILE_NOT_FOUND',str(p))
  return {'path':str(p.resolve()),'suffix':p.suffix.lower(),'size':p.stat().st_size}
 def prepare_single(self,path,config):
  raise AgentError('MSDIAL_NOT_CONFIGURED','Configure a fixed MS-DIAL executable before preprocessing')
 def parse_result(self,output_dir): return []
