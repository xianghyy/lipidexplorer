from pathlib import Path
import json

def identify_batch(service,input_dir):
 files=sorted(Path(input_dir).glob('*.json')); out=[]
 for p in files:
  try: out.append(service.identify_ms2(json.loads(p.read_text(encoding='utf-8'))))
  except Exception as e: out.append({'status':'failed','file':str(p),'message':str(e)})
 return {'status':'completed','count':len(out),'runs':out}
