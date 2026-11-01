"""Optional FastAPI facade over the same LipidService used by CLI/tools."""
from fastapi import FastAPI, HTTPException, Query
from .config import Settings
from .service import LipidService
from .tools.validate_library import validate_library

app=FastAPI(title='Lipidagent',version='0.1.0')
_service=None
def service():
 global _service
 if _service is None: _service=LipidService(Settings())
 return _service
@app.get('/v1/health')
def health(): return {'status':'ok','version':'0.1.0'}
@app.get('/v1/library/manifest')
def manifest(): return service().engine.validate()
@app.post('/v1/runs')
def create_run(request:dict):
 try: return service().identify_ms2(request)
 except Exception as e: raise HTTPException(status_code=400,detail={'status':'failed','message':str(e)})
@app.get('/v1/runs/{run_id}/results')
def results(run_id, detail: str = Query('summary', pattern='^(summary|full)$')):
 return service().get_view(run_id) if detail == 'summary' else service().get_result(run_id)
@app.get('/v1/runs/{run_id}/evidence')
def evidence(run_id, candidate_id: str | None = None, max_matches: int = Query(20, ge=1, le=100)):
 view = service().get_view(run_id)
 selected = candidate_id or (view.get('candidates') or [{}])[0].get('candidate_id')
 data = service().get_evidence(run_id)
 data['candidates'] = [c for c in data.get('candidates', []) if not selected or c.get('candidate_id') == selected]
 data['matches'] = [m for m in data.get('matches', []) if not selected or m.get('candidate_id') == selected]
 data['matches_truncated'] = len(data['matches']) > max_matches
 data['matches'] = data['matches'][:max_matches]
 return {'run_id': run_id, 'candidate_id': selected, 'evidence': data, 'identification_view': view}
@app.post('/v1/runs/{run_id}/compare')
def compare(run_id, request:dict): return service().compare(run_id,request.get('candidate_ids',[]))
@app.post('/v1/runs/{run_id}/explain')
def explain(run_id, request:dict):
 try: return service().explain(run_id, request.get('question','请解释结果'))
 except Exception as e: raise HTTPException(status_code=400,detail={'status':'failed','message':str(e)})
