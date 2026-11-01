from datetime import datetime, timezone
import json
from uuid import uuid4
from .schemas import normalize_payload, ToolResult
from .engine_adapter import LipidExplorerEngine
from .storage import RunStore
from .evidence import build_evidence
from .claims.confidence import classify_confidence
from .claims.review import audit_default_claims
from .views import build_identification_view
from .errors import AgentError

class LipidService:
    def __init__(self, settings):
        self.settings=settings; self.engine=LipidExplorerEngine(settings.library_path); self.store=RunStore(settings.runs_root)
    def identify_ms2(self, payload, session_id=None):
        if not isinstance(payload, dict):
            raise AgentError('INVALID_REQUEST', 'MS2 request must be a JSON object')
        try:
            payload_bytes = len(json.dumps(payload, ensure_ascii=False, allow_nan=False).encode('utf-8'))
        except (TypeError, ValueError) as exc:
            raise AgentError('INVALID_REQUEST', f'MS2 request is not lossless JSON: {exc}') from exc
        if payload_bytes > self.settings.max_input_bytes:
            raise AgentError('INPUT_TOO_LARGE', f'MS2 request exceeds {self.settings.max_input_bytes} bytes')
        record,config=normalize_payload(payload)
        engine=self.engine
        if config.rule_selection:
            from .analysis.service import AnalysisService
            management=AnalysisService(self.settings)
            engine=LipidExplorerEngine(management.rule_library_path(config.rule_selection.library_sha256))
            management.freeze_rule_selection(config.model_dump(),record)
        run_id='run_'+datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')+'_'+uuid4().hex[:8]
        request = dict(payload)
        if session_id:
            request['_runtime'] = {'session_id': session_id}
        self.store.create(run_id,request)
        result=engine.identify(record,config)
        rows=result.get('results',[])
        pc_audit = None
        if any(c.get('class_key') == 'PC' for c in rows):
            from .analysis.pc_pipeline import audit_native_result
            rows, pc_audit = audit_native_result(result, record, config, engine.validate(), engine.library_path)
            pc_audit['application']='applied' if self.settings.pc_audit_apply else 'shadow'
            if not self.settings.pc_audit_apply:
                rows=sorted(rows,key=lambda c:c['engine_rank'])
        if rows and len(rows) > 1 and (pc_audit is None or not self.settings.pc_audit_apply) and getattr(config, 'enable_arbitration', True):
            from .analysis.universal_arbitrator import arbitrate_open_candidate_list
            spectrum_dict = {
                'precursor_mz': float(record.precursor_mz),
                'charge': int(record.charge if record.charge is not None else (-1 if record.polarity == 'negative' else 1)),
                'polarity': str(record.polarity or 'positive'),
                'peaks': [[float(p.mz), float(p.intensity)] for p in record.ms2],
                'base_peak_intensity': max((float(p.intensity) for p in record.ms2), default=1000.0)
            }
            rows, _ = arbitrate_open_candidate_list(rows, spectrum_dict)
        for i,c in enumerate(rows):
            base_id=c.get('class_keyID') or f"{c.get('class_key')}|{c.get('name')}"
            adduct=c.get('adduct') or 'unknown-adduct'
            from .analysis.packages import stable_id
            c.setdefault('candidate_id',stable_id('candidate', run_id, (c.get('details') or {}).get('rule_local_index'), i, base_id, adduct))
            c.setdefault('engine_rank', c.get('rank', i+1))
            c['rank']=i+1
            c['raw_score']=c.get('final_score', c.get('score', 0))
            c['score']=c['raw_score']
            c['score_components']=((c.get('details') or {}).get('scoring') or {})
            c['confidence']=classify_confidence(c, rows[i+1].get('final_score') if i+1<len(rows) else None,len(record.ms2))
        if pc_audit is not None:
            self.store.write(run_id,'engine_result_original.json',result)
            self.store.write(run_id,'pc_audit.json',pc_audit)
            result = {**result, 'pc_audit': pc_audit}
        result['results']=rows; manifest=engine.validate(); evidence=build_evidence(run_id,record,result,manifest,session_id=session_id)
        claim_audit = {'run_id': run_id, 'claims': audit_default_claims(evidence)}
        normalized = {'record':record.model_dump(),'config':config.model_dump()}
        self.store.write(run_id,'normalized_request.json',normalized); self.store.write(run_id,'identification_result.json',result); self.store.write(run_id,'evidence_snapshot.json',evidence); self.store.write(run_id,'library_manifest.json',manifest); self.store.write(run_id,'claim_audit.json',claim_audit)
        view = build_identification_view(run_id, result, evidence, normalized['record'], normalized['config'])
        self.store.write(run_id, 'identification_view.json', view)
        out={'run_id':run_id,'status':'completed','result_ref':f'run://{run_id}/result','evidence_ref':f'run://{run_id}/evidence','candidate_count':len(rows),'identification_view':view,'version':'0.1.0'}
        if session_id:
            out['session_id'] = session_id
        return out
    def identify_batch(self, payloads, session_id=None):
        """Identify a bounded list of independent MS2 requests.

        Each item gets its own run and evidence snapshot. Batch responses stay
        bounded and contain views plus run references; images are generated on
        demand for a selected run to avoid attaching many images at once.
        """
        if not isinstance(payloads, list):
            raise AgentError('INVALID_BATCH', 'Batch input must be a list of MS2 request objects')
        if not payloads:
            raise AgentError('INVALID_BATCH', 'Batch input must contain at least one request')
        if len(payloads) > self.settings.max_batch_records:
            raise AgentError('BATCH_TOO_LARGE', f'Batch exceeds {self.settings.max_batch_records} records')
        results = []
        for index, payload in enumerate(payloads, start=1):
            try:
                result = self.identify_ms2(payload, session_id=session_id)
                results.append({
                    'index': index,
                    'status': 'completed',
                    'run_id': result['run_id'],
                    'candidate_count': result['candidate_count'],
                    'identification_view': result['identification_view'],
                })
            except Exception as exc:
                results.append({
                    'index': index,
                    'status': 'failed',
                    'error_code': getattr(exc, 'code', 'INVALID_REQUEST'),
                    'message': str(exc),
                })
        return {'status': 'completed', 'count': len(results), 'completed_count': sum(x['status'] == 'completed' for x in results), 'failed_count': sum(x['status'] == 'failed' for x in results), 'runs': results}

    def get_result(self,run_id): return self.store.read(run_id,'identification_result.json')
    def get_evidence(self,run_id): return self.store.read(run_id,'evidence_snapshot.json')
    def get_normalized_request(self,run_id): return self.store.read(run_id,'normalized_request.json')
    def get_view(self,run_id):
        try:
            return self.store.read(run_id,'identification_view.json')
        except AgentError as exc:
            if exc.code != 'RUN_FILE_NOT_FOUND':
                raise
            normalized = self.get_normalized_request(run_id)
            view = build_identification_view(
                run_id,
                self.get_result(run_id),
                self.get_evidence(run_id),
                normalized.get('record', {}),
                normalized.get('config', {}),
            )
            self.store.write(run_id, 'identification_view.json', view)
            return view
    def get_manifest(self,run_id): return self.store.read(run_id,'library_manifest.json')
    def get_claim_audit(self,run_id): return self.store.read(run_id,'claim_audit.json')
    def plot_ms2(self, run_id, **options):
        from .plotting.ms2 import render_ms2_plot
        return render_ms2_plot(
            run_id,
            self.get_normalized_request(run_id),
            self.get_view(run_id),
            self.get_evidence(run_id),
            self.store.run_dir(run_id) / 'plots',
            **options,
        )
    def list_plots(self, run_id):
        from .plotting.ms2 import list_plot_artifacts
        return list_plot_artifacts(self.store.run_dir(run_id) / 'plots')
    def compare(self,run_id,candidate_ids): return self.engine.compare(self.get_result(run_id),candidate_ids)
    def explain(self, run_id, question, adapter=None):
        from .explain import explain_result
        view = self.get_view(run_id)
        candidate_id = (view.get('candidates') or [{}])[0].get('candidate_id')
        evidence = self.get_evidence(run_id)
        evidence = {
            **evidence,
            'matches': [m for m in evidence.get('matches', []) if m.get('candidate_id') == candidate_id][:20],
        }
        context = explain_result(view, evidence, question)
        if adapter is None:
            from .model_adapter import DieqiyunAdapter
            adapter=DieqiyunAdapter()
        answer=adapter.explain(question,context)
        self.store.write(run_id,'explanation.json',answer)
        return answer
