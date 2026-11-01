"""Public scientific operations; no method here calls a language model."""
from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import shutil
from collections import OrderedDict, Counter
from threading import RLock
import struct
import re

from .contracts import AnalysisRequest, Query, resolve_options, normalize_direct
from .store import AnalysisStore, identifier, now, encode, atomic_json
from .packages import read_package, stable_id
from .semantics import compare, validate_review, validated_candidate_roles
from .outputs import prepare_output_directory
from .rule_management import RuleManagement
from .evidence_service import EvidenceService

TERMINAL = {"completed", "partial", "failed", "cancelled", "interrupted", "awaiting_input"}
_NATIVE_IMPORT_LOCK=RLock()

def native_types():
    """Serialize the first cyclic native imports across concurrent desktop requests."""
    with _NATIVE_IMPORT_LOCK:
        from LipidExplorer.dataprocess.prossmzml.contracts import MzmlProcessingOptions
        from LipidExplorer.dataprocess.align.contracts import MzmlAlignmentOptions
        from LipidExplorer.dataprocess.align.native import _detect_file_polarity
    return MzmlProcessingOptions, MzmlAlignmentOptions, _detect_file_polarity

class AnalysisService(RuleManagement, EvidenceService):
    def __init__(self, settings, root=None):
        self.settings = settings
        self.store = AnalysisStore(root or settings.analysis_root)
        self._packages = OrderedDict()
        self._package_lock = RLock()
        self._summary_lock = RLock()
        self._cache_budget = settings.result_cache_mb * 1024 * 1024
        self.initialize_rule_management()

    def project_summary(self, project_id):
        with self.store.connection() as db:
            project=db.execute('SELECT name FROM projects WHERE id=?',(project_id,)).fetchone()
            if not project: raise ValueError('unknown project_id')
            summaries=[json.loads(r[0]) for r in db.execute('SELECT summary FROM packages WHERE project=?',(project_id,))]
            states={r[0]:r[1] for r in db.execute('SELECT status,COUNT(*) FROM features WHERE project=? GROUP BY status',(project_id,))}
            quant={r[0]:r[1] for r in db.execute('SELECT status,COUNT(*) FROM quant_values WHERE project=? GROUP BY status',(project_id,))}
            jobs={r[0]:r[1] for r in db.execute('SELECT state,COUNT(*) FROM jobs WHERE project=? GROUP BY state',(project_id,))}
        return {'project_id':project_id,'name':project[0],'result_count':len(summaries),
            'feature_count':sum(states.values()),'feature_status':states,'quant_status':quant,'job_status':jobs,
            'spectrum_count':sum(s.get('spectrum_count',0) for s in summaries),
            'candidate_count':sum(s.get('candidate_count',0) for s in summaries),
            'counting_note':'统计已保存结果中的特征；重新计算版本也单独计数，有候选不等于结构确认。','model_calls':0}

    def register_inputs(self, paths, *, recursive=False, kind="auto"):
        """Trusted desktop registration only; Agent tools accept the resulting IDs."""
        if not isinstance(paths, list) or not paths: raise ValueError("select files or a directory")
        if kind not in ("auto", "mzml", "results",'reference'): raise ValueError("unknown input kind")
        files = []; folder_files = set()
        for value in paths:
            path = Path(value).expanduser().resolve(strict=True)
            if path.is_dir():
                selected=sorted((p for p in (path.rglob("*") if recursive else path.iterdir()) if p.is_file()), key=lambda p: str(p).casefold())
                files.extend(selected);folder_files.update(selected)
            elif path.is_file(): files.append(path)
        accepted = []
        for path in dict.fromkeys(files):
            is_mzml = path.suffix.lower() == ".mzml"
            is_result = path.name.lower().endswith(('.json.gz', '.ruleweb.json', '.lipidexplorer.json', '.zip', '.gz')) or (path.suffix.lower()=='.json' and (kind=='results' or path.name.lower().startswith('lipidexplorer_')))
            if is_result and path in folder_files and path.suffix.lower()=='.json' and not path.name.lower().startswith('lipidexplorer_') and not path.name.lower().endswith(('.ruleweb.json','.lipidexplorer.json')):
                with path.open('rb') as stream: prefix=stream.read(64*1024)
                is_result=bool(re.search(rb'"format"\s*:\s*"(?:lipidexplorer_result|ruleweb_result)"',prefix))
            is_reference=path.suffix.lower()=='.msp'
            if not ((kind in ("auto", "mzml") and is_mzml) or (kind in ("auto", "results") and is_result) or (kind in ('auto','reference') and is_reference)): continue
            stat = path.stat()
            data = {"path": str(path), "name": path.name, "size": stat.st_size, "mtime_ns": stat.st_mtime_ns,
                "kind": "mzml" if is_mzml else 'reference' if is_reference else "result", "sha256": None}
            with self.store.connection() as db:
                old = db.execute("SELECT id,data FROM inputs WHERE path=?", (str(path),)).fetchone()
                file_id = old["id"] if old else identifier("file")
                if old and json.loads(old["data"]).get("mtime_ns") == stat.st_mtime_ns and json.loads(old["data"]).get("size") == stat.st_size:
                    data["sha256"] = json.loads(old["data"]).get("sha256")
                db.execute("INSERT INTO inputs VALUES(?,?,?) ON CONFLICT(path) DO UPDATE SET data=excluded.data", (file_id, str(path), encode(data)))
            accepted.append({"file_id": file_id, **data})
        if not accepted: raise ValueError("未找到支持的 mzML、JSON.gz 或 JSON 结果文件。")
        return {"inputs": accepted}

    def inputs(self, file_ids):
        result = []
        with self.store.connection() as db:
            for file_id in file_ids:
                row = db.execute("SELECT data FROM inputs WHERE id=?", (file_id,)).fetchone()
                if not row: raise ValueError("unknown registered file_id")
                result.append({"file_id": file_id, **json.loads(row[0])})
        return result

    def inspect_inputs(self, file_ids):
        """Read registered mzML polarity without decoding spectra or changing source files."""
        _, _, _detect_file_polarity=native_types()
        inputs = self.inputs(file_ids)
        for item in inputs:
            path = Path(item['path']); stat = path.stat()
            if stat.st_size != item['size'] or stat.st_mtime_ns != item['mtime_ns']:
                raise ValueError('input changed since registration; select it again')
            if item['kind'] == 'mzml':
                item['metadata'] = {'ion_mode': _detect_file_polarity(path) or 'Unknown'}
        return {'inputs': inputs}

    def method_defaults(self):
        """Expose authoritative scientific defaults and the desktop computation quota."""
        MzmlProcessingOptions, MzmlAlignmentOptions, _=native_types()
        from ..schemas import IdentificationConfig
        return {'processing': asdict(MzmlProcessingOptions()),
                'alignment': asdict(MzmlAlignmentOptions(legacy_file_order=False)),
                'identification': IdentificationConfig().model_dump(),
                'resources': {'compute_threads': self.settings.compute_threads,
                              'identification_workers': self.settings.identification_workers,
                              'active_jobs': self.settings.max_active_jobs}}

    def preview_analysis(self, request):
        """Validate a method before creating projects or scheduling work."""
        resolved = AnalysisRequest.model_validate(request)
        prepare_output_directory(resolved.output_directory)
        inputs = self.inputs(resolved.file_ids)
        if any(item['kind'] != 'mzml' for item in inputs):
            raise ValueError('analysis inputs must be registered mzML files')
        request={**resolved.model_dump(), 'project_id': resolved.project_id or 'preview'}
        if resolved.mode=='mzml_independent':
            methods=[self.resolve_method({**request,'samples':[s for s in request['samples'] if s['file_id']==item['file_id']]},[item]) for item in inputs]
            method={**methods[0], 'missing':sorted({field for method in methods for field in method['missing']})}
        else:
            methods=[];method=self.resolve_method(request,inputs)
        return {'method': method, 'per_file_methods':methods, 'inputs': inputs,
                'job_count': len(inputs) if resolved.mode == 'mzml_independent' else 1}

    def create_project(self, name):
        project = identifier("project")
        with self.store.connection() as db: db.execute("INSERT INTO projects VALUES(?,?,?)", (project, name, now()))
        return project

    def projects(self):
        with self.store.connection() as db:
            rows = db.execute("SELECT p.*, (SELECT COUNT(*) FROM features f WHERE f.project=p.id) feature_count FROM projects p ORDER BY created DESC").fetchall()
        return {"projects": [dict(r) for r in rows]}

    def submit_analysis(self, request):
        resolved = AnalysisRequest.model_validate(request)
        # Snapshot the library and selection before a task enters the queue.
        if resolved.mode=='ms2_direct':
            record,config=normalize_direct(resolved.spectrum,resolved.identification)
            resolved.identification=self.freeze_rule_selection(config.model_dump(),record)
        else:
            from ..schemas import IdentificationConfig
            resolved.identification=self.freeze_rule_selection(IdentificationConfig.model_validate(resolved.identification).model_dump())
        output_directory = prepare_output_directory(resolved.output_directory)
        if output_directory is not None: resolved.output_directory = str(output_directory)
        if resolved.source_selection:
            if resolved.mode!='ms2_direct': raise ValueError('saved spectrum references apply only to direct re-identification')
            source=self._saved_spectrum(**resolved.source_selection)
            expected={k:v for k,v in source.items() if k not in ('spectrum_id','feature_id','candidate_ids','sample_id','is_primary','input_provided')}
            # Only the persisted precursor and observations can establish this source reference.
            actual,_=normalize_direct(resolved.spectrum,resolved.identification)
            if actual.precursor_mz!=source['precursor_mz'] or [p.model_dump() for p in actual.ms2]!=expected['peaks']:
                raise ValueError('re-identification observations differ from the saved source')
        registered = self.inputs(resolved.file_ids)
        if any(item['kind'] != 'mzml' for item in registered): raise ValueError('analysis inputs must be registered mzML files')
        if resolved.identification.get('rule_selection'):
            # All clients receive the same input-specific compatibility check.
            self.preview_analysis(resolved.model_dump())
        # Independent files receive individual jobs, so failure never loses other files.
        subsets = [[fid] for fid in resolved.file_ids] if resolved.mode == "mzml_independent" else [resolved.file_ids]
        jobs = []
        with self.store.connection() as db:
            db.execute('BEGIN IMMEDIATE')
            if resolved.idempotency_key:
                old = db.execute('SELECT request,response FROM submissions WHERE key=?', (resolved.idempotency_key,)).fetchone()
                if old:
                    if AnalysisRequest.model_validate(json.loads(old['request'])).model_dump() != resolved.model_dump(): raise ValueError('idempotency key already belongs to a different request')
                    return json.loads(old['response'])
            project = resolved.project_id or identifier('project')
            if resolved.project_id:
                if not db.execute('SELECT id FROM projects WHERE id=?', (project,)).fetchone(): raise ValueError('unknown project_id')
            else: db.execute('INSERT INTO projects VALUES(?,?,?)', (project, resolved.name, now()))
            for i, subset in enumerate(subsets):
                job_id = identifier("job")
                data = resolved.model_dump(); data["project_id"] = project; data["file_ids"] = subset
                data["samples"] = [s for s in data["samples"] if s["file_id"] in subset]
                db.execute("INSERT INTO jobs(id,project,kind,state,created,updated,request,idempotency) VALUES(?,?,?,?,?,?,?,?)",
                    (job_id, project, "analysis", "queued", now(), now(), encode(data), None))
                atomic_json(self.store.directory(job_id) / "request.json", data)
                jobs.append(job_id)
            response = {"project_id": project, "job_ids": jobs, "state": "queued", "model_calls": 0}
            if resolved.idempotency_key: db.execute('INSERT INTO submissions VALUES(?,?,?)', (resolved.idempotency_key,encode(resolved.model_dump()),encode(response)))
        return response

    def get_job(self, job_id):
        job = self.store.job(job_id)
        request=job.pop("request", None) or {}
        job['input_names']=[item['name'] for item in self.inputs(request.get('file_ids',[]))]
        job['name']=request.get('name', '')
        job['mode']=request.get('mode')
        job.pop("pid", None)
        return job

    def identify_ms2(self, request, project_id=None):
        """Wait in program code for a short spectrum, never ask the model to poll."""
        import time
        submitted = self.submit_analysis({"mode": "ms2_direct", "name": request.get('record_id', 'MS2'),
            "spectrum": request, "project_id": project_id})
        job_id = submitted['job_ids'][0]
        deadline = time.monotonic() + min(90, self.settings.timeout_seconds)
        while time.monotonic() < deadline:
            job = self.get_job(job_id)
            if job['state'] in TERMINAL:
                if job['results']:
                    result_id = job['results'][0]['result_id']
                    package = self.package(result_id, submitted['project_id'])
                    detail = self.get_feature(package['features'][0]['feature_id'], submitted['project_id'], limit=20)
                    return {**submitted, 'state': job['state'], 'result_id': result_id,
                        'feature': detail['feature'], 'candidates': detail['candidates'][:5],
                        'matches': detail['matches'], 'fragment_annotations': detail['fragment_annotations'],
                        'plot': job['results'][0]['plot'],
                        'input_provided': package['spectra'][0].get('input_provided', {}) if package['spectra'] else {},
                        'limitations': ['排序和匹配不等于唯一结构确认；详细证据可按对象查询。']}
                return job
            time.sleep(.2)
        return {**submitted, 'state': 'running', 'message': '后台计算仍在运行，请在任务面板查看结果。'}

    def _saved_spectrum(self, project_id, result_id, feature_id, spectrum_id):
        package=self.package(result_id,project_id)
        source=next((s for s in package['spectra'] if s['spectrum_id']==spectrum_id and s['feature_id']==feature_id),None)
        if not source: raise ValueError('saved spectrum does not belong to the selected feature/result')
        return {**source,'peaks':[{'mz':p['mz'],'intensity':p['intensity']} for p in source['peaks']]}

    def submit_saved_spectrum(self, project_id, result_id, feature_id, spectrum_id, identification=None):
        source=self._saved_spectrum(project_id,result_id,feature_id,spectrum_id)
        spectrum={k:source.get(k) for k in ('precursor_mz','polarity','adduct','charge','collision_energy')}
        spectrum.update(record_id=spectrum_id,ms2=source['peaks'])
        reference=dict(project_id=project_id,result_id=result_id,feature_id=feature_id,spectrum_id=spectrum_id)
        return self.submit_analysis({'mode':'ms2_direct','name':'Re-identification '+spectrum_id[-8:],
            'project_id':project_id,'spectrum':spectrum,'identification':identification or {},'source_selection':reference})

    def jobs(self, project_id=None):
        with self.store.connection() as db:
            rows = db.execute("SELECT id FROM jobs" + (" WHERE project=?" if project_id else "") + " ORDER BY created DESC LIMIT 200", (project_id,) if project_id else ()).fetchall()
        return {"jobs": [self.get_job(r[0]) for r in rows]}

    def control_job(self, job_id, action, supplied=None):
        job = self.store.job(job_id)
        if action == "cancel":
            with self.store.connection() as db:
                db.execute("UPDATE jobs SET cancel_requested=1,updated=? WHERE id=?", (now(), job_id))
            if job["state"] == "queued": self.store.update(job_id, state="cancelled")
        elif action in ("retry", "resume"):
            if job["state"] not in TERMINAL - {"completed"}: raise ValueError("job is still running or already complete")
            request = job["request"]
            if supplied:
                if job['kind']!='analysis': raise ValueError('corrected scientific methods apply only to analysis jobs')
                if set(supplied) - {"processing", "alignment", "identification", "reference_sample_id"}: raise ValueError("unsupported corrected method fields")
                request.update(supplied)
            request.pop("idempotency_key", None)
            if supplied:
                # Changed scientific methods create a new analysis, never mutate old results.
                return self.submit_analysis(request)
            with self.store.connection() as db:
                db.execute("UPDATE jobs SET state='queued',cancel_requested=0,error=NULL,pid=NULL,started=NULL,finished=NULL,updated=? WHERE id=?", (now(), job_id))
        else: raise ValueError("action must be cancel, retry, or resume")
        return self.get_job(job_id)

    def resolve_method(self, request, inputs):
        MzmlProcessingOptions, MzmlAlignmentOptions, _detect_file_polarity=native_types()
        from ..schemas import IdentificationConfig, normalize_adduct
        native = resolve_options(MzmlProcessingOptions, request.get("processing", {}))
        alignment = resolve_options(MzmlAlignmentOptions, {"legacy_file_order": False, **request.get("alignment", {})})
        if alignment['msp_library_path']: raise ValueError('Register the optional MSP reference and use msp_library_file_id instead of a path')
        if request.get('msp_library_file_id'):
            reference=self.inputs([request['msp_library_file_id']])[0]
            if reference['kind']!='reference': raise ValueError('MSP input must be a registered reference')
            alignment['msp_library_path']=reference['path']
        identification = IdentificationConfig.model_validate(request.get("identification", {})).model_dump()
        identification['adduct']=normalize_adduct(identification.get('adduct'))
        identification=self.freeze_rule_selection(identification)
        if identification.get('precursor_search_tol_ppm') is None:
            identification['precursor_search_tol_ppm']=identification['precursor_tol_ppm']
        if request['mode'] == 'ms2_direct':
            record, config = normalize_direct(request['spectrum'],request.get('identification', {}))
            identification = config.model_dump()
            identification=self.freeze_rule_selection(identification,record)
            if identification.get('precursor_search_tol_ppm') is None:
                identification['precursor_search_tol_ppm']=identification['precursor_tol_ppm']
            return {'version':'1.0', 'identification':identification, 'processing':native, 'alignment':alignment,
                'sources':{'polarity':'user' if record.polarity or config.polarity else 'omitted','adduct':'user' if record.adduct or config.adduct else 'omitted'},
                'provided':{'spectrum':list(request['spectrum']),'identification':list(request.get('identification',{}))},
                'units':{'rt':'min','identification_tolerance':'ppm','product_threshold':'absolute_input_intensity'},
                'missing':[], 'resources':{'compute_threads':1,'parallel_files':1}}
        missing = []; sources = {}
        modes = [_detect_file_polarity(Path(i["path"])) for i in inputs] if inputs else []
        explicit = request.get("processing", {}).get("ion_mode")
        for index, mode in enumerate(modes): inputs[index]["metadata"] = {"ion_mode": mode}
        known = {m for m in modes if m not in (None, "Unknown", "Mixed")}
        if inputs:
            if explicit:
                normalized = {"positive": "Positive", "negative": "Negative"}.get(str(explicit).lower())
                if not normalized: raise ValueError("select Positive or Negative; mixed files require separate polarity tasks")
                native["ion_mode"] = normalized; sources["ion_mode"] = "user"
                if known and normalized != "Both" and any(m != normalized for m in known): raise ValueError("selected polarity disagrees with mzML metadata")
            elif len(known) == 1 and all(m in known for m in modes):
                native["ion_mode"] = next(iter(known)); sources["ion_mode"] = "mzml_metadata"
            else: missing.append("processing.ion_mode")
            if "acquisition_type" not in request.get("processing", {}): missing.append("processing.acquisition_type")
            native['acquisition_type'] = str(native['acquisition_type']).upper()
            if native['acquisition_type'] == 'DIA': native['acquisition_type'] = 'SWATH'
            if native["acquisition_type"] not in ("DDA", "SWATH", "AIF"):
                raise ValueError("select a supported acquisition_type: DDA, SWATH or AIF")
            if request["mode"] == "mzml_alignment" and (len(known) > 1 or native["ion_mode"] == "Both"):
                raise ValueError("alignment requires files with the same single polarity")
            if 'processing.ion_mode' not in missing and identification.get('polarity') and identification['polarity']!=native['ion_mode'].lower():
                raise ValueError('identification polarity disagrees with the effective file polarity')
        max_compute = max(1, self.settings.identification_workers // 2)
        native["num_threads"] = max_compute
        alignment["max_parallel_files"] = 1  # One globally scheduled job; prevent nested file/process pools.
        if request.get("samples"):
            samples = request["samples"]
            if any(s.get("group") for s in samples):
                if any(s.get("group") is None for s in samples): raise ValueError("provide all sample groups if group filters are requested")
                alignment["sample_classes"] = tuple(s["group"] for s in samples)
            if any(s.get("sample_type") for s in samples):
                if any(s.get("sample_type") is None for s in samples): raise ValueError("provide all sample types when using sample-type filters")
                alignment["sample_types"] = tuple(s["sample_type"] for s in samples)
        if request.get("reference_sample_id"):
            sample_ids = [s.get("sample_id") or stable_id("sample", request["project_id"], s["file_id"]) for s in request.get("samples", [])]
            if request["reference_sample_id"] not in sample_ids: raise ValueError("reference_sample_id is not in the explicit sample table")
            alignment["reference_file_index"] = sample_ids.index(request["reference_sample_id"])
        if alignment["legacy_file_order"]:
            raise ValueError("desktop methods preserve input order; import old results to retain legacy order")
        if alignment["qc_at_least_filter"] or alignment["blank_filter_enabled"]:
            if not alignment["sample_types"]: missing.append("samples.sample_type")
        if alignment["minimum_detected_in_one_group_percent"] and not alignment["sample_classes"]: missing.append("samples.group")
        if native["retention_time_begin"] >= native["retention_time_end"] or native["mass_range_begin"] >= native["mass_range_end"]:
            raise ValueError("processing ranges must be increasing")
        for key in ("centroid_ms1_tolerance", "centroid_ms2_tolerance", "mass_slice_width", "minimum_datapoints"):
            if native[key] <= 0: raise ValueError(f"{key} must be positive")
        if native["minimum_amplitude"] < 0 or native["smoothing_level"] < 0: raise ValueError("amplitude and smoothing must be nonnegative")
        if not 0<=alignment['reference_file_index']<max(1,len(inputs)): raise ValueError('alignment reference index is outside the explicit file order')
        if any(not 0<=alignment[k]<=100 for k in ('peak_count_filter_percent','minimum_detected_in_one_group_percent')): raise ValueError('alignment percentage must be in [0,100]')
        if alignment['retention_time_tolerance']<=0 or alignment['ms1_tolerance']<=0: raise ValueError('alignment tolerances must be positive')
        if identification.get('rule_selection') and 'processing.ion_mode' not in missing:
            self.preview_rule_selection(identification['rule_selection'],polarity=native['ion_mode'],
                adduct=identification.get('adduct'),include_labeled=identification['include_labeled'])
        if not missing:
            from LipidExplorer.dataprocess.prossmzml.processor import _validate_options
            _validate_options(MzmlProcessingOptions(**native))
        return {"version": "1.0", "processing": native, "alignment": alignment, "identification": identification,
            "sources": sources, "provided": {k: list(request.get(k, {})) for k in ("processing", "alignment", "identification")},
            "units": {"rt": "min", "processing_mass_tolerance": "Da", "alignment_mass_tolerance": "Da",
                "identification_tolerance": "ppm", "product_threshold": "absolute_input_intensity"},
            "missing": missing, "resources": {"compute_threads": native["num_threads"], "parallel_files": 1}}

    def index_package(self, project, job, path, package):
        from ..provenance import sha256_file
        result_id = package["result_id"]
        digest = sha256_file(Path(path))
        annotation = {a["annotation_id"]: a for a in package["fragment_annotations"]}
        feature_tags = {}; candidate_tags = {}; candidate_roles = validated_candidate_roles(package)
        candidates={c['candidate_id']:c for c in package['candidates']}
        for m in package["matches"]:
            a = annotation.get(m.get('annotation_id'), {})
            tags = a.get('proposed_tags', [])
            feature_tags.setdefault(m['feature_id'], set()).update(tags)
            candidate_tags.setdefault(m['candidate_id'], set()).update(tags)
        with self.store.connection() as db:
            duplicate = db.execute("SELECT id FROM packages WHERE project=? AND sha=?", (project, digest)).fetchone()
            if duplicate: return duplicate[0]
            db.execute("INSERT OR REPLACE INTO packages VALUES(?,?,?,?,?,?,?)", (result_id, project, job, package["name"], str(path), digest, encode(package["summary"])))
            for f in package["features"]:
                data = {**f, "result_id": result_id, "project_id": project, "job_id": job}
                data.update(self.top_candidate_summary(candidates.get(f.get('top_candidate_id'),{})))
                db.execute("INSERT OR REPLACE INTO features VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (f["feature_id"], project, job, result_id,
                    f.get("sample_id"), f.get("rt"), f.get("precursor_mz"), f.get("area"), f.get("height"), f.get("score"),
                    f["status"], f.get("class_key"), f.get("top_name"), encode(sorted(feature_tags.get(f["feature_id"], set()))), encode(data)))
            for c in package['candidates']:
                tags=candidate_tags.get(c['candidate_id'],set()); roles=candidate_roles.get(c['candidate_id'],set())
                db.execute('INSERT OR REPLACE INTO candidate_profiles VALUES(?,?,?,?,?,?,?,?)', (c['candidate_id'],project,c['feature_id'],c['spectrum_id'],c.get('class_key'),c['rank'],encode(sorted(tags)),encode(sorted(roles))))
            for q in package['quantification']:
                db.execute('INSERT OR REPLACE INTO quant_values VALUES(?,?,?,?,?,?)',(project,q['feature_id'],q['sample_id'],q['status'],q.get('area'),q.get('height')))
            db.execute('INSERT OR REPLACE INTO feature_summary_versions VALUES(?,?,2)',(project,result_id))
            db.execute('INSERT OR REPLACE INTO candidate_role_versions VALUES(?,?,1)',(project,result_id))
            from .feature_cache import index_feature_packets
            index_feature_packets(db, project, path, package)
        return result_id

    @staticmethod
    def top_candidate_summary(candidate):
        return {'top_adduct':candidate.get('adduct'),'top_grade':candidate.get('grade'),
            'top_subclass_key':candidate.get('subclass_key'),'top_subclass_name':candidate.get('subclass_name'),
            'top_formula':candidate.get('formula'),
            'top_search_scope':candidate.get('search_scope'),
            'top_matched_ions':candidate.get('matched_ions'),
            'top_total_theoretical_ions':candidate.get('total_theoretical_ions'),
            'top_ms2_evidence_scope':candidate.get('ms2_evidence_scope'),
            'is_tie': bool(candidate.get('is_tie', False)),
            'co_rank': candidate.get('co_rank')}

    def ensure_feature_summaries(self, project_id, result_id=None):
        """Backfill display metadata from validated historical packages once.

        The result archive, scores, identities and evidence remain unchanged.
        A project namespace is always part of the derived index identity.
        """
        with self._summary_lock:
            with self.store.connection() as db:
                rows=db.execute('SELECT p.id FROM packages p LEFT JOIN feature_summary_versions v '
                    'ON v.project=p.project AND v.package=p.id WHERE p.project=? '
                    'AND (v.version IS NULL OR v.version<2)'+(' AND p.id=?' if result_id else ''),
                    (project_id,result_id) if result_id else (project_id,)).fetchall()
            for row in rows:
                # Validate the existing derived cache once, then stream only
                # features with a top candidate instead of decoding the archive.
                import zlib
                self.cached_context(row['id'],project_id)
                with self.store.connection() as db:
                    packets=db.execute("SELECT f.id,json_extract(f.data,'$.top_candidate_id') candidate,fp.payload "
                        'FROM features f JOIN feature_packets fp ON fp.project=f.project AND fp.package=f.package AND fp.feature=f.id '
                        "WHERE f.project=? AND f.package=? AND json_extract(f.data,'$.top_candidate_id') IS NOT NULL",(project_id,row['id']))
                    for item in packets:
                        packet=json.loads(zlib.decompress(item['payload']))
                        candidate=next((c for c in packet['candidates'] if c['candidate_id']==item['candidate']),{})
                        summary=self.top_candidate_summary(candidate)
                        db.execute('UPDATE features SET data=json_patch(data,?) WHERE project=? AND package=? AND id=?',
                            (encode(summary),project_id,row['id'],item['id']))
                    db.execute('INSERT OR REPLACE INTO feature_summary_versions VALUES(?,?,2)',(project_id,row['id']))

    def ensure_reviewed_roles(self, project_id, result_id=None):
        """Upgrade only derived role indexes; historical result archives stay intact."""
        with self._summary_lock:
            with self.store.connection() as db:
                rows=db.execute('SELECT p.id FROM packages p LEFT JOIN candidate_role_versions v '
                    'ON v.project=p.project AND v.package=p.id WHERE p.project=? '
                    'AND (v.version IS NULL OR v.version<1)'+(' AND p.id=?' if result_id else ''),
                    (project_id,result_id) if result_id else (project_id,)).fetchall()
            for row in rows:
                package=self.package(row['id'],project_id)
                roles=validated_candidate_roles(package)
                with self.store.connection() as db:
                    for c in package['candidates']:
                        db.execute('UPDATE candidate_profiles SET roles=? WHERE project=? AND id=?',
                            (encode(sorted(roles.get(c['candidate_id'],set()))),project_id,c['candidate_id']))
                    db.execute('INSERT OR REPLACE INTO candidate_role_versions VALUES(?,?,1)',(project_id,row['id']))

    def query_results(self, request):
        query = Query.model_validate(request)
        self.ensure_feature_summaries(query.project_id,query.result_id)
        if query.reviewed_role or query.reviewed_role_missing: self.ensure_reviewed_roles(query.project_id,query.result_id)
        clauses = ["project=?"]; values = [query.project_id]
        for column, value in (("job", query.job_id), ("package", query.result_id), ("sample", query.sample_id), ("status", query.status), ("class_key", query.class_key if query.class_scope=='top' else None)):
            if value is not None: clauses.append(column + "=?"); values.append(value)
        for column, operator, value in (("mz", ">=", query.mz_min), ("mz", "<=", query.mz_max), ("rt", ">=", query.rt_min), ("rt", "<=", query.rt_max),
            ('area','>=',query.area_min),('area','<=',query.area_max),('height','>=',query.height_min),('height','<=',query.height_max),
            ('score','>=',query.score_min),('score','<=',query.score_max),
            ("json_extract(data,'$.signal_to_noise')",'>=',query.sn_min),("json_extract(data,'$.signal_to_noise')",'<=',query.sn_max)):
            if value is not None: clauses.append(column + operator + "?"); values.append(value)
        for field,value in (('top_adduct',query.adduct),('top_grade',query.grade),('top_search_scope',query.search_scope)):
            if value is not None: clauses.append("json_extract(data,'$."+field+"')=?"); values.append(value)
        if query.has_ms2 is not None:
            clauses.append("json_array_length(json_extract(data,'$.spectrum_ids'))"+('>0' if query.has_ms2 else '=0'))
        if query.text:
            clauses.append("(instr(lower(name),lower(?))>0 OR instr(lower(class_key),lower(?))>0)"); values.extend([query.text] * 2)
        conditions=['ci.project=features.project','ci.feature=features.id']; cvalues=[]
        if query.evidence_scope=='primary_ce': conditions.append("ci.spectrum=json_extract(features.data,'$.primary_spectrum_id')")
        if query.candidate_scope=='top': conditions.append('ci.rank=1')
        if query.class_scope=='any_candidate' and query.class_key: conditions.append('ci.class_key=?'); cvalues.append(query.class_key)
        for tag in ([query.fragment_tag] if query.fragment_tag else [])+query.fragment_tags_all:
            conditions.append('EXISTS (SELECT 1 FROM json_each(ci.tags) WHERE value=?)'); cvalues.append(tag)
        if query.fragment_tags_any:
            conditions.append('EXISTS (SELECT 1 FROM json_each(ci.tags) WHERE value IN ('+','.join('?' for _ in query.fragment_tags_any)+'))'); cvalues.extend(query.fragment_tags_any)
        for tag in query.fragment_tags_none:
            conditions.append('NOT EXISTS (SELECT 1 FROM json_each(ci.tags) WHERE value=?)'); cvalues.append(tag)
        if query.reviewed_role: conditions.append('EXISTS (SELECT 1 FROM json_each(ci.roles) WHERE value=?)'); cvalues.append(query.reviewed_role)
        if query.reviewed_role_missing: conditions.append('NOT EXISTS (SELECT 1 FROM json_each(ci.roles) WHERE value=?)'); cvalues.append(query.reviewed_role_missing)
        if cvalues:
            # LIMIT prevents SQLite 3.51.0's incorrect nested EXISTS-to-JOIN rewrite.
            # Keep all predicates within one candidate, including CE and reviewed roles.
            clauses.append('EXISTS (SELECT 1 FROM candidate_profiles ci WHERE '+' AND '.join(conditions)+' LIMIT 1)'); values.extend(cvalues)
        if query.quant_sample_id or query.quant_status or query.quant_area_min is not None:
            conditions=['q.project=features.project','q.feature=features.id']; qvalues=[]
            for key,value in (('sample',query.quant_sample_id),('status',query.quant_status)):
                if value is not None: conditions.append('q.'+key+'=?'); qvalues.append(value)
            if query.quant_area_min is not None: conditions.append('q.area>=?'); qvalues.append(query.quant_area_min)
            clauses.append('EXISTS (SELECT 1 FROM quant_values q WHERE '+' AND '.join(conditions)+')'); values.extend(qvalues)
        where = " AND ".join(clauses)
        order = {"precursor_mz": "mz", "feature_id": "id",'peak_id':"json_extract(data,'$.peak_id')",
            'signal_to_noise':"json_extract(data,'$.signal_to_noise')"}.get(query.sort, query.sort)
        with self.store.connection() as db:
            total = db.execute("SELECT COUNT(*) FROM features WHERE " + where, values).fetchone()[0]
            stats = db.execute("SELECT status,COUNT(*) n FROM features WHERE " + where + " GROUP BY status", values).fetchall()
            rows = db.execute("SELECT data FROM features WHERE " + where + " ORDER BY " + order + " IS NULL,"+order+(" DESC" if query.descending else " ASC") + ",id LIMIT ? OFFSET ?", (*values, query.limit, query.offset)).fetchall()
            scope='project=?'+(' AND package=?' if query.result_id else '')
            scope_values=(query.project_id,query.result_id) if query.result_id else (query.project_id,)
            facets={key:[r[0] for r in db.execute('SELECT DISTINCT '+expression+' FROM features WHERE '+scope+' AND '+expression+' IS NOT NULL ORDER BY 1',scope_values)]
                for key,expression in (('classes','class_key'),('adducts',"json_extract(data,'$.top_adduct')"),('grades',"json_extract(data,'$.top_grade')"))}
            scope_stats=db.execute('SELECT status,COUNT(*) n FROM features WHERE '+scope+' GROUP BY status',scope_values).fetchall()
            has_ms2_count=db.execute("SELECT COUNT(*) FROM features WHERE "+scope+" AND json_array_length(json_extract(data,'$.spectrum_ids'))>0",scope_values).fetchone()[0]
            query_id = identifier("query")
            db.execute("INSERT INTO queries VALUES(?,?,?)", (query_id, encode(query.model_dump()), now()))
        return {"query_id": query_id, "project_id": query.project_id, "total": total,
            "statistics": {r["status"]: r["n"] for r in stats}, "rows": [json.loads(r[0]) for r in rows],
            'facets':facets,'scope_statistics':{r['status']:r['n'] for r in scope_stats},
            'has_ms2_count':has_ms2_count,
            "next_offset": query.offset + len(rows) if query.offset + len(rows) < total else None,
            "export_ref": f"query://{query_id}", "model_calls": 0,
            'evidence_scope':query.evidence_scope,'candidate_scope':query.candidate_scope,
            'interpretation':'碎片标签筛选在同一候选内计算；未匹配标签或未审核支持不等于结构不存在。'}

    def package(self, result_id, project_id=None):
        with self.store.connection() as db:
            row = db.execute("SELECT path FROM packages WHERE id=?" + (" AND project=?" if project_id else ""), (result_id, project_id) if project_id else (result_id,)).fetchone()
        if not row: raise ValueError("unknown result_id")
        path=Path(row[0]); stat=path.stat(); key=(str(path),stat.st_mtime_ns,stat.st_size)
        with self._package_lock:
            cached=self._packages.get(key)
            if cached:
                self._packages.move_to_end(key)
                return cached[1]
            package=read_package(path, max_uncompressed_bytes=self.settings.max_result_bytes)
            size=stat.st_size
            if path.suffix.lower()=='.gz':
                with path.open('rb') as stream:
                    stream.seek(-4,2);size=struct.unpack('<I',stream.read(4))[0]
            # Charge a conservative multiple of decoded bytes. Larger packages stay on disk.
            charge=max(1024*1024,size*12)
            if charge<=self._cache_budget:
                while self._packages and sum(item[0] for item in self._packages.values())+charge>self._cache_budget:
                    self._packages.popitem(last=False)
                self._packages[key]=(charge,package)
            return package

    def get_feature(self, feature_id, project_id=None, spectrum_id=None, limit=20, offset=0, include_peaks=False, candidate_ids=None, spectra_limit=None, spectra_offset=0, result_id=None, candidate_limit=100, candidate_offset=0, candidate_scope='spectrum'):
        if not 1 <= limit <= 100 or offset < 0: raise ValueError("invalid evidence pagination")
        if spectra_offset<0 or (spectra_limit is not None and not 1<=spectra_limit<=100): raise ValueError('invalid CE pagination')
        if not 1 <= candidate_limit <= 100 or candidate_offset < 0: raise ValueError('invalid candidate pagination')
        if candidate_scope not in ('spectrum','selection'): raise ValueError('invalid candidate scope')
        if candidate_ids is not None and (not isinstance(candidate_ids,list) or any(not isinstance(cid,str) for cid in candidate_ids) or len(candidate_ids)!=len(set(candidate_ids))):
            raise ValueError('candidate_ids must contain distinct candidate identities')
        with self.store.connection() as db:
            rows = db.execute("SELECT data FROM features WHERE id=?" + (" AND project=?" if project_id else ""), (feature_id, project_id) if project_id else (feature_id,)).fetchall()
        if len(rows) != 1: raise ValueError("select the feature's project_id")
        feature = json.loads(rows[0][0])
        if result_id is not None and result_id != feature['result_id']: raise ValueError('feature does not belong to selected result')
        package = self.feature_package(feature['result_id'], feature_id, feature['project_id'])
        chosen = spectrum_id or feature.get("primary_spectrum_id")
        if chosen and chosen not in feature["spectrum_ids"]: raise ValueError("spectrum does not belong to this feature")
        spectra = [{k: v for k, v in s.items() if k != "peaks" or include_peaks} for s in package["spectra"] if s["feature_id"] == feature_id]
        spectrum_total=len(spectra)
        if spectra_limit is not None: spectra=spectra[spectra_offset:spectra_offset+spectra_limit]
        candidates = [c for c in package["candidates"] if c["spectrum_id"] == chosen]
        candidates.sort(key=lambda c:c.get('active_rank',c.get('audit_rank',c.get('rank',10**9))))
        spectrum_candidate_total=len(candidates)
        matches = [m for m in package["matches"] if m["spectrum_id"] == chosen]
        if candidate_ids:
            if set(candidate_ids) - {c['candidate_id'] for c in candidates}: raise ValueError('candidate does not belong to selected spectrum')
            matches = [m for m in matches if m['candidate_id'] in candidate_ids]
            if candidate_scope=='selection':
                by_id={c['candidate_id']:c for c in candidates}
                candidates=[by_id[cid] for cid in candidate_ids]
        candidate_total=len(candidates)
        page=candidates[candidate_offset:candidate_offset+candidate_limit]
        page_ids={c['candidate_id'] for c in page}
        if candidate_scope=='selection': matches=[m for m in matches if m['candidate_id'] in page_ids]
        aids = {m.get("annotation_id") for m in matches[offset:offset + limit]}
        quantification=[q for q in package['quantification'] if q['feature_id']==feature_id]
        traces=[{'trace_id':t['trace_id'],'sample_id':t['sample_id']} for t in package['traces'] if t['feature_id']==feature_id]
        return {"feature": feature, "spectra": spectra, "candidates": page,
            'selected_spectrum':next((s for s in spectra if s['spectrum_id']==chosen),
                next(({k:v for k,v in s.items() if k!='peaks'} for s in package['spectra'] if s['spectrum_id']==chosen),None)),
            'library':package.get('library',{}),'method':package.get('method',{}),
            'selected_spectrum_id':chosen,'spectrum_total':spectrum_total,
            'next_spectrum_offset':spectra_offset+len(spectra) if spectra_offset+len(spectra)<spectrum_total else None,
            'candidate_scope':candidate_scope,'spectrum_candidate_total':spectrum_candidate_total,
            'candidate_offset':candidate_offset,'candidate_total':candidate_total,
            'next_candidate_offset':candidate_offset+len(page) if candidate_offset+len(page)<candidate_total else None,
            "matches": matches[offset:offset + limit], "match_total": len(matches),'match_offset':offset,
            'match_scope_candidate_ids':list(candidate_ids or []) if candidate_scope=='spectrum' else [c['candidate_id'] for c in page],
            'next_match_offset':offset+len(matches[offset:offset+limit]) if offset+limit<len(matches) else None,
            "assessments": [a for a in package["assessments"] if a["spectrum_id"] == chosen and a['candidate_id'] in page_ids],
            "fragment_annotations": [a for a in package["fragment_annotations"] if a["annotation_id"] in aids],
            "quantification": quantification[:100],'quantification_total':len(quantification),
            'quantification_status_counts':dict(Counter(q['status'] for q in quantification)),
            "available_traces": traces,'available_trace_total':len(traces)}

    def get_trace(self, result_id, trace_id):
        with self.store.connection() as db:
            rows=db.execute('SELECT project,feature FROM trace_packets WHERE package=? AND trace=?',(result_id,trace_id)).fetchall()
        package = self.feature_package(result_id, rows[0]['feature'], rows[0]['project']) if len(rows)==1 else self.package(result_id)
        trace = next((t for t in package['traces'] if t['trace_id'] == trace_id), None)
        if trace is None: raise ValueError("unknown trace_id")
        return trace

    def compare_candidates(self, result_id, candidate_ids, project_id=None, feature_id=None, spectrum_id=None, experimental_context=None):
        package, _, _, ids, _ = self._evidence_selection(result_id, feature_id, spectrum_id, candidate_ids, project_id)
        comparison = compare(package, ids)
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id, ids, project_id, experimental_context)
        comparison['structural_comparison'] = profile['comparison']
        comparison['profile_scope'] = profile.get('scope')
        comparison['profile_artifacts'] = profile.get('profile_artifacts', [])
        spectrum = next(s for s in package['spectra'] if s['spectrum_id'] == profile['scope']['spectrum_id'])
        audit = spectrum.get('pc_audit')
        if audit:
            comparison['pc_audit_comparison'] = [p for p in audit['pairwise_comparisons'] if set(p['candidate_ids']) <= set(ids)]
            comparison['audit_display_order'] = [cid for cid in audit['ordered_candidate_ids'] if cid in ids]
        return comparison

    def pc_family_audit(self, result_id, project_id=None, feature_id=None, spectrum_id=None,
                        candidate_ids=None, mode='routed', experimental_context=None):
        """Run the registered PC/competitor tool pipeline without editing archives."""
        from .candidate_evidence import build_evidence_profile
        from .pc_pipeline import review_profile
        from .contracts import ExperimentalContext
        package, _, spectrum, ids, _ = self._evidence_selection(result_id,feature_id,spectrum_id,candidate_ids,project_id)
        if candidate_ids is None:
            ids = list(spectrum.get('engine_candidate_ids',spectrum.get('candidate_ids',[])))
        if not ids:
            return {'status':'no_saved_candidates','ordered_candidate_ids':[],'llm_used':False,'tokens':0}
        sha=package.get('library',{}).get('sha256')
        library_path=None
        if sha:
            try:
                library_path=self.rule_library_path(sha)
            except (ValueError,FileNotFoundError):
                from ..provenance import sha256_file
                if Path(self.settings.library_path).is_file() and sha256_file(self.settings.library_path)==sha:
                    library_path=self.settings.library_path
        context=ExperimentalContext.model_validate(experimental_context).model_dump() if experimental_context is not None else {}
        profile=build_evidence_profile(package,ids,library_path=library_path,experimental_context=context,max_candidates=None)
        return review_profile(profile,mode)

    def audit_review(self, result_id, claims, claims_version=1, project_id=None, feature_id=None, spectrum_id=None, experimental_context=None):
        if not isinstance(claims,list) or len(claims)>30: raise ValueError('review accepts at most 30 structured claims')
        if claims_version not in (1, 2): raise ValueError('unsupported claims_version')
        if claims_version == 2:
            from .claim_validation import validate_structure_claims
            ids=list(dict.fromkeys(c.get('candidate_id') for c in claims if isinstance(c,dict)))
            if not ids or None in ids: raise ValueError('structure claims require concrete saved candidate IDs')
            if not all((project_id,feature_id,spectrum_id)):
                raise ValueError('version 2 requires exact project/result/feature/spectrum scope')
            profile=self.get_evidence_profile(result_id,feature_id,spectrum_id,ids,project_id,experimental_context)
            return validate_structure_claims(profile,claims)
        return validate_review(self.package(result_id), claims)

    def pc_method_review(self, result_id, candidate_ids, project_id=None, feature_id=None,
                         spectrum_id=None, experimental_context=None):
        """Run the versioned PC diacyl ordinary-MS2 method on saved evidence.

        This is a deterministic review operation. It never changes the saved
        engine result and never calls an LLM.
        """
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pc.diacyl_ms2 import evaluate_pc_review
        result = evaluate_pc_review(profile)
        # Bind the method to the exact library snapshot used by the evidence
        # profile. The adapter reads XML metadata; formula/mass evaluation
        # remains in the native engine and its version-bound saved matches.
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            from .rule_semantics import load_rule_metadata
            rules = load_rule_metadata(library_path, library_sha)
            indices = sorted({c['rule_local_index'] for c in profile.get('candidates', [])
                              if c.get('class_key') == 'PC' and isinstance(c.get('rule_local_index'),int)})
            bindings = [{'xml_ordinal':i+1,'subclass_key':rules[i]['subclass_key'],
                         'product_count':len(rules[i]['product_ions']),'adducts':sorted({a for group in rules[i]['adducts'] for a in group.split(';')}),
                         'product_keys':[p['product_key'] for p in rules[i]['product_ions']]}
                        for i in indices if 0 <= i < len(rules) and rules[i]['class_key'] == 'PC']
            result['library_binding'] = {'status':'verified' if bindings else 'not_verified',
                                         'library_sha256':library_sha,'rules':bindings}
            if len(bindings) == 1:
                result['library_binding'].update(bindings[0])
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_PC_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def pc_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the PC investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pc.diacyl_ms2.controller import plan_pc_actions
        plan = plan_pc_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def pc_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved PC candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerophospholipids.pc.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def pe_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic PE diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pe.diacyl_ms2 import evaluate_pe_review
        from ..methods.glycerophospholipids.pe.diacyl_ms2.library import load_pe_diacyl_rule
        result = evaluate_pe_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_pe_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_PE_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def pe_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the PE investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pe.diacyl_ms2.controller import plan_pe_actions
        plan = plan_pe_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def pe_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved PE candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerophospholipids.pe.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def ps_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic PS diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.ps.diacyl_ms2 import evaluate_ps_review
        from ..methods.glycerophospholipids.ps.diacyl_ms2.library import load_ps_diacyl_rule
        result = evaluate_ps_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_ps_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_PS_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def ps_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the PS investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.ps.diacyl_ms2.controller import plan_ps_actions
        plan = plan_ps_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def ps_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved PS candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerophospholipids.ps.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def pi_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic PI diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pi.diacyl_ms2 import evaluate_pi_review
        from ..methods.glycerophospholipids.pi.diacyl_ms2.library import load_pi_diacyl_rule
        result = evaluate_pi_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_pi_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_PI_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def pi_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the PI investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pi.diacyl_ms2.controller import plan_pi_actions
        plan = plan_pi_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def pi_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved PI candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerophospholipids.pi.diacyl_ms2.native_checks import replay_products
    def pg_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic PG diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pg.diacyl_ms2 import evaluate_pg_review
        from ..methods.glycerophospholipids.pg.diacyl_ms2.library import load_pg_diacyl_rule
        result = evaluate_pg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_pg_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_PG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def pg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the PG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pg.diacyl_ms2.controller import plan_pg_actions
        plan = plan_pg_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def pg_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved PG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerophospholipids.pg.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def pa_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic PA diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pa.diacyl_ms2 import evaluate_pa_review
        from ..methods.glycerophospholipids.pa.diacyl_ms2.library import load_pa_diacyl_rule
        result = evaluate_pa_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_pa_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_PA_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def pa_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the PA investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerophospholipids.pa.diacyl_ms2.controller import plan_pa_actions
        plan = plan_pa_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def pa_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved PA candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerophospholipids.pa.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def tg_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic TG triacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.triacyl_ms2 import evaluate_tg_review
        from ..methods.glycerolipids.tg.triacyl_ms2.library import load_tg_triacyl_rule
        result = evaluate_tg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_tg_triacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_TG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def tg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the TG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.triacyl_ms2.controller import plan_tg_actions
        plan = plan_tg_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg.triacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def dg_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DG diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.diacyl_ms2 import evaluate_dg_review
        from ..methods.glycerolipids.dg.diacyl_ms2.library import load_dg_diacyl_rule
        result = evaluate_dg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_dg_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_DG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def dg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the DG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.diacyl_ms2.controller import plan_dg_actions
        plan = plan_dg_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dg_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dg.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def mg_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic MG monoacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.monoacyl_ms2 import evaluate_mg_review
        from ..methods.glycerolipids.mg.monoacyl_ms2.library import load_mg_monoacyl_rule
        result = evaluate_mg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_mg_monoacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_MG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def mg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the MG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.monoacyl_ms2.controller import plan_mg_actions
        plan = plan_mg_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def mg_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved MG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.mg.monoacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def mgdg_method_review(self, result_id, candidate_ids, project_id=None,
                           feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the MGDG diacyl decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mgdg.diacyl_ms2 import evaluate_mgdg_review
        from ..methods.glycerolipids.mgdg.diacyl_ms2.library import load_mgdg_diacyl_rule
        result = evaluate_mgdg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_mgdg_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_MGDG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def mgdg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                        project_id=None, feature_id=None, spectrum_id=None,
                        experimental_context=None, verify_native=False):
        """Return bounded next actions for the MGDG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mgdg.diacyl_ms2.controller import plan_mgdg_actions
        plan = plan_mgdg_actions(profile, executed_actions=executed_actions, step=step,
                                 verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def mgdg_native_check(self, result_id, candidate_id, project_id=None,
                          feature_id=None, spectrum_id=None):
        """Re-evaluate one saved MGDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.mgdg.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def dgdg_method_review(self, result_id, candidate_ids, project_id=None,
                           feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the DGDG diacyl decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgdg.diacyl_ms2 import evaluate_dgdg_review
        from ..methods.glycerolipids.dgdg.diacyl_ms2.library import load_dgdg_diacyl_rule
        result = evaluate_dgdg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_dgdg_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_DGDG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def dgdg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                        project_id=None, feature_id=None, spectrum_id=None,
                        experimental_context=None, verify_native=False):
        """Return bounded next actions for the DGDG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgdg.diacyl_ms2.controller import plan_dgdg_actions
        plan = plan_dgdg_actions(profile, executed_actions=executed_actions, step=step,
                                 verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dgdg_native_check(self, result_id, candidate_id, project_id=None,
                          feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DGDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dgdg.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def sqdg_method_review(self, result_id, candidate_ids, project_id=None,
                           feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the SQDG diacyl decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.sqdg.diacyl_ms2 import evaluate_sqdg_review
        from ..methods.glycerolipids.sqdg.diacyl_ms2.library import load_sqdg_diacyl_rule
        result = evaluate_sqdg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_sqdg_diacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_SQDG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def sqdg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                        project_id=None, feature_id=None, spectrum_id=None,
                        experimental_context=None, verify_native=False):
        """Return bounded next actions for the SQDG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.sqdg.diacyl_ms2.controller import plan_sqdg_actions
        plan = plan_sqdg_actions(profile, executed_actions=executed_actions, step=step,
                                 verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def sqdg_native_check(self, result_id, candidate_id, project_id=None,
                          feature_id=None, spectrum_id=None):
        """Re-evaluate one saved SQDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.sqdg.diacyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def sl_method_review(self, result_id, candidate_ids, project_id=None,
                         feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the Seminolipid (SL) decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.sl.alkyl_acyl_ms2 import evaluate_sl_review
        from ..methods.glycerolipids.sl.alkyl_acyl_ms2.library import load_sl_rule
        result = evaluate_sl_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_sl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_SL_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def sl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                      project_id=None, feature_id=None, spectrum_id=None,
                      experimental_context=None, verify_native=False):
        """Return bounded next actions for the Seminolipid investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.sl.alkyl_acyl_ms2.controller import plan_sl_actions
        plan = plan_sl_actions(profile, executed_actions=executed_actions, step=step,
                               verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def sl_native_check(self, result_id, candidate_id, project_id=None,
                        feature_id=None, spectrum_id=None):
        """Re-evaluate one saved SL candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.sl.alkyl_acyl_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)

    def mgmg_method_review(self, result_id, candidate_ids, project_id=None,
                           feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the Monogalactosylmonoacylglycerol (MGMG) decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mgmg.monoacyl_ms2 import evaluate_mgmg_review
        from ..methods.glycerolipids.mgmg.monoacyl_ms2.library import load_mgmg_rule
        result = evaluate_mgmg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_mgmg_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_MGMG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def mgmg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                        project_id=None, feature_id=None, spectrum_id=None,
                        experimental_context=None, verify_native=False):
        """Return bounded next actions for the MGMG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mgmg.monoacyl_ms2.controller import plan_mgmg_actions
        plan = plan_mgmg_actions(profile, executed_actions=executed_actions, step=step,
                                 verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def mgmg_native_check(self, result_id, candidate_id, project_id=None,
                          feature_id=None, spectrum_id=None):
        """Re-evaluate one saved MGMG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.mgmg.monoacyl_ms2.native_checks import run_mgmg_native_check
        return run_mgmg_native_check(package, candidate_id, library_path)

    def dgmg_method_review(self, result_id, candidate_ids, project_id=None,
                           feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the Digalactosylmonoacylglycerol (DGMG) decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgmg.monoacyl_ms2 import evaluate_dgmg_review
        from ..methods.glycerolipids.dgmg.monoacyl_ms2.library import load_dgmg_rule
        result = evaluate_dgmg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_dgmg_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_DGMG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def dgmg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                        project_id=None, feature_id=None, spectrum_id=None,
                        experimental_context=None, verify_native=False):
        """Return bounded next actions for the DGMG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgmg.monoacyl_ms2.controller import plan_dgmg_actions
        plan = plan_dgmg_actions(profile, executed_actions=executed_actions, step=step,
                                 verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dgmg_native_check(self, result_id, candidate_id, project_id=None,
                          feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DGMG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dgmg.monoacyl_ms2.native_checks import run_dgmg_native_check
        return run_dgmg_native_check(package, candidate_id, library_path)

    def sqmg_method_review(self, result_id, candidate_ids, project_id=None,
                           feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the Sulfoquinovosylmonoacylglycerol (SQMG) decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.sqmg.monoacyl_ms2 import evaluate_sqmg_review
        from ..methods.glycerolipids.sqmg.monoacyl_ms2.library import load_sqmg_monoacyl_rule
        result = evaluate_sqmg_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_sqmg_monoacyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_SQMG_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def sqmg_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                        project_id=None, feature_id=None, spectrum_id=None,
                        experimental_context=None, verify_native=False):
        """Return bounded next actions for the SQMG investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.sqmg.monoacyl_ms2.controller import plan_sqmg_actions
        plan = plan_sqmg_actions(profile, executed_actions=executed_actions, step=step,
                                 verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def sqmg_native_check(self, result_id, candidate_id, project_id=None,
                          feature_id=None, spectrum_id=None):
        """Re-evaluate one saved SQMG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.sqmg.monoacyl_ms2.native_checks import check_sqmg_native
        return check_sqmg_native(candidate, library_path)

    def dg_alkyl_acyl_method_review(self, result_id, candidate_ids, project_id=None,
                                    feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the DG alkyl-acyl (DG(O-)) decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.alkyl_acyl_ms2 import evaluate_dg_alkyl_acyl_review
        from ..methods.glycerolipids.dg.alkyl_acyl_ms2.library import load_dg_alkyl_acyl_rule
        result = evaluate_dg_alkyl_acyl_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_dg_alkyl_acyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_DG_alkyl_acyl_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def dg_alkyl_acyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 project_id=None, feature_id=None, spectrum_id=None,
                                 experimental_context=None, verify_native=False):
        """Return bounded next actions for the DG alkyl-acyl investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.alkyl_acyl_ms2.controller import plan_dg_alkyl_acyl_actions
        plan = plan_dg_alkyl_acyl_actions(profile, executed_actions=executed_actions, step=step,
                                          verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dg_alkyl_acyl_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DG alkyl-acyl candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dg.alkyl_acyl_ms2.native_checks import check_dg_alkyl_acyl_native
        return check_dg_alkyl_acyl_native(candidate, library_path)

    def dg_alkenyl_acyl_method_review(self, result_id, candidate_ids, project_id=None,
                                      feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the DG alkenyl-acyl (DG(P-)) decision tree on verified candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.alkenyl_acyl_ms2 import evaluate_dg_alkenyl_acyl_review
        from ..methods.glycerolipids.dg.alkenyl_acyl_ms2.library import load_dg_alkenyl_acyl_rule
        result = evaluate_dg_alkenyl_acyl_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_dg_alkenyl_acyl_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "xml_ordinal": xml_rule["xml_ordinal"],
                "product_count": xml_rule["product_count"],
                "adducts": xml_rule["adducts"],
                "product_keys": [p["product_key"] for p in xml_rule["products"]],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_DG_alkenyl_acyl_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def dg_alkenyl_acyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                   project_id=None, feature_id=None, spectrum_id=None,
                                   experimental_context=None, verify_native=False):
        """Return bounded next actions for the DG alkenyl-acyl investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.alkenyl_acyl_ms2.controller import plan_dg_alkenyl_acyl_actions
        plan = plan_dg_alkenyl_acyl_actions(profile, executed_actions=executed_actions, step=step,
                                            verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dg_alkenyl_acyl_native_check(self, result_id, candidate_id, project_id=None,
                                     feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DG alkenyl-acyl candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dg.alkenyl_acyl_ms2.native_checks import check_dg_alkenyl_acyl_native
        return check_dg_alkenyl_acyl_native(candidate, library_path)

    def tg_alkyl_acyl_method_review(self, result_id, candidate_ids, project_id=None,
                                    feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute deterministic ordinary-MS2 review for TG alkyl-acyl (TG(O-)) candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.alkyl_acyl_ms2 import evaluate_tg_alkyl_acyl_review
        from ..methods.glycerolipids.tg.alkyl_acyl_ms2.library import load_tg_alkyl_acyl_rule
        result = evaluate_tg_alkyl_acyl_review(profile)
        package = self.package(result_id, project_id)
        library_sha = package.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            xml_rule = load_tg_alkyl_acyl_rule(library_path)
            for c in result.get("candidates", []):
                for trace_item in c.get("decision_trace", []):
                    trace_item["rule_ordinal"] = xml_rule["rule_identity"]["xml_ordinal"]
                    trace_item["library_sha256"] = library_sha
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def tg_alkyl_acyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 project_id=None, feature_id=None, spectrum_id=None,
                                 experimental_context=None, verify_native=False):
        """Return bounded next actions for the TG alkyl-acyl investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.alkyl_acyl_ms2.controller import plan_tg_alkyl_acyl_actions
        plan = plan_tg_alkyl_acyl_actions(profile, executed_actions=executed_actions, step=step,
                                          verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_alkyl_acyl_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG alkyl-acyl candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg.alkyl_acyl_ms2.native_checks import check_tg_alkyl_acyl_native
        return check_tg_alkyl_acyl_native(candidate, library_path)

    def tg_alkenyl_acyl_method_review(self, result_id, candidate_ids, project_id=None,
                                      feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute deterministic ordinary-MS2 review for TG alkenyl-acyl (TG(P-)) candidates."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.alkenyl_acyl_ms2 import evaluate_tg_alkenyl_acyl_review
        from ..methods.glycerolipids.tg.alkenyl_acyl_ms2.library import load_tg_alkenyl_acyl_rule
        result = evaluate_tg_alkenyl_acyl_review(profile)
        package = self.package(result_id, project_id)
        library_sha = package.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            xml_rule = load_tg_alkenyl_acyl_rule(library_path)
            for c in result.get("candidates", []):
                for trace_item in c.get("decision_trace", []):
                    trace_item["rule_ordinal"] = xml_rule["rule_identity"]["xml_ordinal"]
                    trace_item["library_sha256"] = library_sha
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def tg_alkenyl_acyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                   project_id=None, feature_id=None, spectrum_id=None,
                                   experimental_context=None, verify_native=False):
        """Return bounded next actions for the TG alkenyl-acyl investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.alkenyl_acyl_ms2.controller import plan_tg_alkenyl_acyl_actions
        plan = plan_tg_alkenyl_acyl_actions(profile, executed_actions=executed_actions, step=step,
                                            verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_alkenyl_acyl_native_check(self, result_id, candidate_id, project_id=None,
                                     feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG alkenyl-acyl candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg.alkenyl_acyl_ms2.native_checks import check_tg_alkenyl_acyl_native
        return check_tg_alkenyl_acyl_native(candidate, library_path)

    def tg_aldehyde_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic TG aldehyde (TG(CHO)) decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.aldehyde_ms2 import evaluate_tg_aldehyde_review
        from ..methods.glycerolipids.tg.aldehyde_ms2.library import load_tg_aldehyde_rule
        result = evaluate_tg_aldehyde_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_tg_aldehyde_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def tg_aldehyde_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved TG aldehyde candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.aldehyde_ms2.controller import plan_tg_aldehyde_actions
        plan = plan_tg_aldehyde_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_aldehyde_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG aldehyde candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg.aldehyde_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def tg_carboxylic_method_review(self, result_id, candidate_ids, project_id=None,
                                    feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic TG carboxylic (TG(COOH)) decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.carboxylic_ms2 import evaluate_tg_carboxylic_review
        from ..methods.glycerolipids.tg.carboxylic_ms2.library import load_tg_carboxylic_rule
        result = evaluate_tg_carboxylic_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_tg_carboxylic_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def tg_carboxylic_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 verify_native=False, project_id=None, feature_id=None,
                                 spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved TG carboxylic candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.carboxylic_ms2.controller import plan_tg_carboxylic_actions
        plan = plan_tg_carboxylic_actions(profile, executed_actions=executed_actions, step=step,
                                          verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_carboxylic_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG carboxylic candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg.carboxylic_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dgts_diacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DGTS diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgts.diacyl_ms2 import evaluate_dgts_diacyl_review
        from ..methods.glycerolipids.dgts.diacyl_ms2.library import load_dgts_diacyl_rule
        result = evaluate_dgts_diacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_dgts_diacyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def dgts_diacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved DGTS diacyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgts.diacyl_ms2.controller import plan_dgts_diacyl_actions
        plan = plan_dgts_diacyl_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dgts_diacyl_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DGTS candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dgts.diacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dgta_diacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DGTA diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgta.diacyl_ms2 import evaluate_dgta_diacyl_review
        from ..methods.glycerolipids.dgta.diacyl_ms2.library import load_dgta_diacyl_rule
        result = evaluate_dgta_diacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_dgta_diacyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def dgta_diacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved DGTA diacyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgta.diacyl_ms2.controller import plan_dgta_diacyl_actions
        plan = plan_dgta_diacyl_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dgta_diacyl_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DGTA candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dgta.diacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dg_d5_diacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                   feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DG[D5] diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg_d5.diacyl_ms2 import evaluate_dg_d5_diacyl_review
        from ..methods.glycerolipids.dg_d5.diacyl_ms2.library import load_dg_d5_diacyl_rule
        result = evaluate_dg_d5_diacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_dg_d5_diacyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def dg_d5_diacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                verify_native=False, project_id=None, feature_id=None,
                                spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved DG[D5] diacyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg_d5.diacyl_ms2.controller import plan_dg_d5_diacyl_actions
        plan = plan_dg_d5_diacyl_actions(profile, executed_actions=executed_actions, step=step,
                                         verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dg_d5_diacyl_native_check(self, result_id, candidate_id, project_id=None,
                                  feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DG[D5] candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dg_d5.diacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def tg_d5_triacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                   feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic TG[D5] triacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg_d5.triacyl_ms2 import evaluate_tg_d5_triacyl_review
        from ..methods.glycerolipids.tg_d5.triacyl_ms2.library import load_tg_d5_triacyl_rule
        result = evaluate_tg_d5_triacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_tg_d5_triacyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def tg_d5_triacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                verify_native=False, project_id=None, feature_id=None,
                                spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved TG[D5] triacyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg_d5.triacyl_ms2.controller import plan_tg_d5_triacyl_actions
        plan = plan_tg_d5_triacyl_actions(profile, executed_actions=executed_actions, step=step,
                                         verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_d5_triacyl_native_check(self, result_id, candidate_id, project_id=None,
                                  feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG[D5] candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg_d5.triacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dgga_diacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DGGA diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgga.diacyl_ms2 import evaluate_dgga_diacyl_review
        from ..methods.glycerolipids.dgga.diacyl_ms2.library import load_dgga_diacyl_rule
        result = evaluate_dgga_diacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_dgga_diacyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def dgga_diacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved DGGA diacyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgga.diacyl_ms2.controller import plan_dgga_diacyl_actions
        plan = plan_dgga_diacyl_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dgga_diacyl_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DGGA candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dgga.diacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def adgga_triacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                    feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic ADGGA triacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.adgga.triacyl_ms2 import evaluate_adgga_triacyl_review
        from ..methods.glycerolipids.adgga.triacyl_ms2.library import load_adgga_triacyl_rule
        result = evaluate_adgga_triacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_adgga_triacyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def adgga_triacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 verify_native=False, project_id=None, feature_id=None,
                                 spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved ADGGA triacyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.adgga.triacyl_ms2.controller import plan_adgga_triacyl_actions
        plan = plan_adgga_triacyl_actions(profile, executed_actions=executed_actions, step=step,
                                         verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def adgga_triacyl_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved ADGGA candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.adgga.triacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def smgdg_diacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                   feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic SMGDG diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.smgdg.diacyl_ms2 import evaluate_smgdg_diacyl_review
        from ..methods.glycerolipids.smgdg.diacyl_ms2.library import load_smgdg_diacyl_rule
        result = evaluate_smgdg_diacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_smgdg_diacyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def smgdg_diacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                verify_native=False, project_id=None, feature_id=None,
                                spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved SMGDG diacyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.smgdg.diacyl_ms2.controller import plan_smgdg_diacyl_actions
        plan = plan_smgdg_diacyl_actions(profile, executed_actions=executed_actions, step=step,
                                         verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def smgdg_diacyl_native_check(self, result_id, candidate_id, project_id=None,
                                  feature_id=None, spectrum_id=None):
        """Re-evaluate one saved SMGDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.smgdg.diacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def smgdg_ether_method_review(self, result_id, candidate_ids, project_id=None,
                                   feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic EtherSMGDG decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.smgdg.ether_ms2 import evaluate_smgdg_ether_review
        from ..methods.glycerolipids.smgdg.ether_ms2.library import load_smgdg_ether_rule
        result = evaluate_smgdg_ether_review(profile)
        library_sha = profile.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        if library_path.is_file():
            try:
                xml_rule = load_smgdg_ether_rule(library_path)
                result['xml_rule_binding'] = xml_rule
            except Exception:
                pass
        return result

    def smgdg_ether_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                project_id=None, feature_id=None, spectrum_id=None,
                                experimental_context=None, verify_native=False):
        """Plan bounded review actions for saved EtherSMGDG candidates."""
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.smgdg.ether_ms2.controller import plan_smgdg_ether_actions
        plan = plan_smgdg_ether_actions(profile, executed_actions=executed_actions, step=step,
                                         verify_native=verify_native)
        return plan

    def smgdg_ether_native_check(self, result_id, candidate_id, project_id=None,
                                  feature_id=None, spectrum_id=None):
        """Re-evaluate one saved EtherSMGDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        from ..methods.glycerolipids.smgdg.ether_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def mgdg_ether_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic EtherMGDG decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mgdg.ether_ms2 import evaluate_mgdg_ether_review
        from ..methods.glycerolipids.mgdg.ether_ms2.library import load_mgdg_ether_rule
        result = evaluate_mgdg_ether_review(profile)
        library_sha = profile.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        if library_path.is_file():
            try:
                xml_rule = load_mgdg_ether_rule(library_path)
                result['xml_rule_binding'] = xml_rule
            except Exception:
                pass
        return result

    def mgdg_ether_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               project_id=None, feature_id=None, spectrum_id=None,
                               experimental_context=None, verify_native=False):
        """Plan bounded review actions for saved EtherMGDG candidates."""
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mgdg.ether_ms2.controller import plan_mgdg_ether_actions
        plan = plan_mgdg_ether_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        return plan

    def mgdg_ether_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved EtherMGDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.mgdg.ether_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dgdg_ether_method_review(self, result_id, candidate_ids, project_id=None,
                                   feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic EtherDGDG decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgdg.ether_ms2 import evaluate_dgdg_ether_review
        from ..methods.glycerolipids.dgdg.ether_ms2.library import load_dgdg_ether_rule
        result = evaluate_dgdg_ether_review(profile)
        library_sha = profile.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        if library_path.is_file():
            try:
                xml_rule = load_dgdg_ether_rule(library_path)
                result['xml_rule_binding'] = xml_rule
            except Exception:
                pass
        return result

    def dgdg_ether_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               project_id=None, feature_id=None, spectrum_id=None,
                               experimental_context=None, verify_native=False):
        """Plan bounded review actions for saved EtherDGDG candidates."""
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgdg.ether_ms2.controller import plan_dgdg_ether_actions
        plan = plan_dgdg_ether_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        return plan

    def dgdg_ether_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved EtherDGDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dgdg.ether_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def ldgts_monoacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                     feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic LDGTS monoacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.ldgts.monoacyl_ms2 import evaluate_ldgts_monoacyl_review
        from ..methods.glycerolipids.ldgts.monoacyl_ms2.library import load_ldgts_monoacyl_rule
        result = evaluate_ldgts_monoacyl_review(profile)
        library_sha = profile.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        if library_path.is_file():
            try:
                xml_rule = load_ldgts_monoacyl_rule(library_path)
                result['xml_rule_binding'] = xml_rule
            except Exception:
                pass
        return result

    def ldgts_monoacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 project_id=None, feature_id=None, spectrum_id=None,
                                 experimental_context=None, verify_native=False):
        """Plan bounded review actions for saved LDGTS candidates."""
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.ldgts.monoacyl_ms2.controller import plan_ldgts_monoacyl_actions
        plan = plan_ldgts_monoacyl_actions(profile, executed_actions=executed_actions, step=step,
                                          verify_native=verify_native)
        return plan

    def ldgts_monoacyl_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved LDGTS candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.ldgts.monoacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dgcc_diacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DGCC diacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgcc.diacyl_ms2 import evaluate_dgcc_diacyl_review
        from ..methods.glycerolipids.dgcc.diacyl_ms2.library import load_dgcc_diacyl_rule
        result = evaluate_dgcc_diacyl_review(profile)
        library_sha = profile.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        if library_path.is_file():
            try:
                xml_rule = load_dgcc_diacyl_rule(library_path)
                result['xml_rule_binding'] = xml_rule
            except Exception:
                pass
        return result

    def dgcc_diacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                              project_id=None, feature_id=None, spectrum_id=None,
                              experimental_context=None, verify_native=False):
        """Plan bounded review actions for saved DGCC diacyl candidates."""
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dgcc.diacyl_ms2.controller import plan_dgcc_diacyl_actions
        plan = plan_dgcc_diacyl_actions(profile, executed_actions=executed_actions, step=step,
                                       verify_native=verify_native)
        return plan

    def dgcc_diacyl_native_check(self, result_id, candidate_id, project_id=None,
                                feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DGCC candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dgcc.diacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def ldgcc_monoacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                     feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic LDGCC monoacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.ldgcc.monoacyl_ms2 import evaluate_ldgcc_monoacyl_review
        from ..methods.glycerolipids.ldgcc.monoacyl_ms2.library import load_ldgcc_monoacyl_rule
        result = evaluate_ldgcc_monoacyl_review(profile)
        library_sha = profile.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        if library_path.is_file():
            try:
                xml_rule = load_ldgcc_monoacyl_rule(library_path)
                result['xml_rule_binding'] = xml_rule
            except Exception:
                pass
        return result

    def ldgcc_monoacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 project_id=None, feature_id=None, spectrum_id=None,
                                 experimental_context=None, verify_native=False):
        """Plan bounded review actions for saved LDGCC candidates."""
        profile = self._build_candidate_profile(
            result_id, feature_id, spectrum_id, candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.ldgcc.monoacyl_ms2.controller import plan_ldgcc_monoacyl_actions
        plan = plan_ldgcc_monoacyl_actions(profile, executed_actions=executed_actions, step=step,
                                          verify_native=verify_native)
        return plan

    def ldgcc_monoacyl_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved LDGCC candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.ldgcc.monoacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def ldgta_monoacyl_method_review(self, result_id, candidate_ids, project_id=None,
                                    feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic LDGTA monoacyl decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.ldgta.monoacyl_ms2 import evaluate_ldgta_monoacyl_review
        from ..methods.glycerolipids.ldgta.monoacyl_ms2.library import load_ldgta_monoacyl_rule
        result = evaluate_ldgta_monoacyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path:
                xml_rule = load_ldgta_monoacyl_rule(library_path)
                result["rule_metadata"] = xml_rule
        return result

    def ldgta_monoacyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 verify_native=False, project_id=None, feature_id=None, spectrum_id=None):
        """Plan bounded review actions for saved LDGTA candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id)
        from ..methods.glycerolipids.ldgta.monoacyl_ms2.controller import plan_ldgta_monoacyl_actions
        plan = plan_ldgta_monoacyl_actions(profile, executed_actions=executed_actions, step=step,
                                          verify_native=verify_native)
        return plan

    def ldgta_monoacyl_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved LDGTA candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.ldgta.monoacyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))


    def mg_monoalkyl_method_review(self, result_id, candidate_ids, project_id=None,
                                   feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic MG monoalkyl (MG(O-)) decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.monoalkyl_ms2 import evaluate_mg_monoalkyl_review
        from ..methods.glycerolipids.mg.monoalkyl_ms2.library import load_mg_monoalkyl_rule
        result = evaluate_mg_monoalkyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_mg_monoalkyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def mg_monoalkyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                verify_native=False, project_id=None, feature_id=None,
                                spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved MG monoalkyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.monoalkyl_ms2.controller import plan_mg_monoalkyl_actions
        plan = plan_mg_monoalkyl_actions(profile, executed_actions=executed_actions, step=step,
                                         verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def mg_monoalkyl_native_check(self, result_id, candidate_id, project_id=None,
                                  feature_id=None, spectrum_id=None):
        """Re-evaluate one saved MG monoalkyl candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.mg.monoalkyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def mg_monoalkenyl_method_review(self, result_id, candidate_ids, project_id=None,
                                     feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic MG monoalkenyl (MG(P-)) decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.monoalkenyl_ms2 import evaluate_mg_monoalkenyl_review
        from ..methods.glycerolipids.mg.monoalkenyl_ms2.library import load_mg_monoalkenyl_rule
        result = evaluate_mg_monoalkenyl_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path.is_file():
                xml_rule = load_mg_monoalkenyl_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def mg_monoalkenyl_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                  verify_native=False, project_id=None, feature_id=None,
                                  spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved MG monoalkenyl candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.monoalkenyl_ms2.controller import plan_mg_monoalkenyl_actions
        plan = plan_mg_monoalkenyl_actions(profile, executed_actions=executed_actions, step=step,
                                           verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def mg_monoalkenyl_native_check(self, result_id, candidate_id, project_id=None,
                                    feature_id=None, spectrum_id=None):
        """Re-evaluate one saved MG monoalkenyl candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.mg.monoalkenyl_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def mg_dlabeled_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic MG Dlabeled FA decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.dlabeled_ms2 import evaluate_mg_dlabeled_review
        from ..methods.glycerolipids.mg.dlabeled_ms2.library import load_mg_dlabeled_rule
        result = evaluate_mg_dlabeled_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path and library_path.is_file():
                xml_rule = load_mg_dlabeled_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def mg_dlabeled_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved MG Dlabeled candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.mg.dlabeled_ms2.controller import plan_mg_dlabeled_actions
        plan = plan_mg_dlabeled_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def mg_dlabeled_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved MG Dlabeled candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.mg.dlabeled_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dg_dlabeled_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DG Dlabeled FA decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.dlabeled_ms2 import evaluate_dg_dlabeled_review
        from ..methods.glycerolipids.dg.dlabeled_ms2.library import load_dg_dlabeled_rule
        result = evaluate_dg_dlabeled_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path and library_path.is_file():
                xml_rule = load_dg_dlabeled_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def dg_dlabeled_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved DG Dlabeled candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.dlabeled_ms2.controller import plan_dg_dlabeled_actions
        plan = plan_dg_dlabeled_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dg_dlabeled_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DG Dlabeled candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dg.dlabeled_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def tg_dlabeled_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic TG Dlabeled FA decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.dlabeled_ms2 import evaluate_tg_dlabeled_review
        from ..methods.glycerolipids.tg.dlabeled_ms2.library import load_tg_dlabeled_rule
        result = evaluate_tg_dlabeled_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path and library_path.is_file():
                xml_rule = load_tg_dlabeled_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def tg_dlabeled_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved TG Dlabeled candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.dlabeled_ms2.controller import plan_tg_dlabeled_actions
        plan = plan_tg_dlabeled_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_dlabeled_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG Dlabeled candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        from ..methods.glycerolipids.tg.dlabeled_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def dg_ether_method_review(self, result_id, candidate_ids, project_id=None,
                               feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic DG EtherDG decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.ether_ms2 import evaluate_dg_ether_review
        from ..methods.glycerolipids.dg.ether_ms2.library import load_dg_ether_rule
        result = evaluate_dg_ether_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path and library_path.is_file():
                xml_rule = load_dg_ether_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def dg_ether_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                            verify_native=False, project_id=None, feature_id=None,
                            spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved DG EtherDG candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.dg.ether_ms2.controller import plan_dg_ether_actions
        plan = plan_dg_ether_actions(profile, executed_actions=executed_actions, step=step,
                                     verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def dg_ether_native_check(self, result_id, candidate_id, project_id=None,
                              feature_id=None, spectrum_id=None):
        """Re-evaluate one saved DG EtherDG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.dg.ether_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def tg_ether_method_review(self, result_id, candidate_ids, project_id=None,
                               feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic TG EtherTG decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.ether_ms2 import evaluate_tg_ether_review
        from ..methods.glycerolipids.tg.ether_ms2.library import load_tg_ether_rule
        result = evaluate_tg_ether_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path and library_path.is_file():
                xml_rule = load_tg_ether_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def tg_ether_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                            verify_native=False, project_id=None, feature_id=None,
                            spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved TG EtherTG candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.ether_ms2.controller import plan_tg_ether_actions
        plan = plan_tg_ether_actions(profile, executed_actions=executed_actions, step=step,
                                     verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_ether_native_check(self, result_id, candidate_id, project_id=None,
                              feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG EtherTG candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg.ether_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def oxtg_oxidized_method_review(self, result_id, candidate_ids, project_id=None,
                                    feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic OxTG oxidized decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.oxtg.oxidized_ms2 import evaluate_oxtg_oxidized_review
        from ..methods.glycerolipids.oxtg.oxidized_ms2.library import load_oxtg_oxidized_rule
        result = evaluate_oxtg_oxidized_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path and library_path.is_file():
                xml_rule = load_oxtg_oxidized_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def oxtg_oxidized_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                                 verify_native=False, project_id=None, feature_id=None,
                                 spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved OxTG oxidized candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.oxtg.oxidized_ms2.controller import plan_oxtg_oxidized_actions
        plan = plan_oxtg_oxidized_actions(profile, executed_actions=executed_actions, step=step,
                                          verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def oxtg_oxidized_native_check(self, result_id, candidate_id, project_id=None,
                                   feature_id=None, spectrum_id=None):
        """Re-evaluate one saved OxTG oxidized candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.oxtg.oxidized_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def tg_estolide_method_review(self, result_id, candidate_ids, project_id=None,
                                  feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic TG TG-EST decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 50:
            raise ValueError("select 1–50 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.estolide_ms2 import evaluate_tg_estolide_review
        from ..methods.glycerolipids.tg.estolide_ms2.library import load_tg_estolide_rule
        result = evaluate_tg_estolide_review(profile)
        library_sha = profile.get("library", {}).get("sha256")
        if library_sha:
            library_path = self.rule_library_path(library_sha)
            if library_path and library_path.is_file():
                xml_rule = load_tg_estolide_rule(library_path)
                result["library_binding"] = {
                    "xml_ordinal": xml_rule["xml_ordinal"],
                    "class_key": xml_rule["class_key"],
                    "subclass_key": xml_rule["subclass_key"],
                    "sha256": xml_rule["library_sha256"],
                }
        return result

    def tg_estolide_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                               verify_native=False, project_id=None, feature_id=None,
                               spectrum_id=None, experimental_context=None):
        """Plan bounded review actions for saved TG TG-EST candidates."""
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.glycerolipids.tg.estolide_ms2.controller import plan_tg_estolide_actions
        plan = plan_tg_estolide_actions(profile, executed_actions=executed_actions, step=step,
                                        verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def tg_estolide_native_check(self, result_id, candidate_id, project_id=None,
                                 feature_id=None, spectrum_id=None):
        """Re-evaluate one saved TG TG-EST candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.glycerolipids.tg.estolide_ms2.native_checks import replay_products
        return replay_products(str(library_path), library_sha or '', candidate, spectrum, package.get('identification', {}))

    def oxfa_method_review(self, result_id, candidate_ids, project_id=None,
                           feature_id=None, spectrum_id=None, experimental_context=None):
        """Execute the deterministic OxFA decision tree against an evidence profile."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.fatty_acyls.oxfa.oxfa_ms2 import evaluate_oxfa_review
        from ..methods.fatty_acyls.oxfa.oxfa_ms2.library import load_oxfa_rule
        result = evaluate_oxfa_review(profile)
        library_path = None
        library_sha = (profile.get("library") or {}).get("sha256")
        if library_sha:
            try:
                library_path = self.rule_library_path(library_sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == library_sha:
                        library_path = configured
        if library_path is not None:
            xml_rule = load_oxfa_rule(library_path)
            result["library_binding"] = {
                "status": "verified",
                "library_sha256": xml_rule["library_sha256"],
                "total_rules": xml_rule["total_rules"],
                "xml_ordinals": xml_rule["xml_ordinals"][:5],
            }
        else:
            result["library_binding"] = {"status": "not_verified", "reason": "version_bound_OxFA_XML_unavailable"}
        result["profile_scope"] = profile.get("scope")
        result["profile_fingerprint"] = profile.get("cache_fingerprint")
        return result

    def oxfa_agent_plan(self, result_id, candidate_ids, executed_actions=None, step=0,
                        project_id=None, feature_id=None, spectrum_id=None,
                        experimental_context=None, verify_native=False):
        """Return bounded next actions for the OxFA investigation Agent."""
        if not isinstance(candidate_ids, list) or not 1 <= len(candidate_ids) <= 20:
            raise ValueError("select 1–20 saved candidates")
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id,
                                            candidate_ids, project_id, experimental_context)
        from ..methods.fatty_acyls.oxfa.oxfa_ms2.controller import plan_oxfa_actions
        plan = plan_oxfa_actions(profile, executed_actions=executed_actions, step=step,
                                 verify_native=verify_native)
        plan["profile_scope"] = profile.get("scope")
        plan["profile_fingerprint"] = profile.get("cache_fingerprint")
        return plan

    def oxfa_native_check(self, result_id, candidate_id, project_id=None,
                          feature_id=None, spectrum_id=None):
        """Re-evaluate one saved OxFA candidate with the native XML scorer."""
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, [candidate_id], project_id)
        candidate = next(c for c in package.get('candidates', []) if c['candidate_id'] == candidate_id)
        library_sha = package.get('library', {}).get('sha256')
        library_path = self.rule_library_path(library_sha) if library_sha else Path(self.settings.library_path)
        from ..methods.fatty_acyls.oxfa.oxfa_ms2.native_checks import replay_products
        identification = package.get('method', {}).get('identification', {})
        return replay_products(str(library_path), library_sha, candidate, spectrum, identification)


    def render_review(self, request):
        # Query/artifact references must already belong to this workspace.
        with self.store.connection() as db:
            for qid in request.get('query_ids',[]):
                row=db.execute('SELECT request FROM queries WHERE id=?',(qid,)).fetchone()
                if not row or json.loads(row[0])['project_id']!=request['project_id']: raise ValueError('review query belongs to another project')
            for aid in request.get('artifact_ids',[]):
                artifact=db.execute('SELECT job,data FROM artifacts WHERE id=?',(aid,)).fetchone()
                if not artifact: raise ValueError('unknown review artifact')
                metadata=json.loads(artifact['data'])
                owner=metadata.get('project_id')
                if artifact['job']:
                    owner=db.execute('SELECT project FROM jobs WHERE id=?',(artifact['job'],)).fetchone()[0]
                if owner!=request['project_id']: raise ValueError('review artifact belongs to another project')
        from .reviews import render_review
        return render_review(self,request)

    def list_reviews(self, project_id, feature_id=None):
        with self.store.connection() as db:
            rows=db.execute('SELECT * FROM reviews WHERE project=?'+(' AND feature=?' if feature_id else '')+' ORDER BY created DESC LIMIT 20',
                (project_id,feature_id) if feature_id else (project_id,)).fetchall()
        return {'reviews':[{'review_id':r['id'],'feature_id':r['feature'],'created_at':r['created'],
            'markdown':json.loads(Path(r['path']).read_text(encoding='utf8'))['markdown']} for r in rows]}

    def queue_review(self, session_id, project_id, job_ids, question):
        if not question or len(question)>4000 or not job_ids: raise ValueError('provide a question and its jobs')
        for jid in job_ids:
            if self.store.job(jid)['project_id']!=project_id: raise ValueError('review job belongs to another project')
        rid=identifier('review')
        with self.store.connection() as db: db.execute('INSERT INTO pending_reviews(id,session,project,jobs,question) VALUES(?,?,?,?,?)',(rid,session_id,project_id,encode(job_ids),question))
        return {'review_id':rid}

    def pending_reviews(self, session_id):
        with self.store.connection() as db: rows=db.execute("SELECT * FROM pending_reviews WHERE session=? AND state='pending'",(session_id,)).fetchall()
        ready=[]
        for row in rows:
            jobs=[self.store.job(jid) for jid in json.loads(row['jobs'])]
            if all(j['state'] in TERMINAL-{'awaiting_input','interrupted'} for j in jobs):
                ready.append({'review_id':row['id'],'project_id':row['project'],'question':row['question'],'job_ids':[j['job_id'] for j in jobs]})
        return {'reviews':ready}

    def control_pending_review(self, review_id, action):
        if action not in ('claim','restore','cancel'): raise ValueError('invalid review action')
        state={'claim':'submitted','restore':'pending','cancel':'cancelled'}[action]
        with self.store.connection() as db:
            previous='submitted' if action=='restore' else 'pending'
            changed=db.execute('UPDATE pending_reviews SET state=? WHERE id=? AND state=?',(state,review_id,previous)).rowcount
        return {'accepted':bool(changed)}

    def bind_selection(self, session_id, selection):
        if selection is not None:
            if not isinstance(selection,dict) or any(not isinstance(selection.get(key),str) or not selection[key] for key in ('project_id','result_id','feature_id')):
                raise ValueError('selection requires project_id, result_id and feature_id')
            if len(selection.get('candidate_ids') or [])>5: raise ValueError('select at most five candidates for a review')
            detail=self.get_feature(selection['feature_id'],selection['project_id'],selection.get('spectrum_id'),
                result_id=selection['result_id'],limit=1,candidate_ids=selection.get('candidate_ids'),candidate_scope='selection')
            selection={**selection,'spectrum_id':detail['selected_spectrum_id']}
        with self.store.connection() as db:
            db.execute("INSERT OR REPLACE INTO selections VALUES(?,?)", (session_id, encode(selection)))
        return {"selection": selection}

    def bind_analysis_inputs(self, session_id, request):
        requested=AnalysisRequest.model_validate(request)
        if requested.mode=='ms2_direct': raise ValueError('submit exact MS2 with the local form before requesting a saved-result review')
        inputs=self.inputs(requested.file_ids)
        if any(i['kind']!='mzml' for i in inputs): raise ValueError('analysis selection requires registered mzML files')
        draft=requested.model_dump()
        draft['idempotency_key']=requested.idempotency_key or identifier('draft')
        selection={'kind':'analysis_inputs','request':draft,
            'files':[{'file_id':i['file_id'],'name':i['name'],'size':i['size']} for i in inputs]}
        with self.store.connection() as db: db.execute('INSERT OR REPLACE INTO selections VALUES(?,?)',(session_id,encode(selection)))
        return {'selection':selection}

    def submit_current_analysis(self, session_id, corrected_method=None):
        selection=self.get_selection(session_id)['selection']
        if not selection or selection.get('kind')!='analysis_inputs': raise ValueError('the desktop has not bound file inputs for this session')
        request=dict(selection['request'])
        if corrected_method:
            if set(corrected_method)-{'processing','alignment','identification'}: raise ValueError('only explicit scientific method corrections are accepted')
            for key,value in corrected_method.items():
                if not isinstance(value,dict): raise ValueError('method correction must contain parameter objects')
                request[key]={**request[key],**value}
            request['idempotency_key']=request['idempotency_key']+':'+hashlib.sha256(encode(corrected_method).encode()).hexdigest()
        return self.submit_analysis(request)

    def get_selection(self, session_id):
        with self.store.connection() as db: row = db.execute("SELECT data FROM selections WHERE session=?", (session_id,)).fetchone()
        return {"selection": json.loads(row[0]) if row else None}

    def import_results(self, file_ids, project_id=None, name="Imported results"):
        if not file_ids or len(set(file_ids))!=len(file_ids): raise ValueError('select distinct registered result files')
        inputs=self.inputs(file_ids)
        if any(i['kind']!='result' for i in inputs): raise ValueError('imports require registered result files')
        if project_id:
            with self.store.connection() as db:
                if not db.execute('SELECT id FROM projects WHERE id=?',(project_id,)).fetchone(): raise ValueError('unknown project_id')
        # Opening the same portable folder again should reuse its existing
        # project/index rather than create another identical import project.
        from ..provenance import sha256_file
        owners=None; found=[]
        for item in inputs:
            path=Path(item['path']);before=path.stat()
            if (before.st_size,before.st_mtime_ns)!=(item['size'],item['mtime_ns']): raise ValueError('input changed since registration; select it again')
            digest=sha256_file(path);after=path.stat()
            if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns): raise ValueError('result changed while loading')
            with self.store.connection() as db:
                matches=db.execute("SELECT p.project,p.id,p.job FROM packages p JOIN jobs j ON j.id=p.job WHERE p.sha=? AND j.state IN ('completed','partial')"+(' AND p.project=?' if project_id else ''),
                    (digest,project_id) if project_id else (digest,)).fetchall()
            projects={row['project'] for row in matches};owners=projects if owners is None else owners & projects
            found.append(matches)
        if owners:
            with self.store.connection() as db:
                owner=project_id or db.execute('SELECT id FROM projects WHERE id IN ('+','.join('?' for _ in owners)+') ORDER BY created DESC LIMIT 1',tuple(owners)).fetchone()[0]
            known=[next(row for row in matches if row['project']==owner) for matches in found]
            job_ids=list(dict.fromkeys(row['job'] for row in known))
            return {'project_id':owner,'job_ids':job_ids,'state':'completed','result_ids':[row['id'] for row in known],
                'reused':True,'model_calls':0}
        project = project_id or self.create_project(name); job = identifier("job")
        request = {"file_ids": file_ids, "project_id": project, "name": name}
        with self.store.connection() as db:
            db.execute("INSERT INTO jobs(id,project,kind,state,created,updated,request) VALUES(?,?,?,?,?,?,?)", (job, project, "import", "queued", now(), now(), encode(request)))
        return {"project_id": project, "job_ids": [job], "state": "queued"}

    def export_result(self, project_id, formats=None, query_id=None, result_id=None, plot_types=None):
        formats = formats or ["gz"]
        if set(formats) - {"gz", "tsv", "html", "zip", "png", "svg", "pdf", "evidence_json", "evidence_csv"}: raise ValueError("unsupported export format")
        job = identifier("job")
        request = {"project_id": project_id, "formats": formats, "query_id": query_id, "result_id": result_id, "plot_types": plot_types or []}
        with self.store.connection() as db:
            if not db.execute("SELECT id FROM projects WHERE id=?", (project_id,)).fetchone(): raise ValueError("unknown project_id")
            if query_id:
                row = db.execute("SELECT request FROM queries WHERE id=?", (query_id,)).fetchone()
                if not row or json.loads(row[0])["project_id"] != project_id: raise ValueError("query belongs to a different project")
            db.execute("INSERT INTO jobs(id,project,kind,state,created,updated,request) VALUES(?,?,?,?,?,?,?)", (job, project_id, "export", "queued", now(), now(), encode(request)))
        return {"job_id": job, "project_id": project_id, "state": "queued"}

    def build_plot(self, result_id, plot_type, feature_id=None, candidate_ids=None, formats=None, sample_ids=None, spectrum_id=None, project_id=None, output_dir=None, filename=None):
        from .plots import build_plot_spec, render_plot
        if plot_type=='heatmap' and not feature_id:
            package=self.matrix_package(result_id,project_id)
        else:
            package = self.feature_package(result_id,feature_id,project_id) if feature_id and plot_type not in ('project_overview','rt_mz') else self.overview_package(result_id,project_id) if plot_type in ('project_overview','rt_mz') else self.package(result_id,project_id)
        if candidate_ids and len(candidate_ids)>5: raise ValueError('select at most five candidates')
        spec = build_plot_spec(package, plot_type, feature_id, candidate_ids or [], sample_ids or [], spectrum_id)
        with self.store.connection() as db:
            owner=db.execute('SELECT project,job FROM packages WHERE id=?'+(' AND project=?' if project_id else ''),(result_id,project_id) if project_id else (result_id,)).fetchone()
        return self._save_plot(spec,formats,owner['job'],{'result_id':result_id,'project_id':owner['project']},output_dir=output_dir,filename=filename)

    def cached_context(self, result_id, project_id=None):
        with self.store.connection() as db:
            rows=db.execute('SELECT p.project,p.path,c.source_size,c.source_mtime,c.header FROM packages p '
                'LEFT JOIN package_contexts c ON c.project=p.project AND c.package=p.id WHERE p.id=?'+
                (' AND p.project=?' if project_id else ''),(result_id,project_id) if project_id else (result_id,)).fetchall()
        if len(rows)!=1: raise ValueError("select the result's project_id")
        row=rows[0];stat=Path(row['path']).stat()
        if row['header'] is None or (row['source_size'],row['source_mtime'])!=(stat.st_size,stat.st_mtime_ns):
            with self._summary_lock:
                package=self.package(result_id,row['project'])
                from .feature_cache import index_feature_packets
                with self.store.connection() as db: index_feature_packets(db,row['project'],row['path'],package)
            return self.cached_context(result_id,row['project'])
        return row

    def feature_package(self, result_id, feature_id, project_id=None):
        context=self.cached_context(result_id,project_id)
        with self.store.connection() as db:
            row=db.execute('SELECT payload FROM feature_packets WHERE project=? AND package=? AND feature=?',
                (context['project'],result_id,feature_id)).fetchone()
        if row is None: raise ValueError('feature does not belong to selected result')
        from .feature_cache import decode_packet
        return decode_packet(context['header'],row['payload'])

    def overview_package(self, result_id, project_id=None):
        context=self.cached_context(result_id,project_id)
        with self.store.connection() as db:
            features=[json.loads(row[0]) for row in db.execute('SELECT data FROM features WHERE project=? AND package=? ORDER BY rowid', (context['project'],result_id))]
        return {**json.loads(context['header']),'features':features}

    def matrix_package(self, result_id, project_id=None):
        """Read the same displayed matrix from its scoped quantitative index."""
        context=self.cached_context(result_id,project_id)
        package=self.overview_package(result_id,context['project'])
        package['quantification']=[]
        with self.store.connection() as db:
            cur = db.execute(
                "SELECT f.id FROM features f "
                "JOIN quant_values q ON q.project = f.project AND q.feature = f.id "
                "WHERE f.project = ? AND f.package = ? AND f.status = 'candidate' AND f.name IS NOT NULL AND f.name != '' "
                "GROUP BY f.id ORDER BY SUM(q.area) DESC LIMIT 50",
                (context['project'], result_id)
            )
            ids = [r[0] for r in cur.fetchall()]
            if len(ids) < 10:
                cur = db.execute(
                    "SELECT f.id FROM features f "
                    "JOIN quant_values q ON q.project = f.project AND q.feature = f.id "
                    "WHERE f.project = ? AND f.package = ? "
                    "GROUP BY f.id ORDER BY SUM(q.area) DESC LIMIT 50",
                    (context['project'], result_id)
                )
                ids = [r[0] for r in cur.fetchall()]
            if not ids and package.get('features'):
                cur = db.execute(
                    "SELECT feature FROM quant_values WHERE project = ? "
                    "GROUP BY feature ORDER BY SUM(area) DESC LIMIT 50",
                    (context['project'],)
                )
                ids = [r[0] for r in cur.fetchall()]
            if not ids and package.get('features'):
                ids = [feature['feature_id'] for feature in package['features'][:50]]

            if ids:
                rows=db.execute('SELECT feature,sample,status,area,height FROM quant_values WHERE project=? AND feature IN ('+
                    ','.join('?' for _ in ids)+') ORDER BY rowid',(context['project'],*ids))
                package['quantification']=[{'feature_id':row['feature'],'sample_id':row['sample'],'status':row['status'],
                    'area':row['area'],'height':row['height']} for row in rows]
        return package

    def build_project_plot(self, project_id, plot_type='project_overview', formats=None):
        from .plots import COLORS
        if plot_type not in ('project_overview','rt_mz'): raise ValueError('select a result package for a quantitative matrix')
        summary=self.project_summary(project_id)
        labels={'candidate':'有候选','no_ms2':'无 MS2','no_candidate':'无候选','failed':'计算失败'}
        spec={'version':'1.0','plot_type':plot_type,'project_id':project_id,'feature_id':None,
            'candidate_ids':[],'title':'项目特征概况','subtitle':f"{summary['feature_count']} 个特征 · {summary['result_count']} 个结果包",'labels':[],'evidence_rows':[]}
        if plot_type=='project_overview':
            counts=summary['feature_status']
            spec.update(x_label='特征状态',y_label='特征数',categories=[labels[k] for k in counts],
                series=[{'name':'特征数','kind':'bar','color':COLORS['primary'],'data':list(counts.values())}])
        else:
            CLASS_PALETTES = {
                'PC': ['#1d4ed8', '#2563eb', '#3b82f6', '#60a5fa'],
                'PE': ['#b45309', '#d97706', '#f59e0b', '#fbbf24'],
                'TG': ['#047857', '#059669', '#10b981', '#34d399'],
                'DG': ['#0f766e', '#0d9488', '#14b8a6', '#2dd4bf'],
                'SM': ['#6d28d9', '#7c3aed', '#8b5cf6', '#a78bfa'],
                'Cer': ['#be123c', '#e11d48', '#f43f5e', '#fb7185'],
                'PS': ['#86198f', '#a21caf', '#c026d3', '#d946ef'],
                'PG': ['#4d7c0f', '#65a30d', '#84cc16', '#a3e635'],
                'PI': ['#0369a1', '#0284c7', '#0ea5e9', '#38bdf8'],
            }
            FALLBACK_COLORS = ['#087f8c', '#cf534f', '#df9a3b', '#5575ae', '#6366f1', '#14b8a6']
            with self.store.connection() as db:
                rows = db.execute('SELECT rt,mz,status,class_key,name FROM features WHERE project=? AND rt IS NOT NULL ORDER BY id',(project_id,)).fetchall()
            groups = {}
            for r in rows:
                cls = r['class_key'] or '未鉴定'
                if cls not in groups:
                    groups[cls] = []
                groups[cls].append(r)
            series_list = []
            sorted_classes = sorted([k for k in groups if k != '未鉴定'], key=lambda k: -len(groups[k]))
            if '未鉴定' in groups:
                sorted_classes.append('未鉴定')
            for idx, cls in enumerate(sorted_classes):
                items = groups[cls]
                if cls == '未鉴定':
                    color = '#94a3b8'
                    pts = [{'value': [it['rt'], it['mz']], 'name': it['name'] or '未鉴定'} for it in items]
                else:
                    palette = CLASS_PALETTES.get(cls) or [FALLBACK_COLORS[idx % len(FALLBACK_COLORS)]]
                    color = palette[0]
                    pts = [{'value': [it['rt'], it['mz']], 'itemStyle': {'color': palette[i % len(palette)]}, 'name': it['name'] or cls} for i, it in enumerate(items)]
                series_list.append({'name': f'{cls} ({len(items)})', 'kind': 'scatter', 'color': color, 'data': pts})
            spec.update(title='项目 RT / m/z 分布', x_label='保留时间 (min)', y_label='m/z', series=series_list)
        return self._save_plot(spec,formats,None,{'project_id':project_id})

    def _save_plot(self, spec, formats, job_id, metadata, output_dir=None, filename=None):
        from .plots import render_plot
        if any(fmt not in ('png','svg','pdf') for fmt in formats or []): raise ValueError('unsupported plot format')
        artifact_id = identifier("artifact")
        directory = self.store.root / "plots" / artifact_id
        directory.mkdir(parents=True, exist_ok=True)
        atomic_json(directory / "plot.json", spec)
        outputs = []
        saved_paths = []
        for fmt in formats or []:
            if fmt not in ("png", "svg", "pdf"): raise ValueError("unsupported plot format")
            path = render_plot(spec, directory / ("figure." + fmt))
            asset_id = identifier("asset")
            media = {"png": "image/png", "svg": "image/svg+xml", "pdf": "application/pdf"}[fmt]
            with self.store.connection() as db:
                db.execute("INSERT INTO artifacts VALUES(?,?,?,?,?)", (asset_id, job_id, str(path), media, encode({"plot_id": artifact_id, **metadata})))
            outputs.append({"asset_id": asset_id, "format": fmt, "media_type": media})
            if output_dir:
                try:
                    import shutil
                    out_p = Path(output_dir)
                    out_p.mkdir(parents=True, exist_ok=True)
                    out_name = Path(filename).stem + f".{fmt}" if filename else f"spectrum_{artifact_id}.{fmt}"
                    out_file = out_p / out_name
                    shutil.copy2(path, out_file)
                    saved_paths.append(str(out_file))
                except Exception as e:
                    import logging
                    logging.getLogger(__name__).warning("Failed to copy plot to %s: %s", output_dir, e)
        res = {"plot_id": artifact_id, "plot_spec": spec, "assets": outputs}
        if saved_paths:
            res["saved_paths"] = saved_paths
        return res

    def list_results(self, project_id):
        with self.store.connection() as db: rows = db.execute("SELECT id,name,job,summary FROM packages WHERE project=? ORDER BY rowid", (project_id,)).fetchall()
        return {"results": [{"result_id": r["id"], "name": r["name"], "job_id": r["job"], "summary": json.loads(r["summary"])} for r in rows]}

    def asset(self, asset_id):
        with self.store.connection() as db: row = db.execute("SELECT path,media_type FROM artifacts WHERE id=?", (asset_id,)).fetchone()
        if not row: raise ValueError("unknown asset")
        return dict(row)
