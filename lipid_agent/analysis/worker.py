"""Isolated complete workflows with atomic stage and per-spectrum checkpoints."""
from __future__ import annotations

from dataclasses import asdict
import json
import os
from pathlib import Path
import sys
import time

from ..config import Settings
from ..engine_adapter import LipidExplorerEngine
from ..schemas import normalize_payload
from ..provenance import sha256_file, digest_json
from .service import AnalysisService
from .store import atomic_json, encode
from .packages import empty_package, stable_id, filename, peaks, add_identification, finalize, write_package
from .semantics import FragmentCatalog
from .contracts import normalize_direct
from .identification_pool import identify_pending
from .identification_journal import IdentificationJournal, save_record
from .checkpoints import native_dict, atomic_checkpoint, read_native
from .outputs import prepare_output_directory, publish_result, copy_validated_result

class Cancelled(Exception):
    pass

def check_cancel(store, job_id):
    if store.cancelled(job_id): raise Cancelled()

class WorkerMonitor:
    """Poll cancellation and publish progress without a transaction per feature.

    Checkpoints remain durable per spectrum. Only display progress is coalesced.
    Poll deadlines use wall time, so fast/no-MS2 features do not open thousands
    of SQLite connections and slower computations still check between calls.
    """
    def __init__(self, store, job_id, interval=.25):
        self.store=store; self.job_id=job_id; self.interval=interval
        self.next_cancel=0.; self.next_progress=0.

    def check(self):
        current=time.monotonic()
        if current>=self.next_cancel:
            check_cancel(self.store,self.job_id)
            self.next_cancel=current+self.interval

    def publish(self, *, force=False, **values):
        current=time.monotonic()
        if force or current>=self.next_progress:
            self.store.update(self.job_id,**values)
            self.next_progress=current+self.interval

def fingerprint_inputs(service, file_ids):
    inputs = service.inputs(file_ids)
    for item in inputs:
        path = Path(item["path"]); stat = path.stat()
        if stat.st_size != item["size"] or stat.st_mtime_ns != item["mtime_ns"]:
            raise ValueError("input changed since registration; select it again")
        item["sha256"] = sha256_file(path)
        end = path.stat()
        if end.st_size != stat.st_size or end.st_mtime_ns != stat.st_mtime_ns:
            raise ValueError("input changed during fingerprinting")
        with service.store.connection() as db:
            db.execute("UPDATE inputs SET data=? WHERE id=?", (encode({k: v for k, v in item.items() if k != "file_id"}), item["file_id"]))
    return inputs

def feature_record(package, native, sample_id, alignment=False):
    index = native.get("alignment_id") if alignment else native["peak_id"]
    fid = stable_id("feature", package["result_id"], index)
    return {"feature_id": fid, "sample_id": sample_id,
        **{k: native.get(k) for k in ("peak_id", "alignment_id", "precursor_mz", "rt", "rt_left", "rt_right",
            "area", "area_above_baseline", "height", "signal_to_noise", "ms1_scan", "ms2_scan", "isotope_weight_number",
            "detected_count", "fill_percentage", "representative_peak_id")},
        "spectrum_ids": [], "status": "no_ms2"}

def append_trace(package, feature_id, sample_id, trace):
    if trace:
        package["traces"].append({**trace, "trace_id": stable_id("trace", feature_id, sample_id),
            "feature_id": feature_id, "sample_id": sample_id})

def source_scan_reference(feature, ce, primary, options, aligned=False, representative=0):
    """Resolve native scan provenance independently of a processed collection ID."""
    source = feature
    if aligned:
        values = feature.get('values') or []
        if not 0 <= representative < len(values): return None
        source = values[representative]
    candidates = {int(scan) for scan, energy in source.get('ms2_scan_ce', [])
        if isinstance(scan, int) and scan >= 0 and ce is not None and abs(float(energy)-float(ce)) < 1e-6}
    if len(candidates) == 1: return next(iter(candidates))
    if candidates: return None
    scan = source.get('ms2_scan')
    # CE=0 can be the processing pipeline's default bucket, not measured 0 eV.
    if primary and str(options.acquisition_type).upper() == 'DDA' and options.target_collision_energy < 0 and ce in (None,0,0.0):
        return scan if isinstance(scan,int) and scan >= 0 else None
    return None

def ce_spectra(native, feature, aligned=False, collection_index=None):
    if aligned:
        all_ce = feature.get("ms2_by_collision_energy") or []
        if all_ce:
            return [(item["collision_energy"], item["spectrum"], item["raw_spectrum_id"], item["collision_energy"] == feature.get("primary_collision_energy")) for item in all_ce]
    else:
        all_ce = []
        for collection in native.get("ms2_collections", []):
            item = collection_index[collection['collision_energy']].get(feature['peak_id']) if collection_index is not None else next((s for s in collection['spectra'] if s['peak_id']==feature['peak_id']),None)
            if item:
                ce = collection["collision_energy"]
                all_ce.append((ce, item["spectrum"], item["raw_spectrum_id"], ce == native.get("primary_collision_energy")))
        if all_ce: return all_ce
    return [(None, feature.get("ms2", []), feature.get("ms2_raw_spectrum_id", feature.get("ms2_scan")), True)]


def spectrum_payloads(package, native, inputs, sample_ids, method, aligned, collection_index):
    """Yield the same exact observations and IDs used by ordered package assembly."""
    for raw_feature in native['features']:
        representative = raw_feature['representative_file_id'] if aligned else 0
        feature = feature_record(package, raw_feature, sample_ids[representative], aligned)
        for ce, observed, raw_id, _ in ce_spectra(native, raw_feature, aligned, collection_index):
            if not observed:
                continue
            spec_id = stable_id('spectrum', feature['feature_id'], ce, raw_id)
            payload = {'record_id': spec_id, 'precursor_mz': feature['precursor_mz'],
                       'ms2': peaks(observed), **method['identification']}
            payload['polarity'] = native.get('ion_mode', method['processing']['ion_mode'])
            yield spec_id, payload

def execute_analysis(service, job):
    from LipidExplorer.dataprocess import process_mzml_native, align_mzml_native
    from LipidExplorer.dataprocess.prossmzml.contracts import MzmlProcessingOptions
    from LipidExplorer.dataprocess.align.contracts import MzmlAlignmentOptions
    from LipidExplorer.dataprocess.prossmzml.acquisition import chromatographic_deconvolution
    store = service.store; job_id = job["job_id"]; request = job["request"]
    monitor=WorkerMonitor(store,job_id)
    directory = store.directory(job_id)
    output_directory = prepare_output_directory(request.get('output_directory'))
    store.update(job_id, state="inspecting", progress={"stage": "input_fingerprint"})
    inputs = fingerprint_inputs(service, request["file_ids"])
    references=fingerprint_inputs(service,[request['msp_library_file_id']]) if request.get('msp_library_file_id') else []
    method = service.resolve_method(request, inputs)
    atomic_json(directory / "effective_method.json", method)
    if method["missing"]:
        store.update(job_id, state="awaiting_input", progress={"missing_fields": method["missing"]})
        return
    check_cancel(store, job_id)
    selected_library=method['identification'].get('rule_selection')
    library_path=service.rule_library_path(selected_library['library_sha256']) if selected_library else service.settings.library_path
    engine = LipidExplorerEngine(library_path)
    manifest = engine.validate()
    # Include native sources, not a historical MS-DIAL version string.
    import LipidExplorer.dataprocess as dp
    native_root = Path(dp.__file__).parent
    manifest["dataprocess"] = {"source_sha256": digest_json({str(p.relative_to(native_root)): sha256_file(p) for p in sorted(native_root.rglob("*.py"))}), "backend": "native_python"}
    service_sources={f'analysis/{p.name}':sha256_file(p) for p in sorted(Path(__file__).parent.glob('*.py'))}
    for name in ('engine_adapter.py','schemas.py','config.py'):
        service_sources[name]=sha256_file(Path(__file__).parent.parent/name)
    manifest['service'] = {'source_sha256':digest_json(service_sources)}
    manifest['reference_inputs']=references
    import platform
    from importlib.metadata import version, PackageNotFoundError
    dependencies={}
    for dependency in ('pydantic','mcp','numpy','numba','llvmlite','rdkit','matplotlib','lxml','psutil'):
        try: dependencies[dependency]=version(dependency)
        except PackageNotFoundError: dependencies[dependency]='not_installed'
    manifest['runtime']={'python':platform.python_version(),'platform':platform.platform(),'dependencies':dependencies}
    manifest['pc_audit_application']='applied' if service.settings.pc_audit_apply else 'shadow'
    if request.get('source_selection'): manifest['source_selection']=request['source_selection']
    if service.settings.fragment_review_path:
        manifest['fragment_review_sha256']=sha256_file(service.settings.fragment_review_path)
    identity = digest_json({"inputs": inputs, "method": method, "library": manifest, "mode": request["mode"], "spectrum": request.get("spectrum")})
    original_identity = directory / 'execution_identity.json'
    if original_identity.is_file() and json.loads(original_identity.read_text()) != identity:
        raise ValueError('输入、规则库或计算代码已变化，不能作为原任务恢复；请提交新的分析版本。')
    atomic_json(original_identity,identity)
    catalog = FragmentCatalog(manifest["sha256"], service.settings.fragment_review_path, library_path)
    name = Path(inputs[0]["path"]).stem if request["mode"] == "mzml_independent" else request["name"]
    package = empty_package(job["project_id"], job_id, name, request["mode"], method, inputs, manifest)
    package['experimental_context'] = request.get('experimental_context') or {'derivatization': 'unknown'}
    primary_samples = request.get("samples") or [{"file_id": i["file_id"], "name": Path(i["name"]).stem} for i in inputs]
    sample_ids = []
    for s in primary_samples:
        sid = s.get("sample_id") or stable_id("sample", job["project_id"], s["file_id"])
        sample_ids.append(sid); package["samples"].append({**s, "sample_id": sid})
    if request["mode"] == "ms2_direct":
        record, config = normalize_direct(request['spectrum'],request.get('identification', {}))
        feature = {"feature_id": stable_id("feature", package["result_id"], 0), "sample_id": None,
            "precursor_mz": record.precursor_mz, "rt": record.rt, "area": record.area, "height": record.height,
            "spectrum_ids": [], "status": "no_candidate"}
        package["features"].append(feature)
        store.update(job_id, state="identifying", progress={"completed": 0, "total": 1})
        direct_checkpoint = directory / 'direct_engine_result.json'
        if direct_checkpoint.is_file(): result=json.loads(direct_checkpoint.read_text(encoding='utf8'))
        else:
            result = engine.identify(record, config)
            atomic_json(direct_checkpoint, result)
        add_identification(package, feature, {"spectrum_id": stable_id("spectrum", feature["feature_id"], 0),
            "feature_id": feature["feature_id"], "sample_id": None, "precursor_mz": record.precursor_mz,
            "polarity": record.polarity or config.polarity, "adduct": record.adduct or config.adduct,
            'charge':record.charge,'collision_energy':record.collision_energy,
            "is_primary": True, "peaks": [p.model_dump() for p in record.ms2],
            "input_provided": {"polarity": record.polarity is not None or config.polarity is not None, "adduct": record.adduct is not None or config.adduct is not None}}, result, catalog)
        total = 1
    else:
        options = MzmlProcessingOptions(**method["processing"])
        checkpoint = directory / "native_snapshot.bin"
        identity_file = directory / "native_identity.json"
        native = None
        if checkpoint.is_file() and identity_file.is_file() and json.loads(identity_file.read_text()) == identity:
            native = read_native(checkpoint)
        if native is None:
            def progress(value):
                check_cancel(store, job_id)
                store.update(job_id, progress={"stage": "processing", "percent": value})
            if request["mode"] == "mzml_independent":
                store.update(job_id, state="processing")
                native_result = process_mzml_native(inputs[0]['path'], options, progress=progress)
                native = native_dict(native_result)
                del native_result
            else:
                store.update(job_id, state="aligning", progress={"stage": "native_process_and_alignment", "file_count": len(inputs)})
                native = native_dict(align_mzml_native([i["path"] for i in inputs], options, MzmlAlignmentOptions(**method["alignment"])))
                package["reference_sample_id"] = sample_ids[native["reference_file_id"]]
            atomic_checkpoint(checkpoint,native)
            atomic_json(identity_file, identity)
            import gc
            gc.collect()
        if request["mode"] == "mzml_alignment": package["reference_sample_id"] = sample_ids[native["reference_file_id"]]
        collection_index={c['collision_energy']:{s['peak_id']:s for s in c['spectra']} for c in native.get('ms2_collections',[])}
        total = sum(bool(p) for f in native["features"] for _, p, _, _ in ce_spectra(native, f, request["mode"] == "mzml_alignment",collection_index))
        workers = service.settings.identification_workers
        if workers > 1:
            def identification_progress(count):
                monitor.check()
                monitor.publish(force=count in (0,total), state='identifying', progress={'completed': count, 'total': total,
                    'feature_count': len(native['features']), 'workers': workers})
            identification_progress(0)
            identify_pending(spectrum_payloads(package, native, inputs, sample_ids, method,
                request['mode'] == 'mzml_alignment', collection_index), library=library_path,
                workers=workers, identity=identity, directory=directory,
                check_cancel=monitor.check, progress=identification_progress)
        journal = IdentificationJournal(directory)
        from .acquisition_context import AcquisitionIndexCache, enrich_spectrum_context
        acquisition_cache = AcquisitionIndexCache()
        completed = 0
        for raw_feature in native["features"]:
            monitor.check()
            aligned = request["mode"] == "mzml_alignment"
            representative = raw_feature["representative_file_id"] if aligned else 0
            sid = sample_ids[representative]
            feature = feature_record(package, raw_feature, sid, aligned)
            feature['native_metadata']={k:v for k,v in raw_feature.items() if k not in ('values','ms1_eic','ms2','ms2_by_collision_energy')}
            if aligned:
                feature["representative_sample_id"] = sid
                representative_value=raw_feature['values'][representative]
                for key in ('height','area','rt_left','rt_right','signal_to_noise','ms1_scan','ms2_scan'):
                    feature[key]=representative_value.get(key)
                feature['quant_source']='representative_sample'
                for value in raw_feature["values"]:
                    v = {k: v for k, v in value.items() if k != "ms1_eic"}
                    valid_gap = value["gap_filled"] and value["peak_id"] == -2
                    state = "detected" if value["detected"] else "gap_filled" if valid_gap else "missing"
                    v.update(feature_id=feature["feature_id"], sample_id=sample_ids[value["file_id"]], status=state,
                        gap_fill_attempted=value["gap_filled"])
                    # Missing measurements are null; true measured zero remains zero.
                    if state == "missing": v.update(area=None, height=None)
                    package["quantification"].append(v)
                    append_trace(package, feature["feature_id"], v["sample_id"], value.get("ms1_eic"))
            else: append_trace(package, feature["feature_id"], sid, raw_feature.get("ms1_eic"))
            package["features"].append(feature)
            for ce, observed, raw_id, primary in ce_spectra(native, raw_feature, aligned,collection_index):
                if not observed: continue
                spec_id = stable_id("spectrum", feature["feature_id"], ce, raw_id)
                spectrum = {"spectrum_id": spec_id, "feature_id": feature["feature_id"], "sample_id": sid,
                    "source_file_id": inputs[representative]["file_id"], "source_peak_id": raw_feature.get("representative_peak_id", raw_feature.get("peak_id")),
                    "raw_spectrum_id": raw_id, "collision_energy": ce, "is_primary": primary,
                    'spectrum_kind':'native_processed_ms2',
                    'deconvolution_status': 'unknown' if chromatographic_deconvolution(options) else 'not_requested',
                    'deconvolution_requested': chromatographic_deconvolution(options),
                    'source_scan_index': source_scan_reference(raw_feature,ce,primary,options,aligned,representative),
                    'acquisition_type':options.acquisition_type,
                    "precursor_mz": feature["precursor_mz"], "polarity": native.get("ion_mode", options.ion_mode),
                    "peaks": peaks(observed), "adduct": method['identification'].get('adduct'),
                    "input_provided": {"polarity": True, "adduct": method['identification'].get('adduct') is not None}}
                if spectrum['source_scan_index'] is not None:
                    spectrum['acquisition_context'] = enrich_spectrum_context(spectrum,inputs[representative],
                        store.root / 'cache' / 'acquisition', index_cache=acquisition_cache)
                payload = {"record_id": spec_id, "precursor_mz": feature["precursor_mz"], "polarity": spectrum["polarity"],
                    "ms2": spectrum["peaks"], **method["identification"]}
                payload["polarity"] = spectrum["polarity"]  # Don't overwrite inspected polarity with config null.
                key = digest_json({"identity": identity, "spectrum": payload})
                lengths={name:len(package[name]) for name in ('spectra','candidates','matches','assessments','engine_snapshots')}
                feature_spectra=len(feature['spectrum_ids'])
                try:
                    saved = journal.read(spec_id, key)
                    if saved and 'error' in saved: raise RuntimeError(saved['error'])
                    result = saved['result'] if saved else None
                    if result is None:
                        record, config = normalize_payload(payload)
                        result = engine.identify(record, config)
                        save_record(directory, spec_id, key, {"key": key, "result": result})
                    add_identification(package, feature, spectrum, result, catalog)
                except Cancelled: raise
                except Exception as exc:
                    for collection,length in lengths.items(): del package[collection][length:]
                    del feature['spectrum_ids'][feature_spectra:]
                    # Keep actual observations even when their engine call cannot complete.
                    observed_spectrum={**spectrum,'peaks':peaks(observed),'status':'failed','error':str(exc)}
                    add_identification(package,feature,observed_spectrum,{'results':[],'error':str(exc)},catalog)
                    feature["status"] = "failed"; feature.setdefault("errors", []).append({"spectrum_id": spec_id, "message": str(exc)})
                completed += 1
                progress = {"completed": completed, "total": total, "feature_count": len(native["features"]), 'workers': workers}
                if workers > 1: progress.update(completed=total, stage='evidence', evidence_completed=completed)
                monitor.publish(force=completed==total, state="identifying", progress=progress)
        journal.close()
    check_cancel(store, job_id)
    store.update(job_id, state="assessing", progress={"completed": total, "total": total})
    from .pc_application import apply_pc_audit_policy
    apply_pc_audit_policy(package, apply=service.settings.pc_audit_apply)
    finalize(package)
    store.update(job_id, state="rendering")
    from .plots import build_plot_spec, render_plot
    if request["mode"] == "ms2_direct":
        feature = package["features"][0]
        kind = "ms2_match" if feature.get("top_candidate_id") else "ms2_overview"
        spec = build_plot_spec(package, kind, feature["feature_id"], [feature["top_candidate_id"]] if feature.get("top_candidate_id") else [], [])
    else: spec = build_plot_spec(package, "project_overview", None, [], [])
    package["plot_specs"] = [spec]
    output = directory / filename(name, request["mode"] == "mzml_alignment", request.get('result_format', 'gz'))
    write_package(output, package)
    service.index_package(job["project_id"], job_id, output, package)
    # Preview construction uses the same data as the interactive plot, with no LLM.
    try:
        plot = service._save_plot(spec, ['png'], job_id,
            {'result_id': package['result_id'], 'project_id': job['project_id']})
        preview_error=None
    except Exception as exc:
        plot={'plot_id':None,'assets':[]}; preview_error={'code':'PREVIEW_FAILED','message':str(exc)}
    try:
        published = publish_result(output, output_directory, package['result_id'])
        publication_error = None
    except Exception as exc:
        published = output
        publication_error = {'code': 'OUTPUT_SAVE_FAILED', 'message': '工作区结果已保存，但所选目录保存失败：'+str(exc), 'retryable': True}
    results = [{"result_id": package["result_id"], "filename": published.name, 'output_path': str(published),
        'result_format': request.get('result_format', 'gz'), "summary": package["summary"], "plot": {"plot_id": plot["plot_id"], "assets": plot["assets"]}}]
    # If all spectra/features completed execution, mark completed; individual misses/errors do not fail the task
    state = "partial" if (completed < total) else "completed"
    store.update(job_id, state=state, progress={"completed": total, "total": total}, results=results,error=publication_error or preview_error)

def execute_import(service, job):
    from .packages import read_package
    results = []; failed = []
    inputs = service.inputs(job["request"]["file_ids"])
    for i, item in enumerate(inputs):
        check_cancel(service.store, job["job_id"])
        try:
            item=fingerprint_inputs(service,[item['file_id']])[0]
            source_info={}
            package = read_package(item["path"], max_uncompressed_bytes=service.settings.max_result_bytes, source_info=source_info)
            result_format='gz' if source_info.get('converted') or item['path'].lower().endswith(('.gz', '.zip')) else 'json'
            target = service.store.directory(job["job_id"]) / filename(Path(item['name']).stem+'_'+item['file_id'][-8:],result_format=result_format)
            if source_info['converted']:write_package(target, package)
            else:copy_validated_result(item['path'],target,item['sha256'])
            rid = service.index_package(job["project_id"], job["job_id"], target, package)
            results.append({"file_id": item["file_id"], "result_id": rid, "summary": package["summary"]})
        except Exception as exc: failed.append({"file_id": item["file_id"], "message": str(exc)})
        service.store.update(job["job_id"], state="processing", progress={"completed": i + 1, "total": len(inputs), "errors": failed})
    service.store.update(job["job_id"], state="partial" if failed and results else "failed" if failed else "completed", results=results, error={"files": failed} if failed else None)

def main():
    from .runtime import configure_compute_qos
    compute_qos = configure_compute_qos()
    settings = Settings.from_env()
    if os.name == "posix" and settings.worker_memory_mb:
        import resource
        maximum = settings.worker_memory_mb * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (maximum, maximum))
    service = AnalysisService(settings); job_id = sys.argv[1]
    try:
        job = service.store.job(job_id)
        atomic_json(service.store.directory(job_id) / 'runtime_status.json', {'compute_qos': compute_qos})
        check_cancel(service.store, job_id)
        if job["kind"] == "analysis": execute_analysis(service, job)
        elif job["kind"] == "import": execute_import(service, job)
        elif job["kind"] == "export":
            from .exports import execute_export
            execute_export(service, job)
        elif job["kind"] == "deconvolution": service.execute_deconvolution(job)
        else: raise ValueError("unknown job kind")
    except Cancelled:
        service.store.update(job_id, state="cancelled")
    except Exception as exc:
        service.store.update(job_id, state="failed", error={"code": getattr(exc, "code", "COMPUTATION_FAILED"), "message": str(exc), "retryable": True})
        import traceback
        traceback.print_exc(file=sys.stderr)

if __name__ == "__main__": main()
