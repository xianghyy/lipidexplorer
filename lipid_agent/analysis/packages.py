"""Self-contained LipidExplorer GZ results and honest legacy conversion."""
from __future__ import annotations

from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile
import io
import math

from .store import now, encode, identifier
from .semantics import FragmentCatalog, assess

FORMAT = "lipidexplorer_result"
VERSION = "1.0"
ENTITIES = ("samples", "features", "spectra", "candidates", "matches", "fragment_annotations", "assessments", "quantification", "traces", "plot_specs",'engine_snapshots')

def stable_id(prefix, *values):
    return prefix + "_" + hashlib.sha256(encode(values).encode()).hexdigest()[:32]

def _ordinal_id_factory(prefix, owner):
    """Keep the existing SHA256 over exactly the same compact JSON bytes."""
    shared = hashlib.sha256((encode([owner])[:-1] + ",").encode("utf8"))

    def ordinal_id(ordinal):
        if type(ordinal) is not int:
            return stable_id(prefix, owner, ordinal)
        current = shared.copy()
        current.update(str(ordinal).encode("ascii") + b"]")
        return prefix + "_" + current.hexdigest()[:32]

    return ordinal_id

def filename(name, alignment=False, result_format='gz'):
    safe = re.sub(r"[^\w.\-]+", "_", Path(name).stem, flags=re.UNICODE).strip("._")[:120] or "result"
    return f"lipidexplorer_{safe}{'_alignment' if alignment else ''}.json" + ('.gz' if result_format == 'gz' else '')

def empty_package(project_id, job_id, name, mode, method, inputs, manifest):
    return {"format": FORMAT, "version": VERSION, "result_type": mode,
        "result_id": stable_id("result", job_id, name, mode), "project_id": project_id,
        "job_id": job_id, "name": name, "created_at": now(), "inputs": inputs,
        "method": method, "library": manifest,
        "execution": {"backend": "native_python", "agent_called": False},
        "summary": {}, **{key: [] for key in ENTITIES}}

def peaks(raw):
    result = []
    for p in raw or []:
        if isinstance(p, dict): result.append({"mz": float(p["mz"]), "intensity": float(p["intensity"])})
        elif isinstance(p, (list, tuple)): result.append({"mz": float(p[0]), "intensity": float(p[1])})
        else: result.append({"mz": float(p.mz), "intensity": float(p.intensity)})
    return result

def add_identification(package, feature, spectrum, result, catalog):
    """Normalize exact match events, keeping all aliases for each observed peak."""
    spec_id = spectrum["spectrum_id"]
    peak_id = _ordinal_id_factory("peak", spec_id)
    spectrum["peaks"] = [{**p, "peak_id": peak_id(i), "index": i} for i, p in enumerate(spectrum["peaks"])]
    package["spectra"].append(spectrum)
    package.setdefault('engine_snapshots',[]).append({'spectrum_id':spec_id,'result':result})
    feature.setdefault("spectrum_ids", []).append(spec_id)
    spectrum["candidate_ids"] = []
    for index, row in enumerate(result.get("results", result.get("candidates", []))):
        details = row.get("details") or {}
        rule_index = details.get("rule_local_index", row.get("rule_local_index"))
        cid = stable_id("candidate", spec_id, rule_index, index, row.get("class_keyID"), row.get("adduct"))
        candidate = {k: v for k, v in row.items() if k not in ("details", "matched_details", "candidate_id", "confidence")}
        candidate.update(candidate_id=cid, spectrum_id=spec_id, feature_id=feature["feature_id"],
            rank=index + 1, name=row.get("reported_name") or row.get("name") or row.get("class_keyID") or "Unknown",
            display_name=row.get("reported_name") or row.get("display_name") or row.get("name") or row.get("class_keyID") or "Unknown",
            score=next((row.get(k) for k in ('final_score','score','total_score','id_score') if row.get(k) is not None),0), rule_local_index=rule_index,
            score_components=details.get("scoring", {}), scoring_strict=details.get("scoring_strict", {}))
        # Retain the engine's concrete variable bindings. Names alone are not
        # a substitute for the bindings used to calculate matched products.
        for key in ('variables_sub_key', 'variables_modifications', 'evidence_scope',
                    'ms2_structural_evidence', 'evidence_conditions', 'evidence_gate'):
            if key in details:
                candidate[key] = details[key]
        products = (details.get("rule") or {}).get("product_ions", [])
        spectrum["candidate_ids"].append(cid)
        package["candidates"].append(candidate)
        # Deduplicate matches per physical peak so that 1 observed peak = 1 clean match entry
        grouped_cmatches = {}
        for ordinal, matched in enumerate(details.get("matched", row.get("matched_details", []))):
            pi = matched.get("product_local_index")
            product = products[pi] if isinstance(pi, int) and 0 <= pi < len(products) else None
            annotation = catalog.annotate(rule_index, pi, product, row.get("class_key", "")) if product and rule_index is not None else None
            peak_index = matched.get("peak_index")
            exact_identity = isinstance(peak_index, int) and 0 <= peak_index < len(spectrum["peaks"])
            if not exact_identity:
                # Legacy equality can recover a peak reference, never a product identity.
                same = [p["index"] for p in spectrum["peaks"] if p["mz"] == matched.get("observed_mz") and p["intensity"] == matched.get("intensity")]
                peak_index = same[0] if len(same) == 1 else None
            
            pk_id = spectrum["peaks"][peak_index]["peak_id"] if peak_index is not None else f"obs_{matched.get('observed_mz', 0.0):.4f}"
            pkey = str(matched.get("product_key", ""))

            if pk_id not in grouped_cmatches:
                match = {**matched, "match_id": match_id(len(grouped_cmatches)),
                    "candidate_id": cid, "spectrum_id": spec_id, "feature_id": feature["feature_id"],
                    "peak_id": spectrum["peaks"][peak_index]["peak_id"] if peak_index is not None else None,
                    "annotation_id": annotation, "rule_local_index": rule_index,
                    "identity_source": "native_target" if exact_identity and pi is not None else "legacy_incomplete",
                    "secondary_product_keys": []}
                grouped_cmatches[pk_id] = match
            else:
                existing = grouped_cmatches[pk_id]
                # If existing is multi-step (_lv) and new is direct primary, upgrade to direct primary
                if '_lv' in existing.get('product_key', '') and '_lv' not in pkey:
                    if existing['product_key'] not in existing['secondary_product_keys']:
                        existing['secondary_product_keys'].append(existing['product_key'])
                    existing['product_key'] = pkey
                    existing['theoretical_mz'] = matched.get('theoretical_mz', existing['theoretical_mz'])
                    existing['ppm_error'] = matched.get('ppm_error', existing['ppm_error'])
                    if annotation:
                        existing['annotation_id'] = annotation
                else:
                    if pkey != existing['product_key'] and pkey not in existing['secondary_product_keys']:
                        existing['secondary_product_keys'].append(pkey)

        cmatches = list(grouped_cmatches.values())
        candidate["matched_ions"] = len(cmatches)
        package["matches"].extend(cmatches)
        package["assessments"].append(assess(candidate, cmatches, catalog.entries, spectrum,package.get('method')))
    package["fragment_annotations"] = list(catalog.entries.values())
    if any(row.get('class_key') == 'PC' for row in result.get('results', result.get('candidates', []))):
        from .pc_pipeline import audit_package_spectrum
        audit_package_spectrum(package, spectrum, library_path=getattr(catalog, 'library_path', None))
    return spectrum

def finalize(package):
    candidates = {c["candidate_id"]: c for c in package["candidates"]}
    spectra = {s["spectrum_id"]: s for s in package["spectra"]}
    for f in package["features"]:
        saved = [spectra[s] for s in f.get("spectrum_ids", []) if s in spectra]
        primary = next((s for s in saved if s.get("is_primary")), saved[0] if saved else None)
        f["primary_spectrum_id"] = primary["spectrum_id"] if primary else None
        ids = primary.get("candidate_ids", []) if primary else []
        f["top_candidate_id"] = ids[0] if ids else None
        c = candidates.get(f["top_candidate_id"], {})
        f["candidate_count"] = len(ids)
        f["class_key"] = c.get("class_key")
        f["top_name"] = c.get("reported_name") or c.get("name")
        f["score"] = c.get("score")
        if f.get("status") != "failed": f["status"] = "candidate" if ids else "no_candidate" if saved else "no_ms2"
    package["summary"] = {"feature_count": len(package["features"]), "spectrum_count": len(package["spectra"]),
        "candidate_count": len(package["candidates"]),
        "feature_status": dict(Counter(f["status"] for f in package["features"])),
        "candidate_classes": dict(Counter(f["class_key"] for f in package["features"] if f.get("class_key"))),
        "quant_status": dict(Counter(v["status"] for v in package["quantification"])),
        "counting_note": "统计单位是特征；有候选特征数不等于已确认脂质种类数。"}
    return package

def write_package(path, package):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    # Ownership is checked here; the strict C encoder checks all JSON types,
    # cycles and finite numbers during the serialization we already need.
    validate_package(package, check_finite=False)
    fd, temporary = tempfile.mkstemp(prefix=".", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as raw:
            text=encode(package)
            if str(path).lower().endswith('.gz'):
                with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0,compresslevel=1) as zipped:
                    for offset in range(0,len(text),1024*1024):
                        zipped.write(text[offset:offset+1024*1024].encode('utf8'))
            else:
                # The C encoder avoids millions of Python generator yields.
                # Encode UTF-8 in chunks rather than allocate a second full byte copy.
                for offset in range(0,len(text),1024*1024):
                    raw.write(text[offset:offset+1024*1024].encode('utf8'))
            raw.flush(); os.fsync(raw.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary): os.unlink(temporary)
    return path

def validate_finite_json(value):
    """Check lossless JSON types and finite numbers without serializing data.

    Shared containers need checking once; an active ancestor still detects
    cycles, matching the encoder's circular-reference rejection.
    """
    checked=set(); active=set()
    def visit(item):
        if item is None or isinstance(item,(str,bool,int)):
            return
        if isinstance(item,float):
            if not math.isfinite(item): raise ValueError('result contains a non-finite number')
            return
        if not isinstance(item,(dict,list,tuple)):
            raise TypeError(f'result contains a non-JSON value: {type(item).__name__}')
        identity=id(item)
        if identity in active: raise ValueError('result contains a circular reference')
        if identity in checked: return
        active.add(identity)
        if isinstance(item,dict):
            for key,child in item.items():
                if key is not None and not isinstance(key,(str,bool,int,float)):
                    raise TypeError('result contains a non-JSON object key')
                if isinstance(key,float) and not math.isfinite(key): raise ValueError('non-finite JSON object key')
                visit(child)
        else:
            for child in item: visit(child)
        active.remove(identity); checked.add(identity)
    visit(value)

def validate_package(package, *, check_finite=True):
    if not isinstance(package,dict): raise ValueError('result must be a JSON object')
    if package.get("format") != FORMAT or package.get("version") != VERSION:
        raise ValueError("unsupported LipidExplorer format/version")
    if package.get("result_type") not in ("ms2_direct", "mzml_independent", "mzml_alignment"):
        raise ValueError("unsupported result type")
    identifiers = {}; records = {}
    for collection, key in (("features", "feature_id"), ("spectra", "spectrum_id"), ("candidates", "candidate_id"),
        ("matches", "match_id"), ("samples", "sample_id"), ("traces", "trace_id"), ("fragment_annotations", "annotation_id")):
        items = package.get(collection)
        if not isinstance(items, list): raise ValueError(f"missing {collection}")
        if any(not isinstance(x,dict) for x in items): raise ValueError(f'invalid {collection} entries')
        ids = [x[key] for x in items]
        if any(not isinstance(x,str) or not re.fullmatch(r'[a-z]+_[a-f0-9]{32}',x) for x in ids): raise ValueError(f'invalid {key}')
        if len(set(ids)) != len(ids): raise ValueError(f"duplicate {key}")
        identifiers[key] = set(ids)
        records[collection] = {x[key]:x for x in items}
    for key in ('result_id','project_id','job_id'):
        if not isinstance(package.get(key),str) or not re.fullmatch(r'[a-z]+_[a-f0-9]{32}',package[key]): raise ValueError(f'invalid {key}')
    peak_owners = {}; peak_records={}
    for f in package['features']:
        if f.get('sample_id') is not None and f['sample_id'] not in identifiers['sample_id']: raise ValueError('unknown feature sample')
        if f.get('status') not in {'candidate','no_candidate','no_ms2','failed'}: raise ValueError('unknown feature state')
        if not isinstance(f.get('precursor_mz'),(float,int)) or f['precursor_mz']<=0: raise ValueError('invalid precursor')
        for sid in f['spectrum_ids']:
            if sid not in records['spectra'] or records['spectra'][sid]['feature_id']!=f['feature_id']: raise ValueError('feature spectrum ownership mismatch')
        if f.get('primary_spectrum_id') and f['primary_spectrum_id'] not in f['spectrum_ids']: raise ValueError('unknown primary spectrum')
    for s in package["spectra"]:
        if s["feature_id"] not in identifiers["feature_id"]: raise ValueError("spectrum references unknown feature")
        for p in s["peaks"]:
            if float(p["mz"]) <= 0 or float(p["intensity"]) < 0: raise ValueError("invalid spectral peak")
            if not re.fullmatch(r'peak_[a-f0-9]{32}',p['peak_id']) or p['peak_id'] in peak_owners: raise ValueError('invalid or duplicate observed peak identity')
            peak_owners[p['peak_id']] = s['spectrum_id']
            peak_records[p['peak_id']]=p
    for c in package["candidates"]:
        if c["spectrum_id"] not in identifiers["spectrum_id"]: raise ValueError("candidate references unknown spectrum")
        s=records['spectra'][c['spectrum_id']]
        if c['feature_id']!=s['feature_id'] or c['candidate_id'] not in s['candidate_ids']: raise ValueError('candidate ownership mismatch')
    for m in package["matches"]:
        if m["candidate_id"] not in identifiers["candidate_id"]: raise ValueError("match references unknown candidate")
        c=records['candidates'][m['candidate_id']]
        if m['spectrum_id']!=c['spectrum_id'] or m['feature_id']!=c['feature_id']: raise ValueError('match ownership mismatch')
        if m.get('peak_id') and peak_owners.get(m['peak_id'])!=m['spectrum_id']: raise ValueError('observed peak belongs to another spectrum')
        if m.get('peak_id'):
            observed=peak_records[m['peak_id']]
            if m.get('observed_mz')!=observed['mz'] or m.get('intensity')!=observed['intensity']: raise ValueError('match values differ from the referenced observation')
        if m.get('annotation_id') and m['annotation_id'] not in identifiers['annotation_id']: raise ValueError('unknown fragment annotation')
        if m.get('annotation_id'):
            annotation=records['fragment_annotations'][m['annotation_id']]
            if annotation.get('rule_local_index')!=m.get('rule_local_index') or annotation.get('product_local_index')!=m.get('product_local_index'):
                raise ValueError('fragment annotation belongs to another rule product')
    for t in package['traces']:
        if t['feature_id'] not in identifiers['feature_id'] or t['sample_id'] not in identifiers['sample_id']: raise ValueError('unknown EIC owner')
        if len(t['rt'])!=len(t['intensity']) or ('raw_intensity' in t and len(t['raw_intensity'])!=len(t['rt'])): raise ValueError('EIC arrays have different lengths')
    quant_keys=set()
    for q in package['quantification']:
        key=(q['feature_id'],q['sample_id'])
        if key in quant_keys or key[0] not in identifiers['feature_id'] or key[1] not in identifiers['sample_id']: raise ValueError('invalid quantitative identity')
        quant_keys.add(key)
        if q['status'] not in {'detected','gap_filled','missing'}: raise ValueError('invalid quantification state')
        if q['status']=='missing' and (q.get('area') is not None or q.get('height') is not None): raise ValueError('missing quantification must have null values')
    if not isinstance(package.get('assessments'),list): raise ValueError('missing assessments')
    for a in package['assessments']:
        c=records['candidates'].get(a['candidate_id'])
        if c is None or a['spectrum_id']!=c['spectrum_id']: raise ValueError('assessment owner mismatch')
        for role, refs in a.get('reviewed_support',{}).items():
            for ref in refs:
                match=records['matches'].get(ref)
                if match is None or match['candidate_id']!=a['candidate_id']: raise ValueError('reviewed support references another candidate')
                annotation=records['fragment_annotations'].get(match.get('annotation_id'),{})
                from .semantics import support_applies
                if role not in annotation.get('support_roles',[]) or not support_applies(annotation,c,records['spectra'][c['spectrum_id']],package.get('method')):
                    raise ValueError('reviewed support violates fragment role or applicability')
    if len(package['assessments'])!=len(package['candidates']) or len({a['candidate_id'] for a in package['assessments']})!=len(package['candidates']):
        raise ValueError('each candidate requires one assessment')
    if check_finite: validate_finite_json(package)
    return package

def _finite_json_float(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError('result contains a non-finite number')
    return value


def _reject_json_constant(text):
    raise ValueError('result contains a non-finite number')


def read_package(path, *, max_uncompressed_bytes=1024 * 1024 * 1024, source_info=None):
    if str(path).lower().endswith(".zip"):
        import zipfile
        with zipfile.ZipFile(path, "r") as zf:
            json_members = [n for n in zf.namelist() if n.lower().endswith(('.json.gz', '.json')) and not n.startswith('__')]
            if json_members:
                chosen = next((n for n in json_members if n.lower().endswith('.gz')), json_members[0])
                raw = zf.read(chosen)
                if chosen.lower().endswith('.gz'):
                    raw = gzip.decompress(raw)
                payload = json.loads(raw, parse_float=_finite_json_float, parse_constant=_reject_json_constant)
                converted = payload.get('format') == 'ruleweb_result'
                package = convert_legacy(payload) if converted else validate_package(payload, check_finite=False)
                if source_info is not None: source_info['converted'] = True
                return package
            elif "features.csv" in zf.namelist():
                import csv, io, hashlib
                content = zf.read("features.csv").decode('utf-8-sig', errors='replace')
                reader = list(csv.DictReader(io.StringIO(content)))
                stem = Path(path).stem
                project = stable_id("project", stem)
                job = stable_id("job", stem)
                package = empty_package(project, job, stem, "mzml_independent", {}, [{"name": stem}], {"source": "imported_zip", "sha256": None})
                sample_id = stable_id("sample", stem)
                package["samples"] = [{"sample_id": sample_id, "name": stem, "original_filename": stem, "order": 1}]

                for idx, row in enumerate(reader):
                    fid = stable_id("feature", stem, idx)
                    sid = stable_id("spectrum", stem, idx)
                    cid = stable_id("candidate", stem, idx)

                    cand_name = row.get("Lipid_Name") or row.get("Name") or ""
                    rt = float(row["RT_min"]) if row.get("RT_min") else 0.0
                    mz = float(row["Precursor_mz"]) if row.get("Precursor_mz") else 100.0
                    area = float(row["Area"]) if row.get("Area") else None
                    height = float(row["Height"]) if row.get("Height") else None
                    score = float(row["Score"]) if row.get("Score") else None
                    status_raw = str(row.get("Status") or "").strip()
                    if status_raw in ("已鉴定", "有候选", "candidate") or cand_name:
                        status = "candidate"
                    elif "无候选" in status_raw or status_raw == "no_candidate":
                        status = "no_candidate"
                    elif ("无" in status_raw and "MS2" in status_raw) or status_raw == "no_ms2":
                        status = "no_ms2"
                    else:
                        status = "candidate" if cand_name else "no_ms2"

                    cls = row.get("Class") or ""
                    subcls = row.get("Subclass") or ""
                    adduct = row.get("Adduct") or ""
                    formula = row.get("Formula") or ""
                    grade = row.get("Grade") or ""

                    peaks_list = []
                    raw_ms2 = row.get("MS2_Peaks") or ""
                    if raw_ms2:
                        for p_idx, p_str in enumerate(re.split(r'[;,]', raw_ms2)):
                            p_str = p_str.strip()
                            if not p_str: continue
                            parts = p_str.split(":")
                            if len(parts) == 2:
                                try:
                                    m = float(parts[0])
                                    i = float(parts[1])
                                    if m > 0 and i >= 0:
                                        pid = stable_id("peak", stem, idx, p_idx)
                                        peaks_list.append({"peak_id": pid, "mz": m, "intensity": i})
                                except Exception:
                                    pass

                    has_spec = len(peaks_list) > 0 or bool(cand_name)
                    spectrum_ids = [sid] if has_spec else []
                    candidate_ids = [cid] if cand_name else []

                    if has_spec:
                        package["spectra"].append({
                            "spectrum_id": sid,
                            "feature_id": fid,
                            "sample_id": sample_id,
                            "precursor_mz": mz,
                            "rt": rt,
                            "collision_energy": None,
                            "peaks": peaks_list,
                            "candidate_ids": candidate_ids
                        })

                    if candidate_ids:
                        package["candidates"].append({
                            "candidate_id": cid,
                            "feature_id": fid,
                            "spectrum_id": sid,
                            "name": cand_name,
                            "class_key": cls,
                            "subclass_name": subcls,
                            "adduct": adduct,
                            "formula": formula,
                            "grade": grade,
                            "score": score if score is not None else 0.8,
                            "rank": 1,
                            "search_scope": "ordinary",
                            "matched_ions": int(row.get("Matched_MS2_Ions")) if str(row.get("Matched_MS2_Ions", "")).isdigit() else 0,
                            "total_theoretical_ions": 0
                        })
                        package["assessments"].append({
                            "candidate_id": cid,
                            "spectrum_id": sid,
                            "unique_observed_peak_count": int(row.get("Matched_MS2_Ions")) if str(row.get("Matched_MS2_Ions", "")).isdigit() else 0,
                            "structure_support": {},
                            "limitations": [],
                            "reviewed_support": {}
                        })

                    package["features"].append({
                        "feature_id": fid,
                        "sample_id": sample_id,
                        "rt": rt,
                        "precursor_mz": mz,
                        "area": area,
                        "height": height,
                        "score": score,
                        "status": status,
                        "class_key": cls,
                        "top_name": cand_name or None,
                        "top_candidate_id": cid if candidate_ids else None,
                        "spectrum_ids": spectrum_ids,
                        "primary_spectrum_id": sid if has_spec else None,
                        "peak_id": int(row.get("Peak_ID")) if str(row.get("Peak_ID", "")).isdigit() else idx + 1,
                        "flags": []
                    })

                    package["quantification"].append({
                        "feature_id": fid,
                        "sample_id": sample_id,
                        "status": "detected" if (area is not None or height is not None) else "missing",
                        "area": area,
                        "height": height
                    })

                package["summary"] = {
                    "total_features": len(package["features"]),
                    "feature_count": len(package["features"]),
                    "spectrum_count": len(package["spectra"]),
                    "candidate_count": sum(1 for f in package["features"] if f["status"] == "candidate"),
                    "status_counts": {s: sum(1 for f in package["features"] if f["status"] == s) for s in ["candidate", "has_ms2", "no_candidate", "no_ms2", "failed"]}
                }
                if source_info is not None: source_info['converted'] = True
                return package

    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rb") as stream:
        raw = stream.read(max_uncompressed_bytes + 1)
    if len(raw) > max_uncompressed_bytes: raise ValueError("result exceeds uncompressed size limit")
    payload = json.loads(raw, parse_float=_finite_json_float, parse_constant=_reject_json_constant)
    converted=payload.get('format')=='ruleweb_result'
    package=convert_legacy(payload) if converted else validate_package(payload, check_finite=False)
    if source_info is not None: source_info['converted']=converted
    return package

def convert_legacy(payload):
    """Import website packages without inventing missing rule/CE/support identities."""
    raw = payload["result"]
    mode = payload.get("result_type", raw.get("result_type", "mzml_batch"))
    mode = "mzml_independent" if mode == "mzml_batch" else mode
    identity = hashlib.sha256(encode(payload).encode()).hexdigest()
    job = "job_" + identity[:32]; project = "project_" + identity[32:]
    p = empty_package(project, job, raw.get("filename", raw.get("title", "Legacy")), mode,
        payload.get("processing", {}), [payload.get("source", {})], {"source": "legacy", "sha256": None})
    p['created_at']=payload.get('created_at') or raw.get('completed_at') or 'legacy_timestamp_unknown'
    p["execution"] = {"backend": "legacy_unspecified", "agent_called": False,
        "limitations": ["旧结果未保存精确规则条目、全部 CE 来源或审核证据语义；不倒推缺失字段。"]}
    samples = raw.get("samples") or [{"file_id": 0, "file_name": raw.get("filename", "sample")}]
    p["samples"] = [{**s, "sample_id": stable_id("sample", p["result_id"], s.get("file_id", i))} for i, s in enumerate(samples)]
    sample_ids = {s.get("file_id", i): s["sample_id"] for i, s in enumerate(p["samples"])}
    source_features = raw.get("features", [])
    if mode == "ms2_direct": source_features = [{"precursor_mz": raw.get("input_mz"), "ms2": raw.get("observed_peaks", []), "candidates": raw.get("candidates", [])}]
    catalog = FragmentCatalog("legacy_unknown")
    for i, f in enumerate(source_features):
        if not isinstance(f, dict): raise ValueError("compact legacy arrays require website field metadata")
        fid = stable_id("feature", p["result_id"], i)
        feature = {k: f.get(k) for k in ("rt", "precursor_mz", "area", "height", "sn", "peak_id", "alignment_id")}
        feature.update(feature_id=fid, sample_id=sample_ids.get(f.get("representative_file_id", 0)), spectrum_ids=[],legacy_metadata={k:v for k,v in f.items() if k not in ('ms2','candidates','ms1_eic','quant_values')})
        if f.get('status') in {'failed','error'}: feature['status']='failed'
        p["features"].append(feature)
        observed = peaks(f.get("ms2", []))
        if observed:
            add_identification(p, feature, {"spectrum_id": stable_id("spectrum", fid, "legacy"), "feature_id": fid,
                "sample_id": feature["sample_id"], "peaks": observed, "precursor_mz": f.get("precursor_mz"),
                "collision_energy": None, "is_primary": True, "source": "legacy_saved_spectrum",
                'input_provided':{'polarity':bool(raw.get('polarity') or raw.get('ion_mode')),'adduct':False}}, {"candidates": f.get("candidates", [])}, catalog)
        eic = f.get("ms1_eic")
        if isinstance(eic, dict) and eic.get("points"):
            points = eic["points"]
            trace = {**eic, "trace_id": stable_id("trace", fid, feature["sample_id"]), "feature_id": fid,
                "sample_id": feature["sample_id"], "rt_unit": "min",
                "rt": [pt.get("rt", pt.get("time")) if isinstance(pt, dict) else pt[0] for pt in points],
                "intensity": [pt["intensity"] if isinstance(pt, dict) else pt[1] for pt in points]}
            p["traces"].append(trace)
        for q in f.get("quant_values", []):
            entry={**q, "feature_id": fid, "sample_id": sample_ids[q["file_id"]],
                "status": "detected" if q.get("detected") else "gap_filled" if q.get("gap_filled") and q.get("area", 0) > 0 else "missing",
                "gap_fill_attempted": bool(q.get("gap_filled"))}
            if entry['status']=='missing': entry.update(area=None,height=None)
            p['quantification'].append(entry)
    return validate_package(finalize(p))
