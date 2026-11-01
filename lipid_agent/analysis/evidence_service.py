"""Version-bound evidence sidecars; immutable scientific archives are never edited."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import zlib
import os
import tempfile

from .store import atomic_json, encode, identifier, now


class EvidenceService:
    def _evidence_selection(self, result_id, feature_id=None, spectrum_id=None,
                            candidate_ids=None, project_id=None):
        if candidate_ids is not None:
            if not isinstance(candidate_ids, list) or not candidate_ids or len(candidate_ids) > 100 or len(set(candidate_ids)) != len(candidate_ids):
                raise ValueError('select 1–100 distinct saved candidate IDs')
        if feature_id is None:
            if not candidate_ids:
                raise ValueError('an exact feature or saved candidate selection is required')
            with self.store.connection() as db:
                marks = ','.join('?' for _ in candidate_ids)
                rows = db.execute('SELECT DISTINCT p.project,p.feature FROM candidate_profiles p JOIN features f '
                    'ON f.project=p.project AND f.id=p.feature WHERE f.package=? AND p.id IN ('+marks+')'+
                    (' AND p.project=?' if project_id else ''),
                    (result_id, *candidate_ids, *([project_id] if project_id else []))).fetchall()
            if len(rows) != 1:
                raise ValueError('select one exact project, feature and spectrum')
            project_id, feature_id = rows[0]['project'], rows[0]['feature']
        context = self.cached_context(result_id, project_id)
        package = self.feature_package(result_id, feature_id, context['project'])
        # Repair only this derived cache entry for an old archive. Existing
        # normalized candidates are verified by identity before copying bindings.
        if package.get('evidence_packet_version', 0) < 2:
            original = self.package(result_id, context['project'])
            originals = {c['candidate_id']: c for c in original.get('candidates', []) if c.get('feature_id') == feature_id}
            for candidate in package.get('candidates', []):
                old = originals.get(candidate['candidate_id'], {})
                for key in ('variables_sub_key', 'variables_modifications', 'evidence_scope', 'ms2_structural_evidence'):
                    if key in old:
                        candidate[key] = old[key]
            sids = {s['spectrum_id'] for s in package['spectra']}
            package['engine_snapshots'] = [s for s in original.get('engine_snapshots', []) if s.get('spectrum_id') in sids]
            package['evidence_packet_version'] = 2
            from .packages import ENTITIES
            packet = {k: v for k, v in package.items() if k in ENTITIES and k != 'samples' or k == 'evidence_packet_version'}
            with self.store.connection() as db:
                db.execute('UPDATE feature_packets SET payload=? WHERE project=? AND package=? AND feature=?',
                    (zlib.compress(encode(packet).encode('utf8'), 1), context['project'], result_id, feature_id))
        feature = package['features'][0]
        # A narrow migration for the old default native DDA primary spectrum.
        # Multi-CE/derived/legacy collection IDs stay unknown without provenance.
        processing = package.get('method', {}).get('processing', {})
        for saved in package['spectra']:
            native_scan = feature.get('ms2_scan')
            if saved.get('source_scan_index') is None and saved.get('is_primary') and saved.get('spectrum_kind') == 'native_curated_ms2' \
                and saved.get('acquisition_type') == 'DDA' and saved.get('collision_energy') in (None,0,0.0) \
                and processing.get('target_collision_energy',-1) < 0 and isinstance(native_scan,int) and native_scan >= 0 \
                and saved.get('raw_spectrum_id') == native_scan:
                saved['source_scan_index'] = native_scan
                saved['source_scan_reference_basis'] = 'saved_native_default_dda_primary_scan_identity'
        spectrum_id = spectrum_id or feature.get('primary_spectrum_id')
        spectrum = next((s for s in package['spectra'] if s['spectrum_id'] == spectrum_id), None)
        if spectrum is None or spectrum.get('feature_id') != feature_id:
            raise ValueError('spectrum does not belong to the selected result/feature')
        by_id = {c['candidate_id']: c for c in package['candidates'] if c['spectrum_id'] == spectrum_id}
        candidate_ids = candidate_ids if candidate_ids is not None else list(by_id)[:5]
        if set(candidate_ids) - by_id.keys():
            raise ValueError('candidate does not belong to the selected saved spectrum')
        package['project_id'] = context['project']
        return package, feature, spectrum, candidate_ids, context

    def get_evidence_profile(self, result_id, feature_id=None, spectrum_id=None,
                             candidate_ids=None, project_id=None, experimental_context=None):
        from .candidate_evidence import build_evidence_profile, PROFILE_VERSION
        from .rule_semantics import SEMANTIC_VERSION
        from .candidate_comparison import compare_candidate_evidence
        from .contracts import ExperimentalContext
        package, feature, spectrum, ids, context = self._evidence_selection(
            result_id, feature_id, spectrum_id, candidate_ids, project_id)
        if not ids:
            raise ValueError('the selected spectrum has no saved candidates to interpret')
        recorded = package.get('experimental_context') or package.get('method', {}).get('experimental_context') or {}
        provided = ExperimentalContext.model_validate(experimental_context).model_dump() if experimental_context is not None else None
        scientific_context = {**recorded, **(provided or {})}
        stat = Path(context['path']).stat()
        with self.store.connection() as db:
            source = db.execute('SELECT sha FROM packages WHERE project=? AND id=?', (context['project'], result_id)).fetchone()[0]
        implementation_sha = hashlib.sha256(b''.join((Path(__file__).parent / (name+'.py')).read_bytes()
            for name in ('rule_semantics','candidate_evidence','claim_validation','candidate_comparison','gate_audit','evidence_service'))).hexdigest()
        fingerprint = hashlib.sha256(encode({'archive_sha256': source, 'stat': [stat.st_size, stat.st_mtime_ns],
            'library': package.get('library', {}).get('sha256'), 'profile': PROFILE_VERSION,
            'semantics': SEMANTIC_VERSION, 'implementation_sha256': implementation_sha, 'service_policy': '1.0', 'spectrum': spectrum['spectrum_id'],
            'candidates': ids, 'context': scientific_context, 'review_context': provided}).encode()).hexdigest()
        directory = self.store.root / 'evidence-profiles' / fingerprint
        path = directory / 'evidence.json'
        if path.is_file():
            profile = json.loads(path.read_text(encoding='utf8'))
            if profile.get('cache_fingerprint') == fingerprint:
                return profile
        library_path = None
        sha = package.get('library', {}).get('sha256')
        if sha:
            try:
                library_path = self.rule_library_path(sha)
            except (ValueError, FileNotFoundError):
                configured = Path(self.settings.library_path)
                if configured.is_file():
                    from ..provenance import sha256_file
                    if sha256_file(configured) == sha:
                        library_path = configured
        profile = build_evidence_profile(package, ids, spectrum_id=spectrum['spectrum_id'],
            library_path=library_path, experimental_context=scientific_context)
        profile['comparison'] = compare_candidate_evidence(profile)
        profile['comparison'].setdefault('limitations',[]).append('当前谱内的链证据偏好不证明这些碎片属于目标前体；混谱风险需独立复核。')
        from .gate_audit import audit_saved_candidate_gates
        profile['gate_audit'] = audit_saved_candidate_gates(package,ids,spectrum_id=spectrum['spectrum_id'],
            library_path=library_path,profile=profile)
        profile.update(candidate_ids=ids, cache_fingerprint=fingerprint, source_archive_sha256=source,
            experimental_context_provenance={'recorded': recorded, 'review_declared': provided,
                'review_declaration_is_acquisition_fact': False},
            library=package.get('library', {}), method=package.get('method', {}),
            feature=feature, spectrum={**profile['spectrum'], **{k: v for k, v in spectrum.items() if k not in ('peaks','pc_audit')}})
        csv_path = directory / 'evidence.csv'
        directory.mkdir(parents=True, exist_ok=True)
        fields = ('evidence_id', 'peak_id', 'spectrum_id', 'observed_mz', 'intensity', 'interpretations')
        fd, temporary = tempfile.mkstemp(prefix='.evidence-',suffix='.csv',dir=directory)
        try:
            with os.fdopen(fd,'w', encoding='utf-8-sig', newline='') as stream:
                writer = csv.DictWriter(stream, fields, extrasaction='ignore'); writer.writeheader()
                for row in profile.get('evidence_rows', []):
                    writer.writerow({k: encode(row.get(k)) if isinstance(row.get(k), (dict, list)) else row.get(k) for k in fields})
            os.replace(temporary, csv_path)
        finally:
            if os.path.exists(temporary): os.unlink(temporary)
        assets = []
        for fmt, asset_path, media in [('json', path, 'application/json'), ('csv', csv_path, 'text/csv; charset=utf-8')]:
            asset_id = 'asset_' + hashlib.sha256((fingerprint + fmt).encode()).hexdigest()[:32]
            with self.store.connection() as db:
                db.execute('INSERT OR REPLACE INTO artifacts VALUES(?,?,?,?,?)', (asset_id, None, str(asset_path), media,
                    encode({'project_id': context['project'], 'result_id': result_id, 'feature_id': feature['feature_id'],
                        'spectrum_id': spectrum['spectrum_id'], 'kind': 'candidate_evidence', 'fingerprint': fingerprint})))
            assets.append({'asset_id': asset_id, 'format': fmt, 'url': '/lipidexplorer/assets/' + asset_id})
        profile['profile_artifacts'] = assets
        atomic_json(path, profile)
        return profile

    def inspect_mixture(self, project_id, result_id, feature_id, spectrum_id, candidate_ids=None):
        from .mixture_review import inspect_mixture
        package, _, spectrum, ids, _ = self._evidence_selection(result_id, feature_id, spectrum_id, candidate_ids, project_id)
        profile = self.get_evidence_profile(result_id, feature_id, spectrum_id, ids, project_id) if ids else None
        # The registry supplies identity, not model-provided filesystem paths.
        with self.store.connection() as db:
            sources = [{'file_id': r['id'], **json.loads(r['data'])} for r in db.execute('SELECT id,data FROM inputs')]
        return inspect_mixture(package, feature_id, spectrum['spectrum_id'], sources,
            self.store.root / 'cache' / 'acquisition', candidate_profile=profile)

    def submit_deconvolution(self, project_id, result_id, feature_id, spectrum_id, options=None):
        self._evidence_selection(result_id, feature_id, spectrum_id, project_id=project_id)
        if options is not None and (not isinstance(options, dict) or len(encode(options)) > 4096):
            raise ValueError('provide a bounded deconvolution options object')
        request = dict(project_id=project_id, result_id=result_id, feature_id=feature_id,
            spectrum_id=spectrum_id, options=options or {}, file_ids=[])
        job = identifier('job')
        with self.store.connection() as db:
            db.execute('INSERT INTO jobs(id,project,kind,state,created,updated,request) VALUES(?,?,?,?,?,?,?)',
                (job, project_id, 'deconvolution', 'queued', now(), now(), encode(request)))
        return {'job_id': job, 'project_id': project_id, 'state': 'queued', 'source_result_preserved': True, 'model_calls': 0}

    def execute_deconvolution(self, job):
        from .mixture_review import deconvolve_selected_spectrum
        from .worker import check_cancel
        request = job['request']; check_cancel(self.store, job['job_id'])
        package, _, _, _, _ = self._evidence_selection(request['result_id'], request['feature_id'],
            request['spectrum_id'], project_id=job['project_id'])
        with self.store.connection() as db:
            sources = [{'file_id': r['id'], **json.loads(r['data'])} for r in db.execute('SELECT id,data FROM inputs')]
        self.store.update(job['job_id'], state='processing')
        result = deconvolve_selected_spectrum(package, request['feature_id'], request['spectrum_id'], sources,
            self.store.root / 'cache' / 'acquisition', options=request.get('options'))
        check_cancel(self.store, job['job_id'])
        path = self.store.directory(job['job_id']) / 'derived-spectrum.json'
        atomic_json(path, result)
        asset = identifier('asset')
        with self.store.connection() as db:
            db.execute('INSERT INTO artifacts VALUES(?,?,?,?,?)', (asset, job['job_id'], str(path), 'application/json',
                encode({'project_id': job['project_id'], 'kind': 'derived_spectrum', **result.get('scope', {})})))
        self.store.update(job['job_id'], state='completed', results=[{'asset_id': asset,
            'url': '/lipidexplorer/assets/' + asset, 'status': result.get('status'),
            'mixture_resolved': False, 'source_result_preserved': True}])
