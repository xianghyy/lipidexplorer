"""Read-only, content-bound mzML metadata and individual raw spectra.

The disk index stores byte offsets, metadata and per-spectrum digests, not a
second copy of binary arrays. The first read hashes and indexes the file once.
Warm reads validate its stat fingerprint and the selected XML fragment digest.
No scientific package or mzML file is mutated by this module.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from contextlib import contextmanager
from pathlib import Path
import re
import sqlite3
import tempfile
from xml.parsers import expat
from xml.etree import ElementTree as ET
from xml.sax.saxutils import quoteattr

INDEX_VERSION = 1
MAX_SOURCE_BYTES = 8 * 1024**3
MAX_SPECTRUM_BYTES = 64 * 1024**2
MAX_PEAKS = 250_000
MAX_SCANS = 1_000_000
WINDOWS_CACHE_PATH_BUDGET = 240


class AcquisitionUnavailable(ValueError):
    """A source cannot support a verified acquisition statement."""


def _number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def _local(value):
    return value.rsplit('|', 1)[-1].rsplit(':', 1)[-1]


def _stat(path):
    value = path.stat()
    return {'size': value.st_size, 'mtime_ns': value.st_mtime_ns, 'ctime_ns': value.st_ctime_ns}


def _encode(value):
    return json.dumps(value, ensure_ascii=False, separators=(',', ':'), allow_nan=False)


def _cache_path_units(path):
    # Win32 limits UTF-16 code units, including surrogate pairs in file names.
    return len(str(path).encode('utf-16-le')) // 2 if os.name == 'nt' else len(str(path))


def _cache_directory(cache_root):
    """Keep SQLite publication and journal paths below the ordinary Win32 limit.

    The full source/file key and SHA checks are retained. Only cache storage is
    relocated; the namespace is bound to the requested workspace cache root.
    No extended-path syntax is passed to SQLite URI parsing.
    """
    requested = Path(cache_root).expanduser().resolve()
    preferred = requested / 'acquisition-index'
    longest_name = 'f' * 64 + '.sqlite3-journal'
    fits = lambda directory: os.name != 'nt' or _cache_path_units(directory / longest_name) <= WINDOWS_CACHE_PATH_BUDGET
    if fits(preferred):
        try:
            preferred.mkdir(parents=True, exist_ok=True)
            actual = preferred.resolve(strict=True)
            if fits(actual):
                return actual, 'workspace_cache'
        except OSError:
            # Cache storage failure does not mean that the mzML source is absent.
            pass
    namespace = hashlib.sha256(os.path.normcase(str(requested)).encode('utf-8')).hexdigest()[:32]
    candidates = []
    local = os.environ.get('LOCALAPPDATA')
    if local:
        try:
            candidates.append(Path(local).expanduser().resolve() / 'LipidExplorer' / 'acquisition-cache' / namespace)
        except (OSError, ValueError):
            pass
    candidates.append(Path(tempfile.gettempdir()).resolve() / 'LipidExplorer-acquisition' / namespace)
    for candidate in dict.fromkeys(candidates):
        if not fits(candidate):
            continue
        try:
            candidate.mkdir(mode=0o700, parents=True, exist_ok=True)
            # Packaged Windows apps can redirect a newly created AppData path
            # to another volume. Resolve after creation so temporary and final
            # SQLite files use one real directory and still fit the path budget.
            actual = candidate.resolve(strict=True)
            if fits(actual):
                return actual, 'user_local_short_path'
        except OSError:
            continue
    raise AcquisitionUnavailable('no writable short acquisition cache path is available; source mzML was not modified')


def _apply_cv(metadata, attrs, scope):
    accession = attrs.get('accession', '')
    value = _number(attrs.get('value'))
    unit = attrs.get('unitAccession') or attrs.get('unitName') or None
    if accession == 'MS:1000511' and value is not None:
        metadata['ms_level'] = int(value)
    elif accession == 'MS:1000016':
        metadata['raw_rt'] = {'value': value, 'unit': unit}
        if value is not None and str(unit).lower() in ('uo:0000031', 'minute', 'minutes', 'min'):
            metadata['rt'] = value
        elif value is not None and str(unit).lower() in ('uo:0000010', 'second', 'seconds', 's'):
            metadata['rt'] = value / 60.
    elif accession == 'MS:1000130':
        metadata['polarity'] = 'positive'
    elif accession == 'MS:1000129':
        metadata['polarity'] = 'negative'
    elif accession == 'MS:1000127':
        metadata['centroided'] = True
    elif accession == 'MS:1000128':
        metadata['centroided'] = False
    elif accession == 'MS:1000744' and 'selectedIon' in scope:
        metadata['selected_precursor_mz'] = value
    elif accession == 'MS:1000041' and 'selectedIon' in scope and value is not None:
        metadata['precursor_charge'] = int(value)
    elif accession in ('MS:1000827', 'MS:1000828', 'MS:1000829') and 'isolationWindow' in scope:
        key = {'MS:1000827': 'target_mz', 'MS:1000828': 'lower_offset', 'MS:1000829': 'upper_offset'}[accession]
        metadata['isolation_window'][key] = value
    elif accession in ('MS:1000045', 'MS:1000138') and 'activation' in scope:
        metadata['collision_energy_records'].append({'accession': accession, 'name': attrs.get('name'),
            'value': value, 'unit': unit, 'source': 'mzml_activation'})


def _build_index(source, target, expected_sha, fingerprint):
    """Streaming XML metadata parsing; raw peak arrays are never decoded here."""
    descriptor, temporary = tempfile.mkstemp(prefix='.mzml-index-', suffix='.sqlite3', dir=target.parent)
    os.close(descriptor)
    db = sqlite3.connect(temporary)
    digest = hashlib.sha256()
    stack, groups, namespaces = [], {}, {}
    state = {'current': None, 'count': 0, 'group': None, 'offset': None}
    db.execute('CREATE TABLE header (key TEXT PRIMARY KEY, value TEXT NOT NULL)')
    db.execute('CREATE TABLE scans (scan_index INTEGER PRIMARY KEY, native_id TEXT UNIQUE NOT NULL, '
               'ms_level INTEGER, rt REAL, offset INTEGER NOT NULL, length INTEGER NOT NULL, '
               'fragment_sha256 TEXT NOT NULL, metadata TEXT NOT NULL)')
    db.execute('CREATE INDEX scan_level_rt ON scans(ms_level,rt)')
    parser = expat.ParserCreate(namespace_separator='|')

    def namespace(prefix, uri):
        namespaces[prefix or ''] = uri

    def start(name, attrs):
        local = _local(name)
        stack.append(local)
        if local == 'referenceableParamGroup':
            state['group'] = attrs.get('id')
            groups[state['group']] = []
        elif local == 'spectrum':
            count = state['count']
            if count >= MAX_SCANS:
                raise AcquisitionUnavailable('mzML scan count exceeds acquisition index limit')
            native = attrs.get('id', str(count))
            scan_number = re.search(r'(?:^|\s)scan[= :](\d+)', native, re.I)
            declared = int(attrs.get('defaultArrayLength', '0'))
            if declared > MAX_PEAKS or declared < 0:
                raise AcquisitionUnavailable('mzML spectrum exceeds raw peak limit')
            state['current'] = {'scan_index': int(attrs.get('index', count)), 'native_id': native,
                'scan_number': int(scan_number.group(1)) if scan_number else None,
                'ms_level': None, 'rt': None, 'rt_unit': 'min', 'raw_rt': None,
                'polarity': 'unknown', 'centroided': None, 'selected_precursor_mz': None,
                'precursor_charge': None, 'precursor_scan_ref': None, 'precursor_count': 0, 'selected_ion_count': 0,
                'isolation_window': {'target_mz': None, 'lower_offset': None, 'upper_offset': None},
                'collision_energy_records': [], 'declared_peak_count': declared,
                '_namespaces': dict(namespaces)}
            state['offset'] = parser.CurrentByteIndex
        elif local == 'precursor' and state['current'] is not None:
            state['current']['precursor_count'] += 1
            state['current']['precursor_scan_ref'] = attrs.get('spectrumRef')
        elif local == 'selectedIon' and state['current'] is not None:
            state['current']['selected_ion_count'] += 1
        elif local == 'cvParam':
            if state['group'] is not None:
                groups[state['group']].append(dict(attrs))
            if state['current'] is not None:
                _apply_cv(state['current'], attrs, stack)
        elif local == 'referenceableParamGroupRef' and state['current'] is not None:
            group = attrs.get('ref')
            if group not in groups:
                raise AcquisitionUnavailable('undefined mzML parameter group')
            for cv in groups[group]:
                _apply_cv(state['current'], cv, stack)

    with source.open('rb') as fragment_reader:
        def end(name):
            local = _local(name)
            if local == 'referenceableParamGroup':
                state['group'] = None
            elif local == 'spectrum':
                metadata = state['current']
                begin, closing = state['offset'], parser.CurrentByteIndex
                fragment_reader.seek(closing)
                suffix = fragment_reader.read(512)
                if not suffix.startswith(b'</'):
                    # An empty <spectrum/> ends at the following byte.
                    finish = closing
                else:
                    marker = suffix.find(b'>')
                    if marker < 0:
                        raise AcquisitionUnavailable('invalid spectrum closing tag')
                    finish = closing + marker + 1
                length = finish - begin
                if length <= 0 or length > MAX_SPECTRUM_BYTES:
                    raise AcquisitionUnavailable('mzML spectrum XML exceeds acquisition read limit')
                fragment_reader.seek(begin)
                raw = fragment_reader.read(length)
                if len(raw) != length:
                    raise AcquisitionUnavailable('mzML changed during indexing')
                fragment_sha = hashlib.sha256(raw).hexdigest()
                if metadata['precursor_count'] > 1 or metadata['selected_ion_count'] > 1:
                    metadata['single_precursor_context'] = False
                else:
                    metadata['single_precursor_context'] = True
                db.execute('INSERT INTO scans VALUES(?,?,?,?,?,?,?,?)', (metadata['scan_index'],
                    metadata['native_id'], metadata['ms_level'], metadata['rt'], begin, length,
                    fragment_sha, _encode(metadata)))
                state['current'] = None
                state['count'] += 1
            stack.pop()

        parser.StartNamespaceDeclHandler = namespace
        parser.StartElementHandler = start
        parser.EndElementHandler = end
        def reject_dtd(*args):
            raise AcquisitionUnavailable('DTD/entity mzML is not supported by the acquisition index')
        parser.StartDoctypeDeclHandler = reject_dtd
        parser.ExternalEntityRefHandler = reject_dtd
        try:
            with source.open('rb') as stream:
                while True:
                    block = stream.read(1024 * 1024)
                    if not block:
                        break
                    digest.update(block)
                    parser.Parse(block, False)
                parser.Parse(b'', True)
            actual_sha = digest.hexdigest()
            if expected_sha and actual_sha != expected_sha:
                raise AcquisitionUnavailable('source mzML SHA256 differs from the saved result')
            if _stat(source) != fingerprint:
                raise AcquisitionUnavailable('source mzML changed during indexing')
            header = {'version': INDEX_VERSION, 'source_path': str(source), 'sha256': actual_sha,
                'fingerprint': fingerprint, 'scan_count': state['count'],
                'validation': 'full_sha256_on_index_build_stat_and_fragment_digest_on_warm_read',
                'parameter_groups': groups}
            db.execute('INSERT INTO header VALUES(?,?)', ('source', _encode(header)))
            db.commit()
            db.close()
            os.replace(temporary, target)
            return header
        except Exception:
            db.close()
            raise
        finally:
            Path(temporary).unlink(missing_ok=True)


class AcquisitionIndex:
    """An immutable source binding plus small indexed reads."""
    def __init__(self, source_file, cache_root, expected_sha256=None):
        record = dict(source_file)
        self.source = Path(record['path']).expanduser().resolve(strict=True)
        if self.source.suffix.lower() != '.mzml' or not self.source.is_file():
            raise AcquisitionUnavailable('registered source is not an mzML file')
        fingerprint = _stat(self.source)
        if fingerprint['size'] > MAX_SOURCE_BYTES:
            raise AcquisitionUnavailable('mzML exceeds acquisition index size limit')
        for field in ('size', 'mtime_ns'):
            if record.get(field) is not None and record[field] != fingerprint[field]:
                raise AcquisitionUnavailable('registered mzML changed; select the source again')
        expected_sha = expected_sha256 or record.get('sha256')
        if expected_sha and not re.fullmatch('[0-9a-fA-F]{64}', expected_sha):
            raise AcquisitionUnavailable('invalid saved mzML SHA256')
        expected_sha = expected_sha.lower() if expected_sha else None
        root, self.cache_storage_strategy = _cache_directory(cache_root)
        cache_key = hashlib.sha256(_encode([INDEX_VERSION, str(self.source), expected_sha]).encode()).hexdigest()
        self.path = root / (cache_key + '.sqlite3')
        header = None
        if self.path.exists():
            try:
                with self.connection() as db:
                    header = json.loads(db.execute("SELECT value FROM header WHERE key='source'").fetchone()[0])
                if header.get('fingerprint') != fingerprint or header.get('source_path') != str(self.source):
                    header = None
                elif expected_sha and header.get('sha256') != expected_sha:
                    header = None
            except (sqlite3.Error, OSError, TypeError, ValueError):
                header = None
        if header is None:
            header = _build_index(self.source, self.path, expected_sha, fingerprint)
        self.header = header
        self.expected_sha_verified = bool(expected_sha)

    @contextmanager
    def connection(self):
        # Path.as_uri quotes spaces, # and non-ASCII characters correctly.
        db = sqlite3.connect(self.path.as_uri() + '?mode=ro', uri=True)
        db.row_factory = sqlite3.Row
        try:
            yield db
        finally:
            db.close()

    def _fresh(self):
        if _stat(self.source) != self.header['fingerprint']:
            raise AcquisitionUnavailable('source mzML changed after indexing')
        if not self.path.is_file():
            # User/system cache cleanup may remove a disposable index between
            # reads. Rebuild from the verified source, retaining SHA protection.
            self.path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            self.header = _build_index(self.source, self.path, self.header['sha256'], self.header['fingerprint'])

    def metadata(self, scan_index=None, native_id=None):
        self._fresh()
        if scan_index is None and not native_id:
            raise AcquisitionUnavailable('saved spectrum has no raw scan identity')
        with self.connection() as db:
            row = db.execute('SELECT * FROM scans WHERE scan_index=?' if scan_index is not None else
                'SELECT * FROM scans WHERE native_id=?', (scan_index if scan_index is not None else native_id,)).fetchone()
        if row is None:
            raise AcquisitionUnavailable('saved raw scan does not exist in source mzML')
        metadata = json.loads(row['metadata'])
        if native_id and metadata['native_id'] != native_id:
            raise AcquisitionUnavailable('saved native spectrum id disagrees with raw scan index')
        return metadata

    def _fragment(self, metadata):
        self._fresh()
        with self.connection() as db:
            row = db.execute('SELECT offset,length,fragment_sha256 FROM scans WHERE scan_index=?',
                (metadata['scan_index'],)).fetchone()
        with self.source.open('rb') as stream:
            stream.seek(row['offset'])
            raw = stream.read(row['length'])
        if hashlib.sha256(raw).hexdigest() != row['fragment_sha256']:
            raise AcquisitionUnavailable('raw spectrum XML changed after content verification')
        self._fresh()
        declarations = ' '.join(('xmlns' + (':' + prefix if prefix else '') + '=' + quoteattr(uri))
            for prefix, uri in metadata.get('_namespaces', {}).items() if prefix != 'xml')
        element = ET.fromstring(('<auditRoot ' + declarations + '>').encode() + raw + b'</auditRoot>')[0]
        for parent in list(element.iter()):
            for child in list(parent):
                if child.tag.rsplit('}', 1)[-1] == 'referenceableParamGroupRef':
                    key = child.attrib.get('ref')
                    if key not in self.header.get('parameter_groups', {}):
                        raise AcquisitionUnavailable('undefined mzML parameter group in raw spectrum')
                    tag = parent.tag.rsplit('}', 1)[0] + '}cvParam' if '}' in parent.tag else 'cvParam'
                    for attrs in self.header['parameter_groups'][key]:
                        ET.SubElement(parent, tag, attrs)
        return element

    def raw_spectrum(self, scan_index=None, native_id=None):
        metadata = self.metadata(scan_index, native_id)
        # Exact source fragment digest is checked even on a warm index read.
        element = self._fragment(metadata)
        from LipidExplorer.dataprocess.prossmzml.reader import _decode_binary_arrays
        mz, intensity = _decode_binary_arrays(element)
        if len(mz) != len(intensity) or len(mz) > MAX_PEAKS:
            raise AcquisitionUnavailable('raw mzML binary arrays have invalid length')
        declared = metadata['declared_peak_count']
        if declared and len(mz) != declared:
            raise AcquisitionUnavailable('raw mzML binary arrays disagree with defaultArrayLength')
        if any(not math.isfinite(float(m)) or not math.isfinite(float(i)) for m, i in zip(mz, intensity)):
            raise AcquisitionUnavailable('raw spectrum contains nonfinite values')
        return metadata, mz, intensity

    def precursor_ms1(self, metadata):
        reference = metadata.get('precursor_scan_ref')
        if reference:
            try:
                selected = self.metadata(native_id=reference)
                if selected['ms_level'] == 1:
                    return selected, 'mzml_precursor_reference'
                return None, 'referenced_scan_is_not_ms1'
            except AcquisitionUnavailable:
                return None, 'precursor_reference_not_found'
        with self.connection() as db:
            row = db.execute('SELECT metadata FROM scans WHERE ms_level=1 AND scan_index<? '
                'ORDER BY scan_index DESC LIMIT 1', (metadata['scan_index'],)).fetchone()
        return (json.loads(row[0]), 'preceding_ms1_estimate') if row else (None, 'no_preceding_ms1')

    def scan_metadata(self, *, ms_level, rt_left, rt_right, limit=256):
        if not 1 <= limit <= 512:
            raise ValueError('acquisition scan limit must be between 1 and 512')
        self._fresh()
        with self.connection() as db:
            rows = db.execute('SELECT metadata FROM scans WHERE ms_level=? AND rt>=? AND rt<=? '
                'ORDER BY rt,scan_index LIMIT ?', (ms_level, rt_left, rt_right, limit + 1)).fetchall()
        return [json.loads(row[0]) for row in rows[:limit]], len(rows) > limit


class AcquisitionIndexCache:
    """Reuse immutable bindings inside one task, keeping all indexed read guards."""
    def __init__(self):
        self._entries = {}

    def get(self, source_file, cache_root):
        # Keep the constructor's behavior for general mappings/path objects.
        # Only ordinary registered records participate in this fast path.
        if type(source_file) is not dict or not isinstance(cache_root, (str, Path)):
            return AcquisitionIndex(source_file, cache_root)
        try:
            source_path = source_file['path']
            if not isinstance(source_path, (str, Path)):
                return AcquisitionIndex(source_file, cache_root)
            resolved_cache_root = Path(cache_root).expanduser().resolve()
            key = (str(source_path), source_file.get('size'), source_file.get('mtime_ns'),
                   source_file.get('sha256'), str(resolved_cache_root))
            hash(key)
        except (KeyError, TypeError, ValueError, OSError, RuntimeError):
            return AcquisitionIndex(source_file, cache_root)
        entry = self._entries.get(key)
        if entry is not None:
            index, db_fingerprint = entry
            try:
                fresh = (Path(source_path).expanduser().resolve(strict=True) == index.source
                         and _stat(index.source) == index.header['fingerprint']
                         and _stat(index.path) == db_fingerprint)
            except (OSError, ValueError, KeyError, RuntimeError):
                fresh = False
            if fresh:
                return index
            self._entries.pop(key, None)
        # Constructor errors propagate exactly as before and never enter cache.
        index = AcquisitionIndex(source_file, cache_root)
        try:
            db_fingerprint = _stat(index.path)
        except OSError:
            # A cleanup can remove a freshly published disposable index. Return
            # the valid binding; the original _fresh() still owns its recovery.
            return index
        self._entries[key] = (index, db_fingerprint)
        return index


def source_file_for_spectrum(package, spectrum, source_files):
    """Registered paths are accepted from trusted service code, never model args."""
    records = [dict(value, file_id=value.get('file_id', key)) for key, value in source_files.items()] \
        if isinstance(source_files, dict) else list(source_files or [])
    file_id = spectrum.get('source_file_id')
    if not file_id:
        return None, 'saved_spectrum_has_no_source_file_id'
    source = next((item for item in records if item.get('file_id') == file_id), None)
    if source is None:
        return None, 'source_file_is_not_registered'
    original = next((item for item in package.get('inputs', []) if item.get('file_id') == file_id), None)
    if original is None or not original.get('sha256'):
        return None, 'saved_result_has_no_source_sha256'
    record = dict(source)
    record['sha256'] = original['sha256']
    # Verify against the original result fingerprint, not a newly re-registered file.
    for field in ('size', 'mtime_ns'):
        if original.get(field) is not None:
            record[field] = original[field]
    return record, None


def enrich_spectrum_context(spectrum, source_file, cache_root, *, index_cache=None):
    """Return bounded acquisition metadata without changing the saved spectrum."""
    try:
        index = (index_cache.get(source_file, cache_root) if index_cache is not None
                 else AcquisitionIndex(source_file, cache_root))
        stored = spectrum.get('acquisition_context') or {}
        scan = spectrum.get('source_scan_index')
        native = spectrum.get('native_spectrum_id') or stored.get('native_id')
        origin = 'explicit_source_scan_index'
        if scan is None and stored.get('scan_index') is not None:
            scan = stored['scan_index']
            origin = 'saved_acquisition_context'
        if scan is None and native:
            origin = 'explicit_native_spectrum_id'
        elif scan is None and spectrum.get('raw_spectrum_id_kind') == 'native_mzml_index':
            scan = spectrum.get('raw_spectrum_id')
            origin = 'declared_native_raw_spectrum_index'
        elif scan is None:
            raise AcquisitionUnavailable('raw_spectrum_id has no native scan provenance; source_scan_index or native_spectrum_id is required')
        if scan is not None and (not isinstance(scan, int) or isinstance(scan, bool) or scan < 0):
            raise AcquisitionUnavailable('saved source_scan_index must be a nonnegative native mzML index')
        metadata = index.metadata(scan_index=scan, native_id=native)
        if metadata.get('ms_level') != 2:
            raise AcquisitionUnavailable('saved source scan is not an MS2 spectrum')
        polarity = str(spectrum.get('polarity') or '').lower()
        polarity = {'+': 'positive', 'pos': 'positive', '-': 'negative', 'neg': 'negative'}.get(polarity, polarity)
        if polarity in ('positive', 'negative') and metadata['polarity'] in ('positive', 'negative') \
                and polarity != metadata['polarity']:
            raise AcquisitionUnavailable('source scan polarity differs from the saved spectrum')
        precursor = _number(spectrum.get('precursor_mz'))
        selected = metadata.get('selected_precursor_mz')
        acquisition = str(spectrum.get('acquisition_type') or '').upper()
        window = metadata['isolation_window']
        if precursor is not None and acquisition in ('DIA', 'SWATH'):
            if all(window.get(key) is not None for key in ('target_mz', 'lower_offset', 'upper_offset')):
                if not window['target_mz'] - window['lower_offset'] <= precursor <= window['target_mz'] + window['upper_offset']:
                    raise AcquisitionUnavailable('saved feature precursor is outside the source isolation window')
        elif precursor is not None and selected is not None and acquisition != 'AIF':
            # Coarse identity guard, not a matching or annotation threshold.
            if abs(precursor - selected) > max(precursor * 50e-6, .05):
                raise AcquisitionUnavailable('source selected precursor differs from the saved DDA spectrum')
        processed_ce = _number(spectrum.get('collision_energy'))
        energies = metadata['collision_energy_records']
        if processed_ce is not None and processed_ce > 0 and len(energies) == 1 and energies[0].get('value') is not None:
            if abs(processed_ce - energies[0]['value']) > .01:
                raise AcquisitionUnavailable('source activation CE differs from the saved positive CE')
        # Audit native identity and bytes without decoding peak arrays.
        index._fragment(metadata)
        precursor, selection = index.precursor_ms1(metadata)
        result = {key: value for key, value in metadata.items() if not key.startswith('_')}
        result.update(status='available', source_sha256=index.header['sha256'],
            source_sha256_verified=index.expected_sha_verified, index_validation=index.header['validation'],
            cache_storage_strategy=index.cache_storage_strategy,
            scan_identity_origin=origin,
            source_file_id=source_file.get('file_id'),
            precursor_ms1={'selection': selection,
                'scan_index': precursor['scan_index'] if precursor else None,
                'native_id': precursor['native_id'] if precursor else None,
                'rt': precursor.get('rt') if precursor else None,
                'rt_delta_min': abs(metadata['rt'] - precursor['rt'])
                    if precursor and metadata.get('rt') is not None and precursor.get('rt') is not None else None},
            raw_spectrum_reference={'source_file_id': source_file.get('file_id'),
                'source_sha256': index.header['sha256'], 'scan_index': metadata['scan_index'],
                'native_id': metadata['native_id'], 'representation': 'original_mzml_centroid_or_profile_arrays'},
            processed_collision_energy=spectrum.get('collision_energy'),
            actual_deconvolution_status=spectrum.get('deconvolution_status', 'unknown'),
            processed_spectrum_kind=spectrum.get('spectrum_kind', 'unknown'))
        return result
    except (AcquisitionUnavailable, OSError, expat.ExpatError, ET.ParseError, sqlite3.Error, KeyError, ValueError) as exc:
        return {'status': 'unavailable', 'reason': str(exc), 'source_sha256_verified': False,
            'raw_spectrum_reference': None, 'actual_deconvolution_status': spectrum.get('deconvolution_status', 'unknown')}
