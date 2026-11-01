"""Derived per-feature evidence; portable archives retain the complete raw result."""
from collections import defaultdict
import json
from pathlib import Path
import zlib

from .packages import ENTITIES
from .store import encode


COLLECTIONS = ('spectra', 'candidates', 'matches', 'assessments', 'quantification', 'traces')


def index_feature_packets(db, project, path, package):
    grouped = {name: defaultdict(list) for name in COLLECTIONS}
    candidate_features = {c['candidate_id']: c['feature_id'] for c in package['candidates']}
    for name in COLLECTIONS:
        for row in package[name]:
            feature_id = row.get('feature_id') or candidate_features[row['candidate_id']]
            grouped[name][feature_id].append(row)
    annotations = {a['annotation_id']: a for a in package['fragment_annotations']}
    annotation_order = {aid: index for index, aid in enumerate(annotations)}
    snapshots = {}
    for saved in package.get('engine_snapshots', []):
        result = saved.get('result') or {}
        rows = []
        for row in result.get('results', result.get('candidates', [])):
            details = row.get('details') or {}
            rows.append({**{k: row[k] for k in ('name','class_keyID','class_key','adduct','rule_local_index') if k in row},
                'details': {k: details[k] for k in ('rule_local_index','variables_sub_key','variables_modifications',
                    'evidence_scope','ms2_structural_evidence','rule') if k in details}})
        snapshots[saved['spectrum_id']] = {'spectrum_id':saved['spectrum_id'],'result':{'results':rows,
            **{k:result[k] for k in ('search_diagnostics','evidence_gate_summary','search_method') if k in result}}}
    header = {key: value for key, value in package.items() if key not in ENTITIES or key == 'samples'}
    stat = Path(path).stat()
    db.execute('DELETE FROM feature_packets WHERE project=? AND package=?', (project, package['result_id']))
    db.execute('DELETE FROM trace_packets WHERE project=? AND package=?', (project, package['result_id']))
    for feature in package['features']:
        fid = feature['feature_id']
        packet = {name: grouped[name].get(fid, []) for name in COLLECTIONS}
        aids = {m.get('annotation_id') for m in packet['matches']}
        # Visit only referenced annotations; retain their original package
        # order rather than scan the entire catalog for every feature.
        ordered_aids = sorted((aid for aid in aids if aid in annotations), key=annotation_order.__getitem__)
        packet.update(features=[feature], fragment_annotations=[annotations[aid] for aid in ordered_aids],
            engine_snapshots=[snapshots[s['spectrum_id']] for s in packet['spectra'] if s['spectrum_id'] in snapshots],
            plot_specs=[], evidence_packet_version=2)
        # The cache is rebuildable. Fast compression limits storage without
        # making every feature interaction decompress a whole result package.
        data = zlib.compress(encode(packet).encode('utf8'), level=1)
        db.execute('INSERT INTO feature_packets VALUES(?,?,?,?)', (project, package['result_id'], fid, data))
        for trace in packet['traces']:
            db.execute('INSERT INTO trace_packets VALUES(?,?,?,?)', (project, package['result_id'], trace['trace_id'], fid))
    db.execute('INSERT OR REPLACE INTO package_contexts VALUES(?,?,?,?,?)', (project, package['result_id'], stat.st_size, stat.st_mtime_ns, encode(header)))


def decode_packet(header, data):
    return {**json.loads(header), **json.loads(zlib.decompress(data))}
