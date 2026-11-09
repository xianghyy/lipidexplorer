#!/usr/bin/env python3
"""Download primary software references and diverse experimental MassBank MS2."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import requests

ROOT = Path(__file__).resolve().parents[1]
F = ROOT / 'LipidExplorer/docs/validation/library_completion_20261001/references'
QUERIES = ['phosphatidylserine', 'phosphatidylinositol', 'phosphatidylglycerol',
 'phosphatidic acid', 'cardiolipin', 'sphingomyelin', 'glucosylceramide',
 'galactosylceramide', 'sulfatide', 'ceramide-1-phosphate', 'lysophosphatidylethanolamine',
 'lysophosphatidylcholine', 'phosphoethanolamine', 'phosphocholine', 'phosphoglycerol',
 'phosphoserine', 'phosphoinositol', 'monoacylglycerol', 'monopalmitin', 'acylcarnitine',
 'palmitoylcarnitine', 'oleoylethanolamide', 'palmitoylethanolamide', 'cholic acid',
 'deoxycholic acid', 'lithocholic acid', 'vitamin D3', 'dihydrocholesterol',
 'dehydroergosterol', 'DGTS', 'DGTA', 'seminolipid', 'FAHFA',
 'hydroperoxy phosphatidylcholine', 'oxidized phosphatidylcholine', 'lipid A',
 'ornithine lipid', 'N-acyl glycylserine', 'sulfonolipid']


def download(url, dest):
    if dest.exists():
        return dest.read_bytes()
    r = requests.get(url, timeout=50)
    r.raise_for_status()
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(r.content)
    return r.content


def search(term):
    dest = F / ('search_' + term.replace(' ', '_') + '.json')
    if dest.exists():
        data = json.loads(dest.read_text())
    else:
        r = requests.get('https://massbank.eu/MassBank-api/records/search',
            params={'compound_name': term, 'ms_type': 'MS2'}, timeout=50)
        r.raise_for_status()
        data = r.json()
        dest.write_text(json.dumps(data, indent=2))
    hits = data.get('data', [])
    # Deterministic sample spanning contributors/accession ranges; numerical
    # acquisition/identity checks happen later, before benchmark inclusion.
    ids = sorted({row['accession'] for row in hits})
    if len(ids) > 36:
        ids = sorted({ids[round(i * (len(ids)-1)/35)] for i in range(36)})
    return {'query': term, 'total': len(hits), 'selected': ids}


def main():
    F.mkdir(parents=True, exist_ok=True)
    searches, errors = [], []
    with ThreadPoolExecutor(max_workers=5) as ex:
        jobs = {ex.submit(search, q): q for q in QUERIES}
        for fut in as_completed(jobs):
            try:
                row = fut.result(); searches.append(row)
                print(row['query'], row['total'], flush=True)
            except Exception as e:
                errors.append({'query': jobs[fut], 'error': str(e)})
    ids = sorted({sid for row in searches for sid in row['selected']})
    with ThreadPoolExecutor(max_workers=5) as ex:
        jobs = {ex.submit(download, 'https://massbank.eu/MassBank-api/records/' + sid,
            F / (sid + '.json')): sid for sid in ids}
        for fut in as_completed(jobs):
            try:
                fut.result()
            except Exception as e:
                errors.append({'accession': jobs[fut], 'error': str(e)})
    (F/'massbank_search_manifest.json').write_text(json.dumps(
        {'searches': sorted(searches, key=lambda x:x['query']), 'errors': errors}, indent=2))
    print('records', len(ids), 'errors', len(errors), flush=True)


if __name__ == '__main__':
    main()
