#!/usr/bin/env python3
"""Freeze additional experimental MassBank spectra, without score-based selection."""
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import re
import sys
import requests
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'scripts')]
from prepare_completion_ms2 import classify
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass

OUT = ROOT / 'LipidExplorer/docs/validation/library_full_recheck_20261002/holdout'
REF = OUT / 'references'
PRIOR = ROOT / 'LipidExplorer/docs/validation/library_fragments_20261002/experimental_dataset.json'
QUERIES = ['phosphatidylserine', 'phosphatidylinositol', 'phosphocholine',
           'phosphoethanolamine', 'sphingomyelin', 'cholic acid', 'deoxycholic acid',
           'triolein', 'tripalmitin', 'diolein', 'cholesteryl oleate',
           'cholesteryl palmitate', 'palmitic acid', 'stearic acid',
           'sphingosine', 'sphingosine 1-phosphate', 'retinyl palmitate']
ADDUCTS = {'[M+H]+': ('+H', 'H1', 1), '[M-H]-': ('-H', 'H-1', -1),
           '[M+Na]+': ('+Na', 'Na1', 1), '[M+NH4]+': ('+NH4', 'N1 H4', 1),
           '[M+HCOO]-': ('+HCOO', 'C1 H1 O2', -1),
           '[M+CH3COO]-': ('+CH3COO', 'C2 H3 O2', -1),
           '[M+H-H2O]+': ('+H-H2O', 'H-1 O-1', 1),
           '[M-H2O+H]+': ('+H-H2O', 'H-1 O-1', 1)}


def request_json(url, path, params=None):
    if path.exists():
        return json.loads(path.read_text())
    response = requests.get(url, params=params, timeout=(15, 40))
    response.raise_for_status()
    result = response.json()
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2))
    return result


def extra_truth(compound):
    names = {n.lower() for n in compound.get('names', [])}
    lookup = {'triolein': ('TG', 'triacyl'), 'tripalmitin': ('TG', 'triacyl'),
              'diolein': ('DG', 'diacyl'), 'cholesteryl oleate': ('CE', 'sterolEsters'),
              'cholesteryl palmitate': ('CE', 'sterolEsters'),
              'palmitic acid': ('FA', 'Straight chain fatty acids'),
              'stearic acid': ('FA', 'Straight chain fatty acids'),
              'sphingosine': ('SPB', 'Sphingosine'),
              'sphingosine 1-phosphate': ('SPBP', 'Sphingosine 1-phosphate base'),
              'retinyl palmitate': ('VAE', 'retinyl_esters')}
    matches = {lookup[n] for n in names if n in lookup}
    if len(matches) == 1:
        cls, sub = next(iter(matches))
        return [cls], [sub]
    return classify(compound)


def main():
    REF.mkdir(parents=True, exist_ok=True)
    prior_ids = {s['id'] for s in json.loads(PRIOR.read_text())}
    searches, errors = [], []

    def search(query):
        data = request_json('https://massbank.eu/MassBank-api/records/search',
            REF / ('search_' + query.replace(' ', '_') + '.json'),
            dict(compound_name=query, ms_type='MS2'))
        ids = sorted({r['accession'] for r in data.get('data', [])} - prior_ids)
        selected = ids if len(ids) <= 12 else [ids[round(i * (len(ids)-1) / 11)] for i in range(12)]
        return dict(query=query, new_available=len(ids), selected=selected)

    with ThreadPoolExecutor(max_workers=5) as pool:
        jobs = {pool.submit(search, q): q for q in QUERIES}
        for future in as_completed(jobs):
            try:
                row = future.result(); searches.append(row)
                print('search', row['query'], row['new_available'], flush=True)
            except Exception as exc:
                errors.append(dict(query=jobs[future], error=str(exc)))
    selected = sorted({sid for r in searches for sid in r['selected']})
    with ThreadPoolExecutor(max_workers=5) as pool:
        jobs = {pool.submit(request_json, 'https://massbank.eu/MassBank-api/records/' + sid,
                            REF / (sid + '.json')): sid for sid in selected}
        for future in as_completed(jobs):
            try: future.result()
            except Exception as exc: errors.append(dict(id=jobs[future], error=str(exc)))

    dataset, excluded = [], []
    for sid in selected:
        path = REF / (sid + '.json')
        if not path.exists(): continue
        source = json.loads(path.read_text())
        try:
            compound, acquisition = source['compound'], source['acquisition']
            truth = extra_truth(compound)
            assert truth, 'No unambiguous covered lipid identity'
            instrument = acquisition.get('instrument_type', '')
            assert re.search('QTOF|QFT|TOF|ORBITRAP|ITFT', instrument, re.I), 'Not high resolution'
            focus = {v['subtag']: v['value'] for v in source['mass_spectrometry'].get('focused_ion', [])}
            adduct = ADDUCTS.get(focus.get('PRECURSOR_TYPE', focus.get('ION_TYPE')))
            assert adduct, 'Unsupported source adduct'
            formula = compound['formula']
            assert re.fullmatch(r'(?:[A-Z][a-z]?\d*)+', formula), 'Unsupported isotope/charged formula'
            mol = Chem.MolFromSmiles(compound.get('smiles') or '')
            assert mol and Chem.GetFormalCharge(mol) == 0, 'Neutral reference structure unavailable'
            assert rdMolDescriptors.CalcMolFormula(mol) == formula, 'Reference structure/formula disagree'
            # The project parser expects separated tokens when counts of one
            # are implicit; MassBank stores compact Hill formulas.
            atoms = {element:int(count or 1) for element,count in
                     re.findall(r'([A-Z][a-z]?)(\d*)', formula)}
            for element, count in parse_formula(adduct[1]).atoms.items():
                atoms[element] = atoms.get(element, 0) + count
            theoretical = ion_mz_from_neutral_mass(Formula(atoms).exact_mass(), adduct[2])
            observed = float(focus['PRECURSOR_M/Z'])
            ppm = (observed-theoretical) / theoretical * 1e6
            assert abs(ppm) <= 8, f'Reference precursor/formula differ {ppm:.3f} ppm'
            polarity = acquisition['mass_spectrometry']['ion_mode'].lower()
            assert (adduct[2] > 0) == (polarity == 'positive'), 'Polarity/adduct mismatch'
            peaks = [dict(mz=float(p['mz']), intensity=float(p['intensity']))
                     for p in source['peak']['peak']['values']]
            assert peaks, 'No numeric MS2'
            dataset.append(dict(id=sid, source='Additional experimental MassBank MS2',
                reference_name=compound['names'][0], reference_url='https://massbank.eu/MassBank/RecordDisplay?id='+sid,
                source_file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                expected_classes=truth[0], expected_subclasses=truth[1], expected_adduct=adduct[0],
                reference_formula=formula, reference_smiles=compound['smiles'],
                instrument=instrument, precursor_ppm=ppm,
                payload=dict(precursor_mz=observed, polarity=polarity, ms2=peaks,
                             precursor_tol_ppm=8., product_tol_ppm=8., product_threshold=0., top_n=10)))
        except Exception as exc:
            excluded.append(dict(id=sid, reason=str(exc)))
    assert not ({s['id'] for s in dataset} & prior_ids)
    (OUT / 'experimental_dataset.json').write_text(json.dumps(dataset, ensure_ascii=False, indent=2))
    (OUT / 'excluded.json').write_text(json.dumps(excluded, ensure_ascii=False, indent=2))
    summary = dict(records=len(dataset), classes=dict(Counter(s['expected_classes'][0] for s in dataset)),
        disjoint_from_previous_860=True, searches=searches, download_errors=errors,
        excluded=len(excluded), selection='Up to 12 evenly spaced new accessions per search, before prediction; no score-based inclusion',
        limitation='Same database may contain technical replicates; additional references are not a clinical validation or an FDR estimate')
    (OUT / 'summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2))
    print(json.dumps({k:v for k,v in summary.items() if k != 'searches'}, ensure_ascii=False, indent=2), flush=True)


if __name__ == '__main__': main()
