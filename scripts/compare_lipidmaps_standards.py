#!/usr/bin/env python3
"""Exactly name-mapped OxFA coverage against public high-resolution standards."""
import argparse
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from audit_library_coverage import (
    ROOT, Observer, write_csv, load_database_condition, _get_rule_prep,
    _candidate_from_selection, parse_formula, score_rule_by_ms2,
)

def normalize(s):
    return re.sub('[^a-z0-9]', '', (s or '').lower())

def compare(folder, library=None, source=None):
    folder.mkdir(parents=True, exist_ok=True)
    source = source or folder / 'references/lipidmaps_standards.json'
    spectra = json.loads(source.read_text())
    library = library or ROOT / 'libraryadd.xml'
    db = load_database_condition(str(library))
    index = defaultdict(list)
    for number, rule in enumerate(db.lipid_ion_conditions, 1):
        if rule.class_key != 'OxFA':
            continue
        prep = _get_rule_prep(db, rule)
        if len(prep.needed) != 1:
            continue
        site = prep.needed[0]
        for i, option in enumerate(prep.options[site]):
            index[normalize(option.sub_key)].append((number, rule, prep, {site:i}, option.sub_key))
    rows, missing, excluded = [], [], []
    numeric = [s for s in spectra if isinstance(s.get('spectra'),list) and s['spectra']]
    hr = [s for s in numeric if re.search(r'orbitrap|q.?tof|exactive',s.get('instrument') or '',re.I)
          and str(s.get('resolution') or '').replace(',','').isdigit()
          and float(str(s['resolution']).replace(',','')) >= 10000]
    for spectrum in hr:
        if spectrum.get('adduct') != '[M-H]-' or not spectrum.get('mz'):
            continue
        if not (spectrum.get('lm_id') or '').startswith('LMFA'):
            continue
        candidates = index.get(normalize(spectrum.get('lm_name')),[])
        if not candidates:
            missing.append(dict(spectrum_id=spectrum['id'],lm_id=spectrum['lm_id'],name=spectrum['lm_name'],
                reason='No exact normalized subKey mapping; not proof of class absence'))
            continue
        ai = db.adduct_ions['-H']
        for number,rule,prep,selection,sub_key in candidates:
            candidate = _candidate_from_selection(rule=rule,prep=prep,selected=selection,adduct=ai,
                adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
            if candidate is None:
                continue
            precursor = float(spectrum['mz'])
            precursor_ppm = (precursor-candidate.precursor_mz)/candidate.precursor_mz*1e6
            if abs(precursor_ppm) > 8:
                excluded.append(dict(spectrum_id=spectrum['id'],lm_id=spectrum['lm_id'],
                    name=spectrum['lm_name'],rule_number=number,subclass_key=rule.subclass_key,
                    substituent_key=sub_key,formula=candidate.formula,
                    precursor_mz=precursor,theoretical_precursor_mz=candidate.precursor_mz,
                    precursor_ppm=precursor_ppm,
                    reason='Isotope-labelled candidate has an unlabelled subKey' if re.search(r'\bD\d',candidate.formula or '')
                    else 'Precursor metadata conflict; requires source review, not proof of a rule error'))
                continue
            observer = Observer()
            score_rule_by_ms2(rule,(),8.,0.,ai,variables=candidate.variables_formula,
                variables_smiles=candidate.variables_smiles,variables_mass=candidate.variables_mass,
                variables_sub_key=candidate.variables_sub_key,candidate_smiles=candidate.smiles,
                evidence_observer=observer)
            base_intensity = max(float(p['intensity']) for p in spectrum['spectra'])
            retained = [p for p in spectrum['spectra'] if float(p['mz'])>=80
                and float(p['intensity'])>=base_intensity*.01 and abs(float(p['mz'])-precursor)>.02]
            explained,unexplained = [],[]
            for peak in sorted(retained,key=lambda p:p['intensity'],reverse=True):
                mz=float(peak['mz'])
                matches=[t for t in observer.targets if abs(t['theoretical_mz']-mz)<=mz*8e-6]
                item=dict(mz=mz,relative_intensity=float(peak['intensity'])/base_intensity,
                    matched_keys=[t['product_key'] for t in matches])
                (explained if matches else unexplained).append(item)
            total=sum(float(p['intensity']) for p in retained)
            coverage=sum(p['relative_intensity']*base_intensity for p in explained)/total if total else None
            rows.append(dict(spectrum_id=spectrum['id'],lm_id=spectrum['lm_id'],name=spectrum['lm_name'],
                rule_number=number,subclass_key=rule.subclass_key,substituent_key=sub_key,
                instrument=spectrum['instrument'],resolution=spectrum['resolution'],
                precursor_mz=precursor,theoretical_precursor_mz=candidate.precursor_mz,
                precursor_ppm=precursor_ppm,formula=candidate.formula,retained_peak_count=len(retained),
                explained_peak_count=len(explained),explained_intensity_fraction=coverage,
                unexplained_top10=unexplained[:10],explained_peaks=explained))
    metadata=dict(library=str(library.resolve()),library_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
        reference_url='https://www.lipidmaps.org/databases/standardspectraDB/download/json',
        reference_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        downloaded_records=len(spectra),numeric_spectra=len(numeric),
        image_or_other_records=len(spectra)-len(numeric),
        numeric_categories=dict(Counter((s.get('lm_id') or '')[2:4] for s in numeric)),
        high_resolution_numeric_spectra=len(hr),name_mapped_candidate_comparisons=len(rows)+len(excluded),
        excluded_comparisons=len(excluded),exactly_mapped_comparisons=len(rows),
        unique_spectra_compared=len({r['spectrum_id'] for r in rows}),
        unique_standard_names=len({r['name'] for r in rows}),rules_compared=len({r['rule_number'] for r in rows}),
        limitations='Exact normalized subKey names plus precursor within 8ppm. Declared Orbitrap/QTOF/Exactive, resolution>=10000. MS2 8ppm, m/z>=80, intensity>=1% base peak, precursor excluded within 0.02 Da. Rows are spectrum-rule comparisons, not distinct spectra. Unexplained peaks are not automatically diagnostic fragments. Export does not expose collision energy; component pages may provide it.')
    for name,data in [('standard_comparison_summary',metadata),('standard_comparison',rows),('standard_unmapped',missing),('standard_excluded',excluded)]:
        (folder/f'{name}.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
        if isinstance(data,list):
            write_csv(folder/f'{name}.csv',data)
    print(json.dumps(metadata,ensure_ascii=False,indent=2))
    for row in rows:
        if row['name'] in ('12-HETE','15-HETE','Maresin 1','Resolvin D1'):
            print(row['spectrum_id'],row['name'],'ppm',round(row['precursor_ppm'],3),
                'coverage',round(row['explained_intensity_fraction'] or 0,3),
                'unexplained',[(round(p['mz'],5),round(p['relative_intensity'],3)) for p in row['unexplained_top10'][:5]])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,default=ROOT/'libraryadd.xml')
    p.add_argument('--output',type=Path,default=ROOT/'LipidExplorer/docs/validation/library_20260930')
    p.add_argument('--source',type=Path)
    a=p.parse_args();compare(a.output,a.library,a.source)
