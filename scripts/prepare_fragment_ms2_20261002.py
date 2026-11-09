#!/usr/bin/env python3
"""Freeze authentic numeric MS2; preserve raw precursor/peak values."""
from pathlib import Path
import hashlib
import json
import re
import sys
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass

F = ROOT/'LipidExplorer/docs/validation/library_fragments_20261002'
OLD = ROOT/'LipidExplorer/docs/validation/library_completion_20261001'
ADDUCTS = {'[M-H]-': ('-H','H-1'), '[M+CH3COO]-': ('+CH3COO','C2 H3 O2'),
    '[M+HCOOH-H]-': ('+HCOO','C1 H1 O2'), '[M+HCOO]-': ('+HCOO','C1 H1 O2'),
    '[M-CH3]-': ('-CH3','C-1 H-3')}


def main():
    dataset = json.loads((OLD/'experimental_dataset.json').read_text())
    old_ids = {s['id'] for s in dataset}
    added, excluded = [], []
    for name in ('ceramide_records_manifest.json','PC_records_manifest.json'):
        for item in json.loads((F/'references'/name).read_text()):
            sid = item['id']
            if sid in old_ids:
                continue
            path = F/'references'/(sid+'.json')
            s = json.loads(path.read_text())
            compound = s['compound']; refname = compound['names'][0]
            ms = s['acquisition']['mass_spectrometry']
            focus = {v['subtag']:v['value'] for v in s['mass_spectrometry']['focused_ion']}
            raw_adduct = focus.get('PRECURSOR_TYPE',focus.get('ION_TYPE'))
            adduct = ADDUCTS.get(raw_adduct)
            if ms.get('ms_type') != 'MS2' or ms.get('ion_mode') != 'NEGATIVE' or not adduct:
                excluded.append(dict(id=sid, reason='Not selected negative MS2/adduct',adduct=raw_adduct)); continue
            atoms = {e:int(n or 1) for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',compound['formula'])}
            for e,n in parse_formula(adduct[1]).atoms.items():
                atoms[e] = atoms.get(e,0)+n
            mz = float(focus['PRECURSOR_M/Z'])
            theo = ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),-1)
            ppm = (mz-theo)/theo*1e6
            if abs(ppm)>8:
                excluded.append(dict(id=sid,reason='Source precursor metadata differ from formula/adduct by >8 ppm',ppm=ppm));continue
            if 'lactosyl' in refname.lower():
                cls,sub = 'Hex2Cer','Ceramide disaccharides'
            elif 'ceramide' in refname.lower() or 'N-oleoyl-D-erythro-sphingosine' == refname:
                cls = 'Cer'
                sub = 'acylsphinganines' if 'd18:0' in refname else 'acylsphingosines'
            elif 'phosphatidylcholine' in refname.lower():
                cls = 'LPC' if 'lyso' in refname.lower() else 'PC'
                sub = 'alkenyl-acyl' if 'alkenyl' in refname.lower() else 'alkyl-acyl' if 'alkyl' in refname.lower() else 'monoacyl' if cls=='LPC' else 'diacyl'
            else:
                excluded.append(dict(id=sid,reason='No curated class mapping',name=refname));continue
            peaks = s['peak']['peak']['values']
            conditions = {v['subtag']:v['value'] for v in ms.get('subtags',[])}
            added.append(dict(id=sid,source='MassBank',reference_name=refname,
                reference_url='https://massbank.eu/MassBank/RecordDisplay?id='+sid,
                source_file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                expected_classes=[cls],expected_subclasses=[sub],expected_adduct=adduct[0],
                instrument=s['acquisition'].get('instrument_type'),
                collision_energy=conditions.get('COLLISION_ENERGY'),precursor_ppm=ppm,
                payload=dict(precursor_mz=mz,polarity='negative',
                    ms2=[dict(mz=p['mz'],intensity=p['intensity']) for p in peaks],
                    precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=10)))
    dataset.extend(added)
    (F/'experimental_dataset.json').write_text(json.dumps(dataset,ensure_ascii=False,indent=2))
    (F/'new_experimental_dataset.json').write_text(json.dumps(added,ensure_ascii=False,indent=2))
    (F/'experimental_excluded.json').write_text(json.dumps(excluded,ensure_ascii=False,indent=2))
    summary = dict(baseline_records=len(dataset)-len(added),new_records=len(added),total_records=len(dataset),
        new_class_adduct_counts={str(k):v for k,v in Counter((s['expected_classes'][0],s['expected_adduct']) for s in added).items()},
        excluded=len(excluded),new_source_name_groups=len({s['reference_name'] for s in added}),
        dataset_sha256=hashlib.sha256((F/'experimental_dataset.json').read_bytes()).hexdigest(),
        limitations='Authentic numeric spectra; names used only for reporting labels, never input constraints. Repeated CE spectra are not independent molecules. No ganglioside MS2 records found in MassBank searches; free Neu5Ac spectra are fragment/formula references, not ganglioside identification tests.')
    (F/'dataset_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
