#!/usr/bin/env python3
"""Extract unmodified PRM MS2 arrays from two public standard-mix injections.

Choose maximum TIC within +-0.15 min of the author's precursor peak RT.
No library matching, fragment identity, or candidate score selects the scan.
"""
import base64
import csv
import hashlib
import json
import struct
import sys
import zlib
from collections import Counter
from pathlib import Path
from lxml import etree as E

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT/'scripts'))
from LipidExplorer.loader import load_database_condition
from LipidExplorer.formula import parse_formula
from audit_library_coverage import write_csv

F=ROOT/'LipidExplorer/docs/validation/library_further_paths_20261002'
REF=F/'references'


def number(s):return float(s.replace(',','.'))


def binary_arrays(e):
    arrays={}
    for a in e.findall('./{*}binaryDataArrayList/{*}binaryDataArray'):
        codes={x.get('accession') for x in a.findall('./{*}cvParam')}
        assert not codes.intersection({'MS:1002312','MS:1002313','MS:1002314'})
        b=base64.b64decode(a.findtext('./{*}binary') or '')
        if 'MS:1000574' in codes:b=zlib.decompress(b)
        dtype='d' if 'MS:1000523' in codes else 'f';n=8 if dtype=='d' else 4
        assert len(b)%n==0
        v=struct.unpack('<'+dtype*(len(b)//n),b)
        for k in ['MS:1000514','MS:1000515']:
            if k in codes:arrays[k]=v
    mz,i=arrays['MS:1000514'],arrays['MS:1000515']
    assert len(mz)==len(i)==int(e.get('defaultArrayLength'))
    return [dict(mz=m,intensity=v) for m,v in zip(mz,i)]


def main():
    rows=list(csv.DictReader((REF/'NegModeSTD_test_all_export.csv').open()))
    # The supplementary methods explicitly list the spiked standard names.
    # The two added CL transitions are absent from that list, so exclude them
    # from positive truth. Database positive/negative-control labels are not
    # used to determine truth; they conflict with the author's written method.
    refs={rep:{r['Peptide']:r for r in rows if r['Replicate']==str(rep)
               and r['Fragment Ion']=='precursor' and not r['Peptide'].startswith('CL ')}
          for rep in [546,547]}
    db=load_database_condition(str(ROOT/'libraryadd.xml'))
    subclasses={}
    for r in db.lipid_ion_conditions:subclasses.setdefault(r.class_key,set()).add(r.subclass_key)
    dataset=[];provenance=[];diagnostic=[]
    for rep in [546,547]:
        p=REF/f'QExHF03_HPLC_0000{rep}.mzML'
        assert p.exists()
        chosen={};scans=Counter();window_scans=Counter()
        for _,e in E.iterparse(str(p),tag='{*}spectrum'):
            v={x.get('accession'):x.get('value') for x in e.findall('./{*}cvParam')}
            if v.get('MS:1000511')=='2':
                cv={x.get('accession'):x.get('value') for x in e.findall('.//{*}cvParam')}
                precursor=float(cv['MS:1000744']);rt=float(cv['MS:1000016'])
                for name,r in refs[rep].items():
                    target=number(r['Precursor Mz'])
                    if abs(precursor-target)/target*1e6>8:continue
                    scans[name]+=1
                    if abs(rt-number(r['Retention Time']))>.15:continue
                    window_scans[name]+=1
                    tic=float(cv.get('MS:1000285',0))
                    if name in chosen and chosen[name]['tic']>=tic:continue
                    chosen[name]=dict(id=e.get('id'),rt=rt,precursor_mz=precursor,tic=tic,
                        collision_energy=cv.get('MS:1000045'),scan_filter=cv.get('MS:1000512'),
                        ms2=binary_arrays(e))
            e.clear()
            while e.getprevious() is not None:del e.getparent()[0]
        file_hash=hashlib.sha256(p.read_bytes()).hexdigest()
        for name,r in refs[rep].items():
            assert name in chosen,(rep,name)
            s=chosen[name];cls=name.split()[0]
            assert cls in subclasses,cls
            expected_adduct='+HCOO' if cls in {'PC','SM'} else '-H'
            subs=sorted(subclasses[cls])
            if cls=='CerP':subs=['dihydroceramide 1-phosphates']
            sample=dict(id=f'MTBLS1376_{rep}_'+name.replace(' ','_').replace('/','-').replace(';','_'),
                source='MetaboLights raw standard-mix MS2',reference_name=name,
                reference_url='https://www.ebi.ac.uk/metabolights/MTBLS1376',
                expected_classes=[cls],expected_subclasses=subs,expected_adduct=expected_adduct,
                instrument='Q Exactive HF',collision_energy=s['collision_energy'],
                original_file=p.name,source_file_sha256=file_hash,scan_id=s['id'],
                rt=s['rt'],author_rt=number(r['Retention Time']),scan_filter=s['scan_filter'],
                truth='Named standard spiked into yeast matrix, author supplementary methods; an apex scan of a mixture, not a pure-standard spectrum. Most subclass labels not curated; class metrics only.',
                selection='Maximum TIC within +/-0.15 min of published precursor peak RT; no library score or fragment match used.',
                payload=dict(precursor_mz=s['precursor_mz'],polarity='negative',ms2=s['ms2'],
                    precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=10))
            dataset.append(sample)
            provenance.append({k:sample[k] for k in ['id','reference_name','original_file','scan_id','rt','author_rt','source_file_sha256']}
                | dict(peak_count=len(s['ms2']),all_matching_scans=scans[name],rt_window_scans=window_scans[name]))
            if cls=='CerP':
                # Two Calico candidates are screened against the real MS2,
                # without automatically adding unobserved theoretical ions.
                pm=s['precursor_mz'];fa=parse_formula('C16 H32 O2').exact_mass()
                for key,target in [('PO3-H',parse_formula('P1 O3').exact_mass()+.000548579909065),
                    ('H2PO4-H',parse_formula('H2 P1 O4').exact_mass()+.000548579909065),
                    ('NL_FA',pm-fa),('NL_Ketene',pm-fa+parse_formula('H2 O1').exact_mass())]:
                    peak=min(s['ms2'],key=lambda p:abs(p['mz']-target))
                    ppm=(peak['mz']-target)/target*1e6
                    diagnostic.append(dict(replicate=rep,key=key,target_mz=target,nearest_measured_mz=peak['mz'],
                        ppm=ppm,within_8ppm=abs(ppm)<=8,absolute_intensity=peak['intensity'],
                        relative_intensity=peak['intensity']/max(p['intensity'] for p in s['ms2'])*100,
                        selected_scan=s['id']))
    out=F/'raw_standards';out.mkdir(exist_ok=True)
    (out/'experimental_dataset.json').write_text(json.dumps(dataset,indent=2))
    write_csv(out/'scan_provenance.csv',provenance)
    write_csv(out/'cerp_candidate_checks.csv',diagnostic)
    (out/'cerp_candidate_checks.json').write_text(json.dumps(diagnostic,indent=2))
    result=dict(records=len(dataset),classes=dict(Counter(s['expected_classes'][0] for s in dataset)),
        technical_replicates=2,unique_standards=len(refs[546]),
        identity_not_from_database_control_label=True,raw_peaks_not_averaged_or_rounded=True,
        selection_not_based_on_library=True,cerp=diagnostic)
    (out/'extraction_summary.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))


if __name__=='__main__':main()
