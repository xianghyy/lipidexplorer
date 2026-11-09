#!/usr/bin/env python3
"""Random access to genuine CerP PRM MS2 scans in public indexed mzML files.

Freeze original byte ranges and hashes. Does not represent them as full files.
"""
import csv
import hashlib
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from pathlib import Path
import requests
from lxml import etree as E

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from extract_lipidcreator_ms2_20261002 import binary_arrays, number
from LipidExplorer.formula import parse_formula
from audit_library_coverage import write_csv
F=ROOT/'LipidExplorer/docs/validation/library_further_paths_20261002'
CACHE=F/'references/cerp_original_ranges'
CACHE.mkdir(exist_ok=True)
BASE='https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1376/FILES/'


def main():
    source=list(csv.DictReader((F/'references/NegModeSTD_test_all_export.csv').open()))
    samples=[];diagnostics=[];manifests=[]
    for rep in [546,547]:
        name=f'QExHF03_HPLC_0000{rep}.mzML';url=BASE+name
        def get(start,end):
            tag=f'{rep}.{start}.{end}';p=CACHE/(tag+'.bin');meta=CACHE/(tag+'.json')
            if p.exists():
                m=json.loads(meta.read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==m['sha256']
                return p.read_bytes(),m
            # Small byte ranges avoid the public server's very slow large
            # responses. Reassemble only when all blocks share one ETag.
            if isinstance(start,int) and end-start+1>262144:
                spans=[(s,min(s+262143,end)) for s in range(start,end+1,262144)]
                with ThreadPoolExecutor(max_workers=4) as pool:
                    pieces=list(pool.map(lambda span:get(*span),spans))
                assert len({m['etag'] for _,m in pieces})==1
                data=b''.join(d for d,_ in pieces)
                assert len(data)==end-start+1
                total=pieces[0][1]['content_range'].split('/')[-1]
                m=dict(url=url,requested_range=f'{start}-{end}',content_range=f'bytes {start}-{end}/{total}',
                    etag=pieces[0][1]['etag'],bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),
                    local_file=str(p.relative_to(F)),assembled_from_verified_ranges=[x['content_range'] for _,x in pieces])
                p.write_bytes(data);meta.write_text(json.dumps(m,indent=2));return data,m
            for attempt in range(3):
                try:
                    r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=(15,45))
                    assert r.status_code==206,r.status_code
                    cr=r.headers['Content-Range'];assert len(r.content)==int(r.headers['Content-Length'])
                    data=r.content
                    m=dict(url=url,requested_range=f'{start}-{end}',content_range=cr,
                        etag=r.headers.get('ETag'),bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),
                        local_file=str(p.relative_to(F)))
                    p.write_bytes(data);meta.write_text(json.dumps(m,indent=2));return data,m
                except Exception:
                    if attempt==2:raise
        tail,meta=get('',1024)  # HTTP suffix byte range -1024
        total=int(meta['content_range'].split('/')[-1])
        index_start=int(re.search(rb'<indexListOffset>(\d+)</indexListOffset>',tail).group(1))
        idx,im=get(index_start,total-1)
        index_xml=re.search(rb'<indexList\b.*?</indexList>',idx,re.S).group()
        index=E.fromstring(index_xml)
        offsets=[(e.get('idRef'),int(e.text)) for e in index.findall("./index[@name='spectrum']/offset")]
        assert len(offsets)>1000
        rt=number(next(r['Retention Time'] for r in source if r['Replicate']==str(rep)
            and r['Peptide']=='CerP 18:0;2/16:0' and r['Fragment Ion']=='precursor'))
        def scan_at(i):
            data,m=get(offsets[i][1],offsets[i+1][1]-1)
            el=E.fromstring(data.strip());cv={e.get('accession'):e.get('value') for e in el.findall('.//cvParam')}
            return float(cv['MS:1000016'])
        lo,hi=0,len(offsets)-2
        while lo<hi:
            mid=(lo+hi)//2
            if scan_at(mid)<rt:lo=mid+1
            else:hi=mid
        width=180
        while True:
            first=max(0,lo-width);last=min(len(offsets)-2,lo+width)
            data,dm=get(offsets[first][1],offsets[last+1][1]-1)
            fragments=re.findall(rb'<spectrum\b.*?</spectrum>',data,re.S)
            elements=[E.fromstring(b) for b in fragments]
            range_rts=[float(el.find(".//cvParam[@accession='MS:1000016']").get('value')) for el in elements]
            if min(range_rts)<rt-.15 and max(range_rts)>rt+.15:break
            width*=2;assert width<2000
        eligible=[]
        for el in elements:
            cv={e.get('accession'):e.get('value') for e in el.findall('.//cvParam')}
            if cv.get('MS:1000511')!='2':continue
            scan_rt=float(cv['MS:1000016']);pm=float(cv['MS:1000744'])
            if abs(scan_rt-rt)>.15 or abs(pm-618.4868)/618.4868*1e6>8:continue
            eligible.append((float(cv['MS:1000285']),el,cv))
        assert eligible
        _,el,cv=max(eligible,key=lambda t:t[0])
        peaks=binary_arrays(el);pm=float(cv['MS:1000744'])
        scan_path=CACHE/f'{rep}.selected_spectrum.xml';scan_path.write_bytes(E.tostring(el))
        sample=dict(id=f'MTBLS1376_CerP_{rep}',source='MetaboLights original mzML MS2',
            reference_name='CerP 18:0;2/16:0',reference_url='https://www.ebi.ac.uk/metabolights/MTBLS1376',
            expected_classes=['CerP'],expected_subclasses=['dihydroceramide 1-phosphates'],expected_adduct='-H',
            instrument='Q Exactive HF',collision_energy=cv.get('MS:1000045'),original_file=name,
            original_file_url=url,original_file_etag=meta['etag'],
            source_file_checksum_reported=re.search(rb'<fileChecksum>(.*?)</fileChecksum>',tail).group(1).decode(),
            full_file_checksum_independently_verified=False,
            frozen_original_data_range=dm,scan_id=el.get('id'),rt=float(cv['MS:1000016']),
            author_precursor_rt=rt,eligible_scans=len(eligible),scan_filter=cv.get('MS:1000512'),
            selection='Maximum TIC among precursor-matched scans within +/-0.15 min of author precursor-peak RT; no fragment match or library score.',
            truth='Supplementary methods explicitly list this standard spiked into yeast; acquisition 546/547 are technical replicates. Database control label not used as truth.',
            payload=dict(precursor_mz=pm,polarity='negative',ms2=peaks,precursor_tol_ppm=8.,
                product_tol_ppm=8.,product_threshold=0.,top_n=10))
        samples.append(sample)
        fa=parse_formula('C16 H32 O2').exact_mass()
        # Theoretical neutral precursor ion (not its quadrupole isolation
        # setpoint) is used when calculating diagnostic neutral-loss masses.
        theoretical_precursor=parse_formula('C34 H69 N1 O6 P1').exact_mass()+.000548579909065
        for key,target in [('PO3-',parse_formula('P1 O3').exact_mass()+.000548579909065),
            ('H2PO4-',parse_formula('H2 P1 O4').exact_mass()+.000548579909065),
            ('NL_FA',theoretical_precursor-fa),
            ('NL_Ketene',theoretical_precursor-fa+parse_formula('H2 O1').exact_mass())]:
            peak=min(peaks,key=lambda p:abs(p['mz']-target));ppm=(peak['mz']-target)/target*1e6
            diagnostics.append(dict(replicate=rep,key=key,target_mz=target,nearest_mz=peak['mz'],
                ppm=ppm,within_8ppm=abs(ppm)<=8,absolute_intensity=peak['intensity'],
                relative_intensity=peak['intensity']/max(p['intensity'] for p in peaks)*100,
                selected_scan=el.get('id')))
        manifests.append(dict(file=name,url=url,partial_file=True,selected_scan=el.get('id'),
            rt=sample['rt'],author_rt=rt,eligible_scans=len(eligible),peak_count=len(peaks),
            frozen_ms2_block=dm,index_block=im))
        print(f'{rep}: scan {el.get("id")}, RT {sample["rt"]:.4f}, {len(peaks)} original peaks',flush=True)
    out=F/'raw_cerp';out.mkdir(exist_ok=True)
    (out/'experimental_dataset.json').write_text(json.dumps(samples,indent=2))
    (out/'source_manifest.json').write_text(json.dumps(manifests,indent=2))
    (out/'candidate_checks.json').write_text(json.dumps(diagnostics,indent=2))
    write_csv(out/'candidate_checks.csv',diagnostics)
    print(json.dumps(diagnostics,indent=2))


if __name__=='__main__':main()
