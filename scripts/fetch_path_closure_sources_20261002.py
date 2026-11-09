#!/usr/bin/env python3
"""Freeze primary sources and record HTTP failures; never edit the rule library."""
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
from lxml import etree, html

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'LipidExplorer/docs/validation/library_path_closure_20261002/references'
SOURCES = {
    'brassicasterol_pubchem.json': 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5281327/property/MolecularFormula,CanonicalSMILES/JSON',
    'vitamin_d3_2021.pdf': 'https://backend.orbit.dtu.dk/ws/files/241953369/1_s2.0_S030881462100594X_main.pdf',
    'sterols2012_oa.xml': 'https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC3371252',
    'sterols2012_supp_index.html': 'https://pmc.ncbi.nlm.nih.gov/articles/instance/3371252/bin/supp_53_7_1399__index.html',
    'dgta2017_si.docx': 'https://analyticalsciencejournals.onlinelibrary.wiley.com/doi/suppl/10.1002/rcm.7818/supinfo/rcm7818-sup-0001-SI.docx',
    'phytoplankton2020.html': 'https://www.mdpi.com/1660-3397/18/2/78',
    'phytoplankton2020_supp.pdf': 'https://www.mdpi.com/1660-3397/18/2/78/s1',
    'metabolights1375_files.html': 'https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1375/FILES/',
    'metabolights1382_files.html': 'https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1382/FILES/',
}
for name, pmc in {
    'seminolipid2010': '2975728', 'cerp2009': '2724058',
    'phthalate2023': '9890958', 'ngc_gm3_2017': '5224593',
    'ngc_gangliosides2025': '11822045', 'oxidized_sm2020': '7221532',
    'asg2011': '3073460', 'asg2013': '3612988',
    'sulfonolipid2022': '9275813', 'sterols2012': '3371252',
}.items():
    SOURCES[name + '.bioc.xml'] = f'https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/PMC{pmc}/unicode'


def fetch(item):
    name, url = item
    p = OUT / name
    def validate(b):
        if name.endswith('.bioc.xml'):
            tree=etree.fromstring(b)
            texts=tree.xpath('//passage/text/text()')
            if not texts:raise ValueError('No BioC article passages')
            return texts
        if name.endswith('.pdf') and not b.startswith(b'%PDF'):
            raise ValueError('Not a PDF')
        if name.endswith('.json'):json.loads(b)
        if name.endswith('.html') and any(s in b.lower() for s in [b'preparing to download',b'checking your browser',b'challenge-platform']):
            raise ValueError('Browser challenge; not an article/supplement')
        return None
    if p.exists():
        b = p.read_bytes()
        try:validate(b)
        except Exception as e:return dict(name=name,url=url,cached=True,bytes=len(b),usable=False,error=str(e))
        return dict(name=name, url=url, cached=True, usable=True,bytes=len(b), sha256=hashlib.sha256(b).hexdigest())
    try:
        r = requests.get(url, timeout=(12, 40))
        row = dict(name=name, url=url, status=r.status_code, final_url=r.url,
                   content_type=r.headers.get('Content-Type'), bytes=len(r.content))
        if r.status_code == 200 and not ('Checking your browser' in r.text[:2000] if 'text' in r.headers.get('Content-Type','') else False):
            texts=validate(r.content)
            p.write_bytes(r.content)
            row['sha256'] = hashlib.sha256(r.content).hexdigest()
            row['usable']=True
            if name.endswith('.bioc.xml'):
                (OUT / name.replace('.bioc.xml', '.txt')).write_text('\n'.join(texts))
        else:
            row['usable'] = False
        return row
    except Exception as e:
        return dict(name=name, url=url, error=str(e), usable=False)


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(fetch, SOURCES.items()))
    (OUT.parent / 'source_manifest.json').write_text(json.dumps(rows, indent=2))
    for r in rows:
        print(r['name'], r.get('status', 'cached'), r.get('bytes'), r.get('error',''), flush=True)
