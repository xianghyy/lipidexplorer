#!/usr/bin/env python3
"""Read-only validation of production rules against spectra copied from server 2077.

Reference labels are used after identification. No class, adduct, or chain label
is supplied to the project. Commercial standards, measured biological-library
spectra, and LipidSearch annotations are reported separately.
"""
from __future__ import annotations

import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import argparse
import collections
import hashlib
import itertools
import json
import math
import multiprocessing
import re
import sys
import time
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import build_rule_mz_ranges, _get_rule_prep, _selection_composition_allowed
from LipidExplorer.prediction import identify_record
from LipidExplorer.ms2_match import score_rule_by_ms2
from LipidExplorer.parallel_worker import _candidate_passes_evidence
from audit_library_coverage import Observer, write_csv
from whole_rule_audit_20261003 import formula, materialize
from deep_theoretical_ms2_20261003 import mz

OUT = ROOT/'LipidExplorer/docs/validation/remote_data_20261003'
SOURCES = OUT/'sources'
LIB = ROOT/'libraryadd.xml'
DB = RANGES = ARGS = None
CANONICAL = {'GalCer':'HexCer', 'GlcCer':'HexCer', 'LacCer':'Hex2Cer',
             'PI_Cer':'IPC', 'PE_Cer':'CerPE', 'DGTSA':'DGTS', 'Co':'CoQ', 'AcCa':'CAR'}
ADDUCTS = {'M-H':'-H', 'M+H':'+H', 'M+NH4':'+NH4', 'M+NH3+H':'+NH4',
           'M+Na':'+Na', 'M+HCOO':'+HCOO', 'M+Formate':'+HCOO',
           'M+HAc-H':'+CH3COO', 'M+Hac-H':'+CH3COO', 'M+CH3COO':'+CH3COO',
           'M-CH3':'-CH3', 'M+H-H2O':'+H-H2O'}

def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name, data):
    (OUT/(name+'.json')).write_text(json.dumps(data, ensure_ascii=False, indent=2))
    if isinstance(data, list): write_csv(OUT/(name+'.csv'), data)
def normalize_adduct(raw): return ADDUCTS.get(str(raw).strip().replace('[','').replace(']','').rstrip('+-'))
def fingerprint(payload):
    peaks = payload['ms2']; base = max((p['intensity'] for p in peaks), default=1.) or 1.
    value = [round(payload['precursor_mz'], 5), payload['polarity'],
             sorted([round(p['mz'], 6), round(p['intensity']/base, 7)] for p in peaks)]
    return hashlib.sha256(json.dumps(value, separators=(',',':')).encode()).hexdigest()
def atoms_add(a,b):
    out=dict(a)
    for e,n in b.items():out[e]=out.get(e,0)+n
    return {e:n for e,n in out.items() if n}
def valid_peaks(raw):
    out=[]
    for p in raw:
        m,i=(p['mz'],p['intensity']) if isinstance(p,dict) else p[:2]
        m,i=float(m),float(i)
        if not math.isfinite(m+i) or m<=0 or i<0: raise ValueError('Nonfinite/invalid raw peak')
        out.append(dict(mz=m,intensity=i))
    if not out or max(p['intensity'] for p in out)<=0:raise ValueError('No positive-intensity peaks')
    return out

def identity(name):
    """Map explicit source shorthand only; unknown names remain uncurated."""
    if re.fullmatch(r'CoQ\d+',name):return 'CoQ', ['Coenzyme Q'], [name[3:]], None
    # Stop at the shorthand's closing parenthesis; a following IUPAC name
    # can contain additional parentheses. Preserve a chain's (2OH) suffix.
    m=re.match(r'^(\w+)\s*\(([^()]*(?:\([^)]*\)[^()]*)*)\)',name)
    if not m:raise ValueError('No explicit curated lipid shorthand')
    cls,body=m.groups();cls=CANONICAL.get(cls,cls)
    if cls.startswith('Lyso'):cls='L'+cls[4:]
    chains=re.split(r'[/_]',body)
    nonzero=[c for c in chains if c!='0:0']
    if cls in {'PC','PE','PS','PG','PI','PA'} and len(nonzero)==1:cls='L'+cls
    subtype=None
    if cls in {'PC','PE','PS','PG','PI','PA','LPC','LPE','LPS','LPG','LPI','LPA','DG','TG','MG'}:
        ether=next((c[:2] for c in nonzero if c.startswith(('O-','P-'))),'')
        mono=cls.startswith('L') or cls=='MG'
        subtype=('monoalkyl' if mono else 'alkyl-acyl') if ether=='O-' else (
            ('monoalkenyl' if mono else 'alkenyl-acyl') if ether=='P-' else
            ('monoacyl' if mono else 'triacyl' if cls=='TG' else 'diacyl'))
        if any(c.endswith('CHO') for c in nonzero):subtype='aldehyde'
        elif any(c.endswith('COOH') for c in nonzero):subtype='carboxylic'
    elif cls=='Cer':
        lcb=nonzero[0];hydroxy=any('(2OH)' in c for c in nonzero[1:])
        unsat=int(re.search(r':(\d+)',lcb)[1])
        if len(nonzero)==1:
            cls='SPB';subtype='phyto-SPH' if lcb.startswith('t') else 'Sphinganine' if unsat==0 else 'Sphingosine'
        else:
            subtype='phytoceramides' if lcb.startswith('t') else 'acylsphinganines' if unsat==0 else 'acylsphingosines'
            if hydroxy:subtype+='_alpha_hydroxy'
    elif cls=='HexCer':
        lcb=nonzero[0];hydroxy=any('(2OH)' in c for c in nonzero[1:]);unsat=int(re.search(r':(\d+)',lcb)[1])
        subtype=('t-Ceramide monosaccharides' if lcb.startswith('t') else
                 'Ceramide monosaccharides_dihydrosphingosine' if unsat==0 else 'Ceramide monosaccharides')
        if hydroxy:subtype+='_alpha_hydroxy'
    elif cls=='SM':
        if nonzero[0].startswith('t'):return cls,['phytosphingomyelins'],nonzero,None
        if nonzero[0].split(':')[1]=='0':return cls,['dihydrosphingomyelins'],nonzero,None
        return cls,['acyl','sphingomyelin'],nonzero,None
    elif cls=='CL':subtype='diacyl-diacyl' if len(nonzero)==4 else None
    elif cls=='FA':subtype='Straight chain fatty acids' if nonzero[0].split(':')[1]=='0' else 'Unsaturated fatty acids'
    elif cls=='Hex2Cer':subtype='t-Ceramide disaccharides' if nonzero[0].startswith('t') else 'Ceramide disaccharides'
    else:
        subtype={'CAR':'Fatty acyl carnitines','WE':'Wax monoesters','PFAA':'Primary amides',
            'MGDG':'Monogalactosyldiacylglycerol','DGDG':'Digalactosyldiacylglycerol',
            'SQDG':'Sulfoquinovosyldiacylglycerol','DGTS':'diacyl','CE':'sterolEsters',
            'IPC':'Ceramide phosphoinositol','CerPE':'Ceramide phosphoethanolamines',
            'LBPA':'Monoacylglycerophosphomonoradylglycerols'}.get(cls)
    return cls,([subtype] if subtype else []),nonzero,None

def source_checks(sample, db):
    a=db.adduct_ions.get(sample['expected_adduct'])
    if a is None:raise ValueError('Source adduct is outside the current library vocabulary')
    if a.charge==0:raise ValueError('Uncharged precursor')
    f=sample.get('expected_neutral_atoms')
    if f:
        ion=atoms_add(f,formula(a.formula))
        theo=mz(ion,a.charge)
        ppm=(sample['payload']['precursor_mz']-theo)/theo*1e6
        sample['reference_precursor_ppm']=ppm
        if abs(ppm)>8.:raise ValueError('Source formula/adduct/precursor disagree by >8 ppm')
    if not any(r.class_key in sample['expected_classes'] for r in db.lipid_ion_conditions):
        raise ValueError('Reference class is outside the 533-rule scope')
    sample['spectrum_fingerprint']=fingerprint(sample['payload'])

def base_sample(sid,name,source,adduct,polarity,precursor,peaks,**extra):
    return dict(id=sid,reference_name=name,source=source,reference_url='',
        expected_adduct=adduct,synthetic=False,independent_holdout=False,**extra,
        payload=dict(precursor_mz=float(precursor),polarity=polarity.lower(),ms2=valid_peaks(peaks),
            precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=20))

def prepare():
    OUT.mkdir(parents=True,exist_ok=True);db=load_database_condition(str(LIB));pool=[];excluded=[];manifest=[]
    remote={Path(v.split(None,1)[1]).name:v.split()[0] for v in (OUT/'remote_source_sha256.txt').read_text().splitlines()}
    all_counts={}
    for path in sorted(p for p in SOURCES.glob('*.json') if p.name.startswith(('GNPS-','HCE-','PNNL-'))):
        records=read(path);all_counts[path.name]=len(records)
        manifest.append(dict(file=str(path),sha256=sha(path),remote_sha256=remote.get(path.name),
            bytes=path.stat().st_size,records=len(records),matches_remote=sha(path)==remote.get(path.name)))
        for i,r in enumerate(records):
            m=r.get('metadata',r);pnnl=path.name.startswith('PNNL')
            name=m.get('Compound_Name',m.get('COMPOUND_NAME','')).split(';')[0].strip()
            sid=m.get('SpectrumID',m.get('SPECTRUMID',f'{path.stem}_{i}'))
            try:
                cls,subclasses,chains,_=identity(name)
                subclasses=subclasses or sorted({x.subclass_key for x in db.lipid_ion_conditions if x.class_key==cls})
                rawad=m.get('Adduct',m.get('ADDUCT'));adduct=normalize_adduct(rawad)
                if not adduct:raise ValueError('Unrecognized source adduct')
                peaks=json.loads(r['peaks_json']) if 'peaks_json' in r else r['peaks']
                instrument=m.get('Instrument',m.get('INSTRUMENT'))
                s=base_sample(sid,name,'PNNL commercial standard' if pnnl else 'GNPS biological library annotation',
                    adduct,m.get('Ion_Mode',m.get('IONMODE','')),m.get('Precursor_MZ',m.get('PEPMASS')),peaks,
                    source_file=path.name,source_index=i,expected_classes=[cls],expected_subclasses=subclasses,
                    expected_chains=chains,instrument=instrument,reference_quality=m.get('Library_Class',m.get('LIBRARYQUALITY',m.get('LIBQUALITY'))),
                    truth_status='Commercial-standard library identity' if pnnl else 'Biological-library annotation, not authenticated reference',
                    raw_adduct=rawad)
                s['reference_url']=m.get('url','https://gnps.ucsd.edu/ProteoSAFe/gnpslibraryspectrum.jsp?SpectrumID='+sid)
                if pnnl:
                    fm=re.search(r';\s*\[[^]]+\][+-]\s+(C[A-Za-z0-9]+)$',m['Compound_Name'])
                    if not fm:raise ValueError('No explicit precursor-ion formula in reference label')
                    # PNNL formula printed after the adduct denotes the ION.
                    s['source_ion_formula']=fm[1]
                    s['expected_neutral_atoms']=atoms_add(formula(fm[1]),{e:-n for e,n in formula(db.adduct_ions[adduct].formula).items()})
                elif m.get('FORMULA'):s['expected_neutral_atoms']=formula(m['FORMULA'])
                source_checks(s,db);pool.append(s)
            except (ValueError,TypeError,KeyError,AttributeError,IndexError) as exc:
                excluded.append(dict(source_file=path.name,source_index=i,id=sid,name=name,reason=str(exc)))
    zp=next(SOURCES.glob('MoNA*.zip'))
    with zipfile.ZipFile(zp) as z:records=json.loads(z.read(z.namelist()[0]))
    all_counts[zp.name]=len(records)
    manifest.append(dict(file=str(zp),sha256=sha(zp),remote_sha256=remote.get(zp.name),bytes=zp.stat().st_size,
        records=len(records),matches_remote=sha(zp)==remote.get(zp.name)))
    for i,r in enumerate(records):
        name=r['compound'][0]['names'][0]['name'];m={x['name']:x['value'] for x in r['metaData']}
        cm={x['name']:x['value'] for x in r['compound'][0]['metaData'] if x.get('category')!='theoretical adduct'}
        try:
            match=re.fullmatch(r'(PC|PE|PS|PI|PG)\(([^/]+)/(.+)\)',name)
            if not match:raise ValueError('Unsupported OxPL reference shorthand')
            cls,c1,c2=match.groups();adduct=normalize_adduct(m['precursor type'])
            s=base_sample(r['id'],name,'RIKEN measured oxidized phospholipid library',adduct,m['ionization mode'],
                m['precursor m/z'],[v.split(':') for v in r['spectrum'].split()],source_file=zp.name,source_index=i,
                expected_classes=['Ox'+cls],expected_subclasses=['oxidized'],expected_chains=[c1,c2],
                expected_neutral_atoms=formula(cm['molecular formula']),instrument=m['instrument'],
                collision_energy=m.get('collision energy'),raw_adduct=m['precursor type'],
                truth_status='Measured library generated by biogenic conversion; exact-isomer identity remains contributor metadata',
                precursor_provenance='Library precursor metadata is approximately exact theoretical m/z, not an independent calibration observation')
            s['reference_url']='https://mona.fiehnlab.ucdavis.edu/spectra/display/'+r['id']
            s['source_smiles']=cm.get('SMILES');source_checks(s,db);pool.append(s)
        except (ValueError,TypeError,KeyError,AttributeError) as exc:
            excluded.append(dict(source_file=zp.name,source_index=i,id=r['id'],name=name,reason=str(exc)))
    ls=[]
    for path in sorted((SOURCES/'LipidSearchA').glob('*.json')):
        r=read(path);name=r['ground_truth']['lipid_id'];inp=r['input']
        try:
            nm=re.match(r'^(.*\))([+-].*)$',name)
            if not nm:raise ValueError('No explicit adduct suffix in LipidSearch identity')
            cls,subclasses,chains,_=identity(nm[1]);cls=CANONICAL.get(cls,cls)
            subclasses=subclasses or sorted({x.subclass_key for x in db.lipid_ion_conditions if x.class_key==cls})
            s=base_sample('LS_'+path.stem,nm[1],'LipidSearch grade A sample annotation',nm[2],inp['polarity'],inp['precursor_mz'],inp['peaks'],
                source_file=str(path.relative_to(SOURCES)),expected_classes=[cls],expected_subclasses=subclasses,
                expected_chains=chains,rt=inp.get('rt'),truth_status='LipidSearch annotation only; not experimental ground truth',
                raw_source_sha256=sha(path),original_reference=r['ground_truth'])
            source_checks(s,db);ls.append(s)
        except (ValueError,KeyError,TypeError) as exc:
            excluded.append(dict(source_file=str(path.relative_to(SOURCES)),id=path.stem,name=name,reason=str(exc)))
    all_counts['LipidSearchA']=len(list((SOURCES/'LipidSearchA').glob('*.json')))
    # Sampling depends only on reference identity/instrument, never on results
    # or diagnostic-peak strength. One spectrum per molecule per stratum.
    pn=[s for s in pool if s['source']=='PNNL commercial standard'];strata=collections.defaultdict(list)
    for s in pn:strata[tuple(s['expected_classes']+s['expected_subclasses']+[s['expected_adduct'],s['instrument']])].append(s)
    selected=[]
    for key,rows in sorted(strata.items()):
        seen_names=set()
        for s in sorted(rows,key=lambda x:hashlib.sha256(x['id'].encode()).hexdigest()):
            if s['reference_name'] in seen_names:continue
            selected.append(s);seen_names.add(s['reference_name'])
            if len(seen_names)==12:break
    selected.extend(s for s in pool if s['source']!='PNNL commercial standard')
    lsgroups=collections.defaultdict(list)
    for s in ls:lsgroups[s['expected_classes'][0]].append(s)
    for key,rows in sorted(lsgroups.items()):
        seen_names=set()
        for s in sorted(rows,key=lambda x:hashlib.sha256(x['id'].encode()).hexdigest()):
            if s['reference_name'] in seen_names:continue
            selected.append(s);seen_names.add(s['reference_name'])
            if len(seen_names)==16:break
    prior=set();prior_ids=set()
    for p in (ROOT/'LipidExplorer/docs/validation').rglob('experimental_dataset.json'):
        if OUT in p.parents:continue
        for s in read(p):
            if s.get('synthetic') is True or str(s.get('source','')).lower().startswith('synthetic'):continue
            if 'payload' in s and 'polarity' in s['payload']:
                try:prior.add(fingerprint(s['payload']));prior_ids.add(s['id'])
                except (KeyError,TypeError,ValueError):pass
    dedup=[];seen=set();duplicate=[]
    for s in selected:
        fp=s['spectrum_fingerprint'];s['reused_in_local_development']=fp in prior or s['id'] in prior_ids
        if fp in seen:duplicate.append(dict(id=s['id'],source=s['source'],reason='Repeated precursor/polarity/relative peak table'));continue
        seen.add(fp);dedup.append(s)
    (OUT/'dataset').mkdir(exist_ok=True)
    (OUT/'dataset/experimental_dataset.json').write_text(json.dumps(dedup,ensure_ascii=False,indent=2))
    save('source_manifest',manifest);save('excluded_source_records',excluded);save('duplicate_selected_records',duplicate)
    save('preparation',dict(library=str(LIB),library_sha256=sha(LIB),source_records=all_counts,
        eligible_pnnl_records=len(pn),pnnl_strata=len(strata),selected_before_dedup=len(selected),
        selected=len(dedup),selected_sources=dict(collections.Counter(s['source'] for s in dedup)),
        selected_classes=dict(collections.Counter(s['expected_classes'][0] for s in dedup)),
        reused_local_development=sum(s['reused_in_local_development'] for s in dedup),
        all_remote_hashes_match=all(m['matches_remote'] for m in manifest),
        selection_policy='At most 12 distinct molecular labels per PNNL class/subclass/adduct/instrument stratum; all curatable OxPL and biological-library spectra; at most 16 molecular labels per LipidSearch class. Deterministic SHA order, before seeing identification outputs.',
        limitations=['Server contains previous evaluations of these datasets. This is fresh current-library regression evidence, not a pristine independent holdout.',
            'LipidSearch and biological-library labels are annotations, not authentic-standard truth.',
            'HexCer merges GlcCer/GalCer and does not validate hexose identity, stereochemistry, or sn position.']))
    print(json.dumps(read(OUT/'preparation.json'),ensure_ascii=False,indent=2),flush=True)

def infer_contexts(s,db):
    candidates=[];issues=[];chains=s['expected_chains']
    for n,r in enumerate(db.lipid_ion_conditions,1):
        if r.class_key not in s['expected_classes'] or r.subclass_key not in s['expected_subclasses']:continue
        if s['expected_adduct'] not in re.split('[;,]',r.adduct_ion_conditions[0]):continue
        prep=_get_rule_prep(db,r);sites=list(prep.options)
        if len(chains)!=len(sites):continue
        transformed=[('h'+c.replace('(2OH)','')) if '(2OH)' in c else c for c in chains]
        alternatives=[transformed]
        if not s['expected_classes'][0].startswith('Ox') and 2<=len(chains)<=4 and not chains[0].startswith(('d','t','m')):
            # Reference chain ordering is not an sn assignment. Different
            # sites can use different catalogs (for example TG aldehyde).
            alternatives=[list(p) for p in dict.fromkeys(itertools.permutations(transformed))]
        for ch in alternatives:
            keys={};indices={};bad=[]
            for site,c in zip(sites,ch):
                opts=prep.options[site];exact=[(i,o) for i,o in enumerate(opts) if o.sub_key==c]
                if not exact:
                    # Explicit existing underscore prefixes are cosmetic for
                    # named oxylipin keys; formula equality is checked below.
                    exact=[(i,o) for i,o in enumerate(opts) if o.sub_key.strip('_-')==c.strip('_-')]
                if not exact:bad.append(c);continue
                i,o=exact[0];keys[site]=o.sub_key;indices[site]=i
            if bad:issues.append(dict(rule_number=n,unavailable_members=bad));continue
            if not _selection_composition_allowed(r,prep,indices):
                issues.append(dict(rule_number=n,reason='Reference member combination outside declared composition limits',members=keys));continue
            try:c=materialize(db,n,s['expected_adduct'],keys)
            except (StopIteration,AssertionError,KeyError) as exc:issues.append(dict(rule_number=n,reason=str(exc)));continue
            if s.get('expected_neutral_atoms') and formula(c.formula)!=s['expected_neutral_atoms']:
                issues.append(dict(rule_number=n,reason='Named candidate differs from reference elemental formula',members=keys,
                    expected=s['expected_neutral_atoms'],candidate=formula(c.formula)));continue
            candidates.append((n,c));break
    return candidates,issues

def known_checks(samples,db):
    rows=[]
    for s in samples:
        contexts,issues=infer_contexts(s,db);checks=[]
        for n,c in contexts:
            peaks=[SimpleNamespace(**p) for p in s['payload']['ms2']];r=db.lipid_ion_conditions[n-1];ad=db.adduct_ions[s['expected_adduct']]
            scores={};matches={};targets=[]
            for tol in [8.,20.]:
                obs=Observer()
                score=score_rule_by_ms2(r,peaks,tol,0.,ad,variables=c.variables_formula,
                    variables_smiles=c.variables_smiles,variables_mass=c.variables_mass,variables_sub_key=c.variables_sub_key,
                    candidate_smiles=c.smiles,isotope_labels=c.isotope_labels,evidence_observer=obs)
                inp=SimpleNamespace(ms2=peaks,product_tol_ppm=tol,product_threshold=0.)
                gate=_candidate_passes_evidence(r,score,inp,ad,c.precursor_mz,variables=c.variables_formula,
                    variables_smiles=c.variables_smiles,variables_mass=c.variables_mass,variables_sub_key=c.variables_sub_key)
                # Restrict this diagnostic coverage to peaks below precursor
                # and outside its window. Raw pipeline input is unchanged.
                eligible=[p for p in peaks if p.mz<c.precursor_mz and abs(p.mz-c.precursor_mz)/c.precursor_mz*1e6>20.]
                matched_mz={m.observed_mz for m in score.matched};den=sum(p.intensity for p in eligible)
                ratio=sum(p.intensity for p in eligible if p.mz in matched_mz)/den if den else None
                scores[str(int(tol))]=dict(matched_ions=score.matched_ions,fragment_intensity_coverage=ratio,existing_gate_passed=gate)
                matches[str(int(tol))]=[dict(product_key=m.product_key,theoretical_mz=m.theoretical_mz,observed_mz=m.observed_mz,
                    ppm_error=m.ppm_error,intensity=m.intensity) for m in score.matched]
                if tol==8.:targets=obs.targets
            m8={m['observed_mz'] for m in matches['8']}
            eligible=[p for p in peaks if p.mz<c.precursor_mz and abs(p.mz-c.precursor_mz)/c.precursor_mz*1e6>20.]
            total=sum(p.intensity for p in eligible)
            gaps=[dict(mz=p.mz,intensity=p.intensity,fragment_intensity_fraction=p.intensity/total if total else 0.)
                for p in sorted(eligible,key=lambda p:p.intensity,reverse=True) if p.mz not in m8][:6]
            checks.append(dict(rule_number=n,class_key=r.class_key,subclass_key=r.subclass_key,adduct=s['expected_adduct'],
                member=c.variables_sub_key,formula=c.formula,reference_precursor_ppm=(s['payload']['precursor_mz']-c.precursor_mz)/c.precursor_mz*1e6,
                tolerance_checks=scores,matches=matches,unassigned_major_peaks=gaps,target_count=len(targets)))
        rows.append(dict(id=s['id'],source=s['source'],reference_name=s['reference_name'],context_count=len(contexts),
            context_issues=issues,contexts=checks))
    save('known_candidate_checks',rows)
    return {r['id']:r for r in rows}

def run_one(task):
    s,libhash,enginehash=task;path=OUT/'current/predictions'/(s['id']+'.json')
    samplehash=hashlib.sha256(json.dumps(s,sort_keys=True).encode()).hexdigest()
    if path.exists():
        cached=read(path)
        if (cached.get('library_sha256'),cached.get('engine_sha256'),cached.get('sample_sha256'))==(libhash,enginehash,samplehash):return cached['metrics']
    start=time.monotonic();inventory=[]
    args=SimpleNamespace(**vars(ARGS));args.csa_inventory_callback=inventory.extend
    try:
        out=identify_record(s['payload'],args,DB,RANGES);results=out.get('results',[])
        def class_ok(r):return r['class_key'] in s['expected_classes']
        def csa_ok(r):return class_ok(r) and r['adduct']==s['expected_adduct'] and r['subclass_key'] in s['expected_subclasses']
        def chains_ok(r):
            if not csa_ok(r):return False
            match=re.match(r'^[^(]+\((.*)\)$',r.get('class_keyID',''))
            if not match:return False
            ch=re.split(r'[_/]',match[1]);expected=[('h'+x.replace('(2OH)','')) if '(2OH)' in x else x for x in s['expected_chains']]
            return sorted(ch)==sorted(expected)
        def rank(pred):return next((i for i,r in enumerate(results,1) if pred(r)),None)
        matched=[r for r in results if csa_ok(r)]
        metrics=dict(id=s['id'],source=s['source'],name=s['reference_name'],expected_classes=s['expected_classes'],
            expected_subclasses=s['expected_subclasses'],expected_adduct=s['expected_adduct'],class_rank=rank(class_ok),
            csa_rank=rank(csa_ok),chain_rank=rank(chains_ok),candidate_count=len(results),
            expected_csa_before_display=any(c in s['expected_classes'] and sc in s['expected_subclasses'] and a==s['expected_adduct'] for c,sc,a,_ in inventory),
            csa_fragment_supported=any(r.get('details',{}).get('evidence_scope')=='fragment_supported' for r in matched),
            top_class=results[0]['class_key'] if results else None,top_identity=results[0].get('class_keyID') if results else None,
            top_adduct=results[0]['adduct'] if results else None,seconds=time.monotonic()-start)
        result=dict(reference=s,prediction=out,csa_inventory=inventory,metrics=metrics)
    except Exception as exc:
        metrics=dict(id=s['id'],source=s['source'],name=s['reference_name'],error=str(exc),seconds=time.monotonic()-start)
        result=dict(reference=s,metrics=metrics)
    result.update(library_sha256=libhash,engine_sha256=enginehash,sample_sha256=samplehash)
    path.write_text(json.dumps(result,ensure_ascii=False,indent=2));return metrics

def run(workers,limit=None):
    global DB,RANGES,ARGS
    data=read(OUT/'dataset/experimental_dataset.json')
    if limit:data=data[:limit]
    DB=load_database_condition(str(LIB));RANGES=build_rule_mz_ranges(DB)
    ARGS=SimpleNamespace(class_key=None,n_workers=1,chain_mode='auto',include_labeled=True,
        precursor_wide_tol_ppm=10.,polarity=None,ignore_input_polarity=False,debug=False,
        max_per_class=30,max_per_class_subclass_adduct=2,evidence_file=None,evidence_dir=None,library=str(LIB))
    (OUT/'current/predictions').mkdir(parents=True,exist_ok=True)
    hashes={p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}
    enginehash=hashlib.sha256(json.dumps(dict(runtime=hashes,settings=vars(ARGS),harness_sha256=sha(Path(__file__))),sort_keys=True).encode()).hexdigest();libhash=sha(LIB)
    start=time.monotonic();rows=[]
    with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('fork')) as pool:
        futures=[pool.submit(run_one,(s,libhash,enginehash)) for s in data]
        for f in as_completed(futures):
            rows.append(f.result())
            if len(rows)%50==0:print(f'Production LipidExplorer: {len(rows)}/{len(data)}, {time.monotonic()-start:.1f}s',flush=True)
    rows.sort(key=lambda x:x['id']);save('identification_rows',rows)
    assert libhash==sha(LIB),'Production library changed during validation'
    print('Checking independently named candidate contexts...',flush=True)
    checks=known_checks(data,DB)
    groups={}
    for src in sorted({s['source'] for s in data}):
        part=[r for r in rows if r['source']==src]
        groups[src]=dict(records=len(part),errors=sum('error' in r for r in part),
            class_top1=sum(r.get('class_rank')==1 for r in part),class_top20=sum(r.get('class_rank') is not None for r in part),
            csa_top1=sum(r.get('csa_rank')==1 for r in part),csa_top20=sum(r.get('csa_rank') is not None for r in part),
            explicit_chain_top20=sum(r.get('chain_rank') is not None for r in part),
            expected_csa_before_display=sum(r.get('expected_csa_before_display',False) for r in part),
            csa_fragment_supported=sum(r.get('csa_fragment_supported',False) for r in part),
            source_named_contexts_materialized=sum(bool(checks[r['id']]['contexts']) for r in part))
    save('identification_summary',dict(library=str(LIB),library_sha256=libhash,rules=len(DB.lipid_ion_conditions),
        dataset_sha256=sha(OUT/'dataset/experimental_dataset.json'),engine_sha256=enginehash,runtime_sha256=hashes,
        records=len(rows),seconds=time.monotonic()-start,groups=groups,
        parameters=dict(top_n=20,precursor_search_ppm=10.,precursor_sigma_ppm=5.,product_ppm=8.,
            product_threshold=0.,class_constraint=None,adduct_supplied=False,chain_supplied=False,include_labeled=True),
        interpretation='CSA is class + subclass + adduct. Returning a label is not proof of physical structure or diagnostic specificity. Chain metric is unordered exact shorthand agreement only; positional, stereochemical and named OxFA-isomer accuracy are not established. 20 ppm is a known-candidate mass-tolerance sensitivity check, not a change to the production identification parameters.'))
    print(json.dumps(read(OUT/'identification_summary.json'),ensure_ascii=False,indent=2),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--prepare',action='store_true');ap.add_argument('--run',action='store_true')
    ap.add_argument('--workers',type=int,default=3);ap.add_argument('--limit',type=int)
    a=ap.parse_args()
    if a.prepare:prepare()
    if a.run:run(a.workers,a.limit)
