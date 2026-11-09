#!/usr/bin/env python3
"""Curate experimental MoNA spectra by neutral formula and molecular graph.

Stereochemistry is ignored for graph compatibility. This does not authenticate
positional/stereochemical identity or turn contributor labels into ground truth.
"""
import collections
import hashlib
import json
import re
import sys
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _selection_composition_allowed
from whole_rule_audit_20261003 import materialize, formula, canonical
from validate_remote_lipid_data_20261003 import base_sample, normalize_adduct, source_checks, fingerprint
from audit_library_coverage import write_csv

RDLogger.DisableLog('rdApp.*')
P=ROOT/'LipidExplorer/docs/validation/remote_data_20261003'
OUT=P/'targeted_oxfa';OUT.mkdir(exist_ok=True)
source=P/'sources/MoNA-targeted-experimental.json'
records=json.loads(source.read_text());db=load_database_condition(str(ROOT/'libraryadd.xml'))
graphs=collections.defaultdict(list)
for n,r in enumerate(db.lipid_ion_conditions,1):
    if r.class_key!='OxFA':continue
    prep=_get_rule_prep(db,r)
    if set(prep.options)!={'R1'}:continue
    ak=next((a for a in re.split('[;,]',r.adduct_ion_conditions[0]) if a in db.adduct_ions),None)
    for idx,o in enumerate(prep.options['R1']):
        if not _selection_composition_allowed(r,prep,{'R1':idx}):continue
        c=materialize(db,n,ak,{'R1':o.sub_key})
        graphs[canonical(c.smiles)].append(dict(rule_number=n,member=o.sub_key,subclass=r.subclass_key,
            formula=formula(c.formula),adducts=re.split('[;,]',r.adduct_ion_conditions[0])))
old=json.loads((ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json').read_text())
def peak_key(ps):
    ps=[(float(p['mz']),float(p['intensity'])) if isinstance(p,dict) else (float(p[0]),float(p[1])) for p in ps]
    base=max((i for m,i in ps),default=1) or 1
    return tuple(sorted((round(m,4),round(i/base,5)) for m,i in ps))
old_peak_tables={peak_key(s['spectra']) for s in old}
data=[];excluded=[];seen=set()
for idx,r in enumerate(records):
    names=[x['name'] for c in r.get('compound',[]) for x in c.get('names',[])]
    try:
        compound=r['compound'][0];meta={x['name']:x['value'] for x in r['metaData']}
        cm={x['name']:x['value'] for x in compound['metaData'] if x.get('category')!='theoretical adduct'}
        # Preserve submitted isotope placement when a computed duplicate is
        # present. Explicitly separate H/D in RDKit's molecular formula.
        cm.update({x['name']:x['value'] for x in compound['metaData'] if not x.get('computed',False) and x.get('category')!='theoretical adduct'})
        smiles=cm.get('SMILES',cm.get('smiles'))
        mol=Chem.MolFromSmiles(smiles) if smiles else Chem.MolFromInchi(compound.get('inchi',''))
        if mol is None:raise ValueError('No parseable molecular graph')
        neutral=formula(rdMolDescriptors.CalcMolFormula(mol,True,True))
        matches=[x for x in graphs.get(canonical(Chem.MolToSmiles(mol)),[]) if x['formula']==neutral]
        if not matches:raise ValueError('Source graph is outside named OxFA members (stereochemistry ignored)')
        adduct=normalize_adduct(meta.get('precursor type'))
        if adduct is None:raise ValueError('Unsupported source adduct')
        compatible=[x for x in matches if adduct in x['adducts']]
        if not compatible:raise ValueError('Source graph exists but no compatible adduct in its rule')
        s=base_sample('MONA_'+r['id'],names[0],'Remote MoNA experimental OxFA reference',adduct,
            meta.get('ionization mode',''),meta['precursor m/z'],[x.split(':') for x in r['spectrum'].split()],
            expected_classes=['OxFA'],expected_subclasses=sorted({x['subclass'] for x in compatible}),
            expected_members=sorted({x['member'] for x in compatible}),expected_neutral_atoms=neutral,
            graph_compatible_contexts=compatible,source_names=names,source_index=idx,instrument=meta.get('instrument type'),
            compound_kind=compound.get('kind'),source_library=r.get('library'),raw_record_provenance=r['_remote_provenance'],
            truth_status='Experimental source; graph-compatible contributor identity, no independent authentication',
            graph_stereochemistry_ignored=True,collision_energy=meta.get('collision energy'))
        source_checks(s,db)
        s['payload']['top_n']=10
        s['reference_url']='https://mona.fiehnlab.ucdavis.edu/spectra/display/'+r['id']
        s['reused_lipidmaps_peak_table']=peak_key(s['payload']['ms2']) in old_peak_tables
        if s['spectrum_fingerprint'] in seen:raise ValueError('Duplicate precursor/polarity/relative peak array')
        seen.add(s['spectrum_fingerprint']);data.append(s)
    except (ValueError,KeyError,TypeError,AttributeError) as exc:
        excluded.append(dict(id=r.get('id'),names=names,reason=str(exc)))
(OUT/'experimental_dataset.json').write_text(json.dumps(data,ensure_ascii=False,indent=2))
(OUT/'excluded.json').write_text(json.dumps(excluded,ensure_ascii=False,indent=2));write_csv(OUT/'excluded.csv',excluded)
summary=dict(extracted_high_resolution_experimental=len(records),curated=len(data),excluded=len(excluded),
    source_file_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
    distinct_compatible_rules=sorted({x['rule_number'] for s in data for x in s['graph_compatible_contexts']}),
    reused_lipidmaps_peak_tables=sum(s['reused_lipidmaps_peak_table'] for s in data),
    matched_rule_members=dict(collections.Counter(x['member'] for s in data for x in s['graph_compatible_contexts'])),
    exclusion_counts=dict(collections.Counter(e['reason'] for e in excluded)),
    limitations='Metadata/formula/connectivity checks curate references; graph compatibility removes stereochemistry and does not prove source identity. Existing standard spectra are flagged rather than counted as fresh independent data.')
(OUT/'preparation.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
print(json.dumps(summary,ensure_ascii=False,indent=2))

# Six measured PGF2alpha-d4 records have a native (unlabelled) structure and
# formula in their metadata. Keep them in a separate exploratory set. The
# D4 composition is an explicitly declared hypothesis supported by the name
# and precursor mass; isotope positions are not authenticated by the source.
exploratory=[];hypothesis=materialize(db,492,'-H',{'R1':'PGF2alpha-d4'})
for r in records:
    name=r['compound'][0]['names'][0]['name']
    if name!='PGF2alpha-[d4]':continue
    meta={x['name']:x['value'] for x in r['metaData']}
    cm={x['name']:x['value'] for x in r['compound'][0]['metaData'] if not x.get('computed',False)}
    if canonical(cm['SMILES'],isotope=False)!=canonical(hypothesis.smiles,isotope=False):continue
    adduct=normalize_adduct(re.sub(r'\]1([+-])$',r']\1',str(meta['precursor type'])))
    if adduct!='-H':continue
    s=base_sample('MONA_META_CONFLICT_'+r['id'],name,'Experimental PGF2d4, inconsistent isotope metadata',adduct,
        meta['ionization mode'],meta['precursor m/z'],[x.split(':') for x in r['spectrum'].split()],
        expected_classes=['OxFA'],expected_subclasses=[db.lipid_ion_conditions[491].subclass_key],
        expected_members=['PGF2alpha-d4'],expected_member={'R1':'PGF2alpha-d4'},audit_rule_number=492,
        expected_neutral_atoms={'C':20,'H':30,'D':4,'O':5},instrument=meta.get('instrument'),
        raw_record_provenance=r['_remote_provenance'],raw_molecular_formula=cm.get('molecular formula'),
        raw_smiles=cm['SMILES'],raw_adduct=meta['precursor type'],
        truth_status='Exploratory isotope hypothesis only; source label says D4 while its structure/formula omit D.',
        isotope_position_authenticated=False,imputed_composition_hypothesis='C20H30D4O5 from PGF2d4 name and compatible precursor mass; no source peak modified')
    source_checks(s,db);s['payload']['top_n']=10
    s['reference_url']='https://mona.fiehnlab.ucdavis.edu/spectra/display/'+r['id']
    exploratory.append(s)
(OUT/'exploratory_pgfd4').mkdir(exist_ok=True)
(OUT/'exploratory_pgfd4/experimental_dataset.json').write_text(json.dumps(exploratory,ensure_ascii=False,indent=2))
print('Exploratory isotope-metadata conflicts:',len(exploratory))
