#!/usr/bin/env python3
"""Freeze broad experimental regression inputs, preserving measured numbers."""
from pathlib import Path
from collections import Counter
import hashlib, json, re, sys
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from LipidExplorer.formula import Formula, parse_formula, ion_mz_from_neutral_mass
F = ROOT/'LipidExplorer/docs/validation/library_completion_20261001'
OLD = ROOT/'LipidExplorer/docs/validation/library_repair_round2_20261001'


def classify(c):
    names = [n.lower() for n in c.get('names', [])]
    name = ' '.join(names)
    mol = Chem.MolFromSmiles(c.get('smiles') or '')
    ester = len(mol.GetSubstructMatches(Chem.MolFromSmarts('C(=O)O[C]'))) if mol else 0
    if 'sphingomyelin' in name:
        return ['SM'], []
    if any(n in ['palmitoylethanolamide', 'palmitoyl ethanolamide'] for n in names):
        return ['NAE'], []
    if 'palmitoyl' in name and 'carnitine' in name:
        return ['CAR'], []
    if 'phosphatidylinositol' in name:
        return ['LPI' if 'lyso' in name else 'PI'], []
    if 'phosphatidylserine' in name or ('glycero' in name and 'phosphoserine' in name):
        return ['LPS' if ester==1 else 'PS'], []
    if ('glycero' in name and 'phosphoethanolamine' in name):
        return ['LPE' if ester==1 else 'PE'], []
    if ('glycero' in name and 'phosphocholine' in name) or 'lyso-pc' in name or 'lysolecithin' in name:
        if mol and ester==1:
            return ['LPC'], []
        if mol and ester==2:
            return (['PC', 'OxPC'], []) if 'glutaryl' in name else (['PC'], [])
    if 'phosphatidylglycerol' in name or 'phosphoglycerol' in name or 'phospho-(1-sn-glycerol)' in name:
        return ['PG'], []
    if any(n in ['12:0/12:0pa', '1,2-dilauroyl-sn-glycero-3-phosphate'] for n in names):
        return ['PA'], []
    if any(n in ['1-myristoyllysophosphatidic acid', '1-myristoyl-2-hydroxy-sn-glycero-3-phosphate',
                 '1-tetradecanoyl-2-sn-glycero-3-phosphate'] for n in names):
        return ['LPA'], []
    bile = {'cholic acid':'CA','cholate':'CA','deoxycholic acid':'DCA','deoxycholate':'DCA',
        'chenodeoxycholic acid':'CDCA','ursodeoxycholic acid':'UDCA','lithocholic acid':'LCA',
        'taurocholic acid':'TCA','taurocholate':'TCA','taurodeoxycholic acid':'TDCA',
        'taurochenodeoxycholic acid':'TCDCA','taurochenodeoxycholate':'TCDCA',
        'tauroursodeoxycholic acid':'TUDCA','taurolithocholic acid':'TLCA','lithocholyltaurine':'TLCA',
        'glycocholic acid':'GCA','glycocholate':'GCA','glycochenodeoxycholate':'GCDCA',
        'glycochenodeoxycholic acid':'GCDCA','chenodeoxycholic acid glycine conjugate':'GCDCA',
        'glycolithocholic acid':'GLCA','glycoursodeoxycholic acid':'GUDCA'}
    for n in names:
        if n in bile:
            key = bile[n]
            return ([key, 'BA'] if key=='LCA' else [key]), []
    return None


def main():
    data = json.loads((OLD/'experimental_dataset.json').read_text()); ids={s['id'] for s in data}
    excluded = []
    adducts={'[M+H]+':('+H','H1',1),'[M-H]-':('-H','H-1',-1),
        '[M+Na]+':('+Na','Na1',1),'[M+NH4]+':('+NH4','N1 H4',1),
        '[M+H-H2O]+':('+H-H2O','H-1 O-1',1),'[M-H2O+H]+':('+H-H2O','H-1 O-1',1),
        '[M+HCOO]-':('+HCOO','C1 H1 O2',-1),'[M+CH3COO]-':('+CH3COO','C2 H3 O2',-1),
        '[M+K]+':('+K','K1',1),'[M-2H]2-':('-2H','H-2',-2)}
    for p in sorted((F/'references').glob('MSBNK-*.json')):
        s=json.loads(p.read_text());sid=s['accession']
        if sid in ids:continue
        c=s['compound'];acq=s['acquisition'];inst=acq.get('instrument_type','');truth=classify(c)
        focus={v['subtag']:v['value'] for v in s['mass_spectrometry'].get('focused_ion',[])}
        a=adducts.get(focus.get('PRECURSOR_TYPE',focus.get('ION_TYPE')))
        reason=None
        if not truth:reason='Identity is not an unambiguous covered lipid'
        elif not re.search('QTOF|QFT|TOF|ORBITRAP|ITFT',inst,re.I):reason='Not high-resolution MS2'
        elif not a:reason='Unsupported source adduct'
        if reason:excluded.append({'id':sid,'name':c['names'][0],'reason':reason});continue
        try:
            formula=c['formula']
            assert re.fullmatch(r'(?:[A-Z][a-z]?\d*)+',formula),formula
            atoms={e:int(n or 1) for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',formula)}
            for e,n in parse_formula(a[1]).atoms.items():atoms[e]=atoms.get(e,0)+n
            observed=float(focus['PRECURSOR_M/Z']);theo=ion_mz_from_neutral_mass(Formula(atoms).exact_mass(),a[2]);ppm=(observed-theo)/theo*1e6
            assert abs(ppm)<=8, f'Precursor/formula disagree: {ppm:.3f} ppm'
            assert (a[2]>0)==(acq['mass_spectrometry']['ion_mode'].upper()=='POSITIVE')
            peaks=[{'mz':float(x['mz']),'intensity':float(x['intensity'])} for x in s['peak']['peak']['values']]
            assert peaks
        except Exception as e:
            excluded.append({'id':sid,'name':c['names'][0],'reason':str(e)});continue
        st={v['subtag']:v['value'] for v in acq['mass_spectrometry'].get('subtags',[])}
        data.append({'id':sid,'source':'MassBank','reference_name':c['names'][0],
            'reference_url':'https://massbank.eu/MassBank/RecordDisplay?id='+sid,
            'source_file_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'source_license':s.get('license'),
            'expected_classes':truth[0],'expected_subclasses':truth[1],'expected_adduct':a[0],
            'reference_formula':formula,'reference_smiles':c.get('smiles'),'precursor_ppm':ppm,
            'instrument':inst,'resolution':st.get('RESOLUTION'),'collision_energy':st.get('COLLISION_ENERGY'),
            'cohort':'new_diverse_ms2','payload':{'precursor_mz':observed,
                'polarity':acq['mass_spectrometry']['ion_mode'].lower(),'ms2':peaks,
                'precursor_tol_ppm':8.,'product_tol_ppm':8.,'product_threshold':0.,'top_n':10}})
        ids.add(sid)
    actual_classes={r.get('classKey') for r in __import__('lxml.etree',fromlist=['etree']).parse(str(ROOT/'libraryadd.xml')).findall('.//lipidIonCondition')}
    # Explicit truth aliases are defined by chemical identity, never by the
    # candidate predicted by the tested system.
    aliases={}
    for s in data:
        s['expected_classes']=[aliases.get(c,c) for c in s['expected_classes']]
        assert set(s['expected_classes'])<=actual_classes,s['expected_classes']
        assert not {'class_key','adduct'} & s['payload'].keys()
    (F/'experimental_dataset.json').write_text(json.dumps(data,ensure_ascii=False,indent=2))
    (F/'experimental_excluded.json').write_text(json.dumps(excluded,ensure_ascii=False,indent=2))
    print(json.dumps({'records':len(data),'new':len(data)-558,'classes':dict(Counter(s['expected_classes'][0] for s in data)),
        'excluded':len(excluded)},ensure_ascii=False,indent=2))


if __name__=='__main__':main()
