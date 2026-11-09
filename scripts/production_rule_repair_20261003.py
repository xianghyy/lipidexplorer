#!/usr/bin/env python3
"""Stage evidence-supported XML repairs and generate actual-project regressions.

Theoretical spectra check implementation, not physical ion abundance or FDR.
Original public spectra are reused development references, not a new holdout.
"""
from __future__ import annotations
import argparse
import collections
import copy
import hashlib
import html
import json
import os
import re
import sys
from pathlib import Path
from lxml import etree as E

ROOT = Path('/data1/xiahy/software')
sys.path[:0] = [str(ROOT), str(ROOT/'scripts')]
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep, _selection_composition_allowed
from deep_theoretical_ms2_20261003 import materialize, score_case, formula, combine, mz, unique_peaks, sha, read
from audit_library_coverage import write_csv
from LipidExplorer.ms2_match import ms2_evidence_scope

A = ROOT/'LipidExplorer/docs/validation/library_whole_audit_20261003'
D = A/'theoretical_ms2_deep_20261003'
OUT = A/'production_repair_20261003'
LIB = ROOT/'libraryadd.xml'
BASE = OUT/'libraryadd.before.xml'
STAGE = OUT/'libraryadd.repaired.xml'
BASE_SHA = '330148021b49069faec0fe26864584fc952a0a29f6b9e1ec04152fdba6d0090b'
RAW = ROOT/'LipidExplorer/docs/validation/library_20260930/references/lipidmaps_standards.json'

def save(name, value):
    (OUT/(name+'.json')).write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf-8')
    if isinstance(value,list): write_csv(OUT/(name+'.csv'),value)

def datasets(name, records):
    p=OUT/name; p.mkdir(exist_ok=True)
    (p/'experimental_dataset.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')

def loss_observations(db):
    """Independent neutral subtraction against original HR peak tables."""
    raw={s['id']:s for s in read(RAW)}
    refs=read(ROOT/'LipidExplorer/docs/validation/library_full_recheck_20261002/review_361_533/validate_final/real_spectrum_rule_checks.json')
    rows=[]
    for ref in refs:
        n=ref['rule_number'];s=raw[ref['spectrum_id']]
        c=materialize(db,n,'-H',ref['current_selected_name'])
        if abs(float(s['mz'])-c.precursor_mz)/c.precursor_mz*1e6>10:continue
        _,tt,_=score_case(db,n,'-H',c,[])
        base=max(p['intensity'] for p in s['spectra'])
        for waters in [0,1,2]:
            fm=combine((formula(c.formula),1),('H',-1),('C2H4O',-1),('H2O',-waters))
            if min(fm.values())<0:continue
            target=mz(fm,-1)
            hits=[p for p in s['spectra'] if abs(p['mz']-target)/target*1e6<=8 and p['intensity']/base>=.01]
            if hits:
                rows.append(dict(rule_number=n,member=ref['current_selected_name'],spectrum_id=s['id'],
                    name=s['lm_name'],waters=waters,formula=fm,theoretical_mz=target,
                    hits=[dict(**p,relative_intensity=p['intensity']/base) for p in hits],
                    already_covered=[t['product_key'] for t in tt if abs(t['theoretical_mz']-target)/target*1e6<=1]))
    save('acetaldehyde_loss_observations',rows)

def prepare():
    OUT.mkdir(exist_ok=True)
    if not BASE.exists(): BASE.write_bytes(LIB.read_bytes())
    assert sha(BASE)==BASE_SHA
    assert sha(LIB) in {BASE_SHA,sha(STAGE) if STAGE.exists() else BASE_SHA}
    loss_observations(load_database_condition(str(BASE)))
    tree=E.parse(str(BASE)); rules=tree.getroot().findall('lipidIonCondition')
    trial_rules=E.parse(str(D/'libraryadd.trial_101_441.xml')).getroot().findall('lipidIonCondition')
    changes=[]
    for n in [101,441]:
        original=rules[n-1]; replacement=copy.deepcopy(trial_rules[n-1]); original.getparent().replace(original,replacement)
        rules[n-1]=replacement
    for row in read(D/'trial_changes.json'):
        row=copy.deepcopy(row); row['deployment']='Staged for production after paired regressions'
        row['primary_urls']=['https://pmc.ncbi.nlm.nih.gov/articles/PMC2723218/'] if row['rule_number']==101 else [
            'https://pubmed.ncbi.nlm.nih.gov/2207389/',
            'https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03020002',
            'https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03020006']
        changes.append(row)

    def product(n,key,ak,expression,members,basis,urls,observations=None,atoms=None):
        r=rules[n-1]; assert key not in {p.get('productKey') for p in r.findall('.//productIon')}
        z=-1 if ak=='-H' else 1
        p=E.SubElement(r.find('productIonCondition'),'productIon',productKey=key,
            category='C0',level='2',charge=str(z),ionFilter=ak)
        if members: p.set('subKeyFilter',';'.join(m+'@R1' for m in members))
        p.text=expression; p.tail='\n            '
        changes.append(dict(rule_number=n,action='add_product',product_key=key,adduct=ak,
            expression=expression,members=members,formula=formula(atoms) if atoms else None,
            independent_mz=mz(formula(atoms),z) if atoms else None,basis=basis,primary_urls=urls,
            original_observations=observations or [],isomer_specificity_proven=False,
            new_ordinary_gate=False,abundance_prediction=False))

    def fixed(n,key,atoms,members,basis,urls,observations=None):
        product(n,key,'-H','$FM{'+' '.join(e+str(v) for e,v in formula(atoms).items())+'}',
            members,basis,urls,observations,atoms)

    # Ring-cleavage loss: only documented or measured members are enabled.
    # CO2 (43.9898) is a different loss from C2H4O (44.0262).
    obs=read(OUT/'acetaldehyde_loss_observations.json')
    allowed={412,413,414,415,416,419,420,421,422,423,425,426,427,428,440,443,492,498}
    groups=collections.defaultdict(list)
    for row in obs:
        if row['rule_number'] in allowed and not row['already_covered']:
            groups[row['rule_number'],row['waters']].append(row)
    for (n,waters),rows in sorted(groups.items()):
        members=sorted({r['member']['R1'] for r in rows})
        if n==440: members=['TXB2','TXB3','TXB1','23-Dinor-TXB2','23-Dinor-TXB1']
        if n==492: members=['PGF2alpha-d4','8-isoPGF2alpha-d4']
        suffix='' if waters==0 else ('-H2O' if waters==1 else '-2H2O')
        loss='C2 H'+str(4+2*waters)+' O'+str(1+waters)
        expression=rules[n-1].find('baseStructure').text+' + $AI - $FM{'+loss+'}'
        urls=['https://pubmed.ncbi.nlm.nih.gov/24203404/','https://pmc.ncbi.nlm.nih.gov/articles/PMC3728984/']
        if n==440: urls=['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03030003',
            'https://cdn.caymanchem.com/cdn/insert/19668.pdf']
        product(n,'M-H-C2H4O'+suffix,'-H',expression,members,
            'Original exact product masses and independent parent-minus-C2H4O balance; ring-cleavage pathway, subsequent water loss. A shared family ion, not an isomer-specific assignment.',
            urls,rows)

    urls_txb=['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03030003',
        'https://cdn.caymanchem.com/cdn/insert/19668.pdf',
        'https://www.hopkinsmedicine.org/-/media/neurology-neurosurgery/documents/cahn/quantitative-lipid-analysis.pdf',
        'https://www.lebchem.uni-wuppertal.de/fileadmin/Chemie/lebensmittelchemie/Forschung/Oxylipin_Methods/2023_Hartung_Anal_Bioanal_Chem_with_SI.pdf']
    for key,fm,member,basis in [
        ('diag_167_dinor_txb2','C9H11O3','23-Dinor-TXB2','Native TXB2 C11H15O3 minus C2H4 for the carboxyl-chain shortening; exact spectra 411 and 1201.'),
        ('diag_141_dinor_txb2','C7H9O3','23-Dinor-TXB2','Native TXB2 C9H13O3 minus C2H4; manufacturer transition 341>141 and exact spectra.'),
        ('diag_171_txb1','C9H15O3','TXB1','TXB1 saturated carboxyl chain adds H2 to native TXB2 fragment; published 371>171 and exact spectrum 1318.'),
        ('diag_197_txb1','C11H17O3','TXB1','TXB1 saturated carboxyl chain adds H2 to native TXB2 fragment; exact spectrum 1318 and two independent nominal spectra.'),
        ('diag_143_dinor_txb1','C7H11O3','23-Dinor-TXB1','TXB1 fragment minus C2H4 for chain shortening; published MRM 343>143 and original nominal spectrum 113. Exact assignment is structure-derived, not a same-compound HR observation.')]:
        fixed(440,key,fm,[member],basis,urls_txb)
    iso_url=['https://pmc.ncbi.nlm.nih.gov/articles/PMC5517622/',
        'https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03110347',
        'https://arpi.unipi.it/retrieve/51631827-cdca-47fd-961b-921291e906c8/2022%20Oxylipin%20Free%20Rad%20Biol%20Med%20postprint.pdf']
    fixed(426,'diag_237_dihomo','C14H21O3',[],
        'Published 381>237 channel and repeated exact standard peaks 544,546,693; formula constrained by parent and exact mass, connectivity inferred.',iso_url)
    for key,fm,basis in [
        ('diag_241_20','C18H25','The existing carboxyl-side alpha-cleavage C19H25O2 (285.186004) loses CO2 to C18H25 (241.196174). Published 343>241 and original exact spectra 460,557,1812,1813.'),
        ('diag_187_20','C14H19','Published 20-HDoHE 343>187 transition and repeated original exact peaks in 460,557,1812,1813. Exact elemental assignment supported; detailed connectivity remains inferred.')]:
        fixed(378,key,fm,[],basis,[
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC3812029/',
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC3678246/',
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC6457987/'])
    for key,fm in [('diag_169_dpgf','C11H13D4O'),('diag_175_dpgf','C9H11D4O3'),('diag_185_dpgf','C11H13D4O2')]:
        fixed(492,key,fm,['PGF2alpha-d4','8-isoPGF2alpha-d4'],
            'Repeated original HR peaks in PGF2alpha-d4 and native F-series counterparts; D4 retained on the carboxyl-side chain. Formula/retention assignment, not isomer-specific cleavage.',
            ['https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa03010006','https://pmc.ncbi.nlm.nih.gov/articles/PMC3728984/'])
    p=next(p for p in rules[505].findall('.//productIon') if p.get('productKey')=='diag_175_depetre14')
    old=p.text; p.text='$FM{C13 H19}'
    changes.append(dict(rule_number=506,action='correct_product_formula',product_key=p.get('productKey'),
        old_expression=old,new_expression=p.text,old_mz=mz(formula('C11H19O'),-1),new_mz=mz(formula('C13H19'),-1),
        basis='Native 219.139053 minus CO2 gives 175.149224. C14 carboxyl fragment and C13 decarboxylated fragment exclude tail-labelled D16..20; native exact spectra 647 and 1163, independently mapped d11 structure and manufacturer label positions.',
        inference='Transfer of native cleavage to d11; available same-d11 spectra are insufficient for HR confirmation.',
        primary_urls=['https://cdn.caymanchem.com/cdn/insert/10006410.pdf','https://pmc.ncbi.nlm.nih.gov/articles/PMC3348553/']))

    # Adapt only pre-existing OxFA conditions with documented major products.
    for n,keys in [(378,['diag_241_20','diag_187_20']),
                  (440,['diag_195_txb','diag_167_dinor_txb2','diag_141_dinor_txb2','diag_171_txb1','diag_197_txb1','diag_143_dinor_txb1']),
                   (426,['M-H-C2H4O','diag_237_dihomo'])]:
        e=next(e for e in rules[n-1].findall('evidenceCondition') if e.get('ionFilter')=='-H')
        old=e.get('requiredAny'); e.set('requiredAny',','.join(re.split('[;,]',old)+keys))
        changes.append(dict(rule_number=n,action='adapt_existing_condition',adduct='-H',
            old_required_any=old,new_required_any=e.get('requiredAny'),new_ordinary_gate=False))

    # A documented ring loss must be usable as evidence, including when a
    # collision energy gives this ion without the old water-loss targets.
    # All these conditions existed before this patch; scoped product targets
    # keep mixed non-F members from inheriting another member's evidence.
    for n in sorted(allowed):
        additions=[r['product_key'] for r in changes if r['rule_number']==n and r['action']=='add_product'
            and (r['product_key'].startswith('M-H-C2H4O') or n==492)]
        if not additions:continue
        e=next(e for e in rules[n-1].findall('evidenceCondition') if e.get('ionFilter')=='-H')
        old=e.get('requiredAny');current=re.split('[;,]',old)
        additions=[k for k in additions if k not in current]
        if additions:
            e.set('requiredAny',','.join(current+additions))
            changes.append(dict(rule_number=n,action='adapt_existing_condition',adduct='-H',
                old_required_any=old,new_required_any=e.get('requiredAny'),new_ordinary_gate=False,
                basis='Pre-existing OxFA condition accepts documented, member-scoped ring-cleavage products.'))

    tree.write(str(STAGE),encoding='utf-8',xml_declaration=True)
    orig=E.parse(str(BASE)).getroot().findall('lipidIonCondition')
    new=E.parse(str(STAGE)).getroot().findall('lipidIonCondition')
    changed=[i+1 for i,(a,b) in enumerate(zip(orig,new)) if E.tostring(a)!=E.tostring(b)]
    assert len(orig)==len(new)==533
    assert changed==sorted({r['rule_number'] for r in changes})
    assert E.tostring(tree.getroot().find('substituentDefinition'))==E.tostring(E.parse(str(BASE)).getroot().find('substituentDefinition'))
    for n,(a,b) in enumerate(zip(orig,new),1):
        assert len(a.findall('evidenceCondition'))==len(b.findall('evidenceCondition'))
        if n not in allowed|{378,441}: assert [E.tostring(e) for e in a.findall('evidenceCondition')]==[E.tostring(e) for e in b.findall('evidenceCondition')]
    save('changes',changes)
    baseline=load_database_condition(str(BASE)); patched=load_database_condition(str(STAGE))
    raw={s['id']:s for s in read(RAW)}
    refs=read(ROOT/'LipidExplorer/docs/validation/library_full_recheck_20261002/review_361_533/validate_final/real_spectrum_rule_checks.json')
    known=[]
    for ref in refs:
        n=ref['rule_number']; s=raw[ref['spectrum_id']]; keys=ref['current_selected_name']
        c=materialize(baseline,n,'-H',keys)
        if abs(float(s['mz'])-c.precursor_mz)/c.precursor_mz*1e6<=10:
            known.append(dict(rule_number=n,spectrum_id=s['id'],member=keys,adduct='-H'))
    # Include usable HR spectra omitted by the earlier name mapper; original
    # source masses are preserved, regardless of identification success.
    for sid,n,member in [(1201,440,'23-Dinor-TXB2'),(1318,440,'TXB1'),(1275,492,'PGF2alpha-d4'),(1270,492,'8-isoPGF2alpha-d4')]:
        s=raw[sid]; c=materialize(baseline,n,'-H',{'R1':member})
        assert abs(float(s['mz'])-c.precursor_mz)/c.precursor_mz*1e6<=10
        if not any(r['spectrum_id']==sid and r['rule_number']==n for r in known):
            known.append(dict(rule_number=n,spectrum_id=sid,member={'R1':member},adduct='-H'))
    save('known_real_contexts',known)
    real=read(D/'real_dataset/experimental_dataset.json'); seen={s['id'] for s in real}
    for row in known:
        n=row['rule_number'];s=raw[row['spectrum_id']]
        record_id=f'REPAIR_LM_{s["id"]}_R{n}'
        if n==441 and any(x['id']==f'LT_REAL_{s["id"]}' for x in real):continue
        if record_id in seen:continue
        seen.add(record_id)
        c=materialize(baseline,n,'-H',row['member']); r=baseline.lipid_ion_conditions[n-1]
        real.append(dict(id=record_id,source='Original LIPID MAPS HR standard regression',
            reference_name=s['lm_name'],reference_url='https://www.lipidmaps.org/databases/standardspectraDB/components/'+s['lm_id'].lower(),
            audit_rule_number=n,expected_member=row['member'],expected_formula=c.formula,expected_adduct='-H',
            expected_classes=[r.class_key],expected_subclasses=[r.subclass_key],lm_spectrum_id=s['id'],
            synthetic=False,independent_holdout=False,original_peaks_sha256=hashlib.sha256(json.dumps(s['spectra'],sort_keys=True).encode()).hexdigest(),
            payload=dict(precursor_mz=float(s['mz']),polarity='negative',product_tol_ppm=8.,precursor_tol_ppm=8.,
                product_threshold=0.,top_n=10,ms2=s['spectra'])))
    assert len({s['id'] for s in real})==len(real)
    datasets('real_dataset',real)

    synthetic=read(D/'targeted_dataset/experimental_dataset.json')+read(D/'isotope_dataset/experimental_dataset.json')
    controls=[]; independent_new=[]
    def record(n,ak,keys,label,ions,expect_keys=None):
        c=materialize(patched,n,ak,keys);r=patched.lipid_ion_conditions[n-1]
        peaks=unique_peaks([(c.precursor_mz,20.)]+ions)
        synthetic.append(dict(id=label,source='Independent component/formula repair control',reference_name=label,
            reference_url='',audit_rule_number=n,expected_member=keys,expected_formula=c.formula,expected_adduct=ak,
            expected_classes=[r.class_key],expected_subclasses=[r.subclass_key],synthetic=True,
            chemical_formation_proven=False,abundance_is_arbitrary=True,expected_fragment_keys=expect_keys,
            payload=dict(precursor_mz=c.precursor_mz,polarity='negative' if ak=='-H' else 'positive',
                product_tol_ppm=8.,precursor_tol_ppm=8.,product_threshold=0.,top_n=10,ms2=peaks)))
    # Every new target in every member scope: independent formula/neutral-loss
    # reconstruction, +/-3 ppm, outside8ppm, and wrong-member applicability.
    for ci,row in enumerate(changes):
        if row['action']!='add_product':continue
        n=row['rule_number']; ak=row['adduct']; prep=_get_rule_prep(patched,patched.lipid_ion_conditions[n-1])
        legal=[o for i,o in enumerate(prep.options['R1']) if _selection_composition_allowed(
            patched.lipid_ion_conditions[n-1],prep,{'R1':i})]
        assert legal
        members=row['members'] or ([o.sub_key for o in legal if o.sub_key=='18:1'] if n==101 else [legal[0].sub_key])
        for member in members:
            keys={'R1':member}; c=materialize(patched,n,ak,keys)
            if row.get('formula'):
                fm=row['formula'];mass=mz(fm,-1 if ak=='-H' else 1)
            else:
                waters=row['product_key'].count('H2O')
                if row['product_key'].endswith('-2H2O'): waters=2
                fm=combine((formula(c.formula),1),('H',-1),('C2H4O',-1),('H2O',-waters));mass=mz(fm,-1)
            for offset in [0.,3.,-3.,12.]:
                ss,tt,accepted=score_case(patched,n,ak,c,unique_peaks([(c.precursor_mz,20.),(mass*(1+offset*1e-6),1000.)]))
                matched=row['product_key'] in {m.product_key for m in ss.matched}
                expected=abs(offset)<=8.
                controls.append(dict(rule_number=n,member=member,product_key=row['product_key'],variant='ppm_window',
                    ppm=offset,expected=expected,actual=matched,passed=expected==matched,independent_formula=fm))
            _,tt,_=score_case(patched,n,ak,c,[])
            target=next(t for t in tt if t['product_key']==row['product_key'])
            assert abs(target['theoretical_mz']-mass)/mass*1e6<.001
            independent_new.append(dict(rule_number=n,member=member,product_key=row['product_key'],formula=fm,
                independent_mz=mass,engine_mz=target['theoretical_mz'],passed=True))
            record(n,ak,keys,f'REPAIR_PRODUCT_{ci}_{member}',[(mass,1000.)],[row['product_key']])
        if row['members']:
            for option in prep.options['R1']:
                if option.sub_key in row['members']:continue
                c=materialize(patched,n,ak,{'R1':option.sub_key});_,tt,_=score_case(patched,n,ak,c,[])
                absent=row['product_key'] not in {t['product_key'] for t in tt}
                controls.append(dict(rule_number=n,member=option.sub_key,product_key=row['product_key'],
                    variant='outside_member_scope',expected=True,actual=absent,passed=absent))
    # Distinguish the two 44 Da losses in both directions, including D4.
    for n,member in [(426,'17-F2t-dihomo-IsoP'),(440,'23-Dinor-TXB2'),(492,'PGF2alpha-d4')]:
        c=materialize(patched,n,'-H',{'R1':member})
        for name,loss,key in [('ACETALDEHYDE','C2H4O','M-H-C2H4O'),('CARBON_DIOXIDE','CO2','M-H-CO2')]:
            fm=combine((formula(c.formula),1),('H',-1),(loss,-1));mass=mz(fm,-1)
            record(n,'-H',{'R1':member},f'LOSS44_{n}_{name}',[(mass,1000.)],[key])
            ss,_,_=score_case(patched,n,'-H',c,unique_peaks([(mass,1000.)]))
            keys={m.product_key for m in ss.matched};other='M-H-CO2' if key=='M-H-C2H4O' else 'M-H-C2H4O'
            controls.append(dict(rule_number=n,member=member,variant='distinct44Da_loss',
                product_key=key,expected=True,actual=(key in keys and other not in keys),passed=(key in keys and other not in keys)))
    # PGD1 shares precursor formula with PGF2: new F-series products may not
    # generate targets for PGD1-d4 despite exact precursor mass agreement.
    record(492,'-H',{'R1':'PGD1-d4'},'PGD1D4_WRONG_F_FRAGMENTS',
        [(mz(formula(f),-1),1000.) for f in ['C11H13D4O','C9H11D4O3','C11H13D4O2']],[])
    save('independent_new_products',independent_new);save('repair_controls',controls)
    assert all(r['passed'] for r in controls)
    assert len({s['id'] for s in synthetic})==len(synthetic)
    datasets('targeted_dataset',synthetic)
    # Freeze the original all533 controls. Their theoretical ions came from the
    # old library and are explicitly self-consistency tests.
    datasets('whole_dataset',read(D/'dataset/experimental_dataset.json'))
    runtime={p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}
    assert runtime==read(A/'closing_provenance.json')['runtime_sha256']
    save('preparation',dict(baseline_sha256=sha(BASE),staged_sha256=sha(STAGE),changed_rules=changed,
        added_products=sum(r['action']=='add_product' for r in changes),changed_formulas=1,
        rule_count=533,product_count=sum(len(r.findall('.//productIon')) for r in new),new_ordinary_gates=0,
        runtime_sha256=runtime,real_records=len(real),distinct_real_peak_tables=len({hashlib.sha256(json.dumps(s['payload']['ms2'],sort_keys=True).encode()).hexdigest() for s in real}),
        targeted_records=len(synthetic),whole_records=694,independent_new_target_checks=len(independent_new),
        deterministic_controls=len(controls),control_failures=0,original_public_cache_sha256=sha(RAW)))
    print(json.dumps(read(OUT/'preparation.json'),ensure_ascii=False,indent=2))

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--prepare',action='store_true')
    p.add_argument('--verify',action='store_true')
    p.add_argument('--report',action='store_true')
    p.add_argument('--deploy',action='store_true')
    args=p.parse_args()
    if args.prepare:prepare()
    if args.verify:verify()
    if args.report:report()
    if args.deploy:deploy()

def verify():
    db=load_database_condition(str(STAGE));baseline=load_database_condition(str(BASE))
    changes=read(OUT/'changes.json');numbers=sorted({r['rule_number'] for r in changes})
    gates=[];contexts=[]
    for n in numbers:
        prep=_get_rule_prep(db,db.lipid_ion_conditions[n-1])
        options=prep.options['R1']
        # LPE has a variable chain set. Three examples cover a short chain,
        # monounsaturated standard and polyunsaturated chain; all new lipid
        # mediator rules use every named member, including excluded members.
        if n==101:options=[o for i,o in enumerate(options) if _selection_composition_allowed(
            db.lipid_ion_conditions[n-1],prep,{'R1':i}) and o.sub_key in ['16:0','18:1','20:4']]
        for o in options:
            for ak in ['-H','+H']:
                if ak not in db.adduct_ions:continue
                c=materialize(db,n,ak,{'R1':o.sub_key});_,tt,_=score_case(db,n,ak,c,[])
                peaks=unique_peaks((t['theoretical_mz'],100.) for t in tt)
                ss,_,passed=score_case(db,n,ak,c,peaks)
                r=db.lipid_ion_conditions[n-1]
                cond=[e for e in r.evidence_conditions if not e.ion_filter or ak in re.split('[;,]',e.ion_filter)]
                required={k for e in cond for k in e.required_any+e.required_all}
                required_mass=[t['theoretical_mz'] for t in tt if t['product_key'] in required]
                near=lambda m:any(abs(m-x)/x*1e6<=8 for x in required_mass)
                contexts.append(dict(rule_number=n,member=o.sub_key,adduct=ak,gate_passed=passed,
                    computable_keys=sorted({t['product_key'] for t in tt}),matched_keys=sorted({m.product_key for m in ss.matched})))
                if required:
                    for name,pp,threshold in [('remove_required',[p for p in peaks if not near(p['mz'])],0.),
                        ('required_below_threshold',[dict(mz=p['mz'],intensity=25. if near(p['mz']) else 100.) for p in peaks],50.)]:
                        _,_,accept=score_case(db,n,ak,c,pp,threshold)
                        gates.append(dict(rule_number=n,member=o.sub_key,adduct=ak,variant=name,
                            expected_gate=False,actual_gate=accept,passed=not accept))
                # Precursor alone must not be structural fragment support.
                ss,_,_=score_case(db,n,ak,c,[dict(mz=c.precursor_mz,intensity=100.)])
                scope=ms2_evidence_scope(ss.matched,c.precursor_mz,8.)
                gates.append(dict(rule_number=n,member=o.sub_key,adduct=ak,variant='precursor_only',
                    expected_scope='not fragment_supported',actual_scope=scope,passed=scope!='fragment_supported'))
    save('changed_member_contexts',contexts);save('changed_condition_controls',gates)
    assert all(r['passed'] for r in gates)
    # Original measured coverage via the actual project scorer, independent
    # of display ranking and of which isomer the top10 diversity cap retains.
    rows=[]
    samples=read(OUT/'real_dataset/experimental_dataset.json')
    for s in samples:
        n=s['audit_rule_number'];ak=s['expected_adduct'];keys=s['expected_member'];peaks=s['payload']['ms2']
        base=max(p['intensity'] for p in peaks)
        kept=[p for p in peaks if p['mz']>=80 and p['intensity']>=base*.01 and abs(p['mz']-s['payload']['precursor_mz'])>.02]
        values={}
        for label,d in [('before',baseline),('after',db)]:
            c=materialize(d,n,ak,keys);ss,tt,gate=score_case(d,n,ak,c,peaks)
            assigned=[p for p in kept if any(abs(t['theoretical_mz']-p['mz'])/p['mz']*1e6<=8 for t in tt)]
            total=sum(p['intensity'] for p in kept)
            values[label]=dict(gate_passed=gate,matched_keys=sorted({m.product_key for m in ss.matched}),
                matched_peak_count=len(assigned),eligible_peak_count=len(kept),
                intensity_coverage=sum(p['intensity'] for p in assigned)/total if total else None)
        rows.append(dict(id=s['id'],rule_number=n,member=keys,adduct=ak,**values,
            original_peaks=True,new_experiment=False,independent_holdout=False))
    save('paired_known_real_checks',rows)
    # Metadata/peak conflict in 610: retain original record as a hard case;
    # do not copy 10-HDoHE's 153 ion into the 20-HDoHE rule to force a match.
    raw={s['id']:s for s in read(RAW)};source_note=[]
    for sid in [460,557,610,1812,1813]:
        s=raw[sid];base=max(p['intensity'] for p in s['spectra']);observed={}
        for name,atom in [('20_carboxyl_285','C19H25O2'),('20_decarboxyl_241','C18H25'),('published_20_187','C14H19'),('10_common_153','C9H13O2')]:
            target=mz(formula(atom),-1)
            observed[name]=[dict(**p,relative_intensity=p['intensity']/base) for p in s['spectra'] if abs(p['mz']-target)/target*1e6<=8]
        source_note.append(dict(spectrum_id=sid,source_name=s['lm_name'],observed=observed,
            judgement='610 has a different fragment pattern; source identity/mixture requires checking, not proven misannotation.' if sid==610 else 'Independent labelled-name 20-HDoHE reference spectrum.'))
    save('source_610_review',source_note)
    save('verification',dict(staged_sha256=sha(STAGE),named_member_contexts=len(contexts),
        condition_controls=len(gates),condition_control_failures=sum(not r['passed'] for r in gates),
        unreachable_contexts=[r for r in contexts if not r['gate_passed']],known_real_records=len(rows),
        raw_identity_retained=True))
    print(json.dumps(read(OUT/'verification.json'),ensure_ascii=False,indent=2))

def analyse(dataset_name, output_name, library_hash):
    path=OUT/dataset_name/'experimental_dataset.json';samples=read(path)
    b=read(OUT/output_name/'benchmark_summary.json')
    assert b['library_sha256']==library_hash and b['dataset_sha256']==sha(path)
    assert b['groups']['all']['errors']==0
    assert b['parameters']['class_constraint'] is None and not b['parameters']['known_adduct_supplied']
    rows=[]
    for s in samples:
        result=read(OUT/output_name/'predictions'/(s['id']+'.json'))
        assert result['library_sha256']==library_hash and result['dataset_sha256']==sha(path)
        candidates=result.get('prediction',{}).get('results',[]);n=s['audit_rule_number'];ak=s['expected_adduct']
        exact=[r for r in candidates if r.get('details',{}).get('rule_local_index')==n-1 and r['adduct']==ak]
        if s.get('expected_formula'):exact=[r for r in exact if formula(r['formula'])==formula(s['expected_formula'])]
        r=exact[0] if exact else None
        rows.append(dict(id=s['id'],rule_number=n,source=s['source'],adduct=ak,member=s['expected_member'],
            synthetic=s.get('synthetic',False),rule_returned=bool(exact),rule_rank=r['rank'] if r else None,
            evidence_scope=r.get('details',{}).get('evidence_scope') if r else None,
            score=r['final_score'] if r else None,
            matched_keys=sorted({m['product_key'] for m in r.get('details',{}).get('matched',[])}) if r else [],
            top_identity=candidates[0]['class_keyID'] if candidates else None,
            top_rule_number=candidates[0]['details']['rule_local_index']+1 if candidates else None,
            any_same_class_member_returned=any(v['class_key'] in s['expected_classes'] and
                any(m in v['class_keyID'] for m in s['expected_member'].values()) for v in candidates)))
    save(output_name+'_analysis',rows)
    return rows,b

def report():
    prep=read(OUT/'preparation.json');v=read(OUT/'verification.json');digest=sha(STAGE)
    assert prep['staged_sha256']==v['staged_sha256']==digest
    whole,wb=analyse('whole_dataset','whole_release',digest)
    real_before,rb=analyse('real_dataset','real_before',sha(BASE))
    real_after,ra=analyse('real_dataset','real_release',digest)
    targets_before,tb=analyse('targeted_dataset','targeted_baseline',sha(BASE))
    targets_after,ta=analyse('targeted_dataset','targeted_release',digest)
    ideal=[r for r in whole if r['source']=='Synthetic rule self-consistency']
    assert len(ideal)==533 and {r['rule_number'] for r in ideal}==set(range(1,534))
    assert all(r['rule_returned'] for r in ideal)
    for label,b in [('whole',wb),('real_before',rb),('real_release',ra),('targeted_before',tb),('targeted_release',ta)]:
        assert b['runtime_sha256']==prep['runtime_sha256']
    for stem,before,after in [('real',real_before,real_after),('targeted',targets_before,targets_after)]:
        bm={r['id']:r for r in before}
        save('paired_'+stem+'_pipeline',[dict(id=r['id'],before=bm[r['id']],after=r) for r in after])
    scope_inputs={s['id']:s for s in read(OUT/'targeted_dataset/experimental_dataset.json') if s['source']=='Synthetic wrong-member control'}
    scope_failures=[r for r in targets_after if r['id'] in scope_inputs and
        r['rule_returned']!=scope_inputs[r['id']]['expected_existing_gate_pass']]
    assert not scope_failures
    inv=read(OUT/'independent_release/validation_summary.json')
    assert inv['focused_failures']==inv['rdkit_structure_failures']==inv['negative_element_targets']==inv['unsupported_elemental_targets']==0
    numeric=read(OUT/'numeric_release/summary.json');assert numeric['sha256']==digest
    baseline_issues=read(A/'numeric_audit/issues.json');current_issues=read(OUT/'numeric_release/issues.json')
    hard={'undefined_substituent_group','duplicate_product_key','missing_parent','incomplete_expression','undefined_fragment_site','nonfinite_or_nonpositive_mz','candidate_failure','evaluation_failure'}
    assert not any(r['kind'] in hard for r in current_issues)
    known=read(OUT/'paired_known_real_checks.json')
    coverage_regressions=[r for r in known if r['before']['intensity_coverage'] is not None and
        r['after']['intensity_coverage']+1e-10<r['before']['intensity_coverage']]
    save('measured_coverage_regressions',coverage_regressions)
    assert not coverage_regressions
    misses=[r for r in real_after if not r['rule_returned']]
    for r in misses:
        if r['rule_number'] in [475,478]:
            r['explanation']='Same named member returned through specialist rule473 or475; duplicate generic path or narrower generic fragmentation remains.'
        elif r['rule_number']==378:
            r['explanation']='Original source610 has an atypical pattern with strong10-HDoHE153; source identity/mixture is unresolved. Do not forcefit20-HDoHE.'
        else:r['explanation']='Exact rule absent from displayed top10; not established as a chemistry error.'
    save('remaining_exact_rule_misses',misses)
    lt_before=[r for r in real_before if r['rule_number']==441];lt_after=[r for r in real_after if r['rule_number']==441]
    conditions=read(OUT/'changed_condition_controls.json');controls=read(OUT/'repair_controls.json')
    changed_known=[r for r in known if r['rule_number'] in prep['changed_rules']]
    improved=[r for r in changed_known if r['before']['intensity_coverage'] is not None and r['after']['intensity_coverage']>r['before']['intensity_coverage']+1e-10]
    summary=dict(**prep,engineering_regression_passed=True,whole_runtime_errors=0,
        ideal_rule_adduct_retrieval=sum(r['rule_returned'] for r in ideal),ideal_rules=533,
        real_class_top10_before=rb['groups']['all']['class_top10'],real_class_top10_after=ra['groups']['all']['class_top10'],
        real_exact_rule_adduct_before=sum(r['rule_returned'] for r in real_before),
        real_exact_rule_adduct_after=sum(r['rule_returned'] for r in real_after),
        real_class_top1_before=rb['groups']['all']['class_top1'],real_class_top1_after=ra['groups']['all']['class_top1'],
        leukotriene_records=len(lt_after),leukotriene_rule_adduct_before=sum(r['rule_returned'] for r in lt_before),
        leukotriene_rule_adduct_after=sum(r['rule_returned'] for r in lt_after),
        changed_real_coverage_improved=len(improved),changed_real_context_records=len(changed_known),
        real_coverage_regressions=0,wrong_member_full_project_controls=len(scope_inputs),wrong_member_failures=0,
        condition_controls=len(conditions),condition_control_failures=0,
        independent_validation=inv,numeric_summary=numeric,remaining_exact_rule_misses=len(misses),
        production_deployed=(sha(LIB)==digest),scientific_all533_completion_proven=False,
        limitations=['Ideal rule-generated spectra verify implementation, not physical fragmentation.',
            'Original public spectra are reused development references, not a held-out FDR study.',
            'Same-formula isomers can share fragments; class/rule retrieval does not establish stereochemistry.',
            'Rule506d11 secondary fragment transfer and dinorTXB1 exact assignment include explicit structural inference.',
            'Some adduct paths remain precursor-only; absence of experimental data prevents a full533-rule scientific acceptance claim.'])
    save('summary',summary)
    # Thin current ledger for every rule, linking inherited scientific concerns
    # to the full previous audit rather than hiding unchanged coverage limits.
    rules=E.parse(str(STAGE)).getroot().findall('lipidIonCondition');findings=read(A/'findings.json')
    rows=[]
    for n,r in enumerate(rules,1):
        ideal_row=next(x for x in ideal if x['rule_number']==n)
        rows.append(dict(rule_number=n,class_key=r.get('classKey'),subclass_key=r.get('subclassKey'),
            changed=n in prep['changed_rules'],product_count=len(r.findall('.//productIon')),
            ideal_actual_project_rule_returned=ideal_row['rule_returned'],
            real_test_records=sum(x['rule_number']==n for x in real_after),
            real_exact_rule_returned=sum(x['rule_number']==n and x['rule_returned'] for x in real_after),
            changes=[x for x in read(OUT/'changes.json') if x['rule_number']==n],
            inherited_review_findings=[dict(id=f['id'],kind=f['kind'],title=f['title']) for f in findings if n in f['rules']],
            scientific_completion_proven=False))
    save('all_533_release_ledger',rows)
    esc=lambda x:html.escape(str(x))
    tbody=''.join('<tr><td>'+str(r['rule_number'])+'</td><td>'+esc(r['class_key'])+'</td><td>'+esc(r['subclass_key'])+'</td><td>'+('修复' if r['changed'] else '保留')+'</td><td>'+str(r['product_count'])+'</td><td>通过</td><td>'+str(r['real_exact_rule_returned'])+'/'+str(r['real_test_records'])+'</td></tr>' for r in rows)
    change_html=''.join('<details><summary>规则 '+str(n)+' · '+esc(rules[n-1].get('subclassKey'))+'</summary><pre>'+esc(json.dumps([r for r in read(OUT/'changes.json') if r['rule_number']==n],ensure_ascii=False,indent=2))+'</pre></details>' for n in prep['changed_rules'])
    document='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>脂质规则库修复与验证 2026-10-03</title>
<style>body{font:16px system-ui;max-width:1200px;margin:32px auto;padding:0 20px;color:#173042;line-height:1.6}table{border-collapse:collapse;width:100%}th,td{padding:7px;border-bottom:1px solid #ddd;text-align:left}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f1f5f8;padding:14px;font-size:12px}details{margin:10px 0}input{padding:10px;width:90%;margin-bottom:18px}.note{background:#fff4d8;padding:14px}a{color:#146d99}</style>
<h1>脂质规则库修复与验证</h1><p>2026-10-03 · 正式库共533条。''' + ('已写入正式库。' if summary['production_deployed'] else '待最后写入正式库。')+'''</p>
<div class="note">本轮工程回归通过。不能据此保证全部533条规则的物理碎裂通道已被实验验证；理论谱、类别匹配、规则匹配和异构体鉴定分别评价。</div>
<h2>本轮修复</h2><p>修复'''+str(len(prep['changed_rules']))+'条，增加'+str(prep['added_products'])+'个碎片，纠正1个分子式。普通脂质新增门控为0。只同步已有OxFA条件；排序与项目运行代码未修改。</p><p>正式文件：<a href="../../../../../libraryadd.xml">libraryadd.xml</a>；<a href="libraryadd.before.xml">修复前备份</a>；<a href="changes.json">完整修改依据</a>；<a href="summary.json">汇总JSON</a>。</p><h2>测试结果</h2><ul><li>实际LipidExplorer：533/533理想规则谱返回对应规则和加合离子。</li><li>真实谱'+str(prep['real_records'])+'条测试记录，'+str(prep['distinct_real_peak_tables'])+'组不同峰表；类别Top10 '+str(summary['real_class_top10_before'])+' → '+str(summary['real_class_top10_after'])+'，指定规则/加合 '+str(summary['real_exact_rule_adduct_before'])+' → '+str(summary['real_exact_rule_adduct_after'])+'。原始峰表保留，是开发回归集，非新留出集。</li><li>白三烯对应规则/加合 '+str(summary['leukotriene_rule_adduct_before'])+'/'+str(summary['leukotriene_records'])+' → '+str(summary['leukotriene_rule_adduct_after'])+'/'+str(summary['leukotriene_records'])+'；不代表立体异构体已分开。</li><li>独立质量、范围等检查'+str(len(controls))+'项；已有条件移峰/阈值/前体对照'+str(len(conditions))+'项，全部通过。24项白三烯错误成员对照通过完整项目。</li><li>代表性碎片目标'+str(numeric['numeric_targets'])+'项通过独立元素计算，负原子数为0。当前'+str(summary['remaining_exact_rule_misses'])+'条记录仍未返回指定规则，详见<a href="remaining_exact_rule_misses.json">逐条解释</a>。</li></ul><h2>剩余限制</h2><p>来源610的20-HDoHE标注与峰型尚需核实；506的d11次级碎片包含从未标记物和标签位置推导的部分。少数加合路径仅有前体信息，部分成员类别键沿用旧命名。不能承诺无遗漏、无假阳性或全533条科学验收通过。</p><h2>逐条修改依据</h2>'+change_html+'<h2>全部533条台账</h2><input id="q" placeholder="搜索规则编号、类别或亚类"><table><thead><tr><th>编号</th><th>类别</th><th>亚类</th><th>本轮</th><th>碎片数</th><th>理想谱</th><th>真实指定规则</th></tr></thead><tbody id="rows">'+tbody+'''</tbody></table><script>document.getElementById('q').oninput=function(){const q=this.value.toLowerCase();for(const r of document.querySelectorAll('#rows tr'))r.hidden=!r.textContent.toLowerCase().includes(q);};</script></html>'''
    (OUT/'report.html').write_text(document,encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ['staged_sha256','changed_rules','added_products','real_records','distinct_real_peak_tables','real_class_top10_before','real_class_top10_after','real_exact_rule_adduct_before','real_exact_rule_adduct_after','condition_controls','production_deployed']},ensure_ascii=False,indent=2))

def deploy():
    summary=read(OUT/'summary.json');digest=sha(STAGE)
    assert summary['engineering_regression_passed'] and summary['staged_sha256']==digest
    assert not summary['scientific_all533_completion_proven']
    assert {p.name:sha(p) for p in sorted((ROOT/'LipidExplorer').glob('*.py'))}==summary['runtime_sha256']
    assert sha(LIB) in {BASE_SHA,digest} and sha(BASE)==BASE_SHA
    load_database_condition(str(STAGE))
    if sha(LIB)!=digest:
        temp=ROOT/'.libraryadd.repair_20261003.tmp'
        assert not temp.exists()
        mode=LIB.stat().st_mode & 0o777
        with temp.open('xb') as f:
            f.write(STAGE.read_bytes());f.flush();os.fsync(f.fileno())
        os.chmod(temp,mode);os.replace(temp,LIB)
    assert sha(LIB)==digest
    save('deployment',dict(production_library=str(LIB),production_sha256=sha(LIB),backup=str(BASE),
        backup_sha256=sha(BASE),runtime_unchanged=True,new_ordinary_gates=0,
        engineering_regression_passed=True,scientific_all533_completion_proven=False))
    summary['production_deployed']=True
    save('summary',summary)
    page=OUT/'report.html'
    page.write_text(page.read_text(encoding='utf-8').replace('待最后写入正式库。','已写入正式库。'),encoding='utf-8')
    print(json.dumps(read(OUT/'deployment.json'),ensure_ascii=False,indent=2))

if __name__=='__main__':main()
