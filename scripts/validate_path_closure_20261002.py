#!/usr/bin/env python3
"""Independent chemical components, named ion formulas, and synthetic challenges.

Generated spectra are program tests, not evidence that an ion is observable.
"""
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path
from types import SimpleNamespace
from lxml import etree as E
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as R

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import _get_rule_prep,_candidate_from_selection
from LipidExplorer.ms2_match import score_rule_by_ms2,ms2_structural_resolution
from LipidExplorer.formula import Formula,parse_formula,ion_mz_from_neutral_mass
from audit_library_coverage import representative,Observer,tokens,write_csv
from repair_path_closure_20261002 import acid_from_acyl,glycoside_aglycone

F=ROOT/'LipidExplorer/docs/validation/library_path_closure_20261002'
PATHS=[(32,'+Na'),(72,'-H'),(217,'-H'),(298,'+Na'),(299,'+Na'),
       (300,'+Na'),(301,'-2H'),(307,'+Na'),(312,'+Na'),(332,'+H'),
       (336,'+Na'),(338,'+Na'),(528,'+Na'),(531,'+Na'),(532,'+H-H2O'),
       (533,'+Na'),(533,'+HCOO'),(533,'+CH3COO')]
EL=.000548579909065


def sum_formula(*items):
    atoms=Counter()
    for x,sgn in items:
        for el,v in parse_formula(x).atoms.items():atoms[el]+=sgn*v
    assert all(x>=0 for x in atoms.values())
    return Formula({k:v for k,v in atoms.items() if v})


def formula_string(f):
    return ' '.join(k+str(v) for k,v in sorted(f.atoms.items()) if v)


def chain(key,kind):
    n,u=map(int,re.search(r'(\d+):(\d+)',key).groups())
    if kind=='FA':return f'C{n} H{2*n-2*u} O{3 if key.startswith("h") else 2}'
    if kind=='alcohol':return f'C{n} H{2*n+2-2*u} O1'
    if kind=='LCB':return f'C{n} H{2*n+3-2*u} N1 O{3 if key.startswith("t") else 2}'
    if kind=='capnine':return f'C{n} H{2*n+3-2*u} N1 O4 S1'
    raise ValueError(kind)


def chemistry(n,keys):
    # Standalone molecular components and stoichiometric condensation,
    # independent of the XML base expression and product expressions.
    fa=lambda k:chain(keys[k],'FA')
    alc=lambda k:chain(keys[k],'alcohol')
    lcb=lambda k:chain(keys[k],'LCB')
    pieces=[]
    def add(x,sgn=1):pieces.append((x,sgn))
    if n==32:
        for x in [alc('R1'),fa('R2'),'C3 H8 O3','C6 H12 O6','H2 O4 S1']:add(x)
        add('H8 O4',-1)
    elif n==72:
        for x in [lcb('R2'),fa('R1'),'H3 O4 P1']:add(x)
        add('H4 O2',-1)
    elif n==217:
        for x in [alc('R1'),alc('R2'),'C8 H6 O4']:add(x)
        add('H4 O2',-1)
    elif n in [298,299]:
        add('C10 H21 N1 O5');add(fa('R1'));add('H2 O1',-1)
        if n==298:add(fa('R2'));add('H2 O1',-1)
    elif n==300:
        for x in ['C3 H8 O3','C9 H15 N3 O11 P2',fa('R1'),fa('R2')]:add(x)
        add('H6 O3',-1)
    elif n in [83,233,301]:
        add(lcb('R1'));add(fa('R2'))
        if n==83:
            add('C6 H12 O6');add('H3 O4 P1');add('H6 O3',-1)
        elif n==233:
            add('C12 H24 O12');add('H3 O4 P1');add('H8 O4',-1)
        else:
            add('C18 H36 O18');add('H6 O8 P2')
            add('H12 O6',-1) # one amide, four phosphate esters, one glycoside
    elif n==307:
        for x in [lcb('R2'),fa('R1'),'C12 H24 O12','C11 H19 N1 O10']:add(x)
        add('H8 O4',-1) # amide + three glycosidic bonds
    elif n==312:
        for x in [lcb('R2'),fa('R1'),fa('R3'),'C6 H12 O6','H2 O4 S1']:add(x)
        add('H8 O4',-1)
    elif n==332:
        for x in [lcb('R2'),fa('R1'),'C5 H14 N1 O4 P1','O1']:add(x)
        add('H4 O2',-1)
    elif n==338:
        for x in ['C28 H46 O1','C6 H12 O6',fa('R1')]:add(x)
        add('H4 O2',-1)
    elif n==528:
        add(chain(keys['R1'],'capnine'));add(fa('R2'));add('H2 O1',-1)
    else:
        add({336:'C27 H44 O1',531:'C27 H48 O1',532:'C28 H42 O1',533:'C24 H40 O3'}[n])
    return sum_formula(*pieces)


def candidate(db,n,ak,v=0):
    r=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,r)
    choice=representative(r,prep,v);ai=db.adduct_ions[ak]
    c=_candidate_from_selection(rule=r,prep=prep,selected=choice,adduct=ai,
        adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
    assert c is not None
    return r,ai,c


def targets(r,ai,c,peaks=(),ppm=8.):
    o=Observer()
    peaks=[SimpleNamespace(mz=m,intensity=i) for m,i in peaks]
    result=score_rule_by_ms2(r,peaks,ppm,0.,ai,variables=c.variables_formula,
        variables_smiles=c.variables_smiles,variables_mass=c.variables_mass,
        variables_sub_key=c.variables_sub_key,candidate_smiles=c.smiles,evidence_observer=o)
    return o.targets,result


def main():
    db=load_database_condition(str(F/'libraryadd.closure.xml'))
    olddb=load_database_condition(str(F/'libraryadd.before.xml'))
    newxml=E.parse(str(F/'libraryadd.closure.xml')).getroot()
    oldxml=E.parse(str(F/'libraryadd.before.xml')).getroot()
    checks=[];precursors=[];acyl_checks=[];datasets=[]
    def check(name,actual,expected,tol=0.):
        passed=abs(actual-expected)<=tol if isinstance(expected,(int,float)) and not isinstance(expected,bool) else actual==expected
        checks.append(dict(name=name,actual=actual,expected=expected,tolerance=tol,passed=passed))

    check('Rule count',len(newxml.findall('lipidIonCondition')),533)
    original_groups={g.get('sgKey'):g for g in oldxml.find('substituentDefinition')}
    new_groups={g.get('sgKey'):g for g in newxml.find('substituentDefinition')}
    def definition(g):
        return {s.get('subKey'):(s.findtext('leftStructure'),s.findtext('rightStructure')) for s in g}
    for key,g in original_groups.items():
        expected=definition(g)
        if key in ['dFA1','dFA_unsat']:
            for sub in ['d22:2','d23:2','d24:2']:
                l,r=expected[sub];expected[sub]=(l,l[::-1])
        if key=='m-FA':
            for sub in ['m20:2','m21:2','m22:2']:
                l,r=expected[sub];expected[sub]=(r[::-1],r)
        check('Preserved substituent group except explicit length/DB repairs '+key,definition(new_groups[key]),expected)
    for key,parts in [('IPC_LCB_dt',['dFA1','t-FA']),('IPC_FA_h',['FA2','h-FA'])]:
        expected={k:v for part in parts for k,v in definition(new_groups[part]).items()}
        check('Exact existing-entry union '+key,definition(new_groups[key]),expected)
    regular_group_cases=0
    for key in ['FA1','FA2','FA3','FA4','dFA1','dFA_sat','dFA_unsat','t-FA','m-FA',
                'h-FA','O-FA','P-FA','beta-h-FA','omega-h-FA','IPC_LCB_dt','IPC_FA_h']:
        for sub in new_groups[key]:
            match=re.fullmatch(r'(d|t|m|h|O-|P-)?(\d+):(\d+)',sub.get('subKey'))
            assert match is not None,(key,sub.get('subKey'))
            prefix,n,u=match[1] or '',int(match[2]),int(match[3])
            c=n-3 if prefix in ['d','t','m'] else n
            if prefix in ['d','t','m']:h=2*c+2-2*u;o=int(prefix=='t')
            elif prefix=='O-':h=2*n+2-2*u;o=0
            elif prefix=='P-':h=2*n-2*u;o=0
            else:h=2*n-2*u;o=2 if prefix=='h' else 1
            f=parse_formula(f'C{c} H{h} O{o}')
            for direction in ['leftStructure','rightStructure']:
                mol=Chem.MolFromSmiles(sub.findtext(direction))
                check(f'Group {key} {sub.get("subKey")} {direction} independent formula',
                    R.CalcExactMolWt(mol),f.exact_mass(),1e-6)
                regular_group_cases+=1
    for n,(a,b) in enumerate(zip(oldxml.findall('lipidIonCondition'),newxml.findall('lipidIonCondition')),1):
        for tag in ['adductIonCondition','substituentCondition','evidenceCondition']:
            aa=[E.tostring(e,with_tail=False,encoding='unicode') for e in a.findall(tag)]
            if tag=='substituentCondition' and n in [83,233,301]:
                from copy import deepcopy
                normalized=deepcopy(b.find(tag))
                oldst={s.get('siteKey'):s for s in a.find(tag).findall('substituentTarget')}
                for s in normalized.findall('substituentTarget'):
                    site=s.get('siteKey')
                    check(f'Rule {n} {s.get("siteKey")} explicit chain-option union',s.get('baseKey'),'IPC_LCB_dt' if s.get('siteKey')=='R1' else 'IPC_FA_h')
                    expected='l' if s.get('siteKey')=='R2' or n in [233,301] else 'r'
                    check(f'Rule {n} {s.get("siteKey")} attachment direction',s.get('direction'),expected)
                    s.attrib.clear();s.attrib.update(oldst[site].attrib)
                bb=[E.tostring(normalized,with_tail=False,encoding='unicode')]
                aa=[re.sub(r' xmlns:xsi="[^"]+"','',s) for s in aa]
                bb=[re.sub(r' xmlns:xsi="[^"]+"','',s) for s in bb]
            else:bb=[E.tostring(e,with_tail=False,encoding='unicode') for e in b.findall(tag)]
            check(f'Rule {n} unchanged {tag}',aa,bb)
        check(f'Rule {n} metadata unchanged',dict(a.attrib),dict(b.attrib))

    # Official aglycone connectivity comparison also tests same-formula errors.
    parents={'Ch':(207,'Cholesterol'),'Zy':(208,'Zymosterol'),'St':(209,'Stigmasterol'),
        'Si':(210,'Sitosterol'),'Cm':(215,'Campesterol'),'Br':(271,None)}
    for n,a in enumerate(newxml.findall('lipidIonCondition'),1):
        cls=a.get('classKey','')
        if cls.startswith(('ASG(','SG(')):
            tag=cls.split('(')[1].rstrip(')');_,name=parents[tag]
            p=F/'references'/('parent_'+name+'.json' if name else 'brassicasterol_pubchem.json')
            pc=json.loads(p.read_text())['PropertyTable']['Properties'][0]
            ag=glycoside_aglycone(Chem.MolFromSmiles(a.findtext('baseStructure').replace('${R1}','CCCCCCCCCCCCCCCC(=O)')))
            expected=Chem.MolToSmiles(Chem.MolFromSmiles(pc['ConnectivitySMILES']),isomericSmiles=False)
            check(f'Rule {n} glycoside aglycone matches official {tag}',Chem.MolToSmiles(ag,isomericSmiles=False),expected)

    changes=json.loads((F/'changes.json').read_text())
    for row in [x for x in changes if 'independent_acylium_mass' in x]:
        n=row['rule_number'];a=newxml.findall('lipidIonCondition')[n-1]
        p=next(x for x in a.find('productIonCondition') if x.get('productKey')==row['product_key'])
        ak=sorted(tokens(p.get('ionFilter')) & tokens(a.findtext('adductIonCondition')))[0]
        site=re.search(r'\$\{(R\d+)\}',p.text).group(1)
        for v in [0,1]:
            r,ai,c=candidate(db,n,ak,v)
            acid=acid_from_acyl(c.variables_smiles[site])
            expected=R.CalcExactMolWt(acid)+parse_formula('H1').exact_mass()-parse_formula('H2 O1').exact_mass()-EL
            ts,_=targets(r,ai,c)
            actual=next(t['theoretical_mz'] for t in ts if t['product_key']==row['product_key'])
            check(f'Rule {n} {row["product_key"]} independent acid-to-acylium variant {v}',actual,expected,1e-6)
            # A real fragment at the expected mass must hit the corrected
            # definition; the old, one-H-heavy mass must no longer hit it.
            for label,mz,want in [('correct',expected,True),('old_1H_heavy',expected+parse_formula('H1').exact_mass(),False)]:
                _,score=targets(r,ai,c,[(mz,100.)])
                hits=score.matched if hasattr(score,'matched') else score.matched_ions
                keys={h.product_key for h in hits}
                check(f'Rule {n} {row["product_key"]} {label} variant {v}',row['product_key'] in keys,want)
            acyl_checks.append(dict(rule=n,product=row['product_key'],chain=c.variables_sub_key[site],
                adduct=ak,variant=v,independent_mz=expected,actual_mz=actual))

    # Independent known components for head products and published qualitative
    # NL103, not a projection of all XML target masses into a synthetic file.
    inositol_p=sum_formula(('C6 H12 O6',1),('H3 O4 P1',1),('H2 O1',-1))
    mip=sum_formula((formula_string(inositol_p),1),('C6 H12 O6',1),('H2 O1',-1))
    mip2=sum_formula((formula_string(mip),1),(formula_string(inositol_p),1),('H2 O1',-1))
    for n,ak in PATHS:
        for v in [0,1]:
            r,ai,c=candidate(db,n,ak,v)
            independent=chemistry(n,c.variables_sub_key)
            theo=ion_mz_from_neutral_mass(independent.exact_mass()+parse_formula(ai.formula).exact_mass(),ai.charge)
            oldr,oldai,oldc=candidate(olddb,n,ak,v)
            check(f'Rule {n} {ak} independent precursor variant {v}',c.precursor_mz,theo,1e-6)
            precursors.append(dict(rule_number=n,class_key=r.class_key,adduct=ak,variant=v,
                chains=c.variables_sub_key,independent_formula=formula_string(independent),
                independent_precursor_mz=theo,before_mz=oldc.precursor_mz,after_mz=c.precursor_mz,
                before_error_da=oldc.precursor_mz-theo))
            if v:continue
            ions=[]
            def fm(f,z):return ion_mz_from_neutral_mass(parse_formula(f).exact_mass(),z)
            if n==72:ions=[fm('O3 P1',-1),fm('H2 O4 P1',-1)]
            if n==217:ions=[fm('C8 H5 O4',-1)]
            if n==298:ions=[theo-parse_formula('C4 H9 N1 O2').exact_mass()]
            if n==300:ions=[fm('C9 H14 N3 O8 P1 Na1',1)]
            if n==301:
                ions=[fm(formula_string(sum_formula((formula_string(inositol_p),1),('H1',-1))),-1),
                    fm(formula_string(sum_formula((formula_string(inositol_p),1),('H3 O1',-1))),-1),
                    fm(formula_string(sum_formula((formula_string(mip),1),('H1',-1))),-1),
                    fm(formula_string(sum_formula((formula_string(mip),1),('H3 O1',-1))),-1),
                    fm(formula_string(sum_formula((formula_string(mip2),1),('H2',-1))),-2),
                    fm(formula_string(sum_formula((formula_string(mip2),1),('H4 O1',-1))),-2)]
            if n==332:ions=[fm('C5 H15 N1 O4 P1',1),fm('C5 H14 N1 O1',1),fm('C5 H12 N1',1)]
            if n==533 and ak in ['+HCOO','+CH3COO']:ions=[fm('C24 H39 O3',-1)]
            ts,_=targets(r,ai,c)
            for i,mz in enumerate(ions):check(f'Rule {n} {ak} independent diagnostic {i} present',any(abs(t['theoretical_mz']-mz)<=1e-6 for t in ts),True)
            for challenge in ['clean','jitter_1ppm','shift_20ppm','precursor_only']:
                shift={'clean':0.,'jitter_1ppm':1e-6,'shift_20ppm':20e-6,'precursor_only':0.}[challenge]
                use=[] if challenge=='precursor_only' else ions
                peaks=[dict(mz=theo,intensity=10.)]+[dict(mz=m*(1+shift),intensity=100.-i) for i,m in enumerate(use)]
                sample=dict(id=f'SYN_{n}_{ak.replace("+","p").replace("-","m")}_{challenge}',
                    source='Synthetic chemistry-based program challenge',reference_name=r.class_key+' '+str(c.variables_sub_key),
                    expected_classes=[r.class_key],expected_subclasses=[r.subclass_key],expected_adduct=ak,
                    generated=True,experimental=False,reference_rule=n,challenge=challenge,
                    independent_precursor_formula=formula_string(independent),independent_diagnostic_mz=ions,
                    truth='Simulated masses and assigned arbitrary intensities. Tests formula/routing/tolerance/annotation only. Does not establish physical fragments or experimental class identification.',
                    payload=dict(precursor_mz=theo,polarity='negative' if ai.charge<0 else 'positive',ms2=peaks,
                        precursor_tol_ppm=8.,product_tol_ppm=8.,product_threshold=0.,top_n=10))
                datasets.append(sample)

    # Additional independent LCB identities and oxygenated composition checks.
    for n,site,key,ak,loss in [(233,'R1','SPH(R1)+H','+H',0),
            (233,'R1','SPH(R1)+H-H2O','+H',1),(233,'R1','SPH(R1)-H','-H',0),
            (301,'R1','SPH(R1)-H','-H',0),(307,'R2','SPH(R2)-H','-H',0),
            (301,'R1','SPH(R1)+H-H2O','+H',1)]:
        r,ai,c=candidate(db,n,ak)
        f=sum_formula((chain(c.variables_sub_key[site],'LCB'),1),('H1',1 if ak=='+H' else -1))
        if loss:f=sum_formula((formula_string(f),1),('H2 O1',-1))
        expected=ion_mz_from_neutral_mass(f.exact_mass(),ai.charge)
        ts,_=targets(r,ai,c)
        check(f'Rule {n} named LCB {key} independent mass',next(t['theoretical_mz'] for t in ts if t['product_key']==key),expected,1e-6)
    # The actual abundant yeast t18:0/h26:0 species must be representable;
    # published precursor masses are not used to build the candidate structure.
    yeast=[]
    for n,ak,observed in [(83,'-H',952.6897),(233,'-H',1114.7316),(301,'-2H',677.8781)]:
        r=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,r);ai=db.adduct_ions[ak]
        for lc,fa in [('d18:0','26:0'),('t18:0','26:0'),('d18:0','h26:0'),('t18:0','h26:0')]:
            choice={s:next(i for i,o in enumerate(prep.options[s]) if o.sub_key==k) for s,k in [('R1',lc),('R2',fa)]}
            c=_candidate_from_selection(rule=r,prep=prep,selected=choice,adduct=ai,adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
            check(f'Rule {n} yeast {lc}/{fa} candidate exists',c is not None,True)
            f=chemistry(n,{'R1':lc,'R2':fa})
            theo=ion_mz_from_neutral_mass(f.exact_mass()+parse_formula(ai.formula).exact_mass(),ai.charge)
            check(f'Rule {n} yeast {lc}/{fa} independent precursor',c.precursor_mz,theo,1e-6)
            ts,_=targets(r,ai,c)
            if n==233:
                cerp=sum_formula((chain(lc,'LCB'),1),(chain(fa,'FA'),1),('H3 O4 P1',1),('H4 O2',-1))
                for key,loss in [('CerP-H','H1'),('CerP-H2O-H','H3 O1')]:
                    ion=sum_formula((formula_string(cerp),1),(loss,-1))
                    expected=ion_mz_from_neutral_mass(ion.exact_mass(),-1)
                    check(f'Rule {n} {lc}/{fa} {key}',next(t['theoretical_mz'] for t in ts if t['product_key']==key),expected,1e-6)
                head=ion_mz_from_neutral_mass(parse_formula('C12 H22 O14 P1').exact_mass(),-1)
                check(f'Rule {n} deprotonated MIP head',next(t['theoretical_mz'] for t in ts if t['product_key']=='MIPC-head-H'),head,1e-6)
                for key,formula in [('MIP-H2O-H','C12 H20 O13 P1'),('IP-H','C6 H12 O9 P1'),
                                    ('IP-H2O-H','C6 H10 O8 P1'),('IP-2H2O-H','C6 H8 O7 P1')]:
                    expected=ion_mz_from_neutral_mass(parse_formula(formula).exact_mass(),-1)
                    check(f'Rule {n} head {key} {lc}/{fa}',next(t['theoretical_mz'] for t in ts if t['product_key']==key),expected,1e-6)
            if n==83:
                cerp=sum_formula((chain(lc,'LCB'),1),(chain(fa,'FA'),1),('H3 O4 P1',1),('H4 O2',-1),('H3 O1',-1))
                expected=ion_mz_from_neutral_mass(cerp.exact_mass(),-1)
                check(f'Rule {n} dehydrated CerP {lc}/{fa}',next(t['theoretical_mz'] for t in ts if t['product_key']=='M-H-Inositol-H2O'),expected,1e-6)
            if lc=='t18:0' and fa=='h26:0':
                ppm=(observed-theo)/theo*1e6
                check(f'Rule {n} published yeast precursor within 8ppm',abs(ppm)<=8,True)
                yeast.append(dict(rule_number=n,adduct=ak,chains={'R1':lc,'R2':fa},independent_formula=formula_string(f),theoretical_mz=theo,published_observed_mz=observed,ppm=ppm,source='Ejsing 2006 native yeast; precursor mass only, not a full MS2 spectrum'))
    write_csv(F/'yeast_component_checks.csv',yeast)
    # Known composition is supplied only for targeted mass/fragment checks,
    # never as a constraint to the separate blind all-rule benchmark.
    r=db.lipid_ion_conditions[232];prep=_get_rule_prep(db,r);ai=db.adduct_ions['-H']
    choice={s:next(i for i,o in enumerate(prep.options[s]) if o.sub_key==k) for s,k in [('R1','t18:0'),('R2','h26:0')]}
    c=_candidate_from_selection(rule=r,prep=prep,selected=choice,adduct=ai,adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
    observed_rows=[]
    for ref in json.loads((F/'published_mipc/experimental_dataset.json').read_text()):
        ts,score=targets(r,ai,c,[(p['mz'],p['intensity']) for p in ref['payload']['ms2']],ref['payload']['product_tol_ppm'])
        expected={'MIPC-head-H','MIP-H2O-H','CerP-H','CerP-H2O-H'}
        if 'A_QqTOF' in ref['id']:expected|={'IP-H','IP-H2O-H','IP-2H2O-H'}
        hits={h.product_key:h for h in score.matched}
        for key in sorted(expected):
            check(ref['id']+' known-composition observed MS2 '+key,key in hits,True)
            h=hits.get(key)
            observed_rows.append(dict(id=ref['id'],known_composition='MIPC t18:0/h26:0',product_key=key,
                observed_mz=h.observed_mz if h else None,theoretical_mz=h.theoretical_mz if h else None,
                ppm=h.ppm_error if h else None,matched=h is not None,
                targeted_check_not_blind_identification=True,
                precursor_ppm=(ref['payload']['precursor_mz']-c.precursor_mz)/c.precursor_mz*1e6,
                intensity_origin=ref['intensity_origin']))
    write_csv(F/'published_mipc_target_checks.csv',observed_rows)
    # Independent stoichiometry for every legal one-site option in the new
    # yeast groups, anchored by t18:0/h26:0. This is not a Cartesian-product
    # experimental coverage claim.
    yeast_option_cases=0
    for n,ak in [(83,'-H'),(233,'-H'),(301,'-2H')]:
        r=db.lipid_ion_conditions[n-1];prep=_get_rule_prep(db,r);ai=db.adduct_ions[ak]
        anchor={s:next(i for i,o in enumerate(prep.options[s]) if o.sub_key==k) for s,k in [('R1','t18:0'),('R2','h26:0')]}
        for site in prep.needed:
            for i,o in enumerate(prep.options[site]):
                choice=dict(anchor);choice[site]=i
                c=_candidate_from_selection(rule=r,prep=prep,selected=choice,adduct=ai,adduct_mass=parse_formula(ai.formula).exact_mass(),include_formula=True)
                if c is None:continue
                f=chemistry(n,c.variables_sub_key)
                check(f'Rule {n} independent union option {site} {o.sub_key}',c.neutral_mass,f.exact_mass(),1e-6)
                yeast_option_cases+=1
                if site=='R1':
                    query=Chem.MolFromSmarts('[N]-[C]([C]-[O])-[C]([O])-[C]([O])')
                    check(f'Rule {n} C4-OH placement {o.sub_key}',Chem.MolFromSmiles(c.smiles).HasSubstructMatch(query),o.sub_key.startswith('t'))
    for ox,parent in [(332,41),(333,82),(334,83)]:
        # Parent rules use opposite site numbering, so compare connected
        # structures of equal chain composition rather than variable keys.
        r,ai,c=candidate(db,ox,'+H')
        lcb=chain(c.variables_sub_key['R2'],'LCB');fa=chain(c.variables_sub_key['R1'],'FA')
        head={332:'C5 H14 N1 O4 P1',333:'C2 H8 N1 O4 P1',334:'C6 H13 O9 P1'}[ox]
        expected=sum_formula((lcb,1),(fa,1),(head,1),('H4 O2',-1),('O1',1))
        check(f'Rule {ox} +O adds no carbon',c.neutral_mass,expected.exact_mass(),1e-6)

    (F/'semantic_checks.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2))
    write_csv(F/'semantic_checks.csv',checks);write_csv(F/'independent_precursors.csv',precursors)
    write_csv(F/'acylium_checks.csv',acyl_checks)
    out=F/'synthetic';out.mkdir(exist_ok=True)
    (out/'experimental_dataset.json').write_text(json.dumps(datasets,ensure_ascii=False,indent=2))
    result=dict(checks=len(checks),failed=sum(not r['passed'] for r in checks),
        checked_paths=len(PATHS),precursor_cases=len(precursors),acylium_cases=len(acyl_checks),
        synthetic_program_challenges=len(datasets),synthetic_records_are_experimental=False,
        independent_yeast_union_option_cases=yeast_option_cases,
        independent_regular_group_direction_cases=regular_group_cases,
        chemical_evidence_limit='Program/formula success does not establish physical fragmentation or diagnostic selectivity.')
    (F/'semantic_summary.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
    assert result['failed']==0,[r for r in checks if not r['passed']][:20]


if __name__=='__main__':main()
