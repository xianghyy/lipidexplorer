#!/usr/bin/env python3
"""Evidence-backed completion of existing rules; never adds diagnostic gates."""
from pathlib import Path
import hashlib, json, re
from lxml import etree as ET

ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'LipidExplorer/docs/validation/library_completion_20261001'
BASELINE='b4a5d49aa03393ebe4e5398ab9e40ae37b228116d1a1c5de3b14a8855864aa0a'
MSDIAL='https://raw.githubusercontent.com/systemsomicslab/MsdialWorkbench/master/src/Common/CommonStandard/Lipidomics/'


def main():
    raw=(F/'libraryadd.before.xml').read_bytes();assert hashlib.sha256(raw).hexdigest()==BASELINE
    text=raw.decode();blocks=list(re.finditer(r'<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>',text,re.S))
    rules=[ET.fromstring(m.group()) for m in blocks];changes=[]
    def products(n):return rules[n-1].findall('./productIonCondition/productIon')
    def pget(n,key):return next(p for p in products(n) if p.get('productKey')==key)
    def edit(n,p,field,value,reason,source):
        old=p.text if field=='text' else p.get(field)
        if old==value:return
        changes.append({'rule_number':n,'class_key':rules[n-1].get('classKey'),'product_key':p.get('productKey'),
            'field':field,'before':old,'after':value,'reason':reason,'source':source})
        if field=='text':p.text=value
        else:p.set(field,value)
    def add(n,key,expr,adduct,charge,category,source,reason,level=2):
        assert not any(p.get('productKey')==key for p in products(n)),(n,key)
        p=ET.SubElement(rules[n-1].find('productIonCondition'),'productIon',
            productKey=key,category=category,level=str(level),charge=str(charge),ionFilter=adduct)
        p.text=expr;p.tail='\n        '
        changes.append({'rule_number':n,'class_key':rules[n-1].get('classKey'),'product_key':key,
            'field':'add','before':None,'after':ET.tostring(p,encoding='unicode',with_tail=False),'reason':reason,'source':source})
    def base(n):return rules[n-1].findtext('baseStructure')
    # Ionic product formula, not the neutral 183.066 phosphocholine loss.
    for n in [291,308,313,332]:
        p=pget(n,'C5H14NO4P')
        edit(n,p,'text','$FM{C5 H15 N1 O4 P1}','Protonated phosphocholine is 184.073321, not the neutral-loss formula at 183.065496',
            'https://onlinelibrary.wiley.com/doi/full/10.1002/ange.202202779')
        edit(n,p,'productKey','(P-Cho)+H','Name the actual charged headgroup',
            'https://pmc.ncbi.nlm.nih.gov/articles/PMC3351830/')
    # A bare M+Na precursor does not contain the extra hydrogen required for
    # intact M+H. These aliases have no children or evidence-condition
    # references; preserve the legitimate +H branch and every precursor
    # adduct declaration instead of asserting unsupported proton exchange.
    for n in range(185,192):
        p=pget(n,'M+H')
        assert p.get('ionFilter')=='+H;+Na'
        assert not any(c.get('parentKey')=='M+H' for c in products(n))
        assert not rules[n-1].findall('.//evidenceCondition')
        edit(n,p,'ionFilter','+H',
            'Intact M+H contains one more H than isolated M+Na; unsupported sodium-to-proton molecular-ion conversion is removed while the +H branch and all precursor candidates are retained',
            'independent_audit/hydrogen_excess.before_fix.json')
    # Fix all active formate/acetate and multiply charged paths where the
    # precursor adduct was incorrectly carried into a singly charged carboxylate.
    root=ET.fromstring(raw);adducts={a.get('ionKey'):a.findtext('formula') for a in root.findall('.//adductIon')}
    from LipidExplorer.loader import load_database_condition
    db=load_database_condition(str(F/'libraryadd.before.xml'))
    for n,r in enumerate(rules,1):
        allowed=set(re.split('[;,]',r.findtext('adductIonCondition')or''))
        for p in products(n):
            key=p.get('productKey')or'';expr=p.text or''
            if p.get('charge')!='-1' or '$AI' not in expr:continue
            if not (re.fullmatch(r'(?:R|FA)[1234]-H(?:_lv[1234]|__variant_\d+)?',key) or key=='Sph+C2H2O-H'):continue
            filt=set(re.split('[;,]',p.get('ionFilter')or''))-{''}
            active=allowed & filt if filt else allowed
            active={a for a in active if a in db.adduct_ions and db.adduct_ions[a].charge<0}
            if any(db.adduct_ions[a].formula.strip()!='H-1' for a in active):
                edit(n,p,'text',expr.replace('$AI','$FM{H-1}'),
                    'A singly deprotonated fragment loses one H regardless of precursor adduct or charge state',
                    'https://pubmed.ncbi.nlm.nih.gov/12019979/')
            # These glycosphingolipid rules use R1 as sphingoid and R2 as acyl.
            if 48<=n<=63 and key=='R1-H' and '${R2}' in expr:
                edit(n,p,'productKey','R2-H','Correct acyl-site name: expression references R2, not R1',
                    'https://www.lipidmaps.org/resources/downloads/2007_methods_chapters.pdf')
    # Additional headgroups in primary software references. The reference
    # source's mandatory flags are intentionally NOT imported into this XML.
    # The paired experimental PG spectra also expose two missing shared
    # phosphate/glycerophosphate ions. Retain category C2: these ions are not
    # unique class diagnostics and never create a required-peak condition.
    for n,r in enumerate(rules,1):
        if r.get('classKey') not in {'PG','LPG'}:continue
        for key,formula in [('GP-H','C3 H8 O6 P1'),('H2PO4','H2 O4 P1')]:
            if any(p.get('productKey')==key for p in products(n)):continue
            add(n,key,'$FM{'+formula+'}','-H',-1,'C2',
                'https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-Antwerp_Univ-METOX_N108226_9C9C',
                'Measured diacyl-PG peaks at 171.0068 and 96.9697 support shared phosphate-core ions; conserved-headgroup transfer to ether, lyso and acyl-deuterated PG does not establish their chain structures or independent experimental validation')
    for n in [250,298]:
        klass=rules[n-1].get('classKey');source=MSDIAL+klass+'SpectrumGenerator.cs'
        forms=['C10 H20 N1 O3','C9 H18 N1 O4']
        forms+=['C8 H17 N1 O3','C6 H12 N1 O2'] if klass=='DGTS' else ['C7 H14 N1 O3','C7 H16 N1 O3']
        for form in forms:
            key=form.replace(' ','')+'+'
            add(n,key,'$FM{'+form+'}','+H',1,'C0',source,'Complete protonated betaine-lipid headgroup fragments; no sodium extrapolation')
    n=251
    assert rules[n-1].get('classKey')=='LDGTS'
    for form in ['C8 H17 N1 O3','C8 H15 N1 O3','C7 H16 N1 O3','C6 H12 N1 O2','C9 H18 N1 O4']:
        add(n,form.replace(' ','')+'+','$FM{'+form+'}','+H',1,'C0',MSDIAL+'LDGTSSpectrumGenerator.cs',
            'Complete existing monoacyl trimethylhomoserine headgroup spectrum')
    for form in ['C7 H14 N1 O3','C7 H16 N1 O3','C10 H20 N1 O3','C9 H18 N1 O4']:
        add(299,form.replace(' ','')+'+','$FM{'+form+'}','+H',1,'C0',MSDIAL+'LDGTASpectrumGenerator.cs',
            'Complete existing monoacyl trimethyl-beta-alanine headgroup spectrum')
    # Sodium phosphocholine fragmentation is distinct from the +H pathway.
    for n in [313,332]:
        for key,loss in [('NL[C3H9N]_Na','C3 H9 N1'),('NL[PC]_Na','C5 H14 N1 O4 P1')]:
            add(n,key,base(n)+' + $FM{Na1} - $FM{'+loss+'}','+Na',1,'C0',MSDIAL+'SMSpectrumGenerator.cs',
                'Conserved sodiated phosphocholine neutral loss; retains the full actual acyl/oxidized backbone')
        add(n,'(P-Cho)+Na','$FM{C5 H14 N1 O4 P1 Na1}','+Na',1,'C0',MSDIAL+'SMSpectrumGenerator.cs',
            'Sodiated phosphocholine headgroup, distinct from protonated 184')
    # Glycosidic cleavage retains both actual ceramide substituents; it does
    # not prove individual chains, hydroxyl position or sugar stereochemistry.
    for n in [521,522,523]:
        source=MSDIAL+'HexCerSpectrumGenerator.cs'
        for key,loss in [('NL[Hex]_Na','C6 H10 O5'),('NL[Hex,H2O]_Na','C6 H12 O6')]:
            add(n,key,base(n)+' + $FM{Na1} - $FM{'+loss+'}','+Na',1,'C0',source,
                'Restore sodium glycosidic-loss pathway with the actual hydroxylated ceramide core')
    add(64,'Cer-H', '${R1}NC(CO)C(${R2})O - $FM{H1}', '-H',-1,'C0',
        'https://pubmed.ncbi.nlm.nih.gov/15047058/',
        'Negative sulfatide dissociation to ceramide anion; later MSn chain cleavages are not promoted to MS2 diagnostics')
    add(273,'M+H-4H2O',base(273)+' + $FM{H1} - $FM{H8 O4}',
        '+H;+NH4',1,'C0','https://massbank.eu/MassBank/RecordDisplay?id=MSBNK-Antwerp_Univ-METOX_N102324_D7C8',
        'Cholic-acid standard: 337.249908 matches C24H33O+ (337.252592) within 8 ppm, consistent with four H2O losses; the exact rearrangement mechanism is not independently established')
    for n in [258,259]:
        source='https://pmc.ncbi.nlm.nih.gov/articles/PMC8433624/' if n==258 else 'https://pmc.ncbi.nlm.nih.gov/articles/PMC2779474/'
        add(n,'NL[R1COOH]',base(n).replace('${R1}','')+' + $FM{H-1 O-1}',
            '+H;+NH4',1,'C1',source,'Loss of ester-linked free fatty acid, retaining the actual hydroxyacyl amino-acid moiety')
    # Lipid A CID/HCD: only ester-linked R2/R4 losses; do not transfer UVPD
    # cross-ring/acyl C-C cleavages to ordinary CID rules.
    for site in ['R2','R4']:
        add(331,'NL['+site+'COOH]_2H',base(331).replace('${'+site+'}','')+' + $FM{H-4 O-1}',
            '-2H',-2,'C1','https://pmc.ncbi.nlm.nih.gov/articles/PMC3958132/',
            'Doubly charged ester-acid loss retains two negative charges; mass shift is half the neutral loss')
    # Preserve dormant templates in a recoverable archive, without activating
    # new adducts or dropping any currently eligible fragment. Applicability
    # depends only on declared adducts, polarity and the immediate parent.
    archive=ET.Element('inactiveAdductTemplates',baselineSha256=BASELINE)
    for n,r in enumerate(rules,1):
        allowed={a for a in re.split('[;,]',r.findtext('adductIonCondition')or'') if a}
        bykey={p.get('productKey'):p for p in products(n)};inactive=set()
        def ion_tokens(p):
            return {t if t.startswith(('+','-')) else '+'+t for t in re.split('[;,]',p.get('ionFilter')or'') if t}
        for key,p in bykey.items():
            own=ion_tokens(p);parent=bykey.get(p.get('parentKey'));parent_tokens=ion_tokens(parent) if parent is not None else set()
            if not any(db.adduct_ions[a].charge*int(p.get('charge','1'))>0
                and (not own or a in own) and (not parent_tokens or a in parent_tokens) for a in allowed):
                inactive.add(key)
        # Retain an inactive definition if a surviving expression/gate still
        # references it; iterate because retaining a child retains its parent.
        while True:
            used={p.get('parentKey') for key,p in bykey.items() if key not in inactive}
            for gate in r.findall('evidenceCondition'):
                used.update(re.split('[;,]',gate.get('requiredAny')or''));used.update(re.split('[;,]',gate.get('requiredAll')or''))
            revised=inactive-used
            if revised==inactive:break
            inactive=revised
        if not inactive:continue
        entry=ET.SubElement(archive,'rule',ruleNumber=str(n),classKey=r.get('classKey'),subclassKey=r.get('subclassKey'))
        for p in list(products(n)):
            if p.get('productKey') not in inactive:continue
            serialized=ET.tostring(p,encoding='unicode',with_tail=False)
            changes.append({'rule_number':n,'class_key':r.get('classKey'),'product_key':p.get('productKey'),
                'field':'archive_inactive','before':serialized,'after':None,
                'reason':'No declared adduct can reach this product; retained in inactive_adduct_templates.xml',
                'source':'Existing XML adduct/polarity/parent applicability; target-set parity audit'})
            p.getparent().remove(p);entry.append(p)
    (F/'inactive_adduct_templates.xml').write_bytes(ET.tostring(archive,encoding='utf-8',pretty_print=True,xml_declaration=True))
    # Keep existing evidence conditions and adduct declarations exactly intact.
    for a,b in zip([ET.fromstring(m.group()) for m in blocks],rules):
        assert ET.tostring(a.find('adductIonCondition'))==ET.tostring(b.find('adductIonCondition'))
        assert [ET.tostring(x) for x in a.findall('evidenceCondition')]==[ET.tostring(x) for x in b.findall('evidenceCondition')]
    changed=sorted({c['rule_number'] for c in changes})
    for n in reversed(changed):
        m=blocks[n-1];text=text[:m.start()]+ET.tostring(rules[n-1],encoding='unicode',with_tail=False)+text[m.end():]
    out=F/'libraryadd.completed.xml';out.write_text(text)
    (F/'repair_log.json').write_text(json.dumps({'baseline_sha256':BASELINE,'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
        'rules':changed,'changes':changes,'new_evidence_conditions':0,'changed_adduct_declarations':0},ensure_ascii=False,indent=2))
    print(json.dumps({'changed_rules':len(changed),'changes':len(changes),'added':sum(c['field']=='add' for c in changes),
        'archived_inactive':sum(c['field']=='archive_inactive' for c in changes)},indent=2))


if __name__=='__main__':
    import sys
    sys.path.insert(0,str(ROOT))
    main()
