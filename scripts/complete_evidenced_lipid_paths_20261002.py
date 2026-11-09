#!/usr/bin/env python3
"""Build a second evidence-scoped repair from the installed 533-rule library."""
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path
from lxml import etree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from audit_library_coverage import write_csv
F = ROOT / 'LipidExplorer/docs/validation/library_further_paths_20261002'
BASE_HASH = 'ecbe62bfbdb585c8a41b1407cbf1be561ee57d84786771a903046737e89b2669'
FA = 'https://journals.sagepub.com/doi/10.1177/1469066720960341'
CDP = 'https://doi.org/10.1016/j.biochi.2020.07.002'
LM = 'https://www.lipidmaps.org/databases/standardspectraDB/components/lmgp13010003'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    backup = F / 'libraryadd.before.xml'
    if not backup.exists():
        assert digest(ROOT / 'libraryadd.xml') == BASE_HASH
        shutil.copy2(ROOT / 'libraryadd.xml', backup)
    assert digest(backup) == BASE_HASH
    raw = backup.read_text()
    blocks = list(re.finditer(r'<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>', raw, re.S))
    rules = [ET.fromstring(b.group()) for b in blocks]
    assert len(rules) == 533
    changes = []

    def add(n, key, expr, charge, ion_filter, cat, url, evidence, limitation):
        ps = rules[n-1].find('productIonCondition')
        assert not any(p.get('productKey') == key for p in ps)
        p = ET.SubElement(ps, 'productIon', productKey=key, category=cat,
                          charge=str(charge), level='2', ionFilter=ion_filter)
        p.text = expr
        p.tail = '\n        '
        changes.append(dict(rule_number=n, class_key=rules[n-1].get('classKey'),
            product_key=key, field='add', before=None,
            after=ET.tostring(p, encoding='unicode', with_tail=False),
            source_url=url, evidence=evidence, limitation=limitation))

    def correct(n, key, expr, evidence, url=FA, limitation=None):
        p = next(p for p in rules[n-1].find('productIonCondition') if p.get('productKey') == key)
        old = p.text
        p.text = expr
        changes.append(dict(rule_number=n, class_key=rules[n-1].get('classKey'),
            product_key=key, field='expression', before=old, after=expr,
            source_url=url, evidence=evidence,
            limitation=limitation or 'Chain composition only; no ester position, double-bond position or stereochemistry assignment.'))

    # The project's expression evaluator materializes standalone SMILES. R2 is
    # the unhydroxylated free-acid SMILES; R2 + O is the hydroxy acid. Accordingly
    # its dehydrated anion is R2 - H3, not R2 - H1. The acyl SMILES R1 by itself
    # is an aldehyde with one more H than an acylium cation.
    correct(5, 'NL[R1COOH]-H', '${R2} - $FM{H3}',
            'Figure 2 HCD MS2 of native [M-H]- PAHSA: C18H33O2- product at 281.2482; existing formula was C18H35O2-.')
    correct(5, 'R1-CO', '${R1} + $FM{H-1}',
            'Figure 3a [M+NH4]+ palmitic-acid product 257.2476 and its water loss; independently reconstructed acylium C16H31O+. Existing expression produced C16H32O+. Historical product key retained.')
    for key, expr in [('FA(R1)+H_from_NH4', '${R1}O + $FM{H1}'),
                      ('HFA(R2)-H2O+H_from_NH4', '${R2} + $FM{H-1}')]:
        add(5, key, expr, 1, '+NH4', 'C1', FA,
            'Native [M+NH4]+ HCD MS2, Figure 3a: palmitic acid 257.2476 and dehydrated hydroxy-stearic acid 283.2630.',
            'Printed experimental masses; no exported numerical intensities. No ester-position assignment.')
    for key, expr in [('FA(R1)+Na', '${R1}O + $FM{Na1}'),
                      ('HFA(R2)-H2O+Na', '${R2} + $FM{H-2 Na1}')]:
        add(5, key, expr, 1, '+Na', 'C1', FA,
            'Results explicitly report native [M+Na]+ HCD MS2 similar to the Li adduct and identify FA/HFA constituents. The author Calico library agrees with both mass paths.',
            'Authors state data not shown for sodium: qualitative experimental report, independently reconstructed formulas; no same-adduct numerical experimental validation available. Do not claim ester position or full Na-path validation.')

    # A known dihydro-CerP standard in a spiked matrix supplies two original
    # negative HCD scans, independently acquired technical replicates. Only
    # the observed ketene-loss path is added; the acid-loss candidate is absent.
    evidence = json.loads((F/'raw_cerp/candidate_checks.json').read_text())
    ketene = [r for r in evidence if r['key']=='NL_Ketene']
    assert len(ketene)==2 and all(r['within_8ppm'] for r in ketene)
    add(73, 'LCB-phosphate-H_from_NL-acyl-ketene',
        'NC(COP(=O)(O)O)C(${R2})O + $FM{H-1}', -1, '-H', 'C01',
        'https://www.ebi.ac.uk/metabolights/MTBLS1376',
        'Native negative HCD MS2 of spiked CerP 18:0;2/16:0: original scans 546/5964 and 547/5985, products 380.257507 and 380.256805; C18H39NO5P-, errors +0.98/-0.86 ppm. Agrees with independently reconstructed LCB phosphate and Calico ketene-loss candidate.',
        'Two technical acquisitions of one standard in a matrix, not isolated pure-standard or all-chain validation. Supports the saturated LCB composition; acyl composition can be inferred from the precursor, but is not independently measured by this product. Does not establish sn/stereochemistry or validate the unsaturated CerP rule 72.')

    # CMP is C9H14N3O8P: its named [CMP+Na]+ ion must retain H14.
    # The old formula silently removed an H and implied an unassigned radical.
    # This repairs the identity's elemental bookkeeping, without claiming that
    # native Na-CDP-DG's CMP product has been experimentally validated.
    correct(300, 'CMP+Na', '$FM{C9 H14 N3 Na1 O8 P1}',
            'PubChem CMP CID 6131 and independent connected CMP structure: neutral C9H14N3O8P plus Na, charge +1. Old expression was H13.',
            url='https://pubchem.ncbi.nlm.nih.gov/compound/6131',
            limitation='Formula/label consistency repair only. No native Na-CDP-DG MS2 peak list obtained; this sparse path still needs experimental validation.')

    # Additional heads observed in the official positive standard image. The
    # 404.1 label is a nominal QTRAP measurement, not an accurate mass. Formula
    # reconstructed from CDP chemistry and checked against LipidCreator data.
    for key, formula in [('CDP+H', 'C9 H16 N3 O11 P2'),
                         ('CMP-H2O+H', 'C9 H13 N3 O7 P1'),
                         ('Cytidine-2H2O+H', 'C9 H10 N3 O3')]:
        add(300, key, '$FM{' + formula + '}', 1, '+H', 'C0', LM,
            'Native +H QTRAP MS2 standard image, 30 eV, labels ~404, 306, 208; independently reconstructed formula agrees with LipidCreator.',
            'Rounded image labels, no numerical intensities. The 404.1 label is not an 8-ppm accurate-mass measurement.')

    # Every pathway below has a direct MS2 row in Table 1 of Wang et al. 2020;
    # MS3/MS4-only ions (215, 197, 159, 199 and free FA ions) are not promoted.
    add(300, 'CDP-H2O-H', '$FM{C9 H12 N3 O10 P2}', -1, '-H', 'C0', CDP,
        'Native [M-H]- high-resolution CID MS2, Table 1, 384.0007, C9H12N3O10P2-. Also visible in official LIPID MAPS negative standard image.',
        'Headgroup only. Table is published aggregate peak data, not raw scans.')
    base = rules[299].findtext('baseStructure')
    for key, loss in [('NL[Cytidine]-H', 'C9 H13 N3 O5'),
                      ('NL[Cytosine]-H', 'C4 H5 N3 O1'),
                      ('NL[HNCO]-H', 'C1 H1 N1 O1')]:
        add(300, key, base + ' + $FM{H-1} - $FM{' + loss + '}', -1, '-H', 'C2', CDP,
            'Native [M-H]- high-resolution CID MS2, Table 1, measured 735.4372, 867.4799 or 935.5172; neutral loss reconstructed independently.',
            'Retains both acyl chains, supports their sum without separating them; published aggregate, not raw scans.')
    for site in ['R1', 'R2']:
        # Draw the singly substituted lyso structures independently of the
        # lost chain. This makes each mass target depend on the remaining FA.
        lyso = (('OC(CO${R2})CO' if site == 'R1' else '${R1}OC(CO)CO')
                + 'P(=O)(O)OP(=O)(O)OCC1OC(C(O)C1O)N2C=CC(=NC2=O)N')
        pyro = (('OC(CO${R2})CO' if site == 'R1' else '${R1}OC(CO)CO')
                + 'P(=O)(O)OP(=O)(O)O')
        for suffix, delta in [('acid', 'H-3 O-1'), ('ketene', 'H-1')]:
            add(300, f'NL[{site}-{suffix}]-H', lyso + ' + $FM{' + delta + '}',
                -1, '-H', 'C01', CDP,
                'Native [M-H]- high-resolution CID MS2, Table 1: FA losses 696.2674/722.2833 and ketene loss 740.2934. Symmetric rule for equivalent acyl sites.',
                'One ketene site is directly observed in Table 1; the equivalent site is a mechanistic generalization. No sn-position inference or intensity-ratio rule.')
            # Replacing the cytidine linkage with OH gives a hydrated
            # pyrophosphate: remove that extra H2O as well as the FA loss.
            pyro_delta = 'H-5 O-2' if suffix == 'acid' else 'H-3 O-1'
            add(300, f'NL[Cytidine,{site}-{suffix}]-H', pyro + ' + $FM{' + pyro_delta + '}',
                -1, '-H', 'C01', CDP,
                'Direct high-resolution MS2 Table 1 rows 453.1817, 471.1924, 479.1974 and 497.2080, not merely their MS3 counterparts.',
                'Published aggregate peak data; neither a raw-scan holdout nor an sn-position assignment.')

    modified = sorted({c['rule_number'] for c in changes})
    for n in modified:
        old = ET.fromstring(blocks[n-1].group())
        old.remove(old.find('productIonCondition'))
        cur = ET.fromstring(ET.tostring(rules[n-1]))
        cur.remove(cur.find('productIonCondition'))
        assert ET.tostring(old) == ET.tostring(cur)
    updated = raw
    for n in reversed(modified):
        b = blocks[n-1]
        updated = updated[:b.start()] + ET.tostring(rules[n-1], encoding='unicode') + updated[b.end():]
    stage = F / 'libraryadd.further_paths.xml'
    stage.write_text(updated)
    write_csv(F / 'changes.csv', changes)
    (F / 'changes.json').write_text(json.dumps(changes, ensure_ascii=False, indent=2))
    summary = dict(before_sha256=digest(backup), stage_sha256=digest(stage), rules=533,
                   modified_rules=modified, added_definitions=sum(c['field']=='add' for c in changes),
                   corrected_expressions=sum(c['field']=='expression' for c in changes),
                   evidence_gates_changed=False, runtime_changed=False, chain_constraints_changed=False,
                   limitations='Same-adduct experimental peak lists and image/text evidence have different strength. No claim that all remaining sparse paths are finished.')
    (F / 'summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
