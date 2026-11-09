#!/usr/bin/env python3
"""Evidence-scoped additions for four of the 19 sparse lipid rules.

Builds a staged XML from a frozen baseline. Does not install it, change
precursor declarations, or change identification code/evidence requirements.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

from lxml import etree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from audit_library_coverage import write_csv

F = ROOT / "LipidExplorer/docs/validation/library_sparse_paths_20261002"
BASELINE_HASH = "e9b563fc8a90833a7d27b9f4744d7c1ec7dea6b15bf74ffd631b8b9773d6e0f6"
DGTS = "https://doi.org/10.1002/rcm.7818"
DGTS_NEW = "https://doi.org/10.1002/rcm.70086"
MIP2C = "https://publications.mpi-cbg.de/Ejsing_2006_572.pdf"
CDP = "https://www.lipidmaps.org/databases/standardspectraDB/components/lmgp13010003"
STANOL = "https://doi.org/10.3390/metabo15100674"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    F.mkdir(parents=True, exist_ok=True)
    backup = F / "libraryadd.before.xml"
    if not backup.exists():
        assert digest(ROOT / "libraryadd.xml") == BASELINE_HASH
        shutil.copy2(ROOT / "libraryadd.xml", backup)
    assert digest(backup) == BASELINE_HASH
    raw = backup.read_text()
    blocks = list(re.finditer(r"<lipidIonCondition\b[^>]*>.*?</lipidIonCondition>", raw, re.S))
    rules = [ET.fromstring(m.group()) for m in blocks]
    assert len(rules) == 533
    changes = []

    def add(n, key, expr, charge, filters, category, name, url, evidence, limit):
        products = rules[n-1].find("productIonCondition")
        assert not any(p.get("productKey") == key for p in products)
        p = ET.SubElement(products, "productIon", productKey=key, category=category,
                          level="2", charge=str(charge), ionFilter=filters, name=name)
        p.text = expr
        p.tail = "\n        "
        changes.append(dict(rule_number=n, class_key=rules[n-1].get("classKey"),
            product_key=key, field="add", before=None, after=ET.tostring(p, encoding="unicode", with_tail=False),
            source_url=url, evidence=evidence, limitation=limit))

    # Experimentally printed Na-DGTS 16:0/16:0 product at 647.4874.
    # C5H13N gives 647.485725 (2.59 ppm); the C4H9NO formula in the
    # inspected MS-DIAL routine instead gives 647.522111 (53.61 ppm).
    # Transfer the measured neutral-loss composition, not an ion structure
    # or the software's evidence thresholds. Do not infer sn positions.
    base = rules[249].findtext("baseStructure")
    add(250, "NL[C5H13N]_Na", base + " + $FM{Na1} - $FM{C5 H13 N1}",
        1, "+Na", "C0", "Na-DGTS neutral loss C5H13N (87.104799 Da)", DGTS,
        "Na-adduct-specific printed experimental mass, independently checked elemental composition",
        "Printed mass label only; full raw numerical Na-DGTS spectrum unavailable. This product supports a headgroup-loss path, not individual chains. 2026 mechanistic study: " + DGTS_NEW)

    # Figure 5A/B of Ejsing 2006 explicitly identifies these five products
    # from the doubly deprotonated precursor in QqTOF MS2. Figure 5C is
    # captioned MS3; do not promote its ceramide/acyl products into MS2.
    for key, formula, charge, name in (
        ("MIP2-head-2H", "C18 H32 O22 P2", -2, "Mannosyl-diinositolphosphate, double anion"),
        ("MIP2-head-H2O-2H", "C18 H30 O21 P2", -2, "Dehydrated mannosyl-diinositolphosphate, double anion"),
        ("MIP2-head-P-H", "C18 H32 O19 P1", -1, "Mannosyl-diinositolphosphate minus metaphosphate, single anion"),
        ("MIP-H_from_2H", "C12 H22 O14 P1", -1, "Mannosyl-inositolphosphate, single anion"),
        ("MIP-H2O-H_from_2H", "C12 H20 O13 P1", -1, "Dehydrated mannosyl-inositolphosphate, single anion"),
    ):
        add(301, key, "$FM{" + formula + "}", charge, "-2H", "C0", name, MIP2C,
            "Same-adduct native QqTOF MS2, Figure 5A/B; formula reconstructed independently from the connected headgroup",
            "Headgroup/class information; does not identify individual fatty acyl/LCB chains. No authentic raw numerical spectrum in this release.")

    # LIPID MAPS experimental positive-ion images, 30 eV, ABI 4000 QTRAP:
    # CDP-DG(16:0/16:0): 954.5 -> 551.5, drawn DAG product structure;
    # CDP-DG(18:1/18:1): 1006.6 -> 603.5. Reconstruct the drawn product
    # instead of treating a rounded plotted mass as a high-resolution peak.
    add(300, "DAG-H2O+H_from_CDP", "${R1}OC(CO${R2})CO + $FM{H-1 O-1}",
        1, "+H", "C2", "Dehydrated protonated diacylglycerol after CDP headgroup loss", CDP,
        "Two official experimental standard MS2 images, with product structure drawn in both",
        "Images have rounded m/z and no exported numeric intensities; not raw-data benchmarking. Both chains remain in the fragment, so it supports their sum, not their split.")

    # Identical precursor ion identity [M+H-H2O]+: the source is native
    # APCI(+)-HCD-HRMS/MS of cholestanol. Enable its existing hydrocarbon
    # products for this precursor, and add every nonzero cholestanol product
    # listed in the source's Table S2 (not peaks of the other seven compounds).
    for p in rules[530].findall("./productIonCondition/productIon"):
        if p.get("productKey") in {"C5H7", "C6H9", "C7H11", "C8H13"}:
            old = p.get("ionFilter")
            p.set("ionFilter", old + ";+H-H2O")
            changes.append(dict(rule_number=531, class_key="Dihydrocholesterol",
                product_key=p.get("productKey"), field="ionFilter", before=old, after=p.get("ionFilter"),
                source_url=STANOL, evidence="Native cholestanol dehydrated precursor, Table S2, Figure 3B and section 3.3",
                limitation="APCI-HCD evidence; sodium precursor not covered. Does not distinguish stanol stereoisomers."))
    table = json.loads((F / "references/cholestanol_table_s2.json").read_text())
    assert len(table) == 51 and len({r['formula'] for r in table}) == 51
    existing = {"C5H7", "C6H9", "C7H11", "C8H13"}
    for row in table:
        packed = row['formula']
        assert row['relative_intensity_mean'] > 0
        if packed == "C27H47" or packed in existing:
            continue
        formula = " ".join(re.findall(r"[A-Z][a-z]?\d+", packed))
        assert formula.replace(" ", "") == packed
        key = packed + "_dehydrated"
        add(531, key, "$FM{" + formula + "}", 1, "+H-H2O", "C0",
            "Cholestanol dehydrated-precursor hydrocarbon product " + formula.replace(" ", ""), STANOL,
            "Native [M+H-H2O]+ APCI-HCD-HRMS/MS, cholestanol column in Table S2; NCE 30",
            "Published means of three acquisitions, not raw scans. Hydrocarbon formulas are not unique stereoisomer markers; sodium precursor not covered. Source reports poorer mass accuracy below m/z 100.")

    replacements = []
    for n in sorted({c["rule_number"] for c in changes}):
        replacements.append((blocks[n-1].start(), blocks[n-1].end(),
            ET.tostring(rules[n-1], encoding="unicode", pretty_print=False)))
    updated = raw
    for start, end, block in reversed(replacements):
        updated = updated[:start] + block + updated[end:]
    stage = F / "libraryadd.sparse_paths.xml"
    stage.write_text(updated)

    # Verify that all edits are product definitions; ordinary-lipid evidence
    # conditions, chain declarations and precursor adducts remain identical.
    for n, r in enumerate(rules):
        old = ET.fromstring(blocks[n].group())
        old.remove(old.find("productIonCondition"))
        cur = ET.fromstring(ET.tostring(r))
        cur.remove(cur.find("productIonCondition"))
        assert ET.tostring(old) == ET.tostring(cur), n+1
    summary = dict(baseline_sha256=digest(backup), stage_sha256=digest(stage), rules=533,
        modified_rules=sorted({c["rule_number"] for c in changes}),
        added_definitions=sum(c["field"] == "add" for c in changes),
        filter_updates=sum(c["field"] == "ionFilter" for c in changes),
        evidence_gates_changed=False, precursor_adducts_changed=False, runtime_changed=False,
        limitations="Four evidence-supported paths improved; does not claim all 19 rules or all 23 sparse paths are completed. MS3/EAD/derivatized spectra are not transferred into ordinary CID/HCD MS2 paths.")
    (F / "changes.json").write_text(json.dumps(changes, ensure_ascii=False, indent=2))
    (F / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2))
    write_csv(F / "changes.csv", changes)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
