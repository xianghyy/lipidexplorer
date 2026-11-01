"""Library loader for the TG alkenyl-acyl ordinary-MS2 rule in libraryadd.xml."""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

EXPECTED_CLASS = "TG"
EXPECTED_SUBCLASS = "alkenyl-acyl"
EXPECTED_ZERO_INDEXED_ORDINAL = 21
EXPECTED_ONE_INDEXED_ORDINAL = 22


def load_tg_alkenyl_acyl_rule(library_path: str | Path | None = None) -> dict:
    if library_path is None:
        library_path = Path("build/desktop-product/libraryadd.xml")
        if not library_path.is_file():
            library_path = Path("LipidExplorer-desktop-source/Lipidagent/build/desktop-product/libraryadd.xml")
        if not library_path.is_file():
            library_path = Path("../libraryadd.xml")
        if not library_path.is_file():
            library_path = Path("D:/Vs Code project/agent/LipidExplorer-desktop-source/libraryadd.xml")
    path = Path(library_path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Rule library not found: {path}")

    raw_bytes = path.read_bytes()
    sha256 = hashlib.sha256(raw_bytes).hexdigest()

    tree = ET.parse(path)
    root = tree.getroot()
    conditions = root.findall(".//lipidIonCondition")
    if len(conditions) <= EXPECTED_ZERO_INDEXED_ORDINAL:
        raise ValueError(f"Library {path} contains only {len(conditions)} conditions; expected >= 22")

    elem = conditions[EXPECTED_ZERO_INDEXED_ORDINAL]
    ck = elem.attrib.get("classKey")
    subk = elem.attrib.get("subclassKey")
    if ck != EXPECTED_CLASS or subk != EXPECTED_SUBCLASS:
        matched_idx = None
        for i, c in enumerate(conditions):
            if c.attrib.get("classKey") == EXPECTED_CLASS and c.attrib.get("subclassKey") == EXPECTED_SUBCLASS:
                matched_idx = i
                elem = c
                ck = elem.attrib.get("classKey")
                subk = elem.attrib.get("subclassKey")
                break
        if matched_idx is None:
            raise ValueError(f"TG alkenyl-acyl condition ({EXPECTED_CLASS}/{EXPECTED_SUBCLASS}) not found in {path}")
    else:
        matched_idx = EXPECTED_ZERO_INDEXED_ORDINAL

    prods = [
        {
            "product_key": p.attrib.get("productKey"),
            "category": p.attrib.get("category"),
            "level": p.attrib.get("level"),
            "charge": p.attrib.get("charge"),
            "ion_filter": p.attrib.get("ionFilter"),
        }
        for p in elem.findall(".//productIon")
    ]

    return {
        "xml_ordinal": matched_idx + 1,
        "class_key": ck,
        "subclass_key": subk,
        "subclass_name": elem.attrib.get("subclassName"),
        "group": elem.attrib.get("group"),
        "fa_chain_count": int(elem.attrib.get("fa-chain", 3)),
        "adducts": [x for x in (elem.findtext("adductIonCondition") or "").split(";") if x],
        "product_count": len(prods),
        "products": prods,
        "library_path": str(path),
        "library_sha256": sha256,
        "rule_identity": {
            "xml_ordinal": matched_idx + 1,
            "zero_indexed_ordinal": matched_idx,
            "class_key": ck,
            "subclass_key": subk,
        },
    }
