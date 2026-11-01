"""Library loader for the SQMG monoacyl ordinary-MS2 rule in libraryadd.xml."""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

EXPECTED_CLASS = "SQMG"
EXPECTED_SUBCLASS = "Sulfoquinovosylmonoacylglycerol"
EXPECTED_ZERO_INDEXED_ORDINAL = 27
EXPECTED_ONE_INDEXED_ORDINAL = 28


def load_sqmg_monoacyl_rule(library_path: str | Path | None = None) -> dict:
    if library_path is None:
        library_path = Path("build/desktop-product/libraryadd.xml")
        if not library_path.is_file():
            library_path = Path("LipidExplorer-desktop-source/Lipidagent/build/desktop-product/libraryadd.xml")
    path = Path(library_path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Rule library not found: {path}")

    raw_bytes = path.read_bytes()
    sha256 = hashlib.sha256(raw_bytes).hexdigest()

    tree = ET.parse(path)
    root = tree.getroot()
    conditions = root.findall(".//lipidIonCondition")
    if len(conditions) <= EXPECTED_ZERO_INDEXED_ORDINAL:
        raise ValueError(f"Library {path} contains only {len(conditions)} conditions; expected >= 28")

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
            raise ValueError(f"SQMG monoacyl condition ({EXPECTED_CLASS}/{EXPECTED_SUBCLASS}) not found in {path}")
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
        "class_key": ck,
        "subclass_key": subk,
        "subclass_name": elem.attrib.get("subclassName"),
        "group": elem.attrib.get("group"),
        "fa_chain_count": int(elem.attrib.get("fa-chain", 1)),
        "xml_ordinal": matched_idx + 1,
        "xml_zero_indexed_ordinal": matched_idx,
        "adducts": elem.findtext("adductIonCondition", "").strip(),
        "base_structure": elem.findtext("baseStructure", "").strip(),
        "product_count": len(prods),
        "products": prods,
        "library_sha256": sha256,
        "library_path": str(path),
    }
