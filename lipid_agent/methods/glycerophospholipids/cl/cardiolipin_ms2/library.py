"""Adapter for the versioned XML library used by LipidExplorer for Cardiolipin (CL, MLCL, DLCL).

Exposes XML rule identities and product metadata for Cardiolipin and Lyso-Cardiolipin rules.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


TARGET_ORDINALS = (
    155, 158, 161, 239, 240,
    166, 167, 169, 170,
    172, 173, 174, 175, 176, 177, 178,
)

ALL_SUBCLASSES = (
    "diacyl-diacyl", "diacyl-monoacyl", "monoacyl-monoacyl", "triacyl", "diacyl",
    "aldehyde monoacyl-monoacyl", "aldehyde diacyl-monoacyl",
    "carboxylic monoacyl-monoacyl", "carboxylic diacyl-monoacyl",
    "3,4-aldehyde diacyl-diacyl", "3,4-carboxylic diacyl-diacyl",
    "3-aldehyde diacyl-diacyl", "3-carboxylic diacyl-diacyl",
    "4-aldehyde diacyl-diacyl", "4-carboxylic diacyl-diacyl",
    "3-aldehyde,4-carboxylic diacyl-diacyl",
)


def load_cl_rule(library_path: str | Path, class_key: str | None = None, subclass_key: str | None = None) -> dict:
    """Load Cardiolipin, oxidized Cardiolipin, and Lyso-cardiolipin XML rules from libraryadd.xml."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        ck = node.get("classKey")
        if ck not in ("CL", "MLCL", "DLCL"):
            continue
        subclass = node.get("subclassKey")
        if ordinal not in TARGET_ORDINALS and subclass not in ALL_SUBCLASSES:
            continue
        products = []
        product_parent = node.find("productIonCondition")
        for product in product_parent.findall("productIon") if product_parent is not None else []:
            products.append({
                "product_key": product.get("productKey"),
                "category": product.get("category"),
                "level": int(product.get("level", "0")),
                "charge": int(product.get("charge", "0")),
                "ion_filter": product.get("ionFilter"),
                "parent_key": product.get("parentKey"),
                "expression": product.text.strip() if product.text else "",
            })
        matches.append({
            "xml_ordinal": ordinal,
            "class_key": ck,
            "subclass_key": subclass,
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"expected CL rules, found 0 in {library_path}")
    filtered = matches
    if class_key:
        filtered = [m for m in filtered if m["class_key"] == class_key]
    if subclass_key:
        filtered = [m for m in filtered if m["subclass_key"] == subclass_key]
    primary = filtered[0] if filtered else matches[0]
    rule = dict(primary)
    rule["library_sha256"] = _sha256(path)
    rule["all_matches"] = matches
    return rule
