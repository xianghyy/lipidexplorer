"""Adapter for the versioned XML library used by LipidExplorer for PI Ether/Plasmalogen.

Exposes XML rule identities and product metadata for PI alkyl-acyl, alkenyl-acyl, and EtherPI.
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


def load_pi_ether_rule(library_path: str | Path, subclass_key: str | None = None) -> dict:
    """Load the ether and plasmalogen PI XML rules from libraryadd.xml."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        if node.get("classKey") != "PI":
            continue
        subclass = node.get("subclassKey")
        if subclass not in ("alkyl-acyl", "alkenyl-acyl", "EtherPI"):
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
            "class_key": node.get("classKey"),
            "subclass_key": subclass,
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"expected PI ether rules, found 0 in {library_path}")
    if subclass_key:
        matched = [m for m in matches if m["subclass_key"] == subclass_key]
        if matched:
            primary = matched[0]
        else:
            primary = matches[0]
    else:
        primary = matches[0]
    rule = dict(primary)
    rule["library_sha256"] = _sha256(path)
    rule["all_matches"] = matches
    return rule
